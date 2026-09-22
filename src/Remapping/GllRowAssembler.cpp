#include "moab/Remapping/GllRowAssembler.hpp"

#include "moab/ErrorHandler.hpp"

#include <algorithm>

#ifdef MOAB_HAVE_MPI
#include "moab/TupleList.hpp"
#include "moab/gs.hpp"
#endif

namespace moab
{

// Sum one DoF's (or one matrix entry's) contributions. The run arrives sorted by contributing
// element GLOBAL_ID, which fixes the summation order and hence the last bit of the result.
//
// An element contributes at most one term to a given DoF, so a repeated element id means the
// same element reached this rank twice. That is normal in ghost mode, where a boundary element
// is computed by every rank holding a copy of it, and the duplicate must be dropped rather than
// added twice. If the copies disagree, the ghost element was not computed identically on the two
// ranks -- the bit-for-bit guarantee is broken at its source, so report it instead of quietly
// keeping one.
static ErrorCode sum_run( const std::vector< std::pair< int, double > >& run, const char* what, double& result )
{
    double s      = 0.0;
    int lastEgid  = -1;
    double lastVal = 0.0;
    for( size_t i = 0; i < run.size(); ++i )
    {
        if( i && run[i].first == lastEgid )
        {
            if( run[i].second != lastVal )
                MB_SET_ERR( MB_FAILURE, "GllRowAssembler: replicated element " << run[i].first << " contributed "
                                                                               << "different " << what << " values ("
                                                                               << lastVal << " vs " << run[i].second
                                                                               << "); the copies are not bitwise "
                                                                                  "identical" );
            continue;  // same element seen twice (ghost copy): count it once
        }
        s += run[i].second;
        lastEgid = run[i].first;
        lastVal  = run[i].second;
    }
    result = s;
    return MB_SUCCESS;
}

void GllRowAssembler::flush_pieces()
{
    if( m_staged.empty() ) return;
    // stable: pieces of one (element, row, column) keep their staging order, which is the
    // canonical overlap order, so the pre-sum below is the same on every rank.
    std::stable_sort( m_staged.begin(), m_staged.end(), []( const RowTerm& a, const RowTerm& b ) {
        if( a.egid != b.egid ) return a.egid < b.egid;
        if( a.gdof != b.gdof ) return a.gdof < b.gdof;
        return a.colgdof < b.colgdof;
    } );
    size_t i0 = 0;
    while( i0 < m_staged.size() )
    {
        size_t i1 = i0 + 1;
        double s  = m_staged[i0].val;
        while( i1 < m_staged.size() && m_staged[i1].egid == m_staged[i0].egid &&
               m_staged[i1].gdof == m_staged[i0].gdof && m_staged[i1].colgdof == m_staged[i0].colgdof )
        {
            s += m_staged[i1].val;
            ++i1;
        }
        m_rows.push_back( { m_staged[i0].gdof, m_staged[i0].egid, m_staged[i0].colgdof, s } );
        i0 = i1;
    }
    m_staged.clear();
}

#ifdef MOAB_HAVE_MPI
ErrorCode GllRowAssembler::assemble_nodal( const SharedDofDirectory& dir,
                                           ParallelComm* pcomm,
                                           std::vector< double >& out,
                                           Reduction red ) const
#else
ErrorCode GllRowAssembler::assemble_nodal( const SharedDofDirectory& dir, std::vector< double >& out, Reduction red ) const
#endif
{
    const size_t nu = dir.num_unique();
    out.assign( nu, 0.0 );

    // (gdof, egid, value) of every term that contributes to a DoF of this rank, local first.
    std::vector< NodalTerm > terms( m_nodal );

#ifdef MOAB_HAVE_MPI
    const int size = ( pcomm ? (int)pcomm->size() : 1 );
    if( size > 1 )
    {
        // Replicate the terms of shared DoFs to all of their sharers: every sharer needs the
        // full nodal sum locally in order to normalise its own rows.
        TupleList tl;
        tl.initialize( 3, 0, 0, 1, (unsigned)std::max< size_t >( 16, m_nodal.size() ) );
        tl.enableWriteAccess();
        const int myrank = (int)pcomm->rank();
        for( const NodalTerm& t : m_nodal )
        {
            const int iu = (int)( std::lower_bound( dir.unique_gdofs().begin(), dir.unique_gdofs().end(), t.gdof ) -
                                  dir.unique_gdofs().begin() );
            if( iu == (int)nu || dir.unique_gdofs()[iu] != t.gdof ) continue;
            if( !dir.is_shared( iu ) ) continue;
            const int ns = dir.num_sharers( iu );
            for( int k = 0; k < ns; ++k )
            {
                const int dest = dir.sharers( iu )[k];
                if( dest == myrank ) continue;  // already have it
                if( tl.get_n() == tl.get_max() )
                    tl.resize( std::max< unsigned >( tl.get_max() + 8, 3 * tl.get_max() / 2 ) );
                // resize() reallocates the buffers but leaves the *_wr pointers on the old memory
                tl.enableWriteAccess();
                    // resize() reallocates the buffers but leaves the *_wr pointers on the old memory
                    tl.enableWriteAccess();
                const int n         = tl.get_n();
                tl.vi_wr[3 * n]     = dest;
                tl.vi_wr[3 * n + 1] = t.gdof;
                tl.vi_wr[3 * n + 2] = t.egid;
                tl.vr_wr[n]         = t.val;
                tl.inc_n();
            }
        }
        ( pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
        for( unsigned i = 0; i < tl.get_n(); ++i )
            terms.push_back( { tl.vi_rd[3 * i + 1], tl.vi_rd[3 * i + 2], tl.vr_rd[i] } );
    }
#endif

    // Canonical order: by DoF, then by contributing element GLOBAL_ID. Identical on every rank
    // that holds the DoF, and identical to what a single rank would compute.
    std::sort( terms.begin(), terms.end(), []( const NodalTerm& a, const NodalTerm& b ) {
        if( a.gdof != b.gdof ) return a.gdof < b.gdof;
        return a.egid < b.egid;
    } );

    std::vector< std::pair< int, double > > run;
    size_t i0 = 0;
    while( i0 < terms.size() )
    {
        size_t i1 = i0;
        while( i1 < terms.size() && terms[i1].gdof == terms[i0].gdof )
            i1++;
        auto it = std::lower_bound( dir.unique_gdofs().begin(), dir.unique_gdofs().end(), terms[i0].gdof );
        if( it != dir.unique_gdofs().end() && *it == terms[i0].gdof )
        {
            run.clear();
            for( size_t i = i0; i < i1; ++i )
                run.emplace_back( terms[i].egid, terms[i].val );
            MB_CHK_ERR( sum_run( run, "nodal", out[it - dir.unique_gdofs().begin()] ) );
            // the run is sorted by element GLOBAL_ID: its first term is the canonical choice
            if( red == Reduction::FirstByElement ) out[it - dir.unique_gdofs().begin()] = run.front().second;
        }
        i0 = i1;
    }
    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_MPI
ErrorCode GllRowAssembler::assemble_rows( const SharedDofDirectory& dir,
                                          ParallelComm* pcomm,
                                          std::map< int, std::vector< std::pair< int, double > > >& rows ) const
#else
ErrorCode GllRowAssembler::assemble_rows( const SharedDofDirectory& dir,
                                          std::map< int, std::vector< std::pair< int, double > > >& rows ) const
#endif
{
    rows.clear();
    std::vector< RowTerm > terms;
    terms.reserve( m_rows.size() );

#ifdef MOAB_HAVE_MPI
    const int size   = ( pcomm ? (int)pcomm->size() : 1 );
    const int myrank = ( pcomm ? (int)pcomm->rank() : 0 );
    if( size > 1 )
    {
        // Ship the terms of DoFs owned elsewhere to their owner; keep our own.
        TupleList tl;
        tl.initialize( 4, 0, 0, 1, (unsigned)std::max< size_t >( 16, m_rows.size() ) );
        tl.enableWriteAccess();
        for( const RowTerm& t : m_rows )
        {
            const int iu = (int)( std::lower_bound( dir.unique_gdofs().begin(), dir.unique_gdofs().end(), t.gdof ) -
                                  dir.unique_gdofs().begin() );
            const bool mine =
                ( iu == (int)dir.num_unique() || dir.unique_gdofs()[iu] != t.gdof ) ? true : dir.is_owned( iu );
            if( mine )
            {
                terms.push_back( t );
                continue;
            }
            if( tl.get_n() == tl.get_max() )
                tl.resize( std::max< unsigned >( tl.get_max() + 8, 3 * tl.get_max() / 2 ) );
                // resize() reallocates the buffers but leaves the *_wr pointers on the old memory
                tl.enableWriteAccess();
            const int n         = tl.get_n();
            tl.vi_wr[4 * n]     = dir.owner( iu );
            tl.vi_wr[4 * n + 1] = t.gdof;
            tl.vi_wr[4 * n + 2] = t.egid;
            tl.vi_wr[4 * n + 3] = t.colgdof;
            tl.vr_wr[n]         = t.val;
            tl.inc_n();
        }
        ( pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
        for( unsigned i = 0; i < tl.get_n(); ++i )
            terms.push_back( { tl.vi_rd[4 * i + 1], tl.vi_rd[4 * i + 2], tl.vi_rd[4 * i + 3], tl.vr_rd[i] } );
        (void)myrank;
    }
    else
        terms = m_rows;
#else
    terms = m_rows;
#endif

    // Canonical order: row DoF, then column DoF, then contributing element GLOBAL_ID. Summing a
    // column's terms by element id (rather than by whichever rank sent them) is what makes the
    // assembled entry independent of the decomposition.
    std::sort( terms.begin(), terms.end(), []( const RowTerm& a, const RowTerm& b ) {
        if( a.gdof != b.gdof ) return a.gdof < b.gdof;
        if( a.colgdof != b.colgdof ) return a.colgdof < b.colgdof;
        return a.egid < b.egid;
    } );

    std::vector< std::pair< int, double > > run;
    size_t i0 = 0;
    while( i0 < terms.size() )
    {
        size_t i1 = i0;
        while( i1 < terms.size() && terms[i1].gdof == terms[i0].gdof )
            i1++;
        std::vector< std::pair< int, double > >& row = rows[terms[i0].gdof];
        size_t j0                                    = i0;
        while( j0 < i1 )
        {
            size_t j1 = j0;
            while( j1 < i1 && terms[j1].colgdof == terms[j0].colgdof )
                j1++;
            run.clear();
            for( size_t j = j0; j < j1; ++j )
                run.emplace_back( terms[j].egid, terms[j].val );
            double entry = 0.0;
            MB_CHK_ERR( sum_run( run, "row", entry ) );
            row.emplace_back( terms[j0].colgdof, entry );
            j0 = j1;
        }
        i0 = i1;
    }
    return MB_SUCCESS;
}

}  // namespace moab
