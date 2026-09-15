#include "moab/earthsystem/remapping/GllRowAssembler.hpp"
#include "moab/ErrorHandler.hpp"

#include <algorithm>

#ifdef MOAB_HAVE_MPI
#include "moab/TupleList.hpp"
#include "moab/gs.hpp"
#endif

namespace moab
{

namespace
{
// One term of a run: a two-part identity (nodal: slot, element; rows: source element, target
// element with the piece index folded in by the caller) and its value.
struct RunTerm
{
    int k1, k2, k3;
    double val;
};

// Sum one DoF's (or one matrix entry's) contributions in the order given.
//
// A given identity contributes at most one term, so a repeated identity means the same term
// reached this rank twice. That is normal in ghost mode, where a boundary element is computed
// by every rank holding a copy of it, and the duplicate must be dropped rather than added
// twice. If the copies disagree, the ghost element was not computed identically on the two
// ranks -- the bit-for-bit guarantee is broken at its source, so report it instead of quietly
// keeping one.
ErrorCode sum_run( const std::vector< RunTerm >& run, const char* what, double& result )
{
    double s = 0.0;
    for( size_t i = 0; i < run.size(); ++i )
    {
        if( i && run[i].k1 == run[i - 1].k1 && run[i].k2 == run[i - 1].k2 && run[i].k3 == run[i - 1].k3 )
        {
            if( run[i].val != run[i - 1].val )
                MB_SET_ERR( MB_FAILURE, "GllRowAssembler: replicated term (" << run[i].k1 << ", " << run[i].k2 << ", " << run[i].k3
                                                                             << ") contributed different " << what
                                                                             << " values (" << run[i - 1].val << " vs "
                                                                             << run[i].val
                                                                             << "); the copies are not bitwise "
                                                                                "identical" );
            continue;  // same term seen twice (ghost copy): count it once
        }
        s += run[i].val;
    }
    result = s;
    return MB_SUCCESS;
}

// Refresh a tuple list's write pointers after growing it: TupleList::resize() reallocates the
// buffers but leaves vi_wr/vr_wr on the old memory.
#ifdef MOAB_HAVE_MPI
void grow( TupleList& tl )
{
    if( tl.get_n() == tl.get_max() )
    {
        tl.resize( std::max< unsigned >( tl.get_max() + 8, 3 * tl.get_max() / 2 ) );
        tl.enableWriteAccess();
    }
}
#endif
}  // namespace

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

    std::vector< NodalTerm > terms( m_nodal );
#ifdef MOAB_HAVE_MPI
    const int size = ( pcomm ? (int)pcomm->size() : 1 );
    if( size > 1 )
    {
        // Replicate the terms of shared DoFs to all of their sharers: every sharer needs the
        // full nodal sum locally in order to normalise its own rows.
        const int myrank = pcomm->rank();
        TupleList tl;
        tl.initialize( 4, 0, 0, 1, (unsigned)std::max< size_t >( 16, m_nodal.size() ) );
        tl.enableWriteAccess();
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
                grow( tl );
                const int n         = tl.get_n();
                tl.vi_wr[4 * n]     = dest;
                tl.vi_wr[4 * n + 1] = t.gdof;
                tl.vi_wr[4 * n + 2] = t.slot;
                tl.vi_wr[4 * n + 3] = t.egid;
                tl.vr_wr[n]         = t.val;
                tl.inc_n();
            }
        }
        ( pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
        for( unsigned i = 0; i < tl.get_n(); ++i )
            terms.push_back( { tl.vi_rd[4 * i + 1], tl.vi_rd[4 * i + 2], tl.vi_rd[4 * i + 3], tl.vr_rd[i] } );
    }
#endif

    // Canonical order: DoF, then local slot, then element GLOBAL_ID -- GenerateUniqueJacobian's
    // (i, j, k) loop order, so the sum equals TempestRemap's serial one bit for bit.
    std::sort( terms.begin(), terms.end(), []( const NodalTerm& a, const NodalTerm& b ) {
        if( a.gdof != b.gdof ) return a.gdof < b.gdof;
        if( a.slot != b.slot ) return a.slot < b.slot;
        return a.egid < b.egid;
    } );

    std::vector< RunTerm > run;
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
                run.push_back( { terms[i].slot, terms[i].egid, 0, terms[i].val } );
            double& o = out[it - dir.unique_gdofs().begin()];
            MB_CHK_ERR( sum_run( run, "nodal", o ) );
            if( red == Reduction::FirstByElement ) o = run.front().val;
            if( red == Reduction::LastByElement ) o = run.back().val;
        }
        i0 = i1;
    }
    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_MPI
ErrorCode GllRowAssembler::assemble_rows( const SharedDofDirectory& dir,
                                          ParallelComm* pcomm,
                                          std::map< int, std::vector< std::pair< int, double > > >& rows,
                                          Delivery delivery ) const
#else
ErrorCode GllRowAssembler::assemble_rows( const SharedDofDirectory& dir,
                                          std::map< int, std::vector< std::pair< int, double > > >& rows,
                                          Delivery delivery ) const
#endif
{
    rows.clear();
    std::vector< RowTerm > terms;
    terms.reserve( m_rows.size() );
#ifdef MOAB_HAVE_MPI
    const int size = ( pcomm ? (int)pcomm->size() : 1 );
    if( size > 1 )
    {
        // Ship the terms of shared DoFs to whoever assembles them: the owner alone, or every
        // other sharer (we keep our own copy in that case). Unshared DoFs stay local.
        const int myrank = pcomm->rank();
        TupleList tl;
        tl.initialize( 6, 0, 0, 1, (unsigned)std::max< size_t >( 16, m_rows.size() ) );
        tl.enableWriteAccess();
        auto ship = [&]( const RowTerm& t, int dest ) {
            grow( tl );
            const int n         = tl.get_n();
            tl.vi_wr[6 * n]     = dest;
            tl.vi_wr[6 * n + 1] = t.gdof;
            tl.vi_wr[6 * n + 2] = t.colgdof;
            tl.vi_wr[6 * n + 3] = t.cgid;
            tl.vi_wr[6 * n + 4] = t.egid;
            tl.vi_wr[6 * n + 5] = t.pidx;
            tl.vr_wr[n]         = t.val;
            tl.inc_n();
        };
        for( const RowTerm& t : m_rows )
        {
            const int iu = (int)( std::lower_bound( dir.unique_gdofs().begin(), dir.unique_gdofs().end(), t.gdof ) -
                                  dir.unique_gdofs().begin() );
            const bool known = !( iu == (int)dir.num_unique() || dir.unique_gdofs()[iu] != t.gdof );
            if( !known || !dir.is_shared( iu ) )
            {
                terms.push_back( t );
                continue;
            }
            if( delivery == Delivery::Owner )
            {
                if( dir.is_owned( iu ) )
                    terms.push_back( t );
                else
                    ship( t, dir.owner( iu ) );
            }
            else
            {
                terms.push_back( t );
                const int* sh = dir.sharers( iu );
                for( int k = 0; k < dir.num_sharers( iu ); ++k )
                    if( sh[k] != myrank ) ship( t, sh[k] );
            }
        }
        ( pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
        for( unsigned i = 0; i < tl.get_n(); ++i )
            terms.push_back( { tl.vi_rd[6 * i + 1], tl.vi_rd[6 * i + 2], tl.vi_rd[6 * i + 3], tl.vi_rd[6 * i + 4],
                               tl.vi_rd[6 * i + 5], tl.vr_rd[i] } );
    }
    else
        terms = m_rows;
#else
    (void)dir;
    (void)delivery;
    terms = m_rows;
#endif

    // Canonical order: row DoF, column DoF, then (source element, target element, piece) -- the
    // order in which the kernels walk the overlap, so an entry equals TempestRemap's serial sum
    // bit for bit and does not depend on which rank sent which term.
    std::sort( terms.begin(), terms.end(), []( const RowTerm& a, const RowTerm& b ) {
        if( a.gdof != b.gdof ) return a.gdof < b.gdof;
        if( a.colgdof != b.colgdof ) return a.colgdof < b.colgdof;
        if( a.cgid != b.cgid ) return a.cgid < b.cgid;
        if( a.egid != b.egid ) return a.egid < b.egid;
        return a.pidx < b.pidx;
    } );

    std::vector< RunTerm > run;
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
                run.push_back( { terms[j].cgid, terms[j].egid, terms[j].pidx, terms[j].val } );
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
