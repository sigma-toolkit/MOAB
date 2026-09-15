#include "moab/earthsystem/remapping/SharedDofDirectory.hpp"

#include "moab/ErrorHandler.hpp"

#include <algorithm>
#include <array>
#include <numeric>

#ifdef MOAB_HAVE_MPI
#include "moab/TupleList.hpp"
#include "moab/gs.hpp"
#endif

namespace moab
{

#ifdef MOAB_HAVE_MPI
ErrorCode SharedDofDirectory::build( const std::vector< int >& gdofs, ParallelComm* pcomm )
#else
ErrorCode SharedDofDirectory::build( const std::vector< int >& gdofs )
#endif
{
    m_unique_gdofs.clear();
    m_slot_to_unique.assign( gdofs.size(), -1 );
    m_owner.clear();
    m_sharer_begin.clear();
    m_sharers.clear();
    m_rank = 0;
    m_size = 1;

    // Collapse local duplicates: a CGLL node appears once per element containing it.
    {
        std::vector< int > sorted( gdofs );
        std::sort( sorted.begin(), sorted.end() );
        sorted.erase( std::unique( sorted.begin(), sorted.end() ), sorted.end() );
        m_unique_gdofs.swap( sorted );
    }
    const size_t nu = m_unique_gdofs.size();
    for( size_t i = 0; i < gdofs.size(); ++i )
        m_slot_to_unique[i] =
            (int)( std::lower_bound( m_unique_gdofs.begin(), m_unique_gdofs.end(), gdofs[i] ) - m_unique_gdofs.begin() );

#ifdef MOAB_HAVE_MPI
    if( pcomm ) m_rank = pcomm->rank(), m_size = pcomm->size();
#endif

    if( m_size == 1 )
    {
        // Serial: every DoF is owned and unshared. Same code path shape as parallel so callers
        // never branch on the rank count.
        m_owner.assign( nu, 0 );
        m_sharer_begin.resize( nu + 1 );
        m_sharers.assign( nu, 0 );
        std::iota( m_sharer_begin.begin(), m_sharer_begin.end(), 0 );
        m_num_owned       = nu;
        m_global_num_dofs = (long)nu;
        return MB_SUCCESS;
    }

#ifdef MOAB_HAVE_MPI
    // Directory rank of a global id: trivial range partition of [0, maxdof]. The partition only
    // has to be a function of the id, so every rank asking about the same id reaches the same
    // directory rank; balance is incidental and good enough for contiguous DoF numbering.
    int localmax = ( nu ? m_unique_gdofs.back() : -1 );
    int maxdof   = -1;
    MPI_Allreduce( &localmax, &maxdof, 1, MPI_INT, MPI_MAX, pcomm->comm() );
    const int per_task = std::max( 1, ( maxdof + 1 + m_size - 1 ) / m_size );
    auto dir_rank      = [&]( int gdof ) { return std::min( m_size - 1, gdof / per_task ); };

    // Round 1: announce (gdof, rank) to the directory rank.
    TupleList tl;
    tl.initialize( 3, 0, 0, 0, (int)nu );  // to_proc, gdof, owner-candidate (the sender)
    tl.enableWriteAccess();
    for( size_t i = 0; i < nu; ++i )
    {
        const int n         = tl.get_n();
        tl.vi_wr[3 * n]     = dir_rank( m_unique_gdofs[i] );
        tl.vi_wr[3 * n + 1] = m_unique_gdofs[i];
        tl.vi_wr[3 * n + 2] = m_rank;
        tl.inc_n();
    }
    ( pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );

    // Group the announcements by gdof. The sort is done here rather than with TupleList::sort so
    // the ordering is explicitly (gdof, rank) and does not depend on that routine's stability:
    // the sharer lists come out ascending and the owner is the first entry of each run, whatever
    // order the messages arrived in.
    std::vector< std::pair< int, int > > announced( tl.get_n() );  // (gdof, rank)
    for( unsigned i = 0; i < tl.get_n(); ++i )
        announced[i] = std::make_pair( tl.vi_rd[3 * i + 1], tl.vi_rd[3 * i + 2] );
    std::sort( announced.begin(), announced.end() );

    // Round 2: reply to every sharer of an id with (gdof, owner, one sharer) -- one tuple per
    // ordered pair within the group, which is how each rank learns the whole list. Groups are
    // small (at most 4 ranks around a CGLL corner), so the quadratic term is a few tuples.
    TupleList reply;
    reply.initialize( 4, 0, 0, 0, (unsigned)std::max< size_t >( 16, announced.size() ) );
    reply.enableWriteAccess();
    size_t i0 = 0;
    while( i0 < announced.size() )
    {
        size_t i1 = i0;
        while( i1 < announced.size() && announced[i1].first == announced[i0].first )
            i1++;
        const int gdof  = announced[i0].first;
        const int owner = announced[i0].second;  // minimum rank of the group
        for( size_t a = i0; a < i1; ++a )
            for( size_t b = i0; b < i1; ++b )
            {
                if( reply.get_n() == reply.get_max() )
                {
                    reply.resize( std::max< unsigned >( reply.get_max() + 8, 3 * reply.get_max() / 2 ) );
                    // resize() reallocates the buffers but leaves the *_wr pointers on the old memory
                    reply.enableWriteAccess();
                }
                const int n            = reply.get_n();
                reply.vi_wr[4 * n]     = announced[a].second;  // to that sharer
                reply.vi_wr[4 * n + 1] = gdof;
                reply.vi_wr[4 * n + 2] = owner;
                reply.vi_wr[4 * n + 3] = announced[b].second;  // one of its co-sharers
                reply.inc_n();
            }
        i0 = i1;
    }
    ( pcomm->proc_config().crystal_router() )->gs_transfer( 1, reply, 0 );

    // Unpack into CSR form indexed by the local unique-id list, sorted by (gdof, sharer).
    std::vector< std::array< int, 3 > > rep( reply.get_n() );  // (gdof, sharer, owner)
    for( unsigned i = 0; i < reply.get_n(); ++i )
        rep[i] = { reply.vi_rd[4 * i + 1], reply.vi_rd[4 * i + 3], reply.vi_rd[4 * i + 2] };
    std::sort( rep.begin(), rep.end() );

    m_owner.assign( nu, m_rank );
    m_sharer_begin.assign( nu + 1, 0 );
    std::vector< int > count( nu, 0 );
    std::vector< int > rep_iu( rep.size(), -1 );
    for( size_t i = 0; i < rep.size(); ++i )
    {
        auto it = std::lower_bound( m_unique_gdofs.begin(), m_unique_gdofs.end(), rep[i][0] );
        if( it == m_unique_gdofs.end() || *it != rep[i][0] ) continue;  // not ours: ignore
        const size_t iu = it - m_unique_gdofs.begin();
        rep_iu[i]       = (int)iu;
        count[iu]++;
        m_owner[iu] = rep[i][2];
    }
    for( size_t i = 0; i < nu; ++i )
        m_sharer_begin[i + 1] = m_sharer_begin[i] + count[i];
    m_sharers.assign( m_sharer_begin[nu], -1 );
    std::vector< int > fill( nu, 0 );
    for( size_t i = 0; i < rep.size(); ++i )
    {
        if( rep_iu[i] < 0 ) continue;
        const int iu                               = rep_iu[i];
        m_sharers[m_sharer_begin[iu] + fill[iu]++] = rep[i][1];
    }

    m_num_owned = 0;
    for( size_t i = 0; i < nu; ++i )
        if( m_owner[i] == m_rank ) m_num_owned++;
    long owned = (long)m_num_owned;
    MPI_Allreduce( &owned, &m_global_num_dofs, 1, MPI_LONG, MPI_SUM, pcomm->comm() );
#endif

    return MB_SUCCESS;
}

}  // namespace moab
