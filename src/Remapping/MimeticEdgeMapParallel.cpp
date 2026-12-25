/** \file MimeticEdgeMapParallel.cpp
 * What the mimetic edge map needs from other ranks before and after the H(div)-conforming projection:
 * one copy of every shared raw row, overlap areas summed over the ranks, and source edge values
 * (see MimeticEdgeMap.hpp).
 */
#include "moab/Remapping/MimeticEdgeMap.hpp"
#include "moab/ErrorHandler.hpp"

#if defined( MOAB_HAVE_EIGEN3 ) && defined( MOAB_HAVE_MPI )

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <utility>

namespace moab
{

namespace
{
    // One overlap area, or a sum of them.
    struct AreaRecord
    {
        int source_gid;
        int target_gid;
        double area;
    };

    // Send send[p] to rank p and return everything received, in rank order. T must be plain
    // data. Fails on every rank if any message is too large for MPI's int counts.
    template < typename T >
    ErrorCode exchange( MPI_Comm comm, const std::vector< std::vector< T > >& send, std::vector< T >& recv,
                        std::vector< int >* recv_rank = NULL )
    {
        const int size = static_cast< int >( send.size() );
        MPI_Datatype type;
        MPI_Type_contiguous( static_cast< int >( sizeof( T ) ), MPI_BYTE, &type );
        MPI_Type_commit( &type );
        std::vector< long long > wide_send( size ), wide_recv( size );
        for( int p = 0; p < size; ++p ) wide_send[p] = static_cast< long long >( send[p].size() );
        MPI_Alltoall( &wide_send[0], 1, MPI_LONG_LONG, &wide_recv[0], 1, MPI_LONG_LONG, comm );
        long long total[2] = { 0, 0 };
        for( int p = 0; p < size; ++p )
        {
            total[0] += wide_send[p];
            total[1] += wide_recv[p];
        }
        long long local_max = std::max( total[0], total[1] ), global_max = 0;
        MPI_Allreduce( &local_max, &global_max, 1, MPI_LONG_LONG, MPI_MAX, comm );
        if( global_max > static_cast< long long >( std::numeric_limits< int >::max() ) )
        {
            MPI_Type_free( &type );
            MB_CHK_SET_ERR( MB_FAILURE, "Mimetic edge map exchange needs " << global_max
                                                                           << " entries on one rank, beyond MPI's int "
                                                                              "counts; use more ranks" );
        }
        std::vector< int > ns( size ), nr( size ), ds( size, 0 ), dr( size, 0 );
        for( int p = 0; p < size; ++p )
        {
            ns[p] = static_cast< int >( wide_send[p] );
            nr[p] = static_cast< int >( wide_recv[p] );
            ds[p] = p > 0 ? ds[p - 1] + ns[p - 1] : 0;
            dr[p] = p > 0 ? dr[p - 1] + nr[p - 1] : 0;
        }
        std::vector< T > flat;
        flat.reserve( static_cast< size_t >( total[0] ) );
        for( int p = 0; p < size; ++p ) flat.insert( flat.end(), send[p].begin(), send[p].end() );
        recv.resize( static_cast< size_t >( total[1] ) );
        MPI_Alltoallv( flat.data(), &ns[0], &ds[0], type, recv.data(), &nr[0], &dr[0], type, comm );
        MPI_Type_free( &type );
        if( recv_rank )
        {
            recv_rank->clear();
            for( int p = 0; p < size; ++p ) recv_rank->insert( recv_rank->end(), static_cast< size_t >( nr[p] ), p );
        }
        return MB_SUCCESS;
    }

    int index_of( const std::vector< int >& sorted, int value )
    {
        const std::vector< int >::const_iterator it = std::lower_bound( sorted.begin(), sorted.end(), value );
        return it != sorted.end() && *it == value ? static_cast< int >( it - sorted.begin() ) : -1;
    }

    // One rank's copy of a target edge's raw row, for choosing which copy to use.
    struct RowCopy
    {
        int edge_gid;
        int left;
        int cell_gid;
        int position;
        double fraction;
    };
    struct RowVerdict
    {
        int position;
        int use;
        double fraction;
    };
}  // namespace

ParallelErrorSync::ParallelErrorSync( ParallelComm* pcomm )
    : comm_( pcomm && pcomm->size() > 1 ? pcomm->comm() : MPI_COMM_NULL ), open_( comm_ != MPI_COMM_NULL ),
      failed_( false )
{
}

ParallelErrorSync::~ParallelErrorSync()
{
    if( open_ ) agree( MB_FAILURE );
}

ErrorCode ParallelErrorSync::agree( ErrorCode local )
{
    if( failed_ ) return MB_FAILURE;  // MB_CHK_SET_ERR evaluates a failing call twice
    if( comm_ == MPI_COMM_NULL ) return local;
    int failed = local != MB_SUCCESS, any = 0;
    MPI_Allreduce( &failed, &any, 1, MPI_INT, MPI_MAX, comm_ );
    if( !any ) return MB_SUCCESS;
    open_   = false;  // every rank now returns an error, so nobody waits for this one again
    failed_ = true;
    return local != MB_SUCCESS ? local : MB_FAILURE;
}

ErrorCode ParallelErrorSync::finish()
{
    const ErrorCode rval = agree( MB_SUCCESS );
    open_                = false;
    return rval;
}

ErrorCode sum_overlap_areas_over_ranks( ParallelComm* pcomm,
                                        Interface* mb,
                                        const std::vector< CellOverlapRecord >& overlaps,
                                        std::map< int, double >& area_by_source_gid )
{
    if( !pcomm || !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot sum overlap areas with a null interface or ParallelComm" );
    const MPI_Comm comm = pcomm->comm();
    const int size      = static_cast< int >( pcomm->size() );
    ParallelErrorSync sync( pcomm );
    std::vector< std::vector< AreaRecord > > send( size );
    for( size_t i = 0; i < overlaps.size(); ++i )
    {
        AreaRecord a = { overlaps[i].source_cell_gid, 0, overlaps[i].overlap_area };
        MB_CHK_SET_ERR( mb->tag_get_data( mb->globalId_tag(), &overlaps[i].target_cell, 1, &a.target_gid ),
                        "Failed to read target cell ID" );
        send[a.source_gid % size].push_back( a );
    }
    MB_CHK_ERR( sync.agree( MB_SUCCESS ) );
    std::vector< AreaRecord > recv;
    std::vector< int > from;
    MB_CHK_ERR( exchange( comm, send, recv, &from ) );
    std::vector< AreaRecord > ordered( recv );
    std::sort( ordered.begin(), ordered.end(), []( const AreaRecord& a, const AreaRecord& b ) {
        if( a.source_gid != b.source_gid ) return a.source_gid < b.source_gid;
        return a.target_gid != b.target_gid ? a.target_gid < b.target_gid : a.area < b.area;
    } );
    std::map< int, double > sum;
    for( size_t i = 0; i < ordered.size(); ++i ) sum[ordered[i].source_gid] += ordered[i].area;
    for( int p = 0; p < size; ++p ) send[p].clear();
    std::set< std::pair< int, int > > answered;
    for( size_t i = 0; i < recv.size(); ++i )
        if( answered.insert( std::make_pair( from[i], recv[i].source_gid ) ).second )
        {
            const AreaRecord a = { recv[i].source_gid, 0, sum[recv[i].source_gid] };
            send[from[i]].push_back( a );
        }
    MB_CHK_ERR( exchange( comm, send, recv ) );
    area_by_source_gid.clear();
    for( size_t i = 0; i < recv.size(); ++i ) area_by_source_gid[recv[i].source_gid] = recv[i].area;
    return sync.finish();
}

ErrorCode choose_shared_target_rows( ParallelComm* pcomm,
                                     Interface* mb,
                                     const EdgeDofTopology& target_topology,
                                     RawUniqueEdgeMap& raw_map,
                                     std::vector< char >& use_row )
{
    if( !pcomm || !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot choose shared rows with a null interface or ParallelComm" );
    const MPI_Comm comm                 = pcomm->comm();
    const int size                      = static_cast< int >( pcomm->size() );
    const std::vector< EdgeDof >& edges = target_topology.edges();
    ParallelErrorSync sync( pcomm );

    // A segment that lies on a source edge takes its flux from the source cell on the left of
    // the target edge. The rank whose target cell is on that side is the one that has that
    // source cell, so its copy of the row is the one a single rank would compute.
    std::vector< RowCopy > copies( edges.size() );
    std::map< EntityHandle, int > sign;
    std::map< int, size_t > row_by_gid;
    for( size_t i = 0; i < edges.size(); ++i )
    {
        const EntityHandle* conn = NULL;
        int count                = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( edges[i].edge, conn, count ), "Failed to get target-edge connectivity" );
        sign[edges[i].edge]            = conn[0] == edges[i].low_vertex ? 1 : -1;
        row_by_gid[edges[i].global_id] = i;
        const RowCopy c = { edges[i].global_id, 0, std::numeric_limits< int >::max(), static_cast< int >( i ),
                            raw_map.target_edge_fractions[i] };
        copies[i]       = c;
    }
    const std::vector< CellEdgeIncidence >& incidences = target_topology.incidences();
    Tag gid                                            = mb->globalId_tag();
    for( size_t k = 0; k < incidences.size(); ++k )
    {
        int cell_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( gid, &incidences[k].cell, 1, &cell_gid ), "Failed to read target cell ID" );
        RowCopy& c     = copies[row_by_gid[incidences[k].edge_global_id]];
        const int left = incidences[k].orientation * sign[incidences[k].edge] > 0;
        if( left > c.left || ( left == c.left && cell_gid < c.cell_gid ) )
        {
            c.left     = left;
            c.cell_gid = cell_gid;
        }
    }

    std::vector< std::vector< RowCopy > > send( size );
    for( size_t i = 0; i < copies.size(); ++i ) send[copies[i].edge_gid % size].push_back( copies[i] );
    std::vector< RowCopy > recv;
    std::vector< int > from;
    MB_CHK_ERR( sync.agree( MB_SUCCESS ) );
    MB_CHK_ERR( exchange( comm, send, recv, &from ) );

    // Largest covered fraction first (a rank whose cell lies outside a regional source sees
    // no segment on the edge), then the left side, then the lowest cell ID.
    const double same = 1.0e-9;
    std::map< int, size_t > best;
    std::map< int, double > largest;
    for( size_t i = 0; i < recv.size(); ++i )
    {
        std::map< int, double >::iterator it =
            largest.insert( std::make_pair( recv[i].edge_gid, recv[i].fraction ) ).first;
        it->second = std::max( it->second, recv[i].fraction );
    }
    int ambiguous = 0;
    for( size_t i = 0; i < recv.size(); ++i )
    {
        const double top = largest[recv[i].edge_gid];
        if( recv[i].fraction < top - same )
        {
            if( top < 1.0 && recv[i].fraction > same ) ambiguous = recv[i].edge_gid;
            continue;
        }
        const std::pair< std::map< int, size_t >::iterator, bool > in =
            best.insert( std::make_pair( recv[i].edge_gid, i ) );
        if( in.second ) continue;
        const RowCopy& b = recv[in.first->second];
        if( recv[i].left > b.left || ( recv[i].left == b.left && recv[i].cell_gid < b.cell_gid ) )
            in.first->second = i;
    }
    if( ambiguous )
        MB_CHK_SET_ERR( MB_FAILURE, "The two ranks sharing target edge "
                                        << ambiguous << " each see a different covered part of it; not supported" );
    std::vector< std::vector< RowVerdict > > answer( size );
    for( size_t i = 0; i < recv.size(); ++i )
    {
        const RowVerdict v = { recv[i].position, best[recv[i].edge_gid] == i ? 1 : 0, largest[recv[i].edge_gid] };
        answer[from[i]].push_back( v );
    }
    std::vector< RowVerdict > verdicts;
    MB_CHK_ERR( sync.agree( MB_SUCCESS ) );
    MB_CHK_ERR( exchange( comm, answer, verdicts ) );
    use_row.assign( edges.size(), 0 );
    for( size_t i = 0; i < verdicts.size(); ++i )
    {
        use_row[static_cast< size_t >( verdicts[i].position )]                       = static_cast< char >( verdicts[i].use );
        raw_map.target_edge_fractions[static_cast< size_t >( verdicts[i].position )] = verdicts[i].fraction;
    }
    return sync.finish();
}

ErrorCode EdgeValueExchange::build( ParallelComm* pcomm,
                                    const std::vector< int >& held_gids,
                                    const std::vector< int >& needed_gids )
{
    if( !pcomm ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot plan an edge value exchange with a null ParallelComm" );
    comm_          = pcomm->comm();
    const int size = static_cast< int >( pcomm->size() );
    ParallelErrorSync sync( pcomm );

    // The rank gid % size keeps the directory entry of an edge: the lowest rank that holds it.
    typedef std::pair< int, int > IdAndPosition;
    std::vector< std::vector< int > > held( size );
    std::vector< std::vector< IdAndPosition > > ask( size );
    for( size_t i = 0; i < held_gids.size(); ++i ) held[held_gids[i] % size].push_back( held_gids[i] );
    for( size_t i = 0; i < needed_gids.size(); ++i )
        if( !std::binary_search( held_gids.begin(), held_gids.end(), needed_gids[i] ) )
            ask[needed_gids[i] % size].push_back( IdAndPosition( needed_gids[i], static_cast< int >( i ) ) );
    std::vector< int > held_here, held_from, asked_from;
    std::vector< IdAndPosition > asked;
    MB_CHK_ERR( exchange( comm_, held, held_here, &held_from ) );
    MB_CHK_ERR( exchange( comm_, ask, asked, &asked_from ) );
    std::map< int, int > provider;
    for( size_t i = 0; i < held_here.size(); ++i ) provider.insert( std::make_pair( held_here[i], held_from[i] ) );

    // Tell each provider which edge goes to which position on which rank.
    struct Order
    {
        int gid, position, rank;
    };
    std::vector< std::vector< Order > > orders( size );
    for( size_t i = 0; i < asked.size(); ++i )
    {
        const std::map< int, int >::const_iterator it = provider.find( asked[i].first );
        if( it == provider.end() ) MB_CHK_SET_ERR( MB_FAILURE, "No rank holds source edge " << asked[i].first );
        const Order o = { asked[i].first, asked[i].second, asked_from[i] };
        orders[it->second].push_back( o );
    }
    MB_CHK_SET_ERR( sync.agree( MB_SUCCESS ), "Another rank could not find a source edge" );
    std::vector< Order > mine;
    MB_CHK_ERR( exchange( comm_, orders, mine ) );
    send_index_.assign( size, std::vector< int >() );
    send_position_.assign( size, std::vector< int >() );
    for( size_t i = 0; i < mine.size(); ++i )
    {
        send_index_[mine[i].rank].push_back( index_of( held_gids, mine[i].gid ) );
        send_position_[mine[i].rank].push_back( mine[i].position );
    }
    kept_.clear();
    for( size_t i = 0; i < needed_gids.size(); ++i )
    {
        const int h = index_of( held_gids, needed_gids[i] );
        if( h >= 0 ) kept_.push_back( std::make_pair( h, static_cast< int >( i ) ) );
    }
    needed_size_ = needed_gids.size();
    return sync.finish();
}

ErrorCode EdgeValueExchange::fetch( const std::vector< double >& held_values, Eigen::VectorXd& needed_values ) const
{
    struct Value
    {
        double value;
        int position;
    };
    std::vector< std::vector< Value > > send( send_index_.size() );
    for( size_t p = 0; p < send.size(); ++p )
        for( size_t i = 0; i < send_index_[p].size(); ++i )
        {
            const Value v = { held_values[static_cast< size_t >( send_index_[p][i] )], send_position_[p][i] };
            send[p].push_back( v );
        }
    std::vector< Value > recv;
    MB_CHK_ERR( exchange( comm_, send, recv ) );
    needed_values.setZero( static_cast< Eigen::Index >( needed_size_ ) );
    for( size_t i = 0; i < kept_.size(); ++i )
        needed_values( kept_[i].second ) = held_values[static_cast< size_t >( kept_[i].first )];
    for( size_t i = 0; i < recv.size(); ++i ) needed_values( recv[i].position ) = recv[i].value;
    return MB_SUCCESS;
}

}  // namespace moab

#endif
