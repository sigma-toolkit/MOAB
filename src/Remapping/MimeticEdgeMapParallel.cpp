/** \file MimeticEdgeMapParallel.cpp
 * Several-rank version of the H(div)-conforming projection (see MimeticEdgeMap.hpp).
 *
 * The projection couples every target cell to every other one through K = A A^T, but the
 * columns of the map (one per source edge) are independent. So the columns are divided over
 * the ranks, not the rows: every rank holds the whole target incidence operator and its
 * factorization, corrects its own columns with the one-rank code, and sends the corrected
 * rows back to the ranks that hold the target edges.
 */
#include "moab/Remapping/MimeticEdgeMap.hpp"
#include "moab/ErrorHandler.hpp"

#if defined( MOAB_HAVE_EIGEN3 ) && defined( MOAB_HAVE_MPI )

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

namespace moab
{

namespace
{
    // One matrix entry in global IDs.
    struct Entry
    {
        int row;
        int col;
        double value;
    };

    bool entry_less( const Entry& a, const Entry& b )
    {
        return a.row != b.row ? a.row < b.row : a.col < b.col;
    }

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
            if( p > 0 )
            {
                ds[p] = ds[p - 1] + ns[p - 1];
                dr[p] = dr[p - 1] + nr[p - 1];
            }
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

    // Every rank gets the concatenation of all ranks' `local`, in rank order.
    ErrorCode gather_everywhere( MPI_Comm comm, const std::vector< int >& local, std::vector< int >& all,
                                 std::vector< int >& counts )
    {
        int size = 0;
        MPI_Comm_size( comm, &size );
        long long n = static_cast< long long >( local.size() ), total = 0;
        MPI_Allreduce( &n, &total, 1, MPI_LONG_LONG, MPI_SUM, comm );
        if( total > static_cast< long long >( std::numeric_limits< int >::max() ) )
            MB_CHK_SET_ERR( MB_FAILURE, "The target mesh is too large to gather on every rank" );
        counts.assign( size, 0 );
        const int mine = static_cast< int >( n );
        MPI_Allgather( &mine, 1, MPI_INT, &counts[0], 1, MPI_INT, comm );
        std::vector< int > displ( size, 0 );
        for( int p = 1; p < size; ++p ) displ[p] = displ[p - 1] + counts[p - 1];
        all.resize( static_cast< size_t >( total ) );
        MPI_Allgatherv( local.data(), mine, MPI_INT, all.data(), &counts[0], &displ[0], MPI_INT, comm );
        return MB_SUCCESS;
    }

    int index_of( const std::vector< int >& sorted, int value )
    {
        const std::vector< int >::const_iterator it = std::lower_bound( sorted.begin(), sorted.end(), value );
        return it != sorted.end() && *it == value ? static_cast< int >( it - sorted.begin() ) : -1;
    }

    void make_unique( std::vector< int >& v )
    {
        std::sort( v.begin(), v.end() );
        v.erase( std::unique( v.begin(), v.end() ), v.end() );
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
                                        const std::vector< CellOverlapRecord >& overlaps,
                                        std::map< int, double >& area_by_source_gid )
{
    if( !pcomm ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot sum overlap areas with a null ParallelComm" );
    const MPI_Comm comm = pcomm->comm();
    const int size      = static_cast< int >( pcomm->size() );
    std::map< int, double > local;
    for( size_t i = 0; i < overlaps.size(); ++i )
        local[overlaps[i].source_cell_gid] += overlaps[i].overlap_area;
    std::vector< std::vector< Entry > > send( size );
    for( std::map< int, double >::const_iterator it = local.begin(); it != local.end(); ++it )
    {
        const Entry e = { it->first, 0, it->second };
        send[it->first % size].push_back( e );
    }
    std::vector< Entry > recv;
    std::vector< int > from;
    MB_CHK_ERR( exchange( comm, send, recv, &from ) );
    std::map< int, double > sum;
    for( size_t i = 0; i < recv.size(); ++i ) sum[recv[i].row] += recv[i].value;
    for( int p = 0; p < size; ++p ) send[p].clear();
    for( size_t i = 0; i < recv.size(); ++i )
    {
        const Entry e = { recv[i].row, 0, sum[recv[i].row] };
        send[from[i]].push_back( e );
    }
    MB_CHK_ERR( exchange( comm, send, recv ) );
    area_by_source_gid.clear();
    for( size_t i = 0; i < recv.size(); ++i ) area_by_source_gid[recv[i].row] = recv[i].value;
    return MB_SUCCESS;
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

ErrorCode materialize_hdiv_conforming_map_parallel(
    ParallelComm* pcomm,
    const RawUniqueEdgeMap& raw_map,
    const std::vector< char >& use_row,
    const TargetIncidenceOperator& incidence,
    const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
    const std::vector< int >& divergence_target_cell_gids,
    const ConformingMapOptions& options,
    MaterializedConformingMap& materialized )
{
    if( !pcomm ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot build a parallel conforming map with a null ParallelComm" );
    const MPI_Comm comm = pcomm->comm();
    const int size      = static_cast< int >( pcomm->size() );
    ParallelErrorSync sync( pcomm );
    typedef Eigen::SparseMatrix< double, Eigen::RowMajor > RowMatrix;

    const size_t num_rows = raw_map.target_edge_gids.size();
    if( static_cast< size_t >( raw_map.weights.rows() ) != num_rows || use_row.size() != num_rows ||
        incidence.A.cols() != raw_map.weights.rows() || divergence_operator.cols() != raw_map.weights.cols() ||
        divergence_operator.rows() != incidence.A.rows() || divergence_target_cell_gids != incidence.target_cell_gids )
        MB_CHK_SET_ERR( MB_FAILURE, "The operators of the parallel conforming map do not match in size or cell order" );

    // Corrected entries go to the rank source_edge_gid % size, so consecutive IDs balance.
    std::vector< std::vector< Entry > > send_raw( size ), send_div( size );
    for( size_t r = 0; r < num_rows; ++r )
        if( use_row[r] )
            for( RowMatrix::InnerIterator it( raw_map.weights, static_cast< Eigen::Index >( r ) ); it; ++it )
            {
                const Entry e = { raw_map.target_edge_gids[r],
                                  raw_map.source_edge_gids[static_cast< size_t >( it.col() )], it.value() };
                send_raw[e.col % size].push_back( e );
            }
    std::vector< int > cells_flat;  // cell ID, edge count, signed edge IDs
    for( Eigen::Index c = 0; c < incidence.A.rows(); ++c )
    {
        const int cell_gid = incidence.target_cell_gids[static_cast< size_t >( c )];
        cells_flat.push_back( cell_gid );
        cells_flat.push_back( static_cast< int >( incidence.A.row( c ).nonZeros() ) );
        for( RowMatrix::InnerIterator it( incidence.A, c ); it; ++it )
            cells_flat.push_back( it.value() > 0.0 ? raw_map.target_edge_gids[static_cast< size_t >( it.col() )]
                                                   : -raw_map.target_edge_gids[static_cast< size_t >( it.col() )] );
        for( RowMatrix::InnerIterator it( divergence_operator, c ); it; ++it )
        {
            const Entry e = { cell_gid, raw_map.source_edge_gids[static_cast< size_t >( it.col() )], it.value() };
            send_div[e.col % size].push_back( e );
        }
    }
    MB_CHK_SET_ERR( sync.agree( MB_SUCCESS ), "Another rank failed while preparing the conforming projection" );

    std::vector< Entry > my_raw, my_div;
    std::vector< int > all_cells, all_edges, counts, edge_counts;
    MB_CHK_ERR( exchange( comm, send_raw, my_raw ) );
    MB_CHK_ERR( exchange( comm, send_div, my_div ) );
    MB_CHK_ERR( gather_everywhere( comm, cells_flat, all_cells, counts ) );
    MB_CHK_ERR( gather_everywhere( comm, raw_map.target_edge_gids, all_edges, edge_counts ) );
    std::vector< std::vector< Entry > >().swap( send_raw );
    std::vector< std::vector< Entry > >().swap( send_div );

    // The whole target incidence operator, with rows and columns in ID order as on one rank.
    RawUniqueEdgeMap my_map;
    my_map.target_edge_gids = all_edges;
    make_unique( my_map.target_edge_gids );
    TargetIncidenceOperator whole;
    for( size_t i = 0; i < all_cells.size(); i += 2 + static_cast< size_t >( all_cells[i + 1] ) )
        whole.target_cell_gids.push_back( all_cells[i] );
    const size_t listed = whole.target_cell_gids.size();
    make_unique( whole.target_cell_gids );
    if( whole.target_cell_gids.size() != listed )
        MB_CHK_SET_ERR( MB_FAILURE, "A target cell is held by more than one rank; remove ghost cells from the target set" );
    if( whole.target_cell_gids.empty() )
        MB_CHK_SET_ERR( MB_FAILURE, "No target cell on any rank is covered completely by the source mesh" );
    {
        std::vector< Eigen::Triplet< double > > triplets;
        for( size_t i = 0; i < all_cells.size(); i += 2 + static_cast< size_t >( all_cells[i + 1] ) )
        {
            const int row = index_of( whole.target_cell_gids, all_cells[i] );
            for( int k = 0; k < all_cells[i + 1]; ++k )
            {
                const int e = all_cells[i + 2 + static_cast< size_t >( k )];
                triplets.push_back(
                    Eigen::Triplet< double >( row, index_of( my_map.target_edge_gids, std::abs( e ) ), e > 0 ? 1.0 : -1.0 ) );
            }
        }
        whole.A.resize( static_cast< Eigen::Index >( whole.target_cell_gids.size() ),
                        static_cast< Eigen::Index >( my_map.target_edge_gids.size() ) );
        whole.A.setFromTriplets( triplets.begin(), triplets.end() );
        whole.A.makeCompressed();
    }

    // This rank's columns, corrected by the one-rank code.
    for( size_t i = 0; i < my_raw.size(); ++i ) my_map.source_edge_gids.push_back( my_raw[i].col );
    for( size_t i = 0; i < my_div.size(); ++i ) my_map.source_edge_gids.push_back( my_div[i].col );
    make_unique( my_map.source_edge_gids );
    const auto to_matrix = [&my_map]( const std::vector< Entry >& entries, const std::vector< int >& rows,
                                      RowMatrix& matrix ) {
        std::vector< Eigen::Triplet< double > > triplets;
        triplets.reserve( entries.size() );
        for( size_t i = 0; i < entries.size(); ++i )
            triplets.push_back( Eigen::Triplet< double >( index_of( rows, entries[i].row ),
                                                          index_of( my_map.source_edge_gids, entries[i].col ),
                                                          entries[i].value ) );
        matrix.resize( static_cast< Eigen::Index >( rows.size() ),
                       static_cast< Eigen::Index >( my_map.source_edge_gids.size() ) );
        matrix.setFromTriplets( triplets.begin(), triplets.end() );
        matrix.makeCompressed();
    };
    RowMatrix my_divergence;
    to_matrix( my_raw, my_map.target_edge_gids, my_map.weights );
    to_matrix( my_div, whole.target_cell_gids, my_divergence );
    std::vector< Entry >().swap( my_raw );
    std::vector< Entry >().swap( my_div );
    MaterializedConformingMap mine;
    MB_CHK_SET_ERR( materialize_hdiv_conforming_map( my_map, whole, Eigen::VectorXd::Ones( whole.A.cols() ),
                                                     my_divergence, whole.target_cell_gids, options, mine ),
                    "Failed to correct this rank's columns of the conforming map" );

    // Return every corrected row to each rank that holds its target edge, so that all copies
    // of a shared row are the same numbers.
    std::vector< std::vector< Entry > > send_rows( size );
    for( int p = 0, i = 0; p < size; ++p )
        for( const int end = i + edge_counts[p]; i < end; ++i )
        {
            const int row = index_of( my_map.target_edge_gids, all_edges[static_cast< size_t >( i )] );
            for( RowMatrix::InnerIterator it( mine.matrix, row ); it; ++it )
            {
                const Entry e = { all_edges[static_cast< size_t >( i )],
                                  my_map.source_edge_gids[static_cast< size_t >( it.col() )], it.value() };
                send_rows[p].push_back( e );
            }
        }
    MB_CHK_SET_ERR( sync.agree( MB_SUCCESS ), "Another rank failed in the conforming projection" );
    std::vector< Entry > rows;
    MB_CHK_ERR( exchange( comm, send_rows, rows ) );
    std::vector< std::vector< Entry > >().swap( send_rows );
    std::sort( rows.begin(), rows.end(), entry_less );

    // Local rows in the raw map's order. The projection reaches past this rank's covering
    // mesh, so the columns are the covering mesh's source edges and any others the rows use.
    materialized                  = MaterializedConformingMap();
    materialized.target_edge_gids = raw_map.target_edge_gids;
    materialized.source_edge_gids = raw_map.source_edge_gids;
    for( size_t i = 0; i < rows.size(); ++i ) materialized.source_edge_gids.push_back( rows[i].col );
    make_unique( materialized.source_edge_gids );
    std::vector< Eigen::Triplet< double > > triplets;
    triplets.reserve( rows.size() );
    for( size_t i = 0; i < rows.size(); ++i )
        triplets.push_back( Eigen::Triplet< double >( index_of( materialized.target_edge_gids, rows[i].row ),
                                                      index_of( materialized.source_edge_gids, rows[i].col ),
                                                      rows[i].value ) );
    materialized.matrix.resize( static_cast< Eigen::Index >( num_rows ),
                                static_cast< Eigen::Index >( materialized.source_edge_gids.size() ) );
    materialized.matrix.setFromTriplets( triplets.begin(), triplets.end() );
    materialized.matrix.makeCompressed();
    materialized.raw_nonzeros       = static_cast< size_t >( raw_map.weights.nonZeros() );
    materialized.corrected_nonzeros = static_cast< size_t >( materialized.matrix.nonZeros() );
    materialized.fill_ratio =
        materialized.raw_nonzeros > 0
            ? static_cast< double >( materialized.corrected_nonzeros ) / static_cast< double >( materialized.raw_nonzeros )
            : 0.0;
    materialized.estimated_bytes =
        static_cast< double >( materialized.corrected_nonzeros ) * ( sizeof( double ) + sizeof( int ) ) +
        static_cast< double >( num_rows + 1 ) * sizeof( int );

    // Diagnostics over all columns of all ranks.
    ConformingMapDiagnostics& d = mine.diagnostics;
    const double columns        = static_cast< double >( my_map.source_edge_gids.size() );
    double sums[2]              = { columns, columns * d.mean_entries_per_column };
    double least = columns > 0.0 ? static_cast< double >( d.min_entries_per_column ) : std::numeric_limits< double >::max();
    double most[8] = { static_cast< double >( d.max_entries_per_column ),
                       d.max_truncation_drop,
                       d.max_reprojection_correction,
                       d.max_conservation_residual,
                       d.max_compatibility_residual,
                       d.factorization_seconds,
                       d.correction_seconds,
                       mine.assembly_seconds };
    MPI_Allreduce( MPI_IN_PLACE, sums, 2, MPI_DOUBLE, MPI_SUM, comm );
    MPI_Allreduce( MPI_IN_PLACE, &least, 1, MPI_DOUBLE, MPI_MIN, comm );
    MPI_Allreduce( MPI_IN_PLACE, most, 8, MPI_DOUBLE, MPI_MAX, comm );
    d.mean_entries_per_column     = sums[0] > 0.0 ? sums[1] / sums[0] : 0.0;
    d.min_entries_per_column      = sums[0] > 0.0 ? static_cast< size_t >( least ) : 0;
    d.max_entries_per_column      = static_cast< size_t >( most[0] );
    d.max_truncation_drop         = most[1];
    d.max_reprojection_correction = most[2];
    d.max_conservation_residual   = most[3];
    d.max_compatibility_residual  = most[4];
    d.factorization_seconds       = most[5];
    d.correction_seconds          = most[6];
    materialized.assembly_seconds = most[7];
    materialized.diagnostics      = d;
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
