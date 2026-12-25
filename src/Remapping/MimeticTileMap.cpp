/** \file MimeticTileMap.cpp
 * materialize_hdiv_conforming_map_tiled: from the assembled operators to HarmonicTileSolver and back
 * (see MimeticEdgeMap.hpp and MimeticTileSolver.hpp).
 */
#include "MimeticTileSolver.hpp"
#include "moab/ErrorHandler.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace moab
{

using namespace mimetic_tiles;

namespace
{
    typedef Eigen::SparseMatrix< double, Eigen::RowMajor > RowMatrix;

    // Empty if the input is fine, else what is wrong with it.
    std::string check_input( const RankComm& comm,
                             const RawUniqueEdgeMap& raw_map,
                             const std::vector< char >& use_row,
                             const TargetIncidenceOperator& incidence,
                             const RowMatrix& divergence,
                             const std::vector< int >& divergence_target_cell_gids,
                             const ConformingMapOptions& options )
    {
        const size_t rows = raw_map.target_edge_gids.size(), cells = incidence.target_cell_gids.size();
        if( static_cast< size_t >( raw_map.weights.rows() ) != rows ||
            static_cast< size_t >( raw_map.weights.cols() ) != raw_map.source_edge_gids.size() ||
            incidence.A.cols() != raw_map.weights.rows() || divergence.cols() != raw_map.weights.cols() ||
            static_cast< size_t >( incidence.A.rows() ) != cells || divergence.rows() != incidence.A.rows() ||
            divergence_target_cell_gids != incidence.target_cell_gids ||
            !( incidence.target_cell_centers.empty() || incidence.target_cell_centers.size() == 3 * cells ) )
            return "The operators of the conforming map do not match in size or cell order";
        if( use_row.size() != rows && !( use_row.empty() && comm.size == 1 ) )
            return "The conforming map needs to know which copy of each target edge's raw row to use";
        const double tau = options.relative_truncation_tolerance;
        if( !( tau >= 0.0 ) || tau >= 1.0 ) return "relative_truncation_tolerance must satisfy 0 <= tau < 1";
        if( options.tile_cells < 1 || options.leaf_cells < 1 || options.spread_cells < 1 )
            return "The tile sizes of the conforming map must be positive";
        for( size_t i = 0; i < cells; ++i )
        {
            size_t edges = 0;
            for( RowMatrix::InnerIterator it( incidence.A, static_cast< Eigen::Index >( i ) ); it; ++it, ++edges )
                if( std::fabs( it.value() ) != 1.0 ) return "The target incidence operator has entries other than +-1";
            if( incidence.target_cell_gids[i] <= 0 || edges == 0 )
                return "Target cell " + std::to_string( incidence.target_cell_gids[i] ) +
                       " has no edges or no positive ID";
        }
        return std::string();
    }

    void append( const RowMatrix& matrix,
                 Eigen::Index row,
                 int row_gid,
                 const std::vector< int >& column_gids,
                 std::vector< MapEntry >& entries )
    {
        for( RowMatrix::InnerIterator it( matrix, row ); it; ++it )
        {
            const MapEntry e = { row_gid, column_gids[static_cast< size_t >( it.col() )], it.value() };
            entries.push_back( e );
        }
    }

    // Send every finished entry to all ranks that hold its target edge.
    void send_to_holders( const RankComm& comm, const std::vector< int >& held, std::vector< MapEntry >& entries )
    {
        if( comm.size == 1 ) return;
        std::vector< long > edges( held.begin(), held.end() );
        std::vector< int > to, from;
        for( size_t i = 0; i < edges.size(); ++i )
            to.push_back( static_cast< int >( edges[i] % comm.size ) );
        edges = comm.send( edges, to, &from );
        std::unordered_map< long, std::vector< int > > holders;
        for( size_t i = 0; i < edges.size(); ++i )
            holders[edges[i]].push_back( from[i] );
        to.clear();
        for( size_t i = 0; i < entries.size(); ++i )
            to.push_back( static_cast< int >( entries[i].row % comm.size ) );
        entries = comm.send( entries, to );
        std::vector< MapEntry > copies;
        to.clear();
        for( size_t i = 0; i < entries.size(); ++i )
        {
            const std::vector< int >& ranks = holders[entries[i].row];
            for( size_t k = 0; k < ranks.size(); ++k )
            {
                copies.push_back( entries[i] );
                to.push_back( ranks[k] );
            }
        }
        std::vector< MapEntry >().swap( entries );
        entries = comm.send( copies, to );
    }

    int position( const std::vector< int >& sorted, long gid )
    {
        return static_cast< int >( std::lower_bound( sorted.begin(), sorted.end(), gid ) - sorted.begin() );
    }
}  // namespace

ErrorCode materialize_hdiv_conforming_map_tiled(
    ParallelComm* pcomm,
    const RawUniqueEdgeMap& raw_map,
    const std::vector< char >& use_row,
    const TargetIncidenceOperator& incidence,
    const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
    const std::vector< int >& divergence_target_cell_gids,
    const ConformingMapOptions& options,
    MaterializedConformingMap& materialized )
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    const RankComm comm( pcomm );
    const std::string problem =
        check_input( comm, raw_map, use_row, incidence, divergence_operator, divergence_target_cell_gids, options );
    if( comm.any( !problem.empty() ) )
        MB_SET_ERR( MB_FAILURE,
                    ( problem.empty() ? "Another rank has invalid operators for the conforming map" : problem ) );
    const size_t rows = raw_map.target_edge_gids.size(), cells = incidence.target_cell_gids.size();
    if( comm.sum( static_cast< long >( cells ) ) == 0 )
        MB_SET_ERR( MB_FAILURE, "No target cell on any rank is covered completely by the source mesh" );

    std::vector< MapEntry > raw, divergence, edges_of_cells, finished;
    for( size_t r = 0; r < rows; ++r )
        if( use_row.empty() || use_row[r] )
            append( raw_map.weights, static_cast< Eigen::Index >( r ), raw_map.target_edge_gids[r],
                    raw_map.source_edge_gids, raw );
    for( size_t c = 0; c < cells; ++c )
    {
        const Eigen::Index row = static_cast< Eigen::Index >( c );
        append( divergence_operator, row, incidence.target_cell_gids[c], raw_map.source_edge_gids, divergence );
        append( incidence.A, row, incidence.target_cell_gids[c], raw_map.target_edge_gids, edges_of_cells );
    }
    // Use centers only if every rank has them for its cells.
    std::vector< double > centers;
    if( !comm.any( cells > 0 && incidence.target_cell_centers.empty() ) ) centers = incidence.target_cell_centers;

    TileSizes sizes;
    sizes.leaf_cells   = options.leaf_cells;
    sizes.tile_cells   = options.tile_cells;
    sizes.spread_nodes = options.spread_cells;
    ConformingMapDiagnostics diagnostics;
    {
        HarmonicTileSolver solver( comm, sizes );
        // The macros evaluate a failing call twice, which would repeat all of its messages.
        const std::vector< long > cell_gids( incidence.target_cell_gids.begin(), incidence.target_cell_gids.end() );
        ErrorCode rval = solver.build( cell_gids, centers, edges_of_cells );
        MB_CHK_SET_ERR( rval, "Failed to set up the tiles of the conforming map" );
        std::vector< MapEntry >().swap( edges_of_cells );
        rval = solver.project( raw, divergence, options, finished, diagnostics );
        MB_CHK_SET_ERR( rval, "Failed to project the columns of the conforming map" );
    }
    std::vector< MapEntry >().swap( raw );
    std::vector< MapEntry >().swap( divergence );
    send_to_holders( comm, raw_map.target_edge_gids, finished );
    if( comm.any( finished.size() > static_cast< size_t >( std::numeric_limits< int >::max() ) ) )
        MB_SET_ERR( MB_FAILURE,
                    "The conforming map has more entries on one rank than a 32-bit index supports; use more "
                    "ranks or raise ConformingMapOptions::relative_truncation_tolerance" );

    // Local rows in the raw map's order. The columns are the raw map's and any others the rows use.
    materialized                  = MaterializedConformingMap();
    materialized.target_edge_gids = raw_map.target_edge_gids;
    std::vector< int >& columns   = materialized.source_edge_gids;
    columns                       = raw_map.source_edge_gids;
    std::sort( columns.begin(), columns.end() );
    {
        std::set< int > others;
        for( size_t i = 0; i < finished.size(); ++i )
            if( !std::binary_search( columns.begin(), columns.end(), static_cast< int >( finished[i].column ) ) )
                others.insert( static_cast< int >( finished[i].column ) );
        columns.insert( columns.end(), others.begin(), others.end() );
        std::sort( columns.begin(), columns.end() );
    }
    std::vector< Eigen::Triplet< double > > triplets;
    triplets.reserve( finished.size() );
    for( size_t i = 0; i < finished.size(); ++i )
        triplets.push_back( Eigen::Triplet< double >( position( materialized.target_edge_gids, finished[i].row ),
                                                      position( columns, finished[i].column ), finished[i].value ) );
    std::vector< MapEntry >().swap( finished );
    materialized.matrix.resize( static_cast< Eigen::Index >( rows ), static_cast< Eigen::Index >( columns.size() ) );
    materialized.matrix.setFromTriplets( triplets.begin(), triplets.end() );
    materialized.matrix.makeCompressed();
    materialized.raw_nonzeros       = static_cast< size_t >( raw_map.weights.nonZeros() );
    materialized.corrected_nonzeros = static_cast< size_t >( materialized.matrix.nonZeros() );
    materialized.fill_ratio = materialized.raw_nonzeros > 0 ? static_cast< double >( materialized.corrected_nonzeros ) /
                                                                  static_cast< double >( materialized.raw_nonzeros )
                                                            : 0.0;
    materialized.estimated_bytes =
        static_cast< double >( materialized.corrected_nonzeros ) * ( sizeof( double ) + sizeof( int ) ) +
        static_cast< double >( rows + 1 ) * sizeof( int );
    materialized.diagnostics      = diagnostics;
    materialized.assembly_seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
    return MB_SUCCESS;
}

}  // namespace moab

#endif
