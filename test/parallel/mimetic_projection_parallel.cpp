/** \file mimetic_projection_parallel.cpp
 * materialize_hdiv_conforming_map_tiled on any number of ranks, against itself on one rank and against
 * the projection with one full factor.
 *
 * The operators are made up directly (no mesh): a grid of quad cells, closed like a torus or open,
 * with a pseudo-random raw map. Every rank also builds the whole problem and solves it alone. That
 * must give the same bits, and materialize_hdiv_conforming_map the same map to round-off.
 */
#include "moab/MOABConfig.h"
#include "TestUtil.hpp"

#include <mpi.h>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

#ifdef MOAB_HAVE_EIGEN3
#include "moab/Core.hpp"
#include "moab/ParallelComm.hpp"
#include "moab/Remapping/MimeticEdgeMap.hpp"

using namespace moab;

namespace
{
typedef Eigen::SparseMatrix< double, Eigen::RowMajor > RowMatrix;
typedef Eigen::Triplet< double > Entry;

const int GRID = 12, SOURCE_EDGES = 37;
int rank = 0, size = 1;
ParallelComm* pcomm = NULL;

int next_random( unsigned& state )
{
    state = state * 1103515245u + 12345u;
    return static_cast< int >( ( state >> 16 ) & 0x7fff );
}

// Rows and columns are listed by global ID; row i of `A`, `D`, `G` belongs to entry i of its list.
struct Problem
{
    std::vector< int > cells, target_edges, source_edges;
    std::vector< double > centers;
    RowMatrix A, D, G;
    std::vector< char > use_row;
};

RowMatrix select_rows( const RowMatrix& in, const std::vector< int >& rows, const std::vector< int >* columns )
{
    std::map< int, int > column;
    if( columns )
        for( size_t i = 0; i < columns->size(); ++i ) column[( *columns )[i]] = static_cast< int >( i );
    std::vector< Entry > entries;
    for( size_t r = 0; r < rows.size(); ++r )
        for( RowMatrix::InnerIterator it( in, rows[r] ); it; ++it )
            entries.push_back( Entry( static_cast< int >( r ),
                                      columns ? column[static_cast< int >( it.col() )] : static_cast< int >( it.col() ),
                                      it.value() ) );
    RowMatrix out( static_cast< Eigen::Index >( rows.size() ),
                   columns ? static_cast< Eigen::Index >( columns->size() ) : in.cols() );
    out.setFromTriplets( entries.begin(), entries.end() );
    return out;
}

Problem whole_problem( bool closed )
{
    Problem p;
    std::vector< Entry > a, d, g;
    const int cells = GRID * GRID, edges = 2 * GRID * ( GRID + 1 );
    for( int j = 0; j < GRID; ++j )
        for( int i = 0; i < GRID; ++i )
        {
            const int c     = j * GRID + i;
            const int right = closed ? ( i + 1 ) % GRID : i + 1, top = closed ? ( j + 1 ) % GRID : j + 1;
            a.push_back( Entry( c, j * ( GRID + 1 ) + i, -1.0 ) );
            a.push_back( Entry( c, j * ( GRID + 1 ) + right, 1.0 ) );
            a.push_back( Entry( c, GRID * ( GRID + 1 ) + i * ( GRID + 1 ) + j, -1.0 ) );
            a.push_back( Entry( c, GRID * ( GRID + 1 ) + i * ( GRID + 1 ) + top, 1.0 ) );
        }
    unsigned state = 7;
    std::map< std::pair< int, int >, double > values;
    for( int s = 0; s < SOURCE_EDGES; ++s )
    {
        // A divergence that sums to zero over two neighbouring cells, and a raw map near them.
        const int c = next_random( state ) % ( cells - 1 ), other = c % GRID == GRID - 1 ? c - 1 : c + 1;
        const double v = 1.0 / ( 3 + next_random( state ) % 50 );
        d.push_back( Entry( c, s, v ) );
        d.push_back( Entry( other, s, -v ) );
        for( size_t k = 4 * static_cast< size_t >( c ); k < 4 * static_cast< size_t >( c ) + 4; ++k )
            values[std::make_pair( a[k].col(), s )] = next_random( state ) / 32768.0 - 0.5;
    }
    for( std::map< std::pair< int, int >, double >::const_iterator it = values.begin(); it != values.end(); ++it )
        g.push_back( Entry( it->first.first, it->first.second, it->second ) );
    RowMatrix all( cells, edges );
    all.setFromTriplets( a.begin(), a.end() );
    p.D.resize( cells, SOURCE_EDGES );
    p.D.setFromTriplets( d.begin(), d.end() );
    RowMatrix raw( edges, SOURCE_EDGES );
    raw.setFromTriplets( g.begin(), g.end() );

    // Merge a row of quads into one cell with 18 edges: the edges inside it get no cell.
    std::vector< int > merged( cells ), cell_rows;
    for( int c = 0; c < cells; ++c )
    {
        merged[c] = c / GRID == 5 && c % GRID > 2 && c % GRID < 10 ? 5 * GRID + 2 : c;
        if( merged[c] == c ) cell_rows.push_back( c );
    }
    std::map< int, int > sides;  // edge to sum of merged cell + 1, with sign
    for( size_t k = 0; k < a.size(); ++k ) sides[a[k].col()] += static_cast< int >( a[k].value() ) * ( merged[a[k].row()] + 1 );
    std::vector< Entry > outer, moved;
    for( size_t k = 0; k < a.size(); ++k )
        if( sides[a[k].col()] != 0 ) outer.push_back( Entry( merged[a[k].row()], a[k].col(), a[k].value() ) );
    for( size_t k = 0; k < d.size(); ++k ) moved.push_back( Entry( merged[d[k].row()], d[k].col(), d[k].value() ) );
    a.swap( outer );
    all.setFromTriplets( a.begin(), a.end() );
    p.D.setFromTriplets( moved.begin(), moved.end() );
    p.D = select_rows( p.D, cell_rows, NULL );

    // A closed grid does not use the last line of edges; list only edges that bound a cell.
    std::set< int > used;
    for( size_t k = 0; k < a.size(); ++k ) used.insert( a[k].col() );
    const std::vector< int > edge_rows( used.begin(), used.end() );
    p.A = select_rows( all, cell_rows, &edge_rows );
    p.G = select_rows( raw, edge_rows, NULL );
    for( size_t c = 0; c < cell_rows.size(); ++c )
    {
        p.cells.push_back( 2 * cell_rows[c] + 5 );
        p.centers.push_back( 1.0 );
        p.centers.push_back( ( cell_rows[c] % GRID - 0.5 * GRID ) / GRID );
        p.centers.push_back( ( cell_rows[c] / GRID - 0.5 * GRID ) / GRID );
    }
    for( size_t e = 0; e < edge_rows.size(); ++e ) p.target_edges.push_back( 3 * edge_rows[e] + 1 );
    for( int s = 0; s < SOURCE_EDGES; ++s ) p.source_edges.push_back( 2 * s + 9 );
    p.use_row.assign( edge_rows.size(), 1 );
    return p;
}

// The cells of this rank with all their edges. With more than two ranks, rank 1 holds nothing.
Problem my_part( const Problem& all )
{
    const int parts = size > 2 ? size - 1 : size;
    std::vector< int > part( all.cells.size() ), lowest( all.target_edges.size(), size );
    for( size_t c = 0; c < part.size(); ++c )
    {
        part[c] = static_cast< int >( ( c * 7 / 5 ) % part.size() ) * parts / static_cast< int >( part.size() );
        if( size > 2 && part[c] >= 1 ) ++part[c];
        for( RowMatrix::InnerIterator it( all.A, static_cast< Eigen::Index >( c ) ); it; ++it )
            lowest[it.col()] = std::min( lowest[it.col()], part[c] );
    }
    std::vector< int > cell_rows;
    std::set< int > edges;
    for( size_t c = 0; c < part.size(); ++c )
        if( part[c] == rank )
        {
            cell_rows.push_back( static_cast< int >( c ) );
            for( RowMatrix::InnerIterator it( all.A, static_cast< Eigen::Index >( c ) ); it; ++it )
                edges.insert( static_cast< int >( it.col() ) );
        }
    const std::vector< int > edge_rows( edges.begin(), edges.end() );
    // This rank's source columns are only those its rows use, as with a covering mesh.
    std::set< int > columns;
    for( size_t e = 0; e < edge_rows.size(); ++e )
        for( RowMatrix::InnerIterator it( all.G, edge_rows[e] ); it; ++it ) columns.insert( static_cast< int >( it.col() ) );
    for( size_t c = 0; c < cell_rows.size(); ++c )
        for( RowMatrix::InnerIterator it( all.D, cell_rows[c] ); it; ++it ) columns.insert( static_cast< int >( it.col() ) );
    const std::vector< int > column_list( columns.begin(), columns.end() );

    Problem p;
    p.A = select_rows( all.A, cell_rows, &edge_rows );
    p.D = select_rows( all.D, cell_rows, &column_list );
    p.G = select_rows( all.G, edge_rows, &column_list );
    for( size_t c = 0; c < cell_rows.size(); ++c )
    {
        p.cells.push_back( all.cells[cell_rows[c]] );
        for( int k = 0; k < 3; ++k ) p.centers.push_back( all.centers[3 * cell_rows[c] + k] );
    }
    for( size_t e = 0; e < edge_rows.size(); ++e )
    {
        p.target_edges.push_back( all.target_edges[edge_rows[e]] );
        p.use_row.push_back( lowest[edge_rows[e]] == rank );
    }
    for( size_t s = 0; s < column_list.size(); ++s ) p.source_edges.push_back( all.source_edges[column_list[s]] );
    return p;
}

RawUniqueEdgeMap raw_of( const Problem& p )
{
    RawUniqueEdgeMap raw;
    raw.weights          = p.G;
    raw.target_edge_gids = p.target_edges;
    raw.source_edge_gids = p.source_edges;
    raw.target_edge_fractions.assign( p.target_edges.size(), 1.0 );
    return raw;
}

TargetIncidenceOperator incidence_of( const Problem& p, bool centers )
{
    TargetIncidenceOperator incidence;
    incidence.A                = p.A;
    incidence.target_cell_gids = p.cells;
    if( centers ) incidence.target_cell_centers = p.centers;
    return incidence;
}

std::map< int, double > row_of( const MaterializedConformingMap& map, int target_edge )
{
    std::map< int, double > row;
    const size_t r =
        std::lower_bound( map.target_edge_gids.begin(), map.target_edge_gids.end(), target_edge ) - map.target_edge_gids.begin();
    for( RowMatrix::InnerIterator it( map.matrix, static_cast< Eigen::Index >( r ) ); it; ++it )
        row[map.source_edge_gids[it.col()]] = it.value();
    return row;
}

void compare_with_one_rank( bool closed, double truncation, bool centers, int spread_cells )
{
    const Problem all = whole_problem( closed ), mine = my_part( all );
    ConformingMapOptions options;
    options.relative_truncation_tolerance = truncation;
    options.tile_cells                    = 20;
    options.leaf_cells                    = 4;

    MaterializedConformingMap factored, expected, found;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_of( all ), incidence_of( all, centers ),
                                                Eigen::VectorXd::Ones( all.A.cols() ), all.D, all.cells, options, factored ) );
    ErrorCode rval = materialize_hdiv_conforming_map_tiled( NULL, raw_of( all ), std::vector< char >(),
                                                            incidence_of( all, centers ), all.D, all.cells, options, expected );
    CHECK_ERR( rval );
    options.spread_cells = spread_cells;  // must not change a bit
    rval = materialize_hdiv_conforming_map_tiled( pcomm, raw_of( mine ), mine.use_row, incidence_of( mine, centers ), mine.D,
                                                  mine.cells, options, found );
    CHECK_ERR( rval );
    if( truncation > 0.0 ) CHECK( expected.matrix.nonZeros() < expected.matrix.rows() * expected.matrix.cols() );
    const ConformingMapDiagnostics &f = factored.diagnostics, &e = expected.diagnostics, &d = found.diagnostics;
    CHECK( e.max_conservation_residual < 1.0e-13 );
    CHECK( e.max_conservation_residual == d.max_conservation_residual );
    CHECK( e.max_truncation_drop == d.max_truncation_drop );
    CHECK( e.max_reprojection_correction == d.max_reprojection_correction );
    CHECK_REAL_EQUAL( f.max_truncation_drop, e.max_truncation_drop, 1.0e-7 );
    CHECK_REAL_EQUAL( f.max_reprojection_correction, e.max_reprojection_correction, 1.0e-12 );
    CHECK_EQUAL( e.max_entries_per_column, d.max_entries_per_column );
    CHECK_EQUAL( e.min_entries_per_column, d.min_entries_per_column );
    CHECK_EQUAL( f.schur_components, d.schur_components );
    CHECK_EQUAL( f.schur_singular_components, d.schur_singular_components );
    CHECK_EQUAL( closed ? 1 : 0, d.schur_singular_components );
    for( size_t i = 0; i < all.target_edges.size(); ++i )
    {
        std::map< int, double > want = row_of( factored, all.target_edges[i] ), got = row_of( expected, all.target_edges[i] );
        for( size_t j = 0; j < all.source_edges.size(); ++j )
            CHECK_REAL_EQUAL( want[all.source_edges[j]], got[all.source_edges[j]], 1.0e-14 );
    }

    CHECK( found.target_edge_gids == mine.target_edges );
    for( size_t i = 0; i < mine.target_edges.size(); ++i )  // equal in every bit
        CHECK( row_of( expected, mine.target_edges[i] ) == row_of( found, mine.target_edges[i] ) );

    // The rows reach columns this rank does not hold; their values come from other ranks.
    EdgeValueExchange exchange;
    CHECK_ERR( exchange.build( pcomm, mine.source_edges, found.source_edge_gids ) );
    std::vector< double > held;
    for( size_t s = 0; s < mine.source_edges.size(); ++s ) held.push_back( 0.5 * mine.source_edges[s] );
    Eigen::VectorXd values;
    CHECK_ERR( exchange.fetch( held, values ) );
    CHECK_EQUAL( found.source_edge_gids.size(), static_cast< size_t >( values.size() ) );
    for( Eigen::Index s = 0; s < values.size(); ++s ) CHECK( 0.5 * found.source_edge_gids[s] == values( s ) );
}
}  // namespace

void test_closed_target() { compare_with_one_rank( true, 0.0, true, 1000 ); }
void test_open_target() { compare_with_one_rank( false, 0.0, true, 1000 ); }
void test_closed_target_truncated() { compare_with_one_rank( true, 2.0e-2, true, 1000 ); }
void test_open_target_truncated() { compare_with_one_rank( false, 2.0e-2, true, 1000 ); }
void test_without_centers()
{
    compare_with_one_rank( true, 2.0e-2, false, 1000 );
    compare_with_one_rank( false, 0.0, false, 1000 );
}
// Dense systems divided over the ranks: all of them, then only the larger ones.
void test_spread_systems()
{
    for( int spread_cells = 1; spread_cells < 100; spread_cells *= 6 )
    {
        compare_with_one_rank( true, 2.0e-2, true, spread_cells );
        compare_with_one_rank( false, 2.0e-2, true, spread_cells );
        compare_with_one_rank( true, 0.0, true, spread_cells );
    }
}

// Every rank must return when one rank fails, whether in its own input, in its part of the tree or in its own columns.
void test_error_on_one_rank_reaches_all()
{
    const Problem all = whole_problem( true );
    for( int kind = 0; kind < 5; ++kind )
    {
        Problem mine = my_part( all );
        ConformingMapOptions options;
        options.relative_truncation_tolerance = kind == 1 ? 2.0e-2 : 0.0;
        if( kind == 0 && rank == size - 1 ) mine.use_row.push_back( 1 );
        // Source edge 9 loses half of its divergence: only the rank that corrects it notices.
        for( Eigen::Index c = 0; c < mine.D.rows() && ( kind == 1 || kind == 2 ); ++c )
            for( RowMatrix::InnerIterator it( mine.D, c ); it; ++it )
                if( mine.source_edges[it.col()] == 9 && it.value() < 0.0 ) it.valueRef() = 0.0;
        // A cell that traverses one of its edges in the wrong direction.
        if( kind == 3 && rank == 0 ) mine.A.valuePtr()[0] = -mine.A.valuePtr()[0];
        // A cell held twice, as a ghost cell would be.
        if( kind == 4 && size > 1 ) mine = rank == 0 || rank == size - 1 ? all : mine;
        MaterializedConformingMap found;
        const ErrorCode rval = materialize_hdiv_conforming_map_tiled( pcomm, raw_of( mine ), mine.use_row,
                                                                      incidence_of( mine, true ), mine.D, mine.cells, options, found );
        CHECK( MB_SUCCESS != rval || ( kind == 4 && size == 1 ) );
    }
}

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    pcomm = new ParallelComm( new Core, MPI_COMM_WORLD );  // not deleted: that would call MPI after MPI_Finalize
    int failures = 0, total = 0;
    failures += RUN_TEST( test_closed_target );
    failures += RUN_TEST( test_open_target );
    failures += RUN_TEST( test_closed_target_truncated );
    failures += RUN_TEST( test_open_target_truncated );
    failures += RUN_TEST( test_without_centers );
    failures += RUN_TEST( test_spread_systems );
    failures += RUN_TEST( test_error_on_one_rank_reaches_all );
    MPI_Allreduce( &failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
    MPI_Finalize();
    return total;
}
#else
int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    MPI_Finalize();
    return 0;
}
#endif
