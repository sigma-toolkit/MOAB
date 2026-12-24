/** \file mimetic_projection_parallel.cpp
 * materialize_hdiv_conforming_map_parallel against the one-rank projection, on any number of ranks.
 *
 * The operators are made up directly (no mesh): a grid of quad cells, closed like a torus or open,
 * with a pseudo-random raw map. Every rank also builds the whole problem and solves it with
 * materialize_hdiv_conforming_map, and the two results must be equal in every bit.
 */
#include "moab/MOABConfig.h"
#include "TestUtil.hpp"

#include <mpi.h>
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

    // A closed grid does not use the last line of edges; list only edges that bound a cell.
    std::set< int > used;
    for( size_t k = 0; k < a.size(); ++k ) used.insert( a[k].col() );
    const std::vector< int > edge_rows( used.begin(), used.end() );
    std::vector< int > cell_rows( cells );
    for( int c = 0; c < cells; ++c ) cell_rows[c] = c;
    p.A = select_rows( all, cell_rows, &edge_rows );
    p.G = select_rows( raw, edge_rows, NULL );
    for( int c = 0; c < cells; ++c ) p.cells.push_back( 2 * c + 5 );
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
    for( size_t c = 0; c < cell_rows.size(); ++c ) p.cells.push_back( all.cells[cell_rows[c]] );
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

void compare_with_one_rank( bool closed, double truncation )
{
    const Problem all = whole_problem( closed ), mine = my_part( all );
    ConformingMapOptions options;
    options.relative_truncation_tolerance = truncation;

    TargetIncidenceOperator incidence;
    incidence.A                = all.A;
    incidence.target_cell_gids = all.cells;
    MaterializedConformingMap expected, found;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_of( all ), incidence, Eigen::VectorXd::Ones( all.A.cols() ), all.D,
                                                all.cells, options, expected ) );
    incidence.A                = mine.A;
    incidence.target_cell_gids = mine.cells;
    const ErrorCode rval = materialize_hdiv_conforming_map_parallel( pcomm, raw_of( mine ), mine.use_row, incidence, mine.D,
                                                                     mine.cells, options, found );
    CHECK_ERR( rval );
    if( truncation > 0.0 ) CHECK( expected.matrix.nonZeros() < expected.matrix.rows() * expected.matrix.cols() );
    CHECK( expected.diagnostics.max_conservation_residual < 1.0e-13 );
    CHECK( expected.diagnostics.max_conservation_residual == found.diagnostics.max_conservation_residual );
    CHECK_EQUAL( expected.diagnostics.max_entries_per_column, found.diagnostics.max_entries_per_column );

    CHECK( found.target_edge_gids == mine.target_edges );
    std::map< int, int > row_of;
    for( size_t e = 0; e < all.target_edges.size(); ++e ) row_of[all.target_edges[e]] = static_cast< int >( e );
    for( size_t e = 0; e < mine.target_edges.size(); ++e )
    {
        std::map< int, double > want, got;
        for( RowMatrix::InnerIterator it( expected.matrix, row_of[mine.target_edges[e]] ); it; ++it )
            want[expected.source_edge_gids[it.col()]] = it.value();
        for( RowMatrix::InnerIterator it( found.matrix, static_cast< Eigen::Index >( e ) ); it; ++it )
            got[found.source_edge_gids[it.col()]] = it.value();
        CHECK( want == got );  // equal in every bit
    }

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

void test_closed_target() { compare_with_one_rank( true, 0.0 ); }
void test_open_target() { compare_with_one_rank( false, 0.0 ); }
void test_closed_target_truncated() { compare_with_one_rank( true, 2.0e-2 ); }
void test_open_target_truncated() { compare_with_one_rank( false, 2.0e-2 ); }

// Every rank must return when one rank fails, before its first exchange or in its own columns.
void test_error_on_one_rank_reaches_all()
{
    const Problem all = whole_problem( true );
    for( int kind = 0; kind < 2; ++kind )
    {
        Problem mine = my_part( all );
        if( kind == 0 && rank == size - 1 ) mine.use_row.push_back( 1 );
        ConformingMapOptions options;
        // Source edge 9 loses half of its divergence: only the rank that corrects it notices.
        options.relative_truncation_tolerance = kind == 1 ? 2.0e-2 : 0.0;
        if( kind == 1 )
        {
            options.apply_closed_sphere_projection = false;
            for( Eigen::Index c = 0; c < mine.D.rows(); ++c )
                for( RowMatrix::InnerIterator it( mine.D, c ); it; ++it )
                    if( mine.source_edges[it.col()] == 9 && it.value() < 0.0 ) it.valueRef() = 0.0;
        }
        TargetIncidenceOperator incidence;
        incidence.A                = mine.A;
        incidence.target_cell_gids = mine.cells;
        MaterializedConformingMap found;
        const ErrorCode rval = materialize_hdiv_conforming_map_parallel( pcomm, raw_of( mine ), mine.use_row, incidence,
                                                                         mine.D, mine.cells, options, found );
        CHECK( MB_SUCCESS != rval );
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
