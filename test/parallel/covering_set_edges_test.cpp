/*
 * covering_set_edges_test: with include_edges, Intx2MeshOnSphere::construct_covering_set gives
 * every covering cell all of its edges, once each, whichever rank the cell and the edge came
 * from. Without include_edges the covering set has the same cells and no edges.
 *
 * Model: two cubed spheres. The source is split along one axis and the target along another, so
 * each rank's covering set mixes its own cells with received ones, and some received edges
 * already exist on the rank as edges of its own cells outside the covering set.
 */
#include "moab/CartVect.hpp"
#include "moab/Core.hpp"
#include "moab/IntxMesh/Intx2MeshOnSphere.hpp"
#include "moab/ParallelComm.hpp"
#include "TestUtil.hpp"
#include "moab_mpi.h"
#include <algorithm>
#include <map>
#include <set>
#include <vector>

using namespace moab;

namespace
{

// The part of an n x n x 6 cubed sphere that this rank holds, with explicit edges. All
// GLOBAL_IDs come from the whole mesh. `edge_ids` maps the two vertex ids of every edge of the
// whole mesh to the edge id.
void build_part( Interface& mb, int n, int axis, EntityHandle& set, std::map< std::pair< int, int >, int >& edge_ids )
{
    int rank = 0, size = 1;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );

    std::map< std::vector< int >, int > vertex_ids;
    std::vector< std::vector< int > > corners;  // by vertex id - 1
    std::vector< std::vector< int > > cells;    // four vertex ids each
    std::vector< std::pair< double, int > > order;
    for( int face = 0; face < 6; ++face )
        for( int i = 0; i < n; ++i )
            for( int j = 0; j < n; ++j )
            {
                std::vector< int > cell;
                double position = 0.0;
                for( int c = 0; c < 4; ++c )
                {
                    std::vector< int > key( 3 );
                    key[face / 2]             = face % 2 ? n : 0;
                    key[( face / 2 + 1 ) % 3] = i + ( c == 1 || c == 2 );
                    key[( face / 2 + 2 ) % 3] = j + ( c >= 2 );
                    if( !vertex_ids.count( key ) )
                    {
                        corners.push_back( key );
                        vertex_ids[key] = static_cast< int >( corners.size() );
                    }
                    cell.push_back( vertex_ids[key] );
                    position += key[axis];
                }
                if( face % 2 == 0 ) std::reverse( cell.begin(), cell.end() );  // outward orientation
                order.push_back( std::make_pair( position, static_cast< int >( cells.size() ) ) );
                cells.push_back( cell );
                for( int c = 0; c < 4; ++c )
                    edge_ids[std::minmax( cell[c], cell[( c + 1 ) % 4] )] = 0;
            }
    int next = 1;
    for( std::map< std::pair< int, int >, int >::iterator it = edge_ids.begin(); it != edge_ids.end(); ++it )
        it->second = next++;
    std::sort( order.begin(), order.end() );

    CHECK_ERR( mb.create_meshset( MESHSET_SET, set ) );
    Tag gid = mb.globalId_tag();
    std::map< int, EntityHandle > vertices, edges;
    Range entities;
    for( size_t k = 0; k < order.size(); ++k )
    {
        if( static_cast< int >( k * size / order.size() ) != rank ) continue;
        const std::vector< int >& cell = cells[order[k].second];
        EntityHandle conn[4], quad;
        for( int c = 0; c < 4; ++c )
        {
            if( !vertices.count( cell[c] ) )
            {
                const std::vector< int >& key = corners[cell[c] - 1];
                CartVect point( 2.0 * key[0] / n - 1.0, 2.0 * key[1] / n - 1.0, 2.0 * key[2] / n - 1.0 );
                point.normalize();
                CHECK_ERR( mb.create_vertex( point.array(), vertices[cell[c]] ) );
                CHECK_ERR( mb.tag_set_data( gid, &vertices[cell[c]], 1, &cell[c] ) );
                entities.insert( vertices[cell[c]] );
            }
            conn[c] = vertices[cell[c]];
        }
        CHECK_ERR( mb.create_element( MBQUAD, conn, 4, quad ) );
        const int cell_id = order[k].second + 1;
        CHECK_ERR( mb.tag_set_data( gid, &quad, 1, &cell_id ) );
        entities.insert( quad );
        for( int c = 0; c < 4; ++c )
        {
            const int edge_id = edge_ids[std::minmax( cell[c], cell[( c + 1 ) % 4] )];
            if( edges.count( edge_id ) ) continue;
            const EntityHandle ends[2] = { conn[c], conn[( c + 1 ) % 4] };
            CHECK_ERR( mb.create_element( MBEDGE, ends, 2, edges[edge_id] ) );
            CHECK_ERR( mb.tag_set_data( gid, &edges[edge_id], 1, &edge_id ) );
            entities.insert( edges[edge_id] );
        }
    }
    CHECK_ERR( mb.add_entities( set, entities ) );
}

void build_covering( Interface& mb,
                     ParallelComm& pcomm,
                     bool gnomonic,
                     bool include_edges,
                     EntityHandle& covering,
                     std::map< std::pair< int, int >, int >& edge_ids )
{
    std::map< std::pair< int, int >, int > unused;
    EntityHandle source, target;
    build_part( mb, 6, 0, source, edge_ids );
    build_part( mb, 5, 1, target, unused );
    Intx2MeshOnSphere worker( &mb );
    worker.set_parallel_comm( &pcomm );
    worker.set_error_tolerance( 1.0e-8 );
    worker.set_box_error( 1.0e-7 );
    worker.set_radius_source_mesh( 1.0 );
    worker.set_radius_destination_mesh( 1.0 );
    CHECK_ERR( worker.FindMaxEdges( source, target ) );
    Range local_verts;
    CHECK_ERR( worker.build_processor_euler_boxes( target, local_verts, gnomonic ) );
    CHECK_ERR( mb.create_meshset( MESHSET_SET, covering ) );
    CHECK_ERR( worker.construct_covering_set( source, covering, gnomonic, 0, include_edges ) );
}

void check_edges( bool gnomonic )
{
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_WORLD );
    EntityHandle covering;
    std::map< std::pair< int, int >, int > edge_ids;
    build_covering( mb, pcomm, gnomonic, true, covering, edge_ids );

    Tag gid = mb.globalId_tag();
    Range cells, edges;
    CHECK_ERR( mb.get_entities_by_dimension( covering, 2, cells ) );
    CHECK_ERR( mb.get_entities_by_dimension( covering, 1, edges ) );
    CHECK( !cells.empty() );

    // The edges the covering cells need, from the whole mesh.
    std::set< int > needed, found;
    for( Range::iterator it = cells.begin(); it != cells.end(); ++it )
    {
        const EntityHandle* conn;
        int count = 0, ids[4];
        CHECK_ERR( mb.get_connectivity( *it, conn, count ) );
        CHECK_EQUAL( 4, count );
        CHECK_ERR( mb.tag_get_data( gid, conn, 4, ids ) );
        for( int c = 0; c < 4; ++c )
        {
            needed.insert( edge_ids[std::minmax( ids[c], ids[( c + 1 ) % 4] )] );
            // One edge entity between two vertices, not two.
            const EntityHandle ends[2] = { conn[c], conn[( c + 1 ) % 4] };
            std::vector< EntityHandle > between;
            CHECK_ERR( mb.get_adjacencies( ends, 2, 1, false, between, Interface::INTERSECT ) );
            CHECK_EQUAL( static_cast< size_t >( 1 ), between.size() );
        }
    }
    for( Range::iterator it = edges.begin(); it != edges.end(); ++it )
    {
        const EntityHandle* conn;
        int count = 0, ids[2], id = 0;
        CHECK_ERR( mb.get_connectivity( *it, conn, count ) );
        CHECK_ERR( mb.tag_get_data( gid, conn, 2, ids ) );
        CHECK_ERR( mb.tag_get_data( gid, &( *it ), 1, &id ) );
        CHECK_EQUAL( edge_ids[std::minmax( ids[0], ids[1] )], id );
        CHECK( found.insert( id ).second );
    }
    CHECK_EQUAL( needed.size(), found.size() );
    CHECK( needed == found );
}

}  // namespace

void test_covering_cells_have_all_their_edges_once()
{
    check_edges( true );
}

void test_covering_cells_have_all_their_edges_once_3d_boxes()
{
    check_edges( false );
}

void test_covering_set_without_edges_has_the_same_cells()
{
    std::set< int > ids[2];
    for( int with_edges = 0; with_edges < 2; ++with_edges )
    {
        Core mb;
        ParallelComm pcomm( &mb, MPI_COMM_WORLD );
        EntityHandle covering;
        std::map< std::pair< int, int >, int > edge_ids;
        build_covering( mb, pcomm, true, with_edges == 1, covering, edge_ids );
        Range cells, edges;
        CHECK_ERR( mb.get_entities_by_dimension( covering, 2, cells ) );
        CHECK_ERR( mb.get_entities_by_dimension( covering, 1, edges ) );
        CHECK_EQUAL( with_edges == 0, edges.empty() );
        std::vector< int > cell_ids( cells.size() );
        CHECK_ERR( mb.tag_get_data( mb.globalId_tag(), cells, &cell_ids[0] ) );
        ids[with_edges].insert( cell_ids.begin(), cell_ids.end() );
        CHECK_EQUAL( cells.size(), ids[with_edges].size() );
    }
    CHECK( ids[0] == ids[1] );
}

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    int failures = 0, total = 0;
    failures += RUN_TEST( test_covering_cells_have_all_their_edges_once );
    failures += RUN_TEST( test_covering_cells_have_all_their_edges_once_3d_boxes );
    failures += RUN_TEST( test_covering_set_without_edges_has_the_same_cells );
    MPI_Allreduce( &failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
    MPI_Finalize();
    return total;
}
