/*
 * intx_search_test.cpp
 *
 * The k-d tree, the advancing front and the grid search of Intx2Mesh have to give the same overlap mesh:
 * same cells, same order, same coordinates in every bit. That includes meshes with holes and islands,
 * and on several ranks any partition.
 */
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <vector>

#include "moab/Core.hpp"
#include "moab/IntxMesh/Intx2MeshOnSphere.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#endif
#include "TestUtil.hpp"

using namespace moab;
typedef Intx2Mesh::SearchMethod Search;

struct TestMesh
{
    std::vector< CartVect > points;
    std::vector< std::vector< int > > cells;
};

// Cubed sphere with n * n cells on each face, turned by an angle around a tilted axis. Cells for which
// keep( number ) is false are left out.
static TestMesh cubed_sphere( int n, double angle, const std::function< bool( int ) >& keep )
{
    TestMesh mesh;
    CartVect axis( 1., 2., 3. );
    axis.normalize();
    std::map< std::vector< int >, int > ids;
    int number = 0;
    for( int face = 0; face < 6; face++ )
        for( int i = 0; i < n; i++ )
            for( int j = 0; j < n; j++, number++ )
            {
                if( !keep( number ) ) continue;
                const int side = face % 2;
                std::vector< int > cell;
                for( int c = 0; c < 4; c++ )
                {
                    const int u = i + ( c == 1 || c == 2 ), v = j + ( c == 2 || c == 3 );
                    std::vector< int > key( 3 );
                    key[face / 2]             = side * n;
                    key[( face / 2 + 1 ) % 3] = side ? u : v;
                    key[( face / 2 + 2 ) % 3] = side ? v : u;
                    if( !ids.count( key ) )
                    {
                        CartVect p;
                        for( int k = 0; k < 3; k++ )
                            p[k] = std::tan( M_PI / 4. * ( 2. * key[k] / n - 1. ) );
                        p.normalize();
                        p = std::cos( angle ) * p + std::sin( angle ) * ( axis * p ) +
                            ( 1. - std::cos( angle ) ) * ( axis % p ) * axis;
                        p.normalize();
                        const int id = (int)ids.size();
                        ids[key]     = id;
                        mesh.points.push_back( p );
                    }
                    cell.push_back( ids[key] );
                }
                mesh.cells.push_back( cell );
            }
    return mesh;
}

// The cells for which use( position ) is true, with global ids from the whole mesh
static EntityHandle create( Interface* mb, const TestMesh& mesh, const std::function< bool( size_t ) >& use )
{
    EntityHandle set;
    CHECK_ERR( mb->create_meshset( MESHSET_SET, set ) );
    std::map< int, EntityHandle > vertices;
    for( size_t c = 0; c < mesh.cells.size(); c++ )
    {
        if( !use( c ) ) continue;
        EntityHandle conn[4], cell;
        for( int k = 0; k < 4; k++ )
        {
            const int v = mesh.cells[c][k], id = v + 1;
            if( !vertices.count( v ) )
            {
                CHECK_ERR( mb->create_vertex( mesh.points[v].array(), vertices[v] ) );
                CHECK_ERR( mb->tag_set_data( mb->globalId_tag(), &vertices[v], 1, &id ) );
            }
            conn[k] = vertices[v];
        }
        const int id = (int)c + 1;
        CHECK_ERR( mb->create_element( MBQUAD, conn, 4, cell ) );
        CHECK_ERR( mb->tag_set_data( mb->globalId_tag(), &cell, 1, &id ) );
        CHECK_ERR( mb->add_entities( set, &cell, 1 ) );
    }
    return set;
}

// Target id, source id and corner coordinates of each overlap cell, in the order of the overlap mesh
typedef std::vector< std::vector< double > > Overlap;

static Overlap intersect( Interface* mb,
                          Intx2MeshOnSphere& worker,
                          EntityHandle source,
                          EntityHandle target,
                          Search search,
                          bool complete )
{
    EntityHandle set;
    CHECK_ERR( mb->create_meshset( MESHSET_SET, set ) );
    worker.set_complete_overlap( complete );
    CHECK_ERR( worker.intersect_all_targets( source, target, set, search ) );
    Tag parents[2];
    CHECK_ERR( mb->tag_get_handle( "TargetParent", 1, MB_TYPE_INTEGER, parents[0] ) );
    CHECK_ERR( mb->tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, parents[1] ) );
    Range cells;
    CHECK_ERR( mb->get_entities_by_dimension( set, 2, cells ) );
    Overlap overlap;
    for( Range::iterator it = cells.begin(); it != cells.end(); ++it )
    {
        int ids[2];
        CHECK_ERR( mb->tag_get_data( parents[0], &*it, 1, ids ) );
        CHECK_ERR( mb->tag_get_data( parents[1], &*it, 1, ids + 1 ) );
        const EntityHandle* conn;
        int nnodes;
        CHECK_ERR( mb->get_connectivity( *it, conn, nnodes ) );
        std::vector< double > cell( 2 + 3 * nnodes );
        cell[0] = ids[0];
        cell[1] = ids[1];
        CHECK_ERR( mb->get_coords( conn, nnodes, &cell[2] ) );
        overlap.push_back( cell );
    }
    return overlap;
}

static void set_up( Intx2MeshOnSphere& worker )
{
    worker.set_error_tolerance( 1.e-12 );
    worker.set_box_error( 1.e-7 );
    worker.set_radius_source_mesh( 1. );
    worker.set_radius_destination_mesh( 1. );
}

static Overlap on_one_rank( const TestMesh& source, const TestMesh& target, Search search, bool complete = false )
{
    Core core;
    const auto all  = []( size_t ) { return true; };
    EntityHandle s = create( &core, source, all ), t = create( &core, target, all );
    Intx2MeshOnSphere worker( &core );
    set_up( worker );
    CHECK_ERR( worker.FindMaxEdges( s, t ) );
    return intersect( &core, worker, s, t, search, complete );
}

static const Search linear_searches[2] = { Search::FRONT, Search::GRID };

static void check_searches( const TestMesh& source, const TestMesh& target )
{
    const Overlap expected = on_one_rank( source, target, Search::KDTREE );
    CHECK( !expected.empty() );
    for( Search search : linear_searches )
        CHECK( expected == on_one_rank( source, target, search ) );

#ifdef MOAB_HAVE_MPI
    Overlap sorted = expected;
    std::sort( sorted.begin(), sorted.end() );
    int rank, size;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    if( 1 == size ) return;

    // blocks of consecutive cells, scattered cells, and blocks with nothing on the last rank
    for( int partition = 0; partition < 3; partition++ )
        for( Search search : linear_searches )
        {
            const auto mine = [&]( size_t number ) {
                return [=]( size_t c ) {
                    const int parts = 2 == partition ? size - 1 : size;
                    return rank == ( 1 == partition ? (int)( c * 7 % 11 ) % parts : (int)( c * parts / number ) );
                };
            };
            Core core;
            ParallelComm pcomm( &core, MPI_COMM_WORLD );
            // the source and the target are divided in different places
            const auto otherWay = [&]( size_t c ) {
                return mine( target.cells.size() )( 2 == partition ? c : target.cells.size() - 1 - c );
            };
            EntityHandle s = create( &core, source, mine( source.cells.size() ) ), t = create( &core, target, otherWay );
            const Tag id = core.globalId_tag();
            CHECK_ERR( pcomm.resolve_shared_ents( s, 2, 1, &id ) );
            CHECK_ERR( pcomm.resolve_shared_ents( t, 2, 1, &id ) );

            Intx2MeshOnSphere worker( &core );
            set_up( worker );
            worker.set_parallel_comm( &pcomm );
            CHECK_ERR( worker.FindMaxEdges( s, t ) );
            Range vertices;
            EntityHandle covering;
            CHECK_ERR( worker.build_processor_euler_boxes( t, vertices, false ) );
            CHECK_ERR( core.create_meshset( MESHSET_SET, covering ) );
            CHECK_ERR( worker.construct_covering_set( s, covering, false, 0 ) );
            const Overlap part = intersect( &core, worker, covering, t, search, false );

            // every rank has some of the cells, together all of them
            const int found = (int)part.size();
            int total       = 0;
            MPI_Allreduce( &found, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
            CHECK_EQUAL( (int)expected.size(), total );
            for( size_t i = 0; i < part.size(); i++ )
                CHECK( std::binary_search( sorted.begin(), sorted.end(), part[i] ) );
        }
#endif
}

// islands of a few cells, and holes smaller than a cell of the coarse meshes
static bool scattered( int number )
{
    return ( number * 7919 ) % 101 < 45;
}
static bool everything( int )
{
    return true;
}

void test_complete_meshes()
{
    check_searches( cubed_sphere( 16, 0., everything ), cubed_sphere( 12, 0.4, everything ) );
}

// Land cuts the source into pieces inside of one target cell. Many of them only touch at a corner.
void test_source_with_holes()
{
    const TestMesh source = cubed_sphere( 24, 0., scattered );
    check_searches( source, cubed_sphere( 10, 0.4, everything ) );
    check_searches( source, cubed_sphere( 20, 0.4, everything ) );
}

void test_target_with_holes()
{
    check_searches( cubed_sphere( 24, 0., everything ), cubed_sphere( 10, 0.4, scattered ) );
}

void test_holes_in_both()
{
    check_searches( cubed_sphere( 24, 0., scattered ), cubed_sphere( 10, 0.4, scattered ) );
    check_searches( cubed_sphere( 12, 0., scattered ), cubed_sphere( 24, 0.4, scattered ) );
}

// A patch in the middle of one target cell, away from its corners. The k-d tree only finds it with the
// setting for complete overlap.
void test_patch_inside_of_one_cell()
{
    const TestMesh source = cubed_sphere( 45, 0., []( int number ) { return number == 22 * 45 + 22; } );
    const TestMesh target = cubed_sphere( 5, 0., everything );
    const Overlap expected = on_one_rank( source, target, Search::KDTREE, true );
    CHECK_EQUAL( (size_t)1, expected.size() );
    for( Search search : linear_searches )
        CHECK( expected == on_one_rank( source, target, search ) );
}

// Cells so wide that a source cell near a target cell can have a corner behind its gnomonic plane. The
// setting for complete overlap has to cover each target cell exactly once.
void test_very_coarse_meshes()
{
    IntxAreaUtils areas;
    for( int n = 4; n < 6; n++ )
    {
        const double angle    = n == 4 ? 5.75 : 4.55;  // the ones that failed
        const TestMesh source = cubed_sphere( 4, angle, everything ), target = cubed_sphere( n, angle, everything );
        const Overlap overlap = on_one_rank( source, target, Search::KDTREE, true );
        std::vector< double > missing;
        for( const std::vector< int >& cell : target.cells )
        {
            std::vector< double > x;
            for( int v : cell )
                x.insert( x.end(), target.points[v].array(), target.points[v].array() + 3 );
            missing.push_back( areas.area_spherical_polygon( x.data(), (int)cell.size(), 1. ) );
        }
        for( const std::vector< double >& piece : overlap )
            missing[(size_t)piece[0] - 1] -=
                areas.area_spherical_polygon( &piece[2], (int)( piece.size() - 2 ) / 3, 1. );
        for( double area : missing )
            CHECK_REAL_EQUAL( 0., area, 1.e-10 );
        for( Search search : linear_searches )
            CHECK( overlap == on_one_rank( source, target, search, true ) );
    }
}

int main( int argc, char* argv[] )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#else
    (void)argc;
    (void)argv;
#endif
    int result = 0;
    result += RUN_TEST( test_complete_meshes );
    result += RUN_TEST( test_source_with_holes );
    result += RUN_TEST( test_target_with_holes );
    result += RUN_TEST( test_holes_in_both );
    result += RUN_TEST( test_patch_inside_of_one_cell );
    result += RUN_TEST( test_very_coarse_meshes );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return result;
}
