/*
 * gnomonic_covering_test.cpp
 *
 * The gnomonic boxes only leave cells out of the covering mesh that cannot overlap. So the overlap mesh has
 * to be the same in every bit as with the 3D boxes, for all partitions, also of meshes with holes.
 */
#include "moab/Core.hpp"
#include "moab/CartVect.hpp"
#include "moab/IntxMesh/Intx2MeshOnSphere.hpp"
#include "moab/ParallelComm.hpp"
#include "MBTagConventions.hpp"
#include "moab_mpi.h"
#include "TestUtil.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>
#include <utility>
#include <vector>

using namespace moab;

static int rank = 0, ranks = 1;

struct Mesh
{
    std::vector< CartVect > vertices;
    std::vector< std::vector< int > > cells;
};

// n x n cells on each panel of a cube, turned by `angle` around an axis that is not special in any way.
static Mesh cubed_sphere( int n, double angle )
{
    CartVect axis( 0.36, 0.48, 0.8 );
    std::map< std::vector< long >, int > known;  // corners by position on the cube
    Mesh mesh;
    for( int panel = 0; panel < 6; panel++ )
        for( int i = 0; i < n * n; i++ )
        {
            std::vector< int > cell;
            for( int corner = 0; corner < 4; corner++ )
            {
                const int a = i % n + ( corner == 1 || corner == 2 ), b = i / n + ( corner > 1 );
                const int d = panel / 2, side = panel % 2 ? n : -n;
                std::vector< long > on( 3 );
                on[d]               = side;
                on[( d + 1 ) % 3]   = side > 0 ? 2 * a - n : n - 2 * a;
                on[( d + 2 ) % 3]   = 2 * b - n;
                const int next      = (int)mesh.vertices.size();
                const auto inserted = known.insert( std::make_pair( on, next ) );
                if( inserted.second )
                {
                    CartVect x;
                    for( int k = 0; k < 3; k++ )
                        x[k] = std::tan( M_PI / 4 * on[k] / n );
                    x.normalize();
                    x = x * std::cos( angle ) + ( axis * x ) * std::sin( angle ) +
                        axis * ( ( axis % x ) * ( 1. - std::cos( angle ) ) );
                    mesh.vertices.push_back( x );
                }
                cell.push_back( inserted.first->second );
            }
            mesh.cells.push_back( cell );
        }
    return mesh;
}

static CartVect center( const Mesh& mesh, size_t cell )
{
    CartVect x( 0. );
    for( int j : mesh.cells[cell] )
        x += mesh.vertices[j];
    x.normalize();
    return x;
}

// takes out the cells around `x`
static void make_hole( Mesh& mesh, const CartVect& x, double radius )
{
    std::vector< std::vector< int > > kept;
    for( size_t i = 0; i < mesh.cells.size(); i++ )
        if( ( center( mesh, i ) - x ).length() > radius ) kept.push_back( mesh.cells[i] );
    mesh.cells.swap( kept );
}

enum Partition
{
    BLOCKS,     // of cell numbers
    SCATTERED,  // neighbors on different ranks
    EMPTY,      // slices, and nothing on the last rank
    PARTITIONS
};

static int owner( const Mesh& mesh, size_t cell, Partition partition )
{
    if( BLOCKS == partition ) return (int)( cell * ranks / mesh.cells.size() );
    if( SCATTERED == partition ) return (int)( ( cell * 7919 ) % ranks );
    const CartVect x = center( mesh, cell );
    const double t   = std::atan2( x[1] + 0.3 * x[2], x[0] ) / ( 2 * M_PI ) + 0.5;
    return std::min( std::max( ranks - 2, 0 ), (int)( t * std::max( ranks - 1, 1 ) ) );
}

static ErrorCode create( Core& mb, ParallelComm& pc, const Mesh& mesh, Partition partition, EntityHandle& set )
{
    std::map< int, EntityHandle > handles;
    Range cells;
    Tag gid = mb.globalId_tag();
    for( size_t i = 0; i < mesh.cells.size(); i++ )
    {
        if( owner( mesh, i, partition ) != rank ) continue;
        std::vector< EntityHandle > conn;
        for( int j : mesh.cells[i] )
        {
            if( !handles.count( j ) )
            {
                MB_CHK_ERR( mb.create_vertex( mesh.vertices[j].array(), handles[j] ) );
                const int id = j + 1;
                MB_CHK_ERR( mb.tag_set_data( gid, &handles[j], 1, &id ) );
            }
            conn.push_back( handles[j] );
        }
        EntityHandle cell;
        MB_CHK_ERR( mb.create_element( MBQUAD, conn.data(), (int)conn.size(), cell ) );
        const int id = (int)i + 1;
        MB_CHK_ERR( mb.tag_set_data( gid, &cell, 1, &id ) );
        cells.insert( cell );
    }
    MB_CHK_ERR( mb.create_meshset( MESHSET_SET, set ) );
    MB_CHK_ERR( mb.add_entities( set, cells ) );
    return pc.resolve_shared_ents( set, cells, 2, 1, nullptr, &gid );
}

class Worker : public Intx2MeshOnSphere
{
  public:
    explicit Worker( Interface* mb ) : Intx2MeshOnSphere( mb ) {}
    double tolerance() const
    {
        return box_error;
    }
};

struct Overlap
{
    double tolerance = 0.;        // for the boxes of two cells, from the longest side in the covering set
    std::vector< int > covering;  // ids of the source cells on this rank
    std::map< std::pair< int, int >, std::vector< double > > cells;  // corners, by target and source cell
};

static ErrorCode intersect( const Mesh& source,
                            const Mesh& target,
                            Partition partition,
                            bool gnomonic,
                            Overlap& result )
{
    Core mb;
    ParallelComm pc( &mb, MPI_COMM_WORLD );
    EntityHandle sourceSet, targetSet, covering, overlap;
    MB_CHK_ERR( create( mb, pc, source, partition, sourceSet ) );
    MB_CHK_ERR( create( mb, pc, target, partition, targetSet ) );
    MB_CHK_ERR( mb.create_meshset( MESHSET_SET, covering ) );
    MB_CHK_ERR( mb.create_meshset( MESHSET_SET, overlap ) );

    Worker worker( &mb );
    worker.set_error_tolerance( 1.e-12 );
    worker.set_box_error( 1.e-10 );
    worker.set_radius_source_mesh( 1. );
    worker.set_radius_destination_mesh( 1. );
    worker.set_parallel_comm( &pc );
    MB_CHK_ERR( worker.FindMaxEdges( sourceSet, targetSet ) );
    Range corners;
    MB_CHK_ERR( worker.build_processor_euler_boxes( targetSet, corners, gnomonic ) );
    MB_CHK_ERR( worker.construct_covering_set( sourceSet, covering, gnomonic ) );
    MB_CHK_ERR( worker.intersect_meshes_kdtree( covering, targetSet, overlap ) );
    result.tolerance = worker.tolerance();

    Range cells;
    MB_CHK_ERR( mb.get_entities_by_dimension( covering, 2, cells ) );
    result.covering.resize( cells.size() );
    MB_CHK_ERR( mb.tag_get_data( mb.globalId_tag(), cells, result.covering.data() ) );
    std::sort( result.covering.begin(), result.covering.end() );

    Tag sourceParent, targetParent;
    MB_CHK_ERR( mb.tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, sourceParent ) );
    MB_CHK_ERR( mb.tag_get_handle( "TargetParent", 1, MB_TYPE_INTEGER, targetParent ) );
    cells.clear();
    MB_CHK_ERR( mb.get_entities_by_dimension( overlap, 2, cells ) );
    for( EntityHandle cell : cells )
    {
        int parents[2];
        MB_CHK_ERR( mb.tag_get_data( targetParent, &cell, 1, parents ) );
        MB_CHK_ERR( mb.tag_get_data( sourceParent, &cell, 1, parents + 1 ) );
        const EntityHandle* conn = nullptr;
        int number               = 0;
        MB_CHK_ERR( mb.get_connectivity( cell, conn, number ) );
        std::vector< double >& x = result.cells[std::make_pair( parents[0], parents[1] )];
        const size_t size        = x.size();
        x.resize( size + 3 * number );
        MB_CHK_ERR( mb.get_coords( conn, number, &x[size] ) );
    }
    return MB_SUCCESS;
}

static void compare( const Mesh& source, const Mesh& target, long* total = nullptr )
{
    for( int p = 0; p < PARTITIONS; p++ )
    {
        Overlap boxes, gnomonic;
        ErrorCode rval[2];
        std::stringstream quiet;
        std::streambuf* out = std::cout.rdbuf( quiet.rdbuf() );
        rval[0]             = intersect( source, target, (Partition)p, false, boxes );
        rval[1]             = intersect( source, target, (Partition)p, true, gnomonic );
        std::cout.rdbuf( out );

        // all ranks have to stop together
        int local[4] = { rval[0] != MB_SUCCESS || rval[1] != MB_SUCCESS, boxes.cells != gnomonic.cells,
                         !std::includes( boxes.covering.begin(), boxes.covering.end(), gnomonic.covering.begin(),
                                         gnomonic.covering.end() ),
                         boxes.tolerance != gnomonic.tolerance };
        int global[4];
        MPI_Allreduce( local, global, 4, MPI_INT, MPI_MAX, MPI_COMM_WORLD );
        CHECK_EQUAL( 0, global[0] );
        CHECK_EQUAL( 0, global[1] );
        CHECK_EQUAL( 0, global[2] );
        CHECK_EQUAL( 0, global[3] );

        long size[3] = { (long)boxes.covering.size(), (long)gnomonic.covering.size(), (long)boxes.cells.size() },
             sum[3];
        MPI_Allreduce( size, sum, 3, MPI_LONG, MPI_SUM, MPI_COMM_WORLD );
        CHECK( sum[2] > 0 );
        for( int k = 0; k < 2 && total; k++ )
            total[k] += sum[k];
    }
}

// A side of a source cell between two panels cuts the corner of a third one, where the target cells of a
// rank can be. Turned meshes have such cells at some of the 8 corners of the cube.
void test_corners_of_the_cube()
{
    long cells[2] = { 0, 0 };
    for( int turn = 0; turn < 12; turn++ )
        compare( cubed_sphere( 10, 0.1 + 0.25 * turn ), cubed_sphere( 12, 0. ), cells );
    if( ranks > 2 ) CHECK( cells[1] < cells[0] );  // otherwise there is no reason for the gnomonic boxes
}

// A cell can hold a corner of the cube, or the center of a panel, without a corner on the panel.
void test_large_cells()
{
    for( int n = 1; n < 5; n++ )
        for( int turn = 0; turn < 3; turn++ )
        {
            compare( cubed_sphere( n, 0.2 + 0.7 * turn ), cubed_sphere( 9, 0. ) );
            compare( cubed_sphere( 9, 0. ), cubed_sphere( n, 0.2 + 0.7 * turn ) );
        }
}

// The gnomonic boxes can leave out the source cell with the longest side, which sets a tolerance.
void test_holes()
{
    for( int turn = 0; turn < 4; turn++ )
    {
        Mesh source = cubed_sphere( 14, 0.3 + 0.4 * turn ), target = cubed_sphere( 9, 0. );
        make_hole( source, target.vertices[0], 0.5 );
        make_hole( source, CartVect( 0., 0., 1. ), 0.3 );
        compare( source, target );
        compare( target, source );
        make_hole( target, CartVect( 0.6, 0., 0.8 ), 1.1 );
        compare( source, target );
        // only cells within 23 degrees of a point
        Mesh patch = cubed_sphere( 24, 0. );
        CartVect x( std::cos( turn ), std::sin( turn ), 0.6 );
        x.normalize();
        make_hole( patch, -x, 1.96 );
        for( size_t i = 0; i < source.vertices.size(); i++ )
        {
            // cells of very different size
            source.vertices[i] += CartVect( 0., 0.5, 0. );
            source.vertices[i].normalize();
        }
        compare( source, patch );
    }
}

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &ranks );

    int fail = 0;
    fail += RUN_TEST( test_corners_of_the_cube );
    fail += RUN_TEST( test_large_cells );
    fail += RUN_TEST( test_holes );

    MPI_Finalize();
    return fail;
}
