/*
 * mesh_boundary_test: TempestRemapper::MeshHasBoundary answers for the mesh as a whole, not
 * for one rank's share of it.
 *
 * The native dual-mesh and Delaunay kernels certify their stencil against the boundary of the
 * coverage, which is only sound when the mesh itself is closed; a regional, land-only or
 * culled-ocean mesh must be sent to the reference kernels instead. The question is therefore
 * global: an edge with a single face anywhere in the mesh means a boundary, while an edge cut
 * by the partition carries one face on each of two ranks and means nothing.
 *
 * Model: the surface of a unit cube, six quads sharing eight corners, which is closed; with one
 * face left out it has a hole. Serially both answers are immediate. In parallel the cases are
 * split so that no rank can answer from its own share: the faces around the hole sit on the
 * other side of the partition from the faces that would have closed it, and every vertex of the
 * hole is shared, so a rank that reasons from its shared vertices alone sees a closed mesh.
 */
#include "moab/Core.hpp"
#include "moab/earthsystem/remapping/TempestRemapper.hpp"
#include "TestUtil.hpp"
#include <map>
#include <vector>
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#include "moab_mpi.h"
#endif

using namespace moab;

namespace
{

// The six faces of the unit cube surface, each as four corners (i, j, k) in {0, 1}^3.
// Orientation does not matter here: every edge of the closed surface carries two faces.
const int kFaces[6][4][3] = {
    { { 0, 0, 0 }, { 0, 1, 0 }, { 0, 1, 1 }, { 0, 0, 1 } },  // 0: -X
    { { 1, 0, 0 }, { 1, 0, 1 }, { 1, 1, 1 }, { 1, 1, 0 } },  // 1: +X
    { { 0, 0, 0 }, { 0, 0, 1 }, { 1, 0, 1 }, { 1, 0, 0 } },  // 2: -Y
    { { 0, 1, 0 }, { 1, 1, 0 }, { 1, 1, 1 }, { 0, 1, 1 } },  // 3: +Y
    { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 } },  // 4: -Z
    { { 0, 0, 1 }, { 0, 1, 1 }, { 1, 1, 1 }, { 1, 0, 1 } }   // 5: +Z
};

// Build the named faces of the cube surface. Corner (i, j, k) carries the same GLOBAL_ID on
// every rank, which is what resolve_shared_ents matches the copies by.
void build_cube_faces( Interface& mb, const std::vector< int >& faces, EntityHandle& set, Range& cells )
{
    CHECK_ERR( mb.create_meshset( MESHSET_SET, set ) );
    std::map< int, EntityHandle > corner;
    Tag gid = mb.globalId_tag();
    for( size_t f = 0; f < faces.size(); f++ )
    {
        EntityHandle conn[4];
        for( int c = 0; c < 4; c++ )
        {
            const int* ijk = kFaces[faces[f]][c];
            const int key   = 4 * ijk[0] + 2 * ijk[1] + ijk[2];
            std::map< int, EntityHandle >::iterator it = corner.find( key );
            if( it == corner.end() )
            {
                double xyz[3] = { (double)ijk[0], (double)ijk[1], (double)ijk[2] };
                EntityHandle v;
                CHECK_ERR( mb.create_vertex( xyz, v ) );
                const int vid = key + 1;
                CHECK_ERR( mb.tag_set_data( gid, &v, 1, &vid ) );
                it = corner.insert( std::make_pair( key, v ) ).first;
            }
            conn[c] = it->second;
        }
        EntityHandle q;
        CHECK_ERR( mb.create_element( MBQUAD, conn, 4, q ) );
        const int qid = faces[f] + 1;
        CHECK_ERR( mb.tag_set_data( gid, &q, 1, &qid ) );
        cells.insert( q );
    }
    CHECK_ERR( mb.add_entities( set, cells ) );
    Range verts;
    CHECK_ERR( mb.get_connectivity( cells, verts ) );
    CHECK_ERR( mb.add_entities( set, verts ) );
}

std::vector< int > face_list( int a, int b = -1, int c = -1 )
{
    std::vector< int > v;
    v.push_back( a );
    if( b >= 0 ) v.push_back( b );
    if( c >= 0 ) v.push_back( c );
    return v;
}

// Ask the remapper whether the source mesh of this set has a boundary.
bool source_has_boundary( Interface& mb, ParallelComm* pcomm, EntityHandle set, Range& cells )
{
    TempestRemapper remapper( &mb, pcomm );
    CHECK_ERR( remapper.initialize( false ) );
    remapper.SetMeshSet( Remapper::SourceMesh, set, &cells );
    bool hasBoundary = false;
    CHECK_ERR( remapper.SourceMeshHasBoundary( hasBoundary ) );
    return hasBoundary;
}

// Three quads of a planar patch, which has a boundary all round.
void build_patch( Interface& mb, EntityHandle& set, Range& cells )
{
    std::map< std::pair< int, int >, EntityHandle > verts;
    Tag gid = mb.globalId_tag();
    CHECK_ERR( mb.create_meshset( MESHSET_SET, set ) );
    for( int q = 0; q < 3; q++ )
    {
        const int oi = ( q == 1 ? 1 : 0 ), oj = ( q == 2 ? 1 : 0 );
        EntityHandle conn[4];
        for( int c = 0; c < 4; c++ )
        {
            const int di = ( c == 1 || c == 2 ? 1 : 0 ), dj = ( c == 2 || c == 3 ? 1 : 0 );
            std::pair< int, int > key( oi + di, oj + dj );
            std::map< std::pair< int, int >, EntityHandle >::iterator it = verts.find( key );
            if( it == verts.end() )
            {
                double xyz[3] = { (double)key.first, (double)key.second, 1.0 };
                EntityHandle v;
                CHECK_ERR( mb.create_vertex( xyz, v ) );
                const int vid = 100 * key.first + key.second + 1;
                CHECK_ERR( mb.tag_set_data( gid, &v, 1, &vid ) );
                it = verts.insert( std::make_pair( key, v ) ).first;
            }
            conn[c] = it->second;
        }
        EntityHandle quad;
        CHECK_ERR( mb.create_element( MBQUAD, conn, 4, quad ) );
        const int qq = q + 1;
        CHECK_ERR( mb.tag_set_data( gid, &quad, 1, &qq ) );
        cells.insert( quad );
    }
    CHECK_ERR( mb.add_entities( set, cells ) );
}

}  // namespace

// Every rank answers for its own mesh, on its own communicator.
void test_open_patch_has_a_boundary()
{
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_SELF );
    EntityHandle set;
    Range cells;
    build_patch( mb, set, cells );
    CHECK( source_has_boundary( mb, &pcomm, set, cells ) );
}

// The whole closed surface on one rank.
void test_closed_surface_has_none()
{
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_SELF );
    EntityHandle set;
    Range cells;
    std::vector< int > all;
    for( int f = 0; f < 6; f++ )
        all.push_back( f );
    build_cube_faces( mb, all, set, cells );
    CHECK( !source_has_boundary( mb, &pcomm, set, cells ) );
}

// The closed surface split over two ranks: the partition cuts are not boundaries.
void test_closed_surface_split_has_none()
{
    int rank = 0, worldSize = 1;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &worldSize );
    if( worldSize < 2 ) return;
    MPI_Comm pair;
    MPI_Comm_split( MPI_COMM_WORLD, rank < 2 ? 0 : MPI_UNDEFINED, rank, &pair );
    if( pair == MPI_COMM_NULL ) return;

    Core mb;
    ParallelComm pcomm( &mb, pair );
    EntityHandle set;
    Range cells;
    // -X, +X, -Z against -Y, +Y, +Z: every corner is used on both sides
    build_cube_faces( mb, rank == 0 ? face_list( 0, 1, 4 ) : face_list( 2, 3, 5 ), set, cells );
    Tag gid = mb.globalId_tag();
    CHECK_ERR( pcomm.resolve_shared_ents( set, cells, 2, 0, NULL, &gid ) );
    CHECK( !source_has_boundary( mb, &pcomm, set, cells ) );
    MPI_Comm_free( &pair );
}

// The same split with +Z left out. Every vertex of the hole is shared with the other rank, and
// each of its four edges carries its single face on the far side of the partition from the
// vertices' other owner, so no rank can see the hole in its own share.
void test_hole_on_the_partition_cut_is_a_boundary()
{
    int rank = 0, worldSize = 1;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &worldSize );
    if( worldSize < 2 ) return;
    MPI_Comm pair;
    MPI_Comm_split( MPI_COMM_WORLD, rank < 2 ? 0 : MPI_UNDEFINED, rank, &pair );
    if( pair == MPI_COMM_NULL ) return;

    Core mb;
    ParallelComm pcomm( &mb, pair );
    EntityHandle set;
    Range cells;
    build_cube_faces( mb, rank == 0 ? face_list( 0, 1, 4 ) : face_list( 2, 3 ), set, cells );
    Tag gid = mb.globalId_tag();
    CHECK_ERR( pcomm.resolve_shared_ents( set, cells, 2, 0, NULL, &gid ) );
    CHECK( source_has_boundary( mb, &pcomm, set, cells ) );
    MPI_Comm_free( &pair );
}

// One remapper, two meshes. The verdict is cached, since the query reduces over the ranks, so
// it has to be dropped whenever the mesh it describes is replaced.
void test_the_verdict_follows_the_mesh()
{
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_SELF );
    EntityHandle cubeSet, patchSet;
    Range cubeCells, patchCells;
    std::vector< int > all;
    for( int f = 0; f < 6; f++ )
        all.push_back( f );
    build_cube_faces( mb, all, cubeSet, cubeCells );
    build_patch( mb, patchSet, patchCells );

    TempestRemapper remapper( &mb, &pcomm );
    CHECK_ERR( remapper.initialize( false ) );
    bool hasBoundary = true;
    remapper.SetMeshSet( Remapper::SourceMesh, cubeSet, &cubeCells );
    CHECK_ERR( remapper.SourceMeshHasBoundary( hasBoundary ) );
    CHECK( !hasBoundary );
    remapper.SetMeshSet( Remapper::SourceMesh, patchSet, &patchCells );
    CHECK_ERR( remapper.SourceMeshHasBoundary( hasBoundary ) );
    CHECK( hasBoundary );
    remapper.SetMeshSet( Remapper::SourceMesh, cubeSet, &cubeCells );
    CHECK_ERR( remapper.SourceMeshHasBoundary( hasBoundary ) );
    CHECK( !hasBoundary );

    // the target context keeps its own verdict
    remapper.SetMeshSet( Remapper::TargetMesh, patchSet, &patchCells );
    CHECK_ERR( remapper.MeshHasBoundary( Remapper::TargetMesh, hasBoundary ) );
    CHECK( hasBoundary );
    remapper.SetMeshSet( Remapper::TargetMesh, cubeSet, &cubeCells );
    CHECK_ERR( remapper.MeshHasBoundary( Remapper::TargetMesh, hasBoundary ) );
    CHECK( !hasBoundary );
}

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#endif
    int result = RUN_TEST( test_open_patch_has_a_boundary );
    result += RUN_TEST( test_closed_surface_has_none );
    result += RUN_TEST( test_the_verdict_follows_the_mesh );
#ifdef MOAB_HAVE_MPI
    result += RUN_TEST( test_closed_surface_split_has_none );
    result += RUN_TEST( test_hole_on_the_partition_cut_is_a_boundary );
    MPI_Finalize();
#endif
    return result;
}
