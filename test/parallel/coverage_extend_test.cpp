/*
 * coverage_extend_test: TempestRemapper::AppendCoverageEntities keeps the TempestRemap
 * coverage mesh in step with the coverage entity list.
 *
 * The cross-rank row assembly of a continuous-GLL target can add source cells to the coverage
 * after the TempestRemap mesh was built from it. Every later DoF association, kernel and
 * nodal-area assembly pairs Tempest face i with ordered coverage entity i, and a second map on
 * the same intersection reads the mesh by that pairing; so the mesh must grow with the list:
 * the new faces behind the existing ones in the order given (the existing faces keep their
 * indices whatever the GLOBAL_ID of the newcomers), sharing the nodes of the vertices they
 * share with existing cells, and with new nodes only for vertices the mesh has not seen.
 *
 * Model: a patch of unit quads in a plane. The coverage starts with three of them, in a
 * GLOBAL_ID order that differs from creation order; two more are appended, one inside the
 * patch (three of its four vertices already in the coverage) and one outside it sharing an
 * edge (two vertices shared, two new). Each MPI rank runs the same serial check.
 */
#include "moab/Core.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#include "TestUtil.hpp"
#include <map>
#include <vector>
#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

using namespace moab;

namespace
{

struct Patch
{
    Core mb;
    std::map< std::pair< int, int >, EntityHandle > verts;  // (i, j) -> vertex at (i, j, 1)
    EntityHandle vertex( int i, int j )
    {
        std::pair< int, int > key( i, j );
        std::map< std::pair< int, int >, EntityHandle >::iterator it = verts.find( key );
        if( it != verts.end() ) return it->second;
        double xyz[3] = { (double)i, (double)j, 1.0 };
        EntityHandle v;
        CHECK_ERR( mb.create_vertex( xyz, v ) );
        verts[key] = v;
        return v;
    }
    EntityHandle quad( int i, int j, int gid )
    {
        EntityHandle conn[4] = { vertex( i, j ), vertex( i + 1, j ), vertex( i + 1, j + 1 ), vertex( i, j + 1 ) };
        EntityHandle q;
        CHECK_ERR( mb.create_element( MBQUAD, conn, 4, q ) );
        CHECK_ERR( mb.tag_set_data( mb.globalId_tag(), &q, 1, &gid ) );
        return q;
    }
};

// index of the Tempest node whose coordinates are those of MOAB vertex v, or -1
int node_of( Interface& mb, const Mesh& mesh, EntityHandle v )
{
    double xyz[3];
    CHECK_ERR( mb.get_coords( &v, 1, xyz ) );
    for( size_t n = 0; n < mesh.nodes.size(); n++ )
        if( mesh.nodes[n].x == xyz[0] && mesh.nodes[n].y == xyz[1] && mesh.nodes[n].z == xyz[2] ) return (int)n;
    return -1;
}

}  // namespace

void test_append_keeps_tempest_mesh_in_step()
{
    Patch p;
    // creation order (0,0), (1,0), (0,1) with GLOBAL_IDs 30, 10, 20: the Tempest face order is
    // ascending GLOBAL_ID, i.e. (1,0), (0,1), (0,0)
    EntityHandle q00 = p.quad( 0, 0, 30 ), q10 = p.quad( 1, 0, 10 ), q01 = p.quad( 0, 1, 20 );
    EntityHandle cov;
    CHECK_ERR( p.mb.create_meshset( MESHSET_SET, cov ) );
    Range cells;
    cells.insert( q00 );
    cells.insert( q10 );
    cells.insert( q01 );
    CHECK_ERR( p.mb.add_entities( cov, cells ) );
    Range cverts;
    CHECK_ERR( p.mb.get_connectivity( cells, cverts ) );
    CHECK_ERR( p.mb.add_entities( cov, cverts ) );

    TempestRemapper remapper( &p.mb );
    remapper.SetMeshSet( Remapper::CoveringMesh, cov, &cells );
    CHECK_ERR( remapper.ConvertMeshToTempest( Remapper::CoveringMesh ) );
    Mesh* mesh = remapper.GetMesh( Remapper::CoveringMesh );
    CHECK( mesh != nullptr );
    CHECK_EQUAL( (size_t)3, mesh->faces.size() );
    CHECK_EQUAL( (size_t)8, mesh->nodes.size() );
    const std::vector< EntityHandle >& ordered = remapper.GetMeshEntitiesOrdered( Remapper::CoveringMesh );
    CHECK_EQUAL( (size_t)3, ordered.size() );
    CHECK_EQUAL( q10, ordered[0] );
    CHECK_EQUAL( q01, ordered[1] );
    CHECK_EQUAL( q00, ordered[2] );

    // Append (1,1) -- GLOBAL_ID 5, smaller than every existing one -- and (2,0), GLOBAL_ID 40.
    EntityHandle q11 = p.quad( 1, 1, 5 ), q20 = p.quad( 2, 0, 40 );
    std::vector< EntityHandle > newCells;
    newCells.push_back( q11 );
    newCells.push_back( q20 );
    Range newVerts;
    newVerts.insert( p.vertex( 2, 2 ) );
    newVerts.insert( p.vertex( 3, 0 ) );
    newVerts.insert( p.vertex( 3, 1 ) );
    CHECK_ERR( remapper.AppendCoverageEntities( newCells, newVerts ) );

    // the list grew behind the existing entries, in the order given, whatever the ids
    CHECK_EQUAL( (size_t)5, ordered.size() );
    CHECK_EQUAL( q10, ordered[0] );
    CHECK_EQUAL( q01, ordered[1] );
    CHECK_EQUAL( q00, ordered[2] );
    CHECK_EQUAL( q11, ordered[3] );
    CHECK_EQUAL( q20, ordered[4] );
    CHECK_EQUAL( (size_t)5, remapper.GetMeshEntities( Remapper::CoveringMesh ).size() );

    // the Tempest mesh followed: one face per ordered entity, three new nodes
    CHECK_EQUAL( (size_t)5, mesh->faces.size() );
    CHECK_EQUAL( (size_t)11, mesh->nodes.size() );
    for( size_t f = 0; f < 5; f++ )
    {
        const EntityHandle* conn;
        int nconn;
        CHECK_ERR( p.mb.get_connectivity( ordered[f], conn, nconn ) );
        CHECK_EQUAL( (size_t)nconn, mesh->faces[f].edges.size() );
        for( int k = 0; k < nconn; k++ )
        {
            // every face node is the node at its vertex's coordinates ...
            CHECK_EQUAL( node_of( p.mb, *mesh, conn[k] ), mesh->faces[f][k] );
            // ... and a vertex the original coverage had keeps its original node
            if( cverts.find( conn[k] ) != cverts.end() ) CHECK( mesh->faces[f][k] < 8 );
            else CHECK( mesh->faces[f][k] >= 8 );
        }
    }
    // the edge map is rebuilt on demand and sees the new faces: 15 distinct edges in the patch (8 horizontal, 7 vertical)
    CHECK( mesh->edgemap.size() == 0 );
    mesh->ConstructEdgeMap( false );
    CHECK_EQUAL( (size_t)15, mesh->edgemap.size() );

    // an entity already in the coverage is refused
    std::vector< EntityHandle > again( 1, q11 );
    CHECK( MB_SUCCESS != remapper.AppendCoverageEntities( again, Range() ) );
}

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#endif
    int result = RUN_TEST( test_append_keeps_tempest_mesh_in_step );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return result;
}
