/*
 * imoab_empty_task.cpp
 *
 * iMOAB on tasks that hold no entities of an application ("empty tasks"), which happen whenever a
 * component has more tasks than cells to give them (a coupler rank over all-land, a file with fewer
 * parts than ranks). Rank 0 builds a two-quad mesh in block 100; every other rank creates nothing.
 *
 * Checked on every rank:
 *   - creating zero vertices and zero elements succeeds (it used to be an error);
 *   - the collective calls (UpdateMeshInfo, ResolveSharedEntities) complete, i.e. the empty tasks
 *     take part in them instead of leaving the others blocked;
 *   - the global counts agree on every rank;
 *   - the local queries answer "nothing here" on an empty task instead of failing.
 */

#include "moab/MOABConfig.h"
#include "moab_mpi.h"
#include "moab/iMOAB.h"
#include "TestUtil.hpp"

#include <vector>

#define CHECK_IERR( ierr ) CHECK_EQUAL( 0, (int)( ierr ) )

void test_empty_tasks()
{
    int rank = 0, size = 1;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );

    MPI_Comm comm = MPI_COMM_WORLD;
    int compid    = 7, appID = -1;
    iMOAB_AppID pid = &appID;
    CHECK_IERR( iMOAB_RegisterApplication( "EMPTYTASKS", &comm, &compid, pid ) );

    // rank 0: two unit quads sharing an edge; everyone else: nothing
    const bool mine = ( rank == 0 );
    std::vector< double > coords;
    std::vector< int > conn;
    if( mine )
    {
        coords = { 0, 0, 0, 1, 0, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 2, 1, 0 };
        conn   = { 1, 2, 5, 4, 2, 3, 6, 5 };  // 1-based, as iMOAB expects
    }
    int coordsLen = (int)coords.size(), dim = 3;
    CHECK_IERR( iMOAB_CreateVertices( pid, &coordsLen, &dim, coords.data() ) );
    int nElems = mine ? 2 : 0, quad = 3 /* MBQUAD */, nodesPerElem = 4, blockID = 100;
    CHECK_IERR( iMOAB_CreateElements( pid, &nElems, &quad, &nodesPerElem, conn.data(), &blockID ) );

    // collective: must complete with the empty tasks taking part
    CHECK_IERR( iMOAB_UpdateMeshInfo( pid ) );
    int nVerts = mine ? 6 : 0;
    std::vector< int > gids;
    if( mine ) gids = { 1, 2, 3, 4, 5, 6 };
    CHECK_IERR( iMOAB_ResolveSharedEntities( pid, &nVerts, gids.data() ) );

    // the same global picture on every rank
    int globalVerts = -1, globalElems = -1;
    CHECK_IERR( iMOAB_GetGlobalInfo( pid, &globalVerts, &globalElems ) );
    CHECK_EQUAL( 6, globalVerts );
    CHECK_EQUAL( 2, globalElems );

    // local queries: an empty task reports nothing, without an error
    int verts[3], elems[3], blocks[3], sbc[3], vbc[3];
    CHECK_IERR( iMOAB_GetMeshInfo( pid, verts, elems, blocks, sbc, vbc ) );
    CHECK_EQUAL( mine ? 6 : 0, verts[2] );
    CHECK_EQUAL( mine ? 2 : 0, elems[2] );

    // block ids are known on every task (the empty ones hold an empty block 100); this also fills
    // the lookup the block queries below need
    int nBlocks = blocks[2];
    std::vector< int > blockIDs( nBlocks );
    CHECK_IERR( iMOAB_GetBlockID( pid, &nBlocks, blockIDs.data() ) );
    CHECK_EQUAL( 1, nBlocks );
    CHECK_EQUAL( blockID, blockIDs[0] );

    int vertsPerElem = -1, inBlock = -1;
    CHECK_IERR( iMOAB_GetBlockInfo( pid, &blockID, &vertsPerElem, &inBlock ) );
    CHECK_EQUAL( mine ? 2 : 0, inBlock );
    CHECK_EQUAL( mine ? 4 : 0, vertsPerElem );

    std::vector< int > elemGids( inBlock ), elemLids( inBlock );
    CHECK_IERR( iMOAB_GetElementID( pid, &blockID, &inBlock, elemGids.data(), elemLids.data() ) );

    int nOwners = verts[2];
    std::vector< int > owners( nOwners );
    CHECK_IERR( iMOAB_GetVertexOwnership( pid, &nOwners, owners.data() ) );
    for( int o : owners )
        CHECK_EQUAL( 0, o );

    CHECK_IERR( iMOAB_DeregisterApplication( pid ) );
}

int main( int argc, char* argv[] )
{
    MPI_Init( &argc, &argv );
    CHECK_IERR( iMOAB_Initialize( argc, argv ) );
    int result = RUN_TEST( test_empty_tasks );
    CHECK_IERR( iMOAB_Finalize() );
    MPI_Finalize();
    return result;
}
