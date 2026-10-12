#include "moab/Core.hpp"
#include "moab/CartVect.hpp"
#include "moab/IntxMesh/Intx2MeshEdges.hpp"
#include "moab/Remapping/MimeticEdgeMap.hpp"
#include "TestUtil.hpp"

#include <mpi.h>
#include <cstdio>
#include <vector>

using namespace moab;

#ifdef MOAB_HAVE_EIGEN3

namespace
{

int any_rank_failed( int my_error )
{
    int result = 0;
    MPI_Allreduce( &my_error, &result, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD );
    return result;
}

#define PCHECK( A )                                                                                                  \
    do                                                                                                               \
    {                                                                                                                \
        if( any_rank_failed( MB_SUCCESS != ( A ) ) )                                                                 \
        {                                                                                                            \
            std::fprintf( stderr, "FAILED at %s:%d\n", __FILE__, __LINE__ );                                        \
            MPI_Finalize();                                                                                          \
            return 1;                                                                                                \
        }                                                                                                            \
    } while( false )

CartVect sphere_point( double x, double y )
{
    CartVect point( 1.0, -y, x );
    point.normalize();
    return point;
}

// Create all four explicit edges for a quad's own local connectivity order,
// add them to `meshset`, and tag each with a unique positive GLOBAL_ID using
// the given base value (base, base+1, base+2, base+3).
ErrorCode create_quad_edges( Interface* mb, EntityHandle meshset, EntityHandle cell, int base )
{
    const EntityHandle* conn = NULL;
    int count                = 0;
    MB_CHK_SET_ERR( mb->get_connectivity( cell, conn, count ), "Failed to get quad connectivity" );
    Tag gid = mb->globalId_tag();
    for( int i = 0; i < count; ++i )
    {
        const int j              = ( i + 1 ) % count;
        const EntityHandle ends[2] = { conn[i], conn[j] };
        EntityHandle edge;
        MB_CHK_SET_ERR( mb->create_element( MBEDGE, ends, 2, edge ), "Failed to create quad edge" );
        const int edge_gid = base + i;
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &edge, 1, &edge_gid ), "Failed to tag quad edge ID" );
        MB_CHK_SET_ERR( mb->add_entities( meshset, &edge, 1 ), "Failed to add quad edge to meshset" );
    }
    return MB_SUCCESS;
}

// Rank 0 owns target quad TA spanning x in [-0.2, 0]; rank 1 owns TB spanning
// x in [0, 0.2]. They share the vertical boundary edge at x=0, y in
// [-0.1, 0.1] -- the one target edge this test exercises cross-rank
// ownership resolution and deduplication for.
ErrorCode build_local_target( Interface* mb, int rank, EntityHandle& meshset, EntityHandle& cell )
{
    const double x0     = ( rank == 0 ) ? -0.2 : 0.0;
    const double x1     = ( rank == 0 ) ? 0.0 : 0.2;
    const double xy[8]  = { x0, -0.1, x1, -0.1, x1, 0.1, x0, 0.1 };

    MB_CHK_SET_ERR( mb->create_meshset( MESHSET_SET, meshset ), "Failed to create target meshset" );
    EntityHandle vertices[4];
    for( int i = 0; i < 4; ++i )
    {
        const CartVect point = sphere_point( xy[2 * i], xy[2 * i + 1] );
        MB_CHK_SET_ERR( mb->create_vertex( point.array(), vertices[i] ), "Failed to create target vertex" );
    }
    MB_CHK_SET_ERR( mb->create_element( MBQUAD, vertices, 4, cell ), "Failed to create target quad" );

    // Shared boundary vertices (same physical points, same GIDs on both ranks):
    // rank 0 local vertex 1,2 == rank 1 local vertex 0,3 == the shared edge at x=0.
    const int shared_low_gid  = 500;  // (0, -0.1)
    const int shared_high_gid = 501;  // (0,  0.1)
    const int own_low_gid     = ( rank == 0 ) ? 100 : 200;  // (x0, -0.1)
    const int own_high_gid    = ( rank == 0 ) ? 101 : 201;  // (x0,  0.1)
    const int vertex_gids[4]  = { rank == 0 ? own_low_gid : shared_low_gid,
                                  rank == 0 ? shared_low_gid : own_low_gid,
                                  rank == 0 ? shared_high_gid : own_high_gid,
                                  rank == 0 ? own_high_gid : shared_high_gid };
    Tag gid = mb->globalId_tag();
    MB_CHK_SET_ERR( mb->tag_set_data( gid, vertices, 4, vertex_gids ), "Failed to set target vertex IDs" );
    const int cell_gid = ( rank == 0 ) ? 10 : 20;
    MB_CHK_SET_ERR( mb->tag_set_data( gid, &cell, 1, &cell_gid ), "Failed to set target cell ID" );

    MB_CHK_SET_ERR( mb->add_entities( meshset, vertices, 4 ), "Failed to add target vertices" );
    MB_CHK_SET_ERR( mb->add_entities( meshset, &cell, 1 ), "Failed to add target cell" );

    // The shared boundary edge gets the SAME GLOBAL_ID on both ranks (700);
    // the other three edges, which are not shared, get rank-specific IDs.
    // create_quad_edges numbers them base+local_edge regardless of which
    // local index happens to be the boundary edge (that differs between
    // ranks given the vertex layout above), so find and re-tag it explicitly
    // by its shared endpoints below.
    MB_CHK_SET_ERR( create_quad_edges( mb, meshset, cell, ( rank == 0 ) ? 710 : 720 ), "Failed to create target edges" );
    // The two shared vertices are at indices {1,2} on rank 0 and {3,0} on
    // rank 1, per the vertex_gids layout above -- NOT simply {0,1}.
    const int shared_low_index               = ( rank == 0 ) ? 1 : 0;
    const int shared_high_index              = ( rank == 0 ) ? 2 : 3;
    const EntityHandle boundary_endpoints[2] = { vertices[shared_low_index], vertices[shared_high_index] };
    Range boundary_candidates;
    MB_CHK_SET_ERR( mb->get_adjacencies( boundary_endpoints, 2, 1, false, boundary_candidates, Interface::INTERSECT ),
                    "Failed to find shared boundary edge" );
    if( boundary_candidates.size() != 1 )
        MB_CHK_SET_ERR( MB_FAILURE, "Expected exactly one boundary edge between the two shared vertices" );
    const EntityHandle boundary_edge = boundary_candidates.front();
    const int shared_edge_gid        = 700;
    MB_CHK_SET_ERR( mb->tag_set_data( gid, &boundary_edge, 1, &shared_edge_gid ), "Failed to tag shared boundary edge ID" );

    return MB_SUCCESS;
}

// A single source quad spanning the whole combined domain, replicated
// identically (same geometry, same GIDs) on both ranks. This models a
// migrated covering set generous enough to resolve every target edge --
// including the boundary one -- independently and identically on both of
// the boundary edge's owning ranks, without needing any contribution from
// the neighboring rank.
ErrorCode build_local_source( Interface* mb, EntityHandle& meshset, EntityHandle& cell )
{
    const double xy[8] = { -0.4, -0.3, 0.4, -0.3, 0.4, 0.3, -0.4, 0.3 };
    MB_CHK_SET_ERR( mb->create_meshset( MESHSET_SET, meshset ), "Failed to create source meshset" );
    EntityHandle vertices[4];
    for( int i = 0; i < 4; ++i )
    {
        const CartVect point = sphere_point( xy[2 * i], xy[2 * i + 1] );
        MB_CHK_SET_ERR( mb->create_vertex( point.array(), vertices[i] ), "Failed to create source vertex" );
    }
    MB_CHK_SET_ERR( mb->create_element( MBQUAD, vertices, 4, cell ), "Failed to create source quad" );
    Tag gid                 = mb->globalId_tag();
    const int vertex_gids[4] = { 801, 802, 803, 804 };
    MB_CHK_SET_ERR( mb->tag_set_data( gid, vertices, 4, vertex_gids ), "Failed to set source vertex IDs" );
    const int cell_gid = 900;
    MB_CHK_SET_ERR( mb->tag_set_data( gid, &cell, 1, &cell_gid ), "Failed to set source cell ID" );
    MB_CHK_SET_ERR( mb->add_entities( meshset, vertices, 4 ), "Failed to add source vertices" );
    MB_CHK_SET_ERR( mb->add_entities( meshset, &cell, 1 ), "Failed to add source cell" );
    MB_CHK_SET_ERR( create_quad_edges( mb, meshset, cell, 600 ), "Failed to create source edges" );
    return MB_SUCCESS;
}

// One whole-edge decomposition record per target edge, each fully
// attributed to the single local source cell (which, per build_local_source,
// geometrically covers the whole target domain).
ErrorCode whole_edge_records( Interface* mb,
                              EntityHandle target_cell,
                              const EdgeDofTopology& target_topology,
                              int source_gid,
                              std::vector< EdgeIntersectionRecord >& records )
{
    const EntityHandle* conn = NULL;
    int count                = 0;
    MB_CHK_SET_ERR( mb->get_connectivity( target_cell, conn, count ), "Failed to get target quad connectivity" );
    records.assign( static_cast< size_t >( count ), EdgeIntersectionRecord() );
    for( int i = 0; i < count; ++i )
    {
        const int j = ( i + 1 ) % count;
        EdgeIntersectionSegment segment;
        segment.subedge           = 0;
        segment.start_vertex      = conn[i];
        segment.end_vertex        = conn[j];
        segment.orientation       = 1;
        segment.source_parent_gid = source_gid;
        segment.source_parent_gids.push_back( source_gid );
        records[static_cast< size_t >( i )].recovered_fraction = 1.0;
        records[static_cast< size_t >( i )].segments.push_back( segment );
    }

    const std::vector< CellEdgeIncidence >& incidence = target_topology.incidences();
    if( incidence.size() != static_cast< size_t >( count ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Target topology incidence count does not match quad edge count" );
    for( size_t i = 0; i < incidence.size(); ++i )
        records[static_cast< size_t >( incidence[i].local_edge )].target_edge = incidence[i].edge;
    return MB_SUCCESS;
}

}  // namespace

#endif  // MOAB_HAVE_EIGEN3

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );

#ifdef MOAB_HAVE_EIGEN3
    int rank = 0, size = 0;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    if( size != 2 )
    {
        if( rank == 0 ) std::fprintf( stderr, "This test requires exactly 2 MPI ranks (got %d)\n", size );
        MPI_Finalize();
        return size == 2 ? 1 : 0;
    }

    // Heap-allocated and intentionally never deleted: ParallelComm's
    // destructor can perform MPI calls, which are illegal after
    // MPI_Finalize(). A stack-local instance would be destroyed during
    // main()'s unwind, after the MPI_Finalize() call below, and hang.
    Interface* mb       = new Core;
    ParallelComm* pcomm = new ParallelComm( mb, MPI_COMM_WORLD );

    EntityHandle target_set, target_cell;
    PCHECK( build_local_target( mb, rank, target_set, target_cell ) );

    EntityHandle source_set, source_cell;
    PCHECK( build_local_source( mb, source_set, source_cell ) );

    Range target_cells;
    target_cells.insert( target_cell );
    PCHECK( pcomm->resolve_shared_ents( 0, target_cells, 2, 1 ) );

    EdgeDofTopology target_topology;
    PCHECK( target_topology.build( mb, target_set ) );
    EdgeDofTopology source_topology;
    PCHECK( source_topology.build( mb, source_set ) );

    std::vector< EdgeIntersectionRecord > records;
    PCHECK( whole_edge_records( mb, target_cell, target_topology, 900, records ) );

    RawUniqueEdgeMap map;
    PCHECK( assemble_raw_unique_edge_map( mb, source_topology, target_topology, records, map ) );
    PCHECK( ( map.target_edge_gids.size() == 4 ) ? MB_SUCCESS : MB_FAILURE );

    PCHECK( validate_shared_edge_global_ids( mb, pcomm, target_topology ) );

    // Determine, before routing, which rank MOAB resolved as the shared
    // boundary edge's owner -- the production code uses exactly this query.
    const EdgeDof* shared_edge_dof = NULL;
    for( size_t i = 0; i < target_topology.edges().size(); ++i )
        if( target_topology.edges()[i].global_id == 700 ) shared_edge_dof = &target_topology.edges()[i];
    PCHECK( shared_edge_dof ? MB_SUCCESS : MB_FAILURE );
    int owner = -1;
    PCHECK( pcomm->get_owner( shared_edge_dof->edge, owner ) );

    PCHECK( route_and_deduplicate_edge_map( mb, pcomm, target_topology, map, 5.0e-13 ) );

    const bool should_own_shared_edge = ( owner == rank );
    size_t found_shared_rows          = 0;
    for( size_t i = 0; i < map.target_edge_gids.size(); ++i )
        if( map.target_edge_gids[i] == 700 ) ++found_shared_rows;
    const size_t expected_rows = should_own_shared_edge ? 4 : 3;
    const size_t expected_shared_rows = should_own_shared_edge ? 1 : 0;

    int local_ok = ( map.target_edge_gids.size() == expected_rows && found_shared_rows == expected_shared_rows &&
                      static_cast< size_t >( map.weights.rows() ) == expected_rows )
                       ? 0
                       : 1;
    if( local_ok )
        std::fprintf( stderr,
                      "rank %d: expected %zu rows (%zu shared) but got %zu rows (%zu shared)\n",
                      rank, expected_rows, expected_shared_rows, map.target_edge_gids.size(), found_shared_rows );
    PCHECK( local_ok == 0 ? MB_SUCCESS : MB_FAILURE );

    if( rank == 0 ) std::printf( "mimetic_edge_map_parallel: PASSED (boundary edge 700 owned by rank %d)\n", owner );
    MPI_Finalize();
    return 0;
#else
    if( argc > 0 && argv ) {}  // silence unused-parameter warnings when Eigen3 is unavailable
    MPI_Finalize();
    return 0;
#endif
}
