/*
 * parallel_write_subset_test: writing a subset of a distributed mesh with PARALLEL=WRITE_PART,
 * where the owner of a shared vertex does not write any cell that uses it. The overlap mesh of
 * a remapping calculation is such a subset when some target cells are masked.
 *
 * Model: one quad per rank around a common center vertex. Rank r and rank r + 1 share the end
 * of the spoke between them, and all ranks share the center, which rank 0 owns. Rank 0 writes
 * a cell of its own far from the center instead of its quad, so another rank has to write the
 * center and the spoke ends of rank 0.
 */
#include "moab/Core.hpp"
#include "moab/ParallelComm.hpp"
#include "TestUtil.hpp"
#include "moab_mpi.h"
#include <cmath>
#include <map>
#include <set>
#include <vector>

using namespace moab;

namespace
{

EntityHandle make_quad( Interface& mb, const int gids[4], const double xy[8], int cell_gid )
{
    Tag gid = mb.globalId_tag();
    EntityHandle conn[4], quad;
    for( int i = 0; i < 4; ++i )
    {
        const double xyz[3] = { xy[2 * i], xy[2 * i + 1], 0.0 };
        CHECK_ERR( mb.create_vertex( xyz, conn[i] ) );
        CHECK_ERR( mb.tag_set_data( gid, conn + i, 1, gids + i ) );
    }
    CHECK_ERR( mb.create_element( MBQUAD, conn, 4, quad ) );
    CHECK_ERR( mb.tag_set_data( gid, &quad, 1, &cell_gid ) );
    return quad;
}

}  // namespace

void test_owner_does_not_write_shared_vertices()
{
    int rank = 0, size = 1;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    const char* file = "parallel_write_subset_test.h5m";

    {
        Core mb;
        ParallelComm pcomm( &mb, MPI_COMM_WORLD );
        // Points 1 to 2 * size lie on a circle, and the center has id 2 * size + 1.
        const int first = 2 * rank;
        int gids[4]     = { 2 * size + 1, 0, 0, 0 };
        double xy[8]    = { 0.0, 0.0 };
        for( int i = 1; i < 4; ++i )
        {
            const int point = ( first + i - 1 ) % ( 2 * size );
            const double t  = 2.0 * 3.14159265358979323846 * point / ( 2 * size );
            gids[i]         = point + 1;
            xy[2 * i]       = std::cos( t );
            xy[2 * i + 1]   = std::sin( t );
        }
        const EntityHandle quad = make_quad( mb, gids, xy, rank + 1 );
        EntityHandle written    = quad;
        EntityHandle mesh, subset;
        CHECK_ERR( mb.create_meshset( MESHSET_SET, mesh ) );
        CHECK_ERR( mb.add_entities( mesh, &quad, 1 ) );
        Range cells;
        cells.insert( quad );
        Tag gid = mb.globalId_tag();
        CHECK_ERR( pcomm.resolve_shared_ents( mesh, cells, 2, 0, NULL, &gid ) );
        if( 0 == rank )
        {
            const int far_gids[4]  = { 2 * size + 2, 2 * size + 3, 2 * size + 4, 2 * size + 5 };
            const double far_xy[8] = { 5.0, 0.0, 6.0, 0.0, 6.0, 1.0, 5.0, 1.0 };
            written                = make_quad( mb, far_gids, far_xy, size + 1 );
        }
        CHECK_ERR( mb.create_meshset( MESHSET_SET, subset ) );
        CHECK_ERR( mb.add_entities( subset, &written, 1 ) );
        CHECK_ERR( mb.write_file( file, NULL, "PARALLEL=WRITE_PART", &subset, 1 ) );
    }
    MPI_Barrier( MPI_COMM_WORLD );
    if( 0 != rank ) return;

    // Every vertex is in the file once, and every quad has its own vertices back.
    Core mb;
    CHECK_ERR( mb.load_file( file ) );
    remove( file );
    Tag gid = mb.globalId_tag();
    Range vertices, quads;
    CHECK_ERR( mb.get_entities_by_type( 0, MBVERTEX, vertices ) );
    CHECK_ERR( mb.get_entities_by_type( 0, MBQUAD, quads ) );
    CHECK_EQUAL( static_cast< size_t >( size ), quads.size() );
    std::set< int > expected, found;
    for( Range::iterator it = quads.begin(); it != quads.end(); ++it )
    {
        int cell = 0, ids[4], count = 0;
        const EntityHandle* conn;
        CHECK_ERR( mb.tag_get_data( gid, &*it, 1, &cell ) );
        CHECK_ERR( mb.get_connectivity( *it, conn, count ) );
        CHECK_EQUAL( 4, count );
        CHECK_ERR( mb.tag_get_data( gid, conn, 4, ids ) );
        for( int i = 0; i < 4; ++i )
        {
            int id = 2 * size + 2 + i;
            if( cell <= size ) id = i == 0 ? 2 * size + 1 : ( 2 * ( cell - 1 ) + i - 1 ) % ( 2 * size ) + 1;
            CHECK_EQUAL( id, ids[i] );
            expected.insert( id );
        }
        CHECK( cell >= 2 && cell <= size + 1 );
    }
    std::vector< int > ids( vertices.size() );
    CHECK_ERR( mb.tag_get_data( gid, vertices, &ids[0] ) );
    found.insert( ids.begin(), ids.end() );
    CHECK_EQUAL( vertices.size(), found.size() );
    CHECK( expected == found );
}

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    int failures = RUN_TEST( test_owner_does_not_write_shared_vertices ), total = 0;
    MPI_Allreduce( &failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
    MPI_Finalize();
    return total;
}
