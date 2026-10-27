/**
 * ParallelMergeMesh matches vertices across ranks within a tolerance, so two copies of one vertex
 * may differ in their last bits (a corner written slightly differently by the cells on either side
 * of a partition boundary). Every rank must end up with the same coordinates for a shared vertex,
 * and with the value a serial merge of all copies gives -- the componentwise minimum -- or the mesh,
 * and everything computed on it, depends on the partition.
 *
 * Rank r owns the unit quad [r, r+1] x [0, 1]. The top corner it shares with rank r+1 is stored as
 * y = 1 + 4e-16 on rank r and y = 1 - 2e-16 on rank r+1 (with x = r+1 written as -0.0 + (r+1)), so
 * keeping the local copy leaves the ranks disagreeing. The bottom corners are bitwise identical
 * except for a -0.0 vs +0.0 in z, which must not leak an order dependent sign into the result.
 */

#include "moab/ParallelComm.hpp"
#include "moab/Core.hpp"
#include "moab_mpi.h"
#include "moab/ParallelMergeMesh.hpp"
#include "MBParallelConventions.h"
#include "TestUtil.hpp"

#include <cmath>
#include <vector>

using namespace moab;

void test_shared_vertex_coords_agree();

int main( int argc, char* argv[] )
{
    MPI_Init( &argc, &argv );
    int result = RUN_TEST( test_shared_vertex_coords_agree );
    MPI_Finalize();
    return result;
}

void test_shared_vertex_coords_agree()
{
    int nproc, rank;
    MPI_Comm_size( MPI_COMM_WORLD, &nproc );
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );

    Core moab;
    Interface* mb = &moab;
    ParallelComm pc( mb, MPI_COMM_WORLD );

    const double r     = rank;
    const double hi    = 1.0 + 4.e-16;  // this rank's copy of its top-right corner
    const double lo    = 1.0 - 2.e-16;  // this rank's copy of its top-left corner
    const double zl    = ( rank % 2 ) ? -0.0 : 0.0;
    double coords[12] = { r, 0.0, zl, r + 1, 0.0, -zl, r + 1, hi, 0.0, r, lo, 0.0 };
    // the outer corners of the strip are not shared; keep them exact
    if( 0 == rank ) coords[10] = 1.0;
    if( nproc - 1 == rank ) coords[7] = 1.0;

    EntityHandle verts[4], quad, part;
    for( int i = 0; i < 4; i++ )
        CHECK_ERR( mb->create_vertex( coords + 3 * i, verts[i] ) );
    CHECK_ERR( mb->create_element( MBQUAD, verts, 4, quad ) );
    CHECK_ERR( mb->create_meshset( MESHSET_SET, part ) );
    CHECK_ERR( mb->add_entities( part, &quad, 1 ) );
    pc.partition_sets().insert( part );

    ParallelMergeMesh pmm( &pc, 1.e-6 );
    CHECK_ERR( pmm.merge( 0, false, 2 ) );

    double out[12];
    CHECK_ERR( mb->get_coords( verts, 4, out ) );

    // top-right is shared with rank+1, whose copy (lo) is smaller; top-left with rank-1, ours is smaller
    if( rank < nproc - 1 ) CHECK_REAL_EQUAL( lo, out[7], 0.0 );
    if( rank > 0 ) CHECK_REAL_EQUAL( lo, out[10], 0.0 );
    // bottom corners: z is +0.0 on every rank, never -0.0
    for( int i = 0; i < 2; i++ )
    {
        CHECK_REAL_EQUAL( 0.0, out[3 * i + 2], 0.0 );
        if( ( 0 == i && rank > 0 ) || ( 1 == i && rank < nproc - 1 ) ) CHECK( !std::signbit( out[3 * i + 2] ) );
    }

    // and every rank agrees: compare the corner shared with rank+1 against rank+1's left corner
    double mine[3] = { out[6], out[7], out[8] }, theirs[3] = { 0, 0, 0 };
    MPI_Status st;
    MPI_Sendrecv( out + 9, 3, MPI_DOUBLE, rank > 0 ? rank - 1 : MPI_PROC_NULL, 0, theirs, 3, MPI_DOUBLE,
                  rank < nproc - 1 ? rank + 1 : MPI_PROC_NULL, 0, MPI_COMM_WORLD, &st );
    if( rank < nproc - 1 )
        for( int d = 0; d < 3; d++ )
            CHECK_REAL_EQUAL( theirs[d], mine[d], 0.0 );
}
