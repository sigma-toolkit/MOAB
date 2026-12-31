/**
 * Lloyd smoothing in parallel has to give the result of smoothing in serial.
 *
 * Every rank smooths the whole mesh in serial and its own part of the same mesh in parallel, then
 * compares its owned vertices by global id. The number of sweeps has to agree too. The smoother used to
 * stop on a residual local to the rank, which made this test hang, so it needs a time limit.
 */

#include "moab/Core.hpp"
#include "moab/LloydSmoother.hpp"
#include "moab/ParallelComm.hpp"
#include "MBParallelConventions.h"
#include "moab_mpi.h"
#include "TestUtil.hpp"

#include <map>
#include <string>
#include <vector>

using namespace moab;

const std::string filename = TestDir + "unittest/surfrandomtris-4part.h5m";

void compare_with_serial( double rel_tol )
{
    // serial result, by global id
    Core serial;
    CHECK_ERR( serial.load_file( filename.c_str() ) );
    Range elems, verts;
    CHECK_ERR( serial.get_entities_by_dimension( 0, 2, elems ) );
    CHECK_ERR( serial.get_entities_by_dimension( 0, 0, verts ) );
    LloydSmoother serial_smoother( &serial, NULL, elems, 0, 0, -1.0, rel_tol );
    CHECK_ERR( serial_smoother.perform_smooth() );

    std::vector< int > gids( verts.size() );
    std::vector< double > coords( 3 * verts.size() );
    CHECK_ERR( serial.tag_get_data( serial.globalId_tag(), verts, &gids[0] ) );
    CHECK_ERR( serial.get_coords( verts, &coords[0] ) );
    std::map< int, const double* > expected;
    for( size_t i = 0; i < gids.size(); i++ )
        expected[gids[i]] = &coords[3 * i];

    // parallel result
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_WORLD );
    CHECK_ERR( mb.load_file( filename.c_str(), 0,
                             "PARALLEL=READ_PART;PARTITION=PARALLEL_PARTITION;PARALLEL_RESOLVE_SHARED_ENTS;"
                             "PARALLEL_GHOSTS=2.0.1" ) );
    elems.clear();
    verts.clear();
    CHECK_ERR( mb.get_entities_by_dimension( 0, 2, elems ) );
    CHECK_ERR( mb.get_entities_by_dimension( 0, 0, verts ) );
    LloydSmoother smoother( &mb, &pcomm, elems, 0, 0, -1.0, rel_tol );
    CHECK_ERR( smoother.perform_smooth() );
    CHECK_EQUAL( serial_smoother.num_its(), smoother.num_its() );

    // the smoother must not leave its work tag on the mesh
    Tag centroid;
    CHECK_EQUAL( MB_TAG_NOT_FOUND, mb.tag_get_handle( "LLOYD_SMOOTHER_CENTROID", centroid ) );

    CHECK_ERR( pcomm.filter_pstatus( verts, PSTATUS_NOT_OWNED, PSTATUS_NOT ) );
    gids.resize( verts.size() );
    std::vector< double > owned( 3 * verts.size() );
    CHECK_ERR( mb.tag_get_data( mb.globalId_tag(), verts, &gids[0] ) );
    CHECK_ERR( mb.get_coords( verts, &owned[0] ) );
    for( size_t i = 0; i < gids.size(); i++ )
    {
        CHECK( expected.count( gids[i] ) == 1 );
        for( int d = 0; d < 3; d++ )
            CHECK_REAL_EQUAL( expected[gids[i]][d], owned[3 * i + d], 1.e-12 );
    }
}

void test_loose_tolerance()
{
    compare_with_serial( 1.e-3 );
}

void test_default_tolerance()
{
    compare_with_serial( 1.e-6 );
}

int main( int argc, char* argv[] )
{
    MPI_Init( &argc, &argv );
    int result = 0;
    result += RUN_TEST( test_loose_tolerance );
    result += RUN_TEST( test_default_tolerance );
    MPI_Finalize();
    return result;
}
