/**
 * Vertices that a climate grid file places on a meridian seam or a pole must come out of the
 * reader with exactly the coordinates the geometry demands, not with the residue of sin(pi).
 *
 * SCRIP and CESM domain files both store cell corners per cell, so a single geometric vertex is
 * written once per adjacent cell -- and the conventions for a seam are not unique.
 * SCRIPgrid_2x2 uses longitudes in [0,360], writing the Greenwich vertex as 0 in the cells east
 * of it and as 360 in the cells west of it; SCRIPgrid_0.5x0.5 uses [-180,180] and writes the
 * dateline vertex as +180 on one side and -180 on the other. Both are legal.
 *
 * Converted naively, those spellings disagree: sin(0) is 0 but sin(2*pi) is -2.449e-16, and
 * sin(pi) is +1.225e-16. The copies then differ by ~1e-16 in y while agreeing to the bit in x
 * and z. NCHelper::Node3D compares with a 1e-12 tolerance, so the vertex de-duplication calls
 * them one vertex and keeps whichever cell it happened to reach first. In a parallel read that
 * is whichever side of the seam the rank owns, so the mesh a rank builds -- and every overlap
 * area and remap weight derived from it -- stops being reproducible under repartitioning. The
 * same thing happens at the poles, where cos(+/-90) leaves 6.1e-17 of spurious x and y.
 *
 * Both readers that convert lon/lat to Cartesian are covered: NCHelperScrip and NCHelperDomain.
 *
 * The checks are stated as absolute invariants rather than as a comparison between two runs, so
 * one body serves the serial and the parallel case: each rank asserts them over its own
 * vertices, and a rank that holds only one side of a seam fails just as loudly as one that
 * holds both. Run under mpiexec at more than one task count to cover the parallel path.
 */

#include "TestUtil.hpp"
#include "moab/Core.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

using namespace moab;

// SCRIP: 2-degree global grid, longitudes in [0,360] so the Greenwich seam is spelled both ways.
std::string scrip_file = TestDir + "unittest/SCRIPgrid_2x2_nomask_c210211.nc";
// CESM domain: 4x2 global lat-lon whose cell edges land on lon 0/90/180/270/360 and
// lat -90/0/+90, so every corner is an angle whose sine or cosine must be exactly zero.
std::string domain_file = TestDir + "unittest/io/domain.lnd.seam4x2_axisaligned.nc";
// SCRIP: 4x2 band whose seam corner is spelled -0.10227272727272728 east of it and
// 359.89772727272725 west of it -- the two decimals are not 360 apart, so no snapping applies.
std::string inexact_file = TestDir + "unittest/io/scrip.seam4x2_inexact.nc";
// The same band as a CESM domain file.
std::string inexact_domain_file = TestDir + "unittest/io/domain.lnd.seam4x2_inexact.nc";

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#include "moab/ParallelComm.hpp"
#endif

// How close a coordinate has to be to zero before we insist that it *is* zero. Well clear of
// the ~1e-16 residue this test is about, and well below the spacing of any real mesh.
const double seam_window = 1.0e-12;

void test_scrip_seam_vertices_are_exact();
void test_domain_seam_vertices_are_exact();
void test_scrip_inexact_seam_is_order_independent();
void test_domain_inexact_seam_is_order_independent();

static int nprocs()
{
#ifdef MOAB_HAVE_MPI
    int n = 1;
    MPI_Comm_size( MPI_COMM_WORLD, &n );
    return n;
#else
    return 1;
#endif
}

int main( int argc, char* argv[] )
{
    int result = 0;

#ifdef MOAB_HAVE_MPI
    int fail = MPI_Init( &argc, &argv );
    if( fail ) return 1;
#else
    argv[0] = argv[argc - argc];  // silence unused-parameter warnings in serial builds
#endif

    result += RUN_TEST( test_scrip_seam_vertices_are_exact );
    result += RUN_TEST( test_domain_seam_vertices_are_exact );
    result += RUN_TEST( test_scrip_inexact_seam_is_order_independent );
    result += RUN_TEST( test_domain_inexact_seam_is_order_independent );

#ifdef MOAB_HAVE_MPI
    fail = MPI_Finalize();
    if( fail ) return 1;
#endif

    return result;
}

// Shared body. `expect_all_families` is false for the domain grid in parallel, where a rank may
// legitimately hold too few cells to see every kind of seam.
static void check_seam_invariants( const std::string& file, const std::string& parallel_opts,
                                   bool expect_all_families )
{
    Core moab;
    Interface& mb = moab;

    std::string opts;
    if( nprocs() > 1 ) opts = parallel_opts;

    EntityHandle file_set;
    ErrorCode rval = mb.create_meshset( MESHSET_SET, file_set );CHECK_ERR( rval );
    rval = mb.load_file( file.c_str(), &file_set, opts.c_str() );CHECK_ERR( rval );

    Range verts;
    rval = mb.get_entities_by_dimension( file_set, 0, verts );CHECK_ERR( rval );
    CHECK( !verts.empty() );

    std::vector< double > coords( 3 * verts.size() );
    rval = mb.get_coords( verts, &coords[0] );CHECK_ERR( rval );

    // Counters, so a failure says which invariant broke and the test reports real coverage
    // rather than passing because the mesh never reached a seam.
    size_t n_meridian = 0, n_quadrature = 0, n_pole = 0;

    for( size_t i = 0; i < verts.size(); ++i )
    {
        const double x = coords[3 * i], y = coords[3 * i + 1], z = coords[3 * i + 2];

        // On a pole the whole equatorial component vanishes: cos(+/-90) is exactly 0.
        if( fabs( z ) > 1.0 - seam_window )
        {
            ++n_pole;
            CHECK_REAL_EQUAL( 0.0, x, 0.0 );
            CHECK_REAL_EQUAL( 0.0, y, 0.0 );
            continue;
        }

        // On the Greenwich/dateline meridian (lon 0, 180 or 360) y vanishes exactly. This is
        // the invariant the 0-versus-360 and +180-versus--180 spellings used to break.
        if( fabs( y ) < seam_window )
        {
            ++n_meridian;
            CHECK_REAL_EQUAL( 0.0, y, 0.0 );
        }

        // On the lon 90 / 270 meridian x vanishes exactly, for the same reason.
        if( fabs( x ) < seam_window )
        {
            ++n_quadrature;
            CHECK_REAL_EQUAL( 0.0, x, 0.0 );
        }
    }

    if( expect_all_families )
    {
        CHECK( n_meridian > 0 );
        CHECK( n_quadrature > 0 );
        CHECK( n_pole > 0 );
    }
}

void test_scrip_seam_vertices_are_exact()
{
    // A parallel SCRIP read partitions with Zoltan's RCB.
    check_seam_invariants( scrip_file, "PARALLEL=READ_PART;PARTITION_METHOD=RCBZOLTAN",
                           1 == nprocs() );
}

void test_domain_seam_vertices_are_exact()
{
    // Domain files take the structured SQIJ partitioners instead; VARIABLE= reads no field data
    // and NO_CULLING keeps the masked-out cells, matching how the coupler loads these.
    check_seam_invariants( domain_file, "PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;NO_CULLING",
                           1 == nprocs() );
}

// A corner spelled two inexact ways cannot be snapped, so the reader must pick a representative
// that does not depend on which cells it saw first (or which cells a rank owns): the
// componentwise minimum of all copies. Spelling B has the smaller y, and the first cell in the
// file uses spelling A, so keeping the first copy fails here in serial as well as in parallel.
// In parallel the copies also end up on different ranks, which ParallelMergeMesh must reconcile.
static void check_inexact_seam( const std::string& file, const std::string& parallel_opts )
{
    Core moab;
    Interface& mb = moab;

    std::string opts;
    if( nprocs() > 1 ) opts = parallel_opts;

    EntityHandle file_set;
    ErrorCode rval = mb.create_meshset( MESHSET_SET, file_set );CHECK_ERR( rval );
    rval = mb.load_file( file.c_str(), &file_set, opts.c_str() );CHECK_ERR( rval );

    Range verts;
    rval = mb.get_entities_by_dimension( file_set, 0, verts );CHECK_ERR( rval );
    std::vector< double > coords( 3 * verts.size() );
    if( !verts.empty() )
    {
        rval = mb.get_coords( verts, &coords[0] );CHECK_ERR( rval );
    }

    // Same arithmetic as the reader (NCHelperScrip / nc_sincos_degrees).
    const double deg2rad  = acos( -1.0 ) / 180.0;
    const double lonA     = -0.10227272727272728, lonB = 359.89772727272725;
    const double lats[3]  = { -45.0, 10.0, 45.0 };
    size_t n_seam         = 0;
    for( size_t i = 0; i < verts.size(); ++i )
    {
        const double* c = &coords[3 * i];
        if( c[0] <= 0.0 || fabs( c[1] ) > 1.e-2 ) continue;  // not on the seam column
        for( int j = 0; j < 3; j++ )
        {
            const double lat = lats[j] * deg2rad;
            if( fabs( c[2] - sin( lat ) ) > seam_window ) continue;
            const double xa = cos( lat ) * cos( lonA * deg2rad ), ya = cos( lat ) * sin( lonA * deg2rad );
            const double xb = cos( lat ) * cos( lonB * deg2rad ), yb = cos( lat ) * sin( lonB * deg2rad );
            CHECK( ya != yb );  // the two spellings really disagree, or this test proves nothing
            ++n_seam;
            CHECK_REAL_EQUAL( std::min( xa, xb ), c[0], 0.0 );
            CHECK_REAL_EQUAL( std::min( ya, yb ), c[1], 0.0 );
            CHECK_REAL_EQUAL( sin( lat ), c[2], 0.0 );
        }
    }
    if( 1 == nprocs() ) CHECK_EQUAL( (size_t)3, n_seam );
}

void test_scrip_inexact_seam_is_order_independent()
{
    check_inexact_seam( inexact_file, "PARALLEL=READ_PART;PARTITION_METHOD=RCBZOLTAN" );
}

void test_domain_inexact_seam_is_order_independent()
{
    check_inexact_seam( inexact_domain_file, "PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;NO_CULLING" );
}
