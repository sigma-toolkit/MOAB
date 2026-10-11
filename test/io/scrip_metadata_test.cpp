/**
 * The "ClimateMetadata" tag must describe the file it came from, and nothing else.
 *
 * A SCRIP file with grid_rank 2 is a structured lat-lon grid, so a map built from it has to
 * record src_grid_rank (or dst_grid_rank) 2 with dims (nlat, nlon). An unstructured mesh read
 * from h5m is rank 1 with dims (num_elem). TempestRemapper decides which by asking for this
 * tag after each load, so if the tag answers for a *different* file than the one just read,
 * the map file ends up claiming rank 2 on both sides.
 *
 * Two separate things used to make that happen, and both are checked here:
 *
 *   - the tag was created with a default value taken from the first SCRIP file read, so every
 *     entity that had never been tagged still answered with that file's numbers instead of
 *     reporting "no value";
 *   - the reader stores it on the file set, but the consumer fetched it from the root set,
 *     which has no value of its own and therefore got the default.
 *
 * Together those meant that loading a SCRIP grid and then an h5m mesh into the same instance
 * left the h5m mesh looking like a rank-2 structured grid.
 */

#include "TestUtil.hpp"
#include "moab/Core.hpp"

#include <string>
#include <vector>

using namespace moab;

std::string scrip_file = TestDir + "unittest/SCRIPgrid_2x2_nomask_c210211.nc";
std::string h5m_file   = TestDir + "unittest/sphere_quads_5_ML_0.h5m";

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

void test_climate_metadata_does_not_leak_between_files();

int main( int argc, char* argv[] )
{
    int result = 0;

#ifdef MOAB_HAVE_MPI
    int fail = MPI_Init( &argc, &argv );
    if( fail ) return 1;
#else
    argv[0] = argv[argc - argc];  // silence unused-parameter warnings in serial builds
#endif

    result += RUN_TEST( test_climate_metadata_does_not_leak_between_files );

#ifdef MOAB_HAVE_MPI
    fail = MPI_Finalize();
    if( fail ) return 1;
#endif

    return result;
}

void test_climate_metadata_does_not_leak_between_files()
{
    Core moab;
    Interface& mb = moab;

    // Order matters: the structured grid is read first, so anything that remembers it globally
    // will still be remembering it when the unstructured mesh is read.
    EntityHandle scrip_set, h5m_set;
    ErrorCode rval = mb.create_meshset( MESHSET_SET, scrip_set );CHECK_ERR( rval );
    rval = mb.load_file( scrip_file.c_str(), &scrip_set );CHECK_ERR( rval );

    Tag meta;
    rval = mb.tag_get_handle( "ClimateMetadata", meta );CHECK_ERR( rval );

    // The SCRIP grid is rank 2, so its own set must say so: type 1 is RLL, and the two sizes
    // are the lat/lon extents from grid_dims rather than the flat cell count.
    int scrip_meta[3] = { -1, -1, -1 };
    rval              = mb.tag_get_data( meta, &scrip_set, 1, scrip_meta );CHECK_ERR( rval );
    CHECK_EQUAL( 1, scrip_meta[0] );
    CHECK( scrip_meta[1] > 0 );
    CHECK( scrip_meta[2] > 0 );
    // grid_dims for a structured grid are the two extents, not grid_size twice. The fixture is
    // a 2-degree global grid, so neither extent may equal the total cell count.
    const int ncells = scrip_meta[1] * scrip_meta[2];
    CHECK( scrip_meta[1] != ncells );
    CHECK( scrip_meta[2] != ncells );

    // Now the unstructured mesh. It carries no climate metadata of its own, and asking about
    // it must say exactly that -- not hand back the SCRIP grid's numbers.
    rval = mb.create_meshset( MESHSET_SET, h5m_set );CHECK_ERR( rval );
    rval = mb.load_file( h5m_file.c_str(), &h5m_set );CHECK_ERR( rval );

    int h5m_meta[3] = { -1, -1, -1 };
    rval            = mb.tag_get_data( meta, &h5m_set, 1, h5m_meta );
    CHECK_EQUAL( MB_TAG_NOT_FOUND, rval );

    // The root set is where the consumer used to look. It is not the file set of anything, so
    // it must not answer for a file either.
    EntityHandle root = 0;
    int root_meta[3]  = { -1, -1, -1 };
    rval              = mb.tag_get_data( meta, &root, 1, root_meta );
    CHECK_EQUAL( MB_TAG_NOT_FOUND, rval );
}
