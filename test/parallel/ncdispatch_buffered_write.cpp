// Parallel write and read through the NCB_BUFFERED backend of MBNcDispatch.
//
// NCB_BUFFERED is what the dispatch layer selects for classic/CDF-5 files when MOAB has
// parallel NetCDF but no PnetCDF (and libnetcdf itself lacks PnetCDF), e.g. for the SCRIP
// map written by TempestOnlineMap::WriteSCRIPMapFile. The backend is forced here so the
// test exercises the same code path in every MPI + NetCDF build. Each rank writes an
// uneven (sometimes empty) slab with the collective put_vara calls; rank 0 then checks the
// file with plain serial nc_* calls, and every rank reads its slab back via the buffered
// read path.

#include "MBNcDispatch.hpp"

#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

using namespace moab;

#define CHECK_NC( call )                                                                                          \
    do                                                                                                            \
    {                                                                                                             \
        int _rc = ( call );                                                                                       \
        if( _rc != NC_NOERR )                                                                                     \
        {                                                                                                         \
            std::cerr << "rank " << rank << ": " #call " failed: " << nc_strerror( _rc ) << " (line " << __LINE__ \
                      << ")" << std::endl;                                                                        \
            return 1;                                                                                             \
        }                                                                                                         \
    } while( 0 )

#define CHECK( cond )                                                                                           \
    do                                                                                                          \
    {                                                                                                           \
        if( !( cond ) )                                                                                         \
        {                                                                                                       \
            std::cerr << "rank " << rank << ": check failed: " #cond " (line " << __LINE__ << ")" << std::endl; \
            return 1;                                                                                           \
        }                                                                                                       \
    } while( 0 )

static const char* kTitle = "buffered write test";

// Slab sizes: even ranks own r+2 doubles, odd ranks own none (rank 0 is non-empty).
// The int variable uses the complementary pattern so rank 0 also writes an empty slab.
static size_t dbl_count( int r )
{
    return ( r % 2 == 0 ) ? (size_t)r + 2 : 0;
}
static size_t int_count( int r )
{
    return ( r % 2 == 1 ) ? (size_t)r + 1 : 0;
}
static double dbl_value( size_t i )
{
    return 0.5 * (double)i + 1.0 / 3.0;
}
static int int_value( size_t i )
{
    return 7 * (int)i - 3;
}

static int write_file( const char* path, int rank, int size )
{
    size_t nD = 0, nI = 0, sD = 0, sI = 0;
    for( int r = 0; r < size; ++r )
    {
        if( r < rank )
        {
            sD += dbl_count( r );
            sI += int_count( r );
        }
        nD += dbl_count( r );
        nI += int_count( r );
    }

    int ncid = -1;
    CHECK_NC( mbnc_create_par( NCB_BUFFERED, MPI_COMM_WORLD, MPI_INFO_NULL, path, NC_CLOBBER | NC_64BIT_DATA, &ncid ) );
    CHECK( mbnc_backend_of( ncid ) == NCB_BUFFERED );
    CHECK_NC( mbnc_put_att_text( ncid, NC_GLOBAL, "title", std::strlen( kTitle ), kTitle ) );
    const int ver = 5;
    CHECK_NC( mbnc_put_att_int( ncid, NC_GLOBAL, "version", NC_INT, 1, &ver ) );

    int dD, dI, dOne;
    CHECK_NC( mbnc_def_dim( ncid, "n_d", nD, &dD ) );
    CHECK_NC( mbnc_def_dim( ncid, "n_i", nI, &dI ) );
    CHECK_NC( mbnc_def_dim( ncid, "one", 1, &dOne ) );
    int vD, vI, vOne;
    CHECK_NC( mbnc_def_var( ncid, "dvals", NC_DOUBLE, 1, &dD, &vD ) );
    CHECK_NC( mbnc_def_var( ncid, "ivals", NC_INT, 1, &dI, &vI ) );
    CHECK_NC( mbnc_def_var( ncid, "scalar", NC_INT, 1, &dOne, &vOne ) );
    // Every rank must see the same ids as rank 0.
    CHECK( vD == 0 && vI == 1 && vOne == 2 );
    CHECK_NC( mbnc_put_att_text( ncid, vD, "units", 7, "degrees" ) );
    CHECK_NC( mbnc_enddef( ncid ) );

    std::vector< double > dv( dbl_count( rank ) );
    for( size_t k = 0; k < dv.size(); ++k )
        dv[k] = dbl_value( sD + k );
    std::vector< int > iv( int_count( rank ) );
    for( size_t k = 0; k < iv.size(); ++k )
        iv[k] = int_value( sI + k );
    size_t cD = dv.size(), cI = iv.size();
    CHECK_NC( mbnc_put_vara_double( ncid, vD, &sD, &cD, dv.empty() ? NULL : dv.data() ) );
    CHECK_NC( mbnc_put_vara_int( ncid, vI, &sI, &cI, iv.empty() ? NULL : iv.data() ) );
    // Rank-0-only write of a global scalar, as the map writer does for grid_dims.
    size_t s0 = 0, c0 = ( rank == 0 ) ? 1 : 0;
    const int scalar = 42;
    CHECK_NC( mbnc_put_vara_int( ncid, vOne, &s0, &c0, ( rank == 0 ) ? &scalar : NULL ) );
    CHECK_NC( mbnc_close( ncid ) );
    return 0;
}

static int check_file_serial( const char* path, int rank, int size )
{
    int ncid = -1, fmt = 0;
    CHECK_NC( nc_open( path, NC_NOWRITE, &ncid ) );
    CHECK_NC( nc_inq_format( ncid, &fmt ) );
    CHECK( fmt == NC_FORMAT_CDF5 );

    char title[64] = { 0 };
    size_t len     = 0;
    CHECK_NC( nc_inq_attlen( ncid, NC_GLOBAL, "title", &len ) );
    CHECK( len == std::strlen( kTitle ) );
    CHECK_NC( nc_get_att_text( ncid, NC_GLOBAL, "title", title ) );
    CHECK( std::string( title ) == kTitle );
    int ver = 0;
    CHECK_NC( nc_get_att_int( ncid, NC_GLOBAL, "version", &ver ) );
    CHECK( ver == 5 );

    size_t nD = 0, nI = 0;
    for( int r = 0; r < size; ++r )
    {
        nD += dbl_count( r );
        nI += int_count( r );
    }
    int dD, dI, vD, vI, vOne;
    size_t lD, lI;
    CHECK_NC( nc_inq_dimid( ncid, "n_d", &dD ) );
    CHECK_NC( nc_inq_dimlen( ncid, dD, &lD ) );
    CHECK_NC( nc_inq_dimid( ncid, "n_i", &dI ) );
    CHECK_NC( nc_inq_dimlen( ncid, dI, &lI ) );
    CHECK( lD == nD && lI == nI );

    CHECK_NC( nc_inq_varid( ncid, "dvals", &vD ) );
    CHECK_NC( nc_inq_varid( ncid, "ivals", &vI ) );
    CHECK_NC( nc_inq_varid( ncid, "scalar", &vOne ) );
    char units[16] = { 0 };
    CHECK_NC( nc_get_att_text( ncid, vD, "units", units ) );
    CHECK( std::string( units ) == "degrees" );

    std::vector< double > dv( nD );
    std::vector< int > iv( nI );
    CHECK_NC( nc_get_var_double( ncid, vD, dv.data() ) );
    if( nI > 0 ) CHECK_NC( nc_get_var_int( ncid, vI, iv.data() ) );
    for( size_t i = 0; i < nD; ++i )
        CHECK( dv[i] == dbl_value( i ) );  // exact: the bytes are copied, not recomputed
    for( size_t i = 0; i < nI; ++i )
        CHECK( iv[i] == int_value( i ) );
    int scalar = 0;
    CHECK_NC( nc_get_var_int( ncid, vOne, &scalar ) );
    CHECK( scalar == 42 );
    CHECK_NC( nc_close( ncid ) );
    return 0;
}

static int read_back_parallel( const char* path, int rank )
{
    size_t sD = 0;
    for( int r = 0; r < rank; ++r )
        sD += dbl_count( r );
    int ncid = -1, vD = -1;
    CHECK_NC( mbnc_open_par( NCB_BUFFERED, MPI_COMM_WORLD, MPI_INFO_NULL, path, NC_NOWRITE, &ncid ) );
    CHECK_NC( mbnc_inq_varid( ncid, "dvals", &vD ) );
    std::vector< double > dv( dbl_count( rank ) );
    size_t cD = dv.size();
    if( cD > 0 )
    {
        CHECK_NC( mbnc_get_vara_double( ncid, vD, &sD, &cD, dv.data() ) );
        for( size_t k = 0; k < cD; ++k )
            CHECK( dv[k] == dbl_value( sD + k ) );
    }
    CHECK_NC( mbnc_close( ncid ) );
    return 0;
}

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    int rank = 0, size = 1;
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );

    // One file per rank count, so the np2/np3/np4 tests can run concurrently.
    const std::string fname = "ncdispatch_buffered_write_np" + std::to_string( size ) + ".nc";
    const char* path        = fname.c_str();
    int fail                = write_file( path, rank, size );
    MPI_Allreduce( MPI_IN_PLACE, &fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD );
    if( !fail )
    {
        if( rank == 0 ) fail = check_file_serial( path, rank, size );
        MPI_Allreduce( MPI_IN_PLACE, &fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD );
    }
    if( !fail )
    {
        fail = read_back_parallel( path, rank );
        MPI_Allreduce( MPI_IN_PLACE, &fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD );
    }
    if( rank == 0 )
    {
        if( !fail ) std::remove( path );
        std::cout << ( fail ? "FAILED" : "PASSED" ) << " on " << size << " ranks" << std::endl;
    }
    MPI_Finalize();
    return fail;
}
