/*
 * imoab_spmv_bench.cpp
 *
 * Benchmark harness (NOT a regression test) for iMOAB_ApplyScalarProjectionWeights
 * with an arbitrary number of fields. Derived from imoab_remap.cpp; intended to run
 * on a single rank so that kernel timings are free of MPI noise.
 *
 * It defines --nfields source tags on the source mesh, fills them with a deterministic
 * analytic function, computes one online map, and then applies the map to all fields
 * --iterations times, either field-by-field (the pre-batching production path, forced with
 * MOAB_SPMV_BATCHED=0) or through the batched sparse-matrix times dense-block path (the
 * default). In "both" mode it also compares the two results bit-for-bit.
 *
 * For production-resolution problems pass --map_file: the map is then loaded from disk
 * (iMOAB_LoadMapFile, FV source and target) instead of being computed online, since a
 * serial intersection of multi-million-cell meshes would take far too long.
 */
#include "moab/MOABConfig.h"

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif
#include "moab/iMOAB.h"
#include "TestUtil.hpp"
#include "moab/ProgOptions.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#define CHECKIERR( ierr, message )                                      \
    if( 0 != ( ierr ) )                                                 \
    {                                                                   \
        printf( "%s (ierr=%d) at line %d\n", message, (int)ierr, __LINE__ ); \
        return 1;                                                       \
    }

static inline double now_s()
{
    return std::chrono::duration< double >( std::chrono::steady_clock::now().time_since_epoch() ).count();
}

static std::string join_names( const std::vector< std::string >& names )
{
    std::string out;
    for( size_t i = 0; i < names.size(); ++i )
    {
        if( i ) out += ":";
        out += names[i];
    }
    return out;
}

struct RunStats
{
    double min_s = 1e30, max_s = 0.0, sum_s = 0.0;
    int n = 0;
    void add( double t )
    {
        min_s = std::min( min_s, t );
        max_s = std::max( max_s, t );
        sum_s += t;
        ++n;
    }
    double avg() const
    {
        return n ? sum_s / n : 0.0;
    }
};

int main( int argc, char* argv[] )
{
    ErrCode ierr;
    std::string atmFilename = TestDir + "unittest/wholeATM_T.h5m";
    std::string ocnFilename = TestDir + "unittest/recMeshOcn.h5m";
    int nfields             = 20;
    int iterations          = 100;
    bool use_se             = false;
    std::string mode        = "both";  // per_field | batched | both
    std::string dumpPrefix;            // if set, write raw target values to <prefix>_{per_field,batched}.bin
    std::string mapFile;               // if set, load this SCRIP/TempestRemap map instead of computing one

    ProgOptions opts;
    opts.addOpt< std::string >( "atmosphere,t", "source mesh filename", &atmFilename );
    opts.addOpt< std::string >( "ocean,m", "target mesh filename", &ocnFilename );
    opts.addOpt< int >( "nfields,f", "number of fields to project per call", &nfields );
    opts.addOpt< int >( "iterations,n", "number of timed apply calls", &iterations );
    opts.addOpt< void >( "se,s", "treat source as cgll order 4 (default: fv order 1)", &use_se );
    opts.addOpt< std::string >( "mode", "per_field | batched | both (default both)", &mode );
    opts.addOpt< std::string >( "dump", "prefix for raw binary dumps of the projected target values", &dumpPrefix );
    opts.addOpt< std::string >( "map_file,w", "load the FV->FV weight map from this file instead of computing it",
                                &mapFile );
    opts.parseCommandLine( argc, argv );

#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
    MPI_Comm comm = MPI_COMM_WORLD;
    int nprocs    = 1;
    MPI_Comm_size( comm, &nprocs );
    if( nprocs != 1 )
    {
        std::cerr << "imoab_spmv_bench is a single-rank benchmark\n";
        MPI_Finalize();
        return 1;
    }
#endif
    ierr = iMOAB_Initialize( argc, argv );
    CHECKIERR( ierr, "failed to initialize MOAB" );

    int atmAppID, ocnAppID, atmocnAppID;
    iMOAB_AppID atmPID    = &atmAppID;
    iMOAB_AppID ocnPID    = &ocnAppID;
    iMOAB_AppID atmocnPID = &atmocnAppID;
    int atmCompID = 10, ocnCompID = 20, atmocnCompID = 100;

#ifdef MOAB_HAVE_MPI
    ierr = iMOAB_RegisterApplication( "SRC-APP", &comm, &atmCompID, atmPID );
    CHECKIERR( ierr, "failed to register source app" );
    ierr = iMOAB_RegisterApplication( "TGT-APP", &comm, &ocnCompID, ocnPID );
    CHECKIERR( ierr, "failed to register target app" );
    ierr = iMOAB_RegisterApplication( "SRC-TGT-CPL", &comm, &atmocnCompID, atmocnPID );
    CHECKIERR( ierr, "failed to register coupler app" );
#else
    ierr = iMOAB_RegisterApplication( "SRC-APP", &atmCompID, atmPID );
    CHECKIERR( ierr, "failed to register source app" );
    ierr = iMOAB_RegisterApplication( "TGT-APP", &ocnCompID, ocnPID );
    CHECKIERR( ierr, "failed to register target app" );
    ierr = iMOAB_RegisterApplication( "SRC-TGT-CPL", &atmocnCompID, atmocnPID );
    CHECKIERR( ierr, "failed to register coupler app" );
#endif

    const char* read_opts = "";
    int num_ghost_layers  = 0;
    ierr = iMOAB_LoadMesh( atmPID, atmFilename.c_str(), read_opts, &num_ghost_layers );
    CHECKIERR( ierr, "failed to load source mesh" );
    ierr = iMOAB_LoadMesh( ocnPID, ocnFilename.c_str(), read_opts, &num_ghost_layers );
    CHECKIERR( ierr, "failed to load target mesh" );

    int nverts[3], nelem[3], nelem_tgt[3];
    ierr = iMOAB_GetMeshInfo( atmPID, nverts, nelem, 0, 0, 0 );
    CHECKIERR( ierr, "failed to get source mesh info" );
    ierr = iMOAB_GetMeshInfo( ocnPID, nverts, nelem_tgt, 0, 0, 0 );
    CHECKIERR( ierr, "failed to get target mesh info" );
    std::cout << "Source mesh: " << nelem[2] << " elements; target mesh: " << nelem_tgt[2] << " elements\n";

    // Discretization choices
    int disc_orders[2]           = { use_se ? 4 : 1, 1 };
    const std::string methods[2] = { use_se ? "cgll" : "fv", "fv" };
    const std::string doftags[2] = { use_se ? "GLOBAL_DOFS" : "GLOBAL_ID", "GLOBAL_ID" };
    const std::string weights_id = "scalar";
    int fMonotoneTypeID = 0, fVolumetric = 0, fValidate = 0, fNoConserve = 0, fNoBubble = 1, fInverseDistanceMap = 0;
    int filter_type = 0;

    // Define N source and N target tags
    int tagType       = DENSE_DOUBLE;
    int srcNDoFs      = disc_orders[0] * disc_orders[0];
    int tgtNDoFs      = 1;
    std::vector< std::string > srcNames( nfields ), tgtNames( nfields );
    for( int f = 0; f < nfields; ++f )
    {
        std::ostringstream s1, s2;
        s1 << "bench_f" << std::setw( 3 ) << std::setfill( '0' ) << f;
        s2 << s1.str() << "_proj";
        srcNames[f] = s1.str();
        tgtNames[f] = s2.str();
        int tagIndex;
        ierr = iMOAB_DefineTagStorage( atmPID, srcNames[f].c_str(), &tagType, &srcNDoFs, &tagIndex );
        CHECKIERR( ierr, "failed to define source field tag" );
        ierr = iMOAB_DefineTagStorage( ocnPID, tgtNames[f].c_str(), &tagType, &tgtNDoFs, &tagIndex );
        CHECKIERR( ierr, "failed to define target field tag" );
    }
    const std::string srcJoined = join_names( srcNames );
    const std::string tgtJoined = join_names( tgtNames );

    // Fill the source fields with a deterministic analytic function (unrolled by tags)
    {
        const size_t per_field = static_cast< size_t >( nelem[2] ) * srcNDoFs;
        std::vector< double > vals( per_field * nfields );
        for( int f = 0; f < nfields; ++f )
            for( size_t i = 0; i < per_field; ++i )
                vals[f * per_field + i] =
                    std::sin( 1.0e-3 * ( 1.0 + f ) * i ) + 0.5 * std::cos( 2.0e-3 * ( i + 7.0 * f ) );
        int len = static_cast< int >( vals.size() ), ent_type = 1;
        ierr = iMOAB_SetDoubleTagStorage( atmPID, srcJoined.c_str(), &len, &ent_type, vals.data() );
        CHECKIERR( ierr, "failed to set source field values" );
    }

    // Map: either load from disk (production-resolution runs) or compute online
    double t0 = now_s();
    if( !mapFile.empty() )
    {
        if( use_se )
        {
            std::cerr << "--map_file currently supports FV source and target only (drop --se)\n";
            return 1;
        }
#if defined( MOAB_HAVE_NETCDF ) || defined( MOAB_HAVE_PNETCDF )
        int src_disc_type = 3;  // FV cells
        int tgt_disc_type = 3;  // FV cells
        int arearead      = 0;  // areas not needed for application
        ierr = iMOAB_LoadMapFile( atmPID, ocnPID, atmocnPID, &src_disc_type, &tgt_disc_type, &arearead,
                                  weights_id.c_str(), mapFile.c_str() );
        CHECKIERR( ierr, "failed to load map file" );
#else
        std::cerr << "--map_file requires a MOAB build with NetCDF or PnetCDF\n";
        return 1;
#endif
        std::cout << "Map load from " << mapFile << ": " << std::fixed << std::setprecision( 3 ) << now_s() - t0
                  << " s\n";
    }
    else
    {
        ierr = iMOAB_ComputeMeshIntersectionOnSphere( atmPID, ocnPID, atmocnPID );
        CHECKIERR( ierr, "failed to compute mesh intersection" );
        ierr = iMOAB_ComputeScalarProjectionWeights( atmocnPID, weights_id.c_str(), methods[0].c_str(),
                                                     &disc_orders[0], methods[1].c_str(), &disc_orders[1], nullptr,
                                                     &fNoBubble, &fMonotoneTypeID, &fVolumetric, &fInverseDistanceMap,
                                                     &fNoConserve, &fValidate, doftags[0].c_str(), doftags[1].c_str() );
        CHECKIERR( ierr, "failed to compute projection weights" );
        std::cout << "Intersection + weights: " << std::fixed << std::setprecision( 3 ) << now_s() - t0 << " s\n";
    }

    // Helper lambda: run `iterations` applies in the given path, return stats and the target data
    auto run_path = [&]( bool batched, RunStats& st, std::vector< double >& tgtOut ) -> int {
        if( batched )
            unsetenv( "MOAB_SPMV_BATCHED" );
        else
            setenv( "MOAB_SPMV_BATCHED", "0", 1 );
        // warm-up
        ErrCode e = iMOAB_ApplyScalarProjectionWeights( atmocnPID, &filter_type, weights_id.c_str(),
                                                        srcJoined.c_str(), tgtJoined.c_str() );
        if( e ) return (int)e;
        for( int it = 0; it < iterations; ++it )
        {
            double ta = now_s();
            e         = iMOAB_ApplyScalarProjectionWeights( atmocnPID, &filter_type, weights_id.c_str(),
                                                            srcJoined.c_str(), tgtJoined.c_str() );
            if( e ) return (int)e;
            st.add( now_s() - ta );
        }
        tgtOut.assign( static_cast< size_t >( nelem_tgt[2] ) * tgtNDoFs * nfields, 0.0 );
        int len = static_cast< int >( tgtOut.size() ), ent_type = 1;
        e = iMOAB_GetDoubleTagStorage( ocnPID, tgtJoined.c_str(), &len, &ent_type, tgtOut.data() );
        return (int)e;
    };

    auto report = [&]( const char* label, const RunStats& st ) {
        std::cout << "[BENCH] " << label << " nfields=" << nfields << " iters=" << st.n << " per-call: min="
                  << std::setprecision( 1 ) << st.min_s * 1e6 << " avg=" << st.avg() * 1e6 << " max=" << st.max_s * 1e6
                  << " us; per-field avg=" << st.avg() * 1e6 / nfields << " us\n";
    };

    RunStats stPer, stBat;
    std::vector< double > outPer, outBat;
    auto dump = [&]( const char* tag, const std::vector< double >& v ) {
        if( dumpPrefix.empty() ) return;
        std::string fn = dumpPrefix + "_" + tag + ".bin";
        FILE* fp       = fopen( fn.c_str(), "wb" );
        if( fp )
        {
            fwrite( v.data(), sizeof( double ), v.size(), fp );
            fclose( fp );
        }
    };
    if( mode == "per_field" || mode == "both" )
    {
        CHECKIERR( run_path( false, stPer, outPer ), "per-field apply failed" );
        report( "per_field", stPer );
        dump( "per_field", outPer );
    }
    if( mode == "batched" || mode == "both" )
    {
        CHECKIERR( run_path( true, stBat, outBat ), "batched apply failed" );
        report( "batched  ", stBat );
        dump( "batched", outBat );
    }
    if( mode == "both" )
    {
        size_t ndiff   = 0;
        double maxdiff = 0.0;
        for( size_t i = 0; i < outPer.size(); ++i )
        {
            if( std::memcmp( &outPer[i], &outBat[i], sizeof( double ) ) != 0 )
            {
                ++ndiff;
                maxdiff = std::max( maxdiff, std::fabs( outPer[i] - outBat[i] ) );
            }
        }
        std::cout << "[BFB] compared " << outPer.size() << " target values: " << ( ndiff ? "MISMATCH" : "IDENTICAL" )
                  << " (differing=" << ndiff << ", max |diff|=" << std::scientific << maxdiff << ")\n";
        std::cout << std::fixed << "[BENCH] speedup (per_field avg / batched avg) = " << std::setprecision( 2 )
                  << stPer.avg() / stBat.avg() << "x\n";
        if( ndiff ) return 2;
    }

    ierr = iMOAB_DeregisterApplication( atmocnPID );
    CHECKIERR( ierr, "failed to de-register coupler app" );
    ierr = iMOAB_DeregisterApplication( ocnPID );
    CHECKIERR( ierr, "failed to de-register target app" );
    ierr = iMOAB_DeregisterApplication( atmPID );
    CHECKIERR( ierr, "failed to de-register source app" );
    ierr = iMOAB_Finalize();
    CHECKIERR( ierr, "failed to finalize MOAB" );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return 0;
}
