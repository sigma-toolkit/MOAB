/*
 * imoab_caas_bench.cpp
 *
 * Benchmark (not a regression test) of the coupler's map application as E3SM's driver-moab calls
 * it for a flux mapper (seq_map_map with nonlinear maps): one iMOAB_ApplyScalarProjectionWeights
 * with dual-map CAAS over the high-order map ("apply_caas", filter_type 2) and one plain
 * low-order apply ("apply_lo", filter_type 0), each over a list of fields, on every rank.
 *
 * Setup mirrors the coupler side only: source and target meshes are read straight into coupler
 * applications with a geometric (Zoltan RCB) partition, both maps are loaded from disk with the
 * driver's identifiers (<id> for the low-order map, ho_<id> for the high-order one, which is how
 * iMOAB pairs them), and the coverage is migrated with iMOAB_MigrateMapMesh. Source fields are a
 * deterministic smooth function of the cell's global id, plus norm8wt = 1, and are sent to the
 * coverage once.
 *
 * Reported per call: min / avg / max over ranks of each rank's mean time. A barrier precedes every
 * timed call, so the times exclude imbalance carried in from earlier work. With MOAB_APPLY_TIMERS
 * set, MOAB prints its sub-phase split at iMOAB_Finalize.
 *
 * Answers: an exact digest of every target value, independent of the partition (XOR over owned
 * target cells of a hash of (global id, field, bits of the value)), to compare builds bit for bit.
 *
 * Example (ne256pg2 -> RRSwISC6to18E3r5, Fa2o field counts 20 CAAS + 5 low-order):
 *   mpiexec -n 256 imoab_caas_bench -t ne256pg2_scrip.nc -m ocean.RRSwISC6to18E3r5.mask.scrip.nc \
 *       -l map_..._traave.nc -h map_..._trfvnp2.nc --ncaas 20 --nlo 5 --iterations 20
 */

#include "moab/MOABConfig.h"
#include "moab_mpi.h"  // before iMOAB.h, which uses MPI types
#include "moab/ProgOptions.hpp"
#include "moab/iMOAB.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#define CHECKIERR( rc, message )                                                    \
    if( 0 != ( rc ) )                                                               \
    {                                                                               \
        std::fprintf( stderr, "rank %d: %s (error %d)\n", rank, message, (int)rc ); \
        MPI_Abort( MPI_COMM_WORLD, 1 );                                             \
    }

static int rank = 0, nprocs = 1;

static std::string join( const std::vector< std::string >& v )
{
    std::string s;
    for( size_t i = 0; i < v.size(); ++i )
        s += ( i ? ":" : "" ) + v[i];
    return s;
}

static uint64_t mix( uint64_t x )  // splitmix64 finalizer
{
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

// min / avg / max over ranks of a per-rank value, printed by rank 0
static void report( const char* what, double v )
{
    double mn = 0, mx = 0, sm = 0;
    MPI_Reduce( &v, &mn, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD );
    MPI_Reduce( &v, &mx, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD );
    MPI_Reduce( &v, &sm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD );
    if( !rank ) std::printf( "%-36s min %10.3f  avg %10.3f  max %10.3f ms\n", what, 1e3 * mn, 1e3 * sm / nprocs, 1e3 * mx );
}

int main( int argc, char* argv[] )
{
    MPI_Init( &argc, &argv );
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &nprocs );

    std::string srcFile, tgtFile, loMap, hiMap, mapId = "flux_a2o";
    std::string readOpts = "PARALLEL=READ_PART;PARTITION_METHOD=RCBZOLTAN";
    int ncaas = 20, nlo = 5, iterations = 10, warmup = 2;
    ProgOptions opts( "Coupler map application benchmark (dual-map CAAS + low-order)" );
    opts.addOpt< std::string >( "source,t", "source mesh (e.g. SCRIP grid file)", &srcFile );
    opts.addOpt< std::string >( "target,m", "target mesh (e.g. SCRIP grid file)", &tgtFile );
    opts.addOpt< std::string >( "lo_map,l", "low-order map file", &loMap );
    opts.addOpt< std::string >( "hi_map,h", "high-order map file", &hiMap );
    opts.addOpt< std::string >( "map_id", "low-order map identifier (high-order is ho_<id>)", &mapId );
    opts.addOpt< std::string >( "read_options", "iMOAB_LoadMesh options for both meshes", &readOpts );
    opts.addOpt< int >( "ncaas", "fields per apply_caas call (Fa2o: 20, Fa2l: 34)", &ncaas );
    opts.addOpt< int >( "nlo", "fields per apply_lo call, norm8wt included (Fa2o/Fa2l: 5)", &nlo );
    opts.addOpt< int >( "iterations,n", "timed calls of each kind", &iterations );
    opts.addOpt< int >( "warmup", "untimed calls of each kind first", &warmup );
    opts.parseCommandLine( argc, argv );
    if( srcFile.empty() || tgtFile.empty() || loMap.empty() || hiMap.empty() )
    {
        if( !rank ) std::cerr << "need --source, --target, --lo_map and --hi_map\n";
        MPI_Finalize();
        return 1;
    }
    const std::string hoId = "ho_" + mapId;

    MPI_Comm comm = MPI_COMM_WORLD;
    MPI_Group group;
    MPI_Comm_group( comm, &group );
    CHECKIERR( iMOAB_Initialize( argc, argv ), "init" );
    int srcComp = 5, tgtComp = 17, intxComp = 600, srcApp, tgtApp, intxApp;
    iMOAB_AppID src  = &srcApp;  // iMOAB_AppID is a macro for int*: one declaration each
    iMOAB_AppID tgt  = &tgtApp;
    iMOAB_AppID intx = &intxApp;
    CHECKIERR( iMOAB_RegisterApplication( "CPLSRC", &comm, &srcComp, src ), "register source" );
    CHECKIERR( iMOAB_RegisterApplication( "CPLTGT", &comm, &tgtComp, tgt ), "register target" );
    CHECKIERR( iMOAB_RegisterApplication( "CPLINTX", &comm, &intxComp, intx ), "register intx" );

    double t0      = MPI_Wtime();
    int nghost     = 0;
    CHECKIERR( iMOAB_LoadMesh( src, srcFile.c_str(), readOpts.c_str(), &nghost ), "load source mesh" );
    CHECKIERR( iMOAB_LoadMesh( tgt, tgtFile.c_str(), readOpts.c_str(), &nghost ), "load target mesh" );
    int fv = 3, areas = 3, noAreas = 0;
    CHECKIERR( iMOAB_LoadMapFile( src, tgt, intx, &fv, &fv, &areas, mapId.c_str(), loMap.c_str() ), "load lo map" );
    CHECKIERR( iMOAB_LoadMapFile( src, tgt, intx, &fv, &fv, &noAreas, hoId.c_str(), hiMap.c_str() ), "load hi map" );
    CHECKIERR( iMOAB_MigrateMapMesh( src, intx, &comm, &group, &group, &fv, &srcComp, &intxComp ), "migrate" );
    if( !rank ) std::printf( "setup (meshes, maps, coverage): %.1f s on %d ranks\n", MPI_Wtime() - t0, nprocs );

    // fields: CAAS list and low-order list (the latter ends with norm8wt, as in the driver)
    std::vector< std::string > caasSrc, caasTgt, loSrc, loTgt;
    for( int f = 0; f < ncaas; ++f )
    {
        caasSrc.push_back( "caas_s" + std::to_string( f ) );
        caasTgt.push_back( "caas_t" + std::to_string( f ) );
    }
    for( int f = 0; f + 1 < nlo; ++f )
    {
        loSrc.push_back( "lo_s" + std::to_string( f ) );
        loTgt.push_back( "lo_t" + std::to_string( f ) );
    }
    if( nlo > 0 )
    {
        loSrc.push_back( "norm8wt" );
        loTgt.push_back( "norm8wt_t" );
    }
    std::vector< std::string > allSrc( caasSrc );
    allSrc.insert( allSrc.end(), loSrc.begin(), loSrc.end() );
    int dense = 1, one = 1, idx;
    int denseInt = 0;  // GLOBAL_ID has to be registered with each app before it can be read through iMOAB
    CHECKIERR( iMOAB_DefineTagStorage( src, "GLOBAL_ID", &denseInt, &one, &idx ), "register source GLOBAL_ID" );
    CHECKIERR( iMOAB_DefineTagStorage( tgt, "GLOBAL_ID", &denseInt, &one, &idx ), "register target GLOBAL_ID" );
    for( const auto& n : allSrc )
    {
        CHECKIERR( iMOAB_DefineTagStorage( src, n.c_str(), &dense, &one, &idx ), "define source tag" );
        CHECKIERR( iMOAB_DefineTagStorage( intx, n.c_str(), &dense, &one, &idx ), "define coverage tag" );
    }
    for( const auto& n : caasTgt )
        CHECKIERR( iMOAB_DefineTagStorage( tgt, n.c_str(), &dense, &one, &idx ), "define target tag" );
    for( const auto& n : loTgt )
        CHECKIERR( iMOAB_DefineTagStorage( tgt, n.c_str(), &dense, &one, &idx ), "define target tag" );

    // source values: smooth in the global id (consecutive ids are neighbours on these grids)
    int nv[3], ne[3];
    CHECKIERR( iMOAB_GetMeshInfo( src, nv, ne, nullptr, nullptr, nullptr ), "source info" );
    int nsrc = ne[2], cell = 1;
    std::vector< int > sgid( nsrc );
    CHECKIERR( iMOAB_GetIntTagStorage( src, "GLOBAL_ID", &nsrc, &cell, sgid.data() ), "source ids" );
    std::vector< double > vals( nsrc );
    for( size_t f = 0; f < allSrc.size(); ++f )
    {
        const bool norm = ( allSrc[f] == "norm8wt" );
        for( int i = 0; i < nsrc; ++i )
            vals[i] = norm ? 1.0 : 1.0 + 0.5 * std::sin( 2.0 * M_PI * sgid[i] / ( 4096.0 + 97.0 * f ) + 0.3 * f );
        CHECKIERR( iMOAB_SetDoubleTagStorage( src, allSrc[f].c_str(), &nsrc, &cell, vals.data() ), "set source" );
    }
    const std::string allJoined = join( allSrc );
    CHECKIERR( iMOAB_SendElementTag( src, allJoined.c_str(), &comm, &intxComp ), "send to coverage" );
    CHECKIERR( iMOAB_ReceiveElementTag( intx, allJoined.c_str(), &comm, &srcComp ), "receive on coverage" );
    CHECKIERR( iMOAB_FreeSenderBuffers( src, &intxComp ), "free" );

    const std::string caasS = join( caasSrc ), caasT = join( caasTgt ), loS = join( loSrc ), loT = join( loTgt );
    int caasFilter = 2, plain = 0;
    auto applyCaas = [&]() {
        CHECKIERR( iMOAB_ApplyScalarProjectionWeights( intx, &caasFilter, hoId.c_str(), caasS.c_str(), caasT.c_str() ),
                   "apply_caas" );
    };
    auto applyLo = [&]() {
        CHECKIERR( iMOAB_ApplyScalarProjectionWeights( intx, &plain, mapId.c_str(), loS.c_str(), loT.c_str() ),
                   "apply_lo" );
    };
    for( int it = 0; it < warmup; ++it )
    {
        if( ncaas ) applyCaas();
        if( nlo ) applyLo();
    }
    double tCaas = 0, tLo = 0;
    for( int it = 0; it < iterations; ++it )
    {
        MPI_Barrier( comm );
        double a = MPI_Wtime();
        if( ncaas ) applyCaas();
        tCaas += MPI_Wtime() - a;
        MPI_Barrier( comm );
        a = MPI_Wtime();
        if( nlo ) applyLo();
        tLo += MPI_Wtime() - a;
    }
    if( !rank )
        std::printf( "per call, %d iterations, %d ranks; apply_caas %d fields, apply_lo %d fields\n", iterations, nprocs,
                     ncaas, nlo );
    report( "apply_caas", iterations ? tCaas / iterations : 0.0 );
    report( "apply_lo", iterations ? tLo / iterations : 0.0 );

    // exact, partition-independent digest of every target value
    CHECKIERR( iMOAB_GetMeshInfo( tgt, nv, ne, nullptr, nullptr, nullptr ), "target info" );
    int ntgt = ne[0];  // owned target cells
    int nvis = ne[2];
    std::vector< int > tgid( nvis );
    CHECKIERR( iMOAB_GetIntTagStorage( tgt, "GLOBAL_ID", &nvis, &cell, tgid.data() ), "target ids" );
    std::vector< double > tv( nvis );
    std::vector< std::string > allTgt( caasTgt );
    allTgt.insert( allTgt.end(), loTgt.begin(), loTgt.end() );
    uint64_t digest = 0;
    for( size_t f = 0; f < allTgt.size(); ++f )
    {
        CHECKIERR( iMOAB_GetDoubleTagStorage( tgt, allTgt[f].c_str(), &nvis, &cell, tv.data() ), "target values" );
        for( int i = 0; i < ntgt; ++i )  // owned cells come first
        {
            uint64_t bits;
            std::memcpy( &bits, &tv[i], sizeof bits );
            digest ^= mix( mix( (uint64_t)tgid[i] * 1315423911ULL + f ) ^ bits );
        }
    }
    unsigned long long dg = digest, gdg = 0;
    MPI_Reduce( &dg, &gdg, 1, MPI_UNSIGNED_LONG_LONG, MPI_BXOR, 0, comm );
    if( !rank ) std::printf( "answer digest (all %zu target fields, bitwise): %016llx\n", allTgt.size(), gdg );

    MPI_Group_free( &group );
    CHECKIERR( iMOAB_DeregisterApplication( intx ), "deregister" );
    CHECKIERR( iMOAB_DeregisterApplication( tgt ), "deregister" );
    CHECKIERR( iMOAB_DeregisterApplication( src ), "deregister" );
    CHECKIERR( iMOAB_Finalize(), "finalize" );
    MPI_Finalize();
    return 0;
}
