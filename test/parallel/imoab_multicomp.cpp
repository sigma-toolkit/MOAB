/*
 * imoab_multicomp.cpp
 *
 * Multi-component ("ensemble") tags through the iMOAB coupling path. A coupler holds each
 * field as one tag with NMEM components (one per ensemble member); components keep scalar tags
 * of the same names. Checks, on any rank count:
 *
 *   1. iMOAB_DefineTagStorage: the same name can be a scalar in a component application and an
 *      NMEM vector in a coupler application on the same rank (stored as "name#NMEM"); asking an
 *      application for a name it already holds with another length or type fails.
 *   2. iMOAB_SendElementTagSlot / iMOAB_ReceiveElementTagSlot: member k moves between a scalar
 *      component tag and component k of the coupler vector, over the migration graph, without
 *      disturbing the other members.
 *   3. iMOAB_ApplyScalarProjectionWeights on a list of NMEM-component tags (one pass over the
 *      matrix for all fields and members) gives, for every member, the same bits as applying the
 *      map to that member alone: low-order, high-order and dual-map CAAS.
 *   4. The mapped members go back to a scalar component tag (slot receive) unchanged.
 *
 * The reference for member k is computed with scalar tags through the unchanged single-field
 * path (component -> coupler -> coverage -> apply) from the same source values.
 */

#include "moab/Core.hpp"
#ifndef MOAB_HAVE_MPI
#error This test requires MPI configuration
#endif

#include "moab_mpi.h"
#include "moab/ParallelComm.hpp"
#include "MBParallelConventions.h"
#include "moab/iMOAB.h"
#include "TestUtil.hpp"
#include "moab/CpuTimer.hpp"
#include "moab/ProgOptions.hpp"
#include "imoab_coupler_utils.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#ifndef MOAB_HAVE_TEMPESTREMAP
#error This test requires MOAB configuration with TempestRemap
#endif

static int NMEM = 3;  // ensemble members (--members)
static const int NFLD = 2;  // fields mapped in one call

// Member- and field-dependent source value, a pure function of the source-cell GLOBAL_ID.
static inline double source_value( int gid, int member, int field )
{
    const double a = 1.732050807568877e-3, b = 1.414213562373095e-3;
    return ( 1.0 + 0.25 * member ) * std::sin( a * gid + 0.3 * field ) + 0.5 * std::cos( b * ( gid + 7 * member ) ) +
           0.1 * field;
}

static bool same_bits( double x, double y )
{
    uint64_t ux, uy;
    std::memcpy( &ux, &x, sizeof( x ) );
    std::memcpy( &uy, &y, sizeof( y ) );
    return ux == uy;
}

// Element count and GLOBAL_IDs of all primary elements of an application.
static int get_elems( iMOAB_AppID pid, std::vector< int >& gids )
{
    int nelems[3] = { 0, 0, 0 };
    CHECKIERR( iMOAB_GetMeshInfo( pid, nullptr, nelems, nullptr, nullptr, nullptr ), "Cannot get mesh info" )
    int n = nelems[2], entType = 1;
    int di = DENSE_INTEGER, one = 1, idx = -1;  // GLOBAL_ID must be in this application's tag map
    CHECKIERR( iMOAB_DefineTagStorage( pid, "GLOBAL_ID", &di, &one, &idx ), "Cannot define GLOBAL_ID" )
    gids.assign( n, 0 );
    if( n ) CHECKIERR( iMOAB_GetIntTagStorage( pid, "GLOBAL_ID", &n, &entType, gids.data() ), "Cannot read GLOBAL_ID" )
    return 0;
}

// Values of one or more tags ("a:b"), tag-major: all entities of the first tag, then the next.
static int get_vals( iMOAB_AppID pid, const char* tag, int n, int ncomp, std::vector< double >& vals )
{
    int ntags = 1;
    for( const char* c = tag; *c; ++c )
        if( *c == ':' ) ntags++;
    vals.assign( (size_t)n * ncomp * ntags, 0.0 );
    int len = n * ncomp * ntags, entType = 1;
    if( n ) CHECKIERR( iMOAB_GetDoubleTagStorage( pid, tag, &len, &entType, vals.data() ), "Cannot get tag values" )
    return 0;
}

static int set_vals( iMOAB_AppID pid, const char* tag, std::vector< double >& vals )
{
    int len = (int)vals.size(), entType = 1;
    if( len ) CHECKIERR( iMOAB_SetDoubleTagStorage( pid, tag, &len, &entType, vals.data() ), "Cannot set tag values" )
    return 0;
}

int main( int argc, char* argv[] )
{
    int rank = -1, nprocs = 0;
    MPI_Group jgroup;
    const iMOAB_String readopts( "PARALLEL=READ_PART;PARTITION=PARALLEL_PARTITION;PARALLEL_RESOLVE_SHARED_ENTS" );

    MPI_Init( &argc, &argv );
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &nprocs );
    MPI_Comm_group( MPI_COMM_WORLD, &jgroup );

    std::string atmFilename = TestDir + "unittest/srcWithSolnTag.h5m";
    std::string ocnFilename = TestDir + "unittest/outTri15_8.h5m";
    int nghlay              = 0;
    int startG1 = 0, endG1 = nprocs - 1, startG2 = 0, endG2 = nprocs - 1, startG4 = 0, endG4 = nprocs - 1;

    ProgOptions opts;
    opts.addOpt< std::string >( "atmosphere,t", "ATM mesh filename (source)", &atmFilename );
    opts.addOpt< std::string >( "ocean,m", "OCN mesh filename (target)", &ocnFilename );
    int repeat = 0;
    opts.addOpt< int >( "members,n", "number of ensemble members (components per tag)", &NMEM );
    opts.addOpt< int >( "repeat,r", "if > 0, time this many batched vs per-member low-order applies", &repeat );
    opts.addOpt< int >( "startAtm,a", "start task for atmosphere layout", &startG1 );
    opts.addOpt< int >( "endAtm,b", "end task for atmosphere layout", &endG1 );
    opts.addOpt< int >( "startOcn,c", "start task for ocean layout", &startG2 );
    opts.addOpt< int >( "endOcn,d", "end task for ocean layout", &endG2 );
    opts.addOpt< int >( "startCoupler,g", "start task for coupler layout", &startG4 );
    opts.addOpt< int >( "endCoupler,j", "end task for coupler layout", &endG4 );
    opts.parseCommandLine( argc, argv );

    MPI_Group atmPEGroup, ocnPEGroup, couPEGroup, joinAtmCouGroup, joinOcnCouGroup;
    MPI_Comm atmComm, ocnComm, couComm, atmCouComm, ocnCouComm;
    CHECKIERR( create_group_and_comm( startG1, endG1, jgroup, &atmPEGroup, &atmComm ), "atm group" )
    CHECKIERR( create_group_and_comm( startG2, endG2, jgroup, &ocnPEGroup, &ocnComm ), "ocn group" )
    CHECKIERR( create_group_and_comm( startG4, endG4, jgroup, &couPEGroup, &couComm ), "cpl group" )
    CHECKIERR( create_joint_comm_group( atmPEGroup, couPEGroup, &joinAtmCouGroup, &atmCouComm ), "atm-cpl" )
    CHECKIERR( create_joint_comm_group( ocnPEGroup, couPEGroup, &joinOcnCouGroup, &ocnCouComm ), "ocn-cpl" )

    CHECKIERR( iMOAB_Initialize( argc, argv ), "Cannot initialize iMOAB" )

    int cmpatm = 1, cmpocn = 2, cplatm = 3, cplocn = 5, mapid = 9;
    int cmpAtmAppID = -1, cmpOcnAppID = -1, cplAtmAppID = -1, cplOcnAppID = -1, mapAppID = -1;
    // iMOAB_AppID is a macro for int*: one declaration per line
    iMOAB_AppID cmpAtmPID = &cmpAtmAppID;
    iMOAB_AppID cmpOcnPID = &cmpOcnAppID;
    iMOAB_AppID cplAtmPID = &cplAtmAppID;
    iMOAB_AppID cplOcnPID = &cplOcnAppID;
    iMOAB_AppID mapPID    = &mapAppID;

    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_RegisterApplication( "CPLATM", &couComm, &cplatm, cplAtmPID ), "register cpl atm" )
        CHECKIERR( iMOAB_RegisterApplication( "CPLOCN", &couComm, &cplocn, cplOcnPID ), "register cpl ocn" )
        CHECKIERR( iMOAB_RegisterApplication( "MAPAO", &couComm, &mapid, mapPID ), "register map app" )
        // coupler applications hold all members; MAPAO inherits this from its source (CPLATM)
        int all = iMOAB_ENSEMBLE_ALL;
        CHECKIERR( iMOAB_SetEnsembleMemberId( cplAtmPID, &all ), "set member cpl atm" )
        CHECKIERR( iMOAB_SetEnsembleMemberId( cplOcnPID, &all ), "set member cpl ocn" )
    }
    if( atmComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_RegisterApplication( "ATMCMP", &atmComm, &cmpatm, cmpAtmPID ), "register atm" )
        CHECKIERR( iMOAB_LoadMesh( cmpAtmPID, atmFilename.c_str(), readopts, &nghlay ), "load atm" )
    }
    if( ocnComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_RegisterApplication( "OCNCMP", &ocnComm, &cmpocn, cmpOcnPID ), "register ocn" )
        CHECKIERR( iMOAB_LoadMesh( cmpOcnPID, ocnFilename.c_str(), readopts, &nghlay ), "load ocn" )
    }

    // ---- migrate both meshes to the coupler ----
    int repart = 0;
#ifdef MOAB_HAVE_ZOLTAN
    repart = 2;
#endif
    if( atmComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_SendMesh( cmpAtmPID, &atmCouComm, &couPEGroup, &cplatm, &repart ), "send atm" )
    if( couComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_ReceiveMesh( cplAtmPID, &atmCouComm, &atmPEGroup, &cmpatm ), "receive atm" )
    if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpAtmPID, &cplatm ), "free atm" )
    if( ocnComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_SendMesh( cmpOcnPID, &ocnCouComm, &couPEGroup, &cplocn, &repart ), "send ocn" )
    if( couComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_ReceiveMesh( cplOcnPID, &ocnCouComm, &ocnPEGroup, &cmpocn ), "receive ocn" )
    if( ocnComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpOcnPID, &cplocn ), "free ocn" )

    // ---- intersection, low/high-order weights, coverage graph ----
    if( couComm != MPI_COMM_NULL )
    {
        int nghlay_cov = 3, nghlay_tgt = 0;
        CHECKIERR( iMOAB_SetMapGhostLayers( mapPID, &nghlay_cov, &nghlay_tgt ), "ghost layers" )
        CHECKIERR( iMOAB_ComputeMeshIntersectionOnSphere( cplAtmPID, cplOcnPID, mapPID ), "intersection" )
        const iMOAB_String fv  = "fv";  // iMOAB_String is a macro: one per declaration
        const iMOAB_String gid = "GLOBAL_ID";
        int order = 1, noBubble = 0, mono = 1, vol = 0, invd = 0, noCons = 0, valid = 0;
        CHECKIERR( iMOAB_ComputeScalarProjectionWeights( mapPID, "scalar", fv, &order, fv, &order, nullptr, &noBubble,
                                                         &mono, &vol, &invd, &noCons, &valid, gid, gid ),
                   "low-order weights" )
        mono  = 0;
        order = 2;
        CHECKIERR( iMOAB_ComputeScalarProjectionWeights( mapPID, "ho_scalar", fv, &order, fv, &order, nullptr,
                                                         &noBubble, &mono, &vol, &invd, &noCons, &valid, gid, gid ),
                   "high-order weights" )
        int meshtype = 3;
        CHECKIERR( iMOAB_ComputeCommGraph( cplAtmPID, mapPID, &couComm, &couPEGroup, &couPEGroup, &meshtype, &meshtype,
                                           &cplatm, &mapid ),
                   "coverage graph" )
    }

    // ---- tags: scalars on the components, NMEM-vectors on the coupler (same names) ----
    const char* fields  = "McA:McB";      // the batched fields
    const char* outLo   = "McLoA:McLoB";  // their low-order, high-order and dual-map images
    const char* outHi   = "McHiA:McHiB";
    const char* outDual = "McDuA:McDuB";
    int dd = DENSE_DOUBLE, di = DENSE_INTEGER, one = 1, nmem = NMEM, idx = -1, two = 2;
    int failures = 0;

    if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DefineTagStorage( cmpAtmPID, "McA:McB:RefSrc", &dd, &one, &idx ), "atm tags" )
    if( ocnComm != MPI_COMM_NULL )
    {
        // members come back as scalars, plus the references sent the ordinary way
        CHECKIERR( iMOAB_DefineTagStorage( cmpOcnPID, "McLoA:McLoB:McDuA:McDuB:RefLoBack:RefDuBack", &dd, &one, &idx ),
                   "ocn tags" )
    }
    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_DefineTagStorage( cplAtmPID, fields, &dd, &nmem, &idx ), "cpl atm vector tags" )
        CHECKIERR( iMOAB_DefineTagStorage( mapPID, fields, &dd, &nmem, &idx ), "coverage vector tags" )
        CHECKIERR( iMOAB_DefineTagStorage( cplOcnPID, "McLoA:McLoB:McHiA:McHiB:McDuA:McDuB", &dd, &nmem, &idx ),
                   "cpl ocn vector tags" )
        CHECKIERR( iMOAB_DefineTagStorage( cplAtmPID, "RefSrc", &dd, &one, &idx ), "ref src" )
        CHECKIERR( iMOAB_DefineTagStorage( mapPID, "RefSrc", &dd, &one, &idx ), "ref src cov" )
        CHECKIERR( iMOAB_DefineTagStorage( cplOcnPID, "RefLo:RefHi:RefDu", &dd, &one, &idx ), "ref tgt" )

        // M0: an application cannot re-ask for a name it holds with another length or type
        if( 0 == iMOAB_DefineTagStorage( cplAtmPID, "McA", &dd, &two, &idx ) )
        {
            std::cout << "FAIL: redefining McA with another length was accepted\n";
            failures++;
        }
        if( 0 == iMOAB_DefineTagStorage( cplAtmPID, "McA", &di, &nmem, &idx ) )
        {
            std::cout << "FAIL: redefining McA with another type was accepted\n";
            failures++;
        }
        // same shape again is fine
        CHECKIERR( iMOAB_DefineTagStorage( cplAtmPID, "McA", &dd, &nmem, &idx ), "redefine same shape" )
    }

    std::vector< int > atmGids;
    if( atmComm != MPI_COMM_NULL )
    {
        int gidIdx = -1;
        CHECKIERR( iMOAB_DefineTagStorage( cmpAtmPID, "GLOBAL_ID", &di, &one, &gidIdx ), "gid" )
        get_elems( cmpAtmPID, atmGids );
    }

    // ---- members -> coupler, one slot at a time over the migration graph ----
    for( int k = 0; k < NMEM; k++ )
    {
        if( atmComm != MPI_COMM_NULL )
        {
            std::vector< double > v( atmGids.size() * NFLD );  // tag-major: all McA, then all McB
            for( int f = 0; f < NFLD; f++ )
                for( size_t e = 0; e < atmGids.size(); e++ )
                    v[f * atmGids.size() + e] = source_value( atmGids[e], k, f );
            set_vals( cmpAtmPID, fields, v );
            int slot0 = 0;
            CHECKIERR( iMOAB_SendElementTagSlot( cmpAtmPID, fields, &atmCouComm, &cplatm, &slot0 ), "slot send" )
        }
        if( couComm != MPI_COMM_NULL )
            CHECKIERR( iMOAB_ReceiveElementTagSlot( cplAtmPID, fields, &atmCouComm, &cmpatm, &k ), "slot receive" )
        if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpAtmPID, &cplatm ), "free" )
    }

    // ---- all members, all fields: coupler -> coverage -> one batched apply per map ----
    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_SendElementTag( cplAtmPID, fields, &couComm, &mapid ), "send to coverage" )
        CHECKIERR( iMOAB_ReceiveElementTag( mapPID, fields, &couComm, &cplatm ), "receive on coverage" )
        CHECKIERR( iMOAB_FreeSenderBuffers( cplAtmPID, &mapid ), "free" )

        int filter = 0;
        CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "scalar", fields, outLo ), "apply lo" )
        CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "ho_scalar", fields, outHi ), "apply hi" )
        filter = 2;
        CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "ho_scalar", fields, outDual ), "apply dual" )
    }

    // The coupler must still hold every member exactly as sent (slot receives did not clobber).
    std::vector< int > cplAtmGids;
    if( couComm != MPI_COMM_NULL )
    {
        int gidIdx = -1;
        CHECKIERR( iMOAB_DefineTagStorage( cplAtmPID, "GLOBAL_ID", &di, &one, &gidIdx ), "gid" )
        get_elems( cplAtmPID, cplAtmGids );
        std::vector< double > v;
        get_vals( cplAtmPID, fields, (int)cplAtmGids.size(), NMEM, v );
        const size_t n = cplAtmGids.size();
        for( int f = 0; f < NFLD; f++ )
            for( size_t e = 0; e < n; e++ )
                for( int k = 0; k < NMEM; k++ )
                    if( !same_bits( v[( f * n + e ) * NMEM + k], source_value( cplAtmGids[e], k, f ) ) )
                    {
                        if( failures < 10 ) std::cout << "FAIL: coupler member " << k << " field " << f << " gid " << cplAtmGids[e] << "\n";
                        failures++;
                    }
    }

    // ---- reference: each member and field alone, through the scalar path ----
    std::vector< int > ocnGids;
    std::vector< double > vecLo, vecHi, vecDu;
    int nOcn = 0;
    if( couComm != MPI_COMM_NULL )
    {
        int gidIdx = -1;
        CHECKIERR( iMOAB_DefineTagStorage( cplOcnPID, "GLOBAL_ID", &di, &one, &gidIdx ), "gid" )
        get_elems( cplOcnPID, ocnGids );
        nOcn = (int)ocnGids.size();
        get_vals( cplOcnPID, outLo, nOcn, NMEM, vecLo );
        get_vals( cplOcnPID, outHi, nOcn, NMEM, vecHi );
        get_vals( cplOcnPID, outDual, nOcn, NMEM, vecDu );
    }
    for( int k = 0; k < NMEM; k++ )
        for( int f = 0; f < NFLD; f++ )
        {
            if( atmComm != MPI_COMM_NULL )
            {
                std::vector< double > v( atmGids.size() );
                for( size_t e = 0; e < atmGids.size(); e++ )
                    v[e] = source_value( atmGids[e], k, f );
                set_vals( cmpAtmPID, "RefSrc", v );
                CHECKIERR( iMOAB_SendElementTag( cmpAtmPID, "RefSrc", &atmCouComm, &cplatm ), "ref send" )
            }
            if( couComm != MPI_COMM_NULL )
                CHECKIERR( iMOAB_ReceiveElementTag( cplAtmPID, "RefSrc", &atmCouComm, &cmpatm ), "ref receive" )
            if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpAtmPID, &cplatm ), "free" )
            if( couComm == MPI_COMM_NULL ) continue;

            CHECKIERR( iMOAB_SendElementTag( cplAtmPID, "RefSrc", &couComm, &mapid ), "ref to coverage" )
            CHECKIERR( iMOAB_ReceiveElementTag( mapPID, "RefSrc", &couComm, &cplatm ), "ref on coverage" )
            CHECKIERR( iMOAB_FreeSenderBuffers( cplAtmPID, &mapid ), "free" )
            int filter = 0;
            CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "scalar", "RefSrc", "RefLo" ), "ref lo" )
            CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "ho_scalar", "RefSrc", "RefHi" ), "ref hi" )
            filter = 2;
            CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "ho_scalar", "RefSrc", "RefDu" ), "ref dual" )

            std::vector< double > rLo, rHi, rDu;
            get_vals( cplOcnPID, "RefLo", nOcn, 1, rLo );
            get_vals( cplOcnPID, "RefHi", nOcn, 1, rHi );
            get_vals( cplOcnPID, "RefDu", nOcn, 1, rDu );
            const char* name[3]                        = { "low-order", "high-order", "dual-map" };
            const std::vector< double >* vec[3] = { &vecLo, &vecHi, &vecDu };
            const std::vector< double >* ref[3] = { &rLo, &rHi, &rDu };
            for( int m = 0; m < 3; m++ )
                for( int e = 0; e < nOcn; e++ )
                    if( !same_bits( ( *vec[m] )[( (size_t)f * nOcn + e ) * NMEM + k], ( *ref[m] )[e] ) )
                    {
                        if( failures < 10 )
                            std::cout << "FAIL: " << name[m] << " member " << k << " field " << f << " gid "
                                      << ocnGids[e] << ": " << ( *vec[m] )[( (size_t)f * nOcn + e ) * NMEM + k]
                                      << " vs " << ( *ref[m] )[e] << "\n";
                        failures++;
                    }
        }

    // ---- members back to the ocean component (slot send, scalar receive) ----
    // Compare with the reference of the last member/field sent the ordinary way.
    std::vector< int > cmpOcnGids;
    if( ocnComm != MPI_COMM_NULL )
    {
        int gidIdx = -1;
        CHECKIERR( iMOAB_DefineTagStorage( cmpOcnPID, "GLOBAL_ID", &di, &one, &gidIdx ), "gid" )
        get_elems( cmpOcnPID, cmpOcnGids );
    }
    // last reference computed above: member NMEM-1, field NFLD-1
    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_SendElementTag( cplOcnPID, "RefLo", &ocnCouComm, &cmpocn ), "ref back send" )
    }
    if( ocnComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_ReceiveElementTag( cmpOcnPID, "RefLoBack", &ocnCouComm, &cplocn ), "ref back receive" )
    if( couComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cplOcnPID, &cmpocn ), "free" )

    int lastSlot = NMEM - 1;
    if( couComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_SendElementTagSlot( cplOcnPID, outLo, &ocnCouComm, &cmpocn, &lastSlot ), "slot back send" )
    if( ocnComm != MPI_COMM_NULL )
    {
        int slot0 = 0;
        CHECKIERR( iMOAB_ReceiveElementTagSlot( cmpOcnPID, outLo, &ocnCouComm, &cplocn, &slot0 ), "slot back receive" )
    }
    if( couComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cplOcnPID, &cmpocn ), "free" )

    if( ocnComm != MPI_COMM_NULL )
    {
        const int n = (int)cmpOcnGids.size();
        std::vector< double > back, refBack;
        get_vals( cmpOcnPID, outLo, n, 1, back );   // McLoA then McLoB, scalars on the component
        get_vals( cmpOcnPID, "RefLoBack", n, 1, refBack );
        for( int e = 0; e < n; e++ )
            if( !same_bits( back[(size_t)( NFLD - 1 ) * n + e], refBack[e] ) )
            {
                if( failures < 10 ) std::cout << "FAIL: member returned to component, gid " << cmpOcnGids[e] << "\n";
                failures++;
            }
    }

    // ---- optional timing: one batched apply vs NFLD*NMEM single-component applies ----
    if( repeat > 0 && couComm != MPI_COMM_NULL )
    {
        int filter = 0;
        MPI_Barrier( couComm );
        double t0 = MPI_Wtime();
        for( int r = 0; r < repeat; r++ )
            CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "scalar", fields, outLo ), "bench batched" )
        MPI_Barrier( couComm );
        double t1 = MPI_Wtime();
        for( int r = 0; r < repeat; r++ )
            for( int m = 0; m < NMEM * NFLD; m++ )
                CHECKIERR( iMOAB_ApplyScalarProjectionWeights( mapPID, &filter, "scalar", "RefSrc", "RefLo" ),
                           "bench scalar" )
        MPI_Barrier( couComm );
        double t2 = MPI_Wtime();
        int rk = -1;
        MPI_Comm_rank( couComm, &rk );
        if( !rk )
            std::cout << " timing (" << repeat << " reps, " << NFLD << " fields x " << NMEM
                      << " members): batched " << ( t1 - t0 ) / repeat * 1e3 << " ms/call, single-component "
                      << ( t2 - t1 ) / repeat * 1e3 << " ms per " << NFLD * NMEM << " calls, speedup "
                      << ( t2 - t1 ) / ( t1 - t0 ) << "x\n";
    }

    // ================= automatic slots from ensemble member ids =================
    // Member 0 is the migrated component (default member id 0); members 1..NMEM-1 are separate
    // component applications attached to the coupler mesh with iMOAB_ComputeCommGraph, each with
    // its member id. Plain iMOAB_SendElementTag / iMOAB_ReceiveElementTag must then put each
    // member in its own component of the coupler's vector tags, and send it back the same way.
    if( couComm != MPI_COMM_NULL )
    {
        int mapMember = 0;
        CHECKIERR( iMOAB_GetEnsembleMemberId( mapPID, &mapMember ), "get member map" )
        if( mapMember != iMOAB_ENSEMBLE_ALL )
        {
            std::cout << "FAIL: intersection app did not inherit the all-members id (" << mapMember << ")\n";
            failures++;
        }
        CHECKIERR( iMOAB_DefineTagStorage( cplAtmPID, "MeA:MeB", &dd, &nmem, &idx ), "member vector tags" )
    }
    std::vector< int > memberAppID( NMEM, -1 ), memberCompId( NMEM, 0 );
    for( int k = 1; k < NMEM; k++ )
    {
        memberCompId[k] = 100 + k;
        iMOAB_AppID mpid = &memberAppID[k];
        if( atmComm != MPI_COMM_NULL )
        {
            std::string nm = "ATMMEM" + std::to_string( k );
            CHECKIERR( iMOAB_RegisterApplication( nm.c_str(), &atmComm, &memberCompId[k], mpid ), "register member" )
            CHECKIERR( iMOAB_LoadMesh( mpid, atmFilename.c_str(), readopts, &nghlay ), "load member mesh" )
            CHECKIERR( iMOAB_SetEnsembleMemberId( mpid, &k ), "set member id" )
            CHECKIERR( iMOAB_DefineTagStorage( mpid, "MeA:MeB", &dd, &one, &idx ), "member scalar tags" )
        }
        int meshtype = 3;
        if( atmCouComm != MPI_COMM_NULL )  // collective over the joint communicator only
            CHECKIERR( iMOAB_ComputeCommGraph( mpid, cplAtmPID, &atmCouComm, &atmPEGroup, &couPEGroup, &meshtype,
                                               &meshtype, &memberCompId[k], &cplatm ),
                       "attach member to coupler mesh" )
    }
    if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DefineTagStorage( cmpAtmPID, "MeA:MeB", &dd, &one, &idx ), "tags" )
    for( int k = 0; k < NMEM; k++ )
    {
        iMOAB_AppID src = ( k == 0 ) ? cmpAtmPID : &memberAppID[k];
        int srcCtx      = ( k == 0 ) ? cmpatm : memberCompId[k];
        if( atmComm != MPI_COMM_NULL )
        {
            std::vector< int > gids;
            get_elems( src, gids );
            std::vector< double > v( gids.size() * NFLD );
            for( int f = 0; f < NFLD; f++ )
                for( size_t e = 0; e < gids.size(); e++ )
                    v[f * gids.size() + e] = source_value( gids[e], k, f );
            set_vals( src, "MeA:MeB", v );
            CHECKIERR( iMOAB_SendElementTag( src, "MeA:MeB", &atmCouComm, &cplatm ), "plain send member" )
        }
        if( couComm != MPI_COMM_NULL )
            CHECKIERR( iMOAB_ReceiveElementTag( cplAtmPID, "MeA:MeB", &atmCouComm, &srcCtx ), "plain receive member" )
        if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( src, &cplatm ), "free" )
    }
    if( couComm != MPI_COMM_NULL )
    {
        std::vector< double > v;
        get_vals( cplAtmPID, "MeA:MeB", (int)cplAtmGids.size(), NMEM, v );
        const size_t n = cplAtmGids.size();
        for( int f = 0; f < NFLD; f++ )
            for( size_t e = 0; e < n; e++ )
                for( int k = 0; k < NMEM; k++ )
                    if( !same_bits( v[( f * n + e ) * NMEM + k], source_value( cplAtmGids[e], k, f ) ) )
                    {
                        if( failures < 10 )
                            std::cout << "FAIL: automatic slot, member " << k << " field " << f << " gid "
                                      << cplAtmGids[e] << ": got " << v[( f * n + e ) * NMEM + k] << " want "
                                      << source_value( cplAtmGids[e], k, f ) << " (slot0 " << v[( f * n + e ) * NMEM]
                                      << ")\n";
                        failures++;
                    }
    }

    // Back to the ocean: member 0 over the migration graph (cmpOcn), the last member to a
    // separate component application. Plain sends must deliver that member's component;
    // compare with an explicit slot transfer of the same values.
    int lastId = 200, ocnLastAppID = -1;
    iMOAB_AppID ocnLastPID = &ocnLastAppID;
    if( ocnComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_RegisterApplication( "OCNLAST", &ocnComm, &lastId, ocnLastPID ), "register ocn member" )
        CHECKIERR( iMOAB_LoadMesh( ocnLastPID, ocnFilename.c_str(), readopts, &nghlay ), "load ocn member" )
        int lastMember = NMEM - 1;
        CHECKIERR( iMOAB_SetEnsembleMemberId( ocnLastPID, &lastMember ), "set ocn member" )
        CHECKIERR( iMOAB_DefineTagStorage( ocnLastPID, "McLoA:McLoB:ChkA:ChkB", &dd, &one, &idx ), "ocn member tags" )
        CHECKIERR( iMOAB_DefineTagStorage( cmpOcnPID, "ChkA:ChkB", &dd, &one, &idx ), "chk tags" )
    }
    if( ocnCouComm != MPI_COMM_NULL )  // collective over the joint communicator only
    {
        int meshtype = 3;
        CHECKIERR( iMOAB_ComputeCommGraph( ocnLastPID, cplOcnPID, &ocnCouComm, &ocnPEGroup, &couPEGroup, &meshtype,
                                           &meshtype, &lastId, &cplocn ),
                   "attach ocn member" )
    }
    struct Back
    {
        iMOAB_AppID pid;
        int ctxAtCpl;  // context the coupler sends with
        int slot;
    };
    Back back[2] = { { cmpOcnPID, cmpocn, 0 }, { ocnLastPID, lastId, NMEM - 1 } };
    for( int b = 0; b < 2; b++ )
    {
        // automatic: plain send of the vector tags
        if( couComm != MPI_COMM_NULL )
            CHECKIERR( iMOAB_SendElementTag( cplOcnPID, outLo, &ocnCouComm, &back[b].ctxAtCpl ), "plain send back" )
        if( ocnComm != MPI_COMM_NULL )
            CHECKIERR( iMOAB_ReceiveElementTag( back[b].pid, outLo, &ocnCouComm, &cplocn ), "plain receive back" )
        if( couComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cplOcnPID, &back[b].ctxAtCpl ), "free" )
        // explicit slot of the same member, into ChkA:ChkB
        if( couComm != MPI_COMM_NULL )
        {
            // the explicit API sends the given slot whatever the member ids
            CHECKIERR( iMOAB_SendElementTagSlot( cplOcnPID, outLo, &ocnCouComm, &back[b].ctxAtCpl, &back[b].slot ),
                       "slot send back" )
        }
        if( ocnComm != MPI_COMM_NULL )
        {
            int slot0 = 0;
            // the receiving side is scalar: ChkA:ChkB get the values as sent
            CHECKIERR( iMOAB_ReceiveElementTagSlot( back[b].pid, "ChkA:ChkB", &ocnCouComm, &cplocn, &slot0 ),
                       "slot receive back" )
        }
        if( couComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cplOcnPID, &back[b].ctxAtCpl ), "free" )
        if( ocnComm != MPI_COMM_NULL )
        {
            std::vector< int > g;
            get_elems( back[b].pid, g );
            std::vector< double > got, chk;
            get_vals( back[b].pid, outLo, (int)g.size(), 1, got );
            get_vals( back[b].pid, "ChkA:ChkB", (int)g.size(), 1, chk );
            for( size_t e = 0; e < got.size(); e++ )
                if( !same_bits( got[e], chk[e] ) )
                {
                    if( failures < 10 ) std::cout << "FAIL: automatic slot back to member " << back[b].slot << "\n";
                    failures++;
                }
        }
    }
    if( ocnComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DeregisterApplication( ocnLastPID ), "deregister ocn member" )
    for( int k = 1; k < NMEM; k++ )
        if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DeregisterApplication( &memberAppID[k] ), "deregister member" )

    int allFailures = 0;
    MPI_Allreduce( &failures, &allFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
    if( !rank )
        std::cout << " imoab_multicomp: " << NMEM << " members x " << NFLD << " fields on " << nprocs << " ranks: "
                  << ( allFailures ? "FAILED" : "all members bitwise equal to single-member applies" ) << " ("
                  << allFailures << " mismatches)\n";

    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_DeregisterApplication( mapPID ), "deregister map" )
        CHECKIERR( iMOAB_DeregisterApplication( cplOcnPID ), "deregister cpl ocn" )
        CHECKIERR( iMOAB_DeregisterApplication( cplAtmPID ), "deregister cpl atm" )
    }
    if( ocnComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DeregisterApplication( cmpOcnPID ), "deregister ocn" )
    if( atmComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DeregisterApplication( cmpAtmPID ), "deregister atm" )
    CHECKIERR( iMOAB_Finalize(), "Cannot finalize iMOAB" )

    if( MPI_COMM_NULL != atmCouComm ) MPI_Comm_free( &atmCouComm );
    if( MPI_COMM_NULL != ocnCouComm ) MPI_Comm_free( &ocnCouComm );
    if( MPI_COMM_NULL != atmComm ) MPI_Comm_free( &atmComm );
    if( MPI_COMM_NULL != ocnComm ) MPI_Comm_free( &ocnComm );
    if( MPI_COMM_NULL != couComm ) MPI_Comm_free( &couComm );
    MPI_Group_free( &joinAtmCouGroup );
    MPI_Group_free( &joinOcnCouGroup );
    MPI_Group_free( &atmPEGroup );
    MPI_Group_free( &ocnPEGroup );
    MPI_Group_free( &couPEGroup );
    MPI_Group_free( &jgroup );
    MPI_Finalize();
    return allFailures ? 1 : 0;
}
