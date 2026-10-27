/*
 * imoab_gll_target.cpp
 *
 * Online iMOAB projection onto a continuous spectral-element (CGLL) target, checked for the two
 * properties the cross-rank row assembly promises:
 *
 *   1. every element copy of a shared target DoF carries the same value, bitwise, in one run
 *      (each rank applies its own copy of the assembled row; nothing is reduced afterwards);
 *   2. the per-DoF result is bitwise identical for any number of ranks (the row is the same
 *      multiset of terms summed in the same order everywhere, and the apply sums each row in
 *      ascending global column id).
 *
 * Layout: source component, target component and coupler all live on the ranks given by the
 * -a/-b, -c/-d, -g/-j task ranges (default: every rank). The source field is a deterministic
 * function of the source DoF id, seeded on the component mesh and carried to the coverage by
 * the usual two hops (component -> coupler copy -> coverage). The coverage communication graph
 * is built AFTER the weights, as an assembled CGLL target requires (the row assembly may add
 * source cells to the coverage).
 *
 * Output: one digest file <prefix>_<kernel>_<nranks>.txt with a line "<dof> <value %.17e>" per
 * unique target DoF, ascending; the shared-copy check fails the run (non-zero exit) before the
 * digest is written if two copies of one DoF differ.
 *
 * Options: -t/-m meshes; --src_disc/--tgt_disc (fv|cgll|dgll), --src_order/--tgt_order,
 * --src_dof_tag/--tgt_dof_tag; -w <prefix> writes the computed map to <prefix>.nc; -o digest
 * prefix; --legacy runs the legacy per-rank assembly instead (sets MOAB_GLL_ASSEMBLY=legacy),
 * whose shared-copy check is expected to fail at np > 1 and is reported, not enforced.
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

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifndef MOAB_HAVE_TEMPESTREMAP
#error This test requires MOAB configuration with TempestRemap
#endif

// Deterministic source field as a function of the source DoF id (cell GLOBAL_ID for FV, node id
// for GLL). Two non-commensurate frequencies keep every column of the map in play.
static inline double source_from_dof( int dof )
{
    const double a = 1.732050807568877e-3;
    const double b = 1.414213562373095e-3;
    return std::sin( a * dof ) + 0.5 * std::cos( b * ( dof + 7 ) );
}

// Gather (dof, value) pairs -- one per element slot -- on the coupler root, sort by dof, fail
// if two slots of one dof disagree bitwise, then write one line per unique dof.
// Returns 0 on success, 1 on a shared-copy mismatch, 2 on an I/O error.
static int digest_shared_dofs( MPI_Comm comm,
                               int rankInComm,
                               const std::vector< int >& dofs,
                               const std::vector< double >& vals,
                               const std::string& outFilename,
                               bool enforceConsistency )
{
    int nLocal = (int)dofs.size();
    int nProcs = 0;
    MPI_Comm_size( comm, &nProcs );
    std::vector< int > counts( nProcs, 0 ), displs( nProcs, 0 );
    MPI_Gather( &nLocal, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm );
    int nTotal = 0;
    if( rankInComm == 0 )
        for( int p = 0; p < nProcs; ++p )
        {
            displs[p] = nTotal;
            nTotal += counts[p];
        }
    std::vector< int > allDofs( rankInComm == 0 ? nTotal : 0 );
    std::vector< double > allVals( rankInComm == 0 ? nTotal : 0 );
    MPI_Gatherv( dofs.data(), nLocal, MPI_INT, allDofs.data(), counts.data(), displs.data(), MPI_INT, 0, comm );
    MPI_Gatherv( vals.data(), nLocal, MPI_DOUBLE, allVals.data(), counts.data(), displs.data(), MPI_DOUBLE, 0,
                 comm );
    int rc = 0;
    if( rankInComm == 0 )
    {
        std::vector< std::pair< int, double > > pairs( nTotal );
        for( int i = 0; i < nTotal; ++i ) pairs[i] = std::make_pair( allDofs[i], allVals[i] );
        std::stable_sort( pairs.begin(), pairs.end(),
                          []( const std::pair< int, double >& x, const std::pair< int, double >& y ) {
                              return x.first < y.first;
                          } );
        int nShared = 0, nMismatch = 0, nUnique = 0;
        for( int i = 0; i < nTotal; ++i )
        {
            if( i && pairs[i].first == pairs[i - 1].first )
            {
                nShared++;
                if( std::memcmp( &pairs[i].second, &pairs[i - 1].second, sizeof( double ) ) != 0 )
                {
                    if( nMismatch < 5 )
                        std::cerr << "  shared DoF " << pairs[i].first << ": copies differ, "
                                  << std::scientific << std::setprecision( 17 ) << pairs[i - 1].second << " vs "
                                  << pairs[i].second << "\n";
                    nMismatch++;
                }
            }
            else
                nUnique++;
        }
        std::cout << " " << nTotal << " target DoF slots, " << nUnique << " unique DoFs, " << nShared
                  << " duplicate slots, " << nMismatch << " bitwise mismatches\n";
        if( nMismatch && enforceConsistency )
        {
            std::cerr << "ERROR: " << nMismatch << " shared target DoF copies differ bitwise\n";
            rc = 1;
        }
        else
        {
            std::ofstream out( outFilename.c_str() );
            if( !out )
            {
                std::cerr << "ERROR: cannot open digest file " << outFilename << "\n";
                rc = 2;
            }
            else
            {
                char buf[64];
                for( int i = 0; i < nTotal; ++i )
                {
                    if( i && pairs[i].first == pairs[i - 1].first ) continue;
                    std::snprintf( buf, sizeof( buf ), "%d %.17e\n", pairs[i].first, pairs[i].second );
                    out << buf;
                }
            }
        }
    }
    MPI_Bcast( &rc, 1, MPI_INT, 0, comm );
    return rc;
}

static int order_of( const std::string& disc, int order )
{
    return ( disc == "fv" ? 1 : order );
}

int main( int argc, char* argv[] )
{
    moab::CpuTimer timer;
    double timer_ops;
    std::string opName;

    int rankInGlobalComm = -1, numProcesses = 0;
    MPI_Group jgroup;
    const iMOAB_String readopts( "PARALLEL=READ_PART;PARTITION=PARALLEL_PARTITION;PARALLEL_RESOLVE_SHARED_ENTS" );

    MPI_Init( &argc, &argv );
    MPI_Comm_rank( MPI_COMM_WORLD, &rankInGlobalComm );
    MPI_Comm_size( MPI_COMM_WORLD, &numProcesses );
    MPI_Comm_group( MPI_COMM_WORLD, &jgroup );

    int rankInSrcComm = -1, rankInTgtComm = -1, rankInCouComm = -1;

    std::string srcFilename = TestDir + "unittest/srcWithSolnTag.h5m";
    std::string tgtFilename = TestDir + "unittest/wholeATM_T.h5m";
    std::string srcDisc = "fv", tgtDisc = "cgll";
    int srcOrder = 1, tgtOrder = 4;
    std::string srcDofTag = "GLOBAL_ID", tgtDofTag = "GLOBAL_DOFS";
    std::string digestPrefix = "gll_target_digest";
    std::string writeMapPrefix;
    std::string loadMapFile;
    bool legacy = false;
    bool graphBeforeWeights = false;

    int nghlay  = 0;
    int startG1 = 0, endG1 = numProcesses - 1;
    int startG2 = 0, endG2 = numProcesses - 1;
    int startG4 = 0, endG4 = numProcesses - 1;

    ProgOptions opts;
    opts.addOpt< std::string >( "source,t", "source mesh filename", &srcFilename );
    opts.addOpt< std::string >( "target,m", "target mesh filename", &tgtFilename );
    opts.addOpt< std::string >( "src_disc", "source discretization: fv | cgll | dgll", &srcDisc );
    opts.addOpt< std::string >( "tgt_disc", "target discretization: fv | cgll | dgll", &tgtDisc );
    opts.addOpt< int >( "src_order", "source order (np for GLL)", &srcOrder );
    opts.addOpt< int >( "tgt_order", "target order (np for GLL)", &tgtOrder );
    opts.addOpt< std::string >( "src_dof_tag", "source DoF tag (GLOBAL_ID for FV, GLOBAL_DOFS for GLL)", &srcDofTag );
    opts.addOpt< std::string >( "tgt_dof_tag", "target DoF tag (GLOBAL_ID for FV, GLOBAL_DOFS for GLL)", &tgtDofTag );
    opts.addOpt< std::string >( "digest_prefix,o", "digest filename prefix", &digestPrefix );
    opts.addOpt< std::string >( "write_map,w", "write the computed map to <prefix>.nc", &writeMapPrefix );
    opts.addOpt< std::string >( "load_map,l",
                                "load the map from this file instead of computing it (iMOAB_LoadMapFile + "
                                "iMOAB_MigrateMapMesh); digests are then named 'reload'",
                                &loadMapFile );
    opts.addOpt< void >( "legacy", "use the legacy per-rank GLL row assembly (MOAB_GLL_ASSEMBLY=legacy)", &legacy );
    opts.addOpt< void >( "graph_before_weights",
                         "build the coverage communication graph before the weights, as E3SM's ice->atm and "
                         "lnd->atm do; iMOAB must then rebuild it when the row assembly extends the coverage",
                         &graphBeforeWeights );
    opts.addOpt< int >( "startSrc,a", "start task for source layout", &startG1 );
    opts.addOpt< int >( "endSrc,b", "end task for source layout", &endG1 );
    opts.addOpt< int >( "startTgt,c", "start task for target layout", &startG2 );
    opts.addOpt< int >( "endTgt,d", "end task for target layout", &endG2 );
    opts.addOpt< int >( "startCoupler,g", "start task for coupler layout", &startG4 );
    opts.addOpt< int >( "endCoupler,j", "end task for coupler layout", &endG4 );
    opts.parseCommandLine( argc, argv );

    if( legacy ) setenv( "MOAB_GLL_ASSEMBLY", "legacy", 1 );
    srcOrder                = order_of( srcDisc, srcOrder );
    tgtOrder                = order_of( tgtDisc, tgtOrder );
    const int srcNDofsPerEl = srcOrder * srcOrder;
    const int tgtNDofsPerEl = tgtOrder * tgtOrder;
    const bool tgtShared    = ( tgtDisc == "cgll" );

    if( !rankInGlobalComm )
    {
        std::cout << " === imoab_gll_target ===\n"
                  << " source    : " << srcFilename << "  (" << srcDisc << " o" << srcOrder << ", " << srcDofTag << ")\n"
                  << " target    : " << tgtFilename << "  (" << tgtDisc << " o" << tgtOrder << ", " << tgtDofTag << ")\n"
                  << " assembly  : " << ( legacy ? "legacy" : "exchange" ) << "\n"
                  << " digest    : " << digestPrefix << "\n"
                  << " processes : " << numProcesses << "\n";
    }

    MPI_Group srcPEGroup, tgtPEGroup, couPEGroup;
    MPI_Comm srcComm, tgtComm, couComm;
    CHECKIERR( create_group_and_comm( startG1, endG1, jgroup, &srcPEGroup, &srcComm ), "Cannot create source comm" )
    CHECKIERR( create_group_and_comm( startG2, endG2, jgroup, &tgtPEGroup, &tgtComm ), "Cannot create target comm" )
    CHECKIERR( create_group_and_comm( startG4, endG4, jgroup, &couPEGroup, &couComm ), "Cannot create coupler comm" )
    MPI_Group joinSrcCouGroup, joinTgtCouGroup;
    MPI_Comm srcCouComm, tgtCouComm;
    CHECKIERR( create_joint_comm_group( srcPEGroup, couPEGroup, &joinSrcCouGroup, &srcCouComm ),
               "Cannot create joint source-coupler comm" )
    CHECKIERR( create_joint_comm_group( tgtPEGroup, couPEGroup, &joinTgtCouGroup, &tgtCouComm ),
               "Cannot create joint target-coupler comm" )

    CHECKIERR( iMOAB_Initialize( argc, argv ), "Cannot initialize iMOAB" )

    int cmpsrc = 1, cmptgt = 2, cplsrc = 3, cpltgt = 5, intxid = 9;
    int cmpSrcAppID = -1, cmpTgtAppID = -1, cplSrcAppID = -1, cplTgtAppID = -1, cplIntxAppID = -1;
    iMOAB_AppID cmpSrcPID  = &cmpSrcAppID;
    iMOAB_AppID cmpTgtPID  = &cmpTgtAppID;
    iMOAB_AppID cplSrcPID  = &cplSrcAppID;
    iMOAB_AppID cplTgtPID  = &cplTgtAppID;
    iMOAB_AppID cplIntxPID = &cplIntxAppID;

    if( couComm != MPI_COMM_NULL )
    {
        MPI_Comm_rank( couComm, &rankInCouComm );
        CHECKIERR( iMOAB_RegisterApplication( "CPLSRC", &couComm, &cplsrc, cplSrcPID ), "Cannot register CPLSRC" )
        CHECKIERR( iMOAB_RegisterApplication( "CPLTGT", &couComm, &cpltgt, cplTgtPID ), "Cannot register CPLTGT" )
        CHECKIERR( iMOAB_RegisterApplication( "INTX", &couComm, &intxid, cplIntxPID ), "Cannot register INTX" )
    }
    if( srcComm != MPI_COMM_NULL )
    {
        MPI_Comm_rank( srcComm, &rankInSrcComm );
        CHECKIERR( iMOAB_RegisterApplication( "SRCCMP", &srcComm, &cmpsrc, cmpSrcPID ), "Cannot register SRCCMP" )
        CHECKIERR( iMOAB_LoadMesh( cmpSrcPID, srcFilename.c_str(), readopts, &nghlay ), "Cannot load source mesh" )
    }
    if( tgtComm != MPI_COMM_NULL )
    {
        MPI_Comm_rank( tgtComm, &rankInTgtComm );
        CHECKIERR( iMOAB_RegisterApplication( "TGTCMP", &tgtComm, &cmptgt, cmpTgtPID ), "Cannot register TGTCMP" )
        CHECKIERR( iMOAB_LoadMesh( cmpTgtPID, tgtFilename.c_str(), readopts, &nghlay ), "Cannot load target mesh" )
    }

    int repartitioner_scheme = 0;
#ifdef MOAB_HAVE_ZOLTAN
    repartitioner_scheme = 2;
#endif
    if( srcComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_SendMesh( cmpSrcPID, &srcCouComm, &couPEGroup, &cplsrc, &repartitioner_scheme ),
                   "Cannot send source mesh" )
    if( couComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_ReceiveMesh( cplSrcPID, &srcCouComm, &srcPEGroup, &cmpsrc ), "Cannot receive source mesh" )
    if( srcComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpSrcPID, &cplsrc ), "Cannot free buffers" )

    if( tgtComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_SendMesh( cmpTgtPID, &tgtCouComm, &couPEGroup, &cpltgt, &repartitioner_scheme ),
                   "Cannot send target mesh" )
    if( couComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_ReceiveMesh( cplTgtPID, &tgtCouComm, &tgtPEGroup, &cmptgt ), "Cannot receive target mesh" )
    if( tgtComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpTgtPID, &cpltgt ), "Cannot free buffers" )

    const iMOAB_String srcField = "GllTargetSrc";
    const iMOAB_String tgtField = "GllTargetTgt";
    // A constant field rides along: a consistent map returns exactly one at every target slot,
    // so any coverage element whose value never arrived (or arrived in the wrong slot) shows up
    // even where copies of a node cannot disagree, as on one rank.
    const iMOAB_String srcOne  = "GllTargetSrcOne";
    const iMOAB_String tgtOne  = "GllTargetTgtOne";
    const std::string srcFields = std::string( srcField ) + ":" + srcOne;
    const std::string tgtFields = std::string( tgtField ) + ":" + tgtOne;

    if( couComm != MPI_COMM_NULL && !loadMapFile.empty() )
    {
        // Reload: the rows of every local target DoF come from the file (a node shared between
        // ranks is requested by each of them and each receives the full row), the source cells
        // behind the map's columns are migrated into a coverage set, and the same coverage
        // graph as below feeds it. The result must be bitwise the online one.
        int srcType = ( srcDisc == "fv" ? 3 : 1 ), tgtType = ( tgtDisc == "fv" ? 3 : 1 ), arearead = 0;
        int srcEntType = IMOAB_FACE_ENTITY, tgtEntType = IMOAB_FACE_ENTITY;  // FV and GLL DoFs live on cells
        PUSH_TIMER( "Load map from file" )
        CHECKIERR( iMOAB_LoadMapFile( cplSrcPID, cplTgtPID, cplIntxPID, &srcType, &tgtType, &arearead, "scalar",
                                      loadMapFile.c_str(), &srcEntType, &tgtEntType ),
                   "Cannot load map file" )
        POP_TIMER( couComm, rankInCouComm )
        PUSH_TIMER( "Migrate map coverage" )
        CHECKIERR( iMOAB_MigrateMapMesh( cplSrcPID, cplIntxPID, &couComm, &couPEGroup, &couPEGroup, &srcType, &cplsrc,
                                         &intxid ),
                   "Cannot migrate map mesh" )
        POP_TIMER( couComm, rankInCouComm )
    }
    else if( couComm != MPI_COMM_NULL )
    {
        PUSH_TIMER( "Compute mesh intersection" )
        CHECKIERR( iMOAB_ComputeMeshIntersectionOnSphere( cplSrcPID, cplTgtPID, cplIntxPID ),
                   "Cannot compute intersection" )
        POP_TIMER( couComm, rankInCouComm )

        // Bubble on (fNoBubble = 0), as everywhere in MOAB: the GLL nodal areas then sum to the
        // face areas, which is what lets an FV->GLL map be consistent and conservative at once.
        // The coverage graph normally comes after the weights: the assembled rows of a CGLL
        // target may add source cells to the coverage, and the graph must know them. Built
        // before them (--graph_before_weights, the E3SM ice->atm order), iMOAB rebuilds it
        // inside iMOAB_ComputeScalarProjectionWeights because both apps live on couComm.
        int meshtype = 3;  // match coverage cells to the coupler source copy by cell GLOBAL_ID
        auto buildCoverageGraph = [&]() -> int {
            return iMOAB_ComputeCommGraph( cplSrcPID, cplIntxPID, &couComm, &couPEGroup, &couPEGroup, &meshtype,
                                           &meshtype, &cplsrc, &intxid );
        };
        if( graphBeforeWeights ) CHECKIERR( buildCoverageGraph(), "Cannot compute coverage comm graph" )

        int fNoBubble = 0, fMonotone = 0, fVolumetric = 0, fInvDist = 0, fNoConserve = 0, fValidate = 1;
        PUSH_TIMER( "Compute projection weights" )
        CHECKIERR( iMOAB_ComputeScalarProjectionWeights( cplIntxPID, "scalar", srcDisc.c_str(), &srcOrder,
                                                         tgtDisc.c_str(), &tgtOrder, nullptr, &fNoBubble, &fMonotone,
                                                         &fVolumetric, &fInvDist, &fNoConserve, &fValidate,
                                                         srcDofTag.c_str(), tgtDofTag.c_str() ),
                   "Cannot compute weights" )
        POP_TIMER( couComm, rankInCouComm )

        if( !graphBeforeWeights ) CHECKIERR( buildCoverageGraph(), "Cannot compute coverage comm graph" )

        if( !writeMapPrefix.empty() )
        {
            const std::string out = writeMapPrefix + ".nc";
            CHECKIERR( iMOAB_WriteMapFile( cplIntxPID, "scalar", out.c_str() ), "Cannot write map file" )
            if( !rankInCouComm ) std::cout << " Wrote weight map to " << out << "\n";
        }
    }
    if( couComm != MPI_COMM_NULL )
    {
        int tagType = IMOAB_DENSE_DOUBLE_TAG, tagIndex = -1;
        int nSrc = srcNDofsPerEl, nTgt = tgtNDofsPerEl;
        CHECKIERR( iMOAB_DefineTagStorage( cplIntxPID, srcFields.c_str(), &tagType, &nSrc, &tagIndex ),
                   "Cannot define source tags on intersection app" )
        CHECKIERR( iMOAB_DefineTagStorage( cplSrcPID, srcFields.c_str(), &tagType, &nSrc, &tagIndex ),
                   "Cannot define source tags on coupler source" )
        CHECKIERR( iMOAB_DefineTagStorage( cplTgtPID, tgtFields.c_str(), &tagType, &nTgt, &tagIndex ),
                   "Cannot define target tags on coupler target" )
    }

    // Seed the source field on the component mesh from its DoF ids, then carry it to the coverage.
    if( srcComm != MPI_COMM_NULL )
    {
        int tagType = IMOAB_DENSE_DOUBLE_TAG, tagIndex = -1, nSrc = srcNDofsPerEl;
        CHECKIERR( iMOAB_DefineTagStorage( cmpSrcPID, srcFields.c_str(), &tagType, &nSrc, &tagIndex ),
                   "Cannot define source tags on component" )
        int intType = IMOAB_DENSE_INTEGER_TAG;
        CHECKIERR( iMOAB_DefineTagStorage( cmpSrcPID, srcDofTag.c_str(), &intType, &nSrc, &tagIndex ),
                   "Cannot access source DoF tag on component" )
        int nElems[3] = { 0, 0, 0 };
        CHECKIERR( iMOAB_GetMeshInfo( cmpSrcPID, nullptr, nElems, nullptr, nullptr, nullptr, nullptr, nullptr ),
                   "Cannot get source mesh info" )
        const int nOwned = nElems[2];  // every visible element: the tag readers walk primary_elems
        int entType      = IMOAB_TAGSTORAGE_ELEMENT;
        std::vector< int > dofs( std::max( 1, nOwned * srcNDofsPerEl ), 0 );
        std::vector< double > vals( std::max( 1, nOwned * srcNDofsPerEl ), 0.0 );
        if( nOwned > 0 )
        {
            int len = nOwned * srcNDofsPerEl;
            CHECKIERR( iMOAB_GetIntTagStorage( cmpSrcPID, srcDofTag.c_str(), &len, &entType, dofs.data() ),
                       "Cannot read source DoF ids" )
            for( int i = 0; i < len; ++i ) vals[i] = source_from_dof( dofs[i] );
            CHECKIERR( iMOAB_SetDoubleTagStorage( cmpSrcPID, srcField, &len, &entType, vals.data() ),
                       "Cannot set source field" )
            std::fill( vals.begin(), vals.end(), 1.0 );
            CHECKIERR( iMOAB_SetDoubleTagStorage( cmpSrcPID, srcOne, &len, &entType, vals.data() ),
                       "Cannot set constant source field" )
        }
        CHECKIERR( iMOAB_SendElementTag( cmpSrcPID, srcFields.c_str(), &srcCouComm, &cplsrc ),
                   "Cannot send source fields" )
    }
    if( couComm != MPI_COMM_NULL )
        CHECKIERR( iMOAB_ReceiveElementTag( cplSrcPID, srcFields.c_str(), &srcCouComm, &cmpsrc ),
                   "Cannot receive source fields on coupler" )
    if( srcComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_FreeSenderBuffers( cmpSrcPID, &cplsrc ), "Cannot free buffers" )

    int rc = 0;
    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_SendElementTag( cplSrcPID, srcFields.c_str(), &couComm, &intxid ),
                   "Cannot send fields to coverage" )
        CHECKIERR( iMOAB_ReceiveElementTag( cplIntxPID, srcFields.c_str(), &couComm, &cplsrc ),
                   "Cannot receive fields on coverage" )
        CHECKIERR( iMOAB_FreeSenderBuffers( cplSrcPID, &intxid ), "Cannot free buffers" )

        int filter_type = 0;
        PUSH_TIMER( "Apply projection" )
        CHECKIERR( iMOAB_ApplyScalarProjectionWeights( cplIntxPID, &filter_type, "scalar", srcFields.c_str(),
                                                       tgtFields.c_str() ),
                   "Cannot apply weights" )
        POP_TIMER( couComm, rankInCouComm )

        int nElems[3] = { 0, 0, 0 };
        CHECKIERR( iMOAB_GetMeshInfo( cplTgtPID, nullptr, nElems, nullptr, nullptr, nullptr, nullptr, nullptr ),
                   "Cannot get target mesh info" )
        const int nOwned = nElems[2];  // every visible element: the tag readers walk primary_elems
        int entType      = IMOAB_TAGSTORAGE_ELEMENT;
        int intType = IMOAB_DENSE_INTEGER_TAG, tagIndex = -1, nTgt = tgtNDofsPerEl;
        CHECKIERR( iMOAB_DefineTagStorage( cplTgtPID, tgtDofTag.c_str(), &intType, &nTgt, &tagIndex ),
                   "Cannot access target DoF tag" )
        std::vector< int > dofs( nOwned * tgtNDofsPerEl, 0 );
        std::vector< double > vals( nOwned * tgtNDofsPerEl, 0.0 );
        if( nOwned > 0 )
        {
            int len = nOwned * tgtNDofsPerEl;
            CHECKIERR( iMOAB_GetIntTagStorage( cplTgtPID, tgtDofTag.c_str(), &len, &entType, dofs.data() ),
                       "Cannot read target DoF ids" )
            CHECKIERR( iMOAB_GetDoubleTagStorage( cplTgtPID, tgtField, &len, &entType, vals.data() ),
                       "Cannot read projected field" )
        }

        // A second map on the same intersection app. The first map's row assembly may have
        // extended the coverage; every later association and kernel must see that extended
        // coverage consistently (entity lists and TempestRemap mesh alike), and the second map,
        // computed with the same options, must project the same field bitwise.
        if( loadMapFile.empty() )
        {
            int fNoBubble = 0, fMonotone = 0, fVolumetric = 0, fInvDist = 0, fNoConserve = 0, fValidate = 1;
            CHECKIERR( iMOAB_ComputeScalarProjectionWeights( cplIntxPID, "scalar2", srcDisc.c_str(), &srcOrder,
                                                             tgtDisc.c_str(), &tgtOrder, nullptr, &fNoBubble,
                                                             &fMonotone, &fVolumetric, &fInvDist, &fNoConserve,
                                                             &fValidate, srcDofTag.c_str(), tgtDofTag.c_str() ),
                       "Cannot compute a second map on the same intersection" )
            const iMOAB_String tgtField2 = "GllTargetTgt2";
            const iMOAB_String tgtOne2   = "GllTargetTgtOne2";
            const std::string tgtFields2 = std::string( tgtField2 ) + ":" + tgtOne2;
            int tagType = IMOAB_DENSE_DOUBLE_TAG, tagIndex2 = -1, nTgt2 = tgtNDofsPerEl;
            CHECKIERR( iMOAB_DefineTagStorage( cplTgtPID, tgtFields2.c_str(), &tagType, &nTgt2, &tagIndex2 ),
                       "Cannot define second target tags" )
            CHECKIERR( iMOAB_ApplyScalarProjectionWeights( cplIntxPID, &filter_type, "scalar2", srcFields.c_str(),
                                                           tgtFields2.c_str() ),
                       "Cannot apply the second map" )
            if( nOwned > 0 )
            {
                int len = nOwned * tgtNDofsPerEl;
                std::vector< double > vals2( len, 0.0 );
                CHECKIERR( iMOAB_GetDoubleTagStorage( cplTgtPID, tgtField2, &len, &entType, vals2.data() ),
                           "Cannot read the second projected field" )
                int nDiffer = 0;
                for( int i = 0; i < len; ++i )
                    if( std::memcmp( &vals[i], &vals2[i], sizeof( double ) ) != 0 )
                    {
                        if( nDiffer < 5 )
                            std::cerr << "  rank " << rankInCouComm << " target DoF " << dofs[i] << ": first map "
                                      << std::setprecision( 17 ) << vals[i] << ", second map " << vals2[i] << "\n";
                        nDiffer++;
                    }
                if( nDiffer )
                {
                    std::cerr << "ERROR: " << nDiffer
                              << " target slots differ between two maps computed on the same intersection\n";
                    rc = 1;
                }
            }
        }

        if( nOwned > 0 )
        {
            int len = nOwned * tgtNDofsPerEl;
            std::vector< double > ones( len, 0.0 );
            CHECKIERR( iMOAB_GetDoubleTagStorage( cplTgtPID, tgtOne, &len, &entType, ones.data() ),
                       "Cannot read projected constant field" )
            int nNotOne = 0;
            for( int i = 0; i < len; ++i )
                if( std::fabs( ones[i] - 1.0 ) > 1.0e-12 )
                {
                    if( nNotOne < 5 )
                        std::cerr << "  rank " << rankInCouComm << " target DoF " << dofs[i]
                                  << ": constant source projects to " << std::setprecision( 17 ) << ones[i] << "\n";
                    nNotOne++;
                }
            if( nNotOne )
            {
                std::cerr << "ERROR: " << nNotOne << " target slots do not reproduce a constant source field; a "
                             "coverage element's values did not arrive\n";
                rc = 1;
            }
        }
        std::ostringstream name;
        name << digestPrefix << "_" << ( !loadMapFile.empty() ? "reload" : ( legacy ? "legacy" : "online" ) ) << "_"
             << numProcesses << ".txt";
        rc = std::max( rc, digest_shared_dofs( couComm, rankInCouComm, dofs, vals, name.str(), tgtShared && !legacy ) );
        MPI_Allreduce( MPI_IN_PLACE, &rc, 1, MPI_INT, MPI_MAX, couComm );  // the constant check is per rank
        if( !rankInCouComm && !rc ) std::cout << " Digest written: " << name.str() << "\n";
    }
    MPI_Bcast( &rc, 1, MPI_INT, 0, MPI_COMM_WORLD );

    if( couComm != MPI_COMM_NULL )
    {
        CHECKIERR( iMOAB_DeregisterApplication( cplIntxPID ), "Cannot deregister INTX" )
        CHECKIERR( iMOAB_DeregisterApplication( cplTgtPID ), "Cannot deregister CPLTGT" )
        CHECKIERR( iMOAB_DeregisterApplication( cplSrcPID ), "Cannot deregister CPLSRC" )
    }
    if( tgtComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DeregisterApplication( cmpTgtPID ), "Cannot deregister TGTCMP" )
    if( srcComm != MPI_COMM_NULL ) CHECKIERR( iMOAB_DeregisterApplication( cmpSrcPID ), "Cannot deregister SRCCMP" )
    CHECKIERR( iMOAB_Finalize(), "Cannot finalize iMOAB" )

    if( MPI_COMM_NULL != srcCouComm ) MPI_Comm_free( &srcCouComm );
    if( MPI_COMM_NULL != tgtCouComm ) MPI_Comm_free( &tgtCouComm );
    MPI_Group_free( &joinSrcCouGroup );
    MPI_Group_free( &joinTgtCouGroup );
    if( MPI_COMM_NULL != srcComm ) MPI_Comm_free( &srcComm );
    if( MPI_COMM_NULL != tgtComm ) MPI_Comm_free( &tgtComm );
    if( MPI_COMM_NULL != couComm ) MPI_Comm_free( &couComm );
    MPI_Group_free( &srcPEGroup );
    MPI_Group_free( &tgtPEGroup );
    MPI_Group_free( &couPEGroup );
    MPI_Group_free( &jgroup );
    MPI_Finalize();
    return rc;
}
