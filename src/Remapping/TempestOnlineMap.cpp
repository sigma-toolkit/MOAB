/*
 * =====================================================================================
 *
 *       Filename:  TempestOnlineMap.hpp
 *
 *    Description:  Interface to the TempestRemap library to compute the consistent,
 *                  and accurate high-order conservative remapping weights for overlap
 *                  grids on the sphere in climate simulations.
 *
 *         Author:  Vijay S. Mahadevan (vijaysm), mahadevan@anl.gov
 *
 * =====================================================================================
 */

#include "Announce.h"
#include "DataArray3D.h"
#include "FiniteVolumeTools.h"
#include "FiniteElementTools.h"
#include "TriangularQuadrature.h"
#include "GaussQuadrature.h"
#include "GaussLobattoQuadrature.h"
#include "SparseMatrix.h"
#include "STLStringHelper.h"
#include "LinearRemapFV.h"

#include "LinearRemapSE0.h"
#include "LinearRemapFV.h"

#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/Remapping/ApplyTimers.hpp"
#include "moab/Remapping/IntegerReprosum.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"
#include "DebugOutput.hpp"
#include "moab/TupleList.hpp"
#include "moab/MeshTopoUtil.hpp"

#include <fstream>
#include <iostream>
#include <cmath>
#include <limits>
#include <cstdlib>
#include <numeric>
#include <map>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

/*
#ifdef MOAB_HAVE_NETCDF
#ifdef MOAB_HAVE_NETCDFPAR
#include "netcdfcpp_par.hpp"
#else
#include "netcdfcpp.h"
#endif
#endif
*/

// #define USE_NATIVE_TEMPESTREMAP_ROUTINES

///////////////////////////////////////////////////////////////////////////////

// #define VERBOSE
// #define VVERBOSE
// #define CHECK_INCREASING_DOF

///////////////////////////////////////////////////////////////////////////////

#define MPI_CHK_ERR( err )                                          \
    if( err )                                                       \
    {                                                               \
        std::cout << "MPI Failure. ErrorCode (" << ( err ) << ") "; \
        std::cout << "\nMPI Aborting... \n";                        \
        return moab::MB_FAILURE;                                    \
    }

moab::TempestOnlineMap::TempestOnlineMap( moab::TempestRemapper* remapper ) : OfflineMap(), m_remapper( remapper )
{
    // Get the references for the MOAB core objects
    m_interface = m_remapper->get_interface();
#ifdef MOAB_HAVE_MPI
    m_pcomm = m_remapper->get_parallel_communicator();
#endif

    // now let us re-update the reference to the input source mesh
    m_meshInput = m_remapper->GetMesh( moab::Remapper::SourceMesh );
    // now let us re-update the reference to the covering mesh
    m_meshInputCov = m_remapper->GetCoveringMesh();
    // now let us re-update the reference to the output target mesh
    m_meshOutput = m_remapper->GetMesh( moab::Remapper::TargetMesh );
    // now let us re-update the reference to the output target mesh
    m_meshOverlap = m_remapper->GetMesh( moab::Remapper::OverlapMesh );

    is_parallel = remapper->is_parallel;
    is_root     = remapper->is_root;
    rank        = remapper->rank;
    size        = remapper->size;

    // set default order
    m_input_order = m_output_order = 1;

    // unknown until a map file is read (ReadParallelMap sets it to n_a)
    m_nTotDofs_SrcGlobal = -1;

    // Initialize dimension information from file
    this->setup_sizes_dimensions();
}

void moab::TempestOnlineMap::setup_sizes_dimensions()
{
    if( m_meshInputCov )
    {
        std::vector< std::string > dimNames;
        std::vector< int > dimSizes;
        dimNames.push_back( "num_elem" );
        dimSizes.push_back( m_meshInputCov->faces.size() );

        this->InitializeSourceDimensions( dimNames, dimSizes );
    }

    if( m_meshOutput )
    {
        std::vector< std::string > dimNames;
        std::vector< int > dimSizes;
        dimNames.push_back( "num_elem" );
        dimSizes.push_back( m_meshOutput->faces.size() );

        this->InitializeTargetDimensions( dimNames, dimSizes );
    }
}

///////////////////////////////////////////////////////////////////////////////

moab::TempestOnlineMap::~TempestOnlineMap()
{
    m_interface = nullptr;
#ifdef MOAB_HAVE_MPI
    m_pcomm = nullptr;
#endif
    m_meshInput   = nullptr;
    m_meshOutput  = nullptr;
    m_meshOverlap = nullptr;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::SetDOFmapTags( const std::string srcDofTagName,
                                                       const std::string tgtDofTagName )
{
    moab::ErrorCode rval;

    int tagSize = 0;
    tagSize     = ( m_eInputType == DiscretizationType_FV ? 1 : m_nDofsPEl_Src * m_nDofsPEl_Src );
    rval =
        m_interface->tag_get_handle( srcDofTagName.c_str(), tagSize, MB_TYPE_INTEGER, this->m_dofTagSrc, MB_TAG_ANY );

    if( rval == moab::MB_TAG_NOT_FOUND && m_eInputType != DiscretizationType_FV )
    {
        MB_CHK_SET_ERR( MB_FAILURE, "DoF tag is not set correctly for source mesh." );
    }
    else
        MB_CHK_ERR( rval );

    tagSize = ( m_eOutputType == DiscretizationType_FV ? 1 : m_nDofsPEl_Dest * m_nDofsPEl_Dest );
    rval =
        m_interface->tag_get_handle( tgtDofTagName.c_str(), tagSize, MB_TYPE_INTEGER, this->m_dofTagDest, MB_TAG_ANY );
    if( rval == moab::MB_TAG_NOT_FOUND && m_eOutputType != DiscretizationType_FV )
    {
        MB_CHK_SET_ERR( MB_FAILURE, "DoF tag is not set correctly for target mesh." );
    }
    else
        MB_CHK_ERR( rval );

    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////


/* BfB diagnostics for the continuous-GLL source nodal area (the direct-stiffness sum that
 * GenerateUniqueJacobian performs). One file per rank, one line per local GLL degree of
 * freedom that this rank assembles:
 *
 *     <dof GLOBAL_DOFS> <n> <source element GLOBAL_ID>:<element Jacobian> ... = <sum>
 *
 * in the order the terms are added. A serial and a parallel dump answer the two questions that
 * a difference in area_a can come from, and they need different fixes: a differing term SET
 * means the rank's coverage is missing an element that shares the node, so the sum is partial
 * and the nodes must be assembled across ranks; the same set in a different ORDER means the
 * coverage element list is not in GLOBAL_ID order and only the summation order needs fixing.
 */
moab::ErrorCode moab::TempestOnlineMap::DumpGLLNodalAssembly( const DataArray3D< int >& dataGLLNodes,
                                                              const DataArray3D< double >& dataGLLJacobian )
{
    const char* dumpfile = getenv( "MBTEMPEST_DUMP_GLL_ASSEMBLY" );
    if( !dumpfile ) return moab::MB_SUCCESS;

    // dataGLLNodes[i][j][k]: (i, j) the local GLL slot, k the element (Tempest face index)
    const std::vector< EntityHandle >& covH = m_remapper->GetMeshEntitiesOrdered( Remapper::CoveringMesh );
    const size_t nel = std::min( covH.size(), (size_t)dataGLLNodes.GetSubColumns() );
    const int nP     = dataGLLNodes.GetRows();
    std::vector< int > covGID( nel, -1 );
    if( nel ) MB_CHK_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), covH.data(), nel, covGID.data() ) );

    // GLOBAL_DOFS of each element's nodes, so a dof can be named the same way on every rank.
    // m_dofTagSrc is the handle SetDOFmapTags already resolved for the source DoF tag; it
    // carries np*np values per element, in the same (j, k) order as dataGLLNodes.
    const int np2 = nP * nP;
    std::vector< int > gds;
    if( m_dofTagSrc && nel )
    {
        int tagLen = 0;
        if( moab::MB_SUCCESS == m_interface->tag_get_length( m_dofTagSrc, tagLen ) && tagLen == np2 )
        {
            gds.assign( nel * np2, -1 );
            if( moab::MB_SUCCESS != m_interface->tag_get_data( m_dofTagSrc, covH.data(), nel, gds.data() ) )
                gds.clear();
        }
    }

    // term list per local dof, in the order GenerateUniqueJacobian adds them: slot (i, j)
    // outer, element k inner. Each term is written as <element GID>@<slot>:<J>.
    std::map< int, std::vector< std::pair< std::pair< int, int >, double > > > terms;
    std::map< int, int > gdofOf;
    for( int i = 0; i < nP; i++ )
        for( int j = 0; j < nP; j++ )
            for( size_t k = 0; k < nel; k++ )
            {
                const int dof = dataGLLNodes[i][j][k] - 1;
                terms[dof].push_back( std::make_pair( std::make_pair( covGID[k], i * nP + j ), dataGLLJacobian[i][j][k] ) );
                if( !gds.empty() ) gdofOf[dof] = gds[k * np2 + i * nP + j];
            }

    std::ofstream ofs( std::string( dumpfile ) + "." + std::to_string( rank ) );
    ofs.precision( 17 );
    for( auto it = terms.begin(); it != terms.end(); ++it )
    {
        std::map< int, int >::const_iterator g = gdofOf.find( it->first );
        ofs << ( g != gdofOf.end() ? g->second : it->first + 1 ) << " " << it->second.size();
        double sum = 0.0;
        for( size_t t = 0; t < it->second.size(); t++ )
        {
            ofs << " " << it->second[t].first.first << "@" << it->second[t].first.second << ":" << std::scientific
                << it->second[t].second;
            sum += it->second[t].second;
        }
        ofs << " = " << std::scientific << sum << "\n";
    }
    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::PropagateCorrectedSourceAreas( const std::vector< char >& corrected )
{
    // Nothing to do when the coverage mesh *is* the owned source mesh (mbtempest in serial).
    if( m_meshInput == nullptr || m_meshInputCov == nullptr || m_meshInput == m_meshInputCov )
        return moab::MB_SUCCESS;
    // One rank, two Mesh objects (iMOAB keeps the coverage separate from the source even in
    // serial): copy each corrected coverage area onto the source face with the same GLOBAL_ID.
    // With the GLL bubble the Jacobians depend on the face area, and the source-side and
    // coverage-side Jacobians of one element must be the same bits for the nodal-area assembly
    // to accept them.
#ifdef MOAB_HAVE_MPI
    const bool oneRank = ( m_pcomm == nullptr || m_pcomm->size() <= 1 );
#else
    const bool oneRank = true;
#endif
    if( oneRank )
    {
        Tag gidTag                              = m_interface->globalId_tag();
        const std::vector< EntityHandle >& srcH = m_remapper->GetMeshEntitiesOrdered( Remapper::SourceMesh );
        const std::vector< EntityHandle >& covH = m_remapper->GetMeshEntitiesOrdered( Remapper::CoveringMesh );
        const size_t nsrc                       = std::min( srcH.size(), (size_t)m_meshInput->faces.size() );
        const size_t ncov                       = std::min( covH.size(), (size_t)m_meshInputCov->faces.size() );
        std::vector< int > srcGID( nsrc, -1 ), covGID( ncov, -1 );
        if( nsrc ) MB_CHK_ERR( m_interface->tag_get_data( gidTag, srcH.data(), nsrc, srcGID.data() ) );
        if( ncov ) MB_CHK_ERR( m_interface->tag_get_data( gidTag, covH.data(), ncov, covGID.data() ) );
        std::map< int, double > areaOfGid;
        for( size_t i = 0; i < ncov; ++i )
            if( i < corrected.size() && corrected[i] && covGID[i] >= 0 )
                areaOfGid.emplace( covGID[i], m_meshInputCov->vecFaceArea[i] );
        for( size_t i = 0; i < nsrc; ++i )
        {
            auto it = areaOfGid.find( srcGID[i] );
            if( it != areaOfGid.end() ) m_meshInput->vecFaceArea[i] = it->second;
        }
        return moab::MB_SUCCESS;
    }
#ifdef MOAB_HAVE_MPI
    const int nprocs = m_pcomm->size();
    const int myrank = m_pcomm->rank();
    Tag gidTag       = m_interface->globalId_tag();

    const std::vector< EntityHandle >& srcH = m_remapper->GetMeshEntitiesOrdered( Remapper::SourceMesh );
    const std::vector< EntityHandle >& covH = m_remapper->GetMeshEntitiesOrdered( Remapper::CoveringMesh );
    const size_t nsrc = std::min( srcH.size(), (size_t)m_meshInput->faces.size() );
    const size_t ncov = std::min( covH.size(), (size_t)m_meshInputCov->faces.size() );
    std::vector< int > srcGID( nsrc, -1 ), covGID( ncov, -1 );
    if( nsrc ) MB_CHK_ERR( m_interface->tag_get_data( gidTag, srcH.data(), nsrc, srcGID.data() ) );
    if( ncov ) MB_CHK_ERR( m_interface->tag_get_data( gidTag, covH.data(), ncov, covGID.data() ) );

    // In serial every face of the one source mesh ends up with its overlap-corrected area and
    // every kernel reads it -- including the reconstruction fit, which reads the areas of all
    // the faces in a source cell's stencil (BuildFitArray). In parallel a rank corrects only
    // the coverage faces it has overlap pieces for; a stencil member two rings out keeps its
    // geometric area, which differs from the corrected one at roundoff and moves the fit. So
    // every copy of a face, owned or coverage, must carry the one accepted value.
    //
    // Directory pattern: every holder of a GLOBAL_ID (owned copy, coverage copy, or both)
    // registers with bucket gid % nprocs, stating whether its copy carries a corrected area;
    // the bucket settles the value from the lowest-ranked corrected holder (all corrected
    // holders agree -- each sums the same complete piece set in the same order) and answers
    // every holder. No collective: the modulo bucket needs no global maximum.
    auto bucket_of = [nprocs]( int gid ) { return gid % nprocs; };

    // tuple: (bucket, gid, rank, kind) ; real: area   kind = 0 owned copy, 1 coverage copy
    // flag in kind bit 1: corrected (only meaningful for coverage copies)
    moab::TupleList tlIn;
    tlIn.initialize( 4, 0, 0, 1, nsrc + ncov );
    tlIn.enableWriteAccess();
    for( size_t i = 0; i < nsrc; ++i )
    {
        if( srcGID[i] < 0 ) continue;
        const int n           = tlIn.get_n();
        tlIn.vi_wr[4 * n]     = bucket_of( srcGID[i] );
        tlIn.vi_wr[4 * n + 1] = srcGID[i];
        tlIn.vi_wr[4 * n + 2] = myrank;
        tlIn.vi_wr[4 * n + 3] = 0;
        tlIn.vr_wr[n]         = 0.0;
        tlIn.inc_n();
    }
    for( size_t i = 0; i < ncov; ++i )
    {
        if( covGID[i] < 0 ) continue;
        const bool isCorr     = ( i < corrected.size() && corrected[i] );
        const int n           = tlIn.get_n();
        tlIn.vi_wr[4 * n]     = bucket_of( covGID[i] );
        tlIn.vi_wr[4 * n + 1] = covGID[i];
        tlIn.vi_wr[4 * n + 2] = myrank;
        tlIn.vi_wr[4 * n + 3] = 1 | ( isCorr ? 2 : 0 );
        tlIn.vr_wr[n]         = ( isCorr ? m_meshInputCov->vecFaceArea[i] : 0.0 );
        tlIn.inc_n();
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlIn, 0 );

    // Settle per gid: value from the lowest-ranked corrected coverage copy.
    std::vector< unsigned > order( tlIn.get_n() );
    std::iota( order.begin(), order.end(), 0u );
    std::sort( order.begin(), order.end(), [&]( unsigned a, unsigned b ) {
        if( tlIn.vi_wr[4 * a + 1] != tlIn.vi_wr[4 * b + 1] ) return tlIn.vi_wr[4 * a + 1] < tlIn.vi_wr[4 * b + 1];
        return tlIn.vi_wr[4 * a + 2] < tlIn.vi_wr[4 * b + 2];
    } );
    moab::TupleList tlOut;  // (dest rank, gid) ; real: area
    tlOut.initialize( 2, 0, 0, 1, order.size() );
    tlOut.enableWriteAccess();
    for( size_t k = 0; k < order.size(); )
    {
        const int gid = tlIn.vi_wr[4 * order[k] + 1];
        size_t kEnd   = k;
        bool have     = false;
        double value  = 0.0;
        while( kEnd < order.size() && tlIn.vi_wr[4 * order[kEnd] + 1] == gid )
        {
            const unsigned i = order[kEnd];
            if( !have && ( tlIn.vi_wr[4 * i + 3] & 2 ) )
            {
                have  = true;
                value = tlIn.vr_wr[i];
            }
            ++kEnd;
        }
        if( have )
        {
            // answer every holder once per rank (a rank may hold both an owned and a coverage copy)
            int lastRank = -1;
            for( size_t j = k; j < kEnd; ++j )
            {
                const unsigned i = order[j];
                const int r      = tlIn.vi_wr[4 * i + 2];
                if( r == lastRank ) continue;
                lastRank                 = r;
                const int n              = tlOut.get_n();
                tlOut.vi_wr[2 * n]       = r;
                tlOut.vi_wr[2 * n + 1]   = gid;
                tlOut.vr_wr[n]           = value;
                tlOut.inc_n();
            }
        }
        k = kEnd;
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlOut, 0 );

    // Apply to every local copy: owned mesh (read by the map writer) and coverage mesh (read by
    // the kernels, including the stencil areas of the fit).
    std::map< int, size_t > ownedOf, covOf;
    for( size_t i = 0; i < nsrc; ++i )
        if( srcGID[i] >= 0 ) ownedOf[srcGID[i]] = i;
    for( size_t i = 0; i < ncov; ++i )
        if( covGID[i] >= 0 ) covOf[covGID[i]] = i;
    for( unsigned i = 0; i < tlOut.get_n(); ++i )
    {
        const int gid = tlOut.vi_wr[2 * i + 1];
        auto a        = ownedOf.find( gid );
        if( a != ownedOf.end() ) m_meshInput->vecFaceArea[a->second] = tlOut.vr_wr[i];
        auto c = covOf.find( gid );
        if( c != covOf.end() ) m_meshInputCov->vecFaceArea[c->second] = tlOut.vr_wr[i];
    }
#endif
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::SetDOFmapAssociation( DiscretizationType srcType,
                                                              int srcOrder,
                                                              bool isSrcContinuous,
                                                              DataArray3D< int >* srcdataGLLNodes,
                                                              DataArray3D< int >* srcdataGLLNodesSrc,
                                                              DiscretizationType destType,
                                                              int destOrder,
                                                              bool isTgtContinuous,
                                                              DataArray3D< int >* tgtdataGLLNodes )
{
    std::vector< bool > dgll_cgll_row_ldofmap, dgll_cgll_col_ldofmap, dgll_cgll_covcol_ldofmap;
    std::vector< int > src_soln_gdofs, locsrc_soln_gdofs, tgt_soln_gdofs;

    // We are assuming that these are element based tags that are sized: np * np
    m_srcDiscType  = srcType;
    m_destDiscType = destType;
    m_input_order  = srcOrder;
    m_output_order = destOrder;

    bool vprint = is_root && false;

    // Compute and store the total number of source and target DoFs corresponding
    // to number of rows and columns in the mapping.
    // Now compute the mapping and store it for the covering mesh
    // Element DoF data is read in TempestRemap face order (GLOBAL_ID-sorted), which is the order
    // the local DoF indices below refer to.
    const std::vector< EntityHandle >& covSrcOrdered = m_remapper->GetMeshEntitiesOrdered( Remapper::CoveringMesh );
    const std::vector< EntityHandle >& srcOrdered    = m_remapper->GetMeshEntitiesOrdered( Remapper::SourceMesh );
    const std::vector< EntityHandle >& tgtOrdered    = m_remapper->GetMeshEntitiesOrdered( Remapper::TargetMesh );
    int srcTagSize = ( m_eInputType == DiscretizationType_FV ? 1 : m_nDofsPEl_Src * m_nDofsPEl_Src );
    if( m_remapper->point_cloud_source )
    {
        assert( m_nDofsPEl_Src == 1 );
        col_gdofmap.resize( m_remapper->m_covering_source_vertices.size(), UINT_MAX );
        col_dtoc_dofmap.resize( m_remapper->m_covering_source_vertices.size(), -1 );
        src_soln_gdofs.resize( m_remapper->m_covering_source_vertices.size(), -1 );
        MB_CHK_ERR(
            m_interface->tag_get_data( m_dofTagSrc, m_remapper->m_covering_source_vertices, &src_soln_gdofs[0] ) );
        srcTagSize = 1;
    }
    else
    {
        col_gdofmap.resize( m_remapper->m_covering_source_entities.size() * srcTagSize, UINT_MAX );
        col_dtoc_dofmap.resize( m_remapper->m_covering_source_entities.size() * srcTagSize, -1 );
        src_soln_gdofs.resize( m_remapper->m_covering_source_entities.size() * srcTagSize, -1 );
        // A rank can legitimately own nothing in a context (e.g. a target partition whose cells
        // have no source coverage at all). An empty std::vector's data() is nullptr, and the
        // (handles, count) overload of tag_get_data reads (nullptr, 0) as MOAB's "whole-mesh tag"
        // convention (Core.cpp CHECK_MESH_NULL): it substitutes one root entity, sets the count to
        // 1, and writes through an equally-null output buffer -- a null-pointer write. The Range
        // overload this code used to call simply iterated zero times. Skip the call instead.
        if( covSrcOrdered.size() )
            MB_CHK_ERR( m_interface->tag_get_data( m_dofTagSrc, covSrcOrdered.data(), covSrcOrdered.size(),
                                                   src_soln_gdofs.data() ) );
    }

    m_nTotDofs_SrcCov = 0;
    if( srcdataGLLNodes == nullptr )
    {
        /* we only have a mapping for elements as DoFs */
        for( unsigned i = 0; i < col_gdofmap.size(); ++i )
        {
            auto gdof = src_soln_gdofs[i];
            assert( gdof > 0 );
            col_gdofmap[i]     = gdof - 1;
            col_dtoc_dofmap[i] = i;
            if( vprint ) std::cout << "Col: " << i << ", " << col_gdofmap[i] << "\n";
            m_nTotDofs_SrcCov++;
        }
    }
    else
    {
        if( isSrcContinuous )
            dgll_cgll_covcol_ldofmap.resize( m_remapper->m_covering_source_entities.size() * srcTagSize, false );
        // Put these remap coefficients into the SparseMatrix map
        for( unsigned j = 0; j < m_remapper->m_covering_source_entities.size(); j++ )
        {
            for( int p = 0; p < m_nDofsPEl_Src; p++ )
            {
                for( int q = 0; q < m_nDofsPEl_Src; q++ )
                {
                    const int localDOF  = ( *srcdataGLLNodes )[p][q][j] - 1;
                    const int offsetDOF = j * srcTagSize + p * m_nDofsPEl_Src + q;
                    if( isSrcContinuous && !dgll_cgll_covcol_ldofmap[localDOF] )
                    {
                        m_nTotDofs_SrcCov++;
                        dgll_cgll_covcol_ldofmap[localDOF] = true;
                    }
                    if( !isSrcContinuous ) m_nTotDofs_SrcCov++;
                    assert( src_soln_gdofs[offsetDOF] > 0 );
                    // For CGLL: weight matrix uses localDOF (continuous shared node index)
                    //   as column index → col_gdofmap must be indexed by localDOF
                    // For DGLL: weight matrix uses offsetDOF (= elem*nP*nP + p*nP + q)
                    //   as column index → col_gdofmap must be indexed by offsetDOF
                    if( isSrcContinuous )
                    {
                        col_gdofmap[localDOF]      = src_soln_gdofs[offsetDOF] - 1;
                        col_dtoc_dofmap[offsetDOF] = localDOF;
                    }
                    else
                    {
                        col_gdofmap[offsetDOF]     = src_soln_gdofs[offsetDOF] - 1;
                        col_dtoc_dofmap[offsetDOF] = offsetDOF;
                    }
                }
            }
        }
    }

    if( m_remapper->point_cloud_source )
    {
        assert( m_nDofsPEl_Src == 1 );
        srccol_gdofmap.resize( m_remapper->m_source_vertices.size(), UINT_MAX );
        srccol_dtoc_dofmap.resize( m_remapper->m_covering_source_vertices.size(), -1 );
        locsrc_soln_gdofs.resize( m_remapper->m_source_vertices.size(), -1 );
        MB_CHK_ERR( m_interface->tag_get_data( m_dofTagSrc, m_remapper->m_source_vertices, &locsrc_soln_gdofs[0] ) );
    }
    else
    {
        srccol_gdofmap.resize( m_remapper->m_source_entities.size() * srcTagSize, UINT_MAX );
        srccol_dtoc_dofmap.resize( m_remapper->m_source_entities.size() * srcTagSize, -1 );
        locsrc_soln_gdofs.resize( m_remapper->m_source_entities.size() * srcTagSize, -1 );
        if( srcOrdered.size() )
            MB_CHK_ERR( m_interface->tag_get_data( m_dofTagSrc, srcOrdered.data(), srcOrdered.size(),
                                                   locsrc_soln_gdofs.data() ) );
    }

    // Now compute the mapping and store it for the original source mesh
    m_nTotDofs_Src = 0;
    if( srcdataGLLNodesSrc == nullptr )
    {
        /* we only have a mapping for elements as DoFs */
        for( unsigned i = 0; i < srccol_gdofmap.size(); ++i )
        {
            auto gdof = locsrc_soln_gdofs[i];
            assert( gdof > 0 );
            srccol_gdofmap[i]     = gdof - 1;
            srccol_dtoc_dofmap[i] = i;
            m_nTotDofs_Src++;
        }
    }
    else
    {
        if( isSrcContinuous ) dgll_cgll_col_ldofmap.resize( m_remapper->m_source_entities.size() * srcTagSize, false );
        // Put these remap coefficients into the SparseMatrix map
        for( unsigned j = 0; j < m_remapper->m_source_entities.size(); j++ )
        {
            for( int p = 0; p < m_nDofsPEl_Src; p++ )
            {
                for( int q = 0; q < m_nDofsPEl_Src; q++ )
                {
                    const int localDOF  = ( *srcdataGLLNodesSrc )[p][q][j] - 1;
                    const int offsetDOF = j * srcTagSize + p * m_nDofsPEl_Src + q;
                    if( isSrcContinuous && !dgll_cgll_col_ldofmap[localDOF] )
                    {
                        m_nTotDofs_Src++;
                        dgll_cgll_col_ldofmap[localDOF] = true;
                    }
                    if( !isSrcContinuous ) m_nTotDofs_Src++;
                    assert( locsrc_soln_gdofs[offsetDOF] > 0 );
                    if( isSrcContinuous )
                    {
                        srccol_gdofmap[localDOF]      = locsrc_soln_gdofs[offsetDOF] - 1;
                        srccol_dtoc_dofmap[offsetDOF] = localDOF;
                    }
                    else
                    {
                        srccol_gdofmap[offsetDOF]     = locsrc_soln_gdofs[offsetDOF] - 1;
                        srccol_dtoc_dofmap[offsetDOF] = offsetDOF;
                    }
                }
            }
        }
    }

    int tgtTagSize = ( m_eOutputType == DiscretizationType_FV ? 1 : m_nDofsPEl_Dest * m_nDofsPEl_Dest );
    if( m_remapper->point_cloud_target )
    {
        assert( m_nDofsPEl_Dest == 1 );
        row_gdofmap.resize( m_remapper->m_target_vertices.size(), UINT_MAX );
        row_dtoc_dofmap.resize( m_remapper->m_target_vertices.size(), -1 );
        tgt_soln_gdofs.resize( m_remapper->m_target_vertices.size(), -1 );
        MB_CHK_ERR( m_interface->tag_get_data( m_dofTagDest, m_remapper->m_target_vertices, &tgt_soln_gdofs[0] ) );
        tgtTagSize = 1;
    }
    else
    {
        row_gdofmap.resize( m_remapper->m_target_entities.size() * tgtTagSize, UINT_MAX );
        row_dtoc_dofmap.resize( m_remapper->m_target_entities.size() * tgtTagSize, -1 );
        tgt_soln_gdofs.resize( m_remapper->m_target_entities.size() * tgtTagSize, -1 );
        if( tgtOrdered.size() )
            MB_CHK_ERR( m_interface->tag_get_data( m_dofTagDest, tgtOrdered.data(), tgtOrdered.size(),
                                                   tgt_soln_gdofs.data() ) );
    }

    // Now compute the mapping and store it for the target mesh
    // To access the GID for each row: row_gdofmap [ row_ldofmap [ 0 : local_ndofs ] ] = GDOF
    m_nTotDofs_Dest = 0;
    if( tgtdataGLLNodes == nullptr )
    {
        /* we only have a mapping for elements as DoFs */
        for( unsigned i = 0; i < row_gdofmap.size(); ++i )
        {
            auto gdof = tgt_soln_gdofs[i];
            assert( gdof > 0 );
            row_gdofmap[i]     = gdof - 1;
            row_dtoc_dofmap[i] = i;
            if( vprint ) std::cout << "Row: " << i << ", " << row_gdofmap[i] << "\n";
            m_nTotDofs_Dest++;
        }
    }
    else
    {
        if( isTgtContinuous ) dgll_cgll_row_ldofmap.resize( m_remapper->m_target_entities.size() * tgtTagSize, false );
        // Put these remap coefficients into the SparseMatrix map
        for( unsigned j = 0; j < m_remapper->m_target_entities.size(); j++ )
        {
            for( int p = 0; p < m_nDofsPEl_Dest; p++ )
            {
                for( int q = 0; q < m_nDofsPEl_Dest; q++ )
                {
                    const int localDOF  = ( *tgtdataGLLNodes )[p][q][j] - 1;
                    const int offsetDOF = j * tgtTagSize + p * m_nDofsPEl_Dest + q;
                    if( isTgtContinuous && !dgll_cgll_row_ldofmap[localDOF] )
                    {
                        m_nTotDofs_Dest++;
                        dgll_cgll_row_ldofmap[localDOF] = true;
                    }
                    if( !isTgtContinuous ) m_nTotDofs_Dest++;
                    assert( tgt_soln_gdofs[offsetDOF] > 0 );
                    if( isTgtContinuous )
                    {
                        row_gdofmap[localDOF]      = tgt_soln_gdofs[offsetDOF] - 1;
                        row_dtoc_dofmap[offsetDOF] = localDOF;
                    }
                    else
                    {
                        row_gdofmap[offsetDOF]     = tgt_soln_gdofs[offsetDOF] - 1;
                        row_dtoc_dofmap[offsetDOF] = offsetDOF;
                    }
                    if( vprint )
                        std::cout << "Row: " << offsetDOF << ", " << localDOF << ", " << row_gdofmap[offsetDOF] << ", "
                                  << m_nTotDofs_Dest << "\n";
                }
            }
        }
    }

    // Let us also allocate the local representation of the sparse matrix
#if defined( MOAB_HAVE_EIGEN3 ) && defined( VERBOSE )
    if( is_root )
    {
        std::cout << "[" << rank << "] DoFs: row = " << m_nTotDofs_Dest << " (gdofmap.size=" << row_gdofmap.size()
                  << "), col_src = " << m_nTotDofs_Src << ", col_cov = " << m_nTotDofs_SrcCov
                  << " (gdofmap.size=" << col_gdofmap.size() << ")\n";
    }
#endif

    // check monotonicity of row_gdofmap and col_gdofmap
#ifdef CHECK_INCREASING_DOF
    for( size_t i = 0; i < row_gdofmap.size() - 1; i++ )
    {
        if( row_gdofmap[i] > row_gdofmap[i + 1] )
            std::cout << " on rank " << rank << " in row_gdofmap[" << i << "]=" << row_gdofmap[i] << " > row_gdofmap["
                      << i + 1 << "]=" << row_gdofmap[i + 1] << " \n";
    }
    for( size_t i = 0; i < col_gdofmap.size() - 1; i++ )
    {
        if( col_gdofmap[i] > col_gdofmap[i + 1] )
            std::cout << " on rank " << rank << " in col_gdofmap[" << i << "]=" << col_gdofmap[i] << " > col_gdofmap["
                      << i + 1 << "]=" << col_gdofmap[i + 1] << " \n";
    }
#endif

    // The DoF numbering each side was given must produce the number of distinct ids its
    // discretization implies; a wrong tag (continuous ids on a DGLL side, say) is caught here
    // rather than as a map with the wrong number of columns.
    MB_CHK_ERR( this->CheckGllDofCounts( srcType, destType ) );

    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::set_col_dc_dofs( std::vector< int >& values_entities )
{
    // col_gdofmap has global dofs , that should be in the list of values, such that
    // row_dtoc_dofmap[offsetDOF] = localDOF;
    // we need to find col_dtoc_dofmap such that: col_gdofmap[ col_dtoc_dofmap[i] ] == values_entities [i];
    // we know that col_gdofmap[0..(nbcols-1)] = global_col_dofs -> in values_entities
    // form first inverse
    //
    // resize and initialize to -1 to signal that this value should not be used, if not set below
    col_dtoc_dofmap.resize( values_entities.size(), -1 );
    for( size_t j = 0; j < values_entities.size(); j++ )
    {
        // values are 1 based, but rowMap, colMap are not
        const auto it = colMap.find( values_entities[j] - 1 );
        if( it != colMap.end() ) col_dtoc_dofmap[j] = it->second;
    }
    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::set_row_dc_dofs( std::vector< int >& values_entities )
{
    //  we need to find row_dtoc_dofmap such that: row_gdofmap[ row_dtoc_dofmap[i] ] == values_entities [i];
    // resize and initialize to -1 to signal that this value should not be used, if not set below
    row_dtoc_dofmap.resize( values_entities.size(), -1 );
    for( size_t j = 0; j < values_entities.size(); j++ )
    {
        // values are 1 based, but rowMap, colMap are not
        const auto it = rowMap.find( values_entities[j] - 1 );
        if( it != rowMap.end() ) row_dtoc_dofmap[j] = it->second;
    }
    return moab::MB_SUCCESS;
}

// Compute which weight-matrix columns the migrated coverage covers.
// delivered[mc] == true iff some covering cell maps to matrix column mc.
static void compute_delivered_columns( int ncols, const std::vector< int >& col_dtoc_dofmap,
                                       std::vector< bool >& delivered )
{
    delivered.assign( ncols, false );
    for( size_t k = 0; k < col_dtoc_dofmap.size(); k++ )
    {
        const int mc = col_dtoc_dofmap[k];
        if( mc >= 0 && mc < ncols ) delivered[mc] = true;
    }
}

int moab::TempestOnlineMap::CountAbsentColumns( int& first_absent_gid ) const
{
    first_absent_gid = -1;
    const int ncols = m_nTotDofs_SrcCov;
    std::vector< bool > delivered;
    compute_delivered_columns( ncols, col_dtoc_dofmap, delivered );
    int cnt = 0;
    for( int mc = 0; mc < ncols; mc++ )
    {
        if( !delivered[mc] )
        {
            cnt++;
            if( first_absent_gid < 0 && mc < (int)col_gdofmap.size() )
                first_absent_gid = (int)col_gdofmap[mc] + 1;  // col_gdofmap is 0-based
        }
    }
    return cnt;
}

int moab::TempestOnlineMap::DropAbsentColumns()
{
    const int ncols = m_nTotDofs_SrcCov;
    std::vector< bool > delivered;
    compute_delivered_columns( ncols, col_dtoc_dofmap, delivered );

    // Zero every stored coefficient whose column was not supplied by coverage.
    // The projection already treats these columns as zero-source (ApplyWeights
    // leaves m_colVector at 0 for them), so this changes no projected value; it
    // only lets the dual-map CAAS bounds loop skip them via its |w|<1e-50 test.
    int dropped = 0;
    for( int r = 0; r < m_weightMatrix.outerSize(); r++ )
    {
        for( WeightMatrix::InnerIterator it( m_weightMatrix, r ); it; ++it )
        {
            const int mc = (int)it.col();
            if( mc < 0 || mc >= ncols || !delivered[mc] )
            {
                if( it.value() != 0.0 ) dropped++;
                it.valueRef() = 0.0;
            }
        }
    }
    // Remove the explicit zeros so iterators no longer visit them.
    m_weightMatrix.prune( []( const Eigen::Index&, const Eigen::Index&, const double& v ) { return v != 0.0; } );
    this->InvalidateApplyPlan();
    return dropped;
}
///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::GenerateRemappingWeights( std::string strInputType,
                                                                  std::string strOutputType,
                                                                  const GenerateOfflineMapAlgorithmOptions& mapOptions,
                                                                  const std::string& srcDofTagName,
                                                                  const std::string& tgtDofTagName )
{
#ifdef MOAB_HAVE_NETCDF
    NcError error( NcError::silent_nonfatal );
#endif

    moab::DebugOutput dbgprint( std::cout, rank, 0 );
    dbgprint.set_prefix( "[TempestOnlineMap]: " );
    moab::ErrorCode rval;

    const bool m_bPointCloudSource = ( m_remapper->point_cloud_source );
    const bool m_bPointCloudTarget = ( m_remapper->point_cloud_target );
    const bool m_bPointCloud       = m_bPointCloudSource || m_bPointCloudTarget;

    // Build a matrix of source and target discretization so that we know how
    // to assign the global DoFs in parallel for the mapping weights.
    // For example,
    //   for FV->FV: the rows represented target DoFs and cols represent source DoFs
    try
    {
        // Check command line parameters (data type arguments)
        STLStringHelper::ToLower( strInputType );
        STLStringHelper::ToLower( strOutputType );

        DiscretizationType eInputType;
        DiscretizationType eOutputType;

        if( strInputType == "fv" )
        {
            eInputType = DiscretizationType_FV;
        }
        else if( strInputType == "cgll" )
        {
            eInputType = DiscretizationType_CGLL;
        }
        else if( strInputType == "dgll" )
        {
            eInputType = DiscretizationType_DGLL;
        }
        else if( strInputType == "pcloud" )
        {
            eInputType = DiscretizationType_PCLOUD;
        }
        else
        {
            _EXCEPTION1( "Invalid \"in_type\" value (%s), expected [fv|cgll|dgll]", strInputType.c_str() );
        }

        if( strOutputType == "fv" )
        {
            eOutputType = DiscretizationType_FV;
        }
        else if( strOutputType == "cgll" )
        {
            eOutputType = DiscretizationType_CGLL;
        }
        else if( strOutputType == "dgll" )
        {
            eOutputType = DiscretizationType_DGLL;
        }
        else if( strOutputType == "pcloud" )
        {
            eOutputType = DiscretizationType_PCLOUD;
        }
        else
        {
            _EXCEPTION1( "Invalid \"out_type\" value (%s), expected [fv|cgll|dgll]", strOutputType.c_str() );
        }

        // set all required input params
        m_bConserved  = !mapOptions.fNoConservation;
        m_bNoBubble   = mapOptions.fNoBubble;
        m_eInputType  = eInputType;
        m_eOutputType = eOutputType;

        // Method flags
        std::string strMapAlgorithm( "" );
        int nMonotoneType = ( mapOptions.fMonotone ) ? ( 1 ) : ( 0 );
        bool fNormalize   = false;

        // Make an index of method arguments
        std::set< std::string > setMethodStrings;
        {
            int iLast = 0;
            for( size_t i = 0; i <= mapOptions.strMethod.length(); i++ )
            {
                if( ( i == mapOptions.strMethod.length() ) || ( mapOptions.strMethod[i] == ';' ) )
                {
                    std::string strMethodString = mapOptions.strMethod.substr( iLast, i - iLast );
                    STLStringHelper::RemoveWhitespaceInPlace( strMethodString );
                    if( strMethodString.length() > 0 )
                    {
                        setMethodStrings.insert( strMethodString );
                    }
                    iLast = i + 1;
                }
            }
        }

        for( const auto& it : setMethodStrings )
        {
            // Piecewise constant monotonicity
            if( it == "mono2" )
            {
                if( ( m_eInputType == DiscretizationType_FV ) && ( m_eOutputType == DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"mono2\" is only used when remapping to/from CGLL or DGLL grids" );
                }
                nMonotoneType = 2;

                // Piecewise linear monotonicity
            }
            else if( it == "mono3" )
            {
                if( ( m_eInputType == DiscretizationType_FV ) && ( m_eOutputType == DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"mono3\" is only used when remapping to/from CGLL or DGLL grids" );
                }
                nMonotoneType = 3;

                // Volumetric remapping from FV to GLL
            }
            else if( it == "volumetric" )
            {
                if( ( m_eInputType != DiscretizationType_FV ) || ( m_eOutputType == DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"volumetric\" may only be used for FV->CGLL or FV->DGLL remapping" );
                }
                strMapAlgorithm = "volumetric";

                // Inverse distance mapping
            }
            else if( it == "invdist" )
            {
                if( ( m_eInputType != DiscretizationType_FV ) || ( m_eOutputType != DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"invdist\" may only be used for FV->FV remapping" );
                }
                strMapAlgorithm = "invdist";

                // Delaunay triangulation mapping
            }
            else if( it == "delaunay" )
            {
                if( ( m_eInputType != DiscretizationType_FV ) || ( m_eOutputType != DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"delaunay\" may only be used for FV->FV remapping" );
                }
                strMapAlgorithm = "delaunay";

                // Bilinear
            }
            else if( it == "bilin" )
            {
                if( ( m_eInputType != DiscretizationType_FV ) || ( m_eOutputType != DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"bilin\" may only be used for FV->FV remapping" );
                }
                strMapAlgorithm = "fvbilin";

                // Integrated bilinear (same as mono3 when source grid is CGLL/DGLL)
            }
            else if( it == "intbilin" )
            {
                if( m_eOutputType != DiscretizationType_FV )
                {
                    _EXCEPTIONT( "--method \"intbilin\" may only be used when mapping to FV." );
                }
                if( m_eInputType == DiscretizationType_FV )
                {
                    strMapAlgorithm = "fvintbilin";
                }
                else
                {
                    strMapAlgorithm = "mono3";
                }

                // Integrated bilinear with generalized Barycentric coordinates
            }
            else if( it == "intbilingb" )
            {
                if( ( m_eInputType != DiscretizationType_FV ) || ( m_eOutputType != DiscretizationType_FV ) )
                {
                    _EXCEPTIONT( "--method \"intbilingb\" may only be used for FV->FV remapping" );
                }
                strMapAlgorithm = "fvintbilingb";
            }
            else if( it == "normalize" )
            {
                // Scale the rows of the finished map to sum to one, as TempestRemap does
                fNormalize = true;
            }
            else
            {
                _EXCEPTION1( "Invalid --method argument \"%s\"", it.c_str() );
            }
        }

        m_nDofsPEl_Src =
            ( m_eInputType == DiscretizationType_FV || m_eInputType == DiscretizationType_PCLOUD ? 1
                                                                                                 : mapOptions.nPin );
        m_nDofsPEl_Dest =
            ( m_eOutputType == DiscretizationType_FV || m_eOutputType == DiscretizationType_PCLOUD ? 1
                                                                                                   : mapOptions.nPout );

        // Set the source and target mesh objects
        MB_CHK_ERR( SetDOFmapTags( srcDofTagName, tgtDofTagName ) );

        ///   the tag should be created already in the e3sm workflow; if not, create it here
        Tag areaTag;
        rval = m_interface->tag_get_handle( "aream", 1, MB_TYPE_DOUBLE, areaTag,
                                            MB_TAG_DENSE | MB_TAG_EXCL | MB_TAG_CREAT );
        if( MB_ALREADY_ALLOCATED == rval )
        {
            if( is_root ) dbgprint.printf( 0, "aream tag already defined \n" );
        }

        double local_areas[3] = { 0.0, 0.0, 0.0 }, global_areas[3] = { 0.0, 0.0, 0.0 };
        if( !m_bPointCloudSource )
        {
            // Calculate Input Mesh Face areas
            if( is_root ) dbgprint.printf( 0, "Calculating input mesh Face areas\n" );
            local_areas[0] = m_meshInput->CalculateFaceAreas( mapOptions.fSourceConcave );
            // Set source element areas as tag on the source mesh (skip when this rank owns no
            // source faces: see the CHECK_MESH_NULL note in SetDOFmapAssociation)
            if( m_remapper->m_source_ordered.handles.size() )
                MB_CHK_ERR( m_interface->tag_set_data( areaTag, m_remapper->m_source_ordered.handles.data(),
                                                       m_remapper->m_source_ordered.handles.size(),
                                                       m_meshInput->vecFaceArea ) );

            // Update coverage source mesh areas as well.
            m_meshInputCov->CalculateFaceAreas( mapOptions.fSourceConcave );
        }

        if( !m_bPointCloudTarget )
        {
            // Calculate Output Mesh Face areas
            if( is_root ) dbgprint.printf( 0, "Calculating output mesh Face areas\n" );
            local_areas[1] = m_meshOutput->CalculateFaceAreas( mapOptions.fTargetConcave );
            // Set target element areas as tag on the target mesh
            if( m_remapper->m_target_ordered.handles.size() )
                MB_CHK_ERR( m_interface->tag_set_data( areaTag, m_remapper->m_target_ordered.handles.data(),
                                                       m_remapper->m_target_ordered.handles.size(),
                                                       m_meshOutput->vecFaceArea ) );
        }

        if( !m_bPointCloud )
        {
            // Calculate Face areas
            if (m_meshOverlap)
            {
                // Verify that overlap mesh is in the correct order (sanity check)
                assert( m_meshOverlap->vecSourceFaceIx.size() == m_meshOverlap->vecTargetFaceIx.size() );

                if( is_root ) dbgprint.printf( 0, "Calculating overlap mesh Face areas\n" );
                local_areas[2] =
                    m_meshOverlap->CalculateFaceAreas( mapOptions.fSourceConcave || mapOptions.fTargetConcave );

#ifdef MOAB_HAVE_MPI
                // CalculateFaceAreas() sums every face it holds; it has no notion of ownership.
                // In parallel the overlap mesh also carries ghost elements -- intersections whose
                // target cell is owned by another rank -- which ConvertOverlapMeshSourceOrdered()
                // flags by setting vecTargetFaceIx to -1 so they are skipped when the weights are
                // accumulated.  Summing the raw total therefore counts those intersections twice
                // (once here, once on the owning rank) and the reduced "Recovered Area" overshoots
                // the sphere.  Subtract the ghost contribution so the reported area matches the
                // area the map is actually built from.
                if( m_pcomm && is_parallel )
                {
                    double ghost_area = 0.0;
                    for( size_t iover = 0; iover < m_meshOverlap->faces.size(); iover++ )
                        if( m_meshOverlap->vecTargetFaceIx[iover] < 0 ) ghost_area += m_meshOverlap->vecFaceArea[iover];
                    local_areas[2] -= ghost_area;
                }
#endif
            }

            // store it as global output for now - used later in reduction
            std::copy( local_areas, local_areas + 3, global_areas );
#ifdef MOAB_HAVE_MPI
            // reduce the local source, target and overlap mesh areas to global areas
            if( m_pcomm && is_parallel )
                MPI_Reduce( local_areas, global_areas, 3, MPI_DOUBLE, MPI_SUM, 0, m_pcomm->comm() );
#endif
            if( is_root )
            {
                dbgprint.printf( 0, "Input Mesh Geometric Area: %1.15e\n", global_areas[0] );
                dbgprint.printf( 0, "Output Mesh Geometric Area: %1.15e\n", global_areas[1] );
                if (m_meshOverlap) dbgprint.printf( 0, "Overlap Mesh Recovered Area: %1.15e\n", global_areas[2] );
            }

            // Correct areas to match the areas calculated in the overlap mesh
            constexpr bool fCorrectAreas = true;
            if( fCorrectAreas && m_meshOverlap )  // In MOAB-TempestRemap, we will always keep this to be true
            {
                if( is_root ) dbgprint.printf( 0, "Correcting source/target areas to overlap mesh areas\n" );
                DataArray1D< double > dSourceArea( m_meshInputCov->faces.size() );
                DataArray1D< double > dTargetArea( m_meshOutput->faces.size() );

                assert( m_meshOverlap->vecSourceFaceIx.size() == m_meshOverlap->faces.size() );
                assert( m_meshOverlap->vecTargetFaceIx.size() == m_meshOverlap->faces.size() );
                assert( m_meshOverlap->vecFaceArea.GetRows() == m_meshOverlap->faces.size() );

                assert( m_meshInputCov->vecFaceArea.GetRows() == m_meshInputCov->faces.size() );
                assert( m_meshOutput->vecFaceArea.GetRows() == m_meshOutput->faces.size() );

                // Overlap faces are ordered (source GLOBAL_ID, target GLOBAL_ID), so both sums
                // below run in a fixed order that does not depend on the element order of the
                // input files or on the decomposition.
                //
                // Ghost pieces (target owned by another rank, vecTargetFaceIx < 0) DO contribute
                // to the source area: AugmentOverlapSet() delivers every piece of a source cell
                // that straddles a partition boundary precisely so that per-source sums are
                // complete, and the kernels already use them (dConstraint). Leaving them out
                // made the partial sum fail the acceptance test below, so parallel runs kept
                // the geometric area where serial kept the accumulated one -- a ~1e-16 relative
                // difference that propagated into every weight of that source cell.
                if( const char* dumpfile = getenv( "MBTEMPEST_DUMP_OVERLAP_ORDER" ) )
                {
                    // BfB diagnostics: every overlap piece, in the order this rank visits it, as
                    //     <source GLOBAL_ID> <target GLOBAL_ID> <ghost flag> <piece area>
                    // one file per rank. The ids come from the SourceParent/TargetParent tags, so
                    // they are the true parent ids even for a ghost piece whose target is owned
                    // elsewhere (local target index -1); the ghost flag is 1 for those. Writing
                    // the visiting order, not a sorted list, is deliberate: the per-source-cell
                    // area sums depend on it.
                    const std::vector< EntityHandle >& ovH =
                        m_remapper->GetMeshEntitiesOrdered( moab::Remapper::OverlapMesh );
                    Tag spTag = nullptr, tpTag = nullptr;
                    m_interface->tag_get_handle( "SourceParent", spTag );
                    m_interface->tag_get_handle( "TargetParent", tpTag );
                    const size_t nov = std::min( ovH.size(), m_meshOverlap->faces.size() );
                    std::vector< int > sp( nov, -1 ), tp( nov, -1 );
                    if( nov && spTag ) m_interface->tag_get_data( spTag, ovH.data(), nov, sp.data() );
                    if( nov && tpTag ) m_interface->tag_get_data( tpTag, ovH.data(), nov, tp.data() );

                    // One file per rank PER MAP. A coupled run builds several maps in the same
                    // process, and a bare "<file>.<rank>" name meant each one truncated the
                    // previous, so only the last map survived -- useless when the map under
                    // investigation is not the last one. The sequence number is the index of the
                    // GenerateRemappingWeights call, which every rank reaches in the same order,
                    // so file <file>.<seq>.<rank> holds the same map on every rank.
                    static int s_dumpSeq = 0;
                    const int dumpSeq    = s_dumpSeq++;
                    std::ofstream ofs( std::string( dumpfile ) + "." + std::to_string( dumpSeq ) + "." +
                                       std::to_string( rank ) );
                    ofs.precision( 17 );
                    // Header: which map this is, so the files are self-identifying.
                    ofs << "# seq " << dumpSeq << " rank " << rank << " npieces " << nov << " srcents "
                        << m_meshInputCov->faces.size() << " tgtents " << m_meshOutput->faces.size() << "\n";
                    for( size_t i = 0; i < nov; i++ )
                    {
                        ofs << sp[i] << " " << tp[i] << " " << ( m_meshOverlap->vecTargetFaceIx[i] < 0 ? 1 : 0 )
                            << " " << std::scientific << m_meshOverlap->vecFaceArea[i];
                        // Vertices too, at full precision and in polygon order: an area that
                        // differs between two runs is either a different polygon or the same
                        // polygon measured differently, and only the coordinates separate the
                        // two. A mesh export will not do it -- VTK writes ~10 digits.
                        const Face& f = m_meshOverlap->faces[i];
                        ofs << " |";
                        for( size_t iv = 0; iv < f.edges.size(); iv++ )
                        {
                            const Node& nd = m_meshOverlap->nodes[f[iv]];
                            ofs << " " << nd.x << " " << nd.y << " " << nd.z;
                        }
                        ofs << "\n";
                    }
                }

                for( size_t i = 0; i < m_meshOverlap->faces.size(); i++ )
                {
                    const int ixS = m_meshOverlap->vecSourceFaceIx[i];
                    const int ixT = m_meshOverlap->vecTargetFaceIx[i];
                    if( ixS < 0 ) continue;

                    assert( static_cast< size_t >( ixS ) < m_meshInputCov->faces.size() );
                    dSourceArea[ixS] += m_meshOverlap->vecFaceArea[i];
                    if( ixT < 0 ) continue;  // ghost piece: only the source side sees it here

                    assert( static_cast< size_t >( ixT ) < m_meshOutput->faces.size() );
                    dTargetArea[ixT] += m_meshOverlap->vecFaceArea[i];
                }

                // How much disagreement between the accumulated overlap area and the
                // geometric area we are willing to absorb.
                //
                // For meshes whose domains coincide, the two agree to roundoff and the
                // 1e-10 test simply avoids replacing a good geometric area with a
                // slightly noisier accumulated one.
                //
                // For a regionally refined mesh they legitimately differ: a cell on the
                // edge of the other mesh's domain is only partly covered, so its overlap
                // contributions sum to a fraction of its geometric area.  The 1e-10 test
                // then rejects the correction precisely where it is needed, leaving the
                // cell with its full area while it receives only part of the overlap --
                // which drives its map row sum below one.  Accept the accumulated area
                // for any cell that received a contribution, and leave cells with no
                // coverage at their geometric area (they are outside the other domain;
                // zeroing them would divide by zero downstream).
                const bool regional = ( m_remapper != nullptr && m_remapper->IsRegionalMesh() );

                auto accept_area = [regional]( double accumulated, double geometric ) -> bool {
                    if( regional ) return accumulated > 0.0;
                    return fabs( accumulated - geometric ) < 1.0e-10;
                };

                size_t nUncoveredTarget = 0;
                std::vector< char > srcAreaCorrected( m_meshInputCov->faces.size(), 0 );
                for( size_t i = 0; i < m_meshInputCov->faces.size(); i++ )
                {
                    if( accept_area( dSourceArea[i], m_meshInputCov->vecFaceArea[i] ) )
                    {
                        m_meshInputCov->vecFaceArea[i] = dSourceArea[i];
                        srcAreaCorrected[i]            = 1;
                    }
                }
                // The kernels read the coverage areas just corrected above; the map writer
                // reads the owned source mesh, which in parallel is a different object.
                MB_CHK_ERR( this->PropagateCorrectedSourceAreas( srcAreaCorrected ) );
                for( size_t i = 0; i < m_meshOutput->faces.size(); i++ )
                {
                    if( accept_area( dTargetArea[i], m_meshOutput->vecFaceArea[i] ) )
                        m_meshOutput->vecFaceArea[i] = dTargetArea[i];
                    else if( regional && dTargetArea[i] <= 0.0 )
                        nUncoveredTarget++;
                }

                if( regional )
                {
                    // A regional remap legitimately leaves parts of the target uncovered.
                    // Report it: silently emitting empty rows is what made the previous
                    // behaviour so hard to diagnose.
                    //
                    // Only the target count is meaningful.  m_meshInputCov is the
                    // *coverage* mesh, so in parallel it also holds cells owned by other
                    // ranks -- these have no overlap here by construction, and their
                    // number grows with the ghost-layer count rather than with the size
                    // of any hole.  Reporting that as "uncovered" would be alarming and
                    // wrong, so it is left out.
                    size_t nUncovered = nUncoveredTarget;
#ifdef MOAB_HAVE_MPI
                    if( m_pcomm && is_parallel )
                    {
                        size_t local = nUncoveredTarget;
                        MPI_Reduce( &local, &nUncovered, 1, MPI_UNSIGNED_LONG, MPI_SUM, 0, m_pcomm->comm() );
                    }
#endif
                    if( is_root && nUncovered > 0 )
                        dbgprint.printf( 0,
                                         "Regional mesh: %zu target cells have no overlap coverage; their areas "
                                         "are left geometric and their map rows will be empty\n",
                                         nUncovered );
                }
            }

            // Set source mesh areas in map
            if( !m_bPointCloudSource && eInputType == DiscretizationType_FV )
            {
                this->SetSourceAreas( m_meshInputCov->vecFaceArea );
                if( m_meshInputCov->vecMask.size() )
                {
                    this->SetSourceMask( m_meshInputCov->vecMask );
                }
            }

            // Set target mesh areas in map
            if( !m_bPointCloudTarget && eOutputType == DiscretizationType_FV )
            {
                this->SetTargetAreas( m_meshOutput->vecFaceArea );
                if( m_meshOutput->vecMask.size() )
                {
                    this->SetTargetMask( m_meshOutput->vecMask );
                }
            }

            // NOTE: Mesh::CalculateFaceAreasFromOverlap() looks like the natural helper
            // for the sub-area case, but it is the wrong tool here on two counts: it
            // indexes by vecSourceFaceIx, which refers to the *coverage* mesh rather
            // than m_meshInput, and it zeroes every area before accumulating, which
            // would discard the geometric area of cells the overlap never touches.  The
            // per-cell correction above does the same accumulation with the right
            // indexing and only replaces areas it can justify.
        }

        // Finite volume input / Finite volume output
        if( ( eInputType == DiscretizationType_FV ) && ( eOutputType == DiscretizationType_FV ) )
        {
            // Generate reverse node array and edge map
            if( m_meshInputCov->revnodearray.size() == 0 ) m_meshInputCov->ConstructReverseNodeArray();
            if( m_meshInputCov->edgemap.size() == 0 ) m_meshInputCov->ConstructEdgeMap( false );

            // Initialize coordinates for map
            this->InitializeSourceCoordinatesFromMeshFV( *m_meshInputCov );
            this->InitializeTargetCoordinatesFromMeshFV( *m_meshOutput );

            this->m_pdataGLLNodesIn  = nullptr;
            this->m_pdataGLLNodesOut = nullptr;

            // Finite volume input / Finite element output
            MB_CHK_ERR( this->SetDOFmapAssociation( eInputType, mapOptions.nPin, false, nullptr, nullptr, eOutputType,
                                                    mapOptions.nPout, false, nullptr ) );

            // Construct remap for FV-FV
            if( is_root ) dbgprint.printf( 0, "Calculating remap weights\n" );

            // The native bilin/intbilin/delaunay kernels certify their stencil against the
            // coverage boundary, which presumes the global mesh is closed: on a regional,
            // land-only or culled-ocean source every coastline edge would be taken for a
            // coverage cut and the kernel would refuse. Such a source gets TempestRemap's own
            // kernel, as before. Collective: every rank must take the same branch.
            bool srcHasBoundary = false;
            if( strMapAlgorithm == "delaunay" || strMapAlgorithm == "fvintbilin" || strMapAlgorithm == "fvbilin" )
            {
                MB_CHK_ERR( m_remapper->SourceMeshHasBoundary( srcHasBoundary ) );
                if( srcHasBoundary && is_root )
                    std::cout << "[TempestOnlineMap] WARNING: the source mesh has a boundary; the certified native '"
                              << strMapAlgorithm
                              << "' kernel needs a closed mesh, so TempestRemap's kernel is used instead. Its stencil "
                                 "is built from whatever the coverage holds, so in parallel the weights near a "
                                 "partition cut need not match the serial map, and a coverage too thin to build a "
                                 "stencil from is an error. Giving every rank the whole source (--ghost -2, or "
                                 "iMOAB_SetMapGhostLayers with -2) restores the serial map exactly.\n";
            }

            // Construct OfflineMap
            if( strMapAlgorithm == "invdist" )
            {
                if( m_meshInputCov->faces.size() )
                {
                    if( is_root ) dbgprint.printf( 0, "Calculating map (invdist)\n" );
                    LinearRemapFVtoFVInvDist( *m_meshInputCov, *m_meshOutput, *m_meshOverlap, *this );
                }
            }
            else if( strMapAlgorithm == "delaunay" ) // does not need intersection mesh
            {
                if( m_meshInputCov->faces.size() )
                {
                    if( is_root ) dbgprint.printf( 0, "Calculating map (delaunay)\n" );
                    if( srcHasBoundary )
                    {
                        Mesh dummy;
                        LinearRemapTriangulation( *m_meshInputCov, *m_meshOutput, m_meshOverlap ? *m_meshOverlap : dummy,
                                                  *this );
                    }
                    else
                    {
                        // Native kernel: per-panel triangulation of the local coverage with a
                        // circumcircle certificate, instead of TempestRemap's
                        // LinearRemapTriangulation, whose result depends on the point set given.
                        MB_CHK_ERR( this->LinearRemapDelaunay_MOAB() );
                    }
                }
            }
            else if( strMapAlgorithm == "fvintbilin" )
            {
                if( m_meshInputCov->faces.size() )
                {
                    if( is_root ) dbgprint.printf( 0, "Calculating map (intbilin)\n" );
                    if( srcHasBoundary )
                        LinearRemapIntegratedBilinear( *m_meshInputCov, *m_meshOutput, *m_meshOverlap, *this );
                    else
                    {
                        // Native kernel: the certified global dual built from the local coverage,
                        // instead of TempestRemap's LinearRemapIntegratedBilinear, which switches to
                        // a local-dual branch as soon as its input mesh has a boundary edge.
                        MB_CHK_ERR( this->LinearRemapIntegratedBilinear_MOAB() );
                    }
                }
            }
            else if( strMapAlgorithm == "fvintbilingb" )
            {
                if( m_meshInputCov->faces.size() )
                {
                    if( is_root ) dbgprint.printf( 0, "Calculating map (intbilingb)\n" );
                    LinearRemapIntegratedGeneralizedBarycentric( *m_meshInputCov, *m_meshOutput, *m_meshOverlap,
                                                                 *this );
                }
            }
            else if( strMapAlgorithm == "fvbilin" ) // does not need intersection mesh
            {
#ifdef VERBOSE
                if( is_root )
                {
                    m_meshInputCov->Write( "SourceMeshMBTR.g" );
                    m_meshOutput->Write( "TargetMeshMBTR.g" );
                }
                else
                {
                    m_meshInputCov->Write( "SourceMeshMBTR" + std::to_string( rank ) + ".g" );
                    m_meshOutput->Write( "TargetMeshMBTR" + std::to_string( rank ) + ".g" );
                }
#endif

                if( m_meshInputCov->faces.size() )
                {
                    if( is_root ) dbgprint.printf( 0, "Calculating map (bilin)\n" );
                    if( srcHasBoundary )
                    {
                        Mesh dummy;
                        LinearRemapBilinear( *m_meshInputCov, *m_meshOutput, m_meshOverlap ? *m_meshOverlap : dummy,
                                             *this );
                    }
                    else
                    {
                        // Native kernel: the global dual, built from the local coverage with a
                        // completeness certificate, instead of TempestRemap's LinearRemapBilinear,
                        // which changes algorithm as soon as its input mesh has a boundary edge.
                        MB_CHK_ERR( this->LinearRemapBilinear_MOAB() );
                    }
                }
            }
            else
            {
                if( is_root ) dbgprint.printf( 0, "Calculating conservative FV-FV map\n" );
                if( m_meshInputCov->faces.size() )
                {
#ifdef USE_NATIVE_TEMPESTREMAP_ROUTINES
                    LinearRemapFVtoFV( *m_meshInputCov, *m_meshOutput, *m_meshOverlap,
                                       ( mapOptions.fMonotone ) ? ( 1 ) : ( mapOptions.nPin ), *this );
#else
                    LinearRemapFVtoFV_Tempest_MOAB( ( mapOptions.fMonotone ? 1 : mapOptions.nPin ) );
#endif
                }
            }
        }
        else if( eInputType == DiscretizationType_FV )
        {
            DataArray3D< double > dataGLLJacobian;

            if( is_root ) dbgprint.printf( 0, "Generating output mesh meta data\n" );
            double dNumericalArea_loc = GenerateMetaData( *m_meshOutput, mapOptions.nPout, mapOptions.fNoBubble,
                                                          dataGLLNodesDest, dataGLLJacobian );

            double dNumericalArea = dNumericalArea_loc;
#ifdef MOAB_HAVE_MPI
            if( m_pcomm )
                MPI_Reduce( &dNumericalArea_loc, &dNumericalArea, 1, MPI_DOUBLE, MPI_SUM, 0, m_pcomm->comm() );
#endif
            if( is_root ) dbgprint.printf( 0, "Output Mesh Numerical Area: %1.15e\n", dNumericalArea );

            // Initialize coordinates for map
            this->InitializeSourceCoordinatesFromMeshFV( *m_meshInputCov );
            this->InitializeTargetCoordinatesFromMeshFE( *m_meshOutput, mapOptions.nPout, dataGLLNodesDest );

            this->m_pdataGLLNodesIn  = nullptr;
            this->m_pdataGLLNodesOut = &dataGLLNodesDest;

            // Generate the continuous Jacobian
            bool fContinuous = ( eOutputType == DiscretizationType_CGLL );

            if( eOutputType == DiscretizationType_CGLL )
            {
                GenerateUniqueJacobian( dataGLLNodesDest, dataGLLJacobian, this->GetTargetAreas() );
            }
            else
            {
                GenerateDiscontinuousJacobian( dataGLLJacobian, this->GetTargetAreas() );
            }

            // Generate reverse node array and edge map
            if( m_meshInputCov->revnodearray.size() == 0 ) m_meshInputCov->ConstructReverseNodeArray();
            if( m_meshInputCov->edgemap.size() == 0 ) m_meshInputCov->ConstructEdgeMap( false );

            // Finite volume input / Finite element output
            MB_CHK_ERR( this->SetDOFmapAssociation( eInputType, mapOptions.nPin, false, nullptr, nullptr, eOutputType,
                                                    mapOptions.nPout, ( eOutputType == DiscretizationType_CGLL ),
                                                    &dataGLLNodesDest ) );

            // With owner-only rows normalised by the complete nodal area J(n), the conservation
            // check and every consumer of the target areas need that same complete J(n), not the
            // sum over this rank's elements alone. Same terms in the same order as serial, so the
            // serial value is bitwise unchanged. Legacy emission keeps the per-rank partial J.
            if( eOutputType == DiscretizationType_CGLL && m_gllAssembly == GllRowAssembly::Exchange )
                MB_CHK_ERR( this->AssembleNodalAreas( Remapper::TargetMesh, dataGLLNodesDest, dataGLLJacobian,
                                                      row_gdofmap, this->GetTargetAreas() ) );

            // Generate remap weights
            if( strMapAlgorithm == "volumetric" )
            {
                if( is_root ) dbgprint.printf( 0, "Calculating remapping weights for FV->GLL (volumetric)\n" );
                LinearRemapFVtoGLL_Volumetric( *m_meshInputCov, *m_meshOutput, *m_meshOverlap, dataGLLNodesDest,
                                               dataGLLJacobian, this->GetTargetAreas(), mapOptions.nPin, *this,
                                               nMonotoneType, fContinuous, mapOptions.fNoConservation );
            }
            else
            {
                if( is_root ) dbgprint.printf( 0, "Calculating remapping weights for FV->GLL\n" );
                // Native port of LinearRemapFVtoGLL: exchanges ghost-piece integrals so the
                // per-source-cell constraint is complete on every rank, and assembles continuous
                // target rows across ranks (see LinearRemapFVtoGLL_MOAB).
                LinearRemapFVtoGLL_MOAB( dataGLLNodesDest, dataGLLJacobian, this->GetTargetAreas(), mapOptions.nPin,
                                         nMonotoneType, fContinuous, mapOptions.fNoConservation );
            }
        }
        else if( ( eInputType == DiscretizationType_PCLOUD ) || ( eOutputType == DiscretizationType_PCLOUD ) )
        {
            DataArray3D< double > dataGLLJacobian;
            if( !m_bPointCloudSource )
            {
                // Generate reverse node array and edge map
                if( m_meshInputCov->revnodearray.size() == 0 ) m_meshInputCov->ConstructReverseNodeArray();
                if( m_meshInputCov->edgemap.size() == 0 ) m_meshInputCov->ConstructEdgeMap( false );

                // Initialize coordinates for map
                if( eInputType == DiscretizationType_FV )
                {
                    this->InitializeSourceCoordinatesFromMeshFV( *m_meshInputCov );
                }
                else
                {
                    if( is_root ) dbgprint.printf( 0, "Generating input mesh meta data\n" );
                    DataArray3D< double > dataGLLJacobianSrc;
                    GenerateMetaData( *m_meshInputCov, mapOptions.nPin, mapOptions.fNoBubble, dataGLLNodesSrcCov,
                                      dataGLLJacobian );
                    GenerateMetaData( *m_meshInput, mapOptions.nPin, mapOptions.fNoBubble, dataGLLNodesSrc,
                                      dataGLLJacobianSrc );
                }
            }
            // else { /* Source is a point cloud dataset */ }

            if( !m_bPointCloudTarget )
            {
                // Generate reverse node array and edge map
                if( m_meshOutput->revnodearray.size() == 0 ) m_meshOutput->ConstructReverseNodeArray();
                if( m_meshOutput->edgemap.size() == 0 ) m_meshOutput->ConstructEdgeMap( false );

                // Initialize coordinates for map
                if( eOutputType == DiscretizationType_FV )
                {
                    this->InitializeSourceCoordinatesFromMeshFV( *m_meshOutput );
                }
                else
                {
                    if( is_root ) dbgprint.printf( 0, "Generating output mesh meta data\n" );
                    GenerateMetaData( *m_meshOutput, mapOptions.nPout, mapOptions.fNoBubble, dataGLLNodesDest,
                                      dataGLLJacobian );
                }
            }
            // else { /* Target is a point cloud dataset */ }

            // Finite volume input / Finite element output
            MB_CHK_ERR( this->SetDOFmapAssociation(
                eInputType, mapOptions.nPin, ( eInputType == DiscretizationType_CGLL ),
                ( m_bPointCloudSource || eInputType == DiscretizationType_FV ? nullptr : &dataGLLNodesSrcCov ),
                ( m_bPointCloudSource || eInputType == DiscretizationType_FV ? nullptr : &dataGLLNodesSrc ),
                eOutputType, mapOptions.nPout, ( eOutputType == DiscretizationType_CGLL ),
                ( m_bPointCloudTarget ? nullptr : &dataGLLNodesDest ) ) );

            // Construct remap
            if( is_root ) dbgprint.printf( 0, "Calculating remap weights with Nearest-Neighbor method\n" );
            MB_CHK_ERR( LinearRemapNN_MOAB( true /*use_GID_matching*/, false /*strict_check*/ ) );
        }
        else if( ( eInputType != DiscretizationType_FV ) && ( eOutputType == DiscretizationType_FV ) )
        {
            DataArray3D< double > dataGLLJacobianSrc, dataGLLJacobian;

            if( is_root ) dbgprint.printf( 0, "Generating input mesh meta data\n" );
            // generate metadata for the input meshes (both source and covering source)
            GenerateMetaData( *m_meshInput, mapOptions.nPin, mapOptions.fNoBubble, dataGLLNodesSrc,
                              dataGLLJacobianSrc );
            GenerateMetaData( *m_meshInputCov, mapOptions.nPin, mapOptions.fNoBubble, dataGLLNodesSrcCov,
                              dataGLLJacobian );

            if( dataGLLNodesSrcCov.GetSubColumns() != m_meshInputCov->faces.size() )
            {
                _EXCEPTIONT( "Number of element does not match between metadata and "
                             "input mesh" );
            }

            // Initialize coordinates for map
            this->InitializeSourceCoordinatesFromMeshFE( *m_meshInputCov, mapOptions.nPin, dataGLLNodesSrcCov );
            this->InitializeTargetCoordinatesFromMeshFV( *m_meshOutput );

            // Generate the continuous Jacobian for input mesh
            bool fContinuousIn = ( eInputType == DiscretizationType_CGLL );

            if( eInputType != DiscretizationType_CGLL )
            {
                GenerateDiscontinuousJacobian( dataGLLJacobian, this->GetSourceAreas() );
            }

            // Finite element input / Finite volume output
            MB_CHK_ERR( this->SetDOFmapAssociation( eInputType, mapOptions.nPin,
                                                    ( eInputType == DiscretizationType_CGLL ), &dataGLLNodesSrcCov,
                                                    &dataGLLNodesSrc, eOutputType, mapOptions.nPout, false, nullptr ) );

            if( eInputType == DiscretizationType_CGLL )
            {
                // Complete nodal areas on the coverage nodes (every element meeting at a node,
                // from whichever rank holds it), not the partial sum over local coverage
                // elements. Needs the DoF maps, hence after SetDOFmapAssociation.
                MB_CHK_ERR( this->AssembleCoverageNodalAreas( dataGLLNodesSrcCov, dataGLLJacobian, dataGLLNodesSrc,
                                                              dataGLLJacobianSrc, this->GetSourceAreas() ) );
                MB_CHK_ERR( this->DumpGLLNodalAssembly( dataGLLNodesSrcCov, dataGLLJacobian ) );
            }

            // Generate remap
            if( is_root ) dbgprint.printf( 0, "Calculating remap weights\n" );

            if( strMapAlgorithm == "volumetric" )
            {
                _EXCEPTIONT( "Unimplemented: Volumetric currently unavailable for"
                             "GLL input mesh" );
            }

            this->m_pdataGLLNodesIn  = &dataGLLNodesSrcCov;
            this->m_pdataGLLNodesOut = nullptr;

#ifdef USE_NATIVE_TEMPESTREMAP_ROUTINES
            LinearRemapSE4( *m_meshInputCov, *m_meshOutput, *m_meshOverlap, dataGLLNodesSrcCov, dataGLLJacobian,
                            nMonotoneType, fContinuousIn, mapOptions.fNoConservation, mapOptions.fSparseConstraints,
                            *this );
#else
            LinearRemapSE4_Tempest_MOAB( dataGLLNodesSrcCov, dataGLLJacobian, nMonotoneType, fContinuousIn,
                                         mapOptions.fNoConservation, mapOptions.fSparseConstraints );
#endif
        }
        else if( ( eInputType != DiscretizationType_FV ) && ( eOutputType != DiscretizationType_FV ) )
        {
            DataArray3D< double > dataGLLJacobianIn, dataGLLJacobianSrc;
            DataArray3D< double > dataGLLJacobianOut;

            // Input metadata
            if( is_root ) dbgprint.printf( 0, "Generating input mesh meta data\n" );
            // generate metadata for the input meshes (both source and covering source)
            GenerateMetaData( *m_meshInput, mapOptions.nPin, mapOptions.fNoBubble, dataGLLNodesSrc,
                              dataGLLJacobianSrc );
            // now coverage
            GenerateMetaData( *m_meshInputCov, mapOptions.nPin, mapOptions.fNoBubble, dataGLLNodesSrcCov,
                              dataGLLJacobianIn );
            // Output metadata
            if( is_root ) dbgprint.printf( 0, "Generating output mesh meta data\n" );
            GenerateMetaData( *m_meshOutput, mapOptions.nPout, mapOptions.fNoBubble, dataGLLNodesDest,
                              dataGLLJacobianOut );

            // Initialize coordinates for map
            this->InitializeSourceCoordinatesFromMeshFE( *m_meshInputCov, mapOptions.nPin, dataGLLNodesSrcCov );
            this->InitializeTargetCoordinatesFromMeshFE( *m_meshOutput, mapOptions.nPout, dataGLLNodesDest );

            // Generate the continuous Jacobian for input mesh
            bool fContinuousIn = ( eInputType == DiscretizationType_CGLL );

            if( eInputType != DiscretizationType_CGLL )
            {
                GenerateDiscontinuousJacobian( dataGLLJacobianIn, this->GetSourceAreas() );
            }

            // Generate the continuous Jacobian for output mesh
            bool fContinuousOut = ( eOutputType == DiscretizationType_CGLL );

            if( eOutputType == DiscretizationType_CGLL )
            {
                GenerateUniqueJacobian( dataGLLNodesDest, dataGLLJacobianOut, this->GetTargetAreas() );
            }
            else
            {
                GenerateDiscontinuousJacobian( dataGLLJacobianOut, this->GetTargetAreas() );
            }

            // Input Finite Element to Output Finite Element
            MB_CHK_ERR( this->SetDOFmapAssociation( eInputType, mapOptions.nPin,
                                                    ( eInputType == DiscretizationType_CGLL ), &dataGLLNodesSrcCov,
                                                    &dataGLLNodesSrc, eOutputType, mapOptions.nPout,
                                                    ( eOutputType == DiscretizationType_CGLL ), &dataGLLNodesDest ) );

            if( eOutputType == DiscretizationType_CGLL && m_gllAssembly == GllRowAssembly::Exchange )
                MB_CHK_ERR( this->AssembleNodalAreas( Remapper::TargetMesh, dataGLLNodesDest, dataGLLJacobianOut,
                                                      row_gdofmap, this->GetTargetAreas() ) );

            if( eInputType == DiscretizationType_CGLL )
            {
                MB_CHK_ERR( this->DumpGLLNodalAssembly( dataGLLNodesSrcCov, dataGLLJacobianIn ) );
                MB_CHK_ERR( this->AssembleCoverageNodalAreas( dataGLLNodesSrcCov, dataGLLJacobianIn, dataGLLNodesSrc,
                                                              dataGLLJacobianSrc, this->GetSourceAreas() ) );
            }

            this->m_pdataGLLNodesIn  = &dataGLLNodesSrcCov;
            this->m_pdataGLLNodesOut = &dataGLLNodesDest;

            // Generate remap
            if( is_root ) dbgprint.printf( 0, "Calculating remap weights\n" );

            if( const char* dumpfile = getenv( "MBTEMPEST_DUMP_GLL2_INPUTS" ) )
            {
                // Same record layout as the instrumented native GenerateOfflineMap (parity work)
                FILE* f = fopen( dumpfile, "w" );
                for( size_t k = 0; k < m_meshInputCov->faces.size(); k++ ) fprintf( f, "SA %zu %.17e\n", k, m_meshInputCov->vecFaceArea[k] );
                for( size_t k = 0; k < m_meshOutput->faces.size(); k++ ) fprintf( f, "TA %zu %.17e\n", k, m_meshOutput->vecFaceArea[k] );
                for( size_t k = 0; k < m_meshOverlap->faces.size(); k++ ) fprintf( f, "OA %zu %.17e\n", k, m_meshOverlap->vecFaceArea[k] );
                for( size_t k = 0; k < m_meshInputCov->faces.size(); k++ ) for( int p = 0; p < mapOptions.nPin; p++ ) for( int q = 0; q < mapOptions.nPin; q++ ) fprintf( f, "JI %zu %d %d %.17e\n", k, p, q, dataGLLJacobianIn[p][q][k] );
                for( size_t k = 0; k < m_meshOutput->faces.size(); k++ ) for( int p = 0; p < mapOptions.nPout; p++ ) for( int q = 0; q < mapOptions.nPout; q++ ) fprintf( f, "JO %zu %d %d %.17e\n", k, p, q, dataGLLJacobianOut[p][q][k] );
                for( size_t k = 0; k < this->GetTargetAreas().GetRows(); k++ ) fprintf( f, "NA %zu %.17e\n", k, this->GetTargetAreas()[k] );
                for( size_t k = 0; k < m_meshInputCov->faces.size(); k++ ) for( size_t v = 0; v < m_meshInputCov->faces[k].edges.size(); v++ ) { const Node& n = m_meshInputCov->nodes[m_meshInputCov->faces[k][v]]; fprintf( f, "SN %zu %zu %.17e %.17e %.17e\n", k, v, n.x, n.y, n.z ); }
                for( size_t k = 0; k < m_meshOutput->faces.size(); k++ ) for( size_t v = 0; v < m_meshOutput->faces[k].edges.size(); v++ ) { const Node& n = m_meshOutput->nodes[m_meshOutput->faces[k][v]]; fprintf( f, "TN %zu %zu %.17e %.17e %.17e\n", k, v, n.x, n.y, n.z ); }
                fclose( f );
            }
#ifdef USE_NATIVE_TEMPESTREMAP_ROUTINES
            LinearRemapGLLtoGLL_Integrated( *m_meshInputCov, *m_meshOutput, *m_meshOverlap, dataGLLNodesSrcCov,
                                            dataGLLJacobianIn, dataGLLNodesDest, dataGLLJacobianOut,
                                            this->GetTargetAreas(), mapOptions.nPin, mapOptions.nPout, nMonotoneType,
                                            fContinuousIn, fContinuousOut, mapOptions.fSparseConstraints, *this );
#else
            LinearRemapGLLtoGLL2_MOAB( dataGLLNodesSrcCov, dataGLLJacobianIn, dataGLLNodesDest, dataGLLJacobianOut,
                                       this->GetTargetAreas(), mapOptions.nPin, mapOptions.nPout, nMonotoneType,
                                       fContinuousIn, fContinuousOut, mapOptions.fNoConservation );
#endif
        }
        else
        {
            _EXCEPTIONT( "Not implemented" );
        }

        if( fNormalize )
        {
            if( is_root ) dbgprint.printf( 0, "Normalizing the rows of the map\n" );
            this->NormalizeRows();
        }

#ifdef MOAB_HAVE_EIGEN3
        copy_tempest_sparsemat_to_eigen3();
#endif

#ifdef MOAB_HAVE_MPI
        if (m_meshOverlap)
        {
            // Remove ghosted entities from overlap set
            moab::Range ghostedEnts;
            MB_CHK_ERR( m_remapper->GetOverlapAugmentedEntities( ghostedEnts ) );
            moab::EntityHandle m_meshOverlapSet = m_remapper->GetMeshSet( moab::Remapper::OverlapMesh );
            MB_CHK_SET_ERR( m_interface->remove_entities( m_meshOverlapSet, ghostedEnts ),
                            "Deleting ghosted entities failed" );
        }
#endif
        // Verify consistency, conservation and monotonicity, globally
        if( !mapOptions.fNoCheck )
        {
            if( is_root ) dbgprint.printf( 0, "Verifying map" );
            // A target with overlap pieces but no weights at all is what a cell gets when the
            // coverage around it is incomplete; that is a defect in the map, not a diagnostic,
            // and a parallel run must not write such a map and exit 0. A row that is merely
            // short of one is reported, as TempestRemap's CheckMap does: a masked or regional
            // source legitimately leaves the rows of coastal targets short.
            // A negative count means the map could not be judged complete at all, which the
            // counter has already said why; it is not a reason to reject the map.
            const int nEmptyCoveredRows = this->CountEmptyRowsWithOverlap();
            if( nEmptyCoveredRows > 0 )
            {
                if( is_root )
                    dbgprint.printf( 0, "Map is incomplete: %d covered target rows have no weights\n",
                                     nEmptyCoveredRows );
                return moab::MB_FAILURE;
            }
            const int nInconsistentRows = this->IsConsistent( 1.0e-8 );
            if( nInconsistentRows != 0 && is_root )
                dbgprint.printf( 0, "Map is not consistent: %d target rows do not sum to one\n", nInconsistentRows );
            if( !mapOptions.fNoConservation ) this->IsConservative( 1.0e-8 );

            if( nMonotoneType != 0 )
            {
                this->IsMonotone( 1.0e-12 );
            }
        }
    }
    catch( Exception& e )
    {
        // Through the error handler, not dbgprint: that goes to std::cout, which is buffered and
        // thrown away when the caller aborts MPI, so a failing rank reported nothing at all.
        MB_SET_ERR( moab::MB_FAILURE, "TempestRemap exception in GenerateRemappingWeights: " << e.ToString() );
    }
    catch( std::exception& e )
    {
        MB_SET_ERR( moab::MB_FAILURE, "exception in GenerateRemappingWeights: " << e.what() );
    }
    catch( ... )
    {
        MB_SET_ERR( moab::MB_FAILURE, "unknown exception in GenerateRemappingWeights" );
    }
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

int moab::TempestOnlineMap::CountEmptyRowsWithOverlap()
{
    // -1 on any rank means the question cannot be answered for the whole map; the reduction
    // below carries that verdict to every rank so the caller behaves the same everywhere.
    int unverifiable = 0;
    const int nRows = m_mapRemap.GetRows();
    DataArray1D< int > dataRows;
    DataArray1D< int > dataCols;
    DataArray1D< double > dataEntries;
    m_mapRemap.GetEntries( dataRows, dataCols, dataEntries );
    std::vector< char > hasEntry( nRows > 0 ? nRows : 0, 0 );
    for( unsigned i = 0; i < dataRows.GetRows(); i++ )
        if( dataRows[i] >= 0 && dataRows[i] < nRows ) hasEntry[dataRows[i]] = 1;

    // Target faces with at least one overlap piece whose source is not masked. A ghost
    // target is marked with a negative index and is assembled on its owner.
    const size_t nTgtFaces = m_meshOutput ? m_meshOutput->faces.size() : 0;
    std::vector< char > covered( nTgtFaces, 0 );
    const bool haveOverlap = ( m_meshOverlap && !m_meshOverlap->vecTargetFaceIx.empty() );
    if( haveOverlap && m_meshInputCov )
    {
        const std::vector< int >& srcMask = m_meshInputCov->vecMask;
        for( size_t k = 0; k < m_meshOverlap->vecTargetFaceIx.size(); k++ )
        {
            const int t = m_meshOverlap->vecTargetFaceIx[k];
            if( t < 0 || (size_t)t >= nTgtFaces ) continue;
            if( k < m_meshOverlap->vecSourceFaceIx.size() )
            {
                const int sIx = m_meshOverlap->vecSourceFaceIx[k];
                if( !srcMask.empty() && sIx >= 0 && (size_t)sIx < srcMask.size() && srcMask[sIx] == 0 ) continue;
            }
            covered[t] = 1;
        }
    }
    else if( nTgtFaces )
    {
        // The bilinear and Delaunay kernels work off the coverage and build no overlap mesh, so
        // which source pieces reach a target is unknown. A source that is closed and unmasked
        // covers the sphere, and then every unmasked target must have a row; for any other
        // source a target with no weights may simply lie outside it, which is not a defect, so
        // the map cannot be judged complete here.
        bool srcHasBoundary = true;
        if( m_remapper && MB_SUCCESS != m_remapper->SourceMeshHasBoundary( srcHasBoundary ) ) srcHasBoundary = true;
        const bool srcMasked = ( m_meshInputCov && !m_meshInputCov->vecMask.empty() );
        if( srcHasBoundary || srcMasked )
        {
            if( !rank )
                Announce( "TempestOnlineMap: map completeness is not verifiable without an overlap mesh for a %s",
                          srcHasBoundary ? "source with a boundary" : "masked source" );
            unverifiable = 1;
        }
        else
            std::fill( covered.begin(), covered.end(), (char)1 );
    }
    if( m_meshOutput && !m_meshOutput->vecMask.empty() )
        for( size_t t = 0; t < nTgtFaces && t < m_meshOutput->vecMask.size(); t++ )
            if( m_meshOutput->vecMask[t] == 0 ) covered[t] = 0;

    // row_dtoc_dofmap holds, per target face and local node, the matrix row: a length that is
    // not a whole number of DoFs per face is not that map, and indexing it would be guesswork.
    size_t dofsPerFace = 0;
    if( nTgtFaces )
    {
        if( row_dtoc_dofmap.size() < nTgtFaces || row_dtoc_dofmap.size() % nTgtFaces )
        {
            if( !rank )
                Announce( "TempestOnlineMap: map completeness is not verifiable: %zu target DoF map entries for %zu "
                          "target faces",
                          row_dtoc_dofmap.size(), nTgtFaces );
            unverifiable = 1;
        }
        else
            dofsPerFace = row_dtoc_dofmap.size() / nTgtFaces;
    }
    std::vector< char > reported( nRows > 0 ? nRows : 0, 0 );
    int nEmpty = 0;
    for( size_t t = 0; t < nTgtFaces && dofsPerFace > 0; t++ )
    {
        if( !covered[t] ) continue;
        for( size_t q = 0; q < dofsPerFace; q++ )
        {
            const int row = row_dtoc_dofmap[t * dofsPerFace + q];
            if( row < 0 || row >= nRows || reported[row] ) continue;
            if( !IsRowEmitted( row ) ) continue;  // assembled on another rank
            if( hasEntry[row] ) continue;
            reported[row] = 1;
            nEmpty++;
            if( (size_t)row < row_gdofmap.size() )
                Announce( "TempestOnlineMap row %i (global DoF %i) is covered by the source but has no weights", row,
                          row_gdofmap[row] + 1 );
        }
    }
#ifdef MOAB_HAVE_MPI
    if( m_pcomm && size > 1 )
    {
        int local[2] = { nEmpty, unverifiable }, global[2] = { 0, 0 };
        MPI_Allreduce( local, global, 2, MPI_INT, MPI_SUM, m_pcomm->comm() );
        nEmpty       = global[0];
        unverifiable = global[1];
    }
#endif
    return ( unverifiable ? -1 : nEmpty );
}

///////////////////////////////////////////////////////////////////////////////

void moab::TempestOnlineMap::NormalizeRows()
{
    // TempestRemap's SparseMatrix::NormalizeRows sums each row in local column order, which follows
    // the coverage numbering and so changes with the decomposition; sum in global column order
    // instead. The rows a rank holds are complete here (continuous-GLL rows have been assembled),
    // so every rank holding a row scales it by the same sum. Entries are scaled in place: SetEntries
    // would shrink the matrix to its last non-empty row.
    DataArray1D< int > dataRows, dataCols;
    DataArray1D< double > dataEntries;
    m_mapRemap.GetEntries( dataRows, dataCols, dataEntries );
    const size_t nEntries = dataRows.GetRows();

    std::vector< size_t > order( nEntries );
    for( size_t i = 0; i < nEntries; i++ )
        order[i] = i;
    std::sort( order.begin(), order.end(), [&]( size_t a, size_t b ) {
        if( dataRows[a] != dataRows[b] ) return dataRows[a] < dataRows[b];
        return this->GetColGlobalDoF( dataCols[a] ) < this->GetColGlobalDoF( dataCols[b] );
    } );

    for( size_t begin = 0; begin < nEntries; )
    {
        size_t end = begin;
        double sum = 0.0;
        while( end < nEntries && dataRows[order[end]] == dataRows[order[begin]] )
            sum += dataEntries[order[end++]];
        if( sum != 0.0 )
            for( size_t k = begin; k < end; k++ )
                m_mapRemap( dataRows[order[k]], dataCols[order[k]] ) = dataEntries[order[k]] / sum;
        begin = end;
    }
}

int moab::TempestOnlineMap::IsConsistent( double dTolerance )
{
#ifndef MOAB_HAVE_MPI

    return OfflineMap::IsConsistent( dTolerance );

#else

    // Get map entries
    DataArray1D< int > dataRows;
    DataArray1D< int > dataCols;
    DataArray1D< double > dataEntries;

    // Calculate row sums
    DataArray1D< double > dRowSums;
    m_mapRemap.GetEntries( dataRows, dataCols, dataEntries );
    dRowSums.Allocate( m_mapRemap.GetRows() );

    for( unsigned i = 0; i < dataRows.GetRows(); i++ )
    {
        dRowSums[dataRows[i]] += dataEntries[i];
    }

    // Verify all row sums are equal to 1
    int fConsistent = 0;
    for( unsigned i = 0; i < dRowSums.GetRows(); i++ )
    {
        // A row assembled on another rank is legitimately empty here.
        if( !m_rowOwned.empty() && i < m_rowOwned.size() && !m_rowOwned[i] ) continue;
        if( fabs( dRowSums[i] - 1.0 ) > dTolerance )
        {
            fConsistent++;
            int rowGID = row_gdofmap[i];
            Announce( "TempestOnlineMap is not consistent in row %i (%1.15e)", rowGID, dRowSums[i] );
        }
    }

    int ierr;
    int fConsistentGlobal = 0;
    ierr                  = MPI_Allreduce( &fConsistent, &fConsistentGlobal, 1, MPI_INT, MPI_SUM, m_pcomm->comm() );
    if( ierr != MPI_SUCCESS ) return -1;

    return fConsistentGlobal;
#endif
}

///////////////////////////////////////////////////////////////////////////////

int moab::TempestOnlineMap::IsConservative( double dTolerance )
{
#ifndef MOAB_HAVE_MPI

    return OfflineMap::IsConservative( dTolerance );

#else
    // Column sums of W(row, col) * A_target(row) reduced by GLOBAL DoF id, divided by the source
    // DoF's area at the end. The area comes from any rank that has the column in its coverage
    // (every holder carries the same corrected/assembled value); a rank can also hold columns
    // that are not in its coverage -- they reached it inside an assembled neighbour row -- and
    // supplies no area for those. Reducing by id rather than by local index is what makes both
    // cases the same to the check.
    int ierr;
    const int rootProc = 0;
    DataArray1D< int > dataRows, dataCols;
    DataArray1D< double > dataEntries;
    m_mapRemap.GetEntries( dataRows, dataCols, dataEntries );
    const DataArray1D< double >& dTargetAreas = this->GetTargetAreas();
    const DataArray1D< double >& dSourceAreas = this->GetSourceAreas();

    std::map< int, double > numer;   // colGID -> sum of W * A_target over local rows
    std::map< int, double > area;    // colGID -> source area, where known locally
    for( unsigned i = 0; i < dataEntries.GetRows(); i++ )
    {
        // A row assembled across ranks sits on every sharer of its node; its owner alone
        // contributes it to the column sums.
        if( !m_rowOwned.empty() && (size_t)dataRows[i] < m_rowOwned.size() && !m_rowOwned[dataRows[i]] ) continue;
        const int colGID = this->GetColGlobalDoF( dataCols[i] );
        numer[colGID] += dataEntries[i] * dTargetAreas[dataRows[i]];
        if( dataCols[i] < m_nTotDofs_SrcCov && (unsigned)dataCols[i] < dSourceAreas.GetRows() )
            area[colGID] = dSourceAreas[dataCols[i]];
    }
    std::vector< int > ids;
    std::vector< double > vals;  // 2 per id: numerator, area (-1 if unknown here)
    for( const auto& kv : numer )
    {
        ids.push_back( kv.first );
        vals.push_back( kv.second );
        auto a = area.find( kv.first );
        vals.push_back( a == area.end() ? -1.0 : a->second );
    }
    int nLocal = (int)ids.size();
    std::vector< int > counts( size, 0 ), displs( size + 1, 0 );
    ierr = MPI_Gather( &nLocal, 1, MPI_INT, counts.data(), 1, MPI_INT, rootProc, m_pcomm->comm() );
    if( ierr != MPI_SUCCESS ) return -1;
    std::vector< int > allIds;
    std::vector< double > allVals;
    std::vector< int > vcounts( size, 0 ), vdispls( size + 1, 0 );
    if( rank == rootProc )
    {
        for( int r = 0; r < size; ++r )
        {
            displs[r + 1]  = displs[r] + counts[r];
            vcounts[r]     = 2 * counts[r];
            vdispls[r + 1] = vdispls[r] + vcounts[r];
        }
        allIds.resize( displs[size] );
        allVals.resize( vdispls[size] );
    }
    ierr = MPI_Gatherv( ids.data(), nLocal, MPI_INT, allIds.data(), counts.data(), displs.data(), MPI_INT, rootProc,
                        m_pcomm->comm() );
    if( ierr != MPI_SUCCESS ) return -1;
    ierr = MPI_Gatherv( vals.data(), 2 * nLocal, MPI_DOUBLE, allVals.data(), vcounts.data(), vdispls.data(),
                        MPI_DOUBLE, rootProc, m_pcomm->comm() );
    if( ierr != MPI_SUCCESS ) return -1;

    int fConservative = 0;
    if( rank == rootProc )
    {
        std::map< int, double > gnumer, garea;
        for( size_t k = 0; k < allIds.size(); ++k )
        {
            gnumer[allIds[k]] += allVals[2 * k];
            if( allVals[2 * k + 1] >= 0.0 ) garea[allIds[k]] = allVals[2 * k + 1];
        }
        printf( "Total nnz: %lu, global source DoFs with entries = %lu\n", (unsigned long)dataEntries.GetRows(),
                (unsigned long)gnumer.size() );
        for( const auto& kv : gnumer )
        {
            auto a = garea.find( kv.first );
            if( a == garea.end() )
            {
                fConservative++;
                Announce( "TempestOnlineMap: no rank supplied a source area for column %i", kv.first );
                continue;
            }
            const double colsum = kv.second / a->second;
            if( fabs( colsum - 1.0 ) > dTolerance )
            {
                fConservative++;
                Announce( "TempestOnlineMap is not conservative in column %i (%1.15e)", kv.first, colsum );
            }
        }
    }
    ierr = MPI_Bcast( &fConservative, 1, MPI_INT, rootProc, m_pcomm->comm() );
    if( ierr != MPI_SUCCESS ) return -1;
    return fConservative;
#endif
}

///////////////////////////////////////////////////////////////////////////////

bool moab::TempestOnlineMap::CheckMap( bool fCheckConsistency,
                                       bool fCheckConservation,
                                       bool fCheckMonotonicity,
                                       double dNormalTolerance,
                                       double dStrictTolerance,
                                       double dTotalOverlapArea )
{
#ifndef MOAB_HAVE_MPI
    return OfflineMap::CheckMap( fCheckConsistency, fCheckConservation, fCheckMonotonicity, dNormalTolerance,
                                 dStrictTolerance, dTotalOverlapArea );
#else
    if( !m_pcomm || m_pcomm->size() == 1 )
        return OfflineMap::CheckMap( fCheckConsistency, fCheckConservation, fCheckMonotonicity, dNormalTolerance,
                                     dStrictTolerance, dTotalOverlapArea );

    const int rootProc = 0;
    MPI_Comm comm      = m_pcomm->comm();
    if( is_root ) printf( "------------------------------------------------------------\nAnalyzing map (%d ranks)\n", size );

    bool ok = true;
    if( fCheckConsistency )
    {
        const int n = this->IsConsistent( dNormalTolerance );
        if( is_root ) printf( "..Per-dof consistency  (tol %1.5e).. %s\n", dNormalTolerance, n == 0 ? "PASS" : "FAIL" );
        ok = ok && ( n == 0 );
    }
    if( fCheckConservation )
    {
        const int n = this->IsConservative( dNormalTolerance );
        if( is_root ) printf( "..Per-dof conservation (tol %1.5e).. %s\n", dNormalTolerance, n == 0 ? "PASS" : "FAIL" );
        ok = ok && ( n == 0 );
    }
    if( fCheckMonotonicity )
    {
        const int n = this->IsMonotone( dStrictTolerance );
        if( is_root ) printf( "..Per-dof monotonicity (tol %1.5e).. %s\n", dStrictTolerance, n == 0 ? "PASS" : "FAIL" );
        ok = ok && ( n == 0 );
    }

    // Per-rank contributions over the rows this rank emits (a replicated row counted once).
    DataArray1D< int > dataRows, dataCols;
    DataArray1D< double > dataEntries;
    m_mapRemap.GetEntries( dataRows, dataCols, dataEntries );
    const DataArray1D< double >& dTargetAreas = this->GetTargetAreas();
    const DataArray1D< double >& dSourceAreas = this->GetSourceAreas();

    const double inf = std::numeric_limits< double >::infinity();
    // sums: nnz, owned rows, target area ; mins/maxs: weight, row sum, target area, row gid, col gid
    double lsum[3] = { 0.0, 0.0, 0.0 };
    double lmin[5] = { inf, inf, inf, inf, inf };
    double lmax[5] = { -inf, -inf, -inf, -inf, -inf };
    std::vector< double > rowSum( m_mapRemap.GetRows(), 0.0 );
    std::vector< char > rowHasEntry( m_mapRemap.GetRows(), 0 );
    std::map< int, double > colW, colWA, colArea;  // by global column id
    for( unsigned i = 0; i < dataEntries.GetRows(); i++ )
    {
        const int r = dataRows[i];
        if( !this->IsRowEmitted( r ) ) continue;
        const double w = dataEntries[i];
        lsum[0] += 1.0;
        lmin[0] = std::min( lmin[0], w );
        lmax[0] = std::max( lmax[0], w );
        rowSum[r] += w;
        rowHasEntry[r] = 1;
        const int colGID = this->GetColGlobalDoF( dataCols[i] );
        colW[colGID] += w;
        colWA[colGID] += w * dTargetAreas[r];
        if( dataCols[i] < m_nTotDofs_SrcCov && (unsigned)dataCols[i] < dSourceAreas.GetRows() )
            colArea[colGID] = dSourceAreas[dataCols[i]];
        lmin[4] = std::min( lmin[4], (double)colGID );
        lmax[4] = std::max( lmax[4], (double)colGID );
    }
    for( size_t r = 0; r < rowSum.size(); ++r )
    {
        if( !this->IsRowEmitted( (int)r ) ) continue;
        lsum[1] += 1.0;
        if( r < dTargetAreas.GetRows() )
        {
            lsum[2] += dTargetAreas[r];
            lmin[2] = std::min( lmin[2], dTargetAreas[r] );
            lmax[2] = std::max( lmax[2], dTargetAreas[r] );
        }
        if( rowHasEntry[r] )
        {
            lmin[1] = std::min( lmin[1], rowSum[r] );
            lmax[1] = std::max( lmax[1], rowSum[r] );
        }
        const double rg = (double)this->GetRowGlobalDoF( (int)r );
        lmin[3]         = std::min( lmin[3], rg );
        lmax[3]         = std::max( lmax[3], rg );
    }
    double gsum[3], gmin[5], gmax[5];
    MPI_Reduce( lsum, gsum, 3, MPI_DOUBLE, MPI_SUM, rootProc, comm );
    MPI_Reduce( lmin, gmin, 5, MPI_DOUBLE, MPI_MIN, rootProc, comm );
    MPI_Reduce( lmax, gmax, 5, MPI_DOUBLE, MPI_MAX, rootProc, comm );

    // Column statistics are reduced by global source DoF id: a coverage column lives on several
    // ranks and must be counted once.
    std::vector< int > ids;
    std::vector< double > vals;  // 3 per id: sum W, sum W*A_target, area (-1 if not held here)
    for( const auto& kv : colW )
    {
        ids.push_back( kv.first );
        vals.push_back( kv.second );
        vals.push_back( colWA[kv.first] );
        auto a = colArea.find( kv.first );
        vals.push_back( a == colArea.end() ? -1.0 : a->second );
    }
    int nLocal = (int)ids.size();
    std::vector< int > counts( size, 0 ), displs( size + 1, 0 ), vcounts( size, 0 ), vdispls( size + 1, 0 );
    MPI_Gather( &nLocal, 1, MPI_INT, counts.data(), 1, MPI_INT, rootProc, comm );
    std::vector< int > allIds;
    std::vector< double > allVals;
    if( is_root )
    {
        for( int r = 0; r < size; ++r )
        {
            displs[r + 1]  = displs[r] + counts[r];
            vcounts[r]     = 3 * counts[r];
            vdispls[r + 1] = vdispls[r] + vcounts[r];
        }
        allIds.resize( displs[size] );
        allVals.resize( vdispls[size] );
    }
    MPI_Gatherv( ids.data(), nLocal, MPI_INT, allIds.data(), counts.data(), displs.data(), MPI_INT, rootProc, comm );
    MPI_Gatherv( vals.data(), 3 * nLocal, MPI_DOUBLE, allVals.data(), vcounts.data(), vdispls.data(), MPI_DOUBLE,
                 rootProc, comm );

    if( is_root )
    {
        std::map< int, double > gW, gWA, gA;
        for( size_t k = 0; k < allIds.size(); ++k )
        {
            gW[allIds[k]] += allVals[3 * k];
            gWA[allIds[k]] += allVals[3 * k + 1];
            if( allVals[3 * k + 2] >= 0.0 ) gA[allIds[k]] = allVals[3 * k + 2];
        }
        double srcArea = 0.0, srcAreaMin = inf, srcAreaMax = -inf;
        double fracAMin = inf, fracAMax = -inf, colWMin = inf, colWMax = -inf;
        size_t nNoArea = 0;
        for( const auto& kv : gW )
        {
            colWMin = std::min( colWMin, kv.second );
            colWMax = std::max( colWMax, kv.second );
            auto a  = gA.find( kv.first );
            if( a == gA.end() )
            {
                nNoArea++;
                continue;
            }
            srcArea += a->second;
            srcAreaMin      = std::min( srcAreaMin, a->second );
            srcAreaMax      = std::max( srcAreaMax, a->second );
            const double fa = gWA[kv.first] / a->second;
            fracAMin        = std::min( fracAMin, fa );
            fracAMax        = std::max( fracAMax, fa );
        }
        const double fourpi = 4.0 * M_PI;
        printf( "..\n" );
        printf( "..  Total nonzero entries: %.0f\n", gsum[0] );
        printf( "..   Column index min/max: %.0f / %.0f (%lu source dofs with entries)\n", gmin[4] + 1, gmax[4] + 1,
                (unsigned long)gW.size() );
        printf( "..      Row index min/max: %.0f / %.0f (%.0f target dofs)\n", gmin[3] + 1, gmax[3] + 1, gsum[1] );
        printf( "..      Source area / 4pi: %1.15e\n", srcArea / fourpi );
        printf( "..    Source area min/max: %1.15e / %1.15e\n", srcAreaMin, srcAreaMax );
        printf( "..      Target area / 4pi: %1.15e\n", gsum[2] / fourpi );
        printf( "..    Target area min/max: %1.15e / %1.15e\n", gmin[2], gmax[2] );
        printf( "..    Source frac min/max: %1.15e / %1.15e\n", fracAMin, fracAMax );
        printf( "..    Target frac min/max: %1.15e / %1.15e\n", gmin[1], gmax[1] );
        printf( "..    Map weights min/max: %1.15e / %1.15e\n", gmin[0], gmax[0] );
        printf( "..       Row sums min/max: %1.15e / %1.15e\n", gmin[1], gmax[1] );
        printf( "..   Consist. err min/max: %1.15e / %1.15e\n", gmin[1] - 1.0, gmax[1] - 1.0 );
        printf( "..    Col wt.sums min/max: %1.15e / %1.15e\n", colWMin, colWMax );
        printf( "..   Conserv. err min/max: %1.15e / %1.15e\n", fracAMin - 1.0, fracAMax - 1.0 );
        if( nNoArea ) printf( "..NOTE: %lu source dofs with entries have no area on any rank\n", (unsigned long)nNoArea );
        if( fabs( srcArea - fourpi ) > 1.0e-12 ) printf( "..NOTE: Source weights do not agree with sphere area (tol 1.00000e-12)\n" );
        if( fabs( gsum[2] - fourpi ) > 1.0e-12 ) printf( "..NOTE: Target weights do not agree with sphere area (tol 1.00000e-12)\n" );
        printf( "------------------------------------------------------------\n" );
        fflush( stdout );
    }
    int okInt = ok ? 1 : 0;
    MPI_Bcast( &okInt, 1, MPI_INT, rootProc, comm );
    return okInt != 0;
#endif
}

///////////////////////////////////////////////////////////////////////////////

int moab::TempestOnlineMap::IsMonotone( double dTolerance )
{
#ifndef MOAB_HAVE_MPI

    return OfflineMap::IsMonotone( dTolerance );

#else

    // Get map entries
    DataArray1D< int > dataRows;
    DataArray1D< int > dataCols;
    DataArray1D< double > dataEntries;

    m_mapRemap.GetEntries( dataRows, dataCols, dataEntries );

    // Verify all entries are in the range [0,1]
    int fMonotone = 0;
    for( unsigned i = 0; i < dataRows.GetRows(); i++ )
    {
        if( ( dataEntries[i] < -dTolerance ) || ( dataEntries[i] > 1.0 + dTolerance ) )
        {
            fMonotone++;

            Announce( "TempestOnlineMap is not monotone in entry (%i): %1.15e", i, dataEntries[i] );
        }
    }

    int ierr;
    int fMonotoneGlobal = 0;
    ierr                = MPI_Allreduce( &fMonotone, &fMonotoneGlobal, 1, MPI_INT, MPI_SUM, m_pcomm->comm() );
    if( ierr != MPI_SUCCESS ) return -1;

    return fMonotoneGlobal;
#endif
}

///////////////////////////////////////////////////////////////////////////////

void moab::TempestOnlineMap::ComputeAdjacencyRelations( std::vector< std::unordered_set< int > >& vecAdjFaces,
                                                        int nrings,
                                                        Remapper::IntersectionContext ctx,
                                                        bool useMOABAdjacencies,
                                                        Mesh* trMesh )
{
    assert( nrings > 0 );
    assert( useMOABAdjacencies || trMesh != nullptr );

    // Face indices are TempestRemap face indices (GLOBAL_ID order), so entities are addressed
    // through the ordered handle list of the context rather than the MOAB range.
    const std::vector< EntityHandle >& entities = m_remapper->GetMeshEntitiesOrdered( ctx );
    const size_t nrows = vecAdjFaces.size();
    moab::MeshTopoUtil mtu( m_interface );
    for( size_t index = 0; index < nrows; index++ )
    {
        vecAdjFaces[index].insert( index );  // add self target face first
        {
            // Compute the adjacent faces to the target face
            if( useMOABAdjacencies )
            {
                moab::Range ents;
                // ents.insert( entities.index( entities[index] ) );
                ents.insert( entities[index] );
                moab::Range adjEnts;
                moab::ErrorCode rval = mtu.get_bridge_adjacencies( ents, 0, 2, adjEnts, nrings );MB_CHK_SET_ERR_CONT( rval, "Failed to get adjacent faces" );
                for( moab::Range::iterator it = adjEnts.begin(); it != adjEnts.end(); ++it )
                {
                    // int adjIndex = m_interface->id_from_handle(*it)-1;
                    int adjIndex = m_remapper->GetMeshEntityIndex( ctx, *it );
                    if( adjIndex >= 0 ) vecAdjFaces[index].insert( adjIndex );
                }
            }
            else
            {
                ///  Vector storing adjacent Faces.
                typedef std::pair< int, int > FaceDistancePair;
                typedef std::vector< FaceDistancePair > AdjacentFaceVector;
                AdjacentFaceVector adjFaces;
                Face& face = trMesh->faces[index];
                GetAdjacentFaceVectorByEdge( *trMesh, index, nrings * face.edges.size(), adjFaces );

                // Add the adjacent faces to the target face list
                for( auto adjFace : adjFaces )
                    if( adjFace.first >= 0 )
                        vecAdjFaces[index].insert( adjFace.first );  // map target face to source face
            }
        }
    }
}

// A rank can reach an apply with nothing in a context, and the two cases mean very different
// things.
//
// An empty COVERING SOURCE list is legitimate when this rank's target rows need no source values
// at all. That happens with masked maps: in an ocean->atmosphere map roughly a third of the
// atmosphere cells have no source column anywhere in the map, so a spatially contiguous partition
// that lands entirely over a continent covers no source cells. Such a rank has an empty local
// weight matrix and its target cells correctly keep the default projection value.
//
// An empty TARGET list means the decomposition handed this rank no rows, which a partitioner
// should not do for a nonempty mesh.
//
// Either way, what must never happen is an empty list paired with a nonempty local weight matrix:
// that says we are about to project from source values we never read, which would silently emit
// zeros instead of crashing. Fail loudly there. The benign case is reported once per rank per map,
// but only under VVERBOSE: it is normal on a masked map, so a healthy run must stay quiet.
moab::ErrorCode moab::TempestOnlineMap::CheckEmptyApplyContext( size_t nCovSrcEnts,
                                                                size_t nTgtEnts,
                                                                const char* caller )
{
    if( nCovSrcEnts && nTgtEnts ) return moab::MB_SUCCESS;

    const long nnz = (long)m_weightMatrix.nonZeros();

    if( nnz > 0 )
        MB_SET_ERR( moab::MB_FAILURE,
                    caller << ": rank " << rank << " holds " << nnz << " local weight-matrix entries but owns "
                           << nCovSrcEnts << " covering source elements and " << nTgtEnts
                           << " target elements. The weight matrix needs source values this rank never received, "
                              "so the coverage mesh or its communication graph is wrong." );

#ifdef VVERBOSE
    // Wanted from every task when something looks wrong, and far too much for a run that is simply
    // working: a masked map reaches this on every all-land rank of a healthy job. Enable VVERBOSE
    // at the top of this file to see it.
    if( !m_warnedEmptyApply )
    {
        m_warnedEmptyApply = true;
        // Print the local matrix shape alongside the counts: an all-land partition of a masked
        // map shows up as "<n> target x 0 source, 0 entries", i.e. the map itself emits no row
        // for any cell this rank owns, which is the evidence that receiving nothing is correct.
        std::cerr << "[MOAB] " << caller << ": rank " << rank << " owns " << nTgtEnts << " target and "
                  << nCovSrcEnts << " covering source elements; local weight matrix is " << m_weightMatrix.rows()
                  << "x" << m_weightMatrix.cols() << " with " << nnz
                  << " entries, so this map projects nothing onto this rank." << std::endl;
    }
#else
    // m_warnedEmptyApply is declared unconditionally: it cannot be guarded by a macro defined in
    // this translation unit without giving the class two different layouts. Keep it referenced so
    // a default build does not warn about an unused field.
    ( void )m_warnedEmptyApply;
#endif

    return moab::MB_SUCCESS;
}

namespace
{
// Threading of the tag-value reorder copies: on when built with OpenMP and at least
// MOAB_TAGIO_OMP_MIN values (default 20000) move. Each value is copied once to its own slot.
inline bool tagioUseThreads( size_t work )
{
#ifdef _OPENMP
    static const size_t minWork = []() {
        const char* env = std::getenv( "MOAB_TAGIO_OMP_MIN" );
        return env ? (size_t)std::atol( env ) : (size_t)20000;
    }();
    return work >= minWork;
#else
    (void)work;
    return false;
#endif
}

// The storage of a dense tag of len doubles per entity over the Range, as contiguous chunks
// (first Range position, pointer). False, with nothing changed, when the tag is not dense, not
// double, of another length, or (allocate == false) not allocated over the whole Range: the caller
// then takes the tag_get_data / tag_set_data path, whose behaviour is unchanged.
bool denseTagChunks( moab::Interface* mb,
                     moab::Tag tag,
                     const moab::Range& range,
                     size_t len,
                     bool allocate,
                     std::vector< std::pair< size_t, double* > >& chunks )
{
    moab::DataType dt;
    moab::TagType tt;
    int tlen = 0;
    if( mb->tag_get_data_type( tag, dt ) != moab::MB_SUCCESS || dt != moab::MB_TYPE_DOUBLE ) return false;
    if( mb->tag_get_type( tag, tt ) != moab::MB_SUCCESS || tt != moab::MB_TAG_DENSE ) return false;
    if( mb->tag_get_length( tag, tlen ) != moab::MB_SUCCESS || (size_t)tlen != len ) return false;
    chunks.clear();
    size_t start = 0;
    for( moab::Range::const_iterator it = range.begin(); it != range.end(); )
    {
        int count = 0;
        void* ptr = nullptr;
        if( mb->tag_iterate( tag, it, range.end(), count, ptr, allocate ) != moab::MB_SUCCESS || !ptr || count <= 0 )
            return false;
        chunks.emplace_back( start, static_cast< double* >( ptr ) );
        start += (size_t)count;
        it += (moab::EntityID)count;
    }
    return start == range.size();
}

// Visits every Range position p in [0, n) with a pointer to its len values in the tag storage,
// walking the chunks in storage order (no search per position). With OpenMP and thr, each thread
// takes one contiguous span of positions; every position is visited exactly once.
template < typename F >
void forEachStored( const std::vector< std::pair< size_t, double* > >& chunks, size_t n, size_t len, bool thr, F f )
{
    (void)thr;
#ifdef _OPENMP
#pragma omp parallel if( thr )
#endif
    {
        size_t nt = 1, t = 0;
#ifdef _OPENMP
        nt = (size_t)omp_get_num_threads();
        t  = (size_t)omp_get_thread_num();
#endif
        const size_t p0 = n * t / nt, p1 = n * ( t + 1 ) / nt;
        size_t c        = 0;
        while( c + 1 < chunks.size() && chunks[c + 1].first <= p0 )
            ++c;
        for( size_t p = p0; p < p1; ++p )
        {
            while( c + 1 < chunks.size() && chunks[c + 1].first <= p )
                ++c;
            f( p, chunks[c].second + ( p - chunks[c].first ) * len );
        }
    }
}
}  // namespace

moab::ErrorCode moab::TempestOnlineMap::ApplyEntities::get( moab::Interface* mb,
                                                            moab::Tag tag,
                                                            double* values,
                                                            size_t perEntity ) const
{
    namespace at = moab::apply_timers;
    if( !nEntities ) return moab::MB_SUCCESS;
    at::PhaseClock dclk;
    dclk.next( at::D_TAG_MOAB );
    if( vertices ) return mb->tag_get_data( tag, *vertices, values );
    if( !rangePos ) return mb->tag_get_data( tag, cells->data(), nEntities, values );
    const size_t len = perEntity ? perEntity : nValues / nEntities;  // values per cell
    const int* pos   = rangePos->data();
    const bool thr   = tagioUseThreads( nEntities * len );
    (void)thr;
    std::vector< std::pair< size_t, double* > > chunks;
    if( denseTagChunks( mb, tag, *cellRange, len, false, chunks ) )
    {
        // in place: read the tag storage directly, cell i from Range position pos[i]
        dclk.next( at::D_TAG_REORDER );
        const int* inv = rangeInv->data();
        forEachStored( chunks, nEntities, len, thr, [=]( size_t p, const double* sp ) {
            double* v = values + (size_t)inv[p] * len;
            for( size_t k = 0; k < len; ++k )
                v[k] = sp[k];
        } );
        return moab::MB_SUCCESS;
    }
    scratch->resize( nEntities * len );
    moab::ErrorCode rval = mb->tag_get_data( tag, *cellRange, scratch->data() );
    if( moab::MB_SUCCESS != rval ) return rval;
    dclk.next( at::D_TAG_REORDER );
    const double* src = scratch->data();
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( thr )
#endif
    for( size_t i = 0; i < nEntities; ++i )
        for( size_t k = 0; k < len; ++k )
            values[i * len + k] = src[(size_t)pos[i] * len + k];
    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ApplyEntities::set( moab::Interface* mb,
                                                            moab::Tag tag,
                                                            const double* values,
                                                            size_t perEntity ) const
{
    namespace at = moab::apply_timers;
    if( !nEntities ) return moab::MB_SUCCESS;
    at::PhaseClock dclk;
    dclk.next( at::D_TAG_MOAB );
    if( vertices ) return mb->tag_set_data( tag, *vertices, values );
    if( !rangePos ) return mb->tag_set_data( tag, cells->data(), nEntities, values );
    const size_t len = perEntity ? perEntity : nValues / nEntities;
    const int* pos   = rangePos->data();
    const bool thr   = tagioUseThreads( nEntities * len );
    (void)thr;
    std::vector< std::pair< size_t, double* > > chunks;
    // every cell of the Range is written below (pos is a bijection), so allocating the storage
    // first (as tag_set_data would) leaves no default value behind
    if( denseTagChunks( mb, tag, *cellRange, len, true, chunks ) )
    {
        dclk.next( at::D_TAG_REORDER );
        const int* inv = rangeInv->data();
        forEachStored( chunks, nEntities, len, thr, [=]( size_t p, double* dp ) {
            const double* v = values + (size_t)inv[p] * len;
            for( size_t k = 0; k < len; ++k )
                dp[k] = v[k];
        } );
        return moab::MB_SUCCESS;
    }
    dclk.next( at::D_TAG_REORDER );
    scratch->resize( nEntities * len );
    double* dst = scratch->data();
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( thr )
#endif
    for( size_t i = 0; i < nEntities; ++i )
        for( size_t k = 0; k < len; ++k )
            dst[(size_t)pos[i] * len + k] = values[i * len + k];
    dclk.next( at::D_TAG_MOAB );
    return mb->tag_set_data( tag, *cellRange, dst );
}

moab::TempestOnlineMap::ApplyEntities moab::TempestOnlineMap::GetApplyEntities(
    moab::Remapper::IntersectionContext ctx ) const
{
    // Same rule for both sides and for the per-field and batched applies, so both read and write
    // the same entities in the same order: vertices for a point cloud, else ordered cells with
    // np*np values each.
    const bool source         = ( ctx == moab::Remapper::CoveringMesh );
    const bool pointCloud     = source ? m_remapper->point_cloud_source : m_remapper->point_cloud_target;
    const moab::TempestRemapper* remapper = m_remapper;
    ApplyEntities e;
    if( pointCloud )
    {
        e.vertices  = &remapper->GetMeshVertices( ctx );
        e.nEntities = e.vertices->size();
        e.nValues   = e.nEntities;
    }
    else
    {
        const int np = source ? m_nDofsPEl_Src : m_nDofsPEl_Dest;
        e.cells      = &remapper->GetMeshEntitiesOrdered( ctx );
        e.nEntities  = e.cells->size();
        e.nValues    = e.nEntities * static_cast< size_t >( np ) * static_cast< size_t >( np );

        // Tag I/O through the cell Range when it holds exactly the ordered cells: a Range access
        // copies contiguous runs, a handle array looks every handle up. The positions are checked
        // against both lists on every call (O(n), no lookups) and rebuilt if either list changed;
        // without a one-to-one match the per-handle path is used.
        const std::vector< moab::EntityHandle >& cells = *e.cells;
        const moab::Range& range                       = remapper->GetMeshEntities( ctx );
        RangeOrder& ro                                 = m_rangeOrder[source ? 0 : 1];
        const size_t n                                 = cells.size();
        bool valid = ro.usable && ro.pos.size() == n && ro.rangeHandles.size() == n && range.size() == n;
        if( valid )
        {
            size_t j = 0;
            for( auto it = range.begin(); valid && it != range.end(); ++it, ++j )
                valid = ( *it == ro.rangeHandles[j] );
            for( size_t i = 0; valid && i < n; ++i )
                valid = ( ro.rangeHandles[ro.pos[i]] == cells[i] );
        }
        if( !valid )
        {
            ro.rangeHandles.assign( range.begin(), range.end() );
            ro.pos.assign( n, -1 );
            ro.usable = ( ro.rangeHandles.size() == n );
            std::vector< char > taken( n, 0 );
            for( size_t i = 0; ro.usable && i < n; ++i )
            {
                auto it = std::lower_bound( ro.rangeHandles.begin(), ro.rangeHandles.end(), cells[i] );
                const size_t k = it - ro.rangeHandles.begin();
                if( it == ro.rangeHandles.end() || *it != cells[i] || taken[k] )
                    ro.usable = false;
                else
                {
                    taken[k]  = 1;
                    ro.pos[i] = (int)k;
                }
            }
            if( ro.usable )
            {
                ro.inv.assign( n, -1 );
                for( size_t i = 0; i < n; ++i )
                    ro.inv[ro.pos[i]] = (int)i;
            }
        }
        if( ro.usable && n > 0 )
        {
            e.cellRange = &range;
            e.rangePos  = &ro.pos;
            e.rangeInv  = &ro.inv;
            e.scratch   = &m_tagScratch[source ? 0 : 1];
        }
    }
    return e;
}

moab::ErrorCode moab::TempestOnlineMap::ApplyWeights( moab::Tag srcSolutionTag,
                                                      moab::Tag tgtSolutionTag,
                                                      bool transpose,
                                                      CAASType caasType,
                                                      double default_projection )
{
    // Views of the remapper's own entity lists, nothing copied. No early return when this rank
    // has no targets: the CAAS iterations below are collective.
    const ApplyEntities sents = GetApplyEntities( moab::Remapper::CoveringMesh );
    const ApplyEntities tents = GetApplyEntities( moab::Remapper::TargetMesh );
    std::vector< double > solSTagVals( sents.nValues, default_projection );
    std::vector< double > solTTagVals( tents.nValues, default_projection );

    MB_CHK_ERR( CheckEmptyApplyContext( sents.nEntities, tents.nEntities, "ApplyWeights" ) );

    // The tag data is np*np*n_el_src
    MB_CHK_SET_ERR( sents.get( m_interface, srcSolutionTag, solSTagVals.data() ), "Getting local tag data failed" );

    // Compute the application of weights on the suorce solution data and store it in the
    // destination solution vector data Optionally, can also perform the transpose application of
    // the weight matrix. Set the 3rd argument to true if this is needed
    MB_CHK_SET_ERR( this->ApplyWeights( solSTagVals, solTTagVals, transpose ),
                    "Applying remap operator onto source vector data failed" );

    // The tag data is np*np*n_el_dest
    MB_CHK_SET_ERR( tents.set( m_interface, tgtSolutionTag, solTTagVals.data() ), "Setting target tag data failed" );

    if( caasType != CAAS_NONE )
    {
        std::string tgtSolutionTagName;
        MB_CHK_SET_ERR( m_interface->tag_get_name( tgtSolutionTag, tgtSolutionTagName ), "Getting tag name failed" );

        // Perform CAAS iterations iteratively until convergence
        constexpr int nmax_caas_iterations = 10;
        double mismatch                    = 1.0;
        int caasIteration                  = 0;
        double initialMismatch             = 0.0;
        while( ( fabs( mismatch / initialMismatch ) > 1e-15 && fabs( mismatch ) > 1e-15 ) &&
               caasIteration++ < nmax_caas_iterations )  // iterate until convergence or a maximum of 5 iterations
        {
            double dMassDiffPostGlobal;
            std::pair< double, double > mDefect =
                this->ApplyBoundsLimiting( solSTagVals, solTTagVals, caasType, caasIteration, mismatch );
#ifdef MOAB_HAVE_MPI
            double dMassDiffPost = mDefect.second;
            MPI_Allreduce( &dMassDiffPost, &dMassDiffPostGlobal, 1, MPI_DOUBLE, MPI_SUM, m_pcomm->comm() );
#else
            dMassDiffPostGlobal = mDefect.second;
#endif
            if( caasIteration == 1 ) initialMismatch = mDefect.first;
            if( m_remapper->verbose && is_root )
            {
                printf( "Field {%s} -> CAAS iteration: %d, mass defect: %3.4e, post-CAAS: %3.4e\n",
                        tgtSolutionTagName.c_str(), caasIteration, mDefect.first, dMassDiffPostGlobal );
            }
            mismatch = dMassDiffPostGlobal;

            // The tag data is np*np*n_el_dest
            MB_CHK_SET_ERR( tents.set( m_interface, tgtSolutionTag, solTTagVals.data() ),
                            "Setting local tag data failed" );
        }
    }

    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ApplyWeightsWithDualMap( moab::Tag srcSolutionTag,
                                                                  moab::Tag tgtSolutionTag,
                                                                  TempestOnlineMap* loWeightMap,
                                                                  CAASType caasType )
{
    return ApplyWeightsWithDualMap( std::vector< moab::Tag >( 1, srcSolutionTag ),
                                    std::vector< moab::Tag >( 1, tgtSolutionTag ), loWeightMap, caasType );
}

namespace
{
// OpenMP threading of the dual-map CAAS loops: on when built with OpenMP and the loop touches at
// least MOAB_CAAS_OMP_MIN values (default 20000). Every threaded loop splits work whose pieces are
// independent (rows of the bounds, or whole fields) and keeps each piece's own operation order,
// so the results do not depend on the thread count.
inline bool caasUseThreads( size_t work )
{
#ifdef _OPENMP
    static const size_t minWork = []() {
        const char* env = std::getenv( "MOAB_CAAS_OMP_MIN" );
        return env ? (size_t)std::atol( env ) : (size_t)20000;
    }();
    return work >= minWork;
#else
    (void)work;
    return false;
#endif
}
}  // namespace

// All fields of one call together. Every field goes through exactly the arithmetic of the former
// one-field routine, expression for expression; what changed is only what is shared between them:
//   - work that does not depend on the field (source norm8wt, the stencil's valid source indices,
//     the mapped norm8wt, target areas, row ownership) is done once per call;
//   - the reductions are made once per call for all fields: the stencil error flag (one
//     MPI_Allreduce), the global bounds g_lo / g_hi of every field (one MPI_Allreduce: min of
//     {g_lo, -g_hi}, negation is exact), and the five mass sums of every field (one
//     IntegerReprosum batch, equivalent to separate sums by its contract). 100 collectives for 20
//     fields became 4, with bit-for-bit the same results.
moab::ErrorCode moab::TempestOnlineMap::ApplyWeightsWithDualMap( const std::vector< moab::Tag >& srcSolutionTags,
                                                                  const std::vector< moab::Tag >& tgtSolutionTags,
                                                                  TempestOnlineMap* loWeightMap,
                                                                  CAASType caasType )
{
    const size_t nf = srcSolutionTags.size();
    if( tgtSolutionTags.size() != nf )
        MB_CHK_SET_ERR( moab::MB_FAILURE, "Source and target tag lists must have the same length" );
    if( nf == 0 ) return moab::MB_SUCCESS;

    // The same entities, in the same order, as ApplyWeights(Tag, Tag): views of the remapper's lists
    // (no copies), with tag I/O through the cell Range where possible (see GetApplyEntities)
    const ApplyEntities sents = GetApplyEntities( moab::Remapper::CoveringMesh );
    const ApplyEntities tents = GetApplyEntities( moab::Remapper::TargetMesh );

    MB_CHK_ERR( CheckEmptyApplyContext( sents.nEntities, tents.nEntities, "ApplyWeightsWithDualMap" ) );

    // Opt-in sub-phase timing (MOAB_APPLY_TIMERS); each next() closes the running phase
    namespace at = moab::apply_timers;
    at::PhaseClock clock;
    at::PhaseClock dclk;  // limiter details (MOAB_APPLY_TIMERS), runs only inside those sections

    const size_t nTargetDofs = tents.nValues;
    const size_t nSourceDofs = sents.nValues;
    // Work arrays persist in the map (m_caas). sizeBlock gives nf vectors of n entries without
    // touching surviving contents; arrays that are read before being fully written are filled
    // explicitly below, with the same initial values a fresh allocation had.
    CaasWorkspace& W     = m_caas;
    // fill with a constant (threaded like the loops below; same values whatever the split)
    const auto fillPar = []( std::vector< double >& v, double x ) {
        double* d     = v.data();
        const long n  = (long)v.size();
        const bool th = caasUseThreads( v.size() );
        (void)th;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( th )
#endif
        for( long k = 0; k < n; ++k )
            d[k] = x;
    };
    const auto sizeBlock = []( std::vector< std::vector< double > >& b, size_t count, size_t n ) {
        b.resize( count );
        for( auto& v : b )
            v.resize( n );
    };
    dclk.next( at::D_LIM_SETUP );
    std::vector< std::vector< double > >& solS = W.solS;  // every entry written by the tag read
    std::vector< std::vector< double > >& solT = W.solT;  // rows without a matrix row stay 0.0
    sizeBlock( solS, nf, nSourceDofs );
    sizeBlock( solT, nf, nTargetDofs );
    for( auto& v : solT )
        fillPar( v, 0.0 );
    dclk.stop();

    // High-order projection of every field (no CAAS: bounds come from the low-order map). Several
    // fields go through one sparse-matrix times dense-block product, bit-for-bit the per-field SpMV;
    // MOAB_CAAS_SPMM=0 applies them one at a time instead (A/B switch, read per call).
    const char* spmmEnv = std::getenv( "MOAB_CAAS_SPMM" );
    const bool useSpmm  = nf > 1 && !( spmmEnv && std::string( spmmEnv ) == "0" );
    clock.next( at::CAAS_TAG_IO );
    for( size_t f = 0; f < nf; ++f )
        MB_CHK_SET_ERR( sents.get( m_interface, srcSolutionTags[f], solS[f].data() ),
                        "Getting source tag data failed" );
    clock.next( at::CAAS_HI_SPMV );
    if( useSpmm )
        MB_CHK_SET_ERR( this->ApplyWeightsBatched( solS, solT ), "High-order projection failed" );
    else
        for( size_t f = 0; f < nf; ++f )
            MB_CHK_SET_ERR( this->ApplyWeights( solS[f], solT[f], false ), "High-order projection failed" );

    // Without CAAS the high-order projection is the answer
    if( caasType == CAAS_NONE || loWeightMap == nullptr )
    {
        clock.next( at::CAAS_TAG_IO );
        for( size_t f = 0; f < nf; ++f )
            MB_CHK_SET_ERR( tents.set( m_interface, tgtSolutionTags[f], solT[f].data() ),
                            "Setting target tag data failed" );
        return moab::MB_SUCCESS;
    }
    clock.next( at::CAAS_LIMITER );

    // =====================================================================
    // Dual-map CAAS (Clip-And-Assured-Sum) — bit-for-bit port of MCT's
    // seq_nlmap_avNormArr (driver-mct/main/seq_nlmap_mod.F90).
    //
    // PURPOSE
    //   Conservative, bounds-preserving remap of a source field x onto a
    //   target mesh using TWO weight matrices: a high-order
    //   non-monotone map (A, = `this`) and a low-order monotone &
    //   conservative map (Am, = `loWeightMap`). The high-order map gives
    //   accuracy; the low-order map gives the conservation reference and
    //   the bounds-preservation safety net. This routine wires them
    //   together using the Clip-And-Assured-Sum scheme of
    //     Bradley, Bosler & Guba, "Conservation with bounded variation
    //     and limiters in semi-Lagrangian transport schemes",
    //     SIAM J. Sci. Comput. 41(5), 2019, doi:10.1137/18M1165414.
    //
    // NOTATION (matching the reference)
    //   x          source field values on the coverage mesh (solSTagVals)
    //   A          high-order map  (this->m_weightMatrix)
    //   Am         low-order map   (loWeightMap)
    //   y_hi       = A  * x        high-order projection (in solTTagVals)
    //   y_lo       = Am * x        low-order projection (mass reference)
    //   [lo, hi]   per-row source-value bounds taken over A's stencil
    //   gmins/gmaxs unscaled global min/max of the per-row [lo, hi] —
    //              used as a final safety clip
    //   norm8wt    fractional-coverage weight (one scalar per source cell)
    //              propagated by the E3SM driver as a side-channel tag;
    //              when present, all bounds & redistribution arithmetic is
    //              rescaled to match MCT's lnorm=.true. branch exactly
    //
    // ALGORITHM (one pass, FP-order-preserved vs MCT)
    //   1) y_hi  = A * x                            (done above, in solTTagVals)
    //   2) y_lo  = Am * x                                            [Step 2]
    //   2b) Pull source norm8wt side-channel tag if present          [Step 2b]
    //   3) Per-row bounds [lo, hi] over A's stencil columns          [Step 3]
    //      Divide source value by srcNorm8wt before tracking
    //      min/max so bounds are over RECOVERED x, not (frac*x).
    //   4) y_lo == 0 mask: where the low-order projection is zero,
    //      force y_hi = lo = hi = 0 to drop the cell.               [Step 4]
    //   4b) Snapshot UNSCALED global extrema gmins/gmaxs from the
    //       masked, but not-yet-norm-scaled, per-row [lo, hi].      [Step 4b]
    //   4c) mappedNorm8wt = Am * srcNorm8wt (or Am * 1 if absent).  [Step 4c]
    //   4d) Scale per-row bounds: lo *= mappedNorm8wt, hi *= ...    [Step 4d]
    //   5) Per-cell CAAS quantities (clipping defect, room to lower/raise) [Step 5]
    //   6) Reproducible global reductions of the per-cell quantities [Step 7]
    //   7) dM_total = dM_clip + (M_low - M_hi_unclipped)             [Step 8]
    //   8) Redistribute the deficit across cells with room.          [Step 9]
    //   9) Final hard clip to gmins/gmaxs (skipping yLow==0 cells).
    //
    // REPRODUCIBILITY MODEL
    //   "BfB with MCT" means: for the same inputs, this routine produces
    //   the same target values MCT produces, BIT FOR BIT, regardless of
    //   MPI rank count or mesh decomposition. This requires three things
    //   that the code below enforces explicitly:
    //
    //   (i)  Same area values. MCT uses 'aream' = area_b from the netcdf
    //        map file. We read the same MOAB 'aream' tag (loaded by
    //        iMOAB_LoadMapFile). Recomputing spherical-polygon areas via
    //        lHuiller from mesh geometry is FP-different and is only used
    //        as a final fallback for online-computed maps with no aream.
    //
    //   (ii) Same FP operation order in the per-cell arithmetic. The
    //        redistribute step computes `(hi - yc)/cap_g * dM_total`, NOT
    //        the algebraically-equivalent `(hi - yc) * (dM_total/cap_g)`.
    //        See Step 9 below for why. The dM_total computation also uses
    //        MCT's exact two-step form (subtract, then add), preserving
    //        the catastrophic-cancellation residual MCT carries.
    //
    //   (iii) Order-independent global reductions. We use Worley's
    //         IntegerReprosum (the MOAB port of shr_reprosum_int), which
    //         is MCT's default reprosum path. It is decomposition- and
    //         order-independent by construction (integer-vector MPI sum).
    //         A Kahan + sort-by-gid summation lambda is also defined
    //         below as a reference alternative but is not the active
    //         reducer — using two different algorithms would defeat BfB.
    //
    // GUARDRAILS
    //   Bounds extraction (Step 3) hard-aborts the run if any owned
    //   high-order row references a coverage column not present on this
    //   rank. Silently dropping such columns would produce
    //   decomposition-dependent bounds and break BfB. The error message
    //   tells the caller exactly which row/column/weight failed and
    //   recommends widening the ghost-layer count (nghlay_cov in the
    //   E3SM coupler driver). See lines below the bounds loop.
    //
    // EARLY RETURN
    //   If caasType == CAAS_NONE or loWeightMap is null, we keep the raw
    //   high-order projection that was already written to tgtSolutionTag
    //   above. The dual-map machinery only runs when the caller explicitly
    //   activates it with a non-null low-order map and a non-CAAS_NONE
    //   filter type.

    if( row_dtoc_dofmap.size() < nTargetDofs )
    {
        MB_CHK_SET_ERR( moab::MB_FAILURE, "row_dtoc_dofmap smaller than target tag size" );
    }

    // ----- Step 2: low-order projection y_lo = Am * x, every field ----------
    dclk.next( at::D_LIM_SETUP );
    std::vector< std::vector< double > >& yLow = W.yLow;  // rows without a matrix row stay 0.0
    sizeBlock( yLow, nf, nTargetDofs );
    for( auto& v : yLow )
        fillPar( v, 0.0 );
    dclk.stop();
    clock.next( at::CAAS_LO_SPMV );
    if( useSpmm )
        MB_CHK_SET_ERR( loWeightMap->ApplyWeightsBatched( solS, yLow ), "Low-order projection failed" );
    else
        for( size_t f = 0; f < nf; ++f )
            MB_CHK_SET_ERR( loWeightMap->ApplyWeights( solS[f], yLow[f], false ), "Low-order projection failed" );
    clock.next( at::CAAS_LIMITER );

    // ----- Step 2b: source norm8wt side-channel (if present); field-independent
    dclk.next( at::D_LIM_TAGS );
    std::vector< double >& srcNorm8wt = W.srcNorm8wt;  // fully written by the tag read when used
    bool hasNorm8wt                   = false;
    {
        moab::Tag normTag     = nullptr;
        moab::ErrorCode rvalN = m_interface->tag_get_handle( "norm8wt", normTag );
        if( MB_SUCCESS == rvalN && normTag != nullptr )
        {
            // Single-component tag (one double per source coverage entity). For FV-FV (the only
            // configuration on the active CAAS path) nEntities == nSourceDofs. A multi-DOF source
            // (e.g. SE) cannot expand the per-cell norm8wt unambiguously: fall back to constant 1.
            srcNorm8wt.resize( sents.nEntities );
            moab::ErrorCode rvalD = MB_SUCCESS;
            if( sents.nEntities ) rvalD = sents.get( m_interface, normTag, srcNorm8wt.data(), 1 );  // one per entity
            if( MB_SUCCESS == rvalD && srcNorm8wt.size() == nSourceDofs ) hasNorm8wt = true;
        }
    }

    dclk.stop();

    // ----- Step 3: per-row bounds from the HIGH-ORDER stencil ----------------
    // The stencil is field-independent: walk it once, keeping for every target dof the source
    // indices of its nonzero entries (in stored order) and flagging any entry whose column cannot be
    // resolved to a local source value. Each field's bounds are then the min / max over those
    // indices of the same values the former per-field walk visited (min / max do not depend on the
    // visiting order).
    clock.next( at::CAAS_BOUNDS );
    CaasStencil& S          = m_caasStencil;
    const bool stencilValid = S.built && S.planGen == m_applyPlanGen && S.nSource == nSourceDofs &&
                              S.nTarget == nTargetDofs && S.rowDtoc == row_dtoc_dofmap &&
                              S.colDtoc == col_dtoc_dofmap && S.rowGdof == row_gdofmap;
    if( !stencilValid )
    {
        WeightMatrix& hiW = this->m_weightMatrix;
        int maxMatCol     = -1;
        for( size_t k = 0; k < nSourceDofs && k < col_dtoc_dofmap.size(); k++ )
            if( col_dtoc_dofmap[k] > maxMatCol ) maxMatCol = col_dtoc_dofmap[k];
        std::vector< int > col_inv( maxMatCol + 1, -1 );
        for( size_t k = 0; k < nSourceDofs && k < col_dtoc_dofmap.size(); k++ )
            if( col_dtoc_dofmap[k] >= 0 ) col_inv[col_dtoc_dofmap[k]] = (int)k;

        int bndsLocalErr           = 0;
        int bndsFirstRowG          = -1;   // global target row id where the first failure happened
        int bndsFirstMc            = -1;   // matrix col index that failed to resolve
        double bndsFirstWgt        = 0.0;  // the dropped (nonzero) weight value
        int bndsFirstKind          = 0;    // 1 = mc out of maxMatCol; 2 = col_inv -> -1; 3 = srcIdx OOB
        std::vector< int >& stPtr  = S.ptr;
        std::vector< int >& stIdx  = S.idx;
        std::vector< char >& stRow = S.row;  // the row was walked (valid matrix row)
        stPtr.assign( nTargetDofs + 1, 0 );
        stIdx.clear();
        stRow.assign( nTargetDofs, 0 );
        stIdx.reserve( hiW.nonZeros() );
        for( size_t i = 0; i < nTargetDofs; i++ )
        {
            int r = row_dtoc_dofmap[i];
            if( r >= 0 && r < hiW.outerSize() )
            {
                stRow[i] = 1;
                for( WeightMatrix::InnerIterator it( hiW, r ); it; ++it )
                {
                    if( fabs( it.value() ) < 1e-50 ) continue;
                    const int mc = (int)it.col();
                    int kind     = 0;
                    int srcIdx   = -1;
                    if( mc < 0 || mc > maxMatCol )
                        kind = 1;
                    else if( ( srcIdx = col_inv[mc] ) < 0 )
                        kind = 2;
                    else if( srcIdx >= (int)nSourceDofs )
                        kind = 3;
                    if( kind )
                    {
                        if( !bndsLocalErr )
                        {
                            bndsLocalErr  = 1;
                            bndsFirstRowG = ( r >= 0 && r < (int)row_gdofmap.size() ) ? (int)row_gdofmap[r] : -1;
                            bndsFirstMc   = mc;
                            bndsFirstWgt  = it.value();
                            bndsFirstKind = kind;
                        }
                        continue;
                    }
                    stIdx.push_back( srcIdx );
                }
            }
            stPtr[i + 1] = (int)stIdx.size();
        }
        S.err       = bndsLocalErr;
        S.firstRowG = bndsFirstRowG;
        S.firstMc   = bndsFirstMc;
        S.firstWgt  = bndsFirstWgt;
        S.firstKind = bndsFirstKind;
        // row ownership: global row id, or -1 where this rank does not own the row
        S.rowGids.resize( nTargetDofs );
        for( size_t i = 0; i < nTargetDofs; i++ )
        {
            int r        = row_dtoc_dofmap[i];
            S.rowGids[i] = ( r < 0 || r >= (int)row_gdofmap.size() ) ? -1 : (int)row_gdofmap[r];
        }
        S.planGen = m_applyPlanGen;
        S.nSource = nSourceDofs;
        S.nTarget = nTargetDofs;
        S.rowDtoc = row_dtoc_dofmap;
        S.colDtoc = col_dtoc_dofmap;
        S.rowGdof = row_gdofmap;
        S.built   = true;
    }
    const std::vector< int >& stPtr  = S.ptr;
    const std::vector< int >& stIdx  = S.idx;
    const std::vector< char >& stRow = S.row;
    const int bndsLocalErr           = S.err;
    const int bndsFirstRowG          = S.firstRowG;
    const int bndsFirstMc            = S.firstMc;
    const double bndsFirstWgt        = S.firstWgt;
    const int bndsFirstKind          = S.firstKind;
#ifdef MOAB_HAVE_MPI
    {
        MPI_Comm comm = m_pcomm ? m_pcomm->comm() : MPI_COMM_SELF;
        int bndsGlobalErr = 0;
        clock.next( at::CAAS_COLLECTIVES );
        MPI_Allreduce( &bndsLocalErr, &bndsGlobalErr, 1, MPI_INT, MPI_MAX, comm );
        clock.next( at::CAAS_LIMITER );
        if( bndsGlobalErr )
        {
            int myRank = 0;
            MPI_Comm_rank( comm, &myRank );
            if( bndsLocalErr )
            {
                static const char* kindStr[4] = { "?", "mc>maxMatCol", "col_inv[mc]==-1", "srcIdx>=nSourceDofs" };
                fprintf( stderr,
                         "FATAL: ApplyWeightsWithDualMap bounds extraction dropped a nonzero "
                         "high-order stencil column on rank %d.\n"
                         "       global_target_row=%d  matrix_col=%d  weight=%.17e  reason=%s\n"
                         "       This means the source coverage on this rank does NOT contain a "
                         "column the owned high-order row references — the 3-ring (or whatever) "
                         "ghost layer setting is too narrow, or the map file was generated against "
                         "a different mesh. Bounds computed over an incomplete stencil break BFB; "
                         "aborting rather than silently producing wrong CAAS output.\n",
                         myRank, bndsFirstRowG, bndsFirstMc, bndsFirstWgt, kindStr[bndsFirstKind] );
                fflush( stderr );
            }
            MPI_Abort( comm, 1 );
        }
    }
#else
    if( bndsLocalErr )
    {
        static const char* kindStr[4] = { "?", "mc>maxMatCol", "col_inv[mc]==-1", "srcIdx>=nSourceDofs" };
        fprintf( stderr,
                 "FATAL: ApplyWeightsWithDualMap bounds extraction dropped a nonzero "
                 "high-order stencil column.\n"
                 "       global_target_row=%d  matrix_col=%d  weight=%.17e  reason=%s\n",
                 bndsFirstRowG, bndsFirstMc, bndsFirstWgt, kindStr[bndsFirstKind] );
        fflush( stderr );
        return moab::MB_FAILURE;
    }
#endif
    // per field: bounds, the y_lo == 0 masking, and the local part of the global bounds.
    // The normalized source value v = x / norm8wt of each source dof is computed once per field
    // (not once per stencil entry, about nnz / nSourceDofs times as often): the same division of the
    // same operands, so the same bits. Fields are interleaved, so one pass over the stencil updates
    // the bounds of all of them; min / max do not depend on the order.
    // every entry is written below: stencil rows with their bounds, the others with the empty bounds
    dclk.next( at::D_LIM_SETUP );
    std::vector< std::vector< double > >& lcl_lo = W.lo;
    std::vector< std::vector< double > >& lcl_hi = W.hi;
    sizeBlock( lcl_lo, nf, nTargetDofs );
    sizeBlock( lcl_hi, nf, nTargetDofs );
    dclk.stop();
    std::vector< double > gBounds( 2 * nf );  // { g_lo[f], -g_hi[f] }, reduced with MPI_MIN
    clock.next( at::CAAS_BOUNDS );
    {
        std::vector< double >& xv = W.xv;  // xv[j * nf + f], read only where skip[j] == 0
        std::vector< char >& skip = W.skip;  // norm8wt ~ 0: the entry does not bound the row
        xv.resize( nSourceDofs * nf );
        skip.resize( nSourceDofs );
        const bool thrS = caasUseThreads( nSourceDofs * nf );
        (void)thrS;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( thrS )
#endif
        for( size_t j = 0; j < nSourceDofs; ++j )
        {
            double n = 1.0;
            skip[j]  = 0;
            if( hasNorm8wt )
            {
                n = srcNorm8wt[j];
                if( fabs( n ) < 1E-20 )
                {
                    skip[j] = 1;
                    continue;
                }
            }
            for( size_t f = 0; f < nf; ++f )
                xv[j * nf + f] = hasNorm8wt ? solS[f][j] / n : solS[f][j];
        }
        const bool thrT = caasUseThreads( nTargetDofs * nf );
        (void)thrT;
#ifdef _OPENMP
#pragma omp parallel if( thrT )
#endif
        {
            std::vector< double > rlo( nf ), rhi( nf );  // per thread
#ifdef _OPENMP
#pragma omp for schedule( static )
#endif
            for( size_t i = 0; i < nTargetDofs; i++ )
            {
                // a row without a valid matrix row keeps the initial (empty) bounds, as before
                if( !stRow[i] )
                {
                    for( size_t f = 0; f < nf; ++f )
                    {
                        lcl_lo[f][i] = 1e308;
                        lcl_hi[f][i] = -1e308;
                    }
                    continue;
                }
                std::fill( rlo.begin(), rlo.end(), 1e308 );
                std::fill( rhi.begin(), rhi.end(), -1e308 );
                for( int k = stPtr[i]; k < stPtr[i + 1]; ++k )
                {
                    const int srcIdx = stIdx[k];
                    if( skip[srcIdx] ) continue;
                    const double* v = &xv[(size_t)srcIdx * nf];
                    for( size_t f = 0; f < nf; ++f )
                    {
                        if( v[f] < rlo[f] ) rlo[f] = v[f];
                        if( v[f] > rhi[f] ) rhi[f] = v[f];
                    }
                }
                for( size_t f = 0; f < nf; ++f )
                {
                    if( rlo[f] > rhi[f] )
                    {
                        rlo[f] = 0.0;
                        rhi[f] = 0.0;
                    }
                    lcl_lo[f][i] = rlo[f];
                    lcl_hi[f][i] = rhi[f];
                }
            }
        }  // omp parallel
    }
    dclk.next( at::D_LIM_MASK );
    const bool thrF = caasUseThreads( nTargetDofs * nf ) && nf > 1;  // whole fields per thread
    (void)thrF;
#ifdef _OPENMP
#pragma omp parallel for schedule( dynamic ) if( thrF )
#endif
    for( size_t f = 0; f < nf; ++f )
    {
        std::vector< double >& lo = lcl_lo[f];
        std::vector< double >& hi = lcl_hi[f];
        // ----- Step 4: zero the bounds and the projection where y_lo == 0
        std::vector< double >& y        = solT[f];
        const std::vector< double >& yl = yLow[f];
        for( size_t i = 0; i < nTargetDofs; i++ )
        {
            if( yl[i] == 0.0 )
            {
                y[i]  = 0.0;
                lo[i] = 0.0;
                hi[i] = 0.0;
            }
        }
        // ----- Step 4b: global bounds, local part (owned rows only)
        double g_lo = 1e308, g_hi = -1e308;
        for( size_t i = 0; i < nTargetDofs; i++ )
        {
            int r = row_dtoc_dofmap[i];
            if( r < 0 || r >= (int)row_gdofmap.size() ) continue;  // not owned
            if( lo[i] < g_lo ) g_lo = lo[i];
            if( hi[i] > g_hi ) g_hi = hi[i];
        }
        gBounds[2 * f]     = g_lo;
        gBounds[2 * f + 1] = -g_hi;
    }
    dclk.stop();
#ifdef MOAB_HAVE_MPI
    {
        MPI_Comm comm = m_pcomm ? m_pcomm->comm() : MPI_COMM_SELF;
        std::vector< double > local( gBounds );
        clock.next( at::CAAS_COLLECTIVES );
        MPI_Allreduce( local.data(), gBounds.data(), (int)gBounds.size(), MPI_DOUBLE, MPI_MIN, comm );
    }
#endif
    clock.next( at::CAAS_LIMITER );

    // ----- Step 4c: mapped norm8wt (low-order map of the source norm8wt, or of ones), field-independent
    dclk.next( at::D_LIM_SETUP );
    std::vector< double >& mappedNorm8wt = W.mappedNorm8wt;  // rows without a matrix row stay 0.0
    mappedNorm8wt.resize( nTargetDofs );
    fillPar( mappedNorm8wt, 0.0 );
    dclk.stop();
    clock.next( at::CAAS_LO_SPMV );
    if( hasNorm8wt )
    {
        MB_CHK_SET_ERR( loWeightMap->ApplyWeights( srcNorm8wt, mappedNorm8wt, false ),
                        "Mapped-norm8wt computation (low-order on source norm8wt) failed" );
    }
    else
    {
        std::vector< double >& srcOnes = W.srcOnes;
        srcOnes.assign( nSourceDofs, 1.0 );
        MB_CHK_SET_ERR( loWeightMap->ApplyWeights( srcOnes, mappedNorm8wt, false ),
                        "Mapped-norm8wt computation (low-order on ones) failed" );
    }
    clock.next( at::CAAS_LIMITER );

    // ----- Step 5 inputs, field-independent: target areas and row ownership
    // Areas come from the 'aream' tag (area_b of the loaded map, byte-identical to what MCT uses) or
    // from the online areas; re-deriving them geometrically would break BfB with MCT.
    dclk.next( at::D_LIM_TAGS );
    std::vector< double >& tgtAreas = W.tgtAreas;  // entries not set below stay 0.0
    tgtAreas.resize( nTargetDofs );
    fillPar( tgtAreas, 0.0 );
    {
        bool got_areas         = false;
        moab::Tag aream_tag    = nullptr;
        moab::ErrorCode rval   = m_interface->tag_get_handle( "aream", aream_tag );
        if( MB_SUCCESS == rval && aream_tag != nullptr && tents.nEntities > 0 )
        {
            // one area per target entity; nTargetDofs >= nEntities, so this reads every entity
            const size_t nents = std::min< size_t >( tents.nEntities, nTargetDofs );
            std::vector< double >& aream_vals = W.areamVals;  // fully written by the tag read
            aream_vals.resize( tents.nEntities );
            rval = tents.get( m_interface, aream_tag, aream_vals.data(), 1 );
            if( MB_SUCCESS == rval )
            {
                for( size_t i = 0; i < nents; i++ )
                    tgtAreas[i] = aream_vals[i];
                got_areas = true;
            }
        }
        if( !got_areas )
        {
            const DataArray1D< double >& dTargetAreas = this->GetTargetAreas();
            const size_t nRows                        = dTargetAreas.GetRows();
            if( nRows >= nTargetDofs )
            {
                for( size_t i = 0; i < nTargetDofs; i++ )
                {
                    int r = row_dtoc_dofmap[i];
                    if( r >= 0 && (size_t)r < nRows ) tgtAreas[i] = dTargetAreas[r];
                }
                got_areas = true;
            }
        }
        if( !got_areas )
        {
            MB_SET_ERR( moab::MB_FAILURE,
                        "ApplyWeightsWithDualMap: no target-cell areas available. "
                        "Neither the 'aream' tag (from iMOAB_LoadMapFile with "
                        "arearead != 0) nor OfflineMap::GetTargetAreas() (from an "
                        "online map build) provided areas. Recomputing areas from "
                        "mesh geometry is not bit-for-bit with MCT and is no longer "
                        "permitted in the CAAS path. Re-load the map file with an "
                        "area-bearing arearead setting (e.g. arearead=3 for F-maps), "
                        "or build the online map so target areas are populated." );
        }
    }
    dclk.stop();
    const std::vector< int >& rowGids = S.rowGids;  // row ownership (cached with the stencil)

    // ----- Step 5: per field, scale the bounds by mapped norm8wt, clip, and the per-row CAAS
    // quantities (clip defect, room to lower / raise, low-order and unclipped masses)
    dclk.next( at::D_LIM_SETUP );
    std::vector< std::vector< double > >& caasFields = W.caasFields;  // every entry written below
    sizeBlock( caasFields, 5 * nf, nTargetDofs );
    dclk.next( at::D_LIM_CLIP );
#ifdef _OPENMP
#pragma omp parallel for schedule( dynamic ) if( thrF )
#endif
    for( size_t f = 0; f < nf; ++f )
    {
        std::vector< double >& lo = lcl_lo[f];
        std::vector< double >& hi = lcl_hi[f];
        std::vector< double >& y        = solT[f];
        const std::vector< double >& yl = yLow[f];
        std::vector< double >& massLowPerRow         = caasFields[5 * f + 0];
        std::vector< double >& massHiUnclippedPerRow = caasFields[5 * f + 1];
        std::vector< double >& clipDefectPerRow      = caasFields[5 * f + 2];
        std::vector< double >& capLowPerRow          = caasFields[5 * f + 3];
        std::vector< double >& capHighPerRow         = caasFields[5 * f + 4];
        for( size_t i = 0; i < nTargetDofs; i++ )
        {
            const double area = tgtAreas[i];
            const double yv   = y[i];  // y_hi (pre-clip)
            // bounds scaled by the mapped norm8wt (step 4d), in the same pass: the same product
            const double w   = mappedNorm8wt[i];
            const double lov = lo[i] * w;
            const double hiv = hi[i] * w;
            lo[i]            = lov;
            hi[i]            = hiv;
            double yc        = yv;  // clipped value
            double dm         = 0.0;
            if( yv < lov )
            {
                yc = lov;
                dm = ( yv - lov ) * area;  // negative: cell exceeded below
            }
            else if( yv > hiv )
            {
                yc = hiv;
                dm = ( yv - hiv ) * area;  // positive: cell exceeded above
            }
            clipDefectPerRow[i]      = dm;
            capLowPerRow[i]          = ( yc - lov ) * area;  // room to subtract
            capHighPerRow[i]         = ( hiv - yc ) * area;  // room to add
            massLowPerRow[i]         = yl[i] * area;
            massHiUnclippedPerRow[i] = yv * area;
            y[i]                     = yc;
        }
    }

    dclk.stop();

    // ----- Step 6: global mass sums of every field, order-independent (integer reproducible sums
    // over owned rows; one batch for all fields)
#ifdef MOAB_HAVE_MPI
    MPI_Comm reduce_comm = m_pcomm ? m_pcomm->comm() : MPI_COMM_SELF;
    moab::IntegerReprosum repro( reduce_comm );
#else
    moab::IntegerReprosum repro;
#endif
    std::vector< double > caasGsums;
    clock.next( at::CAAS_COLLECTIVES );
    repro.sum_masked_batch( caasFields, rowGids, caasGsums );
    clock.next( at::CAAS_LIMITER );

    dclk.next( at::D_LIM_REDIST );
    // ----- Steps 7-9, per field: redistribute the mass defect within the bounds (MCT's operation
    // order), clip to the global bounds, store
#ifdef _OPENMP
#pragma omp parallel for schedule( dynamic ) if( thrF )
#endif
    for( size_t f = 0; f < nf; ++f )
    {
        const double M_low          = caasGsums[5 * f + 0];
        const double M_hi_unclipped = caasGsums[5 * f + 1];
        const double dM_clip        = caasGsums[5 * f + 2];
        const double cap_low_g      = caasGsums[5 * f + 3];
        const double cap_high_g     = caasGsums[5 * f + 4];
        const double diff           = M_low - M_hi_unclipped;  // step 1: subtraction
        const double dM_total       = dM_clip + diff;          // step 2: addition (MCT order)
        std::vector< double >& y        = solT[f];
        const std::vector< double >& lo = lcl_lo[f];
        const std::vector< double >& hi = lcl_hi[f];
        if( dM_total > 0.0 && cap_high_g > 0.0 )
        {
            for( size_t i = 0; i < nTargetDofs; i++ )
            {
                const double area = tgtAreas[i];
                const double yc   = y[i];
                if( area > 0.0 ) y[i] = yc + ( ( hi[i] - yc ) / cap_high_g ) * dM_total;
            }
        }
        else if( dM_total < 0.0 && cap_low_g > 0.0 )
        {
            for( size_t i = 0; i < nTargetDofs; i++ )
            {
                const double area = tgtAreas[i];
                const double yc   = y[i];
                if( area > 0.0 ) y[i] = yc + ( ( yc - lo[i] ) / cap_low_g ) * dM_total;
            }
        }
        // global bounds (MCT clips to the field's global range, not the tighter per-row bounds)
        const double g_lo               = gBounds[2 * f];
        const double g_hi               = -gBounds[2 * f + 1];
        const std::vector< double >& yl = yLow[f];
        for( size_t i = 0; i < nTargetDofs; i++ )
        {
            if( fabs( yl[i] ) < 1E-40 ) continue;
            if( y[i] < g_lo ) y[i] = g_lo;
            if( y[i] > g_hi ) y[i] = g_hi;
        }
    }
    dclk.stop();
    clock.next( at::CAAS_TAG_IO );
    for( size_t f = 0; f < nf; ++f )
        MB_CHK_SET_ERR( tents.set( m_interface, tgtSolutionTags[f], solT[f].data() ),
                        "Setting target tag data failed" );
    return moab::MB_SUCCESS;
}

namespace
{
// Sample (GLL) or integrate (FV) an analytic function on every face of trmesh and store the
// result on the MOAB entity behind each face, entities[i] <-> trmesh->faces[i]. dtoc maps a
// tag slot (element, p, q) to the index of its unique node in the mesh's GLL numbering; pass
// nullptr to derive it from the mesh itself.
moab::ErrorCode sample_analytic_on_mesh( moab::Interface* mbi,
                                         Mesh* trmesh,
                                         const std::vector< moab::EntityHandle >& entities,
                                         const std::vector< int >* dtoc,
                                         int discOrder,
                                         moab::TempestOnlineMap::DiscretizationType discMethod,
                                         moab::Tag solnTag,
                                         moab::TempestOnlineMap::sample_function testFunction,
                                         bool outputEnabled )
{
    constexpr auto DiscretizationType_FV   = moab::TempestOnlineMap::DiscretizationType_FV;
    constexpr auto DiscretizationType_CGLL = moab::TempestOnlineMap::DiscretizationType_CGLL;
    constexpr auto DiscretizationType_DGLL = moab::TempestOnlineMap::DiscretizationType_DGLL;

    // Triangular quadrature rule
    const int TriQuadratureOrder = 10;

    if( outputEnabled ) std::cout << "Using triangular quadrature of order " << TriQuadratureOrder << std::endl;

    TriangularQuadratureRule triquadrule( TriQuadratureOrder );

    const int TriQuadraturePoints = triquadrule.GetPoints();

    const DataArray2D< double >& TriQuadratureG = triquadrule.GetG();
    const DataArray1D< double >& TriQuadratureW = triquadrule.GetW();

    // Output data
    DataArray1D< double > dVar;
    DataArray1D< double > dVarMB;  // re-arranged local MOAB vector

    // Nodal geometric area
    DataArray1D< double > dNodeArea;

    // Calculate element areas
    // trmesh->CalculateFaceAreas(fContainsConcaveFaces);

    if( discMethod == DiscretizationType_CGLL || discMethod == DiscretizationType_DGLL )
    {
        /* Get the spectral points and sample the functionals accordingly */
        const bool fGLL          = true;
        const bool fGLLIntegrate = false;

        // Generate grid metadata
        DataArray3D< int > dataGLLNodes;
        DataArray3D< double > dataGLLJacobian;

        GenerateMetaData( *trmesh, discOrder, false, dataGLLNodes, dataGLLJacobian );

        // Number of elements
        int nElements = trmesh->faces.size();

        // Verify all elements are quadrilaterals
        for( int k = 0; k < nElements; k++ )
        {
            const Face& face = trmesh->faces[k];

            if( face.edges.size() != 4 )
            {
                _EXCEPTIONT( "Non-quadrilateral face detected; "
                             "incompatible with --gll" );
            }
        }

        // Number of unique nodes (CGLL) or total element-local DOFs (DGLL)
        const bool fDiscontinuous = ( discMethod == DiscretizationType_DGLL );
        int iMaxNode = 0;
        if( fDiscontinuous )
        {
            // DGLL: each element has independent DOFs
            iMaxNode = nElements * discOrder * discOrder;
        }
        else
        {
            // CGLL: shared nodes at element boundaries
            for( int i = 0; i < discOrder; i++ )
                for( int j = 0; j < discOrder; j++ )
                    for( int k = 0; k < nElements; k++ )
                        if( dataGLLNodes[i][j][k] > iMaxNode )
                            iMaxNode = dataGLLNodes[i][j][k];
        }

        // Get Gauss-Lobatto quadrature nodes
        DataArray1D< double > dG;
        DataArray1D< double > dW;

        GaussLobattoQuadrature::GetPoints( discOrder, 0.0, 1.0, dG, dW );

        // Get Gauss quadrature nodes
        const int nGaussP = 10;

        DataArray1D< double > dGaussG;
        DataArray1D< double > dGaussW;

        GaussQuadrature::GetPoints( nGaussP, 0.0, 1.0, dGaussG, dGaussW );

        // Allocate data
        dVar.Allocate( iMaxNode );
        dVarMB.Allocate( discOrder * discOrder * nElements );
        dNodeArea.Allocate( iMaxNode );

        // Sample data
        for( int k = 0; k < nElements; k++ )
        {
            const Face& face = trmesh->faces[k];

            // Sample data at GLL nodes
            if( fGLL )
            {
                for( int i = 0; i < discOrder; i++ )
                {
                    for( int j = 0; j < discOrder; j++ )
                    {

                        // Apply local map
                        Node node;
                        Node dDx1G;
                        Node dDx2G;

                        ApplyLocalMap( face, trmesh->nodes, dG[i], dG[j], node, dDx1G, dDx2G );

                        // Sample data at this point
                        double dNodeLon = atan2( node.y, node.x );
                        if( dNodeLon < 0.0 )
                        {
                            dNodeLon += 2.0 * M_PI;
                        }
                        double dNodeLat = asin( node.z );

                        double dSample = ( *testFunction )( dNodeLon, dNodeLat );

                        if( fDiscontinuous )
                            dVar[k * discOrder * discOrder + j * discOrder + i] = dSample;
                        else
                            dVar[dataGLLNodes[j][i][k] - 1] = dSample;
                    }
                }
                // High-order Gaussian integration over basis function
            }
            else
            {
                DataArray2D< double > dCoeff( discOrder, discOrder );

                for( int p = 0; p < nGaussP; p++ )
                {
                    for( int q = 0; q < nGaussP; q++ )
                    {

                        // Apply local map
                        Node node;
                        Node dDx1G;
                        Node dDx2G;

                        ApplyLocalMap( face, trmesh->nodes, dGaussG[p], dGaussG[q], node, dDx1G, dDx2G );

                        // Cross product gives local Jacobian
                        Node nodeCross = CrossProduct( dDx1G, dDx2G );

                        double dJacobian =
                            sqrt( nodeCross.x * nodeCross.x + nodeCross.y * nodeCross.y + nodeCross.z * nodeCross.z );

                        // Find components of quadrature point in basis
                        // of the first Face
                        SampleGLLFiniteElement( 0, discOrder, dGaussG[p], dGaussG[q], dCoeff );

                        // Sample data at this point
                        double dNodeLon = atan2( node.y, node.x );
                        if( dNodeLon < 0.0 )
                        {
                            dNodeLon += 2.0 * M_PI;
                        }
                        double dNodeLat = asin( node.z );

                        double dSample = ( *testFunction )( dNodeLon, dNodeLat );

                        // Integrate
                        for( int i = 0; i < discOrder; i++ )
                        {
                            for( int j = 0; j < discOrder; j++ )
                            {

                                double dNodalArea = dCoeff[i][j] * dGaussW[p] * dGaussW[q] * dJacobian;

                                dVar[dataGLLNodes[i][j][k] - 1] += dSample * dNodalArea;

                                dNodeArea[dataGLLNodes[i][j][k] - 1] += dNodalArea;
                            }
                        }
                    }
                }
            }
        }

        // Divide by area
        if( fGLLIntegrate )
        {
            for( size_t i = 0; i < dVar.GetRows(); i++ )
            {
                dVar[i] /= dNodeArea[i];
            }
        }

        // Let us rearrange the data based on DoF ID specification. Without a caller-supplied
        // slot map (a mesh built for this call alone) the map is the one SetDOFmapAssociation
        // would build from this mesh's GLL metadata.
        std::vector< int > localDtoc;
        if( !dtoc )
        {
            localDtoc.resize( discOrder * discOrder * nElements );
            for( int k = 0; k < nElements; k++ )
                for( int p = 0; p < discOrder; p++ )
                    for( int q = 0; q < discOrder; q++ )
                    {
                        const int offsetDOF = k * discOrder * discOrder + p * discOrder + q;
                        localDtoc[offsetDOF] = ( fDiscontinuous ? offsetDOF : dataGLLNodes[p][q][k] - 1 );
                    }
            dtoc = &localDtoc;
        }
        for( unsigned j = 0; j < entities.size(); j++ )
            for( int p = 0; p < discOrder; p++ )
                for( int q = 0; q < discOrder; q++ )
                {
                    const int offsetDOF = j * discOrder * discOrder + p * discOrder + q;
                    dVarMB[offsetDOF]   = dVar[( *dtoc )[offsetDOF]];
                }

        // Set the tag data
        if( entities.size() ) MB_CHK_ERR( mbi->tag_set_data( solnTag, entities.data(), entities.size(), &dVarMB[0] ) );
    }
    else
    {
        // assert( discOrder == 1 );
        if( discMethod == DiscretizationType_FV )
        {
            /* Compute an element-wise integral to store the sampled solution based on Quadrature
             * rules */
            // Resize the array
            dVar.Allocate( trmesh->faces.size() );

            std::vector< Node >& nodes = trmesh->nodes;

            // Loop through all Faces
            for( size_t i = 0; i < trmesh->faces.size(); i++ )
            {
                const Face& face = trmesh->faces[i];

                // Loop through all sub-triangles
                for( size_t j = 0; j < face.edges.size() - 2; j++ )
                {

                    const Node& node0 = nodes[face[0]];
                    const Node& node1 = nodes[face[j + 1]];
                    const Node& node2 = nodes[face[j + 2]];

                    // Triangle area
                    Face faceTri( 3 );
                    faceTri.SetNode( 0, face[0] );
                    faceTri.SetNode( 1, face[j + 1] );
                    faceTri.SetNode( 2, face[j + 2] );

                    double dTriangleArea = CalculateFaceArea( faceTri, nodes );

                    // Calculate the element average
                    double dTotalSample = 0.0;

                    // Loop through all quadrature points
                    for( int k = 0; k < TriQuadraturePoints; k++ )
                    {
                        Node node( TriQuadratureG[k][0] * node0.x + TriQuadratureG[k][1] * node1.x +
                                       TriQuadratureG[k][2] * node2.x,
                                   TriQuadratureG[k][0] * node0.y + TriQuadratureG[k][1] * node1.y +
                                       TriQuadratureG[k][2] * node2.y,
                                   TriQuadratureG[k][0] * node0.z + TriQuadratureG[k][1] * node1.z +
                                       TriQuadratureG[k][2] * node2.z );

                        double dMagnitude = node.Magnitude();
                        node.x /= dMagnitude;
                        node.y /= dMagnitude;
                        node.z /= dMagnitude;

                        double dLon = atan2( node.y, node.x );
                        if( dLon < 0.0 )
                        {
                            dLon += 2.0 * M_PI;
                        }
                        double dLat = asin( node.z );

                        double dSample = ( *testFunction )( dLon, dLat );

                        dTotalSample += dSample * TriQuadratureW[k] * dTriangleArea;
                    }

                    dVar[i] += dTotalSample / trmesh->vecFaceArea[i];
                }
            }
            if( entities.size() )
                MB_CHK_ERR( mbi->tag_set_data( solnTag, entities.data(), entities.size(), &dVar[0] ) );
        }
        else /* discMethod == DiscretizationType_PCLOUD */
        {
            /* Get the coordinates of the vertices and sample the functionals accordingly */
            std::vector< Node >& nodes = trmesh->nodes;

            // Resize the array
            dVar.Allocate( nodes.size() );

            for( size_t j = 0; j < nodes.size(); j++ )
            {
                Node& node        = nodes[j];
                double dMagnitude = node.Magnitude();
                node.x /= dMagnitude;
                node.y /= dMagnitude;
                node.z /= dMagnitude;
                double dLon = atan2( node.y, node.x );
                if( dLon < 0.0 )
                {
                    dLon += 2.0 * M_PI;
                }
                double dLat = asin( node.z );

                double dSample = ( *testFunction )( dLon, dLat );
                dVar[j]        = dSample;
            }

            if( entities.size() )
                MB_CHK_ERR( mbi->tag_set_data( solnTag, entities.data(), entities.size(), &dVar[0] ) );
        }
    }

    return moab::MB_SUCCESS;
}
}  // namespace


moab::ErrorCode moab::TempestOnlineMap::DefineAnalyticalSolution( moab::Tag& solnTag,
                                                                  const std::string& solnName,
                                                                  moab::Remapper::IntersectionContext ctx,
                                                                  sample_function testFunction,
                                                                  moab::Tag* clonedSolnTag,
                                                                  std::string cloneSolnName )
{
    const bool outputEnabled = ( is_root );
    int discOrder;
    DiscretizationType discMethod;
    // moab::EntityHandle meshset;
    std::vector< moab::EntityHandle > entities;
    Mesh* trmesh;
    switch( ctx )
    {
        case Remapper::SourceMesh:
            // meshset    = m_remapper->m_covering_source_set;
            trmesh     = m_remapper->m_covering_source;
            if( m_remapper->point_cloud_source )
                entities.assign( m_remapper->m_covering_source_vertices.begin(), m_remapper->m_covering_source_vertices.end() );
            else
                entities = m_remapper->m_covering_source_ordered.handles;
            discOrder  = m_nDofsPEl_Src;
            discMethod = m_eInputType;
            break;

        case Remapper::TargetMesh:
            // meshset = m_remapper->m_target_set;
            trmesh = m_remapper->m_target;
            if( m_remapper->point_cloud_target )
                entities.assign( m_remapper->m_target_vertices.begin(), m_remapper->m_target_vertices.end() );
            else
                entities = m_remapper->m_target_ordered.handles;
            discOrder  = m_nDofsPEl_Dest;
            discMethod = m_eOutputType;
            break;

        default:
            if( outputEnabled )
                std::cout << "Invalid context specified for defining an analytical solution tag" << std::endl;
            return moab::MB_FAILURE;
    }

    // Let us create teh solution tag with appropriate information for name, discretization order
    // (DoF space)
    MB_CHK_ERR( m_interface->tag_get_handle( solnName.c_str(), discOrder * discOrder, MB_TYPE_DOUBLE, solnTag,
                                             MB_TAG_DENSE | MB_TAG_CREAT ) );
    if( clonedSolnTag != nullptr )
    {
        if( cloneSolnName.size() == 0 )
        {
            cloneSolnName = solnName + std::string( "Cloned" );
        }
        MB_CHK_ERR( m_interface->tag_get_handle( cloneSolnName.c_str(), discOrder * discOrder, MB_TYPE_DOUBLE,
                                                 *clonedSolnTag, MB_TAG_DENSE | MB_TAG_CREAT ) );
    }

    // Cells that ExtendCoverageForAssembledRows migrated into the coverage are MOAB entities
    // behind no TempestRemap face: sample them on a mesh built from those cells alone. Same
    // vertex coordinates and connectivity, so an FV average or a GLL sample equals the one the
    // providing rank computes on its own copy.
    std::vector< moab::EntityHandle > appended;
    if( ctx == Remapper::SourceMesh && m_nColsAppended > 0 && !m_remapper->point_cloud_source &&
        entities.size() > trmesh->faces.size() )
    {
        appended.assign( entities.begin() + trmesh->faces.size(), entities.end() );
        entities.resize( trmesh->faces.size() );
    }
    const std::vector< int >* dtoc = ( ctx == Remapper::SourceMesh ? &col_dtoc_dofmap : &row_dtoc_dofmap );
    MB_CHK_ERR( sample_analytic_on_mesh( m_interface, trmesh, entities, dtoc, discOrder, discMethod, solnTag,
                                         testFunction, outputEnabled ) );
    if( !appended.empty() )
    {
        moab::EntityHandle tmpset;
        MB_CHK_ERR( m_interface->create_meshset( MESHSET_SET, tmpset ) );
        MB_CHK_ERR( m_interface->add_entities( tmpset, appended.data(), (int)appended.size() ) );
        Mesh tmpmesh;
        moab::Range tmpelems;
        TempestRemapper::OrderedEntities tmpordered;
        MB_CHK_ERR( m_remapper->convert_mesh_to_tempest_private( &tmpmesh, tmpset, tmpelems, nullptr, tmpordered ) );
        tmpmesh.CalculateFaceAreas( false );
        MB_CHK_ERR( sample_analytic_on_mesh( m_interface, &tmpmesh, tmpordered.handles, nullptr, discOrder, discMethod,
                                             solnTag, testFunction, false ) );
        MB_CHK_ERR( m_interface->delete_entities( &tmpset, 1 ) );
    }

    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ComputeMetrics( moab::Remapper::IntersectionContext ctx,
                                                        moab::Tag& exactTag,
                                                        moab::Tag& approxTag,
                                                        std::map< std::string, double >& metrics,
                                                        bool verbose )
{
    const bool outputEnabled = ( is_root );
    int discOrder;
    // DiscretizationType discMethod;
    // moab::EntityHandle meshset;
    std::vector< moab::EntityHandle > entities;
    // Mesh* trmesh;
    switch( ctx )
    {
        case Remapper::SourceMesh:
            // meshset    = m_remapper->m_covering_source_set;
            // trmesh     = m_remapper->m_covering_source;
            if( m_remapper->point_cloud_source )
                entities.assign( m_remapper->m_covering_source_vertices.begin(), m_remapper->m_covering_source_vertices.end() );
            else
                entities = m_remapper->m_covering_source_ordered.handles;
            discOrder = m_nDofsPEl_Src;
            // discMethod = m_eInputType;
            break;

        case Remapper::TargetMesh:
            // meshset = m_remapper->m_target_set;
            // trmesh  = m_remapper->m_target;
            if( m_remapper->point_cloud_target )
                entities.assign( m_remapper->m_target_vertices.begin(), m_remapper->m_target_vertices.end() );
            else
                entities = m_remapper->m_target_ordered.handles;
            discOrder = m_nDofsPEl_Dest;
            // discMethod = m_eOutputType;
            break;

        default:
            if( outputEnabled )
                std::cout << "Invalid context specified for defining an analytical solution tag" << std::endl;
            return moab::MB_FAILURE;
    }

    // Let us create teh solution tag with appropriate information for name, discretization order
    // (DoF space)
    std::string exactTagName, projTagName;
    const int ntotsize = entities.size() * discOrder * discOrder;
    std::vector< double > exactSolution( ntotsize, 0.0 ), projSolution( ntotsize, 0.0 );
    MB_CHK_ERR( m_interface->tag_get_name( exactTag, exactTagName ) );
    MB_CHK_ERR( m_interface->tag_get_name( approxTag, projTagName ) );
    if( entities.size() )
    {
        MB_CHK_ERR( m_interface->tag_get_data( exactTag, entities.data(), entities.size(), &exactSolution[0] ) );
        MB_CHK_ERR( m_interface->tag_get_data( approxTag, entities.data(), entities.size(), &projSolution[0] ) );
    }

    const auto& ovents = m_remapper->m_overlap_entities;
    const int nodesPerFace = discOrder * discOrder;

    std::vector< double > errnorms( 4, 0.0 ), globerrnorms( 4, 0.0 );  //  L1Err, L2Err, LinfErr
    double sumarea = 0.0;
    for( size_t i = 0; i < ovents.size(); ++i )
    {
        const int srcidx = m_remapper->m_overlap->vecSourceFaceIx[i];
        if( srcidx < 0 ) continue;  // Skip non-overlapping entities
        const int tgtidx = m_remapper->m_overlap->vecTargetFaceIx[i];
        if( tgtidx < 0 ) continue;  // skip ghost target faces
        const double ovarea = m_remapper->m_overlap->vecFaceArea[i];

        // exactSolution/projSolution are flattened (entity, node) arrays -- nodesPerFace
        // (discOrder*discOrder) doubles per face -- not one value per face. vecSourceFaceIx /
        // vecTargetFaceIx are plain face indices, so the lookup has to expand into the right
        // block instead of indexing the flattened array directly (which, for discOrder>1,
        // silently read an unrelated face's node value). Average over every node of the face:
        // an overlap piece is a sub-region of the whole spectral element, not a single GLL
        // node, and no piece-to-node correspondence exists to pick just one. The averaged
        // per-face error is the same value on every piece touching that face regardless of how
        // many pieces it was split into or which rank computed them, so the area-weighted
        // total below reduces to a pure per-target-face sum -- decomposition-invariant, since
        // target faces are uniquely owned (never replicated) across ranks.
        const int faceidx = ( ctx == Remapper::SourceMesh ? srcidx : tgtidx );
        double error       = 0.0;
        for( int k = 0; k < nodesPerFace; ++k )
            error += fabs( exactSolution[faceidx * nodesPerFace + k] - projSolution[faceidx * nodesPerFace + k] );
        error /= nodesPerFace;

        errnorms[0] += ovarea * error;
        errnorms[1] += ovarea * error * error;
        errnorms[3] = ( error > errnorms[3] ? error : errnorms[3] );
        sumarea += ovarea;
    }
    errnorms[2] = sumarea;
#ifdef MOAB_HAVE_MPI
    if( m_pcomm )
    {
        MPI_Reduce( &errnorms[0], &globerrnorms[0], 3, MPI_DOUBLE, MPI_SUM, 0, m_pcomm->comm() );
        MPI_Reduce( &errnorms[3], &globerrnorms[3], 1, MPI_DOUBLE, MPI_MAX, 0, m_pcomm->comm() );
    }
#else
    for( int i = 0; i < 4; ++i )
        globerrnorms[i] = errnorms[i];
#endif

    globerrnorms[0] = ( globerrnorms[0] / globerrnorms[2] );
    globerrnorms[1] = std::sqrt( globerrnorms[1] / globerrnorms[2] );

    metrics.clear();
    metrics["L1Error"]   = globerrnorms[0];
    metrics["L2Error"]   = globerrnorms[1];
    metrics["LinfError"] = globerrnorms[3];

    if( verbose && is_root )
    {
        std::cout << "Error metrics when comparing " << projTagName << " against " << exactTagName << std::endl;
        std::cout << "\t Total Intersection area = " << globerrnorms[2] << std::endl;
        std::cout << "\t L_1 error   = " << globerrnorms[0] << std::endl;
        std::cout << "\t L_2 error   = " << globerrnorms[1] << std::endl;
        std::cout << "\t L_inf error = " << globerrnorms[3] << std::endl;
    }

    return moab::MB_SUCCESS;
}
