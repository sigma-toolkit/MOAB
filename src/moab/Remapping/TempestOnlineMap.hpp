///////////////////////////////////////////////////////////////////////////////
///
///	\file    TempestOnlineMap.hpp
///	\author  Vijay Mahadevan
///	\version November 20, 2017
///

#ifndef _TEMPESTONLINEMAP_H_
#define _TEMPESTONLINEMAP_H_

#include "moab/MOABConfig.h"
#ifndef MOAB_HAVE_TEMPESTREMAP
#error Re-configure with TempestRemap
#endif

#include "moab/Remapping/TempestRemapper.hpp"
#include <map>

// Tempest includes
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-but-set-variable"
#pragma GCC diagnostic ignored "-Wunused-variable"
#include "OfflineMap.h"

#ifdef MOAB_HAVE_EIGEN3
// #ifdef MOAB_HAVE_BLAS
// #define EIGEN_USE_BLAS
// #endif
// #define EIGEN_DONT_PARALLELIZE
// #define EIGEN_DONT_VECTORIZE
// #define EIGEN_STRONG_INLINE
#define EIGEN_DEFAULT_TO_ROW_MAJOR
#define EIGEN_RUNTIME_NO_MALLOC
// #define EIGEN_UNROLLING_LIMIT 0
#include <Eigen/Sparse>
#endif

#include <unordered_set>

#pragma GCC diagnostic pop

///////////////////////////////////////////////////////////////////////////////

#if !defined( RECTANGULAR_TRUNCATION ) && !defined( TRIANGULAR_TRUNCATION )
#define RECTANGULAR_TRUNCATION
// #define TRIANGULAR_TRUNCATION
#endif

///////////////////////////////////////////////////////////////////////////////

// Forward declarations
class Mesh;

///////////////////////////////////////////////////////////////////////////////

namespace moab
{
class GllRowAssembler;
class SharedDofDirectory;

///	<summary>
///		An offline map between two Meshes.
///	</summary>
// The base class OfflineMap declares private multi-arg overloads alongside public
// single-arg virtual functions (IsConsistent, IsConservative, IsMonotone).
// Overriding only the public single-arg versions is intentional; suppress the
// partial_override warning that NVHPC emits for this pattern.
#ifdef __NVCOMPILER
#pragma diag_suppress partial_override
#endif
class TempestOnlineMap : public OfflineMap
{

  public:
    ///	<summary>
    ///		Generate the metadata associated with the offline map.
    ///	</summary>
    TempestOnlineMap( moab::TempestRemapper* remapper );

    ///	<summary>
    ///		Define a virtual destructor.
    ///	</summary>
    virtual ~TempestOnlineMap();

  public:
    // Input / Output types
    enum DiscretizationType
    {
        DiscretizationType_FV     = 0,
        DiscretizationType_CGLL   = 1,
        DiscretizationType_DGLL   = 2,
        DiscretizationType_PCLOUD = 3
    };

    // Type of limiter
    enum CAASType
    {
        CAAS_NONE           = 0,
        CAAS_GLOBAL         = 1,
        CAAS_LOCAL          = 2,
        CAAS_LOCAL_ADJACENT = 3,
        CAAS_QLT            = 4
    };

    ///	<summary>
    ///		Generate the offline map, given the source and target mesh and discretization details.
    ///     This method generates the mapping between the two meshes based on the overlap and stores
    ///     the result in the SparseMatrix.
    ///	</summary>
    moab::ErrorCode GenerateRemappingWeights( std::string strInputType,
                                              std::string strOutputType,
                                              const GenerateOfflineMapAlgorithmOptions& mapOptions,
                                              const std::string& srcDofTagName = "GLOBAL_ID",
                                              const std::string& tgtDofTagName = "GLOBAL_ID" );

    ///	<summary>
    ///		Generate the metadata associated with the offline map.
    ///	</summary>
    // moab::ErrorCode GenerateMetaData();

    ///	<summary>
    ///		Read the OfflineMap from a NetCDF file.
    ///	</summary>
    moab::ErrorCode ReadParallelMap( const char* strSource,
                                     const std::vector< int >& tgt_dof_ids,
                                     int arearead,
                                     std::vector< double >& areaA,
                                     int& nA,
                                     std::vector< double >& areaB,
                                     int& nB );

    ///	<summary>
    ///		Write the TempestOnlineMap to a parallel NetCDF file.
    ///	</summary>
    moab::ErrorCode WriteParallelMap( const std::string& strTarget,
                                      const std::map< std::string, std::string >& attrMap );

    ///	<summary>
    ///		Scale every row of the map to sum to one (the "normalize" method), summing each row
    ///		in ascending global column order so the result does not depend on the decomposition.
    ///	</summary>
    void NormalizeRows();

    ///	<summary>
    ///		Determine if the map is first-order accurate.
    ///	</summary>
    virtual int IsConsistent( double dTolerance );

    /**
     * @brief Count the target rows that have at least one overlap piece (with an unmasked
     *        source) but no weights: the signature of a coverage cut through a target's
     *        stencil. Reduced over the communicator; the same value on every rank.
     */
    int CountEmptyRowsWithOverlap();

    ///	<summary>
    ///		Determine if the map is conservative.
    ///	</summary>
    virtual int IsConservative( double dTolerance );

    ///	<summary>
    ///		Determine if the map is monotone.
    ///	</summary>
    virtual int IsMonotone( double dTolerance );

    /**
     * @brief Sanity report on the map. On one rank this is OfflineMap::CheckMap. Distributed, the
     *        per-rank report would show partial column sums and local areas, so the three global
     *        checks run instead and every statistic (nnz, DoF ranges, areas, fractions, weight
     *        and row-sum ranges) is reduced to the root -- rows replicated on several sharers
     *        counted once, source DoFs once -- before it is printed there.
     */
    virtual bool CheckMap( bool fCheckConsistency,
                           bool fCheckConservation,
                           bool fCheckMonotonicity,
                           double dNormalTolerance,
                           double dStrictTolerance,
                           double dTotalOverlapArea = 0.0 );

    ///	<summary>
    ///		If we computed the reduction, get the vector representing the source areas for all entities
    /// in the mesh
    ///	</summary>
    const DataArray1D< double >& GetGlobalSourceAreas() const;

    ///	<summary>
    ///		If we computed the reduction, get the vector representing the target areas for all entities
    /// in the mesh
    ///	</summary>
    const DataArray1D< double >& GetGlobalTargetAreas() const;

    ///	<summary>
    ///		Print information and metadata about the remapping weights.
    ///	</summary>
    void PrintMapStatistics();

  private:
    ///	<summary>
    ///		Compute the remapping weights as a permutation matrix that relates DoFs on the source
    /// mesh
    ///     to DoFs on the target mesh.
    ///	</summary>
    moab::ErrorCode LinearRemapNN_MOAB( bool use_GID_matching = false, bool strict_check = false );

    ///	<summary>
    ///		Compute the remapping weights for a FV field defined on the source to a
    ///     FV field defined on the target mesh.
    ///	</summary>
    void LinearRemapFVtoFV_Tempest_MOAB( int nOrder );

    ///	<summary>
    ///		Bilinear FV->FV interpolation on the dual of the source mesh, computed from the
    ///		rank-local coverage mesh with a completeness certificate on every dual face used, so
    ///		the parallel map equals the serial one without replicating the source mesh.
    ///		Weights are TempestRemap's BilinearWeights, called unchanged.
    ///	</summary>
    moab::ErrorCode LinearRemapBilinear_MOAB();

    ///	<summary>
    ///		Integrated bilinear FV->FV: the same certified dual, evaluated at the quadrature
    ///		points of every overlap polygon and accumulated into the target rows.
    ///	</summary>
    moab::ErrorCode LinearRemapIntegratedBilinear_MOAB();

    ///	<summary>
    ///		Decomposition-independent ordering key per coverage source vertex, used to make the
    ///		dual-face walk resolve a point on a dual edge the same way on every rank.
    ///	</summary>
    moab::ErrorCode BuildDualWalkKeys( std::vector< long long >& walkKey );

    ///	<summary>
    ///		Linear FV->FV interpolation on the Delaunay triangulation of source centroids,
    ///		triangulated per cube panel from the rank-local coverage with a circumcircle
    ///		certificate on every triangle used and a GLOBAL_ID rule for co-circular quads, so
    ///		the parallel map equals the serial one without replicating the source mesh.
    ///	</summary>
    moab::ErrorCode LinearRemapDelaunay_MOAB();

    ///	<summary>
    ///		Generate the OfflineMap for linear conserative element-average
    ///		spectral element to element average remapping.
    ///	</summary>
    void LinearRemapSE0_Tempest_MOAB( const DataArray3D< int >& dataGLLNodes,
                                      const DataArray3D< double >& dataGLLJacobian );

    ///	<summary>
    ///		Generate the OfflineMap for cubic conserative element-average
    ///		spectral element to element average remapping.
    ///	</summary>
    void LinearRemapSE4_Tempest_MOAB( const DataArray3D< int >& dataGLLNodes,
                                      const DataArray3D< double >& dataGLLJacobian,
                                      int nMonotoneType,
                                      bool fContinuousIn,
                                      bool fNoConservation,
                                      bool fSparseConstraints );

    ///	<summary>
    ///		Generate the OfflineMap for remapping from finite volumes to finite
    ///		elements.
    ///	</summary>
    void LinearRemapFVtoGLL_MOAB( const DataArray3D< int >& dataGLLNodes,
                                  const DataArray3D< double >& dataGLLJacobian,
                                  const DataArray1D< double >& dataGLLNodalArea,
                                  int nOrder,
                                  int nMonotoneType,
                                  bool fContinuous,
                                  bool fNoConservation );

    ///	<summary>
    ///		Generate the OfflineMap for remapping from finite elements to finite
    ///		elements.
    ///	</summary>
    void LinearRemapGLLtoGLL2_MOAB( const DataArray3D< int >& dataGLLNodesIn,
                                    const DataArray3D< double >& dataGLLJacobianIn,
                                    const DataArray3D< int >& dataGLLNodesOut,
                                    const DataArray3D< double >& dataGLLJacobianOut,
                                    const DataArray1D< double >& dataNodalAreaOut,
                                    int nPin,
                                    int nPout,
                                    int nMonotoneType,
                                    bool fContinuousIn,
                                    bool fContinuousOut,
                                    bool fNoConservation );

    ///	<summary>
    ///		Generate the OfflineMap for remapping from finite elements to finite
    ///		elements (pointwise interpolation).
    ///	</summary>
    void LinearRemapGLLtoGLL2_Pointwise_MOAB( const DataArray3D< int >& dataGLLNodesIn,
                                              const DataArray3D< double >& dataGLLJacobianIn,
                                              const DataArray3D< int >& dataGLLNodesOut,
                                              const DataArray3D< double >& dataGLLJacobianOut,
                                              const DataArray1D< double >& dataNodalAreaOut,
                                              int nPin,
                                              int nPout,
                                              int nMonotoneType,
                                              bool fContinuousIn,
                                              bool fContinuousOut );

    ///	<summary>
    ///		Copy the local matrix from Tempest SparseMatrix representation (ELL)
    ///		to the parallel CSR Eigen Matrix for scalable application of matvec
    ///     needed for projections.
    ///	</summary>
#ifdef MOAB_HAVE_EIGEN3
    void copy_tempest_sparsemat_to_eigen3();
#endif

    ///	<summary>
    ///		Parallel I/O with HDF5 to write out the remapping weights from multiple processors.
    ///	</summary>
    moab::ErrorCode WriteSCRIPMapFile( const std::string& strOutputFile,
                                       const std::map< std::string, std::string >& attrMap );

    ///	<summary>
    ///		Parallel I/O with NetCDF to write out the SCRIP file from multiple processors.
    ///	</summary>
    moab::ErrorCode WriteHDF5MapFile( const std::string& filename );

  public:
    ///	<summary>
    ///	   Store the tag names associated with global DoF ids for source and target meshes to be used for mapping.
    ///   <param name="srcDofTagName">The tag name associated with global DoF ids for the source mesh</param>
    ///   <param name="tgtDofTagName">The tag name associated with global DoF ids for the target mesh</param>
    ///	</summary>
    moab::ErrorCode SetDOFmapTags( const std::string srcDofTagName, const std::string tgtDofTagName );

    ///	<summary>
    ///     @brief Compute the association between the solution tag global DoF numbering and
    ///		the local matrix numbering so that matvec operations can be performed
    ///     consistently.
    ///    <param name="srcType">The discretization type of the source mesh</param>
    ///    <param name="srcOrder">The order of the discretization on the source mesh</param>
    ///    <param name="isSrcContinuous">The continuity of the discretization on the source mesh</param>
    ///    <param name="srcdataGLLNodes">The GLL nodes on the source mesh</param>
    ///    <param name="srcdataGLLNodesSrc">The GLL nodes on the source mesh</param>
    ///    <param name="destType">The discretization type of the destination mesh</param>
    ///    <param name="destOrder">The order of the discretization on the destination mesh</param>
    ///    <param name="isTgtContinuous">The continuity of the discretization on the destination mesh</param>
    ///    <param name="tgtdataGLLNodes">The GLL nodes on the destination mesh</param>
    ///	</summary>
    /**
     * @brief Give every copy of a source cell -- the owned one and every rank's coverage copy --
     *        the single overlap-corrected area accepted for it.
     *
     * The correction (geometric area replaced by the sum of the cell's overlap pieces) is
     * applied to the *coverage* mesh, which is what the kernels read. In serial the coverage
     * mesh and the owned source mesh are the same object, so the map writer -- which reads the
     * owned mesh -- sees the corrected area for free. In parallel they are distinct, and
     * without this step area_a (and frac_a, which divides by it) is written from the
     * uncorrected geometric area, differing from serial in the last bits.
     */
    moab::ErrorCode PropagateCorrectedSourceAreas( const std::vector< char >& corrected );

    /**
     * @brief Dump the per-degree-of-freedom term list of the continuous-GLL nodal area sum,
     *        enabled by MBTEMPEST_DUMP_GLL_ASSEMBLY, for a serial-versus-parallel comparison.
     */
    moab::ErrorCode DumpGLLNodalAssembly( const DataArray3D< int >& dataGLLNodes,
                                          const DataArray3D< double >& dataGLLJacobian );

    /**
     * @brief Nodal areas of a continuous-GLL discretization by direct-stiffness summation over
     *        the elements meeting at each DoF, in ascending element GLOBAL_ID order, exchanged
     *        across ranks so that every sharer holds the complete sum. Replaces
     *        GenerateUniqueJacobian in the map writer; indexed like dataGLLNodes' local DoFs.
     */
    moab::ErrorCode AssembleNodalAreas( Remapper::IntersectionContext ctx,
                                        const DataArray3D< int >& dataGLLNodes,
                                        const DataArray3D< double >& dataGLLJacobian,
                                        const std::vector< unsigned >& gdofmap,
                                        DataArray1D< double >& nodalArea );

    /// How rows of a continuous-GLL target are put together across ranks. Exchange: element
    /// rows are shipped to every rank sharing the DoF and summed there in ascending element
    /// GLOBAL_ID order (GllRowAssembler), so all sharers hold the same complete row; the owner
    /// alone writes it to a file, every sharer applies it locally. Legacy: every rank keeps its
    /// partial rows normalised by its partial nodal area -- kept for A/B comparison only
    /// (mbtempest --gll_assembly legacy, iMOAB MOAB_GLL_ASSEMBLY=legacy).
    enum class GllRowAssembly
    {
        Legacy,
        Exchange
    };
    void SetGllRowAssembly( GllRowAssembly m )
    {
        m_gllAssembly = m;
    }
    GllRowAssembly GetGllRowAssembly() const
    {
        return m_gllAssembly;
    }

    /**
     * @brief Fill the per-piece payload of every ghost overlap piece (vecTargetFaceIx < 0) with
     *        the values its target's owner computed. payload has L doubles per overlap face;
     *        entries of local pieces are read, entries of ghost pieces are written.
     */
    moab::ErrorCode ExchangeGhostPiecePayload( int L, std::vector< double >& payload );

    /**
     * @brief Assemble the staged piece terms (add_row_piece) onto the row DoFs listed in
     *        rowGdofOfLocal (each term already divided by the nodal area) and write every local
     *        row -- owned or not, all sharers receive the same assembled row -- into the
     *        TempestRemap sparse matrix, before the Eigen matrix is built from it. Sets
     *        m_rowOwned (the writer's emission mask) and runs ExtendCoverageForAssembledRows().
     */
    moab::ErrorCode EmitAssembledGllRows( GllRowAssembler& asmb, const std::vector< unsigned >& rowGdofOfLocal );

    /**
     * @brief Complete nodal areas of the coverage source DoFs of a continuous-GLL source: the
     *        direct-stiffness sum over every element meeting at each node, fed from the coverage
     *        and the owned element sets of all ranks. Indexed like dataGLLNodesCov's local DoFs.
     */
    moab::ErrorCode AssembleCoverageNodalAreas( const DataArray3D< int >& dataGLLNodesCov,
                                                const DataArray3D< double >& dataGLLJacobianCov,
                                                const DataArray3D< int >& dataGLLNodesOwned,
                                                const DataArray3D< double >& dataGLLJacobianOwned,
                                                DataArray1D< double >& covNodalArea );

    /**
     * @brief GLL node coordinates for the map file, with the position of a node shared by
     *        several elements taken from the last writer in TempestRemap's (i, j, k) loop order
     *        -- on every rank, through the shared-DoF directory -- so the value equals the
     *        serial native one and does not depend on which elements a rank holds. Hides
     *        OfflineMap::InitializeCoordinatesFromMeshFE; vertex arrays are the base class's.
     */
    void InitializeCoordinatesFromMeshFE( const Mesh& mesh,
                                          int nP,
                                          const DataArray3D< int >& dataGLLnodes,
                                          DataArray1D< double >& dCenterLon,
                                          DataArray1D< double >& dCenterLat,
                                          DataArray2D< double >& dVertexLon,
                                          DataArray2D< double >& dVertexLat );

    /**
     * @brief Check the number of distinct global DoFs of a GLL side against its closed form:
     *        F*nP^2 for a discontinuous space; F*(nP-1)^2 + 2 for a continuous space on a
     *        closed all-quadrilateral mesh (V + E(nP-2) + F(nP-2)^2 with V = F+2, E = 2F).
     */
    moab::ErrorCode CheckGllDofCounts( DiscretizationType srcType, DiscretizationType tgtType );

    moab::ErrorCode SetDOFmapAssociation( DiscretizationType srcType,
                                          int srcOrder,
                                          bool isSrcContinuous,
                                          DataArray3D< int >* srcdataGLLNodes,
                                          DataArray3D< int >* srcdataGLLNodesSrc,
                                          DiscretizationType destType,
                                          int destOrder,
                                          bool isTgtContinuous,
                                          DataArray3D< int >* tgtdataGLLNodes );

    ///	<summary>
    /// @brief ApplyBoundsLimiting - Apply bounds limiting to the data field
    /// @param dataInDouble - input data field
    /// @param dataOutDouble - output data field
    /// @param caasType - type of limiter
    /// @param caasIteration - iteration number of limiter
    /// @return - pair of mass defect pre and post limiter application
    ///	</summary>
    std::pair< double, double > ApplyBoundsLimiting( std::vector< double >& dataInDouble,
                                                     std::vector< double >& dataOutDouble,
                                                     CAASType caasType = CAAS_GLOBAL,
                                                     int caasIteration = 0,
                                                     double mismatch   = 0.0 );

    /// @brief
    /// @param vecAdjFaces
    /// @param nrings
    /// @param entities
    /// @param useMOABAdjacencies
    /// @param trMesh
    /// @return
    void ComputeAdjacencyRelations( std::vector< std::unordered_set< int > >& vecAdjFaces,
                                    int nrings,
                                    Remapper::IntersectionContext ctx,
                                    bool useMOABAdjacencies = true,
                                    Mesh* trMesh            = nullptr );

#ifdef MOAB_HAVE_EIGEN3

    typedef Eigen::Matrix< double, 1, Eigen::Dynamic > WeightDRowVector;
    typedef Eigen::Matrix< double, Eigen::Dynamic, 1 > WeightDColVector;
    typedef Eigen::SparseVector< double > WeightSVector;
    typedef Eigen::SparseMatrix< double, Eigen::RowMajor > WeightRMatrix;
    typedef Eigen::SparseMatrix< double, Eigen::ColMajor > WeightCMatrix;

    typedef WeightDRowVector WeightRowVector;
    typedef WeightDColVector WeightColVector;
    typedef WeightRMatrix WeightMatrix;

    ///	<summary>
    ///		Get the raw reference to the Eigen weight matrix representing the projection from source to
    /// destination mesh.
    ///	</summary>
    WeightMatrix& GetWeightMatrix();

    ///	<summary>
    ///		Get the row vector that is amenable for application of A*x operation.
    ///	</summary>
    WeightRowVector& GetRowVector();

    ///	<summary>
    ///		Get the column vector that is amenable for application of A^T*x operation.
    ///	</summary>
    WeightColVector& GetColVector();

#endif

    ///	<summary>
    ///		Get the number of total Degrees-Of-Freedom defined on the source mesh.
    ///	</summary>
    int GetSourceGlobalNDofs();

    ///	<summary>
    ///		Get the number of total Degrees-Of-Freedom defined on the destination mesh.
    ///	</summary>
    int GetDestinationGlobalNDofs();

    ///	<summary>
    ///		Get the number of local Degrees-Of-Freedom defined on the source mesh.
    ///	</summary>
    int GetSourceLocalNDofs();

    ///	<summary>
    ///		Get the number of local Degrees-Of-Freedom defined on the destination mesh.
    ///	</summary>
    int GetDestinationLocalNDofs();

    ///	<summary>
    ///		Get the number of Degrees-Of-Freedom per element on the source mesh.
    ///	</summary>
    int GetSourceNDofsPerElement();

    ///	<summary>
    ///		Get the number of Degrees-Of-Freedom per element on the destination mesh.
    ///	</summary>
    int GetDestinationNDofsPerElement();

    /// <summary>
    ///     Set the number of Degrees-Of-Freedom per element on the source mesh.
    /// </summary>
    void SetSourceNDofsPerElement( int ns );

    /// <summary>
    ///     Get the number of Degrees-Of-Freedom per element on the destination mesh.
    /// </summary>
    void SetDestinationNDofsPerElement( int nt );

    ///	<summary>
    ///		Get the global Degrees-Of-Freedom ID on the destination mesh.
    ///	</summary>
    int GetRowGlobalDoF( int localID ) const;

    /// <summary>
    ///     Get the index of globaRowDoF.
    /// </summary>
    inline int GetIndexOfRowGlobalDoF( int globalRowDoF ) const;

    ///	<summary>
    ///		Get the global Degrees-Of-Freedom ID on the source mesh.
    ///	</summary>
    int GetColGlobalDoF( int localID ) const;

    /// <summary>
    ///     Get the index of globaColDoF.
    /// </summary>
    inline int GetIndexOfColGlobalDoF( int globalColDoF ) const;

    ///	<summary>
    ///		Apply the weight matrix onto the source vector (tag) provided as input, and return the
    /// column vector (solution projection) in a tag, after the map application
    ///     Compute:        \p tgtVals = A(S->T) * \note Source values, or
    ///     if (transpose)  \p tgtVals = [A(T->S)]^T * \note Source values
    ///	</summary>
    moab::ErrorCode ApplyWeights( moab::Tag srcSolutionTag,
                                  moab::Tag tgtSolutionTag,
                                  bool transpose            = false,
                                  CAASType caasType         = CAAS_NONE,
                                  double default_projection = 0.0 );

    ///	<summary>
    ///		Apply the high-order weight matrix onto the source vector (tag), and then enforce
    ///     bounds computed from the stencil of a separate low-order weight map using the
    ///     Clip-And-Assert-Sum (CAAS) algorithm. This implements the dual-map nonlinear
    ///     remapping pattern used in E3SM coupling.
    ///     \p loWeightMap provides the low-order (monotone) map whose per-row stencil defines
    ///     the min/max bounds. The CAAS filter clips the high-order result to those bounds
    ///     and redistributes mass proportionally to maintain conservation.
    ///	</summary>
    moab::ErrorCode ApplyWeightsWithDualMap( moab::Tag srcSolutionTag,
                                             moab::Tag tgtSolutionTag,
                                             TempestOnlineMap* loWeightMap,
                                             CAASType caasType = CAAS_LOCAL );

    /// All fields of one call at once: the same per-field results as calling the one-field form for
    /// each field, with the field-independent work and the reductions shared (4 collectives a call).
    moab::ErrorCode ApplyWeightsWithDualMap( const std::vector< moab::Tag >& srcSolutionTags,
                                             const std::vector< moab::Tag >& tgtSolutionTags,
                                             TempestOnlineMap* loWeightMap,
                                             CAASType caasType );

    ///	<summary>
    ///		Apply the weight matrix onto N source tags at once (sparse matrix times dense block)
    ///     and write N target tags. Each field's result is bit-for-bit identical to a call of
    ///     ApplyWeights(srcTag, tgtTag) because both read the same forward-apply plan (every row
    ///     in ascending global column id) with the same per-row accumulation. Forward application
    ///     only (no transpose), no CAAS.
    ///	</summary>
    /// Forward application to several vectors at once; per field bit-for-bit ApplyWeights( src[f], tgt[f], false )
    moab::ErrorCode ApplyWeightsBatched( const std::vector< std::vector< double > >& src,
                                         std::vector< std::vector< double > >& tgt );

    moab::ErrorCode ApplyWeights( const std::vector< moab::Tag >& srcSolutionTags,
                                  const std::vector< moab::Tag >& tgtSolutionTags,
                                  double default_projection = 0.0 );

    typedef double ( *sample_function )( double, double );

    /// <summary>
    ///     Define an analytical solution over the given (source or target) mesh, as specificed in
    ///     the context. This routine will define a tag that is compatible with the specified
    ///     discretization method type and order and sample the solution exactly using the
    ///     analytical function provided by the user.
    /// </summary>
    moab::ErrorCode DefineAnalyticalSolution( moab::Tag& exactSolnTag,
                                              const std::string& solnName,
                                              Remapper::IntersectionContext ctx,
                                              sample_function testFunction,
                                              moab::Tag* clonedSolnTag  = NULL,
                                              std::string cloneSolnName = "" );

    /// <summary>
    ///     Compute the error between a sampled (exact) solution and a projected solution in various
    ///     error norms.
    /// </summary>
    moab::ErrorCode ComputeMetrics( Remapper::IntersectionContext ctx,
                                    moab::Tag& exactTag,
                                    moab::Tag& approxTag,
                                    std::map< std::string, double >& metrics,
                                    bool verbose = true );

    moab::ErrorCode fill_col_ids( std::vector< int >& ids_of_interest )
    {
        ids_of_interest.reserve( col_gdofmap.size() );
        // need to add 1
        for( auto it = col_gdofmap.begin(); it != col_gdofmap.end(); it++ )
            ids_of_interest.push_back( *it + 1 );
        return moab::MB_SUCCESS;
    }

    moab::ErrorCode set_col_dc_dofs( std::vector< int >& values_entities );

    moab::ErrorCode set_row_dc_dofs( std::vector< int >& values_entities );

    /// Global number of source DoFs declared by the map file (n_a), or -1 if unknown.
    int GlobalSourceDofCount() const { return m_nTotDofs_SrcGlobal; }

    /// Count weight-matrix columns that the migrated coverage did not supply
    /// (i.e. no covering cell maps to them). For offline file maps this equals
    /// the set of source DoFs the map references but that are absent from the
    /// source mesh. Returns the count and, in first_absent_gid, one example
    /// 1-based source GID (or -1 if none).
    int CountAbsentColumns( int& first_absent_gid ) const;

    /// Zero the weights of columns the migrated coverage did not supply, then
    /// compact the matrix. Use ONLY for columns proven globally absent (masked
    /// source grid): the projection already treats them as zero-source, so this
    /// is a BfB-safe drop that lets the dual-map CAAS bounds check skip them
    /// instead of aborting. Returns the number of columns dropped.
    int DropAbsentColumns();

    // hack
    void SetMeshInput( Mesh* imesh )
    {
        m_meshInput = imesh;
    };

    /// Read-only access to the matrix-row -> matrix-col DOF index maps. Used
    /// by callers (e.g. iMOAB diagnostic helpers) that need to translate
    /// matrix indices back into source/target tag-vector indices.
    const std::vector< int >& GetRowDofMap() const { return row_dtoc_dofmap; }
    const std::vector< int >& GetColDofMap() const { return col_dtoc_dofmap; }

  private:
    template < typename SparseMatrixType >
    void serializeSparseMatrix( const SparseMatrixType& mat, const std::string& filename );

    void setup_sizes_dimensions();

    void CAASLimiter( std::vector< double >& dataCorrectedField,
                      std::vector< double >& dataLowerBound,
                      std::vector< double >& dataUpperBound,
                      double& dMass );
    double QLTLimiter( int caasIteration,
                       std::vector< double >& dataCorrectedField,
                       std::vector< double >& dataLowerBound,
                       std::vector< double >& dataUpperBound,
                       std::vector< double >& dMassDefect );

    ///	<summary>
    ///		Apply the weight matrix onto the source vector provided as input, and return the column
    /// vector (solution projection) after the map application
    ///     Compute:        \p tgtVals = A(S->T) * \note Source values, or
    ///     if (transpose)  \p tgtVals = [A(T->S)]^T * \note Source values
    ///	</summary>
    moab::ErrorCode ApplyWeights( std::vector< double >& srcVals,
                                  std::vector< double >& tgtVals,
                                  bool transpose = false );

    ///	<summary>
    ///		Replace the centres of the FV sides by the SCRIP centres the meshes carry as
    ///     GRID_CENTER_LON/LAT tags, if every rank has them. Collective.
    ///	</summary>
    moab::ErrorCode use_tagged_centres( DataArray1D< double >& dSourceCenterLon,
                                        DataArray1D< double >& dSourceCenterLat,
                                        DataArray1D< double >& dTargetCenterLon,
                                        DataArray1D< double >& dTargetCenterLat );

#ifdef MOAB_HAVE_MPI
    int rearrange_arrays_by_dofs( const std::vector< unsigned int >& gdofmap,
                                  DataArray1D< double >& vecFaceArea,
                                  DataArray1D< double >& dCenterLon,
                                  DataArray1D< double >& dCenterLat,
                                  DataArray2D< double >& dVertexLat,
                                  DataArray2D< double >& dVertexLon,
                                  std::vector< int >& masks,
                                  unsigned& N,  // this will be output too now
                                  int nv,
                                  int& maxdof );
#endif

    ///	<summary>
    ///		The fundamental remapping operator object.
    ///	</summary>
    moab::TempestRemapper* m_remapper;

#ifdef MOAB_HAVE_EIGEN3

    int num_rows, num_cols;
    WeightMatrix m_weightMatrix;
    WeightRowVector m_rowVector;
    WeightColVector m_colVector;
    // Batched (sparse times dense) application. The kernel reads either the forward-apply plan
    // (m_applyRowPtr/Col/Val) itself or, when the natural row order gathers X incoherently, a copy
    // of it in the remapper's shared dof reordering (rows permuted, columns relabelled, every
    // row's entry order unchanged).
    struct ReorderedWeights
    {
        unsigned long planGen = 0;  // m_applyPlanGen of the plan this view was built from
        bool permuted         = false;
        std::vector< WeightMatrix::StorageIndex > outer, inner;
        std::vector< double > vals;
        std::vector< int > colmap, rowmap;  // local entity -> relabelled column / permuted row
    };
    ReorderedWeights m_reordered;
    std::vector< double > m_spmmX, m_spmmY, m_spmmScratch;  // scratch, sized on first use
    moab::ErrorCode PrepareBatchedApply();

#endif

    ///	<summary>
    ///		The reference to the moab::Core object that contains source/target and overlap sets.
    ///	</summary>
    moab::Interface* m_interface;

#ifdef MOAB_HAVE_MPI
    ///	<summary>
    ///		The reference to the parallel communicator object used by the Core object.
    ///	</summary>
    moab::ParallelComm* m_pcomm;
#endif

    ///	<summary>
    ///		The original tag data and local to global DoF mapping to associate matrix values to
    /// solution 	<summary>
    moab::Tag m_dofTagSrc, m_dofTagDest;
    std::vector< unsigned > row_gdofmap, col_gdofmap, srccol_gdofmap;

    // make it int, because it can be -1 in new logic
    std::vector< int > row_dtoc_dofmap, col_dtoc_dofmap, srccol_dtoc_dofmap;
    /// Per local row DoF: 1 if this rank owns the row (emits it). Empty means every row is
    /// owned, which is the case for every target that is not assembled across ranks.
    std::vector< char > m_rowOwned;
    /// A row assembled across ranks sits on every sharer of its node; only its owner writes it
    /// to a file or counts it in a global check. Rows of any other map are all "emitted".
    bool IsRowEmitted( int row ) const
    {
        return m_rowOwned.empty() || (size_t)row >= m_rowOwned.size() || m_rowOwned[row];
    }
    /// Number of matrix entries in emitted rows (the file's local nnz).
    int NumEmittedNonZeros() const
    {
        if( m_rowOwned.empty() ) return (int)m_weightMatrix.nonZeros();
        int n = 0;
        for( int r = 0; r < m_weightMatrix.outerSize(); ++r )
            if( IsRowEmitted( r ) )
                for( WeightMatrix::InnerIterator it( m_weightMatrix, r ); it; ++it ) ++n;
        return n;
    }
    GllRowAssembly m_gllAssembly = GllRowAssembly::Legacy;

    /* Exchange-mode bookkeeping (set by EmitAssembledGllRows). An assembled row of a shared
     * node can reference source DoFs this rank never had in coverage -- they were contributed by
     * a neighbour's element. They are appended as matrix columns
     * [m_nTotDofs_SrcCov, m_nTotDofs_SrcCov + m_nColsAppended); the writer keeps that view.
     * For the apply, ExtendCoverageForAssembledRows() migrates the source cells carrying those
     * DoFs into this rank's coverage set once, so their values arrive with every other coverage
     * value (the coupler's coverage comm graph, or the analytic definition in mbtempest) and
     * the product is purely local. */
    int m_nColsAppended = 0;
    std::map< int, int > m_appColOfGid;  // appended source DoF gid -> matrix column

    /**
     * @brief Collective, once after EmitAssembledGllRows: fetch the source cells behind the
     *        appended columns from a rank that holds them, add them to the coverage set and to
     *        the ordered coverage entity list (after the original coverage), and extend
     *        col_dtoc_dofmap so a tag read over that list feeds the appended columns. Bumps the
     *        remapper's coverage generation.
     */
    moab::ErrorCode ExtendCoverageForAssembledRows();

    /* Forward-apply plan: every row's entries in ascending GLOBAL column id, so the product is
     * summed in the same order on every rank and in serial (local column numbering differs
     * between decompositions; coverage order and appended columns are two examples). Built
     * lazily from m_weightMatrix on the first apply after the matrix was (re)filled. */
    std::vector< int > m_applyRowPtr, m_applyCol;
    std::vector< double > m_applyVal;
    bool m_applyPlanStale        = true;
    unsigned long m_applyPlanGen = 0;  // bumped by every BuildApplyPlan; keys derived views
    void InvalidateApplyPlan()
    {
        m_applyPlanStale = true;
    }
    void BuildApplyPlan();

    std::map< int, int > rowMap, colMap;
    int m_input_order, m_output_order;

    DataArray3D< int > dataGLLNodesSrc, dataGLLNodesSrcCov, dataGLLNodesDest;
    DiscretizationType m_srcDiscType, m_destDiscType;
    int m_nTotDofs_Src, m_nTotDofs_SrcCov, m_nTotDofs_Dest;
    // Global number of source DoFs declared by the map file (n_a). Unlike
    // m_nTotDofs_Src (which ReadParallelMap collapses to the local covered
    // count), this is preserved so the migration can compare the map's source
    // space against the actual (possibly masked) source mesh. -1 if unset.
    int m_nTotDofs_SrcGlobal;

    // Key details about the current map
    int m_nDofsPEl_Src, m_nDofsPEl_Dest;
    DiscretizationType m_eInputType, m_eOutputType;
    bool m_bConserved;
    /// fNoBubble the weights were generated with; the writer regenerates GLL metadata and must
    /// use the same value or area_a/area_b describe a different quadrature than the weights.
    bool m_bNoBubble = false;
    int m_iMonotonicity;

    Mesh* m_meshInput;
    Mesh* m_meshInputCov;
    Mesh* m_meshOutput;
    Mesh* m_meshOverlap;

    bool is_parallel, is_root;
    int rank, size;

    /// <summary>
    ///     Validate an apply-time context in which this rank owns no coverage source elements
    ///     and/or no target elements, before any tag I/O is attempted on the empty list.
    ///     Returns MB_FAILURE (with a diagnostic) when the emptiness is provably inconsistent
    ///     with the local weight matrix, and MB_SUCCESS when there is genuinely nothing to do.
    /// </summary>
    moab::ErrorCode CheckEmptyApplyContext( size_t nCovSrcEnts, size_t nTgtEnts, const char* caller );

    /* The entities a forward apply reads (covering source) or writes (target), in the order the
     * dof maps (col_dtoc_dofmap / row_dtoc_dofmap) index: the remapper's ordered cell list, which
     * includes coverage cells appended out of handle order, or its vertex Range for a point cloud
     * (Range order is the order the point-cloud dof maps were built in). A non-owning view:
     * nothing is copied, so it is valid only while the remapper's lists are unchanged. */
    struct ApplyEntities
    {
        const std::vector< moab::EntityHandle >* cells = nullptr;
        const moab::Range* vertices                    = nullptr;
        size_t nEntities                               = 0;
        size_t nValues                                 = 0;  // per field: entities x dofs per entity

        // Fast path for cells: when the remapper's cell Range holds exactly the ordered cells, a tag
        // is read and written through the Range (contiguous runs, no per-handle lookup) and
        // gathered into / scattered from the ordered layout: cell i sits at rangePos[i] in the
        // Range. Only values move, so the result is the same as the per-handle path.
        const moab::Range* cellRange      = nullptr;
        const std::vector< int >* rangePos = nullptr;
        std::vector< double >* scratch    = nullptr;

        // perEntity: values per entity in the tag; 0 means the apply layout (nValues / nEntities)
        moab::ErrorCode get( moab::Interface* mb, moab::Tag tag, double* values, size_t perEntity = 0 ) const
        {
            if( !nEntities ) return moab::MB_SUCCESS;
            if( vertices ) return mb->tag_get_data( tag, *vertices, values );
            if( !rangePos ) return mb->tag_get_data( tag, cells->data(), nEntities, values );
            const size_t len = perEntity ? perEntity : nValues / nEntities;  // values per cell
            scratch->resize( nEntities * len );
            moab::ErrorCode rval = mb->tag_get_data( tag, *cellRange, scratch->data() );
            if( moab::MB_SUCCESS != rval ) return rval;
            const double* src = scratch->data();
            const int* pos    = rangePos->data();
            for( size_t i = 0; i < nEntities; ++i )
                for( size_t k = 0; k < len; ++k )
                    values[i * len + k] = src[(size_t)pos[i] * len + k];
            return moab::MB_SUCCESS;
        }
        moab::ErrorCode set( moab::Interface* mb, moab::Tag tag, const double* values, size_t perEntity = 0 ) const
        {
            if( !nEntities ) return moab::MB_SUCCESS;
            if( vertices ) return mb->tag_set_data( tag, *vertices, values );
            if( !rangePos ) return mb->tag_set_data( tag, cells->data(), nEntities, values );
            const size_t len = perEntity ? perEntity : nValues / nEntities;
            scratch->resize( nEntities * len );
            double* dst    = scratch->data();
            const int* pos = rangePos->data();
            for( size_t i = 0; i < nEntities; ++i )
                for( size_t k = 0; k < len; ++k )
                    dst[(size_t)pos[i] * len + k] = values[i * len + k];
            return mb->tag_set_data( tag, *cellRange, dst );
        }
    };
    ApplyEntities GetApplyEntities( moab::Remapper::IntersectionContext ctx ) const;
    // Per side (0 covering source, 1 target): position of each ordered cell in the remapper's cell
    // Range, revalidated against both lists on every use (see GetApplyEntities)
    struct RangeOrder
    {
        std::vector< moab::EntityHandle > rangeHandles;  // the Range, as a vector, when last built
        std::vector< int > pos;                           // pos[i]: index of ordered cell i in the Range
        bool usable = false;
    };
    mutable RangeOrder m_rangeOrder[2];
    mutable std::vector< double > m_tagScratch[2];

    // Work arrays of the dual-map CAAS apply (ApplyWeightsWithDualMap), kept across calls so a
    // coupling step does not allocate and first-touch them again; they only grow (to the largest
    // call seen) and are freed with the map. Every call rewrites, or explicitly re-initializes,
    // each entry it reads, so the results do not depend on an earlier call.
    struct CaasWorkspace
    {
        std::vector< std::vector< double > > solS, solT, yLow, lo, hi, caasFields;
        std::vector< double > xv, srcNorm8wt, mappedNorm8wt, srcOnes, tgtAreas, areamVals;
        std::vector< char > skip;
    };
    CaasWorkspace m_caas;

    // The high-order stencil of the dual-map CAAS bounds (source indices of each target dof's
    // nonzero weights, in stored order), the row ownership, and the first unresolvable entry, if
    // any. They depend only on the map and the dof numbering, so they are built on the first CAAS
    // call and reused while the key (apply-plan generation, sizes, dof maps) is unchanged; the key
    // is compared in full on every call.
    struct CaasStencil
    {
        bool built            = false;
        unsigned long planGen = 0;
        size_t nSource = 0, nTarget = 0;
        std::vector< int > rowDtoc, colDtoc;
        std::vector< unsigned > rowGdof;
        std::vector< int > ptr, idx, rowGids;
        std::vector< char > row;  // the target dof has a valid matrix row
        int err = 0, firstRowG = -1, firstMc = -1, firstKind = 0;
        double firstWgt = 0.0;
    };
    CaasStencil m_caasStencil;

    /// Limits the empty-partition notice to one line per rank per map instance.
    bool m_warnedEmptyApply = false;
};
#ifdef __NVCOMPILER
#pragma diag_default partial_override
#endif

///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetRowGlobalDoF( int localRowID ) const
{
    return row_gdofmap[localRowID];
}

inline int moab::TempestOnlineMap::GetIndexOfRowGlobalDoF( int globalRowDoF ) const /* 0 based */
{
    return globalRowDoF + 1;
}
///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetColGlobalDoF( int localColID ) const
{
    return col_gdofmap[localColID];
}

inline int moab::TempestOnlineMap::GetIndexOfColGlobalDoF( int globalColDoF ) const /* 0 based */
{
    return globalColDoF + 1;  // temporary
}
///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetSourceNDofsPerElement()
{
    return m_nDofsPEl_Src;
}

///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetDestinationNDofsPerElement()
{
    return m_nDofsPEl_Dest;
}

// setters for m_nDofsPEl_Src, m_nDofsPEl_Dest
inline void moab::TempestOnlineMap::SetSourceNDofsPerElement( int ns )
{
    m_nDofsPEl_Src = ns;
}

inline void moab::TempestOnlineMap::SetDestinationNDofsPerElement( int nt )
{
    m_nDofsPEl_Dest = nt;
}

///////////////////////////////////////////////////////////////////////////////
#ifdef MOAB_HAVE_EIGEN3

inline int moab::TempestOnlineMap::GetSourceGlobalNDofs()
{
    return m_weightMatrix.cols();  // return the global number of rows from the weight matrix
}

// ///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetDestinationGlobalNDofs()
{
    return m_weightMatrix.rows();  // return the global number of columns from the weight matrix
}

///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetSourceLocalNDofs()
{
    return m_weightMatrix.cols();  // return the local number of rows from the weight matrix
}

///////////////////////////////////////////////////////////////////////////////

inline int moab::TempestOnlineMap::GetDestinationLocalNDofs()
{
    return m_weightMatrix.rows();  // return the local number of columns from the weight matrix
}

///////////////////////////////////////////////////////////////////////////////

inline moab::TempestOnlineMap::WeightMatrix& moab::TempestOnlineMap::GetWeightMatrix()
{
    assert( m_weightMatrix.rows() != 0 && m_weightMatrix.cols() != 0 );
    return m_weightMatrix;
}

///////////////////////////////////////////////////////////////////////////////

inline moab::TempestOnlineMap::WeightRowVector& moab::TempestOnlineMap::GetRowVector()
{
    assert( m_rowVector.size() != 0 );
    return m_rowVector;
}

///////////////////////////////////////////////////////////////////////////////

inline moab::TempestOnlineMap::WeightColVector& moab::TempestOnlineMap::GetColVector()
{
    assert( m_colVector.size() != 0 );
    return m_colVector;
}

///////////////////////////////////////////////////////////////////////////////

#endif

}  // namespace moab

#endif
