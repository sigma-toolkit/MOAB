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
#include "moab/Remapping/MimeticEdgeMap.hpp"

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
    ///		Generate the H(div)-conforming mimetic edge-flux map between the covering source
    ///     mesh and target mesh, using MOAB's native Intx2MeshEdges intersection pipeline
    ///     directly -- this entry point does NOT use TempestRemap's own Mesh/OverlapMesh
    ///     ComputeOverlapMesh pipeline (m_meshOverlap, vecFaceArea, etc.) at all, and must not
    ///     be preceded by a call to ComputeOverlapMesh for the same source/target pair: it
    ///     computes its own single intersection pass, both for the target-edge decomposition
    ///     and the target-cell divergence integrals, avoiding a second,
    ///     redundant geometric intersection computation.
    ///
    ///     Preconditions: m_remapper->ConstructCoveringSet(..., include_edges=true) must
    ///     already have been called (so the covering source meshset carries migrated explicit
    ///     edges), and both the covering source meshset and target meshset must have explicit
    ///     1D edges with a positive, unique srcDofTagName/tgtDofTagName value and spherical
    ///     vertex coordinates on the unit sphere (radius 1.0 -- the same assumption every
    ///     other function in MimeticEdgeMap.hpp makes).
    ///
    ///     closedSphereTarget selects whether the target-cell divergence right-hand side is
    ///     projected onto the range of A*A^T before the conforming solve
    ///     (project_singular_component_compatibility). The projection mean-centers only the
    ///     closed (singular) components of the target-cell graph and leaves open ones alone, so
    ///     true is safe for a regional/open target mesh as well: a self-map on an open mesh
    ///     stays exactly the identity. Pass false only to require the divergence data to be
    ///     consistent on every closed component instead of repairing it.
    ///
    ///     Partial coverage: the source need not cover the target. Only target cells the
    ///     source covers completely are constrained, so the map is exactly conservative on
    ///     them. Every target edge gets a row: edges of covered cells are corrected as usual,
    ///     edges the source covers only partly carry the raw transfer over their covered
    ///     stretches (not divided by the fraction), and uncovered edges get an empty row. The
    ///     covered length fraction of every source and target edge is available from
    ///     GetMimeticSourceEdgeFractions /
    ///     GetMimeticTargetEdgeFractions and is also stored on the edges in the dense double tag
    ///     MIMETIC_COVERAGE_FRACTION. Target cells carry their covered area fraction in the
    ///     same tag, exactly 1 only for the constrained cells. Fails only if no target cell is
    ///     covered completely.
    ///
    ///     coastline treats the source domain's boundary as a no-flux wall (a coastline): the
    ///     source rim edges are dropped from the map, since their DOFs are zero by assumption,
    ///     and every target cell with at least one covered edge is constrained, so partly
    ///     covered cells conserve the source divergence over their covered part as well.
    ///     Uncovered target edges keep empty rows, and on a closed constrained region the
    ///     constraints are compatible column by column. Source data with flux through the rim
    ///     is not conserved in this mode. Serial only; fails if no target edge is covered.
    ///     mbtempest selects it with `--method mimetic_coastline`.
    ///
    ///     truncationTolerance is the relative per-column truncation of the materialized
    ///     conforming map (ConformingMapOptions::relative_truncation_tolerance): entries below
    ///     truncationTolerance * max|column| are dropped and the kept entries re-projected onto
    ///     the exact per-cell divergence constraint. 0 is lossless, but a lossless map is dense
    ///     (the Schur correction fills every column) and is rejected beyond the 32-bit index
    ///     limit; the default is the measured production value.
    ///
    ///     basis selects the per-cell source reconstruction (moab::MimeticEdgeBasis). The
    ///     default is the harmonic basis. MIMETIC_WACHSPRESS_BASIS uses Wachspress Whitney
    ///     forms with great circle edge traces, whose raw map already meets the divergence
    ///     constraint to round-off on fully covered cells, so the conforming projection
    ///     changes it only by round-off (ConformingMapDiagnostics::max_projection_correction).
    ///     It requires strictly convex source cells in their gnomonic charts.
    ///     MIMETIC_CONFORMING_HARMONIC_BASIS averages the harmonic edge traces of neighbouring
    ///     cells, with the same effect on the raw map and the same convexity requirement. On
    ///     more than one rank it fails if a used covering cell lacks an edge neighbour that the
    ///     source mesh has. An edge on the source mesh boundary, like a coastline, is told from
    ///     a missing neighbour by asking all ranks. Call ConstructCoveringSet with
    ///     nb_ghost_layers >= 1: the gnomonic coverage path, which that turns off, can miss a
    ///     neighbour across a cube face. Also pass truncationTolerance <= 1e-12. Truncation is
    ///     relative to the part of a column on the rank, so a larger value drops different
    ///     entries on the two ranks that share a target edge. The raw map is sparse without it.
    ///
    ///     bitForBit builds a map whose every entry is the same in every bit on any number of
    ///     ranks. The raw map is assembled in GLOBAL_ID order (`id_ordered` of
    ///     moab::assemble_raw_unique_edge_map) and used as it is, without the conforming
    ///     projection or truncation, so truncationTolerance is ignored. It needs a conforming basis
    ///     (MIMETIC_WACHSPRESS_BASIS or MIMETIC_CONFORMING_HARMONIC_BASIS), whose raw map
    ///     already meets the divergence constraint, and that is checked rather than corrected:
    ///     the call fails if a constrained cell misses it by more than 1e-10. It does not support
    ///     coastline mode. The source mesh may be regional or have holes, like an ocean mesh. The
    ///     overlap mesh comes from the kd tree search, because the advancing front misses pieces
    ///     of the source that a gap divides within one target cell. With a target that covers the
    ///     sphere, the call fails if the overlap mesh misses part of the source area; with any other
    ///     target this can't be checked. On more than one rank it also
    ///     fails if a target edge lies along a source edge whose other cell is missing from the
    ///     covering mesh, or if two ranks have different rows for an edge they share, so build
    ///     the covering mesh with nb_ghost_layers >= 1.
    ///     The result also depends on every rank reading the same coordinates, connectivity and
    ///     GLOBAL_IDs, and on one compiler and instruction set.
    ///
    ///     An error on one rank is returned on all of them, so call this on every rank.
    ///
    ///     Known limitation: without bitForBit this does not handle a distributed target mesh whose
    ///     edges are shared across ranks (see MimeticEdgeMap.hpp's route_and_deduplicate_edge_map
    ///     and solve_hdiv_conforming_projection's own documented limitation); it is correct for
    ///     a serial run or a target mesh with no rank-shared edges.
    ///	</summary>
    moab::ErrorCode GenerateMimeticEdgeWeights( double areaTolerance        = 5.0e-12,
                                                bool closedSphereTarget    = true,
                                                const std::string& srcDofTagName = "GLOBAL_ID",
                                                const std::string& tgtDofTagName = "GLOBAL_ID",
                                                double truncationTolerance = moab::MIMETIC_DEFAULT_TRUNCATION_TOLERANCE,
                                                bool coastline             = false,
                                                moab::MimeticEdgeBasis basis = moab::MIMETIC_HARMONIC_BASIS,
                                                bool bitForBit               = false );

    ///	<summary>
    ///		Apply the materialized mimetic H(div)-conforming map built by
    ///     GenerateMimeticEdgeWeights, transferring directed edge-flux data from
    ///     srcSolutionTag (read off the covering source mesh's explicit MBEDGE entities) to
    ///     tgtSolutionTag (written to the target mesh's explicit MBEDGE entities). Mirrors
    ///     ApplyWeights(Tag, Tag, ...)'s tag-driven read/apply/write pattern, but for edge DOFs
    ///     instead of cell DOFs. Fails with MB_FAILURE if GenerateMimeticEdgeWeights has not
    ///     been called successfully first.
    ///	</summary>
    moab::ErrorCode ApplyMimeticEdgeWeights( moab::Tag srcSolutionTag, moab::Tag tgtSolutionTag );

    /// Read-only access to the materialized mimetic map built by
    /// GenerateMimeticEdgeWeights, for diagnostics/testing. Empty/default-constructed if
    /// GenerateMimeticEdgeWeights has not been called successfully.
    const moab::MaterializedConformingMap& GetMimeticEdgeMap() const { return m_mimeticEdgeMap; }

    /// Covered length fraction, in [0, 1], of every source edge (map column order) and every
    /// target edge (map row order) from the last GenerateMimeticEdgeWeights call, and the
    /// number of constrained target cells (the completely covered ones, or in coastline mode
    /// every cell with a covered edge).
    const std::vector< double >& GetMimeticSourceEdgeFractions() const { return m_mimeticSourceEdgeFractions; }
    const std::vector< double >& GetMimeticTargetEdgeFractions() const { return m_mimeticTargetEdgeFractions; }
    size_t GetMimeticConstrainedCellCount() const { return m_mimeticConstrainedCells; }

    /// Coastline mode of the last GenerateMimeticEdgeWeights call: whether it was on, the
    /// number of source rim edges treated as no-flux, and the number of target cells that
    /// overlap the source but have no covered edge (left unconstrained).
    bool IsMimeticCoastline() const { return m_mimeticCoastline; }
    size_t GetMimeticNoFluxSourceEdgeCount() const { return m_mimeticNoFluxSourceEdges; }
    size_t GetMimeticIslandCellCount() const { return m_mimeticIslandCells; }
    /// Source cells of the last GenerateMimeticEdgeWeights call whose overlap areas were
    /// normalized by their sum (fully covered up to intersection round-off), and the largest
    /// relative area correction that normalization applied.
    size_t GetMimeticNormalizedSourceCellCount() const
    {
        return m_mimeticNormalizedSourceCells;
    }
    double GetMimeticMaxSourceAreaCorrection() const
    {
        return m_mimeticMaxSourceAreaCorrection;
    }

    ///	<summary>
    ///		Read the OfflineMap from a NetCDF file.
    ///	</summary>
    moab::ErrorCode ReadParallelMap( const char* strSource,
                                     const std::vector< int >& tgt_dof_ids,
                                     int arearead,
                                     std::vector< double >& areaA,
                                     int& nA,
                                     std::vector< double >& areaB,
                                     int& nB,
                                     const std::vector< int >& src_edge_dof_ids = std::vector< int >() );

    ///	<summary>
    ///		Write the TempestOnlineMap to a parallel NetCDF file.
    ///	</summary>
    moab::ErrorCode WriteParallelMap( const std::string& strTarget,
                                      const std::map< std::string, std::string >& attrMap );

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

    ///	<summary>
    ///		Serial-only SCRIP-format writer for the H(div)-conforming mimetic edge-flux map
    ///     (see GenerateMimeticEdgeWeights). Edge midpoint/endpoint coordinates and arc
    ///     length take the place of the usual face centroid/vertices/area (nv_a = nv_b = 2);
    ///     row/col/S come directly from GetMimeticEdgeMap(). `attrMap` is written as global
    ///     attributes exactly like WriteSCRIPMapFile, with dof_association_a/b hardcoded to
    ///     "edge" regardless of what the caller supplies.
    ///	</summary>
    moab::ErrorCode WriteSCRIPEdgeMapFile( const std::string& strOutputFile,
                                           const std::map< std::string, std::string >& attrMap );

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

    // Edge DoF management methods
    moab::ErrorCode set_col_edge_dofs( std::vector< int >& values_entities );
    moab::ErrorCode set_row_edge_dofs( std::vector< int >& values_entities );

    // Accessor methods for edge DoF information
    const std::vector< int >& get_src_edge_gdofmap() const { return m_src_edge_gdofmap; }
    int get_num_src_edge_dofs() const { return m_nSrcEdgeDofs; }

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

    // Diagnostic accessors for DoF map debugging
    int count_col_dof_hits() const
    {
        int hits = 0;
        for( int v : col_dtoc_dofmap )
            if( v >= 0 ) hits++;
        return hits;
    }
    int count_row_dof_hits() const
    {
        int hits = 0;
        for( int v : row_dtoc_dofmap )
            if( v >= 0 ) hits++;
        return hits;
    }
    int col_dof_map_size() const { return (int)col_dtoc_dofmap.size(); }
    int row_dof_map_size() const { return (int)row_dtoc_dofmap.size(); }
    int get_col_dof_at( int i ) const { return col_dtoc_dofmap[i]; }
    int get_row_dof_at( int i ) const { return row_dtoc_dofmap[i]; }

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
    bool m_applyPlanStale = true;
    void InvalidateApplyPlan()
    {
        m_applyPlanStale = true;
    }
    void BuildApplyPlan();

    // Edge DoF mappings (similar to row_dtoc_dofmap, col_dtoc_dofmap but for edges)
    std::vector< int > row_edge_dtoc_dofmap, col_edge_dtoc_dofmap;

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

    // Edge DoF related member variables
    std::vector< int > m_src_edge_gdofmap;           // Global edge DoF IDs for source mesh
    std::map< int, int > m_src_edge_dof_to_local;    // Global to local edge DoF mapping
    int m_nSrcEdgeDofs;                              // Total number of source edge DoFs

    // Mimetic H(div)-conforming edge map state (GenerateMimeticEdgeWeights /
    // ApplyMimeticEdgeWeights). Independent of the (currently unpopulated)
    // m_src_edge_gdofmap scaffolding above, which is a separate, NetCDF
    // round-trip-oriented mechanism (see iMOAB_LoadMapFile's edge-entity path).
    bool m_mimeticEdgeMapGenerated;
    moab::EdgeDofTopology m_mimeticSourceTopology;
    moab::EdgeDofTopology m_mimeticTargetTopology;
    moab::MaterializedConformingMap m_mimeticEdgeMap;
    std::vector< double > m_mimeticSourceEdgeFractions;
    std::vector< double > m_mimeticTargetEdgeFractions;
    size_t m_mimeticConstrainedCells;
    bool m_mimeticCoastline;
    size_t m_mimeticNoFluxSourceEdges;
    size_t m_mimeticIslandCells;
    size_t m_mimeticNormalizedSourceCells;
    double m_mimeticMaxSourceAreaCorrection;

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
