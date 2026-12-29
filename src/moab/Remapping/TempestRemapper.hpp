/*
 * =====================================================================================
 *
 *       Filename:  TempestRemapper.hpp
 *
 *    Description:  Interface to the TempestRemap library to enable intersection and
 *                  high-order conservative remapping of climate solution from
 *                  arbitrary resolution of source and target grids on the sphere.
 *
 *         Author:  Vijay S. Mahadevan (vijaysm), mahadevan@anl.gov
 *
 * =====================================================================================
 */

#ifndef MB_TEMPESTREMAPPER_HPP
#define MB_TEMPESTREMAPPER_HPP

#include "moab/Remapping/Remapper.hpp"
#include "moab/IntxMesh/Intx2MeshOnSphere.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"

// Tempest includes
#ifdef MOAB_HAVE_TEMPESTREMAP
#ifdef MOAB_HAVE_NETCDF
#include "netcdfcpp.h"
#endif

#ifdef MOAB_HAVE_MPI
#define TEMPEST_MPIOMP
#endif
#include "Announce.h"
#include "TempestRemapAPI.h"
#else
#error "This interface depends on TempestRemap library. Reconfigure using --with-tempestremap"
#endif

namespace moab
{

// Forward declare our friend, the mapper
class TempestOnlineMap;

class TempestRemapper : public Remapper
{
  public:
#ifdef MOAB_HAVE_MPI
    TempestRemapper( moab::Interface* mbInt, moab::ParallelComm* pcomm = NULL, bool offlineMode = false )
        : Remapper( mbInt, pcomm ),
#else
    TempestRemapper( moab::Interface* mbInt, bool offlineMode = false )
        : Remapper( mbInt ),
#endif
          offlineWorkflow( offlineMode ), meshValidate( false ), constructEdgeMap( false ), m_source_type( DEFAULT ),
          m_target_type( DEFAULT )
    {
#ifdef MOAB_HAVE_MPI
        AnnounceOnlyOutputOnRankZero();
#endif
    }

    virtual ~TempestRemapper();

    // Mesh type with a correspondence to Tempest/Climate formats
    enum TempestMeshType
    {
        DEFAULT        = -1,
        CS             = 0,
        RLL            = 1,
        ICO            = 2,
        ICOD           = 3,
        OVERLAP_FILES  = 4,
        OVERLAP_MEMORY = 5,
        OVERLAP_MOAB   = 6
    };

    friend class TempestOnlineMap;

  public:
    /* Element handles in TempestRemap face order (ascending GLOBAL_ID), one list per context,
     * plus the inverse lookup (handle -> Tempest face index) kept as a handle-sorted vector so
     * GetMeshEntityIndex() is a binary search. Filled by convert_mesh_to_tempest_private() and
     * ConvertOverlapMeshSourceOrdered(). */
    struct OrderedEntities
    {
        std::vector< moab::EntityHandle > handles;
        std::vector< std::pair< moab::EntityHandle, int > > lookup;
        void build_lookup();
        int index_of( moab::EntityHandle eh ) const;
        void clear()
        {
            handles.clear();
            lookup.clear();
        }
    };

  public:
    /**
     * @brief Initialize the TempestRemapper object internal data structures including the mesh sets
     *        and TempestRemap mesh references.
     *
     * @param initialize_fsets Flag to initialize the mesh sets (default: true)
     * @return ErrorCode indicating the status of the initialization
     */
    virtual ErrorCode initialize( bool initialize_fsets = true );

    /**
     * @brief Deallocate and clear any memory initialized in the TempestRemapper object
     *
     * @return ErrorCode indicating the status of the clear operation
     */
    virtual ErrorCode clear();

    /**
     * @brief Generate a mesh in memory of given type (CS/RLL/ICO/MPAS(structured)) and store it
     *        under the context specified by the user.
     *
     * @param ctx Intersection context
     * @param type Type of mesh to generate
     * @return ErrorCode indicating the status of the mesh generation
     */
    moab::ErrorCode GenerateMesh( Remapper::IntersectionContext ctx, TempestMeshType type );

#ifdef MOAB_HAVE_NETCDF
    /**
     * @brief Load a mesh from disk of given type and store it under the context specified by the user.
     *
     * @param ctx Intersection context
     * @param inputFilename File name of the mesh to load
     * @param type Type of mesh to load
     * @return ErrorCode indicating the status of the mesh loading
     */
    moab::ErrorCode LoadMesh( Remapper::IntersectionContext ctx, std::string inputFilename, TempestMeshType type );
#endif

    /**
     * @brief Construct a source covering mesh such that it completely encompasses the target grid in
     *        parallel. This operation is critical to ensure that the parallel advancing-front
     *        intersection algorithm can compute the intersection mesh only locally without any process
     *        communication.
     *
     * @param tolerance Tolerance for the covering mesh construction (default: 1e-8)
     * @param radius_src Radius of the source mesh (default: 1.0)
     * @param radius_tgt Radius of the target mesh (default: 1.0)
     * @param boxeps Box epsilon value (default: 0.1)
     * @param regional_mesh Flag to indicate if the mesh is regional (default: false)
     * @param gnomonic Flag to indicate if the mesh is gnomonic (default: true)
     * @param nb_ghost_layers Number of ghost layers (default: 0)
     * @param include_edges Flag to also migrate explicit edge entities into the
     *        covering set, needed by edge-DOF (mimetic) map generation (default: false)
     * @return ErrorCode indicating the status of the covering mesh construction
     */
    /**
     * @brief Name of the source element DoF tag the coverage mesh must carry (default
     *        GLOBAL_DOFS). Set before ConstructCoveringSet() for a source whose DoFs live in
     *        another tag, e.g. DGLOBAL_DOFS for a discontinuous spectral-element mesh.
     */
    void SetSourceDofTagName( const std::string& name )
    {
        m_srcDofTagName = name;
    }

    moab::ErrorCode ConstructCoveringSet( double tolerance    = 1e-8,
                                          double radius_src   = 1.0,
                                          double radius_tgt   = 1.0,
                                          double boxeps       = 0.1,
                                          bool regional_mesh  = false,
                                          bool gnomonic       = true,
                                          int nb_ghost_layers = 0,
                                          bool include_edges  = false );

    /**
     * @brief Validate the GLOBAL_ID tags on the source and target meshes.
     *
     * The remapping machinery identifies entities across MPI ranks solely by their
     * GLOBAL_ID: the coverage migration packs vertex ids into tuple lists and resolves
     * them on the receiving rank, and the map writer indexes rows/columns by element id.
     * A missing tag reads back as the dense-tag default of -1 (see Core::globalId_tag),
     * which is silently accepted and produces collapsed cells or a corrupt map far from
     * the actual cause.
     *
     * This checks, collectively, that every vertex and every element of both meshes has
     * a strictly positive id, and that ids are locally unique.  It is intended to run
     * before any expensive operation so that a bad mesh fails immediately with a
     * descriptive message.
     *
     * @param throw_error If true (default) return MB_FAILURE on the first problem found;
     *                    if false only report the diagnosis and continue.
     * @return ErrorCode MB_SUCCESS when both meshes carry valid ids
     */
    /**
     * @brief Select the formula used for all spherical area computations driven by this
     *        remapper: the intersection kernel, the covering-set construction and the
     *        overlap-orientation fixups.
     *
     * Offline drivers (mbtempest) should call this so that a single choice applies
     * uniformly; online users get IntxAreaUtils::DEFAULT_AREA_METHOD, which is the
     * adaptive Van Oosterom-Strackee formula.
     *
     * Must be called before ConstructCoveringSet()/ComputeOverlapMesh() to take effect.
     */
    void SetAreaMethod( IntxAreaUtils::AreaMethod method )
    {
        m_area_method = method;
    }

    //! Formula currently used for spherical area computations.
    IntxAreaUtils::AreaMethod GetAreaMethod() const
    {
        return m_area_method;
    }

    /**
     * @brief Declare that the source and/or target mesh is regionally refined, so their
     * domains need not coincide.
     *
     * With this set, a source or target cell may be only partially covered by the other
     * mesh (or not covered at all).  The overlap-based area correction then treats the
     * accumulated overlap area as authoritative for partially covered cells, rather than
     * requiring it to agree with the geometric area to 1e-10.  Without it a partially
     * covered cell keeps its full geometric area while receiving only part of the
     * overlap, which drives its map row sum below one.
     *
     * Must be set before GenerateRemappingWeights() to take effect.
     */
    void SetRegionalMesh( bool regional )
    {
        rrmgrids = regional;
    }

    //! Whether the meshes have been declared regionally refined; see SetRegionalMesh().
    bool IsRegionalMesh() const
    {
        return rrmgrids;
    }

    moab::ErrorCode ValidateGlobalIds( bool throw_error = true );

  private:
    /// Helper for ValidateGlobalIds: check one mesh set at one dimension.
    moab::ErrorCode validate_global_ids_private( moab::EntityHandle mesh_set,
                                                 int dimension,
                                                 const char* mesh_name,
                                                 std::string& error_message );

  public:

    /**
     * @brief Compute the intersection mesh between the source and target grids that have been
     *        instantiated in the Remapper, in parallel, for spherical meshes. It can handle
     *        arbitrary unstructured grids (CS, RLL, ICO, MPAS) with and without holes.
     *
     * @param search How to find the source cells near each target cell. The k-d tree is the default
     *        of all tools. An advancing front and a grid table give the same overlap mesh in every
     *        bit where the tree finds everything, in time that is linear in the number of cells.
     * @param use_tempest Flag to use TempestRemap (default: false)
     * @return ErrorCode indicating the status of the intersection mesh computation
     */
    moab::ErrorCode ComputeOverlapMesh( moab::Intx2Mesh::SearchMethod search, bool use_tempest = false );

    //! The k-d tree search (default), or the advancing front if kdtree_search is false.
    moab::ErrorCode ComputeOverlapMesh( bool kdtree_search = true, bool use_tempest = false )
    {
        return ComputeOverlapMesh(
            kdtree_search ? moab::Intx2Mesh::SearchMethod::KDTREE : moab::Intx2Mesh::SearchMethod::FRONT, use_tempest );
    }

    /** Turn the automatic repair of incomplete overlap meshes on (the default) or off.
     *
     * The usual intersection can lose overlap between coarse meshes: pieces at the cube corners of two
     * coarse cubed spheres, and pieces in the middle of source cells that are much larger than the
     * target cells. Maps are then wrong in those places. So the area of the overlap mesh is checked.
     * If a part is missing, the intersection is repeated with Intx2Mesh::set_complete_overlap(), on
     * all ranks, and rank 0 prints a message that says so.
     *
     *  - An overlap mesh that is complete is not touched. Its maps are the same in every bit with the
     *    repair on or off. Maps of a pair that loses area do change when it is on.
     *  - If off, the overlap mesh is never touched. Rank 0 still prints a warning if area is missing.
     *  - The check needs one mesh that covers the sphere, the source or the target. If neither does,
     *    as for a regional mesh to an ocean mesh, missing area can't be seen and nothing is done.
     *    Neither is anything done if less than 1e-8 is missing on the unit sphere.
     *  - The check adds up the cell areas of three meshes, with three reductions. A repair takes
     *    about as long as the first intersection.
     *
     * Used by ComputeOverlapMesh() and by TempestOnlineMap::GenerateMimeticEdgeWeights(). Set it
     * before either of them, to the same value on all ranks. See also `mbtempest
     * --no-overlap-recovery` and iMOAB_SetOverlapRecovery(). */
    void SetOverlapRecovery( bool on )
    {
        m_overlap_recovery = on;
    }

    /** Check the area of an overlap mesh that `worker` just made of the covering source mesh and the
     * target mesh, and repair it as SetOverlapRecovery() describes. Collective. */
    moab::ErrorCode RecoverMissingOverlap( moab::Intx2Mesh& worker,
                                           moab::EntityHandle overlap_set,
                                           moab::Intx2Mesh::SearchMethod search );

    /**
     * @brief Convert the TempestRemap mesh object to a corresponding MOAB mesh representation
     *        according to the intersection context.
     *
     * @param ctx Intersection context
     * @return ErrorCode indicating the status of the mesh conversion
     */
    moab::ErrorCode ConvertTempestMesh( Remapper::IntersectionContext ctx );

    /**
     * @brief Convert the MOAB mesh representation to a corresponding TempestRemap mesh object
     *        according to the intersection context.
     *
     * @param ctx Intersection context
     * @return ErrorCode indicating the status of the mesh conversion
     */
    moab::ErrorCode ConvertMeshToTempest( Remapper::IntersectionContext ctx );

    /**
     * @brief Get the TempestRemap mesh object according to the intersection context.
     *
     * @param ctx Intersection context
     * @return Pointer to the TempestRemap mesh object
     */
    Mesh* GetMesh( Remapper::IntersectionContext ctx );

    /**
     * @brief Set the TempestRemap mesh object according to the intersection context.
     *
     * @param ctx Intersection context
     * @param mesh Pointer to the TempestRemap mesh object
     * @param overwrite Flag to overwrite the existing mesh (default: true)
     */
    void SetMesh( Remapper::IntersectionContext ctx, Mesh* mesh, bool overwrite = true );

    /**
     * @brief Set the mesh set according to the intersection context.
     *
     * @param ctx Intersection context
     * @param mset MOAB mesh set handle
     * @param entities MOAB range of entities (optional)
     */
    void SetMeshSet( Remapper::IntersectionContext ctx, moab::EntityHandle mset, moab::Range* entities = nullptr );

    /**
     * @brief Get the covering mesh (TempestRemap) object.
     *
     * @return Pointer to the covering mesh object
     */
    Mesh* GetCoveringMesh();

    /**
     * @brief Get the MOAB mesh set corresponding to the intersection context.
     *
     * @param ctx Intersection context
     * @return MOAB mesh set handle
     */
    moab::EntityHandle& GetMeshSet( Remapper::IntersectionContext ctx );

    /**
     * @brief Const overload. Get the MOAB mesh set corresponding to the intersection context.
     *
     * @param ctx Intersection context
     * @return MOAB mesh set handle
     */
    moab::EntityHandle GetMeshSet( Remapper::IntersectionContext ctx ) const;

    /**
     * @brief Get the mesh element entities corresponding to the intersection context.
     *
     * @param ctx Intersection context
     * @return MOAB range of mesh element entities
     */
    moab::Range& GetMeshEntities( Remapper::IntersectionContext ctx );

    /**
     * @brief Const overload. Get the mesh element entities corresponding to the intersection context.
     *
     * @param ctx Intersection context
     * @return MOAB range of mesh element entities
     */
    const moab::Range& GetMeshEntities( Remapper::IntersectionContext ctx ) const;

    /**
     * @brief Get the mesh element entities in TempestRemap face order.
     *
     * The TempestRemap Mesh built for a context stores its faces in ascending GLOBAL_ID
     * order (ties broken by handle), not in MOAB Range (handle) order, so that every
     * accumulation over elements is independent of the on-disk element order and of the
     * parallel decomposition. Any code that pairs Tempest face index i with a MOAB entity
     * (tag reads/writes, DoF maps, adjacency) must use this list, not GetMeshEntities().
     *
     * @param ctx Intersection context (SourceMesh, TargetMesh, CoveringMesh or OverlapMesh)
     * @return handles such that handles[i] is the entity behind Tempest face i
     */
    const std::vector< moab::EntityHandle >& GetMeshEntitiesOrdered( Remapper::IntersectionContext ctx ) const;

    /**
     * @brief Tempest face index of an element entity, or -1 if it is not part of the context.
     *
     * Replacement for Range::index() on the entity ranges whenever the result addresses
     * TempestRemap face data.
     */
    int GetMeshEntityIndex( Remapper::IntersectionContext ctx, moab::EntityHandle eh ) const;

    /**
     * @brief Add source cells to the covering set after the coverage was built: they join the
     *        coverage entity range and are appended, in the order given, to the ordered coverage
     *        list behind the original coverage cells (which keep their TempestRemap face indices).
     *        Used by the cross-rank row assembly for the source DoFs a neighbour's element
     *        contributed to one of this rank's rows. Bumps the coverage generation.
     */
    moab::ErrorCode AppendCoverageEntities( const std::vector< moab::EntityHandle >& cells,
                                            const moab::Range& vertices );

    /**
     * @brief Whether the source mesh as a whole has a boundary, i.e. an edge with a single
     *        face anywhere on any rank: a regional, land-only or culled-ocean mesh. Partition
     *        cuts do not count. Collective over the communicator; every rank gets the same
     *        answer, which is cached. The native dual-mesh and Delaunay kernels certify their
     *        result only on a closed mesh and are bypassed when this is true.
     */
    moab::ErrorCode SourceMeshHasBoundary( bool& hasBoundary )
    {
        return MeshHasBoundary( Remapper::SourceMesh, hasBoundary );
    }

    /// The same for the source or the target mesh (any other context is an error).
    moab::ErrorCode MeshHasBoundary( Remapper::IntersectionContext ctx, bool& hasBoundary );

    /**
     * @brief Counts every change to the coverage set's contents. A communication graph built
     *        from the coverage (iMOAB_CoverageGraph / iMOAB_ComputeCommGraph) records the value
     *        it saw, so a receive through a graph older than the coverage can be refused
     *        instead of silently leaving the newer cells without data.
     */
    int GetCoverageGeneration() const
    {
        return m_coverage_generation;
    }

    /// Advance the coverage generation. Called on EVERY rank of the communicator when any rank
    /// extended its coverage (the extension is collective), so the generation is uniform and a
    /// stale communication graph is detected -- or rebuilt -- on all ranks alike.
    void MarkCoverageChanged()
    {
        m_coverage_generation++;
    }

    /**
     * @brief Get the mesh vertices corresponding to the intersection context. Useful for point-cloud
     *        meshes.
     *
     * @param ctx Intersection context
     * @return MOAB range of mesh vertices
     */
    moab::Range& GetMeshVertices( Remapper::IntersectionContext ctx );

    /**
     * @brief Const overload. Get the mesh vertices corresponding to the intersection context. Useful
     *        for point-cloud meshes.
     *
     * @param ctx Intersection context
     * @return MOAB range of mesh vertices
     */
    const moab::Range& GetMeshVertices( Remapper::IntersectionContext ctx ) const;

    /**
     * @brief Get access to the underlying source covering set if available. Else return the source
     *        set.
     *
     * @return MOAB entity handle of the covering set
     */
    moab::EntityHandle& GetCoveringSet();

    /**
     * @brief Set the mesh type corresponding to the intersection context
     *
     * @param ctx Intersection context
     * @param metadata Vector of mesh type metadata
     */
    void SetMeshType( Remapper::IntersectionContext ctx, const std::vector< int >& metadata );

    /**
     * @brief Reconstruct mesh, used now only for IO; need a better solution maybe
     *
     * @param ctx Intersection context
     * @param meshSet MOAB mesh set handle
     */
    void ResetMeshSet( Remapper::IntersectionContext ctx, moab::EntityHandle meshSet );

    /**
     * @brief Get the mesh type corresponding to the intersection context
     *
     * @param ctx Intersection context
     * @return Mesh type
     */
    TempestMeshType GetMeshType( Remapper::IntersectionContext ctx ) const;

    /**
     * @brief Gather the overlap mesh and associated source/target data and write it out to disk
     *        using the TempestRemap output interface. This information can then be used with the
     *        "GenerateOfflineMap" tool in TempestRemap as needed.
     *
     * @param strOutputFileName Output file name
     * @param fAllParallel Flag to write all parallel data (default: false)
     * @param fInputConcave Flag to indicate if the input mesh is concave (default: false)
     * @param fOutputConcave Flag to indicate if the output mesh is concave (default: false)
     * @return ErrorCode indicating the status of the write operation
     */
    moab::ErrorCode WriteTempestIntersectionMesh( std::string strOutputFileName,
                                                  const bool fAllParallel,
                                                  const bool fInputConcave,
                                                  const bool fOutputConcave );

    /**
     * @brief Generate the necessary metadata and specifically the GLL node numbering for DoFs for a
     *        CS mesh. This negates the need for running external code like HOMME to output the
     *        numbering needed for computing maps. The functionality is used through the `mbconvert`
     *        tool to compute processor-invariant Global DoF IDs at GLL nodes.
     *
     * @param ntot_elements Total number of elements
     * @param entities MOAB range of entities
     * @param secondary_entities MOAB range of secondary entities (optional)
     * @param dofTagName Name of the DoF tag
     * @param nP Number of points
     * @return ErrorCode indicating the status of the metadata generation
     */
    moab::ErrorCode GenerateCSMeshMetadata( const int ntot_elements,
                                            moab::Range& entities,
                                            moab::Range* secondary_entities,
                                            const std::string& dofTagName,
                                            int nP );

    /**
     * @brief Generate the necessary metadata for DoF node numbering in a given mesh.
     *        Currently, only the functionality to generate numbering on CS grids is supported.
     *
     * @param mesh Mesh object
     * @param ntot_elements Total number of elements
     * @param entities MOAB range of entities
     * @param secondary_entities MOAB range of secondary entities (optional)
     * @param dofTagName Name of the DoF tag
     * @param nP Number of points
     * @return ErrorCode indicating the status of the metadata generation
     */
    moab::ErrorCode GenerateMeshMetadata( Mesh& mesh,
                                          const int ntot_elements,
                                          moab::Range& entities,
                                          moab::Range* secondary_entities,
                                          const std::string& dofTagName,
                                          int nP );

    /**
     * @brief Get all the ghosted overlap entities that were accumulated to enable conservation in
     *        parallel
     *
     * @param sharedGhostEntities MOAB range of ghosted overlap entities
     * @return ErrorCode indicating the status of the get operation
     */
    moab::ErrorCode GetOverlapAugmentedEntities( moab::Range& sharedGhostEntities );

#ifndef MOAB_HAVE_MPI
    /**
     * @brief Internal method to assign vertex and element global IDs if one does not exist already
     *
     * @param idtag Tag for the global IDs
     * @param this_set MOAB entity handle of the mesh set
     * @param dimension Dimension of the mesh (default: 2)
     * @param start_id Starting ID (default: 1)
     * @return ErrorCode indicating the status of the assignment
     */
    moab::ErrorCode assign_vertex_element_IDs( Tag idtag,
                                               EntityHandle this_set,
                                               const int dimension = 2,
                                               const int start_id  = 1 );
#endif

    /**
     * @brief Get the masks that could have been defined
     *
     * @param ctx Intersection context
     * @param masks Vector of masks
     * @return ErrorCode indicating the status of the get operation
     */
    ErrorCode GetIMasks( Remapper::IntersectionContext ctx, std::vector< int >& masks );

  public:  // public members
    /**
     * @brief Flag indicating whether the workflow is in offline mode.
     *
     * This flag is used to determine the context of the workflow, specifically
     * whether it is running in an offline mode (mbtempest).
     */
    const bool offlineWorkflow;

    /**
     * @brief Flag to enable mesh validation after loading from file.
     *
     * If set to true, the mesh will be validated after it is loaded from a file.
     */
    bool meshValidate;

    /**
     * @brief Flag to construct the edge map within the TempestRemap data structures.
     *
     * If set to true, the edge map will be constructed within the TempestRemap
     * data structures.
     */
    bool constructEdgeMap;

    /**
     * @brief Global verbosity flag.
     *
     * This flag controls the verbosity of the output. If set to true, more
     * detailed output will be generated.
     */
    static const bool verbose = true;

  private:
    /**
     * @brief Convert all MOAB meshes to TempestRemap format.
     *
     * Utility method primarily used in online workflows to convert all meshes
     * to TempestRemap format.
     *
     * @return ErrorCode Status of the conversion
     */
    ErrorCode ConvertAllMeshesToTempest();

    /**
     * @brief Convert overlap mesh to source-ordered format.
     *
     * Transforms the overlap mesh into a source-ordered format compatible
     * with TempestRemap.
     *
     * @return moab::ErrorCode Status of the conversion
     */
    moab::ErrorCode ConvertOverlapMeshSourceOrdered();

    // Private methods

#ifdef MOAB_HAVE_NETCDF
    /**
     * @brief Load a mesh from disk in TempestRemap format.
     *
     * @param inputFilename Path to the input mesh file
     * @param tempest_mesh Pointer to store the loaded TempestRemap mesh
     * @return moab::ErrorCode Status of the load operation
     */
    moab::ErrorCode load_tempest_mesh_private( std::string inputFilename, Mesh** tempest_mesh );
#endif

    /**
     * @brief Convert a MOAB mesh to TempestRemap format.
     *
     * @param mesh Target TempestRemap mesh pointer
     * @param meshset MOAB mesh set to convert
     * @param entities Range of entities to convert
     * @param pverts Optional pointer to vertex range
     * @return moab::ErrorCode Status of the conversion
     */
    /**
     * @brief Fill an ordered handle list from a Range (ascending GLOBAL_ID, ties by handle).
     */
    void set_ordered_from_range( const moab::Range& elems, OrderedEntities& ordered );

    moab::ErrorCode convert_mesh_to_tempest_private( Mesh* mesh,
                                                     moab::EntityHandle meshset,
                                                     moab::Range& entities,
                                                     moab::Range* pverts,
                                                     OrderedEntities& ordered );

    /**
     * @brief Convert a TempestRemap mesh to MOAB format.
     *
     * @param type Type of the TempestRemap mesh
     * @param mesh Source TempestRemap mesh
     * @param meshset Target MOAB mesh set
     * @param entities Range to store converted entities
     * @param vertices Optional range to store vertices
     * @return moab::ErrorCode Status of the conversion
     */
    moab::ErrorCode convert_tempest_mesh_private( TempestMeshType type,
                                                  Mesh* mesh,
                                                  moab::EntityHandle& meshset,
                                                  moab::Range& entities,
                                                  moab::Range* vertices );

    /**
     * @brief Augment overlap mesh with ghosted entities.
     *
     * Adds ghosted entities to the overlap mesh to ensure conservation
     * in parallel operations.
     *
     * @return moab::ErrorCode Status of the augmentation
     */
    moab::ErrorCode AugmentOverlapSet();

    /* Source meshset, mesh and entity references */
    Mesh*              m_source           = nullptr;
    TempestMeshType    m_source_type;       // initialized in ctor member init list
    moab::Range        m_source_entities;
    moab::Range        m_source_vertices;
    moab::EntityHandle m_source_set        = 0;
    int                max_source_edges    = 0;
    bool               point_cloud_source  = false;
    std::vector< int > m_source_metadata;

    /* Target meshset, mesh and entity references */
    Mesh*              m_target           = nullptr;
    TempestMeshType    m_target_type;       // initialized in ctor member init list
    moab::Range        m_target_entities;
    moab::Range        m_target_vertices;
    moab::EntityHandle m_target_set        = 0;
    int                max_target_edges    = 0;
    bool               point_cloud_target  = false;
    std::vector< int > m_target_metadata;

    /* Overlap meshset, mesh and entity references */
    Mesh*              m_overlap           = nullptr;
    TempestMeshType    m_overlap_type      = DEFAULT;
    moab::Range        m_overlap_entities;
    moab::EntityHandle m_overlap_set       = 0;
    std::string m_srcDofTagName{ "GLOBAL_DOFS" };
    std::vector< std::pair< int, int > > m_sorted_overlap_order;

    /* Element handles in TempestRemap face order, one list per context (see OrderedEntities). */
    // Read and populated by TempestRemapper.cpp; not visible to header-only analysis.
    // cppcheck-suppress unusedStructMember
    OrderedEntities m_source_ordered, m_target_ordered, m_covering_source_ordered, m_overlap_ordered;
    int m_coverage_generation = 0;  // see GetCoverageGeneration()
    int m_source_boundary_state = -1;  // see MeshHasBoundary(): -1 unknown, 0 closed, 1 boundary
    int m_target_boundary_state = -1;

    /* Intersection context on a sphere */
    moab::Intx2MeshOnSphere* mbintx        = nullptr;

    /* Parallel - migrated mesh that is in the local view */
    Mesh*              m_covering_source   = nullptr;
    moab::EntityHandle m_covering_source_set = 0;
    moab::Range        m_covering_source_entities;
    moab::Range        m_covering_source_vertices;

    IntxAreaUtils::AreaMethod m_area_method = IntxAreaUtils::DEFAULT_AREA_METHOD;

    bool m_overlap_recovery = true;  // see SetOverlapRecovery

    bool rrmgrids       = false;
    bool is_parallel    = false;
    bool is_root        = false;
    int  rank           = 0;
    int  size           = 0;
};

// Inline functions
inline Mesh* TempestRemapper::GetMesh( Remapper::IntersectionContext ctx )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source;
        case Remapper::TargetMesh:
            return m_target;
        case Remapper::OverlapMesh:
            return m_overlap;
        case Remapper::CoveringMesh:
            return m_covering_source;
        case Remapper::DEFAULT:
        default:
            return NULL;
    }
}

inline void TempestRemapper::SetMesh( Remapper::IntersectionContext ctx, Mesh* mesh, bool overwrite )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            if( !overwrite && m_source ) return;
            if( overwrite && m_source ) delete m_source;
            m_source = mesh;
            break;
        case Remapper::TargetMesh:
            if( !overwrite && m_target ) return;
            if( overwrite && m_target ) delete m_target;
            m_target = mesh;
            break;
        case Remapper::OverlapMesh:
            if( !overwrite && m_overlap ) return;
            if( overwrite && m_overlap ) delete m_overlap;
            m_overlap = mesh;
            break;
        case Remapper::CoveringMesh:
            if( !overwrite && m_covering_source ) return;
            if( overwrite && m_covering_source ) delete m_covering_source;
            m_covering_source = mesh;
            break;
        case Remapper::DEFAULT:
        default:
            break;
    }
}

inline void TempestRemapper::ResetMeshSet( Remapper::IntersectionContext ctx, moab::EntityHandle meshSet )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            delete m_source;
            m_source     = new Mesh;
            m_source_set = meshSet;
            convert_mesh_to_tempest_private( m_source, m_source_set, m_source_entities, &m_source_vertices,
                                             m_source_ordered );
            m_source->CalculateFaceAreas( false );  // fInputConcave is false ?
            break;
        case Remapper::TargetMesh:
            // not needed yet
            break;
        case Remapper::OverlapMesh:
            // not needed yet
            break;
        case Remapper::CoveringMesh:
            // not needed yet
            break;
        case Remapper::DEFAULT:
        default:
            break;
    }
}

inline moab::EntityHandle& TempestRemapper::GetMeshSet( Remapper::IntersectionContext ctx )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_set;
        case Remapper::TargetMesh:
            return m_target_set;
        case Remapper::OverlapMesh:
            return m_overlap_set;
        case Remapper::CoveringMesh:
            return m_covering_source_set;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshSet", m_overlap_set );
    }
}

inline moab::EntityHandle TempestRemapper::GetMeshSet( Remapper::IntersectionContext ctx ) const
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_set;
        case Remapper::TargetMesh:
            return m_target_set;
        case Remapper::OverlapMesh:
            return m_overlap_set;
        case Remapper::CoveringMesh:
            return m_covering_source_set;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshSet", m_overlap_set );
    }
}

inline moab::Range& TempestRemapper::GetMeshEntities( Remapper::IntersectionContext ctx )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_entities;
        case Remapper::TargetMesh:
            return m_target_entities;
        case Remapper::OverlapMesh:
            return m_overlap_entities;
        case Remapper::CoveringMesh:
            return m_covering_source_entities;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshSet", m_overlap_entities );
    }
}

inline const moab::Range& TempestRemapper::GetMeshEntities( Remapper::IntersectionContext ctx ) const
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_entities;
        case Remapper::TargetMesh:
            return m_target_entities;
        case Remapper::OverlapMesh:
            return m_overlap_entities;
        case Remapper::CoveringMesh:
            return m_covering_source_entities;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshSet", m_overlap_entities );
    }
}

inline moab::Range& TempestRemapper::GetMeshVertices( Remapper::IntersectionContext ctx )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_vertices;
        case Remapper::TargetMesh:
            return m_target_vertices;
        case Remapper::CoveringMesh:
            return m_covering_source_vertices;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshSet", m_source_vertices );
    }
}

inline const moab::Range& TempestRemapper::GetMeshVertices( Remapper::IntersectionContext ctx ) const
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_vertices;
        case Remapper::TargetMesh:
            return m_target_vertices;
        case Remapper::CoveringMesh:
            return m_covering_source_vertices;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshSet", m_source_vertices );
    }
}

inline void TempestRemapper::SetMeshType( Remapper::IntersectionContext ctx, const std::vector< int >& metadata )
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            m_source_type = static_cast< moab::TempestRemapper::TempestMeshType >( metadata[0] );
            if( metadata[0] == 1 )  // RLL mesh
            {
                m_source_metadata.resize( 2 );
                m_source_metadata[0] = metadata[1];
                m_source_metadata[1] = metadata[2];
            }
            else
            {
                m_source_metadata.resize( 1 );
                m_source_metadata[0] = metadata[1];
            }
            break;
        case Remapper::TargetMesh:
            m_target_type = static_cast< moab::TempestRemapper::TempestMeshType >( metadata[0] );
            if( metadata[0] == 1 )  // RLL mesh
            {
                m_target_metadata.resize( 2 );
                m_target_metadata[0] = metadata[1];
                m_target_metadata[1] = metadata[2];
            }
            else
            {
                m_target_metadata.resize( 1 );
                m_target_metadata[0] = metadata[1];
            }
            break;
        case Remapper::OverlapMesh:
            m_overlap_type = moab::TempestRemapper::OVERLAP_FILES;
        default:
            break;
    }
}

inline TempestRemapper::TempestMeshType TempestRemapper::GetMeshType( Remapper::IntersectionContext ctx ) const
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_type;
        case Remapper::TargetMesh:
            return m_target_type;
        case Remapper::OverlapMesh:
            return m_overlap_type;
        case Remapper::DEFAULT:
        default:
            return TempestRemapper::DEFAULT;
    }
}

inline Mesh* TempestRemapper::GetCoveringMesh()
{
    return m_covering_source;
}

inline moab::EntityHandle& TempestRemapper::GetCoveringSet()
{
    return m_covering_source_set;
}

}  // namespace moab

#endif  // MB_TEMPESTREMAPPER_HPP
