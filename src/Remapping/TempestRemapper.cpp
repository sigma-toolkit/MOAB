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

#include <string>
#include <iostream>
#include <cassert>
#include <array>
#include <numeric>        // std::iota
#include <algorithm>      // std::sort, std::stable_sort
#include <unordered_map>  // global-id -> local-index lookup
#include <map>
#include <set>
#include "moab/TupleList.hpp"

#include "DebugOutput.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#include "moab/ReadUtilIface.hpp"
// needed for higher order mapping, retrieve additional layers of cells with bridge methods
#include "moab/MeshTopoUtil.hpp"
#include "AEntityFactory.hpp"

// Intersection includes
#include "moab/IntxMesh/Intx2MeshOnSphere.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"

#include "moab/AdaptiveKDTree.hpp"
#include "moab/SpatialLocator.hpp"

// skinner for augmenting overlap mesh to complete coverage
#include "moab/Skinner.hpp"
#include "MBParallelConventions.h"

#ifdef MOAB_HAVE_TEMPESTREMAP
#include "Announce.h"
#include "FiniteElementTools.h"
#include "GaussLobattoQuadrature.h"
#endif

// #define VERBOSE

#include "OverlapMesh.h"
extern
void GenerateOverlapMesh_v2(
	const Mesh & meshSource,
	const Mesh & meshTarget,
	Mesh & meshOverlap,
    OverlapMeshMethod method,
	const bool fAllowNoOverlap,
    const bool fVerbose
);

namespace moab
{

///////////////////////////////////////////////////////////////////////////////////

ErrorCode TempestRemapper::initialize( bool initialize_fsets )
{
    if( initialize_fsets )
    {
        MB_CHK_SET_ERR( m_interface->create_meshset( moab::MESHSET_SET, m_source_set ), "Can't create new set" );
        MB_CHK_SET_ERR( m_interface->create_meshset( moab::MESHSET_SET, m_target_set ), "Can't create new set" );
        MB_CHK_SET_ERR( m_interface->create_meshset( moab::MESHSET_SET, m_overlap_set ), "Can't create new set" );
    }
    else
    {
        m_source_set  = 0;
        m_target_set  = 0;
        m_overlap_set = 0;
    }

    is_parallel = false;
    is_root     = true;
    rank        = 0;
    size        = 1;
#ifdef MOAB_HAVE_MPI
    int flagInit;
    MPI_Initialized( &flagInit );
    if( flagInit )
    {
        assert( m_pcomm != nullptr );
        rank        = m_pcomm->rank();
        size        = m_pcomm->size();
        is_root     = ( rank == 0 );
        is_parallel = ( size > 1 );
        // is_parallel = true;
    }
    AnnounceOnlyOutputOnRankZero();
#endif

    m_source          = nullptr;
    m_target          = nullptr;
    m_overlap         = nullptr;
    m_covering_source = nullptr;

    point_cloud_source = false;
    point_cloud_target = false;

    return MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////////

TempestRemapper::~TempestRemapper()
{
    this->clear();
}

ErrorCode TempestRemapper::clear()
{
    // destroy all meshes
    if( m_source )
    {
        delete m_source;
        m_source = nullptr;
    }
    if( m_target )
    {
        delete m_target;
        m_target = nullptr;
    }
    if( m_overlap )
    {
        delete m_overlap;
        m_overlap = nullptr;
    }
    if( m_covering_source && size > 1 )
    {
        delete m_covering_source;
        m_covering_source = nullptr;
    }

    point_cloud_source = false;
    point_cloud_target = false;

    m_source_boundary_state = -1;
    m_target_boundary_state = -1;

    m_source_entities.clear();
    m_source_vertices.clear();
    m_covering_source_entities.clear();
    m_covering_source_vertices.clear();
    m_target_entities.clear();
    m_target_vertices.clear();
    m_source_ordered.clear();
    m_covering_source_ordered.clear();
    m_target_ordered.clear();
    m_overlap_ordered.clear();
    m_overlap_entities.clear();

    return MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////////
#ifdef MOAB_HAVE_NETCDF

ErrorCode TempestRemapper::LoadMesh( Remapper::IntersectionContext ctx,
                                     std::string inputFilename,
                                     TempestMeshType type )
{
    if( ctx == Remapper::SourceMesh )
    {
        m_source_type = type;
        return load_tempest_mesh_private( inputFilename, &m_source );
    }
    else if( ctx == Remapper::TargetMesh )
    {
        m_target_type = type;
        return load_tempest_mesh_private( inputFilename, &m_target );
    }
    else if( ctx != Remapper::DEFAULT )
    {
        m_overlap_type = type;
        return load_tempest_mesh_private( inputFilename, &m_overlap );
    }
    else
    {
        MB_CHK_SET_ERR( MB_FAILURE, "Invalid IntersectionContext context provided" );
    }
}

ErrorCode TempestRemapper::load_tempest_mesh_private( std::string inputFilename, Mesh** tempest_mesh )
{
    const bool outputEnabled = ( TempestRemapper::verbose && is_root );
    if( outputEnabled ) std::cout << "\nLoading TempestRemap Mesh object from file = " << inputFilename << " ...\n";

    {
        // NcError is a TempestRemap/netcdfcpp type; this whole routine is already inside the
        // enclosing #ifdef MOAB_HAVE_NETCDF (LoadMesh forwards to TempestRemap's file reader).
        NcError error( NcError::silent_nonfatal );

        try
        {
            // Load input mesh
            if( outputEnabled ) std::cout << "Loading mesh ...\n";
            Mesh* mesh = new Mesh( inputFilename );
            mesh->RemoveZeroEdges();
            if( outputEnabled ) std::cout << "----------------\n";

            // Validate mesh
            if( meshValidate )
            {
                if( outputEnabled ) std::cout << "Validating mesh ...\n";
                mesh->Validate();
                if( outputEnabled ) std::cout << "-------------------\n";
            }

            // Construct the edge map on the mesh
            if( constructEdgeMap )
            {
                if( outputEnabled ) std::cout << "Constructing edge map on mesh ...\n";
                mesh->ConstructEdgeMap( false );
                if( outputEnabled ) std::cout << "---------------------------------\n";
            }

            if( tempest_mesh ) *tempest_mesh = mesh;
        }
        catch( Exception& e )
        {
            std::cout << "TempestRemap ERROR: " << e.ToString() << "\n";
            return MB_FAILURE;
        }
        catch( ... )
        {
            return MB_FAILURE;
        }
    }
    return MB_SUCCESS;
}
#endif
///////////////////////////////////////////////////////////////////////////////////

ErrorCode TempestRemapper::ConvertTempestMesh( Remapper::IntersectionContext ctx )
{
    const bool outputEnabled = ( TempestRemapper::verbose && is_root );
    if( ctx == Remapper::SourceMesh )
    {
        if( outputEnabled ) std::cout << "Converting (source) TempestRemap Mesh object to MOAB representation ...\n";
        MB_CHK_ERR( convert_tempest_mesh_private( m_source_type, m_source, m_source_set, m_source_entities,
                                                  &m_source_vertices ) );
        // SetMeshSet is the other populator of the ordered lists (a MOAB mesh loaded from file,
        // then converted TO Tempest); this is the reverse direction -- a Tempest Mesh built
        // natively and converted here TO MOAB -- and every reader of GetMeshEntitiesOrdered
        // (GetIMasks, SetDOFmapAssociation's tag_get_data on the ordered handle array, ...)
        // needs the same invariant regardless of which direction populated m_source_entities.
        set_ordered_from_range( m_source_entities, m_source_ordered );
        return moab::MB_SUCCESS;
    }
    else if( ctx == Remapper::TargetMesh )
    {
        if( outputEnabled ) std::cout << "Converting (target) TempestRemap Mesh object to MOAB representation ...\n";
        MB_CHK_ERR( convert_tempest_mesh_private( m_target_type, m_target, m_target_set, m_target_entities,
                                                  &m_target_vertices ) );
        set_ordered_from_range( m_target_entities, m_target_ordered );
        return moab::MB_SUCCESS;
    }
    else if( ctx != Remapper::DEFAULT )
    {
        if( outputEnabled ) std::cout << "Converting (overlap) TempestRemap Mesh object to MOAB representation ...\n";
        return convert_tempest_mesh_private( m_overlap_type, m_overlap, m_overlap_set, m_overlap_entities, nullptr );
    }
    else
    {
        MB_CHK_SET_ERR( MB_FAILURE, "Invalid IntersectionContext context provided" );
    }
}

#define NEW_CONVERT_LOGIC

#ifdef NEW_CONVERT_LOGIC
ErrorCode TempestRemapper::convert_tempest_mesh_private( TempestMeshType /*meshType*/,
                                                         Mesh* mesh,
                                                         EntityHandle& mesh_set,
                                                         Range& entities,
                                                         Range* vertices )
{
    const bool outputEnabled = ( TempestRemapper::verbose && is_root );
    const NodeVector& nodes  = mesh->nodes;
    const FaceVector& faces  = mesh->faces;

    moab::DebugOutput dbgprint( std::cout, this->rank, 0 );
    dbgprint.set_prefix( "[TempestToMOAB]: " );

    ReadUtilIface* iface;
    MB_CHK_SET_ERR( m_interface->query_interface( iface ), "Can't get reader interface" );

    // Set the data for the vertices
    std::vector< double* > arrays;
    std::vector< int > gidsv( nodes.size() );
    EntityHandle startv;
    MB_CHK_SET_ERR( iface->get_node_coords( 3, nodes.size(), 0, startv, arrays ), "Can't get node coords" );
    for( unsigned iverts = 0; iverts < nodes.size(); ++iverts )
    {
        const Node& node  = nodes[iverts];
        arrays[0][iverts] = node.x;
        arrays[1][iverts] = node.y;
        arrays[2][iverts] = node.z;
        gidsv[iverts]     = iverts + 1;
    }
    Range mbverts( startv, startv + nodes.size() - 1 );
    MB_CHK_SET_ERR( m_interface->add_entities( mesh_set, mbverts ), "Can't add entities" );
    // MB_CHK_SET_ERR( m_interface->tag_set_data( gidTag, mbverts, &gidsv[0] ), "Can't set global_id tag" );

    gidsv.clear();
    entities.clear();

    Tag srcParentTag, tgtParentTag;
    std::vector< int > srcParent( faces.size(), -1 ), tgtParent( faces.size(), -1 );
    std::vector< int > gidse( faces.size(), -1 );
    bool storeParentInfo = ( mesh->vecSourceFaceIx.size() > 0 );

    if( storeParentInfo )
    {
        int defaultInt = -1;
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetParent", 1, MB_TYPE_INTEGER, tgtParentTag,
                                                     MB_TAG_DENSE | MB_TAG_CREAT, &defaultInt ),
                        "can't create positive tag" );

        MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, srcParentTag,
                                                     MB_TAG_DENSE | MB_TAG_CREAT, &defaultInt ),
                        "can't create negative tag" );
    }

    // Let us first perform a full pass assuming arbitrary polygons. This is especially true for
    // overlap meshes.
    //   1. We do a first pass over faces, decipher edge size and group into categories based on
    //   element type
    //   2. Next we loop over type, and add blocks of elements into MOAB
    //   3. For each block within the loop, also update the connectivity of elements.
    {
        if( outputEnabled )
            dbgprint.printf( 0, "..Mesh size: Nodes [%zu]  Elements [%zu].\n", nodes.size(), faces.size() );
        std::vector< EntityHandle > mbcells( faces.size() );
        unsigned ntris = 0, nquads = 0, npolys = 0;
        std::vector< EntityHandle > conn( 16 );

        std::vector<int> sgids, tgids;
        Tag gidTag = m_interface->globalId_tag();
        if( storeParentInfo )
        {
            sgids.resize(mesh->vecSourceFaceIx.size());
            tgids.resize(mesh->vecTargetFaceIx.size());
            MB_CHK_SET_ERR( m_interface->tag_get_data( gidTag, m_covering_source_entities, &sgids[0] ),
                            "Can't get tag data" );
            MB_CHK_SET_ERR( m_interface->tag_get_data( gidTag, m_target_entities, &tgids[0] ),
                            "Can't get tag data" );
        }
        for( unsigned ifaces = 0; ifaces < faces.size(); ++ifaces )
        {
            const Face& face              = faces[ifaces];
            const unsigned num_v_per_elem = face.edges.size();

            for( unsigned iedges = 0; iedges < num_v_per_elem; ++iedges )
            {
                conn[iedges] = startv + face.edges[iedges].node[0];
            }

            switch( num_v_per_elem )
            {
                case 3:
                    // if( outputEnabled )
                    //     dbgprint.printf( 0, "....Block %d: Triangular Elements [%u].\n", iBlock++, nPolys[iType] );
                    MB_CHK_SET_ERR( m_interface->create_element( MBTRI, &conn[0], num_v_per_elem, mbcells[ifaces] ),
                                    "Can't get element connectivity" );
                    ntris++;
                    break;
                case 4:
                    // if( outputEnabled )
                    //     dbgprint.printf( 0, "....Block %d: Quadrilateral Elements [%u].\n", iBlock++, nPolys[iType] );
                    MB_CHK_SET_ERR( m_interface->create_element( MBQUAD, &conn[0], num_v_per_elem, mbcells[ifaces] ),
                                    "Can't get element connectivity" );
                    nquads++;
                    break;
                default:
                    // if( outputEnabled )
                    //     dbgprint.printf( 0, "....Block %d: Polygonal [%u] Elements [%u].\n", iBlock++, iType,
                    //                      nPolys[iType] );
                    MB_CHK_SET_ERR( m_interface->create_element( MBPOLYGON, &conn[0], num_v_per_elem, mbcells[ifaces] ),
                                    "Can't get element connectivity" );
                    npolys++;
                    break;
            }

            // gidse[ifaces] = ifaces + 1;

            if( storeParentInfo )
            {
                // srcParent[ifaces] = mesh->vecSourceFaceIx[ifaces] + 1;
                // tgtParent[ifaces] = mesh->vecTargetFaceIx[ifaces] + 1;
                srcParent[ifaces] = sgids[mesh->vecSourceFaceIx[ifaces]];
                tgtParent[ifaces] = tgids[mesh->vecTargetFaceIx[ifaces]];
                std::cout << "vecSourceFaceIx: " << mesh->vecSourceFaceIx[ifaces] << " vecTargetFaceIx: " << mesh->vecTargetFaceIx[ifaces] << " srcParent: " << srcParent[ifaces] << " tgtParent: " << tgtParent[ifaces] << "\n";
            }
        }

        if( ntris ) dbgprint.printf( 0, "....Triangular Elements [%u].\n", ntris );
        if( nquads ) dbgprint.printf( 0, "....Quadrangular Elements [%u].\n", nquads );
        if( npolys ) dbgprint.printf( 0, "....Polygonal Elements [%u].\n", npolys );

        MB_CHK_SET_ERR( m_interface->add_entities( mesh_set, &mbcells[0], mbcells.size() ), "Could not add entities" );

        MB_CHK_SET_ERR( m_interface->tag_set_data( gidTag, &mbcells[0], mbcells.size(), &gidse[0] ),
                        "Can't set global_id tag" );
#ifdef MOAB_HAVE_MPI
        MB_CHK_SET_ERR( m_pcomm->assign_global_ids(mesh_set, 2, 1, false, true, false ), "Unable to set global IDs" );
#endif

        if( storeParentInfo )
        {
            MB_CHK_SET_ERR( m_interface->tag_set_data( srcParentTag, &mbcells[0], mbcells.size(), &srcParent[0] ),
                            "Can't set tag data" );
            MB_CHK_SET_ERR( m_interface->tag_set_data( tgtParentTag, &mbcells[0], mbcells.size(), &tgtParent[0] ),
                            "Can't set tag data" );
        }

        // insert from mbcells to entities to preserve ordering
        std::copy( mbcells.begin(), mbcells.end(), range_inserter( entities ) );
    }

    if( vertices ) *vertices = mbverts;

    return MB_SUCCESS;
}

#else
ErrorCode TempestRemapper::convert_tempest_mesh_private( TempestMeshType meshType,
                                                         Mesh* mesh,
                                                         EntityHandle& mesh_set,
                                                         Range& entities,
                                                         Range* vertices )
{
    ErrorCode rval;

    const bool outputEnabled = ( TempestRemapper::verbose && is_root );
    const NodeVector& nodes  = mesh->nodes;
    const FaceVector& faces  = mesh->faces;

    moab::DebugOutput dbgprint( std::cout, this->rank, 0 );
    dbgprint.set_prefix( "[TempestToMOAB]: " );

    ReadUtilIface* iface;
    MB_CHK_SET_ERR( m_interface->query_interface( iface ), "Can't get reader interface" );

    Tag gidTag = m_interface->globalId_tag();

    // Set the data for the vertices
    std::vector< double* > arrays;
    std::vector< int > gidsv( nodes.size() );
    EntityHandle startv;
    MB_CHK_SET_ERR( iface->get_node_coords( 3, nodes.size(), 0, startv, arrays ), "Can't get node coords" );
    for( unsigned iverts = 0; iverts < nodes.size(); ++iverts )
    {
        const Node& node  = nodes[iverts];
        arrays[0][iverts] = node.x;
        arrays[1][iverts] = node.y;
        arrays[2][iverts] = node.z;
        gidsv[iverts]     = iverts + 1;
    }
    Range mbverts( startv, startv + nodes.size() - 1 );
    MB_CHK_SET_ERR( m_interface->add_entities( mesh_set, mbverts ), "Can't add entities" );
    MB_CHK_SET_ERR( m_interface->tag_set_data( gidTag, mbverts, &gidsv[0] ), "Can't set global_id tag" );

    gidsv.clear();
    entities.clear();

    Tag srcParentTag, tgtParentTag;
    std::vector< int > srcParent, tgtParent;
    bool storeParentInfo = ( mesh->vecSourceFaceIx.size() > 0 );

    if( storeParentInfo )
    {
        int defaultInt = -1;
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetParent", 1, MB_TYPE_INTEGER, tgtParentTag,
                                                     MB_TAG_DENSE | MB_TAG_CREAT, &defaultInt ),
                        "can't create positive tag" );

        MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, srcParentTag,
                                                     MB_TAG_DENSE | MB_TAG_CREAT, &defaultInt ),
                        "can't create negative tag" );
    }

    // Let us first perform a full pass assuming arbitrary polygons. This is especially true for
    // overlap meshes.
    //   1. We do a first pass over faces, decipher edge size and group into categories based on
    //   element type
    //   2. Next we loop over type, and add blocks of elements into MOAB
    //   3. For each block within the loop, also update the connectivity of elements.
    {
        if( outputEnabled )
            dbgprint.printf( 0, "..Mesh size: Nodes [%zu]  Elements [%zu].\n", nodes.size(), faces.size() );
        const int NMAXPOLYEDGES = 15;
        std::vector< unsigned > nPolys( NMAXPOLYEDGES, 0 );
        std::vector< std::vector< int > > typeNSeqs( NMAXPOLYEDGES );
        for( unsigned ifaces = 0; ifaces < faces.size(); ++ifaces )
        {
            const int iType = faces[ifaces].edges.size();
            nPolys[iType]++;
            typeNSeqs[iType].push_back( ifaces );
        }
        int iBlock = 0;
        for( unsigned iType = 0; iType < NMAXPOLYEDGES; ++iType )
        {
            if( !nPolys[iType] ) continue;  // Nothing to do

            const unsigned num_v_per_elem = iType;
            EntityHandle starte;  // Connectivity
            EntityHandle* conn;

            // Allocate the connectivity array, depending on the element type
            switch( num_v_per_elem )
            {
                case 3:
                    if( outputEnabled )
                        dbgprint.printf( 0, "....Block %d: Triangular Elements [%u].\n", iBlock++, nPolys[iType] );
                    MB_CHK_SET_ERR( iface->get_element_connect( nPolys[iType], num_v_per_elem, MBTRI, 0, starte, conn ),
                                    "Can't get element connectivity" );
                    break;
                case 4:
                    if( outputEnabled )
                        dbgprint.printf( 0, "....Block %d: Quadrilateral Elements [%u].\n", iBlock++, nPolys[iType] );
                    MB_CHK_SET_ERR( iface->get_element_connect( nPolys[iType], num_v_per_elem, MBQUAD, 0, starte,
                                                                conn ),
                                    "Can't get element connectivity" );
                    break;
                default:
                    if( outputEnabled )
                        dbgprint.printf( 0, "....Block %d: Polygonal [%u] Elements [%u].\n", iBlock++, iType,
                                         nPolys[iType] );
                    MB_CHK_SET_ERR( iface->get_element_connect( nPolys[iType], num_v_per_elem, MBPOLYGON, 0, starte,
                                                                conn ),
                                    "Can't get element connectivity" );
                    break;
            }

            Range mbcells( starte, starte + nPolys[iType] - 1 );
            m_interface->add_entities( mesh_set, mbcells );

            if( storeParentInfo )
            {
                srcParent.resize( mbcells.size(), -1 );
                tgtParent.resize( mbcells.size(), -1 );
            }

            std::vector< int > gids( typeNSeqs[iType].size() );
            for( unsigned ifaces = 0, offset = 0; ifaces < typeNSeqs[iType].size(); ++ifaces )
            {
                const int fIndex = typeNSeqs[iType][ifaces];
                const Face& face = faces[fIndex];
                // conn[offset++] = startv + face.edges[0].node[0];
                for( unsigned iedges = 0; iedges < face.edges.size(); ++iedges )
                {
                    conn[offset++] = startv + face.edges[iedges].node[0];
                }

                if( storeParentInfo )
                {
                    srcParent[ifaces] = mesh->vecSourceFaceIx[fIndex] + 1;
                    tgtParent[ifaces] = mesh->vecTargetFaceIx[fIndex] + 1;
                }

                gids[ifaces] = typeNSeqs[iType][ifaces] + 1;
            }
            MB_CHK_SET_ERR( m_interface->tag_set_data( gidTag, mbcells, &gids[0] ), "Can't set global_id tag" );

            if( meshType == OVERLAP_FILES )
            {
                // Now let us update the adjacency data, because some elements are new
                MB_CHK_SET_ERR( iface->update_adjacencies( starte, nPolys[iType], num_v_per_elem, conn ),
                                "Can't update adjacencies" );
                // Generate all adj entities dimension 1 and 2 (edges and faces/ tri or qua)
                Range edges;
                MB_CHK_SET_ERR( m_interface->get_adjacencies( mbcells, 1, true, edges, Interface::UNION ),
                                "Can't get edges" );
            }

            if( storeParentInfo )
            {
                MB_CHK_SET_ERR( m_interface->tag_set_data( srcParentTag, mbcells, &srcParent[0] ),
                                "Can't set tag data" );
                MB_CHK_SET_ERR( m_interface->tag_set_data( tgtParentTag, mbcells, &tgtParent[0] ),
                                "Can't set tag data" );
            }
            entities.merge( mbcells );
        }
    }

    if( vertices ) *vertices = mbverts;

    return MB_SUCCESS;
}
#endif

///////////////////////////////////////////////////////////////////////////////////

ErrorCode TempestRemapper::ConvertAllMeshesToTempest()
{
    // now, let us ensure we have a valid source and target mesh objects
    // if not, convert the source and target meshes to TempestRemap format
    if( this->m_source == nullptr )
    {
        // Convert the covering mesh to TempestRemap format
        MB_CHK_SET_ERR( this->ConvertMeshToTempest( moab::Remapper::SourceMesh ),
                        "Can't convert source mesh to TempestRemap format" );
    }
    if( this->m_covering_source == nullptr )
    {
        // Convert the covering mesh to TempestRemap format
        MB_CHK_SET_ERR( this->ConvertMeshToTempest( moab::Remapper::CoveringMesh ),
                        "Can't convert source coverage mesh to TempestRemap format" );
    }
    if( this->m_target == nullptr )
    {
        // Convert the covering mesh to TempestRemap format
        MB_CHK_SET_ERR( this->ConvertMeshToTempest( moab::Remapper::TargetMesh ),
                        "Can't convert target mesh to TempestRemap format" );
    }

    return moab::MB_SUCCESS;
}

ErrorCode TempestRemapper::ConvertMeshToTempest( Remapper::IntersectionContext ctx )
{
    const bool outputEnabled = ( TempestRemapper::verbose && is_root );

    // create a debug output object and set a prefix
    moab::DebugOutput dbgprint( std::cout, this->rank, 0 );
    dbgprint.set_prefix( "[MOABToTempest]: " );

    if( ctx == Remapper::SourceMesh )
    {
        if( !m_source ) m_source = new Mesh();
        // the conversion rebuilds the entity range from the set, so a cached MeshHasBoundary()
        // verdict for the previous contents no longer applies
        m_source_boundary_state = -1;
        if( outputEnabled ) dbgprint.printf( 0, "Converting (source) MOAB to TempestRemap Mesh representation ...\n" );
        MB_CHK_SET_ERR( convert_mesh_to_tempest_private( m_source, m_source_set, m_source_entities,
                                                         &m_source_vertices, m_source_ordered ),
                        "Can't convert source mesh to Tempest" );
        if( m_source_entities.size() == 0 && m_source_vertices.size() != 0 )
        {
            this->point_cloud_source = true;
        }
    }
    else if( ctx == Remapper::CoveringMesh )
    {
        if( !m_covering_source ) m_covering_source = new Mesh();
        if( outputEnabled )
            dbgprint.printf( 0, "Converting (covering source) MOAB to TempestRemap Mesh representation ...\n" );
        MB_CHK_SET_ERR( convert_mesh_to_tempest_private( m_covering_source, m_covering_source_set,
                                                         m_covering_source_entities, &m_covering_source_vertices,
                                                         m_covering_source_ordered ),
                        "Can't convert convering source mesh to TempestRemap format" );
    }
    else if( ctx == Remapper::TargetMesh )
    {
        if( !m_target ) m_target = new Mesh();
        m_target_boundary_state = -1;
        if( outputEnabled ) dbgprint.printf( 0, "Converting (target) MOAB to TempestRemap Mesh representation ...\n" );
        MB_CHK_SET_ERR( convert_mesh_to_tempest_private( m_target, m_target_set, m_target_entities,
                                                         &m_target_vertices, m_target_ordered ),
                        "Can't convert target mesh to Tempest" );
        if( m_target_entities.size() == 0 && m_target_vertices.size() != 0 ) this->point_cloud_target = true;
    }
    else if( ctx == Remapper::OverlapMesh )  // Overlap mesh
    {
        if( !m_overlap ) m_overlap = new Mesh();
        if( outputEnabled ) dbgprint.printf( 0, "Converting (overlap) MOAB to TempestRemap Mesh representation ...\n" );
        MB_CHK_SET_ERR( ConvertOverlapMeshSourceOrdered(), "Can't convert overlap mesh to Tempest" );
    }
    else
    {
        MB_CHK_SET_ERR( MB_FAILURE, "Invalid IntersectionContext context provided" );
    }

    return moab::MB_SUCCESS;
}

void TempestRemapper::OrderedEntities::build_lookup()
{
    lookup.resize( handles.size() );
    for( size_t i = 0; i < handles.size(); ++i ) lookup[i] = std::make_pair( handles[i], (int)i );
    std::sort( lookup.begin(), lookup.end() );
}

int TempestRemapper::OrderedEntities::index_of( moab::EntityHandle eh ) const
{
    auto it = std::lower_bound( lookup.begin(), lookup.end(), std::make_pair( eh, -1 ) );
    if( it == lookup.end() || it->first != eh ) return -1;
    return it->second;
}

const std::vector< moab::EntityHandle >& TempestRemapper::GetMeshEntitiesOrdered(
    Remapper::IntersectionContext ctx ) const
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_ordered.handles;
        case Remapper::TargetMesh:
            return m_target_ordered.handles;
        case Remapper::OverlapMesh:
            return m_overlap_ordered.handles;
        case Remapper::CoveringMesh:
            return m_covering_source_ordered.handles;
        case Remapper::DEFAULT:
        default:
            MB_SET_ERR_RET_VAL( "Invalid context passed to GetMeshEntitiesOrdered", m_overlap_ordered.handles );
    }
}

int TempestRemapper::GetMeshEntityIndex( Remapper::IntersectionContext ctx, moab::EntityHandle eh ) const
{
    switch( ctx )
    {
        case Remapper::SourceMesh:
            return m_source_ordered.index_of( eh );
        case Remapper::TargetMesh:
            return m_target_ordered.index_of( eh );
        case Remapper::OverlapMesh:
            return m_overlap_ordered.index_of( eh );
        case Remapper::CoveringMesh:
            return m_covering_source_ordered.index_of( eh );
        case Remapper::DEFAULT:
        default:
            return -1;
    }
}

moab::ErrorCode TempestRemapper::AppendCoverageEntities( const std::vector< moab::EntityHandle >& cells,
                                                         const moab::Range& vertices )
{
    if( cells.empty() ) return MB_SUCCESS;
    if( !m_covering_source_set ) MB_SET_ERR( MB_FAILURE, "no covering set to extend" );
    for( EntityHandle eh : cells )
        if( m_covering_source_ordered.index_of( eh ) >= 0 )
            MB_SET_ERR( MB_FAILURE, "cell is already part of the coverage" );
    const size_t nOrderedBefore = m_covering_source_ordered.handles.size();
    MB_CHK_ERR( m_interface->add_entities( m_covering_source_set, cells.data(), (int)cells.size() ) );
    if( !vertices.empty() ) MB_CHK_ERR( m_interface->add_entities( m_covering_source_set, vertices ) );
    for( EntityHandle eh : cells )
        m_covering_source_entities.insert( eh );
    m_covering_source_vertices.merge( vertices );
    m_covering_source_ordered.handles.insert( m_covering_source_ordered.handles.end(), cells.begin(), cells.end() );
    m_covering_source_ordered.build_lookup();

    // Keep the TempestRemap coverage mesh, once built, in step with the entity list: every
    // later DoF association, kernel and nodal-area assembly pairs Tempest face i with ordered
    // entity i, and a second map on the same intersection would otherwise read past the
    // mesh. The new faces go behind the existing ones, in the order given, so every index the
    // current map holds stays valid; their areas are computed when the next map starts.
    if( m_covering_source && !m_covering_source->faces.empty() )
    {
        Mesh& mesh = *m_covering_source;
        if( mesh.faces.size() != nOrderedBefore )
            MB_SET_ERR( MB_FAILURE, "coverage TempestRemap mesh has " << mesh.faces.size() << " faces for "
                                                                       << nOrderedBefore
                                                                       << " ordered cells; cannot extend it in place" );
        // Nodes are found by exact coordinates: the conversion may have merged coincident
        // nodes, so Tempest node i need not be coverage vertex i. Coverage vertices are exact
        // copies of the owner's, so a shared vertex matches its node bitwise.
        std::map< std::array< double, 3 >, int > nodeOf;
        for( size_t i = 0; i < mesh.nodes.size(); i++ )
            nodeOf[{ { mesh.nodes[i].x, mesh.nodes[i].y, mesh.nodes[i].z } }] = static_cast< int >( i );
        for( EntityHandle eh : cells )
        {
            const EntityHandle* conn = nullptr;
            int nconn                = 0;
            MB_CHK_ERR( m_interface->get_connectivity( eh, conn, nconn ) );
            // account for padded polygons
            while( nconn > 3 && conn[nconn - 2] == conn[nconn - 1] )
                nconn--;
            std::vector< int > nodeIdx;
            nodeIdx.reserve( nconn );
            for( int k = 0; k < nconn; k++ )
            {
                double xyz[3];
                MB_CHK_ERR( m_interface->get_coords( &conn[k], 1, xyz ) );
                const std::array< double, 3 > key = { { xyz[0], xyz[1], xyz[2] } };
                std::map< std::array< double, 3 >, int >::iterator it = nodeOf.find( key );
                int idx;
                if( it == nodeOf.end() )
                {
                    idx = static_cast< int >( mesh.nodes.size() );
                    mesh.nodes.push_back( Node( xyz[0], xyz[1], xyz[2] ) );
                    nodeOf[key] = idx;
                }
                else
                    idx = it->second;
                nodeIdx.push_back( idx );
            }
            // Merging coincident nodes can leave an edge of zero length, which is how a cell
            // touching a pole is stored; the converter removes those edges (RemoveZeroEdges),
            // so a collapsed quad is a triangle in the mesh and must be one here too.
            std::vector< int > collapsed;
            collapsed.reserve( nodeIdx.size() );
            for( size_t k = 0; k < nodeIdx.size(); k++ )
                if( collapsed.empty() || collapsed.back() != nodeIdx[k] ) collapsed.push_back( nodeIdx[k] );
            while( collapsed.size() > 1 && collapsed.front() == collapsed.back() )
                collapsed.pop_back();
            if( collapsed.size() < 3 )
                MB_SET_ERR( MB_FAILURE, "coverage cell " << eh << " collapses to " << collapsed.size()
                                                         << " distinct nodes; it has no area" );
            Face face( static_cast< int >( collapsed.size() ) );
            for( size_t k = 0; k < collapsed.size(); k++ )
                face.SetNode( static_cast< int >( k ), collapsed[k] );
            mesh.faces.push_back( face );
        }
        // derived structures are rebuilt on demand by their users
        mesh.edgemap.clear();
        mesh.revnodearray.clear();
    }
    return MB_SUCCESS;
}

moab::ErrorCode TempestRemapper::MeshHasBoundary( Remapper::IntersectionContext ctx, bool& hasBoundary )
{
    int* state                  = nullptr;
    const moab::Range* entities = nullptr;
    bool pointCloud             = false;
    switch( ctx )
    {
        case Remapper::SourceMesh:
            state      = &m_source_boundary_state;
            entities   = &m_source_entities;
            pointCloud = point_cloud_source;
            break;
        case Remapper::TargetMesh:
            state      = &m_target_boundary_state;
            entities   = &m_target_entities;
            pointCloud = point_cloud_target;
            break;
        default:
            MB_SET_ERR( MB_FAILURE, "MeshHasBoundary: only the source and target contexts have a boundary" );
    }
    if( *state >= 0 )
    {
        hasBoundary = ( *state == 1 );
        return MB_SUCCESS;
    }

    // Edges used by exactly one local cell: this rank's skin, which is the mesh boundary plus
    // the partition cuts.
    std::vector< std::pair< EntityHandle, EntityHandle > > skin;
    if( !pointCloud && !entities->empty() )
    {
        std::map< std::pair< EntityHandle, EntityHandle >, int > edgeUse;
        std::vector< EntityHandle > storage;
        for( Range::const_iterator it = entities->begin(); it != entities->end(); ++it )
        {
            const EntityHandle* conn = nullptr;
            int nconn                = 0;
            MB_CHK_ERR( m_interface->get_connectivity( *it, conn, nconn, true, &storage ) );
            for( int j = 0; j < nconn; j++ )
            {
                EntityHandle a = conn[j], b = conn[( j + 1 ) % nconn];
                if( a == b ) continue;  // degenerate (pole) edge of a collapsed quad
                if( a > b ) std::swap( a, b );
                edgeUse[std::make_pair( a, b )]++;
            }
        }
        for( std::map< std::pair< EntityHandle, EntityHandle >, int >::const_iterator kv = edgeUse.begin();
             kv != edgeUse.end(); ++kv )
        {
            if( kv->second != 1 ) continue;
            const EntityHandle ev[2] = { kv->first.first, kv->first.second };
            // Two distinct vertices at one position (an unmerged pole) close the mesh geometrically.
            double xyz[6];
            MB_CHK_ERR( m_interface->get_coords( ev, 2, xyz ) );
            if( xyz[0] == xyz[3] && xyz[1] == xyz[4] && xyz[2] == xyz[5] ) continue;
            skin.push_back( kv->first );
        }
    }

    int local = 0;
#ifdef MOAB_HAVE_MPI
    if( is_parallel && m_pcomm )
    {
        // An edge the partition cut in two carries one face on each of the two ranks that meet
        // there, so a rank cannot tell it from a boundary edge by looking at its own share, nor
        // at which ranks share its vertices: a hole whose rim lies along the cut has both
        // endpoints shared and still has no second face anywhere. Sum the uses of each edge
        // over the ranks instead. An edge is keyed by the (owning rank, owning handle) pair of
        // each of its vertices, which every rank sharing that vertex agrees on; each rank sends
        // its once-used edges to a rank derived from the key, and a key that arrives exactly
        // once is used once in the whole mesh. Collective: every rank takes part, including one
        // with no candidate edges at all.
        moab::TupleList tl;
        tl.initialize( 3, 0, 2, 0, std::max< size_t >( 1, skin.size() ) );
        tl.enableWriteAccess();
        tl.set_n( 0 );
        for( size_t e = 0; e < skin.size(); e++ )
        {
            int pa = 0, pb = 0;
            EntityHandle ha = 0, hb = 0;
            MB_CHK_ERR( m_pcomm->get_owner_handle( skin[e].first, pa, ha ) );
            MB_CHK_ERR( m_pcomm->get_owner_handle( skin[e].second, pb, hb ) );
            if( pb < pa || ( pb == pa && hb < ha ) )
            {
                std::swap( pa, pb );
                std::swap( ha, hb );
            }
            unsigned long long hash = 1469598103934665603ULL;
            const unsigned long long parts[4] = { (unsigned long long)pa, (unsigned long long)ha,
                                                  (unsigned long long)pb, (unsigned long long)hb };
            for( int q = 0; q < 4; q++ )
            {
                hash ^= parts[q];
                hash *= 1099511628211ULL;
            }
            const unsigned n       = tl.get_n();
            tl.vi_wr[3 * n]        = (int)( hash % (unsigned long long)size );
            tl.vi_wr[3 * n + 1]    = pa;
            tl.vi_wr[3 * n + 2]    = pb;
            tl.vul_wr[2 * n]       = ha;
            tl.vul_wr[2 * n + 1]   = hb;
            tl.inc_n();
        }
        ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
        std::map< std::array< unsigned long long, 4 >, int > uses;
        for( unsigned i = 0; i < tl.get_n(); i++ )
        {
            const std::array< unsigned long long, 4 > key = { { (unsigned long long)tl.vi_wr[3 * i + 1],
                                                                (unsigned long long)tl.vi_wr[3 * i + 2],
                                                                (unsigned long long)tl.vul_wr[2 * i],
                                                                (unsigned long long)tl.vul_wr[2 * i + 1] } };
            uses[key]++;
        }
        for( std::map< std::array< unsigned long long, 4 >, int >::const_iterator kv = uses.begin();
             kv != uses.end(); ++kv )
            if( kv->second == 1 )
            {
                local = 1;
                break;
            }
    }
    else
#endif
        local = ( skin.empty() ? 0 : 1 );

    int global = local;
#ifdef MOAB_HAVE_MPI
    if( is_parallel && m_pcomm )
        MPI_Allreduce( &local, &global, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );
#endif
    *state      = global;
    hasBoundary = ( global == 1 );
    return MB_SUCCESS;
}

ErrorCode TempestRemapper::convert_mesh_to_tempest_private( Mesh* mesh,
                                                            EntityHandle mesh_set,
                                                            moab::Range& elems,
                                                            moab::Range* pverts,
                                                            OrderedEntities& ordered )
{
    NodeVector& nodes = mesh->nodes;
    FaceVector& faces = mesh->faces;

    elems.clear();
    MB_CHK_ERR( m_interface->get_entities_by_dimension( mesh_set, 2, elems ) );

    const size_t nelems = elems.size();

    // resize the number of elements in Tempest mesh
    faces.resize( nelems );

    // Collect the unique vertices of all the elements, and a vertex handle -> local index lookup.
    // Range::index() is O(#pairs) per call and std::map is O(log n) with poor locality, and
    // Core::get_connectivity( Range, Range ) sorts and merges blockwise; for tens of millions of
    // cells all three dominate the conversion. Vertex handles of one mesh are normally dense in
    // [hmin, hmax], so a flat array indexed by (handle - hmin) gives an O(1) lookup and the
    // sorted unique vertex Range falls out of a single scan of that array.
    Range verts;
    std::vector< int > flatIndex;        // (handle - hmin) -> local vertex index, -1 if unused
    EntityHandle hmin = 0;
    std::vector< EntityHandle > sortedVerts;  // fallback: sorted unique vertex handles
    bool useFlat = false;
    if( nelems > 0 )
    {
        EntityHandle hmax = 0;
        hmin              = ~(EntityHandle)0;
        size_t nconn      = 0;
        for( Range::const_iterator it = elems.begin(); it != elems.end(); ++it )
        {
            const EntityHandle* conn;
            int nn;
            MB_CHK_ERR( m_interface->get_connectivity( *it, conn, nn ) );
            nconn += nn;
            for( int k = 0; k < nn; ++k )
            {
                if( conn[k] < hmin ) hmin = conn[k];
                if( conn[k] > hmax ) hmax = conn[k];
            }
        }
        const size_t span = ( nconn > 0 ) ? (size_t)( hmax - hmin ) + 1 : 0;
        // dense enough (handles of one entity type are contiguous in practice): use the flat array
        useFlat = ( span > 0 && span <= 8 * nconn + 1024 );
        if( useFlat )
        {
            flatIndex.assign( span, -1 );
            for( Range::const_iterator it = elems.begin(); it != elems.end(); ++it )
            {
                const EntityHandle* conn;
                int nn;
                MB_CHK_ERR( m_interface->get_connectivity( *it, conn, nn ) );
                for( int k = 0; k < nn; ++k )
                    flatIndex[conn[k] - hmin] = 0;
            }
            int count = 0;
            size_t runStart = 0;
            bool inRun      = false;
            for( size_t h = 0; h <= span; ++h )
            {
                const bool used = ( h < span && flatIndex[h] >= 0 );
                if( used )
                {
                    flatIndex[h] = count++;
                    if( !inRun ) runStart = h;
                    inRun = true;
                }
                else if( inRun )
                {
                    verts.insert( verts.end(), hmin + runStart, hmin + h - 1 );
                    inRun = false;
                }
            }
        }
        else
        {
            MB_CHK_ERR( m_interface->get_connectivity( elems, verts ) );
            sortedVerts.assign( verts.begin(), verts.end() );
        }
    }
    if( verts.size() == 0 )
    {
        MB_CHK_ERR( m_interface->get_entities_by_dimension( mesh_set, 0, verts ) );
    }
    // assert(verts.size() > 0); // If not, this may be an invalid mesh ! possible for unbalanced loads
    auto vertexIndex = [&]( EntityHandle h ) -> int {
        if( useFlat ) return flatIndex[h - hmin];
        auto it = std::lower_bound( sortedVerts.begin(), sortedVerts.end(), h );
        return ( it != sortedVerts.end() && *it == h ) ? (int)( it - sortedVerts.begin() ) : -1;
    };

    // Tempest face order is ascending GLOBAL_ID, ties (e.g. GLOBAL_ID unset) broken by handle.
    // Handle order is an accident of file layout and, in parallel, of migration arrival order;
    // ordering by GLOBAL_ID makes every downstream accumulation over faces (areas, DoF maps,
    // overlap-piece sums) identical for any element order and any decomposition. The ordered
    // handle list is kept in `ordered` so callers can pair Tempest face i with its entity.
    std::vector< int > globIds( nelems );
    moab::Tag gid = m_interface->globalId_tag();
    if( nelems ) MB_CHK_ERR( m_interface->tag_get_data( gid, elems, &globIds[0] ) );
    std::vector< size_t > sortedIdx( nelems );
    std::iota( sortedIdx.begin(), sortedIdx.end(), 0 );
    std::stable_sort( sortedIdx.begin(), sortedIdx.end(),
                      [&globIds]( size_t i1, size_t i2 ) { return globIds[i1] < globIds[i2]; } );

    ordered.clear();
    ordered.handles.resize( nelems );
    for( unsigned iface = 0; iface < nelems; ++iface )
    {
        Face& face             = faces[iface];
        EntityHandle ehandle   = elems[sortedIdx[iface]];
        ordered.handles[iface] = ehandle;

        // get the connectivity for each edge
        const EntityHandle* connectface;
        int nnodesf;
        MB_CHK_ERR( m_interface->get_connectivity( ehandle, connectface, nnodesf ) );
        // account for padded polygons
        while( connectface[nnodesf - 2] == connectface[nnodesf - 1] && nnodesf > 3 )
            nnodesf--;

        face.edges.resize( nnodesf );
        for( int iverts = 0; iverts < nnodesf; ++iverts )
        {
            int indx = vertexIndex( connectface[iverts] );
            assert( indx >= 0 );
            face.SetNode( iverts, indx );
        }
    }
    ordered.build_lookup();

    unsigned nnodes = verts.size();
    nodes.resize( nnodes );

    // Set the data for the vertices
    std::vector< double > coordx( nnodes ), coordy( nnodes ), coordz( nnodes );
    MB_CHK_ERR( m_interface->get_coords( verts, &coordx[0], &coordy[0], &coordz[0] ) );
    for( unsigned inode = 0; inode < nnodes; ++inode )
    {
        Node& node = nodes[inode];
        node.x     = coordx[inode];
        node.y     = coordy[inode];
        node.z     = coordz[inode];
    }
    coordx.clear();
    coordy.clear();
    coordz.clear();

    mesh->RemoveCoincidentNodes();
    mesh->RemoveZeroEdges();

    // Generate reverse node array and edge map
    if( constructEdgeMap ) mesh->ConstructEdgeMap( false );
    // mesh->ConstructReverseNodeArray();

    // mesh->Validate();

    if( pverts )
    {
        pverts->clear();
        *pverts = verts;
    }
    verts.clear();

    return MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////////

// Canonical geometric key for an overlap polygon: its lexicographically smallest vertex.
// A source cell and a target cell can meet in two disjoint polygons (routinely so where a
// cubed-sphere cell wraps an RLL cell near the poles), and those two pieces share both parent
// GLOBAL_IDs, so the parents alone do not order them. Their pre-sort index does, but that is
// the assembly order -- it moves with the element order and with the decomposition, and two
// adjacent terms exchanged in a running sum change the accumulated cell area in the last bit.
// The overlap geometry itself is bitwise invariant (verified), so the vertex breaks the tie
// identically everywhere.
struct OverlapGeomKey
{
    double x, y, z;
    bool operator<( const OverlapGeomKey& o ) const
    {
        if( x != o.x ) return x < o.x;
        if( y != o.y ) return y < o.y;
        return z < o.z;
    }
    bool operator!=( const OverlapGeomKey& o ) const
    {
        return x != o.x || y != o.y || z != o.z;
    }
};

static bool OverlapOrderComparator( const std::array< int, 4 >& a,
                                    const std::array< int, 4 >& b,
                                    const std::vector< OverlapGeomKey >& geom )
{
    if( std::get< 1 >( a ) != std::get< 1 >( b ) ) return std::get< 1 >( a ) < std::get< 1 >( b );
    if( std::get< 3 >( a ) != std::get< 3 >( b ) ) return std::get< 3 >( a ) < std::get< 3 >( b );
    const OverlapGeomKey& ga = geom[std::get< 0 >( a )];
    const OverlapGeomKey& gb = geom[std::get< 0 >( b )];
    if( ga != gb ) return ga < gb;
    return std::get< 0 >( a ) < std::get< 0 >( b );
}

moab::ErrorCode moab::TempestRemapper::GetOverlapAugmentedEntities( moab::Range& sharedGhostEntities )
{
    sharedGhostEntities.clear();
#ifdef MOAB_HAVE_MPI

    // Remove entities in the intersection mesh that are part of the ghosted overlap
    if( is_parallel )
    {
        moab::Range allents;
        MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( m_overlap_set, 2, allents ),
                        "Getting entities dim 2 failed" );

        moab::Range sharedents;
        moab::Tag ghostTag;
        std::vector< int > ghFlags( allents.size() );
        MB_CHK_ERR( m_interface->tag_get_handle( "ORIG_PROC", ghostTag ) );
        MB_CHK_ERR( m_interface->tag_get_data( ghostTag, allents, &ghFlags[0] ) );
        for( unsigned i = 0; i < allents.size(); ++i )
            if( ghFlags[i] >= 0 )                 // it means it is a ghost overlap element
                sharedents.insert( allents[i] );  // this should not participate in smat!

        allents = subtract( allents, sharedents );

        // Get connectivity from all ghosted elements and filter out
        // the vertices that are not owned
        moab::Range ownedverts, sharedverts;
        MB_CHK_SET_ERR( m_interface->get_connectivity( allents, ownedverts ), "Deleting entities dim 0 failed" );
        MB_CHK_SET_ERR( m_interface->get_connectivity( sharedents, sharedverts ), "Deleting entities dim 0 failed" );
        sharedverts = subtract( sharedverts, ownedverts );
        // MB_CHK_SET_ERR( m_interface->remove_entities(m_overlap_set, sharedents), // "Deleting entities dim 2 failed" ); MB_CHK_SET_ERR( m_interface->remove_entities(m_overlap_set,
        // sharedverts), "Deleting entities dim 0 failed" );

        sharedGhostEntities.merge( sharedents );
        // sharedGhostEntities.merge(sharedverts);
    }
#endif
    return moab::MB_SUCCESS;
}

ErrorCode TempestRemapper::ConvertOverlapMeshSourceOrdered()
{
    m_overlap_entities.clear();
    MB_CHK_ERR( m_interface->get_entities_by_dimension( m_overlap_set, 2, m_overlap_entities ) );
    size_t n_overlap_entitites = m_overlap_entities.size();

    // Allocate for the overlap mesh
    if( !m_overlap ) m_overlap = new Mesh();

    // Per overlap face: { original index, source local index, target local index, target GLOBAL_ID }.
    // The sort key is (source local index, target GLOBAL_ID, original index): local indices are
    // GLOBAL_ID-ordered, so within one source face the pieces are visited in ascending target
    // GLOBAL_ID -- also for pieces whose target is owned by another rank (local index -1), which
    // keeps the per-source accumulations identical on every rank that holds the source face.
    std::vector< std::array< int, 4 > > sorted_overlap_order( n_overlap_entitites,
                                                              std::array< int, 4 >( { -1, -1, -1, -1 } ) );
    {
        Tag srcParentTag, tgtParentTag;
        MB_CHK_ERR( m_interface->tag_get_handle( "SourceParent", srcParentTag ) );
        MB_CHK_ERR( m_interface->tag_get_handle( "TargetParent", tgtParentTag ) );
        // Overlap mesh: resize the source and target connection arrays
        m_overlap->vecTargetFaceIx.resize( n_overlap_entitites );
        m_overlap->vecSourceFaceIx.resize( n_overlap_entitites );

        // We need a global to local numbering
        Tag gidtag = m_interface->globalId_tag();
        // Local (Tempest face) indices follow the GLOBAL_ID-ordered handle lists, not the ranges.
        const std::vector< EntityHandle >& src_ordered = m_covering_source_ordered.handles;
        const std::vector< EntityHandle >& tgt_ordered = m_target_ordered.handles;
        std::vector< int > gids_src( src_ordered.size(), -1 ), gids_tgt( tgt_ordered.size(), -1 );
        if( !src_ordered.empty() )
            MB_CHK_ERR( m_interface->tag_get_data( gidtag, src_ordered.data(), src_ordered.size(), gids_src.data() ) );
        if( !tgt_ordered.empty() )
            MB_CHK_ERR( m_interface->tag_get_data( gidtag, tgt_ordered.data(), tgt_ordered.size(), gids_tgt.data() ) );

        // Global-id -> local-index lookup.
        //
        // This used to be a std::find() over the whole gid vector for every overlap
        // element, making the loop below O(n_overlap * n_source).  On a 288k-cell RLL
        // source that single std::find accounted for 68% of total runtime (13029 of
        // 19243 samples).  Build the index once instead, so each lookup is O(1) and
        // the loop becomes O(n_overlap + n_source).
        //
        // Insert with first-occurrence-wins so the result matches what std::find
        // returned when a global id appears more than once.
        auto build_index = []( const std::vector< int >& gids ) {
            std::unordered_map< int, int > index;
            index.reserve( gids.size() * 2 );
            for( size_t i = 0; i < gids.size(); i++ )
                index.emplace( gids[i], static_cast< int >( i ) );
            return index;
        };

        std::unordered_map< int, int > index_src, index_tgt;
        if( !offlineWorkflow )
        {
            index_src = build_index( gids_src );
            index_tgt = build_index( gids_tgt );
        }

        auto find_lid = [this]( const std::unordered_map< int, int >& index, int gid ) -> int {
            if( offlineWorkflow ) return gid - 1;
            auto it = index.find( gid );
            return ( it != index.end() ? it->second : -1 );
        };

        std::vector< int > ghFlags;
        if( is_parallel )
        {
            Tag ghostTag;
            ghFlags.resize( n_overlap_entitites );
            MB_CHK_SET_ERR( m_interface->tag_get_handle( "ORIG_PROC", ghostTag ), "Could not find ORIG_PROC tag" );
            MB_CHK_ERR( m_interface->tag_get_data( ghostTag, m_overlap_entities, ghFlags.data() ) );
        }

        // Overlap mesh: resize the source and target connection arrays
        std::vector< int > rbids_src( n_overlap_entitites ), rbids_tgt( n_overlap_entitites );
        MB_CHK_ERR( m_interface->tag_get_data( srcParentTag, m_overlap_entities, rbids_src.data() ) );
        MB_CHK_ERR( m_interface->tag_get_data( tgtParentTag, m_overlap_entities, rbids_tgt.data() ) );

        for( size_t ix = 0; ix < n_overlap_entitites; ++ix )
        {
            std::get< 0 >( sorted_overlap_order[ix] ) = ix;
            std::get< 1 >( sorted_overlap_order[ix] ) = find_lid( index_src, rbids_src[ix] );
            assert( std::get< 1 >( sorted_overlap_order[ix] ) >= 0 );
            if( is_parallel && ghFlags[ix] >= 0 )
            {
                // Ghost overlap element: its target cell lives on the rank that owns this element.
                // Weight contributions for this element are computed on that owning rank (where the
                // element has ORIG_PROC=-1 and a valid local target face index).  Using -1 here
                // ensures the element is skipped on this rank to avoid double-counting.
                std::get< 2 >( sorted_overlap_order[ix] ) = -1;
            }
            else
                std::get< 2 >( sorted_overlap_order[ix] ) = find_lid( index_tgt, rbids_tgt[ix] );
            std::get< 3 >( sorted_overlap_order[ix] ) = rbids_tgt[ix];
        }
        // order by source parent, then target parent GLOBAL_ID, then original index (a fixed
        // total order, so the result does not depend on how the overlap set was assembled)
        // Lexicographically smallest vertex of each overlap polygon, to break ties between two
        // pieces that share both parents.
        std::vector< OverlapGeomKey > overlapGeom( n_overlap_entitites );
        for( size_t ix = 0; ix < n_overlap_entitites; ++ix )
        {
            const EntityHandle* conn = nullptr;
            int nconn                = 0;
            MB_CHK_ERR( m_interface->get_connectivity( m_overlap_entities[ix], conn, nconn ) );
            std::vector< double > xyz( 3 * nconn );
            MB_CHK_ERR( m_interface->get_coords( conn, nconn, xyz.data() ) );
            OverlapGeomKey best{ xyz[0], xyz[1], xyz[2] };
            for( int iv = 1; iv < nconn; ++iv )
            {
                OverlapGeomKey cand{ xyz[3 * iv], xyz[3 * iv + 1], xyz[3 * iv + 2] };
                if( cand < best ) best = cand;
            }
            overlapGeom[ix] = best;
        }
        std::sort( sorted_overlap_order.begin(), sorted_overlap_order.end(),
                   [&overlapGeom]( const std::array< int, 4 >& a, const std::array< int, 4 >& b ) {
                       return OverlapOrderComparator( a, b, overlapGeom );
                   } );

        m_overlap_ordered.clear();
        m_overlap_ordered.handles.resize( n_overlap_entitites );
        for( unsigned ie = 0; ie < n_overlap_entitites; ++ie )
        {
            m_overlap->vecSourceFaceIx[ie]  = std::get< 1 >( sorted_overlap_order[ie] );
            m_overlap->vecTargetFaceIx[ie]  = std::get< 2 >( sorted_overlap_order[ie] );
            m_overlap_ordered.handles[ie]   = m_overlap_entities[std::get< 0 >( sorted_overlap_order[ie] )];
        }
        m_overlap_ordered.build_lookup();
    }

    FaceVector& faces = m_overlap->faces;
    faces.resize( n_overlap_entitites );

    Range verts;
    // let us now get the vertices from all the elements
    MB_CHK_ERR( m_interface->get_connectivity( m_overlap_entities, verts ) );

    std::map< EntityHandle, int > indxMap;
    {
        int j = 0;
        for( Range::iterator it = verts.begin(); it != verts.end(); ++it )
            indxMap[*it] = j++;
    }

    for( unsigned ifac = 0; ifac < m_overlap_entities.size(); ++ifac )
    {
        const unsigned iface = std::get< 0 >( sorted_overlap_order[ifac] );
        Face& face           = faces[ifac];
        EntityHandle ehandle = m_overlap_entities[iface];

        // get the connectivity for each edge
        const EntityHandle* connectface;
        int nnodesf;
        MB_CHK_ERR( m_interface->get_connectivity( ehandle, connectface, nnodesf ) );

        face.edges.resize( nnodesf );
        for( int iverts = 0; iverts < nnodesf; ++iverts )
        {
            int indx = indxMap[connectface[iverts]];
            assert( indx >= 0 );
            face.SetNode( iverts, indx );
        }
    }
    indxMap.clear();
    sorted_overlap_order.clear();

    unsigned nnodes   = verts.size();
    NodeVector& nodes = m_overlap->nodes;
    nodes.resize( nnodes );

    // Set the data for the vertices
    std::vector< double > coordx( nnodes ), coordy( nnodes ), coordz( nnodes );
    MB_CHK_ERR( m_interface->get_coords( verts, &coordx[0], &coordy[0], &coordz[0] ) );
    for( unsigned inode = 0; inode < nnodes; ++inode )
    {
        Node& node = nodes[inode];
        node.x     = coordx[inode];
        node.y     = coordy[inode];
        node.z     = coordz[inode];
    }
    coordx.clear();
    coordy.clear();
    coordz.clear();
    verts.clear();

    // ideally, we should do these in MOAB after intersction computation
    // m_overlap->RemoveZeroEdges();
    // m_overlap->RemoveCoincidentNodes( false );

    // Generate reverse node array and edge map
    // if ( constructEdgeMap ) m_overlap->ConstructEdgeMap(false);
    // m_overlap->ConstructReverseNodeArray();

    // For now, comment out validation; not needed
    // m_overlap->Validate();

    // all done. return success
    return MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestRemapper::WriteTempestIntersectionMesh( std::string strOutputFileName,
                                                                     const bool fAllParallel,
                                                                     const bool fInputConcave,
                                                                     const bool fOutputConcave )
{

    // Let us alos write out the TempestRemap equivalent so that we can do some verification checks
    if( fAllParallel )
    {
        if( is_root && size == 1 )
        {
            this->m_source->CalculateFaceAreas( fInputConcave );
            this->m_target->CalculateFaceAreas( fOutputConcave );
        }
        else
        {
            // Perform reduction and write from root processor
            this->m_source->CalculateFaceAreas( fInputConcave );
            this->m_covering_source->CalculateFaceAreas( fInputConcave );
            this->m_target->CalculateFaceAreas( fOutputConcave );
        }
    }
    else
    {
        this->m_source->CalculateFaceAreas( fInputConcave );
        this->m_target->CalculateFaceAreas( fOutputConcave );
    }

    // The overlap mesh is written by TempestRemap's own NetCDF writer (Mesh::Write). This is
    // forwarded to libTempestRemap and cannot go through the MBNcDispatch layer; guard it in
    // one place and skip with a notice when NetCDF is unavailable.
#ifdef MOAB_HAVE_NETCDF
    this->m_overlap->Write( strOutputFileName.c_str(), NcFile::Netcdf4 );
#else
    if( is_root ) std::cout << "NetCDF is not configured. Intersection mesh write will be skipped...\n";
#endif

    return moab::MB_SUCCESS;
}

// Fill an ordered handle list from a Range with the same rule convert_mesh_to_tempest_private
// uses: ascending GLOBAL_ID, ties broken by handle. Needed when a context is populated directly
// from a set (a map read from file) instead of by building a TempestRemap Mesh, so that the
// entity order a map's local DoF indices refer to is the same in both cases -- and, being
// GLOBAL_ID-based, independent of the decomposition.
void TempestRemapper::set_ordered_from_range( const moab::Range& elems, OrderedEntities& ordered )
{
    ordered.clear();
    const size_t n = elems.size();
    if( !n ) return;
    std::vector< int > globIds( n, -1 );
    if( m_interface->tag_get_data( m_interface->globalId_tag(), elems, globIds.data() ) != MB_SUCCESS )
        globIds.assign( n, -1 );  // no global IDs available: keep Range order
    std::vector< size_t > idx( n );
    std::iota( idx.begin(), idx.end(), 0 );
    std::stable_sort( idx.begin(), idx.end(), [&globIds]( size_t i, size_t j ) { return globIds[i] < globIds[j]; } );
    ordered.handles.resize( n );
    for( size_t i = 0; i < n; ++i )
        ordered.handles[i] = elems[idx[i]];
    ordered.build_lookup();
}

void TempestRemapper::SetMeshSet( Remapper::IntersectionContext ctx /* Remapper::CoveringMesh*/,
                                  moab::EntityHandle mset,
                                  moab::Range* entities )
{

    if( ctx == Remapper::SourceMesh )  // should not be used
    {
        m_source_set = mset;
        // a different mesh may answer MeshHasBoundary() differently
        m_source_boundary_state = -1;
        if( entities )
        {
            m_source_entities = *entities;
            set_ordered_from_range( m_source_entities, m_source_ordered );
        }
    }
    else if( ctx == Remapper::TargetMesh )
    {
        m_target_set            = mset;
        m_target_boundary_state = -1;
        if( entities )
        {
            m_target_entities = *entities;
            set_ordered_from_range( m_target_entities, m_target_ordered );
        }
    }
    else if( ctx == Remapper::CoveringMesh )
    {
        m_covering_source_set = mset;
        if( entities )
        {
            m_covering_source_entities = *entities;
            set_ordered_from_range( m_covering_source_entities, m_covering_source_ordered );
        }
    }
    else
    {
        // nothing to do really..
        return;
    }
}

///////////////////////////////////////////////////////////////////////////////////

#ifndef MOAB_HAVE_MPI
ErrorCode TempestRemapper::assign_vertex_element_IDs( Tag idtag,
                                                      EntityHandle this_set,
                                                      const int dimension,
                                                      const int start_id )
{
    assert( idtag );

    ErrorCode rval;
    Range entities;
    MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( this_set, dimension, entities ), "Failed to get entities" );

    if( entities.size() == 0 ) return moab::MB_SUCCESS;

    int idoffset = start_id;
    std::vector< int > gid( entities.size() );
    for( unsigned i = 0; i < entities.size(); ++i )
        gid[i] = idoffset++;

    MB_CHK_ERR( m_interface->tag_set_data( idtag, entities, &gid[0] ) );

    return moab::MB_SUCCESS;
}
#endif

///////////////////////////////////////////////////////////////////////////////

// Create a custom comparator for Nodes
bool operator<( Node const& lhs, Node const& rhs )
{
    return std::pow( lhs.x - rhs.x, 2.0 ) + std::pow( lhs.y - rhs.y, 2.0 ) + std::pow( lhs.z - rhs.z, 2.0 );
}

ErrorCode TempestRemapper::GenerateCSMeshMetadata( const int ntot_elements,
                                                   moab::Range& ents,
                                                   moab::Range* secondary_ents,
                                                   const std::string& dofTagName,
                                                   int nP )
{
    const int csResolution = std::sqrt( ntot_elements / 6.0 );
    if( csResolution * csResolution * 6 != ntot_elements ) return MB_INVALID_SIZE;

    // Create a temporary Cubed-Sphere mesh
    // NOTE: This will not work for RRM grids. Need to run HOMME for that case anyway
    Mesh csMesh;
    if( GenerateCSMesh( csMesh, csResolution, "", "NetCDF4" ) )
        MB_CHK_SET_ERR( moab::MB_FAILURE,  // unsuccessful call
                        "Failed to generate CS mesh through TempestRemap" );

    // let us now generate the mesh metadata
    if( this->GenerateMeshMetadata( csMesh, ntot_elements, ents, secondary_ents, dofTagName, nP ) )
        MB_CHK_SET_ERR( moab::MB_FAILURE, "Failed in call to GenerateMeshMetadata" );  // unsuccessful call

    return moab::MB_SUCCESS;
}

ErrorCode TempestRemapper::GenerateMeshMetadata( Mesh& csMesh,
                                                 const int ntot_elements,
                                                 moab::Range& ents,
                                                 moab::Range* secondary_ents,
                                                 const std::string& dofTagName,
                                                 int nP )
{
    Tag dofTag;
    bool created = false;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( dofTagName.c_str(), nP * nP, MB_TYPE_INTEGER, dofTag,
                                                 MB_TAG_DENSE | MB_TAG_CREAT, 0, &created ),
                    "Failed creating DoF tag" );

    // Number of Faces
    int nElements = static_cast< int >( csMesh.faces.size() );

    if( nElements != ntot_elements ) return MB_INVALID_SIZE;

    // Initialize data structures
    DataArray3D< int > dataGLLnodes;
    dataGLLnodes.Allocate( nP, nP, nElements );

    std::map< Node, int > mapNodes;
    std::map< Node, moab::EntityHandle > mapLocalMBNodes;

    // GLL Quadrature nodes
    DataArray1D< double > dG;
    DataArray1D< double > dW;
    GaussLobattoQuadrature::GetPoints( nP, 0.0, 1.0, dG, dW );

    moab::Range entities( ents );
    if( secondary_ents ) entities.insert( secondary_ents->begin(), secondary_ents->end() );
    double elcoords[3];
    for( unsigned iel = 0; iel < entities.size(); ++iel )
    {
        EntityHandle eh = entities[iel];
        MB_CHK_SET_ERR( m_interface->get_coords( &eh, 1, elcoords ), "failed to get element coordinates" );
        Node elCentroid( elcoords[0], elcoords[1], elcoords[2] );
        mapLocalMBNodes.insert( std::pair< Node, moab::EntityHandle >( elCentroid, eh ) );
    }

    // Build a Kd-tree for local mesh (nearest neighbor searches)
    // Loop over all elements in CS-Mesh
    // Then find if current centroid is in an element
    //     If yes - then let us compute the DoF numbering and set to tag data
    //     If no - then compute DoF numbering BUT DO NOT SET to tag data
    // continue
    int* dofIDs = new int[nP * nP];

    // Write metadata
    for( int k = 0; k < nElements; k++ )
    {
        const Face& face        = csMesh.faces[k];
        const NodeVector& nodes = csMesh.nodes;

        if( face.edges.size() != 4 )
        {
            _EXCEPTIONT( "Mesh must only contain quadrilateral elements" );
        }

        Node centroid;
        centroid.x = centroid.y = centroid.z = 0.0;
        for( unsigned l = 0; l < face.edges.size(); ++l )
        {
            centroid.x += nodes[face[l]].x;
            centroid.y += nodes[face[l]].y;
            centroid.z += nodes[face[l]].z;
        }
        const double factor = 1.0 / face.edges.size();
        centroid.x *= factor;
        centroid.y *= factor;
        centroid.z *= factor;

        bool locElem = false;
        EntityHandle current_eh;
        if( mapLocalMBNodes.find( centroid ) != mapLocalMBNodes.end() )
        {
            locElem    = true;
            current_eh = mapLocalMBNodes[centroid];
        }

        for( int j = 0; j < nP; j++ )
        {
            for( int i = 0; i < nP; i++ )
            {
                // Get local map vectors
                Node nodeGLL;
                Node dDx1G;
                Node dDx2G;

                // ApplyLocalMap(
                //     face,
                //     nodevec,
                //     dG[i],
                //     dG[j],
                //     nodeGLL,
                //     dDx1G,
                //     dDx2G);
                const double& dAlpha = dG[i];
                const double& dBeta  = dG[j];

                // Calculate nodal locations on the plane
                double dXc = nodes[face[0]].x * ( 1.0 - dAlpha ) * ( 1.0 - dBeta ) +
                             nodes[face[1]].x * dAlpha * ( 1.0 - dBeta ) + nodes[face[2]].x * dAlpha * dBeta +
                             nodes[face[3]].x * ( 1.0 - dAlpha ) * dBeta;

                double dYc = nodes[face[0]].y * ( 1.0 - dAlpha ) * ( 1.0 - dBeta ) +
                             nodes[face[1]].y * dAlpha * ( 1.0 - dBeta ) + nodes[face[2]].y * dAlpha * dBeta +
                             nodes[face[3]].y * ( 1.0 - dAlpha ) * dBeta;

                double dZc = nodes[face[0]].z * ( 1.0 - dAlpha ) * ( 1.0 - dBeta ) +
                             nodes[face[1]].z * dAlpha * ( 1.0 - dBeta ) + nodes[face[2]].z * dAlpha * dBeta +
                             nodes[face[3]].z * ( 1.0 - dAlpha ) * dBeta;

                double dR = sqrt( dXc * dXc + dYc * dYc + dZc * dZc );

                // Mapped node location
                nodeGLL.x = dXc / dR;
                nodeGLL.y = dYc / dR;
                nodeGLL.z = dZc / dR;

                // Determine if this is a unique Node
                std::map< Node, int >::const_iterator iter = mapNodes.find( nodeGLL );
                if( iter == mapNodes.end() )
                {
                    // Insert new unique node into map
                    int ixNode = static_cast< int >( mapNodes.size() );
                    mapNodes.insert( std::pair< Node, int >( nodeGLL, ixNode ) );
                    dataGLLnodes[j][i][k] = ixNode + 1;
                }
                else
                {
                    dataGLLnodes[j][i][k] = iter->second + 1;
                }

                dofIDs[j * nP + i] = dataGLLnodes[j][i][k];
            }
        }

        if( locElem )
        {
            MB_CHK_SET_ERR( m_interface->tag_set_data( dofTag, &current_eh, 1, dofIDs ),
                            "Failed to tag_set_data for DoFs" );
        }
    }

    // clear memory
    delete[] dofIDs;
    mapLocalMBNodes.clear();
    mapNodes.clear();

    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////////

//#define MOAB_DBG
ErrorCode TempestRemapper::validate_global_ids_private( EntityHandle mesh_set,
                                                        int dimension,
                                                        const char* mesh_name,
                                                        std::string& error_message )
{
    Range ents;
    MB_CHK_ERR( m_interface->get_entities_by_dimension( mesh_set, dimension, ents ) );
    if( ents.empty() ) return MB_SUCCESS;  // nothing to check (e.g. empty partition)

    const char* what = ( 0 == dimension ? "vertex" : "element" );

    std::vector< int > gids( ents.size(), -1 );
    MB_CHK_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), ents, gids.data() ) );

    // 1) every id must be strictly positive.  A missing tag reads back as the
    //    dense default of -1, which is the common failure mode.
    size_t n_bad = 0;
    int first_bad = 0;
    for( size_t i = 0; i < gids.size(); ++i )
        if( gids[i] <= 0 )
        {
            if( !n_bad ) first_bad = gids[i];
            ++n_bad;
        }

    if( n_bad )
    {
        std::ostringstream os;
        os << mesh_name << " mesh has " << n_bad << " of " << ents.size() << " " << what
           << " entities with a non-positive GLOBAL_ID (first bad value = " << first_bad << ")";
        if( n_bad == ents.size() )
            os << "; the GLOBAL_ID tag is most likely absent, so every entry is the tag default";
        error_message = os.str();
        return MB_FAILURE;
    }

    // 2) ids must be locally unique.  Duplicates make entity identification
    //    ambiguous during migration and corrupt the map rows/columns.
    std::vector< int > sorted( gids );
    std::sort( sorted.begin(), sorted.end() );
    std::vector< int >::iterator dup = std::adjacent_find( sorted.begin(), sorted.end() );
    if( dup != sorted.end() )
    {
        const size_t n_unique = std::distance( sorted.begin(), std::unique( sorted.begin(), sorted.end() ) );
        std::ostringstream os;
        os << mesh_name << " mesh has duplicate " << what << " GLOBAL_IDs: " << ents.size() << " entities but only "
           << n_unique << " distinct ids (e.g. id " << *dup << " appears more than once)";
        error_message = os.str();
        return MB_FAILURE;
    }

    return MB_SUCCESS;
}

ErrorCode TempestRemapper::ValidateGlobalIds( bool throw_error )
{
    // Element ids are always required: they become the rows and columns of the map.
    //
    // Vertex ids are only required in parallel, where construct_covering_set() keys on
    // them to identify the corners of migrated source cells -- unnumbered vertices
    // collapse every corner to one handle and produce degenerate cells.  Nothing
    // migrates in serial, so the vertex ids are never consulted and demanding them
    // rejects meshes that work perfectly well: in-memory NetCDF domain meshes, for
    // instance, carry element ids but no vertex ids.
    const bool check_vertices = is_parallel;

    const EntityHandle sets[2] = { m_source_set, m_target_set };
    const char* names[2]       = { "source", "target" };

    std::string message;
    int local_bad = 0;
    for( int im = 0; im < 2 && !local_bad; ++im )
    {
        if( !sets[im] ) continue;
        for( int dim = ( check_vertices ? 0 : 2 ); dim <= 2; dim += 2 )  // vertices (0) and faces (2)
        {
            if( MB_SUCCESS != validate_global_ids_private( sets[im], dim, names[im], message ) )
            {
                local_bad = 1;
                break;
            }
        }
    }

    int global_bad = local_bad;
#ifdef MOAB_HAVE_MPI
    if( m_pcomm )
    {
        // Collective: a mesh is only valid if it is valid on every rank, and every
        // rank must agree so that they fail (or continue) together.
        MPI_Allreduce( &local_bad, &global_bad, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );
    }
#endif

    if( global_bad )
    {
        if( local_bad )
            std::cout << "[ERROR] rank " << rank << ": " << message << std::endl;
        else if( is_root )
            std::cout << "[ERROR] invalid GLOBAL_IDs detected on another rank" << std::endl;

        if( throw_error )
            MB_SET_ERR( MB_FAILURE, "Invalid GLOBAL_ID tags on input meshes; refusing to proceed. "
                                    "Ensure both meshes carry unique, strictly positive GLOBAL_IDs on "
                                    "vertices and elements (e.g. re-partition with 'mbpart -j', or read "
                                    "SCRIP/NetCDF sources in parallel so ids are assigned)." );
        return MB_FAILURE;
    }

    return MB_SUCCESS;
}

ErrorCode TempestRemapper::ConstructCoveringSet( double tolerance,
                                                 double radius_src,
                                                 double radius_tgt,
                                                 double boxeps,
                                                 bool regional_mesh,
                                                 bool gnomonic,
                                                 int nb_ghost_layers,
                                                 bool include_edges )
{
    if( nb_ghost_layers >= 1 ) gnomonic = false;
    rrmgrids = regional_mesh;
    moab::Range local_verts;

    // Fail fast on meshes whose GLOBAL_IDs cannot support the coverage migration or
    // the map assembly.  Doing this before any expensive work turns what used to be a
    // silent corruption (collapsed cells, bogus map rows) into an immediate diagnosis.
    MB_CHK_ERR( ValidateGlobalIds() );

    // Initialize intersection context
    // Use the remapper-wide area formula rather than a hardcoded one, so that a single
    // choice (see SetAreaMethod) governs intersection, coverage and orientation fixups.
    mbintx = new moab::Intx2MeshOnSphere( m_interface, m_area_method );

    mbintx->set_error_tolerance( tolerance );
    mbintx->set_radius_source_mesh( radius_src );
    mbintx->set_radius_destination_mesh( radius_tgt );
    mbintx->set_box_error( boxeps );
#ifdef MOAB_HAVE_MPI
    mbintx->set_parallel_comm( m_pcomm );
#endif

    // compute the maxiumum edges in elements comprising source and target mesh
    MB_CHK_ERR( mbintx->FindMaxEdges( m_source_set, m_target_set ) );

    this->max_source_edges = mbintx->max_edges_1;
    this->max_target_edges = mbintx->max_edges_2;

    // Note: lots of communication possible, if mesh is distributed very differently
#ifdef MOAB_HAVE_MPI
    if( is_parallel )
    {
        MB_CHK_ERR( mbintx->build_processor_euler_boxes( m_target_set, local_verts, gnomonic ) );

        MB_CHK_SET_ERR( m_interface->create_meshset( moab::MESHSET_SET, m_covering_source_set ),
                        "Can't create new set" );

        mbintx->set_coverage_dof_tag_name( m_srcDofTagName );
        MB_CHK_ERR( mbintx->construct_covering_set( m_source_set, m_covering_source_set, gnomonic, nb_ghost_layers,
                                                    include_edges ) );
#ifdef MOAB_DBG
        std::stringstream filename;
        filename << "covering" << rank << ".h5m";
        MB_CHK_ERR( m_interface->write_file( filename.str().c_str(), 0, 0, &m_covering_source_set, 1 ) );
        std::stringstream targetFile;
        targetFile << "target" << rank << ".h5m";
        MB_CHK_ERR( m_interface->write_file( targetFile.str().c_str(), 0, 0, &m_target_set, 1 ) );
#endif
    }
    else
    {
#endif
        // Serial: every source cell is trivially in the coverage set.
        //
        // A "regional mesh" shortcut used to live here, picking for each target vertex
        // the source cell with the nearest centroid.  Nearest centroid is not the same
        // relation as overlaps, so it dropped most of the covering set and produced a
        // silently wrong map (row sums down to 0.004).  Holes are handled where they
        // belong instead -- in the overlap-based area correction; see IsRegionalMesh().
        m_covering_source_set      = m_source_set;
        m_covering_source          = m_source;
        m_covering_source_entities = m_source_entities;  // this is a tempest mesh object; careful about
                                                         // incrementing the reference?
        m_covering_source_vertices = m_source_vertices;  // this is a tempest mesh object; careful about
                                                         // incrementing the reference?
        m_covering_source_ordered  = m_source_ordered;
#ifdef MOAB_HAVE_MPI
    }
#endif

    // Convert the source, target and coverage meshes to TempestRemap format
    MB_CHK_ERR( ConvertAllMeshesToTempest() );

    return moab::MB_SUCCESS;
}
#undef MOAB_DBG
//#define MOAB_DBG

// Area on the unit sphere of the cells that take part in the intersection: not masked, and owned here.
static ErrorCode sum_cell_areas( Interface* mb,
#ifdef MOAB_HAVE_MPI
                                 ParallelComm* pcomm,
#endif
                                 EntityHandle set,
                                 double& area )
{
    Range cells;
    MB_CHK_ERR( mb->get_entities_by_dimension( set, 2, cells ) );
#ifdef MOAB_HAVE_MPI
    if( pcomm && pcomm->size() > 1 && !cells.empty() )
        MB_CHK_ERR( pcomm->filter_pstatus( cells, PSTATUS_NOT_OWNED, PSTATUS_NOT ) );
#endif
    Tag maskTag       = 0;
    const bool masked = MB_SUCCESS == mb->tag_get_handle( "GRID_IMASK", maskTag );
    IntxAreaUtils areaAdaptor( IntxAreaUtils::VanOosteromStrackee );
    std::vector< double > coords;
    for( Range::iterator it = cells.begin(); it != cells.end(); ++it )
    {
        int mask = 1;
        if( masked && MB_SUCCESS == mb->tag_get_data( maskTag, &( *it ), 1, &mask ) && 0 == mask ) continue;
        const EntityHandle* conn = nullptr;
        int num_nodes            = 0;
        MB_CHK_ERR( mb->get_connectivity( *it, conn, num_nodes ) );
        coords.resize( 3 * num_nodes );
        MB_CHK_ERR( mb->get_coords( conn, num_nodes, coords.data() ) );
        area += std::fabs( areaAdaptor.area_spherical_polygon( coords.data(), num_nodes, 1.0 ) );
    }
    return MB_SUCCESS;
}

// Most users need the maps of complete overlap meshes to stay the same in every bit. So look at the usual
// result first, and only intersect again if a part is missing. This is known if one of the meshes covers
// the sphere: the overlap mesh then has the area of the other one.
//
// All ranks compare the same sums, so all of them repeat the intersection or none does.
ErrorCode TempestRemapper::RecoverMissingOverlap( Intx2Mesh& worker, EntityHandle overlap_set, bool kdtree_search )
{
    const double sphere = 4. * M_PI, slack = 1.e-8;  // far above round-off, far below a lost cell

    auto global_area = [&]( EntityHandle set, double& area ) -> ErrorCode {
        area = 0.;
#ifdef MOAB_HAVE_MPI
        MB_CHK_ERR( sum_cell_areas( m_interface, m_pcomm, set, area ) );
        const double local = area;
        if( is_parallel ) MPI_Allreduce( &local, &area, 1, MPI_DOUBLE, MPI_SUM, m_pcomm->comm() );
#else
        MB_CHK_ERR( sum_cell_areas( m_interface, set, area ) );
#endif
        return MB_SUCCESS;
    };

    // not inside of the checks, which would repeat a collective call after an error
    double source = 0., target = 0., overlap = 0., found = 0.;
    ErrorCode rval = global_area( m_source_set, source );MB_CHK_ERR( rval );
    rval           = global_area( m_target_set, target );MB_CHK_ERR( rval );
    rval           = global_area( overlap_set, overlap );MB_CHK_ERR( rval );
    if( std::fabs( source - sphere ) > slack && std::fabs( target - sphere ) > slack ) return MB_SUCCESS;
    const double missing = std::min( source, target ) - overlap;
    if( missing <= slack ) return MB_SUCCESS;

    if( !m_overlap_recovery )
    {
        if( 0 == this->rank )
            std::cout << "[WARNING] The overlap mesh misses an area of " << missing
                      << " on the unit sphere, so the map is wrong in places. The automatic repair is turned off.\n";
        return MB_SUCCESS;
    }

    // Removes the overlap mesh and the points that only it has, then intersects again.
    auto intersect_again = [&]( bool complete ) -> ErrorCode {
        Range cells, points, used;
        MB_CHK_ERR( m_interface->get_entities_by_dimension( overlap_set, 2, cells ) );
        MB_CHK_ERR( m_interface->get_entities_by_dimension( overlap_set, 0, points ) );
        MB_CHK_ERR( m_interface->get_connectivity( cells, used ) );
        points.merge( used );
        const EntityHandle sets[3] = { m_source_set, m_covering_source_set, m_target_set };
        for( int i = 0; i < 3; i++ )
        {
            Range faces, corners;
            MB_CHK_ERR( m_interface->get_entities_by_dimension( sets[i], 2, faces ) );
            MB_CHK_ERR( m_interface->get_connectivity( faces, corners ) );
            points = subtract( points, corners );
        }
        MB_CHK_ERR( m_interface->clear_meshset( &overlap_set, 1 ) );
        MB_CHK_ERR( m_interface->delete_entities( cells ) );
        MB_CHK_ERR( m_interface->delete_entities( points ) );

        // the kd-tree search looks at all pairs, so use it for the repair in any case
        worker.set_complete_overlap( complete );
        return kdtree_search || complete
                   ? worker.intersect_meshes_kdtree( m_covering_source_set, m_target_set, overlap_set )
                   : worker.intersect_meshes( m_covering_source_set, m_target_set, overlap_set );
    };

    rval = intersect_again( true );MB_CHK_ERR( rval );
    rval = global_area( overlap_set, found );MB_CHK_ERR( rval );
    const bool better = std::fabs( overlap + missing - found ) < missing - slack;
    // no better: go back to the usual result
    if( !better ) rval = intersect_again( false );
    MB_CHK_ERR( rval );

    if( 0 == this->rank )
    {
        if( better )
            std::cout << "[OVERLAP REPAIRED] The overlap mesh missed an area of " << missing
                      << " on the unit sphere. The intersection was repeated and found " << found - overlap
                      << " of it. This changes the map. To turn the repair off, use mbtempest --no-overlap-recovery, "
                         "iMOAB_SetOverlapRecovery or TempestRemapper::SetOverlapRecovery.\n";
        else
            std::cout << "[WARNING] The overlap mesh misses an area of " << missing
                      << " on the unit sphere, so the map is wrong in places. Repeating the intersection did not "
                         "find it, so the overlap mesh is unchanged.\n";
    }
    return MB_SUCCESS;
}

ErrorCode TempestRemapper::ComputeOverlapMesh( bool kdtree_search, bool use_tempest )
{
    const bool outputEnabled = ( this->rank == 0 );
    moab::DebugOutput dbgprint( std::cout, this->rank, 0 );
    dbgprint.set_prefix( "[ComputeOverlapMesh]: " );

    use_tempest = false;

    //
    // Create the intersection on the sphere object and set up necessary parameters
    //
    // First, split based on whether to use TempestRemap or MOAB for intersection
    // If TempestRemap,
    //   1) Check for valid Mesh and pointers to objects for source/target
    //   2) Invoke GenerateOverlapWithMeshes routine from Tempest library
    // If MOAB,
    //   1) Check for valid source and target meshsets (and entities)
    //   2) Build processor bounding boxes and construct a covering set
    //   3) Perform intersection between the source (covering) and target entities
    if( use_tempest )
    {
        // Now let us construct the overlap mesh, by calling TempestRemap interface directly
        // For the overlap method, choose between: "fuzzy", "exact" or "mixed"
        assert( m_covering_source != nullptr );
        assert( m_target != nullptr );
        if( m_overlap != nullptr ) delete m_overlap;
        // we have reset the overlap mesh - allocate now
        m_overlap = new Mesh();
        // Generate the overlap mesh using TempestRemap
        // if( GenerateOverlapWithMeshes( *m_covering_source, *m_target, *m_overlap, OverlapMeshMethod_Exact, true, false ) )
        //     MB_CHK_SET_ERR( MB_FAILURE, "TempestRemap: cannot compute the intersection of meshes on the sphere" );
        GenerateOverlapMesh_v2( *m_covering_source, *m_target, *m_overlap, OverlapMeshMethod_Fuzzy, true, false );

        return convert_tempest_mesh_private( m_overlap_type, m_overlap, m_overlap_set, m_overlap_entities, nullptr );
        std::cout << rank << ": tempestRemap intersection has been computed...\n";
    }
    else
    {
        // Now perform the actual parallel intersection between the source and the target meshes
        if( kdtree_search )
        {
            if( outputEnabled ) dbgprint.printf( 0, "Computing intersection mesh with the Kd-tree search algorithm" );
            MB_CHK_SET_ERR( mbintx->intersect_meshes_kdtree( m_covering_source_set, m_target_set, m_overlap_set ),
                            "Can't compute the intersection of meshes on the sphere with kd-tree" );
        }
        else
        {
            if( outputEnabled )
                dbgprint.printf( 0, "Computing intersection mesh with the advancing-front propagation algorithm" );
            MB_CHK_SET_ERR( mbintx->intersect_meshes( m_covering_source_set, m_target_set, m_overlap_set ),
                            "Can't compute the intersection of meshes on the sphere" );
        }
        // not inside of the check, which would call it a second time after an error
        const ErrorCode recovered = RecoverMissingOverlap( *mbintx, m_overlap_set, kdtree_search );
        MB_CHK_SET_ERR( recovered, "Can't complete the overlap mesh" );

#ifdef MOAB_HAVE_MPI
        if( is_parallel )
        {
#ifdef VERBOSE
            std::stringstream ffc, fft, ffo;
            ffc << "cover_" << rank << ".h5m";
            fft << "target_" << rank << ".h5m";
            ffo << "intx_" << rank << ".h5m";
            MB_CHK_ERR( m_interface->write_mesh( ffc.str().c_str(), &m_covering_source_set, 1 ) );
            MB_CHK_ERR( m_interface->write_mesh( fft.str().c_str(), &m_target_set, 1 ) );
            MB_CHK_ERR( m_interface->write_mesh( ffo.str().c_str(), &m_overlap_set, 1 ) );
#endif
            // because we do not want to work with elements in coverage set that do not participate
            // in intersection, remove them from the coverage set we will not delete them yet, just
            // remove from the set !
            if( !point_cloud_target )
            {
                Range covEnts;
                MB_CHK_ERR( m_interface->get_entities_by_dimension( m_covering_source_set, 2, covEnts ) );

                std::map< int, int > loc_gid_to_lid_covsrc;
                std::vector< int > gids( covEnts.size(), -1 );

                Tag gidtag = m_interface->globalId_tag();
                MB_CHK_ERR( m_interface->tag_get_data( gidtag, covEnts, gids.data() ) );

                for( unsigned ie = 0; ie < gids.size(); ++ie )
                {
                    assert( gids[ie] > 0 );
                    loc_gid_to_lid_covsrc[gids[ie]] = ie;
                }

                Range intxCov, intxCells;
                Tag srcParentTag;
                MB_CHK_ERR( m_interface->tag_get_handle( "SourceParent", srcParentTag ) );
                MB_CHK_ERR( m_interface->get_entities_by_dimension( m_overlap_set, 2, intxCells ) );
                for( Range::iterator it = intxCells.begin(); it != intxCells.end(); ++it )
                {
                    EntityHandle intxCell = *it;
                    int srcParent         = -1;
                    MB_CHK_ERR( m_interface->tag_get_data( srcParentTag, &intxCell, 1, &srcParent ) );

                    assert( srcParent >= 0 );
                    intxCov.insert( covEnts[loc_gid_to_lid_covsrc[srcParent]] );
                }

                Range notNeededCovCells = moab::subtract( covEnts, intxCov );

                // now let us get only the covering entities that participate in intersection mesh
                covEnts = moab::subtract( covEnts, notNeededCovCells );

                // in order for getting 1-ring neighborhood, we need to be sure that the adjacencies are updated (created)
                if( false )
                {
                    // update all adjacency list
                    Core* mb                 = dynamic_cast< Core* >( m_interface );
                    AEntityFactory* adj_fact = mb->a_entity_factory();
                    if( !adj_fact->vert_elem_adjacencies() )
                        adj_fact->create_vert_elem_adjacencies();
                    else
                    {
                        for( Range::iterator it = covEnts.begin(); it != covEnts.end(); ++it )
                        {
                            EntityHandle eh          = *it;
                            const EntityHandle* conn = nullptr;
                            int num_nodes            = 0;
                            MB_CHK_ERR( mb->get_connectivity( eh, conn, num_nodes ) );
                            adj_fact->notify_create_entity( eh, conn, num_nodes );
                        }
                    }

                    // next, for elements on the edge of the partition, get one ring adjacencies
                    Skinner skinner( mb );
                    Range skin;
                    MB_CHK_SET_ERR( skinner.find_skin( m_covering_source_set, covEnts, false, skin ),
                                    "Unable to find skin" );
                    for( Range::iterator it = skin.begin(); it != skin.end(); ++it )
                    {
                        const EntityHandle* conn = nullptr;
                        int len                  = 0;
                        MB_CHK_ERR( mb->get_connectivity( *it, conn, len, false ) );
                        for( int ie = 0; ie < len; ++ie )
                        {
                            std::vector< EntityHandle > adjacent_entities;
                            MB_CHK_ERR( adj_fact->get_adjacencies( conn[ie], 2, false, adjacent_entities ) );
                            for( auto ent : adjacent_entities )
                                notNeededCovCells.erase( ent );  // ent is part of the 1-ring neighborhood
                        }
                    }

                    MB_CHK_ERR( m_interface->write_mesh(
                        std::string( "sourcecoveragemesh_p" + std::to_string( rank ) + ".h5m" ).c_str(),
                        &m_covering_source_set, 1 ) );
                }

                // remove now from coverage set the cells that are not needed
                // MB_CHK_ERR( m_interface->remove_entities( m_covering_source_set, notNeededCovCells ) );

                // Need to loop over covEnts now and ensure at least N-rings are available dependign on whether bilinear (1) or
                // high order FV (p) methods are being used for map generation. For bilinear/FV(1): need 1 ring, and for FV(p)
                // need p=ring neighborhood to recover exact conservation and consistency wrt serial/parallel.
#ifdef VERBOSE
                std::cout << " total participating elements in the covering set: " << intxCov.size() << "\n";
                std::cout << " remove from coverage set elements that are not intersected: " << notNeededCovCells.size()
                          << "\n";
#endif
                if( size > 1 )
                {
                    // some source elements cover multiple target partitions; the conservation logic
                    // requires to know all overlap elements for a source element; they need to be
                    // communicated from the other target partitions
                    //
                    // so first we have to identify source (coverage) elements that cover multiple
                    // target partitions
                    //
                    // we will then mark the source, we will need to migrate the overlap elements
                    // that cover this to the original source for the source element; then
                    // distribute the overlap elements to all processors that have the coverage mesh
                    // used
                    MB_CHK_ERR( AugmentOverlapSet() );
                }
            }
        }
#endif

        // Fix any inconsistencies in the overlap mesh
        {
            IntxAreaUtils areaAdaptor( m_area_method );
            MB_CHK_ERR( IntxUtils::fix_degenerate_quads( m_interface, m_overlap_set ) );
            MB_CHK_ERR( areaAdaptor.positive_orientation( m_interface, m_overlap_set, 1.0 /*radius*/ ) );
        }

        // free the memory
        delete mbintx;

        // Now, let us convert the overlap mesh to MOAB format so that we have a consistent interface
        MB_CHK_SET_ERR( ConvertOverlapMeshSourceOrdered(), "Can't convert overlap TempestRemap mesh to MOAB format" );
    }

    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_MPI

// this function is called only in parallel
///////////////////////////////////////////////////////////////////////////////////
ErrorCode TempestRemapper::AugmentOverlapSet()
{
    /*
     * overall strategy:
     *
     * 1) collect all boundary target cells on the current task, affected by the partition boundary;
     *    note: not only partition boundary, we need all boundary (all coastal lines) and partition
     * boundary targetBoundaryIds is the set of target boundary cell IDs
     *
     * 2) collect all source cells that are intersecting boundary cells (call them
     * affectedSourceCellsIds)
     *
     * 3) collect overlap, that is accumulate all overlap cells that have source target in
     * affectedSourceCellsIds
     */
    // first, get all edges on the partition boundary, on the target mesh, then all the target
    // elements that border the partition boundary
    Skinner skinner( m_interface );

    // now let us find all the boundary edges
    Range boundaryEdges;
    MB_CHK_ERR( skinner.find_skin( 0, this->m_target_entities, false, boundaryEdges ) );

    // filter boundary edges that are on partition boundary, not on boundary
    // find all cells adjacent to these boundary edges, from target set
    Range boundaryCells;  // these will be filtered from target_set
    MB_CHK_ERR( m_interface->get_adjacencies( boundaryEdges, 2, false, boundaryCells, Interface::UNION ) );
    boundaryCells = intersect( boundaryCells, this->m_target_entities );

#ifdef MOAB_DBG
    EntityHandle tmpSet;
    MB_CHK_SET_ERR( m_interface->create_meshset( MESHSET_SET, tmpSet ), "Can't create temporary set" );
    // add the boundary set and edges, and save it to a file
    MB_CHK_SET_ERR( m_interface->add_entities( tmpSet, boundaryCells ), "Can't add entities" );
    MB_CHK_SET_ERR( m_interface->add_entities( tmpSet, boundaryEdges ), "Can't add edges" );
    std::stringstream ffs;
    ffs << "boundaryCells_0" << rank << ".h5m";
    MB_CHK_ERR( m_interface->write_mesh( ffs.str().c_str(), &tmpSet, 1 ) );
#endif

    // now that we have the boundary cells, see which overlap polys have these as parents;
    //   find the ids of the boundary cells;
    Tag gid = m_interface->globalId_tag();
    std::set< int > targetBoundaryIds;
    for( Range::iterator it = boundaryCells.begin(); it != boundaryCells.end(); ++it )
    {
        int tid;
        EntityHandle targetCell = *it;
        MB_CHK_SET_ERR( m_interface->tag_get_data( gid, &targetCell, 1, &tid ),
                        "Can't get global id tag on target cell" );
        if( tid < 0 ) std::cout << " incorrect id for a target cell\n";
        targetBoundaryIds.insert( tid );
    }

    Range overlapCells;
    MB_CHK_ERR( m_interface->get_entities_by_dimension( m_overlap_set, 2, overlapCells ) );

    std::set< int > affectedSourceCellsIds;
    Tag targetParentTag, sourceParentTag;  // do not use blue/red, as it is more confusing
    MB_CHK_ERR( m_interface->tag_get_handle( "TargetParent", targetParentTag ) );
    MB_CHK_ERR( m_interface->tag_get_handle( "SourceParent", sourceParentTag ) );
    for( Range::iterator it = overlapCells.begin(); it != overlapCells.end(); ++it )
    {
        EntityHandle intxCell = *it;
        int targetParentID, sourceParentID;
        MB_CHK_ERR( m_interface->tag_get_data( targetParentTag, &intxCell, 1, &targetParentID ) );
        if( targetBoundaryIds.find( targetParentID ) != targetBoundaryIds.end() )
        {
            // this means that the source element is affected
            MB_CHK_ERR( m_interface->tag_get_data( sourceParentTag, &intxCell, 1, &sourceParentID ) );
            affectedSourceCellsIds.insert( sourceParentID );
        }
    }

    // Now find all source cells affected, based on their id;
    // ( we do not yet have a global to local mapping for covering source mesh )
    // So create a map from source cell id to the eh;
    // it is needed to find out the original owning processor
    // this one came from, so to know where to send the overlap elements
    std::map< int, EntityHandle > affectedCovCellFromID;

    // use std::set<EntityHandle> instead of moab::Range for collecting cells,
    // either on coverage or target or intersection cells
    // their overlap cells will be sent to their original task, then distributed to all
    // other processes that might need them to compute conservation
    std::set< EntityHandle > affectedCovCells;

    Range covCells;
    MB_CHK_ERR( m_interface->get_entities_by_dimension( m_covering_source_set, 2, covCells ) );
    // loop thru all cov cells, to find the ones with global ids in affectedSourceCellsIds
    for( Range::iterator it = covCells.begin(); it != covCells.end(); ++it )
    {
        EntityHandle covCell = *it;  //
        int covID;
        MB_CHK_ERR( m_interface->tag_get_data( gid, &covCell, 1, &covID ) );
        if( affectedSourceCellsIds.find( covID ) != affectedSourceCellsIds.end() )
        {
            // this source cell is affected;
            affectedCovCellFromID[covID] = covCell;
            affectedCovCells.insert( covCell );
        }
    }

    // now loop again over all overlap cells, to see if their source parent is "affected"
    // store in ranges the overlap cells that need to be sent to original task of the source cell
    // from there, they will be redistributed to the tasks that need that coverage cell
    Tag sendProcTag;
    MB_CHK_ERR( m_interface->tag_get_handle( "sending_processor", 1, MB_TYPE_INTEGER, sendProcTag ) );

    // basically a map from original processor task to the set of overlap cells to be sent there
    std::map< int, std::set< EntityHandle > > overlapCellsForTask;
    // this set will contain all intx cells that will need to be sent ( a union of above sets ,
    //   that are organized per task on the above map )
    std::set< EntityHandle > overlapCellsToSend;

    for( Range::iterator it = overlapCells.begin(); it != overlapCells.end(); ++it )
    {
        EntityHandle intxCell = *it;
        int sourceParentID;
        MB_CHK_ERR( m_interface->tag_get_data( sourceParentTag, &intxCell, 1, &sourceParentID ) );

        if( affectedSourceCellsIds.find( sourceParentID ) != affectedSourceCellsIds.end() )
        {
            int orgTask          = -1;  // the original task that this source cell came from
            EntityHandle covCell = affectedCovCellFromID[sourceParentID];
            MB_CHK_ERR( m_interface->tag_get_data( sendProcTag, &covCell, 1, &orgTask ) );
            // put the overlap cell in corresponding range (set<EntityHandle>)
            overlapCellsForTask[orgTask].insert( intxCell );
            // also put it in this range, for debugging mostly
            overlapCellsToSend.insert( intxCell );
        }
    }

    // now prepare to send; will use crystal router, as the buffers in ParComm are prepared only
    // for neighbors; coverage mesh was also migrated with crystal router, so here we go again :(
    // find out the maximum number of edges of the polygons needed to be sent
    // we could we conservative and use a big number, or the number from intx, if we store it then?
    int maxEdges = 0;
    for( std::set< EntityHandle >::iterator it = overlapCellsToSend.begin(); it != overlapCellsToSend.end(); ++it )
    {
        EntityHandle intxCell = *it;
        int nnodes;
        const EntityHandle* conn;
        MB_CHK_ERR( m_interface->get_connectivity( intxCell, conn, nnodes ) );
        if( maxEdges < nnodes ) maxEdges = nnodes;
    }

    // find the maximum among processes in intersection
    int globalMaxEdges;
    if( m_pcomm )
        MPI_Allreduce( &maxEdges, &globalMaxEdges, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );
    else
        globalMaxEdges = maxEdges;

#ifdef MOAB_DBG
    if( is_root ) std::cout << "maximum number of edges for polygons to send is " << globalMaxEdges << "\n";
#endif

#ifdef MOAB_DBG
    EntityHandle tmpSet2;
    MB_CHK_SET_ERR( m_interface->create_meshset( MESHSET_SET, tmpSet2 ), "Can't create temporary set2" );
    // add the affected source and overlap elements
    for( std::set< EntityHandle >::iterator it = overlapCellsToSend.begin(); it != overlapCellsToSend.end(); ++it )
    {
        EntityHandle intxCell = *it;
        MB_CHK_SET_ERR( m_interface->add_entities( tmpSet2, &intxCell, 1 ), "Can't add entities" );
    }
    for( std::set< EntityHandle >::iterator it = affectedCovCells.begin(); it != affectedCovCells.end(); ++it )
    {
        EntityHandle covCell = *it;
        MB_CHK_SET_ERR( m_interface->add_entities( tmpSet2, &covCell, 1 ), "Can't add entities" );
    }
    std::stringstream ffs2;
    // these will contain coverage cells and intx cells on the boundary
    ffs2 << "affectedCells_" << m_pcomm->rank() << ".h5m";
    MB_CHK_ERR( m_interface->write_mesh( ffs2.str().c_str(), &tmpSet2, 1 ) );
#endif
    // form tuple lists to send vertices and cells;
    // the problem is that the lists of vertices will need to have other information, like the
    // processor it comes from, and its index in that list; we may have to duplicate vertices, but
    // we do not care much; we will not duplicate overlap elements, just the vertices, as they may
    // come from different cells and different processes each vertex will have a local index and a
    // processor task it is coming from

    // look through the std::set's to be sent to other processes, and form the vertex tuples and
    // cell tuples
    //
    std::map< int, std::set< EntityHandle > > verticesOverlapForTask;
    // Range allVerticesToSend;
    std::set< EntityHandle > allVerticesToSend;
    std::map< EntityHandle, int > allVerticesToSendMap;
    int numVerts        = 0;
    int numOverlapCells = 0;
    for( std::map< int, std::set< EntityHandle > >::iterator it = overlapCellsForTask.begin();
         it != overlapCellsForTask.end(); ++it )
    {
        int sendToProc                                      = it->first;
        const std::set< EntityHandle >& overlapCellsToSend2 = it->second;  // organize vertices in std::set per processor
        // Range vertices;
        std::set< EntityHandle > vertices;  // collect all vertices connected to overlapCellsToSend2
        for( std::set< EntityHandle >::iterator set_it = overlapCellsToSend2.begin();
             set_it != overlapCellsToSend2.end(); ++set_it )
        {
            int nnodes_local          = 0;
            const EntityHandle* conn1 = nullptr;
            MB_CHK_ERR( m_interface->get_connectivity( *set_it, conn1, nnodes_local ) );
            for( int k = 0; k < nnodes_local; k++ )
                vertices.insert( conn1[k] );
        }
        verticesOverlapForTask[sendToProc] = vertices;
        numVerts += (int)vertices.size();
        numOverlapCells += (int)overlapCellsToSend2.size();
        allVerticesToSend.insert( vertices.begin(), vertices.end() );
    }
    // build the index map, from entity handle to index in all vert set
    int j = 0;
    for( std::set< EntityHandle >::iterator vert_it = allVerticesToSend.begin(); vert_it != allVerticesToSend.end();
         ++vert_it, ++j )
    {
        EntityHandle vert          = *vert_it;
        allVerticesToSendMap[vert] = j;
    }

    // first send vertices in a tuple list, then send overlap cells, according to requests
    // overlap cells need to send info about the blue and red parent tags, too
    TupleList TLv;                           //
    TLv.initialize( 2, 0, 0, 3, numVerts );  // to proc, index in all range, DP points
    TLv.enableWriteAccess();

    for( std::map< int, std::set< EntityHandle > >::iterator it = verticesOverlapForTask.begin();
         it != verticesOverlapForTask.end(); ++it )
    {
        int sendToProc                           = it->first;
        const std::set< EntityHandle >& vertices = it->second;
        int i                                    = 0;
        for( std::set< EntityHandle >::iterator it2 = vertices.begin(); it2 != vertices.end(); ++it2, ++i )
        {
            int n                = TLv.get_n();
            TLv.vi_wr[2 * n]     = sendToProc;  // send to processor
            EntityHandle v       = *it2;
            int indexInAllVert   = allVerticesToSendMap[v];
            TLv.vi_wr[2 * n + 1] = indexInAllVert;  // will be orgProc, to differentiate indices
                                                    // of vertices sent to "sentToProc"
            double coords[3];
            MB_CHK_ERR( m_interface->get_coords( &v, 1, coords ) );
            TLv.vr_wr[3 * n]     = coords[0];  // departure position, of the node local_verts[i]
            TLv.vr_wr[3 * n + 1] = coords[1];
            TLv.vr_wr[3 * n + 2] = coords[2];
            TLv.inc_n();
        }
    }

    TupleList TLc;
    int sizeTuple = 4 + globalMaxEdges;
    // total number of overlap cells to send
    TLc.initialize( sizeTuple, 0, 0, 0,
                    numOverlapCells );  // to proc, blue parent ID, red parent ID, nvert,
                                        // connectivity[globalMaxEdges] (global ID v), local eh)
    TLc.enableWriteAccess();

    for( std::map< int, std::set< EntityHandle > >::iterator it = overlapCellsForTask.begin();
         it != overlapCellsForTask.end(); ++it )
    {
        int sendToProc                                      = it->first;
        const std::set< EntityHandle >& overlapCellsToSend2 = it->second;
        // send also the target and source parents for these overlap cells
        for( std::set< EntityHandle >::const_iterator it2 = overlapCellsToSend2.begin();
             it2 != overlapCellsToSend2.end(); ++it2 )
        {
            EntityHandle intxCell = *it2;
            int sourceParentID, targetParentID;
            MB_CHK_ERR( m_interface->tag_get_data( targetParentTag, &intxCell, 1, &targetParentID ) );
            MB_CHK_ERR( m_interface->tag_get_data( sourceParentTag, &intxCell, 1, &sourceParentID ) );
            int n                        = TLc.get_n();
            TLc.vi_wr[sizeTuple * n]     = sendToProc;
            TLc.vi_wr[sizeTuple * n + 1] = sourceParentID;
            TLc.vi_wr[sizeTuple * n + 2] = targetParentID;
            int nnodes;
            const EntityHandle* conn = nullptr;
            MB_CHK_ERR( m_interface->get_connectivity( intxCell, conn, nnodes ) );
            TLc.vi_wr[sizeTuple * n + 3] = nnodes;
            for( int i = 0; i < nnodes; i++ )
            {
                int indexVertex = allVerticesToSendMap[conn[i]];
                ;  // the vertex index will be now unique per original proc
                if( -1 == indexVertex ) MB_CHK_SET_ERR( MB_FAILURE, "Can't find vertex in range of vertices to send" );
                TLc.vi_wr[sizeTuple * n + 4 + i] = indexVertex;
            }
            // fill the rest with 0, just because we do not like uninitialized data
            for( int i = nnodes; i < globalMaxEdges; i++ )
                TLc.vi_wr[sizeTuple * n + 4 + i] = 0;

            TLc.inc_n();
        }
    }

    // send first the vertices and overlap cells to original task for coverage cells
    // now we are done populating the tuples; route them to the appropriate processors
#ifdef MOAB_DBG
    std::stringstream ff1;
    ff1 << "TLc_" << rank << ".txt";
    TLc.print_to_file( ff1.str().c_str() );
    std::stringstream ffv;
    ffv << "TLv_" << rank << ".txt";
    TLv.print_to_file( ffv.str().c_str() );
#endif
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, TLv, 0 );
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, TLc, 0 );

#ifdef MOAB_DBG
    TLc.print_to_file( ff1.str().c_str() );  // will append to existing file
    TLv.print_to_file( ffv.str().c_str() );
#endif
    // first phase of transfer complete
    // now look at TLc, and sort by the source parent (index 1)

    TupleList::buffer buffer;
    buffer.buffer_init( sizeTuple * TLc.get_n() * 2 );  // allocate memory for sorting !! double
    TLc.sort( 1, &buffer );
#ifdef MOAB_DBG
    TLc.print_to_file( ff1.str().c_str() );
#endif

    // will keep a map with vertices per processor that will need to be used in TLv2;
    // so, availVertexIndicesPerProcessor[proc] is a map from vertex indices that are available from
    // this processor to the index in the local TLv; the used vertices will have to be sent to the
    // tasks that need them

    // connectivity of a cell is given by sending proc and index in original list of vertices from
    // that proc

    std::map< int, std::map< int, int > > availVertexIndicesPerProcessor;
    int nv = TLv.get_n();
    for( int i = 0; i < nv; i++ )
    {
        // int proc=TLv.vi_rd[3*i]; // it is coming from this processor
        int orgProc   = TLv.vi_rd[2 * i];  // this is the original processor, for index vertex consideration
        int indexVert = TLv.vi_rd[2 * i + 1];
        availVertexIndicesPerProcessor[orgProc][indexVert] = i;
    }

    // now we have sorted the incoming overlap elements by the source element;
    // if we have overlap elements for one source coming from 2 or more processes, we need to send
    // back to the processes that do not have that overlap cell;

    // form new TLc2, TLv2, that will be distributed to necessary processes
    // first count source elements that are "spread" over multiple processes
    // TLc is ordered now by source ID; loop over them
    int n = TLc.get_n();  // total number of overlap elements received on current task;
    std::map< int, int > currentProcsCount;
    // form a map from proc to sets of vertex indices that will be sent using TLv2
    // will form a map between a source cell ID and tasks/targets that are partially overlapped by
    // these sources
    std::map< int, std::set< int > > sourcesForTasks;
    int sizeOfTLc2 = 0;  // only increase when we will have to send data
    if( n > 0 )
    {
        int currentSourceID      = TLc.vi_rd[sizeTuple * 0 + 1];  // we  have written sizeTuple*0 for "clarity"
        int proc0                = TLc.vi_rd[sizeTuple * 0];
        currentProcsCount[proc0] = 1;  //

        for( int i = 1; i < n; i++ )
        {
            int proc     = TLc.vi_rd[sizeTuple * i];
            int sourceID = TLc.vi_rd[sizeTuple * i + 1];
            if( sourceID == currentSourceID )
            {
                if( currentProcsCount.find( proc ) == currentProcsCount.end() )
                {
                    currentProcsCount[proc] = 1;
                }
                else
                    currentProcsCount[proc]++;
            }
            if( sourceID != currentSourceID || ( ( n - 1 ) == i ) )  // we study the current source if we reach the last
            {
                // we have found a new source id, need to reset the proc counts, and establish if we
                // need to send data
                if( currentProcsCount.size() > 1 )
                {
#ifdef VERBOSE
                    std::cout << " source element " << currentSourceID << " intersects with "
                              << currentProcsCount.size() << " target partitions\n";
                    for( std::map< int, int >::iterator it = currentProcsCount.begin(); it != currentProcsCount.end();
                         ++it )
                    {
                        int procID       = it->first;
                        int numOverCells = it->second;
                        std::cout << "   task:" << procID << " " << numOverCells << " cells\n";
                    }

#endif
                    // estimate what we need to send
                    for( std::map< int, int >::iterator it1 = currentProcsCount.begin(); it1 != currentProcsCount.end();
                         ++it1 )
                    {
                        int proc1 = it1->first;
                        sourcesForTasks[currentSourceID].insert( proc1 );
                        for( std::map< int, int >::iterator it2 = currentProcsCount.begin();
                             it2 != currentProcsCount.end(); ++it2 )
                        {
                            int proc2 = it2->first;
                            if( proc1 != proc2 ) sizeOfTLc2 += it2->second;
                        }
                    }
                    // mark vertices in TLv tuple that need to be sent
                }
                if( sourceID != currentSourceID )  // maybe we are not at the end, so continue on
                {
                    currentSourceID = sourceID;
                    currentProcsCount.clear();
                    currentProcsCount[proc] = 1;
                }
            }
        }
    }
    // begin a loop to send the needed cells to the processes; also mark the vertices that need to
    // be sent, put them in a set

#ifdef MOAB_DBG
    std::cout << " need to initialize TLc2 with " << sizeOfTLc2 << " cells\n ";
#endif

    TupleList TLc2;
    int sizeTuple2 = 5 + globalMaxEdges;  // send to, original proc for intx cell, source parent id,
                                          // target parent id,
    // number of vertices, then connectivity in terms of indices in vertex lists from original proc
    TLc2.initialize( sizeTuple2, 0, 0, 0, sizeOfTLc2 );
    TLc2.enableWriteAccess();
    // loop again through TLc, and select intx cells that have the problem sources;

    std::map< int, std::set< int > > verticesToSendForProc;  // will look at indices in the TLv list
    // will form for each processor, the index list from TLv
    for( int i = 0; i < n; i++ )
    {
        int sourceID = TLc.vi_rd[sizeTuple * i + 1];
        if( sourcesForTasks.find( sourceID ) != sourcesForTasks.end() )
        {
            // it means this intx cell needs to be sent to any proc that is not "original" to it
            std::set< int > procs = sourcesForTasks[sourceID];  // set of processors involved with this source
            if( procs.size() < 2 ) MB_CHK_SET_ERR( MB_FAILURE, " not enough processes involved with a sourceID cell" );

            int orgProc = TLc.vi_rd[sizeTuple * i];  // this intx cell was sent from this orgProc, originally
            // will need to be sent to all other procs from above set; also, need to mark the vertex
            // indices for that proc, and check that they are available to populate TLv2
            std::map< int, int >& availableVerticesFromThisProc = availVertexIndicesPerProcessor[orgProc];
            for( std::set< int >::iterator setIt = procs.begin(); setIt != procs.end(); ++setIt )
            {
                int procID = *setIt;
                // send this cell to the other processors, not to orgProc this cell is coming from

                if( procID != orgProc )
                {
                    // send the cell to this processor;
                    int n2 = TLc2.get_n();
                    if( n2 >= sizeOfTLc2 ) MB_CHK_SET_ERR( MB_FAILURE, " memory overflow" );
                    //
                    std::set< int >& indexVerticesInTLv = verticesToSendForProc[procID];
                    TLc2.vi_wr[n2 * sizeTuple2]         = procID;                    // send to
                    TLc2.vi_wr[n2 * sizeTuple2 + 1]     = orgProc;                   // this cell is coming from here
                    TLc2.vi_wr[n2 * sizeTuple2 + 2]     = sourceID;                  // source parent of the intx cell
                    TLc2.vi_wr[n2 * sizeTuple2 + 3] = TLc.vi_rd[sizeTuple * i + 2];  // target parent of the intx cell
                    // number of vertices of the intx cell
                    int nvert                       = TLc.vi_rd[sizeTuple * i + 3];
                    TLc2.vi_wr[n2 * sizeTuple2 + 4] = nvert;
                    // now loop through the connectivity, and make sure the vertices are available;
                    // mark them, to populate later the TLv2 tuple list

                    // just copy the vertices, including 0 ones
                    for( int j = 0; j < nvert; j++ )
                    {
                        int vertexIndex = TLc.vi_rd[i * sizeTuple + 4 + j];
                        // is this vertex available from org proc?
                        if( availableVerticesFromThisProc.find( vertexIndex ) == availableVerticesFromThisProc.end() )
                        {
                            MB_CHK_SET_ERR( MB_FAILURE, " vertex index not available from processor" );
                        }
                        TLc2.vi_wr[n2 * sizeTuple2 + 5 + j] = vertexIndex;
                        int indexInTLv                      = availVertexIndicesPerProcessor[orgProc][vertexIndex];
                        indexVerticesInTLv.insert( indexInTLv );
                    }

                    for( int j = nvert; j < globalMaxEdges; j++ )
                    {
                        TLc2.vi_wr[n2 * sizeTuple2 + 5 + j] = 0;  // or mark them 0
                    }
                    TLc2.inc_n();
                }
            }
        }
    }

    // now we have to populate TLv2, with original source proc, index of vertex, and coordinates
    // from TLv use the verticesToSendForProc sets from above, and the map from index in proc to the
    // index in TLv
    TupleList TLv2;
    int numVerts2 = 0;
    // how many vertices to send?
    for( std::map< int, std::set< int > >::iterator it = verticesToSendForProc.begin();
         it != verticesToSendForProc.end(); ++it )
    {
        const std::set< int >& indexInTLvSet = it->second;
        numVerts2 += (int)indexInTLvSet.size();
    }
    TLv2.initialize( 3, 0, 0, 3,
                     numVerts2 );  // send to, original proc, index in original proc, and 3 coords
    TLv2.enableWriteAccess();
    for( std::map< int, std::set< int > >::iterator it = verticesToSendForProc.begin();
         it != verticesToSendForProc.end(); ++it )
    {
        int sendToProc                       = it->first;
        const std::set< int >& indexInTLvSet = it->second;
        // now, look at indices in TLv, to find out the original proc, and the index in that list
        for( std::set< int >::iterator itSet = indexInTLvSet.begin(); itSet != indexInTLvSet.end(); ++itSet )
        {
            int indexInTLv           = *itSet;
            int orgProc              = TLv.vi_rd[2 * indexInTLv];
            int indexVertexInOrgProc = TLv.vi_rd[2 * indexInTLv + 1];
            int nv2                  = TLv2.get_n();
            TLv2.vi_wr[3 * nv2]      = sendToProc;
            TLv2.vi_wr[3 * nv2 + 1]  = orgProc;
            TLv2.vi_wr[3 * nv2 + 2]  = indexVertexInOrgProc;
            for( int j = 0; j < 3; j++ )
                TLv2.vr_wr[3 * nv2 + j] =
                    TLv.vr_rd[3 * indexInTLv + j];  // departure position, of the node local_verts[i]
            TLv2.inc_n();
        }
    }
    // now, finally, transfer the vertices and the intx cells;
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, TLv2, 0 );
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, TLc2, 0 );
    // now, look at vertices from TLv2, and create them
    // we should have in TLv2 only vertices with orgProc different from current task
#ifdef MOAB_DBG
    std::stringstream ff2;
    ff2 << "TLc2_" << rank << ".txt";
    TLc2.print_to_file( ff2.str().c_str() );
    std::stringstream ffv2;
    ffv2 << "TLv2_" << rank << ".txt";
    TLv2.print_to_file( ffv2.str().c_str() );
#endif
    // first create vertices, and make a map from origin processor, and index, to entity handle
    // (index in TLv2 )
    Tag ghostTag;
    int orig_proc = -1;
    MB_CHK_ERR( m_interface->tag_get_handle( "ORIG_PROC", 1, MB_TYPE_INTEGER, ghostTag, MB_TAG_DENSE | MB_TAG_CREAT,
                                             &orig_proc ) );

    int nvNew = TLv2.get_n();
    // if number of vertices to be created is 0, it means there is no need of ghost intx cells,
    // because everything matched perfectly (it can happen in manufactured cases)
    if( 0 == nvNew ) return MB_SUCCESS;
    // create a vertex h for each coordinate
    Range newVerts;
    MB_CHK_ERR( m_interface->create_vertices( &( TLv2.vr_rd[0] ), nvNew, newVerts ) );
    // now create a map from index , org proc, to actual entity handle corresponding to it
    std::map< int, std::map< int, EntityHandle > > vertexPerProcAndIndex;
    for( int i = 0; i < nvNew; i++ )
    {
        int orgProc                                 = TLv2.vi_rd[3 * i + 1];
        int indexInVert                             = TLv2.vi_rd[3 * i + 2];
        vertexPerProcAndIndex[orgProc][indexInVert] = newVerts[i];
    }

    // new polygons will receive a dense tag, with default value -1, with the processor task they
    // originally belonged to

    // now form the needed cells, in order
    Range newPolygons;
    int ne = TLc2.get_n();
    for( int i = 0; i < ne; i++ )
    {
        int orgProc  = TLc2.vi_rd[i * sizeTuple2 + 1];  // this cell is coming from here, originally
        int sourceID = TLc2.vi_rd[i * sizeTuple2 + 2];  // source parent of the intx cell
        int targetID = TLc2.vi_wr[i * sizeTuple2 + 3];  // target parent of intx cell
        int nve      = TLc2.vi_wr[i * sizeTuple2 + 4];  // number of vertices for the polygon
        std::vector< EntityHandle > conn;
        conn.resize( nve );
        for( int j = 0; j < nve; j++ )
        {
            int indexV      = TLc2.vi_wr[i * sizeTuple2 + 5 + j];
            EntityHandle vh = vertexPerProcAndIndex[orgProc][indexV];
            conn[j]         = vh;
        }
        EntityHandle polyNew;
        MB_CHK_ERR( m_interface->create_element( MBPOLYGON, &conn[0], nve, polyNew ) );
        newPolygons.insert( polyNew );
        MB_CHK_ERR( m_interface->tag_set_data( targetParentTag, &polyNew, 1, &targetID ) );
        MB_CHK_ERR( m_interface->tag_set_data( sourceParentTag, &polyNew, 1, &sourceID ) );
        MB_CHK_ERR( m_interface->tag_set_data( ghostTag, &polyNew, 1, &orgProc ) );
    }

#ifdef MOAB_DBG
    EntityHandle tmpSet3;
    MB_CHK_SET_ERR( m_interface->create_meshset( MESHSET_SET, tmpSet3 ), "Can't create temporary set3" );
    // add the boundary set and edges, and save it to a file
    MB_CHK_SET_ERR( m_interface->add_entities( tmpSet3, newPolygons ), "Can't add entities" );

    std::stringstream ffs4;
    ffs4 << "extraIntxCells" << rank << ".h5m";
    MB_CHK_ERR( m_interface->write_mesh( ffs4.str().c_str(), &tmpSet3, 1 ) );
#endif

    // add the new polygons to the overlap set
    // these will be ghosted, so will participate in conservation only
    MB_CHK_ERR( m_interface->add_entities( m_overlap_set, newPolygons ) );
    return MB_SUCCESS;
}
#endif

#undef MOAB_DBG

ErrorCode TempestRemapper::GetIMasks( Remapper::IntersectionContext ctx, std::vector< int >& masks )
{
    Tag maskTag;
    // it should have been created already, if not, we might have a problem
    int def_val = 1;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "GRID_IMASK", 1, MB_TYPE_INTEGER, maskTag, MB_TAG_DENSE | MB_TAG_CREAT,
                                                 &def_val ),
                    "Trouble creating GRID_IMASK tag" );

    // m_source_ordered/m_target_ordered are normally built by SetMeshSet (the "load from a MOAB
    // file, then convert to Tempest" path); a caller that instead builds the mesh in Tempest and
    // calls ConvertTempestMesh (native Mesh -> MOAB) populates m_source_entities/m_target_entities
    // but never that ordered wrapper. tag_get_data on an empty handle array plus a 0 count is
    // MOAB's "whole-mesh tag" convention (Core.cpp CHECK_MESH_NULL): it substitutes one root
    // entity and writes through &masks[0] on an empty (unallocated, nullptr-backed) vector --
    // a null-pointer write. Build the ordered list lazily from the Range that IS populated
    // rather than pass through an accidentally-empty one.
    if( ctx == Remapper::SourceMesh && !point_cloud_source && m_source_ordered.handles.empty() &&
        m_source_entities.size() )
        set_ordered_from_range( m_source_entities, m_source_ordered );
    if( ctx == Remapper::TargetMesh && !point_cloud_target && m_target_ordered.handles.empty() &&
        m_target_entities.size() )
        set_ordered_from_range( m_target_entities, m_target_ordered );

    switch( ctx )
    {
        case Remapper::SourceMesh: {
            if( point_cloud_source )
            {
                masks.resize( m_source_vertices.size() );
                MB_CHK_SET_ERR( m_interface->tag_get_data( maskTag, m_source_vertices, &masks[0] ),
                                "Trouble getting GRID_IMASK tag" );
            }
            else if( m_source_ordered.handles.empty() )
            {
                masks.clear();
            }
            else
            {
                masks.resize( m_source_ordered.handles.size() );
                MB_CHK_SET_ERR( m_interface->tag_get_data( maskTag, m_source_ordered.handles.data(),
                                                           m_source_ordered.handles.size(), &masks[0] ),
                                "Trouble getting GRID_IMASK tag" );
            }
            return MB_SUCCESS;
        }
        case Remapper::TargetMesh: {
            if( point_cloud_target )
            {
                masks.resize( m_target_vertices.size() );
                MB_CHK_SET_ERR( m_interface->tag_get_data( maskTag, m_target_vertices, &masks[0] ),
                                "Trouble getting GRID_IMASK tag" );
            }
            else if( m_target_ordered.handles.empty() )
            {
                masks.clear();
            }
            else
            {
                masks.resize( m_target_ordered.handles.size() );
                MB_CHK_SET_ERR( m_interface->tag_get_data( maskTag, m_target_ordered.handles.data(),
                                                           m_target_ordered.handles.size(), &masks[0] ),
                                "Trouble getting GRID_IMASK tag" );
            }
            return MB_SUCCESS;
        }
        case Remapper::CoveringMesh:
        case Remapper::OverlapMesh:
        default:
            return MB_SUCCESS;
    }
}

}  // namespace moab
