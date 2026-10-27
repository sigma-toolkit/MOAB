/*
 * Intx2MeshEdges.cpp
 *
 *  Created on: Aug. 4, 2025
 *      Author: iulian
 */

#include "moab/IntxMesh/Intx2MeshEdges.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#endif

namespace moab
{

Intx2MeshEdges::Intx2MeshEdges( Interface* mbimpl, IntxAreaUtils::AreaMethod amethod )
    : Intx2MeshOnSphere( mbimpl, amethod )
{
}

Intx2MeshEdges::~Intx2MeshEdges()
{
    // TODO Auto-generated destructor stub
}

ErrorCode Intx2MeshEdges::recordEdgeDecomposition( EntityHandle targetEdge,
                                                   std::vector< EntityHandle >& subEdges,
                                                   const std::vector< EntityHandle >& verticesSubEdges,
                                                   const EntityHandle* targetConnectivity,
                                                   double recoveredFraction,
                                                   Tag sourceParentTag )
{
    const size_t numEdges = subEdges.size();
    if( !targetConnectivity || numEdges == 0 || verticesSubEdges.size() != 2 * numEdges )
        MB_CHK_SET_ERR( MB_FAILURE, "Invalid subedge decomposition input for target edge " << targetEdge );

    EntityHandle currentVertex   = targetConnectivity[0];
    const EntityHandle endVertex = targetConnectivity[1];
    std::vector< EntityHandle > chain;
    std::vector< int > orientations;
    std::vector< bool > used( numEdges, false );
    chain.reserve( numEdges );
    orientations.reserve( numEdges );
    for( size_t i = 0; i < numEdges; ++i )
    {
        bool found = false;
        for( size_t j = 0; j < numEdges; ++j )
        {
            if( used[j] ) continue;
            if( verticesSubEdges[2 * j] == currentVertex )
            {
                currentVertex = verticesSubEdges[2 * j + 1];
                chain.push_back( subEdges[j] );
                orientations.push_back( 1 );
                used[j] = true;
                found   = true;
                break;
            }
            if( verticesSubEdges[2 * j + 1] == currentVertex )
            {
                currentVertex = verticesSubEdges[2 * j];
                chain.push_back( subEdges[j] );
                orientations.push_back( -1 );
                used[j] = true;
                found   = true;
                break;
            }
        }
        if( !found )
            MB_CHK_SET_ERR( MB_FAILURE, "Subedges do not form a complete chain for target edge " << targetEdge );
    }
    if( currentVertex != endVertex )
        MB_CHK_SET_ERR( MB_FAILURE, "Subedge chain does not reach the endpoint of target edge " << targetEdge );

    EdgeIntersectionRecord record;
    record.target_edge        = targetEdge;
    record.recovered_fraction = recoveredFraction;
    record.segments.reserve( numEdges );
    std::vector< EntityHandle >& chainVertices = edgeVertices[targetEdge];
    std::vector< int >& polygonIds             = edgePolygons[targetEdge];
    chainVertices.clear();
    polygonIds.clear();
    chainVertices.push_back( targetConnectivity[0] );

    EntityHandle orderedStart = targetConnectivity[0];
    for( size_t j = 0; j < numEdges; ++j )
    {
        const EntityHandle subedge              = chain[j];
        const EntityHandle* subedgeConnectivity = NULL;
        int connectivitySize                    = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( subedge, subedgeConnectivity, connectivitySize ),
                        "Failed to get connectivity for subedge " << subedge );
        if( connectivitySize != 2 )
            MB_CHK_SET_ERR( MB_FAILURE, "Subedge " << subedge << " does not have two endpoints" );
        const EntityHandle orderedEnd = orientations[j] > 0 ? subedgeConnectivity[1] : subedgeConnectivity[0];
        if( subedgeConnectivity[orientations[j] > 0 ? 0 : 1] != orderedStart )
            MB_CHK_SET_ERR( MB_FAILURE, "Subedge connectivity changed while recording target edge " << targetEdge );

        EdgeIntersectionSegment segment;
        MB_CHK_ERR( makeSegment( subedge, orderedStart, orderedEnd, orientations[j], sourceParentTag, segment ) );
        record.segments.push_back( segment );
        chainVertices.push_back( orderedEnd );
        polygonIds.push_back( segment.source_parent_gid );
        orderedStart = orderedEnd;
    }

    subEdges = chain;
    edgeDecompositions.push_back( record );
    return MB_SUCCESS;
}

ErrorCode Intx2MeshEdges::makeSegment( EntityHandle subedge,
                                       EntityHandle start,
                                       EntityHandle end,
                                       int orientation,
                                       Tag sourceParentTag,
                                       EdgeIntersectionSegment& segment )
{
    std::vector< EntityHandle > adjacentPolygons;
    MB_CHK_SET_ERR( mb->get_adjacencies( &subedge, 1, 2, false, adjacentPolygons, Interface::UNION ),
                    "Failed to get polygons adjacent to subedge " << subedge );
    std::set< int > sourceParents;
    for( size_t polygon = 0; polygon < adjacentPolygons.size(); ++polygon )
    {
        const EntityHandle candidate = adjacentPolygons[polygon];
        int candidateParent           = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( sourceParentTag, &candidate, 1, &candidateParent ),
                        "Failed to read source parent for subedge " << subedge );
        if( candidateParent > 0 ) sourceParents.insert( candidateParent );
    }
    if( sourceParents.empty() )
        MB_CHK_SET_ERR( MB_FAILURE, "Subedge " << subedge << " has no positive source parent ID" );

    segment.subedge      = subedge;
    segment.start_vertex = start;
    segment.end_vertex   = end;
    segment.source_parent_gids.assign( sourceParents.begin(), sourceParents.end() );
    segment.source_parent_gid = segment.source_parent_gids.front();
    segment.orientation       = orientation;
    return MB_SUCCESS;
}

ErrorCode Intx2MeshEdges::coveredStretches( EntityHandle edge,
                                            const std::vector< EntityHandle >& polygons,
                                            std::vector< CoveredStretch >& stretches,
                                            double& edgeLength )
{
    stretches.clear();
    const EntityHandle* conn = NULL;
    int nv                   = 0;
    MB_CHK_SET_ERR( mb->get_connectivity( edge, conn, nv ), "Failed to get connectivity of edge " << edge );
    if( nv != 2 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge " << edge << " does not have two endpoints" );
    CartVect ends[2];
    MB_CHK_SET_ERR( mb->get_coords( conn, 2, ends[0].array() ), "Failed to get coordinates of edge " << edge );
    ends[0].normalize();
    ends[1].normalize();
    edgeLength = angle_robust( ends[0], ends[1] );
    if( !( edgeLength > 0.0 ) ) MB_CHK_SET_ERR( MB_FAILURE, "Edge " << edge << " has zero length" );
    CartVect normal = ends[0] * ends[1];
    normal.normalize();

    std::vector< EntityHandle > candidates;
    if( !polygons.empty() )
        MB_CHK_SET_ERR( mb->get_adjacencies( &polygons[0], static_cast< int >( polygons.size() ), 1, false, candidates,
                                             Interface::UNION ),
                        "Failed to get sub-edges of the polygons adjacent to edge " << edge );

    // A sub-edge lies on the edge when both endpoints are on its great circle (distance from
    // the plane, in radians) and inside the arc. The tolerance is absolute in radians, so it
    // does not depend on the edge length the way a projected-area test does.
    const double tolerance = 1.0e-12;
    std::vector< CoveredStretch > found;
    for( size_t i = 0; i < candidates.size(); ++i )
    {
        const EntityHandle* sconn = NULL;
        int snv                   = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( candidates[i], sconn, snv ), "Failed to get sub-edge connectivity" );
        if( snv != 2 ) continue;
        CartVect p[2];
        MB_CHK_SET_ERR( mb->get_coords( sconn, 2, p[0].array() ), "Failed to get sub-edge coordinates" );
        bool onEdge = true;
        double t[2] = { 0.0, 0.0 };
        for( int j = 0; j < 2 && onEdge; ++j )
        {
            p[j].normalize();
            if( std::fabs( normal % p[j] ) > tolerance ) onEdge = false;
            t[j] = angle_robust( ends[0], p[j] );
            if( t[j] + angle_robust( p[j], ends[1] ) > edgeLength + tolerance ) onEdge = false;
        }
        if( !onEdge || std::fabs( t[1] - t[0] ) <= tolerance ) continue;
        CoveredStretch stretch;
        stretch.subedge = candidates[i];
        const int first = t[0] < t[1] ? 0 : 1;
        stretch.start_vertex = sconn[first];
        stretch.end_vertex   = sconn[1 - first];
        stretch.t_start      = t[first];
        stretch.t_end        = t[1 - first];
        stretch.orientation  = first == 0 ? 1 : -1;
        found.push_back( stretch );
    }

    // Order along the arc. The two cells on either side of the edge can each contribute the
    // same stretch, so a stretch starting before the previous one ended is a duplicate and is
    // dropped; one that overlaps without matching means inconsistent intersection geometry.
    std::sort( found.begin(), found.end(), []( const CoveredStretch& x, const CoveredStretch& y ) {
        return x.t_start != y.t_start ? x.t_start < y.t_start : x.t_end < y.t_end;
    } );
    double lastEnd = -1.0;
    for( size_t i = 0; i < found.size(); ++i )
    {
        if( found[i].t_start >= lastEnd - tolerance )
        {
            stretches.push_back( found[i] );
            lastEnd = found[i].t_end;
        }
        else if( found[i].t_end > lastEnd + tolerance )
            MB_CHK_SET_ERR( MB_FAILURE, "Intersection sub-edges partially overlap along edge " << edge );
    }
    return MB_SUCCESS;
}

ErrorCode Intx2MeshEdges::recordPartialEdgeDecomposition( EntityHandle targetEdge,
                                                          const std::vector< CoveredStretch >& stretches,
                                                          double edgeLength,
                                                          Tag sourceParentTag )
{
    EdgeIntersectionRecord record;
    record.target_edge         = targetEdge;
    record.bounds_covered_cell = false;
    record.segments.reserve( stretches.size() );
    std::vector< EntityHandle >& chainVertices = edgeVertices[targetEdge];
    std::vector< int >& polygonIds             = edgePolygons[targetEdge];
    chainVertices.clear();
    polygonIds.clear();
    double covered = 0.0;
    for( size_t i = 0; i < stretches.size(); ++i )
    {
        EdgeIntersectionSegment segment;
        MB_CHK_ERR( makeSegment( stretches[i].subedge, stretches[i].start_vertex, stretches[i].end_vertex,
                                 stretches[i].orientation, sourceParentTag, segment ) );
        record.segments.push_back( segment );
        chainVertices.push_back( stretches[i].start_vertex );
        chainVertices.push_back( stretches[i].end_vertex );
        polygonIds.push_back( segment.source_parent_gid );
        covered += stretches[i].t_end - stretches[i].t_start;
    }
    record.recovered_fraction = std::min( 1.0, covered / edgeLength );
    edgeDecompositions.push_back( record );
    return MB_SUCCESS;
}

ErrorCode Intx2MeshEdges::SourceEdgeCoverage( std::map< EntityHandle, double >& fractions )
{
    fractions.clear();
    Tag sourceParentTag;
    MB_CHK_SET_ERR( mb->tag_get_handle( "SourceParent", sourceParentTag ), "Failed to get the SourceParent tag" );
    Tag gidTag = mb->globalId_tag();
    Range sourceCells, polygons, sourceEdges;
    MB_CHK_SET_ERR( mb->get_entities_by_dimension( mbs1, 2, sourceCells ), "Failed to get source cells" );
    MB_CHK_SET_ERR( mb->get_entities_by_dimension( outSet, 2, polygons ), "Failed to get intersection polygons" );
    std::map< int, std::vector< EntityHandle > > polygonsByParent;
    if( !polygons.empty() )
    {
        std::vector< int > parents( polygons.size() );
        MB_CHK_SET_ERR( mb->tag_get_data( sourceParentTag, polygons, &parents[0] ),
                        "Failed to read intersection polygon source parents" );
        size_t i = 0;
        for( Range::iterator it = polygons.begin(); it != polygons.end(); ++it, ++i )
            polygonsByParent[parents[i]].push_back( *it );
    }
    MB_CHK_SET_ERR( mb->get_adjacencies( sourceCells, 1, false, sourceEdges, Interface::UNION ),
                    "Failed to get source edges" );
    for( Range::iterator e = sourceEdges.begin(); e != sourceEdges.end(); ++e )
    {
        std::vector< EntityHandle > adjacent, candidates;
        MB_CHK_SET_ERR( mb->get_adjacencies( &( *e ), 1, 2, false, adjacent, Interface::UNION ),
                        "Failed to get cells adjacent to source edge" );
        for( size_t k = 0; k < adjacent.size(); ++k )
        {
            if( sourceCells.index( adjacent[k] ) < 0 ) continue;
            int gid = 0;
            MB_CHK_SET_ERR( mb->tag_get_data( gidTag, &adjacent[k], 1, &gid ), "Failed to read source cell id" );
            const std::map< int, std::vector< EntityHandle > >::const_iterator it = polygonsByParent.find( gid );
            if( it != polygonsByParent.end() ) candidates.insert( candidates.end(), it->second.begin(), it->second.end() );
        }
        std::vector< CoveredStretch > stretches;
        double length = 0.0;
        MB_CHK_ERR( coveredStretches( *e, candidates, stretches, length ) );
        double covered = 0.0;
        for( size_t k = 0; k < stretches.size(); ++k ) covered += stretches[k].t_end - stretches[k].t_start;
        fractions[*e] = std::min( 1.0, covered / length );
    }
    return MB_SUCCESS;
}

ErrorCode Intx2MeshEdges::EdgeSplits( double areaTolerance )
{

    edgeVertices.clear();
    edgePolygons.clear();
    recoveredCells.clear();
    edgeDecompositions.clear();

    Tag parentTag, otherParentTag;
    ErrorCode rval;

    rval = mb->tag_get_handle( "TargetParent", parentTag );MB_CHK_SET_ERR( rval, "can't get parent target tag in edge map" );
    rval = mb->tag_get_handle( "SourceParent", otherParentTag );MB_CHK_SET_ERR( rval, "can't get parent source tag in edge map" );

    Tag fractionTag;
    rval = mb->tag_get_handle( "edge_recovery_fraction", fractionTag );MB_CHK_SET_ERR( rval, "can't get tag for recovery fraction" );
    Tag subTag;
    rval = mb->tag_get_handle( "num_sub_ents", subTag );MB_CHK_SET_ERR( rval, "can't get tag NumSubEdges" );
    Tag areaDiffTag;
    rval = mb->tag_get_handle( "area_diff", areaDiffTag );MB_CHK_SET_ERR( rval, "can't get tag AreaDiff" );
    Tag areaTag;
    rval = mb->tag_get_handle( "area", areaTag );MB_CHK_SET_ERR( rval, "can't get tag Area" );

    Range parentCells;
    rval = mb->get_entities_by_dimension( mbs2, 2, parentCells );MB_CHK_SET_ERR( rval, "can't get parent cells" );
    Range initialEdges;
    // we will assume the edges are already included in the target mesh
    // we do not want to create them
    rval = mb->get_adjacencies( parentCells, 1, false, initialEdges, Interface::UNION );MB_CHK_SET_ERR( rval, "can't get parent edges" );
    std::cout << " number of original input edges:" << initialEdges.size() << "\n";

    // get all polygons in the intx set
    Range cells;
    rval = mb->get_entities_by_dimension( outSet, 2, cells );MB_CHK_SET_ERR( rval, "can't get intersection cells" );
    // create all edges adjacent to the cells in the intx set
    // some might be original edges from edge or target meshes
    Range intxEdges;
    rval = mb->get_adjacencies( cells, 1, true, intxEdges, Interface::UNION );MB_CHK_SET_ERR( rval, "can't create adjacent intx edges " );
    std::cout << " number of intx edges:" << intxEdges.size() << "\n";

    // first, identify input polygons that are recovered fully
    // get global ids of the initial cells
    std::vector< int > parentGids( parentCells.size() );
    Tag gidTag = mb->globalId_tag();
    rval       = mb->tag_get_data( gidTag, parentCells, &parentGids[0] );MB_CHK_SET_ERR( rval, "can't get parent global ids" );
    std::map< int, double > initAreas;  // get areas of those initial cells
    int i = 0;
    std::vector< double > coords( 3 * 20 );  // enough vertices, at most 30, good for intx polygons too
    int num_nodes = 0;                       // num nodes in cells
    const EntityHandle* verts;
    IntxAreaUtils areaAdaptor( this->areaMethod );
    std::map< int, double > recoveredAreas;                // get areas of from intersection cells
    std::map< int, EntityHandle > mapFromGIDToParent;
    std::map< int, std::vector< EntityHandle > > mapFromParentGIDToIntxCells;
    for( Range::iterator it = parentCells.begin(); it != parentCells.end(); ++it, i++ )
    {
        EntityHandle parentCell = *it;
        rval                    = mb->get_connectivity( parentCell, verts, num_nodes );MB_CHK_SET_ERR( rval, "can't get connectivity of parent cell" );
        // get coordinates
        rval = mb->get_coords( verts, num_nodes, &coords[0] );MB_CHK_SET_ERR( rval, "can't get coords of parent cell" );

        double area = areaAdaptor.area_spherical_polygon( &coords[0], num_nodes, 1. );
        rval        = mb->tag_set_data( areaTag, &parentCell, 1, &area );MB_CHK_SET_ERR( rval, "can't set area Tag on parent cell" );
        int parentID                 = parentGids[i];
        initAreas[parentID]          = area;
        recoveredAreas[parentID]     = 0.;
        mapFromGIDToParent[parentID] = parentCell;
        mapFromParentGIDToIntxCells[parentID];  // just initialize it with empty vector
    }

    for( Range::iterator it = cells.begin(); it != cells.end(); ++it )
    {
        EntityHandle cell = *it;
        rval              = mb->get_connectivity( cell, verts, num_nodes );MB_CHK_SET_ERR( rval, "can't get connectivity of intx cell" );
        // get coordinates
        rval = mb->get_coords( verts, num_nodes, &coords[0] );MB_CHK_SET_ERR( rval, "can't get coods of intx cell" );
        double intx_area = areaAdaptor.area_spherical_polygon( &coords[0], num_nodes, 1. );
        int parentID     = 0;
        rval             = mb->tag_get_data( parentTag, &cell, 1, &parentID );MB_CHK_SET_ERR( rval, "can't get parent Tag" );
        recoveredAreas[parentID] += intx_area;
        mapFromParentGIDToIntxCells[parentID].push_back( cell );
    }
    int recovered = 0, notRecovered = 0;
    //Range recoveredCells;
    for( size_t j = 0; j < parentGids.size(); j++ )
    {
        int parentID            = parentGids[j];
        EntityHandle parentCell = parentCells[j];
        double areaDiff         = initAreas[parentID] - recoveredAreas[parentID];
        rval                    = mb->tag_set_data( areaDiffTag, &parentCell, 1, &areaDiff );MB_CHK_SET_ERR( rval, "can't set diff area Tag" );
        double numIntxcells = static_cast< double >( mapFromParentGIDToIntxCells[parentID].size() );
        rval                = mb->tag_set_data( subTag, &parentCell, 1, &numIntxcells );MB_CHK_SET_ERR( rval, "can't set num sub ents Tag" );
        if( fabs( areaDiff ) < areaTolerance )
        {
            recovered++;
            recoveredCells.insert( parentCells[j] );  // should we use a std::vector, that will be ordered already ?
        }
        else
            notRecovered++;
    }
    std::cout << "recovered initial cells: " << recovered << " vs:" << notRecovered << " not recovered \n";
    // initial edges that should be decomposable from intx edges
    Range recoverableEdges;
    rval = mb->get_adjacencies( recoveredCells, 1, false, recoverableEdges, Interface::UNION );MB_CHK_SET_ERR( rval, "can't get recoverable edges" );

    // now recover each edge, looking at intx polygons forming one of the adjacent cells, that is in initial recoverable set
    int recoveredEdges = 0;
    int unrecovered    = 0;
    int identity_edges = 0;  // edges that are formed by one intx edge, itself, the original
    std::map< EntityHandle, std::vector< EntityHandle > > mapEdges;
    for( Range::iterator eit = recoverableEdges.begin(); eit != recoverableEdges.end(); ++eit )
    {
        EntityHandle initialEdge = *eit;
        // if this edge is among intxEdges, we are done
        int index = intxEdges.index( initialEdge );
        if( index >= 0 )
        {
            mapEdges[initialEdge].push_back( initialEdge );
            identity_edges++;
            recoveredEdges++;
            double numSubEdges = 1.;
            rval               = mb->tag_set_data( subTag, &initialEdge, 1, &numSubEdges );MB_CHK_SET_ERR( rval, "can't set num sub ents Tag" );
            // get vertices and intx poly attached to it
            int nve = 0;
            const EntityHandle* connCell;
            rval = mb->get_connectivity( initialEdge, connCell, nve );MB_CHK_SET_ERR( rval, "can't get connectivity of parent cell" );
            std::vector< EntityHandle > identitySubedges( 1, initialEdge );
            std::vector< EntityHandle > identityVertices;
            identityVertices.push_back( connCell[0] );
            identityVertices.push_back( connCell[1] );
            MB_CHK_SET_ERR( recordEdgeDecomposition( initialEdge, identitySubedges, identityVertices, connCell, 1.0,
                                                     otherParentTag ),
                            "Failed to record identity decomposition for target edge " << initialEdge );
            continue;  // no need to sweat it anymore
        }
        // get adjacent polygons; if there is an adj polygon in intx cells, we are done; if not, get one in the initial recoveredCells range
        Range initialAdjCells;
        rval = mb->get_adjacencies( &initialEdge, 1, 2, false, initialAdjCells, Interface::UNION );MB_CHK_SET_ERR( rval, "can't get adjacent initial cells" );
        if( initialAdjCells.size() == 0 ) MB_CHK_SET_ERR( MB_FAILURE, "no adjacent initial cells" );
        // intersect with recoveredCells
        Range adjRecoveredInitialCell = intersect( initialAdjCells, recoveredCells );
        if( adjRecoveredInitialCell.size() == 0 )
            MB_CHK_SET_ERR( MB_FAILURE, "no adjacent initial cells that are recovered" );
        // get all edges adjacent to intersection polygons that form one of the recovered initial cell
        EntityHandle recoveredCell = adjRecoveredInitialCell[0];  // first one
        int nv                     = 0;
        const EntityHandle* connCell;
        rval = mb->get_connectivity( recoveredCell, connCell, nv );MB_CHK_SET_ERR( rval, "can't get connectivity of parent cell" );
        int cellGlobalId = 0;
        rval             = mb->tag_get_data( gidTag, &recoveredCell, 1, &cellGlobalId );MB_CHK_SET_ERR( rval, "can't get id of parent cell" );
        // list of intx polygons in it:
        std::vector< EntityHandle >& listIntxCells = mapFromParentGIDToIntxCells[cellGlobalId];
        std::vector< EntityHandle > candidateEdges;
        rval =
            mb->get_adjacencies( &listIntxCells[0], listIntxCells.size(), 1, false, candidateEdges, Interface::UNION );MB_CHK_SET_ERR( rval, "can't get adj edges" );
        // add all edges that have both vertices on the original edge
        CartVect verticesOriginal[2];
        const EntityHandle* connEdge;
        int numVerts = 0;
        rval         = mb->get_connectivity( initialEdge, connEdge, numVerts );MB_CHK_SET_ERR( rval, "can't get connectivity of initial edge" );

        rval = mb->get_coords( connEdge, numVerts, verticesOriginal[0].array() );MB_CHK_SET_ERR( rval, "can't get coordinates of vertices of initial edge" );
        // get gnomonic plane for the start of the edge
        int gnomonicPlane = 0;
        IntxUtils::decide_gnomonic_plane( verticesOriginal[0], gnomonicPlane );
        double coords2D[6];  // coords in gnomonic plane, for interior point decision
        rval = IntxUtils::gnomonic_projection( verticesOriginal[0], 1.0, gnomonicPlane, coords2D[0], coords2D[1] );MB_CHK_SET_ERR( rval, "can't get gnomonic coords" );
        rval = IntxUtils::gnomonic_projection( verticesOriginal[1], 1.0, gnomonicPlane, coords2D[2], coords2D[3] );MB_CHK_SET_ERR( rval, "can't get gnomonic coords" );

        double edgeLength =
            angle_robust( verticesOriginal[0], verticesOriginal[1] );  // distance on sphere of radius 1 is the angle
        // loop now over candidateEdges
        double recoveredLength = 0.;
        std::vector< EntityHandle > VerticesSubEdges;  // push all vertices here, so we can order the subedges later
        for( size_t i = 0; i < candidateEdges.size(); i++ )
        {
            EntityHandle subedge = candidateEdges[i];
            // get its vertex coordinates:
            const EntityHandle* connEdge2;
            rval = mb->get_connectivity( subedge, connEdge2, numVerts );MB_CHK_SET_ERR( rval, "can't get connectivity of candidate edge" );
            CartVect verticesSubEdge[2];
            rval = mb->get_coords( connEdge2, numVerts, verticesSubEdge[0].array() );MB_CHK_SET_ERR( rval, "can't get coordinates of vertices of initial edge" );
            // decide if they are on the initial edge (form an angle)
            bool onEdge = true;
            for( int j = 0; j < 2 && onEdge; j++ )
            {
                rval =
                    IntxUtils::gnomonic_projection( verticesSubEdge[j], 1.0, gnomonicPlane, coords2D[4], coords2D[5] );MB_CHK_SET_ERR( rval, "can't get gnomonic coords of subedge" );
                // area of triangle in gnomonic plane should be 0
                double areaAbs = fabs( IntxUtils::area2D( &coords2D[0], &coords2D[2], &coords2D[4] ) );

                if( areaAbs > 1.e-14 ) onEdge = false;
            }
            if( onEdge )
            {
                double subEdgeLen = angle_robust( verticesSubEdge[0], verticesSubEdge[1] );
                recoveredLength += subEdgeLen;
                mapEdges[initialEdge].push_back( subedge );
                VerticesSubEdges.push_back( connEdge2[0] );
                VerticesSubEdges.push_back( connEdge2[1] );
            }
        }
        double fraction = recoveredLength / edgeLength;
        rval            = mb->tag_set_data( fractionTag, &initialEdge, 1, &fraction );MB_CHK_SET_ERR( rval, "can't set fraction on initial edge" );
        double numSubEdge = double( mapEdges[initialEdge].size() );
        rval              = mb->tag_set_data( subTag, &initialEdge, 1, &numSubEdge );MB_CHK_SET_ERR( rval, "can't set number of subedges on initial edge" );
        // now , reorder the subedges to create a chain along the original edge
        // if we cannot form a chain, it means we have a problem
        // order subedges on the original edge, and find out their orientation
        // set also the parent tag on the edge, either source or target parent
        // in some cases, the parents can be both
        MB_CHK_SET_ERR( recordEdgeDecomposition( initialEdge, mapEdges[initialEdge], VerticesSubEdges, connEdge,
                                                 fraction, otherParentTag ),
                        "Failed to record decomposition for target edge " << initialEdge );
        recoveredEdges++;
    }

    // Every target edge that bounds no covered cell: record only the stretches that lie in
    // the source domain, collected from the overlap polygons of whichever adjacent target
    // cells have any, with their covered length fraction (0 when the edge is uncovered).
    Range otherEdges = subtract( initialEdges, recoverableEdges );
    int wholeEdges = 0, partialEdges = 0, uncoveredEdges = 0;
    for( Range::iterator eit = otherEdges.begin(); eit != otherEdges.end(); ++eit )
    {
        EntityHandle edge = *eit;
        Range adjacentCells;
        rval = mb->get_adjacencies( &edge, 1, 2, false, adjacentCells, Interface::UNION );MB_CHK_SET_ERR( rval, "can't get cells adjacent to edge" );
        adjacentCells = intersect( adjacentCells, parentCells );
        std::vector< EntityHandle > polygons;
        for( Range::iterator cit = adjacentCells.begin(); cit != adjacentCells.end(); ++cit )
        {
            int cellGid = 0;
            rval        = mb->tag_get_data( gidTag, &( *cit ), 1, &cellGid );MB_CHK_SET_ERR( rval, "can't get id of adjacent cell" );
            const std::vector< EntityHandle >& cellPolygons = mapFromParentGIDToIntxCells[cellGid];
            polygons.insert( polygons.end(), cellPolygons.begin(), cellPolygons.end() );
        }
        std::vector< CoveredStretch > stretches;
        double edgeLength = 0.0;
        MB_CHK_SET_ERR( coveredStretches( edge, polygons, stretches, edgeLength ),
                        "Failed to collect covered stretches of target edge " << edge );
        MB_CHK_SET_ERR( recordPartialEdgeDecomposition( edge, stretches, edgeLength, otherParentTag ),
                        "Failed to record partial decomposition for target edge " << edge );
        double fraction   = edgeDecompositions.back().recovered_fraction;
        double numSubEdge = double( stretches.size() );
        rval              = mb->tag_set_data( fractionTag, &edge, 1, &fraction );MB_CHK_SET_ERR( rval, "can't set fraction on edge" );
        rval              = mb->tag_set_data( subTag, &edge, 1, &numSubEdge );MB_CHK_SET_ERR( rval, "can't set number of subedges on edge" );
        if( stretches.empty() )
            uncoveredEdges++;
        else if( std::fabs( fraction - 1.0 ) <= areaTolerance )
            wholeEdges++;
        else
            partialEdges++;
    }

    std::cout << " recoveredEdges:" << recoveredEdges << " identity edges:" << identity_edges
              << " unrecovered edges:" << unrecovered << "\n";
    if( !otherEdges.empty() )
        std::cout << " edges bounding no covered cell:" << otherEdges.size() << " (whole:" << wholeEdges
                  << " partial:" << partialEdges << " uncovered:" << uncoveredEdges << ")\n";
    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_PNETCDF
#ifdef MOAB_HAVE_MPI
ErrorCode Intx2MeshEdges::write_edge_map_parallel( const char* fileName )
{
    // open for writing the pnetcdf nc file
    int ncid;  // file id
    int ncell_dimid, max_edge_dimid, max_sub_edge_dimid, max_sub_edgeP1_dimid;
    int retval;  // return val for nc
    //Below is an example code fragment that sets the file header hint to 1MB and pass it to PnetCDF when creating a file.

    if( ( retval = ncmpi_create( parcomm->comm(), fileName, NC_CLOBBER | NC_64BIT_DATA, MPI_INFO_NULL, &ncid ) ) )
        ERR( retval );

    int num_cells_local;
    Range polys;
    ErrorCode rval = mb->get_entities_by_dimension( mbs2, 2, polys );MB_CHK_SET_ERR( rval, "Failed to get polygons" );
    num_cells_local = (int)polys.size();

    int num_cells = 0;
    // do  mpi reduce all, to find out the total num_cells;
    MPI_Allreduce( &num_cells_local, &num_cells, 1, MPI_INTEGER, MPI_SUM, parcomm->comm() );

    if( ( retval = ncmpi_def_dim( ncid, "num_cells", num_cells, &ncell_dimid ) ) ) ERR( retval );

    Tag gid = mb->globalId_tag();
    std::vector< int > global_ids_polys( num_cells_local );
    rval = mb->tag_get_data( gid, polys, global_ids_polys.data() );MB_CHK_SET_ERR( rval, "Failed to get ids of cells" );
    Range localGidCells;
    std::copy( global_ids_polys.rbegin(), global_ids_polys.rend(), range_inserter( localGidCells ) );

    // find max_edges and max subedges
    int max_edge = -1, max_sub_edge = -1, max_subedge1 = -1;

    for( auto it = polys.begin(); it != polys.end(); ++it )
    {
        EntityHandle polygon     = *it;
        const EntityHandle* conn = nullptr;
        int nv;
        rval = mb->get_connectivity( polygon, conn, nv );MB_CHK_SET_ERR( rval, "Failed to get connectivity" );
        if( max_edge < nv ) max_edge = nv;
    }
    int max_edgeg = 0;
    // do  mpi reduce all, to find out the max number of edges;
    MPI_Allreduce( &max_edge, &max_edgeg, 1, MPI_INTEGER, MPI_MAX, parcomm->comm() );
    if( ( retval = ncmpi_def_dim( ncid, "max_edges", max_edgeg, &max_edge_dimid ) ) ) ERR( retval );
    max_edge = max_edgeg;
    for( auto mapit = edgePolygons.begin(); mapit != edgePolygons.end(); ++mapit )
    {
        int nsb = (int)mapit->second.size();
        if( max_sub_edge < nsb ) max_sub_edge = nsb;
    }
    int max_sub_edgeg = 0;
    // do  mpi reduce all, to find out the max number of subedges;
    MPI_Allreduce( &max_sub_edge, &max_sub_edgeg, 1, MPI_INTEGER, MPI_MAX, parcomm->comm() );
    if( ( retval = ncmpi_def_dim( ncid, "max_sub_edges", max_sub_edgeg, &max_sub_edge_dimid ) ) ) ERR( retval );
    max_sub_edge = max_sub_edgeg;
    max_subedge1 = max_sub_edge + 1;
    if( ( retval = ncmpi_def_dim( ncid, "max_sub_edges1", max_subedge1, &max_sub_edgeP1_dimid ) ) ) ERR( retval );

    int dimids_nbs[2];

    dimids_nbs[0] = ncell_dimid;
    dimids_nbs[1] = max_edge_dimid;
    int varid_nsub;
    if( ( retval = ncmpi_def_var( ncid, "nb_sub_edge", NC_INT, 2, dimids_nbs, &varid_nsub ) ) ) ERR( retval );

    int dimids_cell_assoc[3];
    dimids_cell_assoc[0] = ncell_dimid;
    dimids_cell_assoc[1] = max_edge_dimid;
    dimids_cell_assoc[2] = max_sub_edge_dimid;
    int varid_cell_assoc;
    if( ( retval = ncmpi_def_var( ncid, "cells_assoc", NC_INT, 3, dimids_cell_assoc, &varid_cell_assoc ) ) )
        ERR( retval );

    dimids_cell_assoc[2] = max_sub_edgeP1_dimid;
    int varid_lat, varid_lon;
    if( ( retval = ncmpi_def_var( ncid, "lat_sub_edge", NC_DOUBLE, 3, dimids_cell_assoc, &varid_lat ) ) ) ERR( retval );
    if( ( retval = ncmpi_def_var( ncid, "lon_sub_edge", NC_DOUBLE, 3, dimids_cell_assoc, &varid_lon ) ) ) ERR( retval );

    ncmpi_enddef( ncid );

    // need to find out the owned local cells on this task
    // write only those owned local cells, at the correct location, given by their global id
    // we are repeating the shared edges anyway;
    /// so basically, all local cells are owned; no need to worry, just write them at the correct location in the file, based on
    // their global id
    std::vector< int > nb_sub_edge_per_edge( num_cells_local * max_edge, -9999 );
    std::vector< int > cells_assoc_per_edge( num_cells_local * max_edge * max_sub_edge, -9999 );

    std::vector< double > latvals( num_cells_local * max_edge * max_subedge1, -9999 );
    std::vector< double > lonvals( num_cells_local * max_edge * max_subedge1, -9999 );

    for( auto it = recoveredCells.begin(); it != recoveredCells.end(); ++it )
    {
        EntityHandle polygon = *it;
        int gidPoly          = 0;
        rval                 = mb->tag_get_data( gid, &polygon, 1, &gidPoly );MB_CHK_SET_ERR( rval, "Failed to get id of poly" );
        int indexGidPoly = localGidCells.index( gidPoly );

        const EntityHandle* conn = nullptr;
        int nv;
        rval = mb->get_connectivity( polygon, conn, nv );MB_CHK_SET_ERR( rval, "Failed to get connectivity" );
        for( int i = 0; i < nv; i++ )
        {
            EntityHandle v[2];
            v[0] = conn[i];
            v[1] = conn[( i + 1 ) % nv];
            Range edges;
            rval = mb->get_adjacencies( v, 2, 1, false, edges, Interface::INTERSECT );MB_CHK_SET_ERR( rval, "Failed to get edge" );
            EntityHandle edge = edges[0];
            // reverse or not?
            std::vector< int > poly_assoc                     = edgePolygons[edge];
            nb_sub_edge_per_edge[indexGidPoly * max_edge + i] = (int)poly_assoc.size();
            std::vector< EntityHandle > vertexEdges           = edgeVertices[edge];
            std::vector< CartVect > coords( vertexEdges.size() );
            rval = mb->get_coords( &vertexEdges[0], vertexEdges.size(), &( coords[0][0] ) );MB_CHK_SET_ERR( rval, "can't get coordinates" );
            // convert to lat/lon
            std::vector< double > latv( vertexEdges.size() ), lonv( vertexEdges.size() );
            for( int j = 0; j < (int)vertexEdges.size(); j++ )
            {
                IntxUtils::SphereCoords sph1 = IntxUtils::cart_to_spherical( coords[j] );
                lonv[j]                      = sph1.lon;
                latv[j]                      = sph1.lat;
            }
            // reversed edge or not?
            const EntityHandle* edgeconn = nullptr;
            int nve;
            rval = mb->get_connectivity( edge, edgeconn, nve );MB_CHK_SET_ERR( rval, "Failed to get edge connectivity" );
            bool reverse = false;
            if( v[0] == edgeconn[1] ) reverse = true;
            if( reverse )
            {
                // fill the arrays in reverse order
                int sizep = (int)poly_assoc.size();
                for( int j = 0; j < sizep; j++ )
                {
                    cells_assoc_per_edge[indexGidPoly * max_edge * max_sub_edge + i * max_sub_edge + j] =
                        poly_assoc[sizep - 1 - j];
                }
                sizep = (int)vertexEdges.size();
                for( int j = 0; j < sizep; j++ )
                {
                    latvals[indexGidPoly * max_edge * max_subedge1 + i * max_subedge1 + j] = latv[sizep - 1 - j];
                    lonvals[indexGidPoly * max_edge * max_subedge1 + i * max_subedge1 + j] = lonv[sizep - 1 - j];
                }
            }
            else
            {
                // max_sub_edges
                for( int j = 0; j < (int)poly_assoc.size(); j++ )
                {
                    cells_assoc_per_edge[indexGidPoly * max_edge * max_sub_edge + i * max_sub_edge + j] = poly_assoc[j];
                }
                for( int j = 0; j < (int)vertexEdges.size(); j++ )
                {
                    latvals[indexGidPoly * max_edge * max_subedge1 + i * max_subedge1 + j] = latv[j];
                    lonvals[indexGidPoly * max_edge * max_subedge1 + i * max_subedge1 + j] = lonv[j];
                }
            }
        }
    }

    size_t idxReq    = 0;
    size_t nb_writes = localGidCells.psize();
    std::vector< int > requests( nb_writes * 4 );
    std::vector< int > statuss( nb_writes * 4 );

    size_t indexInArray1 = 0;
    size_t indexInArray2 = 0;
    size_t indexInArray3 = 0;

    for( Range::pair_iterator pair_iter = localGidCells.pair_begin(); pair_iter != localGidCells.pair_end();
         ++pair_iter )  // these will be the size of nb_writes
    {
        EntityHandle starth = pair_iter->first;
        EntityHandle endh   = pair_iter->second;
        MPI_Offset write_start[3], write_count[3];  // max dimension
        write_start[0] = static_cast< MPI_Offset >( starth - 1 );
        write_start[1] = static_cast< MPI_Offset >( 0 );
        write_start[2] = static_cast< MPI_Offset >( 0 );
        write_count[0] = static_cast< MPI_Offset >( endh - starth + 1 );
        write_count[1] = static_cast< MPI_Offset >( max_edge );
        write_count[2] = static_cast< MPI_Offset >( max_sub_edge );

        if( ( retval = ncmpi_iput_vara_int( ncid, varid_nsub, write_start, write_count,  // first 2 are used
                                            &nb_sub_edge_per_edge[indexInArray1], &requests[idxReq++] ) ) )
            ERR( retval );
        indexInArray1 += ( endh - starth + 1 ) * max_edge;

        if( ( retval = ncmpi_iput_vara_int( ncid, varid_cell_assoc, write_start, write_count,  // all 3 are used
                                            &cells_assoc_per_edge[indexInArray2], &requests[idxReq++] ) ) )
            ERR( retval );
        indexInArray2 += ( endh - starth + 1 ) * max_edge * max_sub_edge;

        write_count[2] = max_subedge1;

        if( ( retval = ncmpi_iput_vara_double( ncid, varid_lat, write_start, write_count,  // all 3 are used
                                               &latvals[indexInArray3], &requests[idxReq++] ) ) )
            ERR( retval );

        if( ( retval = ncmpi_iput_vara_double( ncid, varid_lon, write_start, write_count,  // all 3 are used
                                               &lonvals[indexInArray3], &requests[idxReq++] ) ) )
            ERR( retval );

        indexInArray3 += ( endh - starth + 1 ) * max_edge * max_subedge1;
    }
    // Wait outside the loop
    if( ( retval = ncmpi_wait_all( ncid, requests.size(), &requests[0], &statuss[0] ) ) ) ERR( retval );
    if( ( retval = ncmpi_close( ncid ) ) ) ERR( retval );
    return MB_SUCCESS;
}
#endif
#endif

#ifdef MOAB_HAVE_NETCDF
ErrorCode Intx2MeshEdges::write_edge_map( const char* filename )
/*Interface * mb, EntityHandle sf1,
        std::map<EntityHandle, std::vector<EntityHandle>>  & edgeVertices,
        std::map<EntityHandle, std::vector<int>> & edgePolygons,
        moab::Range & recoveredCells)*/
{
    // open for writing the nc file
    int ncid;  // file id
    int ncell_dimid, max_edge_dimid, max_sub_edge_dimid, max_sub_edgeP1_dimid;
    int retval;  // return val for nc
    if( ( retval = nc_create( filename, NC_CLASSIC_MODEL | NC_CLOBBER, &ncid ) ) ) ERRN( retval );
    int num_cells;
    Range polys;
    ErrorCode rval = mb->get_entities_by_dimension( mbs2, 2, polys );MB_CHK_SET_ERR( rval, "Failed to get polygons" );
    num_cells = (int)polys.size();

    if( ( retval = nc_def_dim( ncid, "num_cells", num_cells, &ncell_dimid ) ) ) ERRN( retval );

    Tag gid = mb->globalId_tag();
    // find max_edges and max subedges
    int max_edge = -1, max_sub_edge = -1, max_subedge1 = -1;

    for( auto it = polys.begin(); it != polys.end(); ++it )
    {
        EntityHandle polygon     = *it;
        const EntityHandle* conn = nullptr;
        int nv;
        rval = mb->get_connectivity( polygon, conn, nv );MB_CHK_SET_ERR( rval, "Failed to get connectivity" );
        if( max_edge < nv ) max_edge = nv;
    }
    if( ( retval = nc_def_dim( ncid, "max_edges", max_edge, &max_edge_dimid ) ) ) ERRN( retval );

    for( auto mapit = edgePolygons.begin(); mapit != edgePolygons.end(); ++mapit )
    {
        int nsb = (int)mapit->second.size();
        if( max_sub_edge < nsb ) max_sub_edge = nsb;
    }
    if( ( retval = nc_def_dim( ncid, "max_sub_edges", max_sub_edge, &max_sub_edge_dimid ) ) ) ERRN( retval );
    max_subedge1 = max_sub_edge + 1;
    if( ( retval = nc_def_dim( ncid, "max_sub_edges1", max_subedge1, &max_sub_edgeP1_dimid ) ) ) ERRN( retval );

    int dimids_nbs[2];

    dimids_nbs[0] = ncell_dimid;
    dimids_nbs[1] = max_edge_dimid;
    int varid_nsub;
    if( ( retval = nc_def_var( ncid, "nb_sub_edge", NC_INT, 2, dimids_nbs, &varid_nsub ) ) ) ERRN( retval );

    int dimids_cell_assoc[3];
    dimids_cell_assoc[0] = ncell_dimid;
    dimids_cell_assoc[1] = max_edge_dimid;
    dimids_cell_assoc[2] = max_sub_edge_dimid;
    int varid_cell_assoc;
    if( ( retval = nc_def_var( ncid, "cells_assoc", NC_INT, 3, dimids_cell_assoc, &varid_cell_assoc ) ) )
        ERRN( retval );

    dimids_cell_assoc[2] = max_sub_edgeP1_dimid;
    int varid_lat, varid_lon;
    if( ( retval = nc_def_var( ncid, "lat_sub_edge", NC_DOUBLE, 3, dimids_cell_assoc, &varid_lat ) ) ) ERRN( retval );
    if( ( retval = nc_def_var( ncid, "lon_sub_edge", NC_DOUBLE, 3, dimids_cell_assoc, &varid_lon ) ) ) ERRN( retval );

    nc_enddef( ncid );

    std::vector< int > nb_sub_edge_per_edge( num_cells * max_edge, -9999 );
    std::vector< int > cells_assoc_per_edge( num_cells * max_edge * max_sub_edge, -9999 );

    std::vector< double > latvals( num_cells * max_edge * max_subedge1, -9999 );
    std::vector< double > lonvals( num_cells * max_edge * max_subedge1, -9999 );

    for( auto it = recoveredCells.begin(); it != recoveredCells.end(); ++it )
    {
        EntityHandle polygon = *it;
        int gidPoly          = 0;
        rval                 = mb->tag_get_data( gid, &polygon, 1, &gidPoly );MB_CHK_SET_ERR( rval, "Failed to get id of poly" );
        const EntityHandle* conn = nullptr;
        int nv;
        rval = mb->get_connectivity( polygon, conn, nv );MB_CHK_SET_ERR( rval, "Failed to get connectivity" );
        for( int i = 0; i < nv; i++ )
        {
            EntityHandle v[2];
            v[0] = conn[i];
            v[1] = conn[( i + 1 ) % nv];
            Range edges;
            rval = mb->get_adjacencies( v, 2, 1, false, edges, Interface::INTERSECT );MB_CHK_SET_ERR( rval, "Failed to get edge" );
            EntityHandle edge = edges[0];
            // reverse or not?
            std::vector< int > poly_assoc                        = edgePolygons[edge];
            nb_sub_edge_per_edge[( gidPoly - 1 ) * max_edge + i] = (int)poly_assoc.size();
            std::vector< EntityHandle > vertexEdges              = edgeVertices[edge];
            std::vector< CartVect > coords( vertexEdges.size() );
            rval = mb->get_coords( &vertexEdges[0], vertexEdges.size(), &( coords[0][0] ) );MB_CHK_SET_ERR( rval, "can't get coordinates" );
            // convert to lat/lon
            std::vector< double > latv( vertexEdges.size() ), lonv( vertexEdges.size() );
            for( int j = 0; j < (int)vertexEdges.size(); j++ )
            {
                IntxUtils::SphereCoords sph1 = IntxUtils::cart_to_spherical( coords[j] );
                lonv[j]                      = sph1.lon;
                latv[j]                      = sph1.lat;
            }
            // reversed edge or not?
            const EntityHandle* edgeconn = nullptr;
            int nve;
            rval = mb->get_connectivity( edge, edgeconn, nve );MB_CHK_SET_ERR( rval, "Failed to get edge connectivity" );
            bool reverse = false;
            if( v[0] == edgeconn[1] ) reverse = true;
            if( reverse )
            {
                // fill the arrays in reverse order
                int sizep = (int)poly_assoc.size();
                for( int j = 0; j < sizep; j++ )
                {
                    cells_assoc_per_edge[( gidPoly - 1 ) * max_edge * max_sub_edge + i * max_sub_edge + j] =
                        poly_assoc[sizep - 1 - j];
                }
                sizep = (int)vertexEdges.size();
                for( int j = 0; j < sizep; j++ )
                {
                    latvals[( gidPoly - 1 ) * max_edge * max_subedge1 + i * max_subedge1 + j] = latv[sizep - 1 - j];
                    lonvals[( gidPoly - 1 ) * max_edge * max_subedge1 + i * max_subedge1 + j] = lonv[sizep - 1 - j];
                }
            }
            else
            {
                // max_sub_edges
                for( int j = 0; j < (int)poly_assoc.size(); j++ )
                {
                    cells_assoc_per_edge[( gidPoly - 1 ) * max_edge * max_sub_edge + i * max_sub_edge + j] =
                        poly_assoc[j];
                }
                for( int j = 0; j < (int)vertexEdges.size(); j++ )
                {
                    latvals[( gidPoly - 1 ) * max_edge * max_subedge1 + i * max_subedge1 + j] = latv[j];
                    lonvals[( gidPoly - 1 ) * max_edge * max_subedge1 + i * max_subedge1 + j] = lonv[j];
                }
            }
        }
    }

    if( ( retval = nc_put_var_int( ncid, varid_nsub, &nb_sub_edge_per_edge[0] ) ) ) ERRN( retval );

    if( ( retval = nc_put_var_int( ncid, varid_cell_assoc, &cells_assoc_per_edge[0] ) ) ) ERRN( retval );

    if( ( retval = nc_put_var_double( ncid, varid_lat, &latvals[0] ) ) ) ERRN( retval );

    if( ( retval = nc_put_var_double( ncid, varid_lon, &lonvals[0] ) ) ) ERRN( retval );

    if( ( retval = nc_close( ncid ) ) ) ERRN( retval );
    return MB_SUCCESS;
}
#endif

}  // namespace moab
