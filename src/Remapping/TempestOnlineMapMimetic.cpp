/*
 * =====================================================================================
 *
 *       Filename:  TempestOnlineMapMimetic.cpp
 *
 *    Description:  GenerateMimeticEdgeWeights / ApplyMimeticEdgeWeights -- integrates the
 *                  H(div)-conforming mimetic edge-flux map (MimeticEdgeMap.hpp) into
 *                  TempestOnlineMap, using MOAB's native Intx2MeshEdges intersection
 *                  pipeline directly (never TempestRemap's own Mesh/OverlapMesh
 *                  ComputeOverlapMesh pipeline) so that a single intersection pass
 *                  supplies both the raw-map edge decomposition and the
 *                  target-cell divergence overlap areas.
 *
 * =====================================================================================
 */

#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/IntxMesh/Intx2MeshEdges.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"
#ifdef MOAB_HAVE_MPI
#include "MBParallelConventions.h"
#endif

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <vector>

namespace
{

/** Adds up the spherical areas of the unmasked cells, and finds the most that a cell bulges
 * above the box around its corners: 1 - cos(r), with r the angle from the centre of the corners
 * to the farthest one. */
moab::ErrorCode measure_cells( moab::Interface* mb, const moab::Range& cells, double& area, double& bulge )
{
    moab::Tag maskTag = 0;
    const bool masked = mb->tag_get_handle( "GRID_IMASK", maskTag ) == moab::MB_SUCCESS;
    moab::IntxAreaUtils areas;
    for( moab::Range::const_iterator it = cells.begin(); it != cells.end(); ++it )
    {
        int mask = 1;
        if( masked && mb->tag_get_data( maskTag, &( *it ), 1, &mask ) == moab::MB_SUCCESS && mask == 0 ) continue;
        const moab::EntityHandle* corners = NULL;
        int count                         = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( *it, corners, count ), "Failed to get the corners of a cell" );
        while( count > 3 && corners[count - 1] == corners[count - 2] )
            --count;  // padded polygon
        std::vector< moab::CartVect > points( count );
        MB_CHK_SET_ERR( mb->get_coords( corners, count, points[0].array() ), "Failed to get the corners of a cell" );
        area += areas.area_spherical_polygon( points[0].array(), count, 1.0 );
        moab::CartVect centre( 0.0, 0.0, 0.0 );
        for( int i = 0; i < count; ++i )
            centre += points[i];
        centre.normalize();
        for( int i = 0; i < count; ++i )
            bulge = std::max( bulge, 1.0 - centre % points[i] );
    }
    return moab::MB_SUCCESS;
}

}  // namespace

moab::ErrorCode moab::TempestOnlineMap::GenerateMimeticEdgeWeights( double areaTolerance,
                                                                     bool closedSphereTarget,
                                                                     const std::string& srcDofTagName,
                                                                     const std::string& tgtDofTagName,
                                                                     double truncationTolerance,
                                                                     bool coastline,
                                                                     moab::MimeticEdgeBasis basis,
                                                                     bool bitForBit )
{
    if( bitForBit && ( coastline || basis == moab::MIMETIC_HARMONIC_BASIS ) )
        MB_CHK_SET_ERR( moab::MB_FAILURE, "A bit for bit mimetic map skips the conforming projection, which the "
                                          "harmonic basis and coastline mode need" );
#ifdef MOAB_HAVE_MPI
    // The no-flux edges are the source mesh's own boundary; a rank's covering mesh has
    // artificial boundaries that would be mistaken for coastline.
    if( coastline && m_pcomm && m_pcomm->size() > 1 )
        MB_CHK_SET_ERR( moab::MB_FAILURE, "Mimetic coastline mode is not supported with more than one MPI rank" );
    // An error on one rank must reach the others before their next collective call.
    const bool distributed = m_pcomm && m_pcomm->size() > 1;
    moab::ParallelErrorSync sync( m_pcomm );
#endif
    m_mimeticCoastline         = coastline;
    m_mimeticNoFluxSourceEdges = 0;
    m_mimeticIslandCells       = 0;
    m_mimeticNormalizedSourceCells   = 0;
    m_mimeticMaxSourceAreaCorrection = 0.0;
    moab::EntityHandle coveringSet = m_remapper->GetMeshSet( moab::Remapper::CoveringMesh );
    moab::EntityHandle targetSet   = m_remapper->GetMeshSet( moab::Remapper::TargetMesh );

    // A rank may hold no target cells, or none that any source cell reaches. If that is so on all
    // ranks, no target cell is covered and the call fails below.
    int numSourceCells = 0, numTargetCells = 0;
    MB_CHK_SET_ERR( m_interface->get_number_entities_by_dimension( coveringSet, 2, numSourceCells ),
                    "Failed to count mimetic source cells" );
    MB_CHK_SET_ERR( m_interface->get_number_entities_by_dimension( targetSet, 2, numTargetCells ),
                    "Failed to count mimetic target cells" );
    m_mimeticSourceTopology = moab::EdgeDofTopology();
    m_mimeticTargetTopology = moab::EdgeDofTopology();
    if( numSourceCells > 0 )
        MB_CHK_SET_ERR( m_mimeticSourceTopology.build( m_interface, coveringSet, srcDofTagName, srcDofTagName ),
                        "Failed to build mimetic source edge topology" );
    if( numTargetCells > 0 )
        MB_CHK_SET_ERR( m_mimeticTargetTopology.build( m_interface, targetSet, tgtDofTagName, tgtDofTagName ),
                        "Failed to build mimetic target edge topology" );
    const bool hasOverlap = numSourceCells > 0 && numTargetCells > 0;

    // Run MOAB's native intersection pipeline exactly once: both the edge decomposition
    // (EdgeSplits) and the overlap polygons used for the divergence operator below come
    // from this same pass. TempestRemap's own ComputeOverlapMesh/Mesh/OverlapMesh pipeline
    // is deliberately never invoked for this method.
    moab::Intx2MeshEdges worker( m_interface );
    worker.set_error_tolerance( 1.0e-12 );
    worker.set_box_error( 1.0e-4 );
    worker.set_radius_source_mesh( 1.0 );
    worker.set_radius_destination_mesh( 1.0 );
#ifdef MOAB_HAVE_MPI
    if( m_pcomm ) worker.set_parallel_comm( m_pcomm );
    MB_CHK_SET_ERR( sync.agree( moab::MB_SUCCESS ), "Another rank failed to set up the mimetic edge map" );
#endif
    MB_CHK_SET_ERR( worker.FindMaxEdges( coveringSet, targetSet ),
                    "Failed to determine max edges for mimetic intersection" );

    moab::EntityHandle overlapSet;
    MB_CHK_SET_ERR( m_interface->create_meshset( moab::MESHSET_SET, overlapSet ),
                    "Failed to create mimetic overlap meshset" );
    if( bitForBit )
    {
        // The advancing front goes from one source cell to the next inside a target cell, so it
        // misses pieces of an ocean mesh that land divides within that cell. Search for all pairs.
#ifdef MOAB_HAVE_MPI
        worker.set_parallel_comm( NULL );  // the search is local, and a rank may have nothing to intersect
#endif
        // The search first compares boxes around the corners, with a margin set by the source cells
        // only. Widen it so that a target cell that bulges out of its box keeps all its pieces.
        double coveringArea = 0.0, bulge = 1.0e-4;
        double areas[3] = { 0.0, 0.0, 0.0 };  // source, target, overlap
        const moab::EntityHandle sets[4] = { m_remapper->GetMeshSet( moab::Remapper::SourceMesh ), targetSet,
                                             coveringSet, overlapSet };
        moab::Range cells[4];
        for( int i = 0; i < 3; ++i )
            MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( sets[i], 2, cells[i] ),
                            "Failed to get the cells to intersect" );
        MB_CHK_SET_ERR( measure_cells( m_interface, cells[2], coveringArea, bulge ),
                        "Failed to measure covering cells" );
        MB_CHK_SET_ERR( measure_cells( m_interface, cells[1], areas[1], bulge ), "Failed to measure target cells" );
        worker.set_box_error( bulge );
        if( hasOverlap )
            MB_CHK_SET_ERR( worker.intersect_meshes_kdtree( coveringSet, targetSet, overlapSet ),
                            "Failed to compute mimetic overlap intersection" );

        // The search looks for source cells near the corners of a target cell. A missed piece next to
        // a gap in the source would look like a smaller source, so compare the areas: a target that
        // covers the sphere must cover all of the source.
        MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( overlapSet, 2, cells[3] ),
                        "Failed to get the overlap cells" );
#ifdef MOAB_HAVE_MPI
        if( distributed && !cells[0].empty() )  // count a ghost cell only where it is owned
            MB_CHK_SET_ERR( m_pcomm->filter_pstatus( cells[0], PSTATUS_NOT_OWNED, PSTATUS_NOT ),
                            "Failed to find this rank's own source cells" );
#endif
        MB_CHK_SET_ERR( measure_cells( m_interface, cells[0], areas[0], bulge ), "Failed to measure source cells" );
        MB_CHK_SET_ERR( measure_cells( m_interface, cells[3], areas[2], bulge ), "Failed to measure overlap cells" );
#ifdef MOAB_HAVE_MPI
        if( distributed )
        {
            MB_CHK_SET_ERR( sync.agree( moab::MB_SUCCESS ), "Another rank failed to intersect its meshes" );
            const double here[3] = { areas[0], areas[1], areas[2] };
            MPI_Allreduce( here, areas, 3, MPI_DOUBLE, MPI_SUM, m_pcomm->comm() );
        }
#endif
        const double sphere = 4.0 * std::acos( -1.0 ), slack = 1.0e-8;
        if( std::fabs( areas[1] - sphere ) < slack && std::fabs( areas[2] - areas[0] ) > slack )
            MB_CHK_SET_ERR( moab::MB_FAILURE, "Some overlap cells are missing: the overlap mesh has area "
                                                  << areas[2] << ", but the source mesh has area " << areas[0] );
    }
    else if( hasOverlap )
        MB_CHK_SET_ERR( worker.intersect_meshes( coveringSet, targetSet, overlapSet ),
                        "Failed to compute mimetic overlap intersection" );

    // EdgeSplits looks these diagnostic tags up by name (without MB_TAG_CREAT) and fails
    // if they do not already exist; mirror mbedgesplit.cpp's own precondition exactly.
    moab::Tag fractionTag, numSubTag, areaDiffTag, areaTag;
    double defVal = 0.0;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "edge_recovery_fraction", 1, moab::MB_TYPE_DOUBLE, fractionTag,
                                                 moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &defVal ),
                    "Failed to create edge_recovery_fraction tag" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "num_sub_ents", 1, moab::MB_TYPE_DOUBLE, numSubTag,
                                                 moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &defVal ),
                    "Failed to create num_sub_ents tag" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "area_diff", 1, moab::MB_TYPE_DOUBLE, areaDiffTag,
                                                 moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &defVal ),
                    "Failed to create area_diff tag" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "area", 1, moab::MB_TYPE_DOUBLE, areaTag,
                                                 moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &defVal ),
                    "Failed to create area tag" );

    if( hasOverlap )
        MB_CHK_SET_ERR( worker.EdgeSplits( areaTolerance ), "Failed to compute mimetic edge splits" );

    // Partial coverage: only target cells the source covers completely carry a meaningful
    // divergence integral, so only they are constrained below. Coastline mode instead
    // constrains every cell with a covered edge (see restrict_conforming_constraints_to_coastline).
    std::set< int > constrainedCellGids;
    if( !coastline )
    {
        const moab::Range& covered = worker.covered_target_cells();
        int numCovered             = covered.empty() ? 0 : 1;
#ifdef MOAB_HAVE_MPI
        if( distributed )
        {
            // A regional source mesh need not reach the target cells of every rank.
            MB_CHK_SET_ERR( sync.agree( moab::MB_SUCCESS ), "Another rank failed to intersect its meshes" );
            const int here = numCovered;
            MPI_Allreduce( &here, &numCovered, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );
        }
#endif
        if( !numCovered )
            MB_CHK_SET_ERR( moab::MB_FAILURE,
                            "No target cell is covered completely by the source mesh; cannot build a mimetic map" );
        std::vector< int > gids( covered.size() );
        if( !gids.empty() )
            MB_CHK_SET_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), covered, &gids[0] ),
                            "Failed to read covered target cell GLOBAL_IDs" );
        constrainedCellGids.insert( gids.begin(), gids.end() );
    }

    // Build source/target cell GLOBAL_ID -> EntityHandle maps for overlap-record attribution.
    moab::Range sourceCells, targetCells;
    MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( coveringSet, 2, sourceCells ),
                    "Failed to get mimetic source cells" );
    MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( targetSet, 2, targetCells ),
                    "Failed to get mimetic target cells" );

    moab::Tag gidTag = m_interface->globalId_tag();
    std::map< int, moab::EntityHandle > sourceCellByGid, targetCellByGid;
    {
        std::vector< int > gids( sourceCells.size() );
        if( !gids.empty() )
            MB_CHK_SET_ERR( m_interface->tag_get_data( gidTag, sourceCells, &gids[0] ),
                            "Failed to read mimetic source cell GLOBAL_IDs" );
        size_t idx = 0;
        for( moab::Range::const_iterator it = sourceCells.begin(); it != sourceCells.end(); ++it, ++idx )
            sourceCellByGid[gids[idx]] = *it;
    }
    {
        std::vector< int > gids( targetCells.size() );
        if( !gids.empty() )
            MB_CHK_SET_ERR( m_interface->tag_get_data( gidTag, targetCells, &gids[0] ),
                            "Failed to read mimetic target cell GLOBAL_IDs" );
        size_t idx = 0;
        for( moab::Range::const_iterator it = targetCells.begin(); it != targetCells.end(); ++it, ++idx )
            targetCellByGid[gids[idx]] = *it;
    }

    // Build CellOverlapRecords from the intersection mesh's SourceParent/TargetParent
    // tags, computing each overlap polygon's area in its own source cell's gnomonic chart
    // (overlap_area_in_source_chart) rather than any spherical/geodesic area convention.
    moab::Tag sourceParentTag, targetParentTag;
    if( hasOverlap )
    {
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceParent", 1, moab::MB_TYPE_INTEGER, sourceParentTag ),
                        "Failed to get mimetic overlap SourceParent tag" );
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetParent", 1, moab::MB_TYPE_INTEGER, targetParentTag ),
                        "Failed to get mimetic overlap TargetParent tag" );
    }

    moab::Range overlapCells;
    MB_CHK_SET_ERR( m_interface->get_entities_by_dimension( overlapSet, 2, overlapCells ),
                    "Failed to get mimetic overlap cells" );

    std::map< int, moab::SphericalP0Reconstruction > reconstructions;
    std::vector< moab::CellOverlapRecord > overlaps;
    overlaps.reserve( overlapCells.size() );
    for( moab::Range::const_iterator it = overlapCells.begin(); it != overlapCells.end(); ++it )
    {
        int sourceGid = 0, targetGid = 0;
        MB_CHK_SET_ERR( m_interface->tag_get_data( sourceParentTag, &( *it ), 1, &sourceGid ),
                        "Failed to read mimetic overlap SourceParent" );
        MB_CHK_SET_ERR( m_interface->tag_get_data( targetParentTag, &( *it ), 1, &targetGid ),
                        "Failed to read mimetic overlap TargetParent" );

        const std::map< int, moab::EntityHandle >::const_iterator sourceIt = sourceCellByGid.find( sourceGid );
        const std::map< int, moab::EntityHandle >::const_iterator targetIt = targetCellByGid.find( targetGid );
        if( sourceIt == sourceCellByGid.end() || targetIt == targetCellByGid.end() )
            MB_CHK_SET_ERR( moab::MB_FAILURE,
                            "Mimetic overlap polygon references an unknown source or target cell" );

        std::map< int, moab::SphericalP0Reconstruction >::iterator reconstructionIt = reconstructions.find( sourceGid );
        if( reconstructionIt == reconstructions.end() )
        {
            moab::SphericalP0Reconstruction reconstruction;
            // Only the cell's chart is used here, and it is the same for every basis.
            MB_CHK_SET_ERR( moab::build_spherical_p0_reconstruction( m_interface, sourceIt->second,
                                                                     m_mimeticSourceTopology, reconstruction ),
                            "Failed to reconstruct mimetic source cell " << sourceGid );
            reconstructionIt = reconstructions.insert( std::make_pair( sourceGid, reconstruction ) ).first;
        }

        const moab::EntityHandle* connectivity = NULL;
        int count                              = 0;
        MB_CHK_SET_ERR( m_interface->get_connectivity( *it, connectivity, count ),
                        "Failed to get mimetic overlap polygon connectivity" );
        std::vector< double > coordinates( 3 * count );
        MB_CHK_SET_ERR( m_interface->get_coords( connectivity, count, &coordinates[0] ),
                        "Failed to get mimetic overlap polygon coordinates" );
        std::vector< moab::CartVect > vertices( count );
        for( int i = 0; i < count; ++i ) vertices[i] = moab::CartVect( &coordinates[3 * i] );

        moab::CellOverlapRecord record;
        record.target_cell     = targetIt->second;
        record.source_cell_gid = sourceGid;
        MB_CHK_SET_ERR( moab::overlap_area_in_source_chart( reconstructionIt->second, vertices, record.overlap_area ),
                        "Failed to compute mimetic overlap area for source cell " << sourceGid );
        overlaps.push_back( record );
    }

    // Assemble the raw unique-edge map directly from this single intersection
    // pass's edge decomposition.
    std::vector< moab::EdgeIntersectionRecord > uncovered;
    if( !hasOverlap )
    {
        // No source cell reaches this rank's target edges: one record without segments each.
        uncovered.resize( m_mimeticTargetTopology.edges().size() );
        for( size_t i = 0; i < uncovered.size(); ++i )
        {
            uncovered[i].target_edge         = m_mimeticTargetTopology.edges()[i].edge;
            uncovered[i].bounds_covered_cell = false;
        }
    }
    // With more than one rank, a rim edge of the covering mesh may have its other cell on
    // another rank. Ask the ranks that hold the source mesh which ones are on its boundary.
    bool rimIsBoundary = true;
    std::set< int > boundaryEdges;
#ifdef MOAB_HAVE_MPI
    rimIsBoundary = !distributed;
    if( distributed && ( bitForBit || basis == moab::MIMETIC_CONFORMING_HARMONIC_BASIS ) )
    {
        MB_CHK_SET_ERR( sync.agree( moab::MB_SUCCESS ), "Another rank failed to compute its overlap areas" );
        const moab::ErrorCode rval = moab::find_source_boundary_edges(
            m_interface, m_pcomm, m_remapper->GetMeshSet( moab::Remapper::SourceMesh ), m_mimeticSourceTopology,
            boundaryEdges, srcDofTagName );
        MB_CHK_SET_ERR( rval, "Failed to find the boundary edges of the mimetic source mesh" );
    }
#endif
    moab::RawUniqueEdgeMap rawMap;
    MB_CHK_SET_ERR( moab::assemble_raw_unique_edge_map( m_interface, m_mimeticSourceTopology, m_mimeticTargetTopology,
                                                        hasOverlap ? worker.edge_decompositions() : uncovered, rawMap,
                                                        areaTolerance, basis, rimIsBoundary, bitForBit,
                                                        &boundaryEdges ),
                    "Failed to assemble mimetic raw unique-edge map" );
#ifdef MOAB_HAVE_MPI
    if( distributed && bitForBit )
    {
        MB_CHK_SET_ERR( sync.agree( moab::MB_SUCCESS ), "Another rank failed to assemble its raw mimetic edge map" );
        const moab::ErrorCode rval = moab::check_shared_target_rows( m_pcomm, m_mimeticTargetTopology, rawMap );
        MB_CHK_SET_ERR( rval, "The mimetic edge map is not the same on all ranks" );
    }
#endif

    // Incidence (A), metric (M), and divergence (D) operators.
    moab::TargetIncidenceOperator incidence;
    MB_CHK_SET_ERR( moab::assemble_target_incidence_operator( m_interface, m_mimeticTargetTopology, incidence ),
                    "Failed to assemble mimetic incidence operator" );
    Eigen::VectorXd multiplicity;
    MB_CHK_SET_ERR( moab::assemble_edge_multiplicity_metric( m_mimeticTargetTopology, multiplicity ),
                    "Failed to assemble mimetic edge multiplicity metric" );

    Eigen::SparseMatrix< double, Eigen::RowMajor > divergenceOperator;
    std::vector< int > divergenceTargetCellGids;
    MB_CHK_SET_ERR(
        moab::assemble_target_divergence_operator( m_interface, m_mimeticSourceTopology, m_mimeticTargetTopology,
                                                   overlaps, divergenceOperator, divergenceTargetCellGids, 1.0e-10,
                                                   &m_mimeticNormalizedSourceCells, &m_mimeticMaxSourceAreaCorrection ),
        "Failed to assemble mimetic target divergence operator" );

    if( coastline )
    {
        // The source rim edges are the edges with a single incident source cell.
        Eigen::VectorXd sourceMultiplicity;
        MB_CHK_SET_ERR( moab::assemble_edge_multiplicity_metric( m_mimeticSourceTopology, sourceMultiplicity ),
                        "Failed to count the cells incident to each mimetic source edge" );
        std::vector< bool > noFlux( static_cast< size_t >( sourceMultiplicity.size() ) );
        for( Eigen::Index i = 0; i < sourceMultiplicity.size(); ++i )
        {
            noFlux[static_cast< size_t >( i )] = sourceMultiplicity( i ) == 1.0;
            if( noFlux[static_cast< size_t >( i )] ) ++m_mimeticNoFluxSourceEdges;
        }
        MB_CHK_SET_ERR( moab::restrict_conforming_constraints_to_coastline(
                            noFlux, rawMap.target_edge_fractions, rawMap, incidence, divergenceOperator,
                            divergenceTargetCellGids, m_mimeticIslandCells ),
                        "Failed to restrict mimetic constraints to the coastline-bounded region" );
        if( incidence.target_cell_gids.empty() )
            MB_CHK_SET_ERR( moab::MB_FAILURE, "No target edge is covered by the source mesh; cannot build a mimetic map" );
        constrainedCellGids.insert( incidence.target_cell_gids.begin(), incidence.target_cell_gids.end() );
    }
    else
        MB_CHK_SET_ERR( moab::restrict_conforming_constraints_to_cells( constrainedCellGids, incidence,
                                                                         divergenceOperator, divergenceTargetCellGids ),
                        "Failed to restrict mimetic constraints to fully covered target cells" );

    // Covered length fractions: target edges from the raw map, source edges from the same
    // intersection mesh. Store them in map order and as a tag on the edges themselves.
    m_mimeticTargetEdgeFractions = rawMap.target_edge_fractions;
    m_mimeticConstrainedCells    = constrainedCellGids.size();
    {
        std::map< moab::EntityHandle, double > sourceFractions;
        if( hasOverlap )
            MB_CHK_SET_ERR( worker.SourceEdgeCoverage( sourceFractions ),
                            "Failed to compute mimetic source edge coverage" );
        const std::vector< moab::EdgeDof >& sourceEdges = m_mimeticSourceTopology.edges();
        m_mimeticSourceEdgeFractions.assign( sourceEdges.size(), 0.0 );
        for( size_t i = 0; i < sourceEdges.size(); ++i )
        {
            const std::map< moab::EntityHandle, double >::const_iterator it = sourceFractions.find( sourceEdges[i].edge );
            if( it != sourceFractions.end() ) m_mimeticSourceEdgeFractions[i] = it->second;
        }
        double zero = 0.0;
        moab::Tag fractionTag;
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "MIMETIC_COVERAGE_FRACTION", 1, moab::MB_TYPE_DOUBLE, fractionTag,
                                                     moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &zero ),
                        "Failed to create the mimetic coverage fraction tag" );
        for( size_t i = 0; i < sourceEdges.size(); ++i )
            MB_CHK_SET_ERR( m_interface->tag_set_data( fractionTag, &sourceEdges[i].edge, 1,
                                                       &m_mimeticSourceEdgeFractions[i] ),
                            "Failed to tag source edge coverage fraction" );
        const std::vector< moab::EdgeDof >& targetEdges = m_mimeticTargetTopology.edges();
        for( size_t i = 0; i < targetEdges.size(); ++i )
            MB_CHK_SET_ERR( m_interface->tag_set_data( fractionTag, &targetEdges[i].edge, 1,
                                                       &m_mimeticTargetEdgeFractions[i] ),
                            "Failed to tag target edge coverage fraction" );

        // Target cells carry their covered area fraction under the same tag. Without coastline
        // mode it is exactly 1 only for the constrained (completely covered) cells, so the tag
        // also identifies where conservation is guaranteed.
        moab::Tag areaTag, areaDiffTag;
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "area", areaTag ), "Failed to get the target cell area tag" );
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "area_diff", areaDiffTag ),
                        "Failed to get the target cell area difference tag" );
        const moab::Range& covered = worker.covered_target_cells();
        for( moab::Range::const_iterator it = targetCells.begin(); it != targetCells.end(); ++it )
        {
            double fraction = 1.0;
            if( covered.index( *it ) < 0 )
            {
                double area = 0.0, areaDiff = 0.0;
                MB_CHK_SET_ERR( m_interface->tag_get_data( areaTag, &( *it ), 1, &area ), "Failed to read cell area" );
                MB_CHK_SET_ERR( m_interface->tag_get_data( areaDiffTag, &( *it ), 1, &areaDiff ),
                                "Failed to read cell area difference" );
                fraction = area > 0.0 ? 1.0 - areaDiff / area : 0.0;
                fraction = std::max( 0.0, std::min( fraction, 1.0 - std::numeric_limits< double >::epsilon() ) );
            }
            MB_CHK_SET_ERR( m_interface->tag_set_data( fractionTag, &( *it ), 1, &fraction ),
                            "Failed to tag target cell coverage fraction" );
        }
    }

    // Materialize the H(div)-conforming map W_c (sparse Schur solve, optional truncation
    // with exact local re-projection; see ConformingMapOptions).
    if( bitForBit || constrainedCellGids.empty() )  // the second only on a rank with no covered cell
    {
        MB_CHK_SET_ERR( moab::materialize_raw_edge_map( rawMap, incidence, divergenceOperator, divergenceTargetCellGids,
                                                        m_mimeticEdgeMap ),
                        "Failed to use the raw mimetic edge map as the final map" );
#ifdef MOAB_HAVE_MPI
        MB_CHK_SET_ERR( sync.finish(), "Another rank failed to build its mimetic edge map" );
#endif
        m_mimeticEdgeMapGenerated = true;
        return moab::MB_SUCCESS;
    }
    moab::ConformingMapOptions options;
    options.apply_closed_sphere_projection = closedSphereTarget;
    options.relative_truncation_tolerance  = truncationTolerance;
    MB_CHK_SET_ERR( moab::materialize_hdiv_conforming_map( rawMap, incidence, multiplicity, divergenceOperator,
                                                           divergenceTargetCellGids, options, m_mimeticEdgeMap ),
                    "Failed to materialize mimetic H(div)-conforming map" );
#ifdef MOAB_HAVE_MPI
    MB_CHK_SET_ERR( sync.finish(), "Another rank failed to build its mimetic edge map" );
#endif

    m_mimeticEdgeMapGenerated = true;
    return moab::MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ApplyMimeticEdgeWeights( moab::Tag srcSolutionTag,
                                                                  moab::Tag tgtSolutionTag )
{
    if( !m_mimeticEdgeMapGenerated )
        MB_CHK_SET_ERR( moab::MB_FAILURE,
                        "Mimetic edge map has not been generated; call GenerateMimeticEdgeWeights first" );

    const std::vector< moab::EdgeDof >& sourceEdges = m_mimeticSourceTopology.edges();
    const std::vector< moab::EdgeDof >& targetEdges = m_mimeticTargetTopology.edges();

    Eigen::VectorXd colVector( static_cast< Eigen::Index >( sourceEdges.size() ) );
    for( size_t i = 0; i < sourceEdges.size(); ++i )
    {
        double value = 0.0;
        MB_CHK_SET_ERR( m_interface->tag_get_data( srcSolutionTag, &sourceEdges[i].edge, 1, &value ),
                        "Failed to read mimetic source edge flux tag" );
        colVector( static_cast< Eigen::Index >( i ) ) = value;
    }

    const Eigen::VectorXd rowVector = m_mimeticEdgeMap.matrix * colVector;

    for( size_t i = 0; i < targetEdges.size(); ++i )
    {
        const double value = rowVector( static_cast< Eigen::Index >( i ) );
        MB_CHK_SET_ERR( m_interface->tag_set_data( tgtSolutionTag, &targetEdges[i].edge, 1, &value ),
                        "Failed to write mimetic target edge flux tag" );
    }

    return moab::MB_SUCCESS;
}
