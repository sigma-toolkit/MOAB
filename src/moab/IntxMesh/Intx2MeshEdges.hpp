/*
 * Intx2MeshEdges.hpp
 *
 *  Created on: Aug. 4, 2025
 *      Author: iulian
 */

#ifndef INTX2MESHEDGES_HPP_
#define INTX2MESHEDGES_HPP_

#include "Intx2MeshOnSphere.hpp"
#include <iomanip>

#ifdef MOAB_HAVE_NETCDF
#include <netcdf.h>
#define ERRCODE 2
#define ERRN( e )                                  \
    {                                              \
        printf( "Error: %s\n", nc_strerror( e ) ); \
        exit( ERRCODE );                           \
    }
#endif

#ifdef MOAB_HAVE_PNETCDF
#include <pnetcdf.h>
#define ERRCODE 2
#define ERR( e )                                      \
    {                                                 \
        printf( "Error: %s\n", ncmpi_strerror( e ) ); \
        exit( ERRCODE );                              \
    }
#endif

namespace moab
{

/** \brief One ordered target-edge segment recovered from the intersection mesh. */
struct EdgeIntersectionSegment
{
    EntityHandle subedge;
    EntityHandle start_vertex;
    EntityHandle end_vertex;
    /** Sorted unique positive source-parent candidates adjacent to this segment.
     *
     * A future numerical assembler will select ownership when coincident source
     * cells share the segment; this record does not make that selection.
     */
    std::vector< int > source_parent_gids;
    /** Canonical compatibility parent: the minimum source_parent_gids entry. */
    int source_parent_gid;
    int orientation;
};

/** \brief Ordered decomposition of one target edge.
 *
 * `segments` are ordered along the edge from its first connectivity vertex to its second.
 * When the source domain covers the edge only partly, consecutive segments need not share a
 * vertex: the uncovered stretches are simply absent, and `recovered_fraction` is the covered
 * length over the edge length, in [0, 1]. An edge with no covered stretch has no segments
 * and a fraction of 0.
 */
struct EdgeIntersectionRecord
{
    EntityHandle target_edge;
    std::vector< EdgeIntersectionSegment > segments;
    double recovered_fraction;
    /** True when the edge bounds at least one target cell the source covers completely; such
     * an edge must be covered completely too, so consumers may check its fraction strictly. */
    bool bounds_covered_cell;
    EdgeIntersectionRecord() : target_edge( 0 ), recovered_fraction( 0.0 ), bounds_covered_cell( true ) {}
};

class Intx2MeshEdges : public moab::Intx2MeshOnSphere
{
  public:
    Intx2MeshEdges( Interface* mbimpl, IntxAreaUtils::AreaMethod amethod = IntxAreaUtils::DEFAULT_AREA_METHOD );
    virtual ~Intx2MeshEdges() override;

    /** Decompose every target edge into the intersection mesh's sub-edges.
     *
     * Target cells whose overlap pieces add up to their full area (within `areaTolerance`)
     * are "covered". Edges of covered cells must be covered completely and are recorded as
     * contiguous chains. Every other target edge is recorded too, with only the stretches
     * that lie inside the source domain and its covered length fraction (0 when none), so a
     * source that covers the target only partly still yields one record per target edge.
     */
    ErrorCode EdgeSplits( double areaTolerance );

    /** Return ordered target-edge decompositions from the last EdgeSplits call. */
    const std::vector< EdgeIntersectionRecord >& edge_decompositions() const
    {
        return edgeDecompositions;
    }

    /** Target cells the source covers completely, from the last EdgeSplits call. */
    const Range& covered_target_cells() const
    {
        return recoveredCells;
    }

    /** Covered length fraction of every source edge by the target domain, in [0, 1], from
     * the intersection mesh of the last intersect_meshes call (same sub-edge test as
     * EdgeSplits, with SourceParent in place of TargetParent). */
    ErrorCode SourceEdgeCoverage( std::map< EntityHandle, double >& fractions );

#ifdef MOAB_HAVE_PNETCDF
#ifdef MOAB_HAVE_MPI
    ErrorCode write_edge_map_parallel( const char* fileName );
#endif
#endif

#ifdef MOAB_HAVE_NETCDF
    ErrorCode write_edge_map( const char* fileName );
#endif

  protected:
    ErrorCode recordEdgeDecomposition( EntityHandle targetEdge,
                                       std::vector< EntityHandle >& subEdges,
                                       const std::vector< EntityHandle >& verticesSubEdges,
                                       const EntityHandle* targetConnectivity,
                                       double recoveredFraction,
                                       Tag sourceParentTag );

    /** One stretch of an edge covered by an intersection sub-edge, as arc parameters
     * measured from the edge's first connectivity vertex. */
    struct CoveredStretch
    {
        EntityHandle subedge;
        EntityHandle start_vertex;
        EntityHandle end_vertex;
        double t_start, t_end;
        int orientation;
    };

    /** Collect the sub-edges of `polygons` that lie on the great-circle arc of `edge`,
     * ordered along it with duplicated stretches dropped, and the arc length. */
    ErrorCode coveredStretches( EntityHandle edge,
                                const std::vector< EntityHandle >& polygons,
                                std::vector< CoveredStretch >& stretches,
                                double& edgeLength );

    /** Record a target edge that bounds no covered cell, from its covered stretches. */
    ErrorCode recordPartialEdgeDecomposition( EntityHandle targetEdge,
                                              const std::vector< CoveredStretch >& stretches,
                                              double edgeLength,
                                              Tag sourceParentTag );

    /** Build one segment, gathering the positive source parents of the polygons adjacent to
     * the sub-edge. */
    ErrorCode makeSegment( EntityHandle subedge,
                           EntityHandle start,
                           EntityHandle end,
                           int orientation,
                           Tag sourceParentTag,
                           EdgeIntersectionSegment& segment );

  private:
    // internal map / arrays
    std::map< EntityHandle, std::vector< EntityHandle > >
        edgeVertices;  // for each recovered edge, the chain of vertices that form subedges
    std::map< EntityHandle, std::vector< int > >
        edgePolygons;  // for each recovered edge, the list of intersected polygons;
    Range recoveredCells;
    std::vector< EdgeIntersectionRecord > edgeDecompositions;
};

}  // namespace moab

#endif /* INTX2MESHEDGES_HPP_ */
