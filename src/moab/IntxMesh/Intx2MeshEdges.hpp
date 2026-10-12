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

/** \brief Ordered decomposition of one target edge. */
struct EdgeIntersectionRecord
{
    EntityHandle target_edge;
    std::vector< EdgeIntersectionSegment > segments;
    double recovered_fraction;
};

class Intx2MeshEdges : public moab::Intx2MeshOnSphere
{
  public:
    Intx2MeshEdges( Interface* mbimpl, IntxAreaUtils::AreaMethod amethod = IntxAreaUtils::DEFAULT_AREA_METHOD );
    virtual ~Intx2MeshEdges() override;

    ErrorCode EdgeSplits( double areaTolerance );

    /** Return ordered target-edge decompositions from the last EdgeSplits call. */
    const std::vector< EdgeIntersectionRecord >& edge_decompositions() const
    {
        return edgeDecompositions;
    }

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
