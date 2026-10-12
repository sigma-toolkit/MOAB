#ifndef MOAB_REMAPPING_MIMETIC_EDGE_MAP_HPP
#define MOAB_REMAPPING_MIMETIC_EDGE_MAP_HPP

#include "moab/Forward.hpp"
#include "moab/MOABConfig.h"

#include <string>
#include <vector>

#ifdef MOAB_HAVE_EIGEN3
#include "moab/CartVect.hpp"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#endif

namespace moab
{

/** \brief One unique edge degree of freedom with deterministic orientation. */
struct EdgeDof
{
    EntityHandle edge;
    int global_id;
    EntityHandle low_vertex;
    EntityHandle high_vertex;
    int low_vertex_gid;
    int high_vertex_gid;
};

/** \brief A cell-local edge incidence relative to the globally oriented edge. */
struct CellEdgeIncidence
{
    EntityHandle cell;
    int local_edge;
    EntityHandle edge;
    int edge_global_id;
    int orientation;
};

/** \brief Deterministic unique-edge topology for mimetic edge fields.
 *
 * Edges are ordered by edge global ID. Each edge direction is from its lower
 * endpoint vertex global ID to its higher endpoint vertex global ID.
 */
class EdgeDofTopology
{
  public:
    /** Build topology for the explicit edges and two-dimensional cells in a meshset.
     *
     * Both tag names default to `GLOBAL_ID`. IDs must be positive and unique,
     * and every edge must have exactly two distinct endpoint vertices.
     */
    ErrorCode build( Interface* mb,
                     EntityHandle meshset,
                     const std::string& edge_id_tag_name   = "GLOBAL_ID",
                     const std::string& vertex_id_tag_name = "GLOBAL_ID" );

    /** Return unique edges ordered by global ID. */
    const std::vector< EdgeDof >& edges() const
    {
        return edges_;
    }

    /** Return cell-local incidences ordered by cell handle and local edge. */
    const std::vector< CellEdgeIncidence >& incidences() const
    {
        return incidences_;
    }

  private:
    std::vector< EdgeDof > edges_;
    std::vector< CellEdgeIncidence > incidences_;
};

#ifdef MOAB_HAVE_EIGEN3
struct EdgeIntersectionRecord;

/** Linear spherical level-2 reconstruction against globally oriented edge DOFs. */
struct SphericalP0Reconstruction
{
    EntityHandle cell;
    CartVect frame_center;
    CartVect frame_x;
    CartVect frame_y;
    Eigen::Vector2d chart_centroid;
    std::vector< Eigen::Vector2d > chart_vertices;
    std::vector< int > source_edge_gids;
    Eigen::MatrixXd coefficients;
};

/** Deterministic raw map between unique globally oriented edge DOFs. */
struct RawUniqueEdgeMap
{
    Eigen::SparseMatrix< double, Eigen::RowMajor > weights;
    std::vector< int > target_edge_gids;
    std::vector< int > source_edge_gids;
};

ErrorCode build_spherical_p0_reconstruction( Interface* mb,
                                             EntityHandle source_cell,
                                             const EdgeDofTopology& source_topology,
                                             SphericalP0Reconstruction& reconstruction );

ErrorCode reintegrate_spherical_p0_fluxes( const SphericalP0Reconstruction& reconstruction,
                                           const std::vector< double >& unique_source_fluxes,
                                           std::vector< double >& directed_cell_fluxes );

ErrorCode spherical_p0_segment_functional( Interface* mb,
                                           const SphericalP0Reconstruction& reconstruction,
                                           EntityHandle segment_start,
                                           EntityHandle segment_end,
                                           Eigen::RowVectorXd& functional );

ErrorCode assemble_raw_unique_edge_map( Interface* mb,
                                        const EdgeDofTopology& source_topology,
                                        const EdgeDofTopology& target_topology,
                                        const std::vector< EdgeIntersectionRecord >& decompositions,
                                        RawUniqueEdgeMap& map,
                                        double tolerance = 5.0e-13 );
#endif

}  // namespace moab

#endif
