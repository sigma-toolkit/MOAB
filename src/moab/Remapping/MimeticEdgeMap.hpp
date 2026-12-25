#ifndef MOAB_REMAPPING_MIMETIC_EDGE_MAP_HPP
#define MOAB_REMAPPING_MIMETIC_EDGE_MAP_HPP

#include "moab/Forward.hpp"
#include "moab/MOABConfig.h"

#include <memory>
#include <string>
#include <set>
#include <vector>

#ifdef MOAB_HAVE_EIGEN3
#include "moab/CartVect.hpp"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#endif

#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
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

/** Per-cell basis that reconstructs a flux field from a source cell's edge fluxes.
 *
 * MIMETIC_HARMONIC_BASIS (the default) is a constant divergence term plus harmonic
 * polynomial gradients fitted in the cell's gnomonic chart with the Hodge metric.
 * MIMETIC_WACHSPRESS_BASIS is the lowest order generalized Whitney form built from
 * Wachspress coordinates (Gillette, Rand and Bajaj, arXiv 1405.6978), rotated to flux
 * form, plus a divergence free correction per edge that makes the flux along each edge
 * proportional to great circle angle. The partial flux through any piece of a shared
 * edge then depends only on that edge's DOF, identically from both cells, so the raw map
 * already satisfies the target divergence constraint to round off on cells the source
 * covers. It needs strictly convex cells in the gnomonic chart.
 * MIMETIC_CONFORMING_HARMONIC_BASIS is the harmonic basis plus a divergence free
 * correction per edge that replaces the flux trace on each shared edge by the average of
 * the two adjacent cells' harmonic traces. The trace is then the same from both cells, so
 * the raw map satisfies the target divergence constraint to round off, as above, while the
 * field stays close to the harmonic one. A cell's flux functional also involves the edges
 * of its edge neighbours, so one layer of source cells around every used cell must be in
 * the source topology. An edge on the source mesh boundary keeps the cell's own harmonic
 * trace. It needs strictly convex cells in the gnomonic chart. */
enum MimeticEdgeBasis
{
    MIMETIC_HARMONIC_BASIS            = 0,
    MIMETIC_WACHSPRESS_BASIS          = 1,
    MIMETIC_CONFORMING_HARMONIC_BASIS = 2
};

/** Linear spherical level-2 reconstruction against globally oriented edge DOFs.
 *
 * Storage is local to the cell: `coefficients` has one column per edge of this
 * cell (in the order of `source_edge_gids`), and `global_columns[k]` is the
 * index of local column `k` in the shared global source-edge column space
 * (`EdgeDofTopology::edges()` order, of size `global_column_count`). Keeping
 * only the cell's own columns makes a reconstruction O(edges per cell) instead
 * of O(all source edges); use `spherical_p0_coefficient` to read a value by
 * global column. */
struct SphericalP0Reconstruction
{
    EntityHandle cell;
    CartVect frame_center;
    CartVect frame_x;
    CartVect frame_y;
    Eigen::Vector2d chart_centroid;
    std::vector< Eigen::Vector2d > chart_vertices;
    std::vector< int > source_edge_gids;  ///< this cell's edge global IDs, local column order
    std::vector< int > global_columns;    ///< global source-edge column of each local column
    int global_column_count;              ///< size of the global source-edge column space
    Eigen::MatrixXd coefficients;         ///< (1 + harmonic modes) x (edges of this cell); the
                                          ///< Wachspress basis keeps only row 0 (divergence)
    MimeticEdgeBasis basis = MIMETIC_HARMONIC_BASIS;

    /** Conforming harmonic basis only: the harmonic reconstruction of the neighbour across
     * each local edge (null where the topology has none), and the local column of each of
     * its columns. The columns of this cell's own edges come first, in local edge order,
     * then those of the neighbours' other edges, whose `coefficients` columns are zero. */
    std::vector< std::shared_ptr< const SphericalP0Reconstruction > > neighbors;
    std::vector< std::vector< int > > neighbor_columns;

    /** Wachspress basis only: split a segment until its quadrature has converged. The basis is
     * rational on cells with more than 4 edges. A segment that crosses the whole cell, as a
     * coarse target edge does, is otherwise off by about 1e-8 of a DOF. */
    bool refine_quadrature = false;
};

/** `coefficients(row, global_column)` of a reconstruction, i.e. 0.0 when the
 * global column is not one of this cell's edges. */
double spherical_p0_coefficient( const SphericalP0Reconstruction& reconstruction, int row, int global_column );

/** Deterministic raw map between unique globally oriented edge DOFs. */
struct RawUniqueEdgeMap
{
    Eigen::SparseMatrix< double, Eigen::RowMajor > weights;
    std::vector< int > target_edge_gids;
    std::vector< int > source_edge_gids;
    /** Covered length fraction of each target edge (row), in [0, 1]: 1 when the source
     * covers the edge completely, 0 when not at all (the row is then empty). A partly
     * covered row integrates the source flux over the covered stretches only; it is not
     * divided by the fraction. */
    std::vector< double > target_edge_fractions;
};

ErrorCode build_spherical_p0_reconstruction( Interface* mb,
                                             EntityHandle source_cell,
                                             const EdgeDofTopology& source_topology,
                                             SphericalP0Reconstruction& reconstruction,
                                             MimeticEdgeBasis basis = MIMETIC_HARMONIC_BASIS );

/** Re-integrate directed per-edge cell fluxes from the GLOBAL unique-edge DOF vector.
 * `unique_source_fluxes` must have size `global_column_count`; the cell's own columns
 * are gathered through `global_columns`. The layout is fixed by this function's name,
 * never inferred from the vector size: a caller holding only this cell's columns must
 * use `reintegrate_spherical_p0_local_fluxes` (the two sizes coincide on single-cell
 * meshes, where a size-based guess would silently reorder the fluxes). */
ErrorCode reintegrate_spherical_p0_fluxes( const SphericalP0Reconstruction& reconstruction,
                                           const std::vector< double >& unique_source_fluxes,
                                           std::vector< double >& directed_cell_fluxes );

/** Re-integrate directed per-edge cell fluxes from this cell's LOCAL columns only.
 * `local_column_fluxes` must have exactly `coefficients.cols()` entries, in
 * `source_edge_gids` order (i.e. `local_column_fluxes[k]` is the flux of global column
 * `global_columns[k]`). Any other size is an error. */
ErrorCode reintegrate_spherical_p0_local_fluxes( const SphericalP0Reconstruction& reconstruction,
                                                 const std::vector< double >& local_column_fluxes,
                                                 std::vector< double >& directed_cell_fluxes );

/** Linear functional giving the directed flux through a spherical segment as a
 * row over the GLOBAL source-edge column space (size `global_column_count`;
 * nonzero only in this cell's columns). */
ErrorCode spherical_p0_segment_functional( Interface* mb,
                                           const SphericalP0Reconstruction& reconstruction,
                                           EntityHandle segment_start,
                                           EntityHandle segment_end,
                                           Eigen::RowVectorXd& functional );

/** Assemble the raw edge-to-edge transfer from EdgeSplits' decompositions.
 *
 * Every target edge needs exactly one record. A record's segments are integrated against
 * the reconstruction of the source cell owning each segment (the left side first, the
 * right side for a segment on the source domain's rim). Partial and uncovered records are
 * accepted and reported through `target_edge_fractions`; a record flagged
 * `bounds_covered_cell` must be complete within `tolerance`.
 *
 * `source_rim_is_boundary` matters only to MIMETIC_CONFORMING_HARMONIC_BASIS. True says
 * that a source edge with one incident cell is on the source mesh boundary, so the cell
 * keeps its own trace there. Pass false when the source is one rank's part of a distributed
 * mesh: such an edge may then have its other cell on another rank, and the call fails on
 * this rank if a segment uses a cell that has one.
 *
 * `id_ordered` makes every entry depend only on coordinates and GLOBAL_IDs, so that it is the
 * same in every bit on whichever rank it is computed. Two choices otherwise follow from local
 * handles and connectivity. (1) The segments of a target edge are integrated and summed from
 * its low to its high vertex GLOBAL_ID, whatever the edge's connectivity. (2) A segment that
 * lies along a source edge takes its flux from the cell with the lower GLOBAL_ID of the two
 * that share the edge. For the conforming bases, whose edge traces agree from both cells,
 * this changes entries by round-off only. For MIMETIC_HARMONIC_BASIS the two traces differ,
 * so rule 2 changes the rows of target edges that lie along source edges by more than that.
 * (3) A stretch of a target edge along the source mesh boundary is found from the boundary edges
 * themselves, not from the decomposition: a rank whose target cell is on the outer side has no
 * overlap there, but must still get the row that the rank on the inner side gets.
 * With `source_rim_is_boundary` false, it is an error if such a source edge has one cell.
 *
 * `source_boundary_edges` lists global IDs of source edges known to be on the boundary of the
 * whole source mesh, from `find_source_boundary_edges`. They are treated as boundary edges
 * where `source_rim_is_boundary` is false; any other edge with one cell stays an error. */
ErrorCode assemble_raw_unique_edge_map( Interface* mb,
                                        const EdgeDofTopology& source_topology,
                                        const EdgeDofTopology& target_topology,
                                        const std::vector< EdgeIntersectionRecord >& decompositions,
                                        RawUniqueEdgeMap& map,
                                        double tolerance            = 5.0e-13,
                                        MimeticEdgeBasis basis      = MIMETIC_HARMONIC_BASIS,
                                        bool source_rim_is_boundary = true,
                                        bool id_ordered             = false,
                                        const std::set< int >* source_boundary_edges = NULL );

/** One target-cell/source-cell geometric overlap, with area measured in the
 * source cell's own gnomonic chart (the same chart/area convention used by
 * `SphericalP0Reconstruction`, so that `coefficients.row(0) * overlap_area`
 * integrates that source cell's constant divergence exactly over the
 * overlap region). Populated by the caller from a cell-cell overlap mesh
 * (e.g. TempestRemap's existing intersection mesh); this module assembles
 * operators from these records but does not compute polygon overlaps. */
struct CellOverlapRecord
{
    EntityHandle target_cell;
    int source_cell_gid;
    double overlap_area;
};

/** Compute the area of an arbitrary spherical polygon (e.g. a target/source
 * cell overlap polygon taken directly from an external overlap mesh, such as
 * TempestRemap's), as measured in `source_reconstruction`'s own gnomonic
 * chart -- the correct way to populate `CellOverlapRecord::overlap_area`
 * for a genuine partial overlap. This is deliberately NOT the polygon's
 * spherical/geodesic surface area (e.g. TempestRemap's own
 * `Mesh::vecFaceArea`): for a source cell occupying a non-negligible
 * fraction of the sphere, the two areas differ at O(cell_size^2), which
 * would silently break this module's divergence operator's exactness
 * guarantees if conflated. Every vertex of `polygon_vertices` must satisfy
 * the same gnomonic-hemisphere precondition the module's reconstruction
 * machinery already requires (each vertex's unit direction must have a
 * strictly positive dot product with `source_reconstruction.frame_center`);
 * fails with MB_FAILURE otherwise, or if fewer than three vertices are
 * given. */
ErrorCode overlap_area_in_source_chart( const SphericalP0Reconstruction& source_reconstruction,
                                        const std::vector< CartVect >& polygon_vertices,
                                        double& area );

/** Target cell-to-edge incidence operator A. A(row, col) is the orientation
 * sign of target cell `target_cell_gids[row]`'s local edge relative to
 * unique target edge `target_topology.edges()[col]`'s global direction. */
struct TargetIncidenceOperator
{
    Eigen::SparseMatrix< double, Eigen::RowMajor > A;
    std::vector< int > target_cell_gids;
};

ErrorCode assemble_target_incidence_operator( Interface* mb,
                                              const EdgeDofTopology& target_topology,
                                              TargetIncidenceOperator& op );

/** \brief Factorize-once solver for graph-Laplacian systems `K x = r`, `K = A A^T`,
 * with exact nullspace handling.
 *
 * `A` is a cell-to-edge incidence operator (entries +-1). `K` is symmetric positive
 * semidefinite. For every connected component C of the cell graph the solver computes
 * `v = A^T 1_C` (integer entries) and classifies exactly:
 *  - all |v| == 0: closed, consistently oriented component -> singular with null vector
 *    1_C; one cell is pinned (lowest row index) and right-hand sides are deflated
 *    (component mean removed) before the solve;
 *  - some |v| == 1, none == 2: open component -> nonsingular, solved as is;
 *  - any |v| == 2: inconsistently oriented neighbouring cells -> factorize() fails.
 * The pinned/deflated solution satisfies `K x = r_deflated` on every row and differs
 * from the minimum-norm solution only by a constant per singular component, which
 * `solve(..., min_norm=true)` removes, so `x` equals the dense
 * `completeOrthogonalDecomposition` result to round-off and `A^T x` is identical in
 * either gauge. Every solve is checked against the backward-error residual bound
 * `||K x - r_d||_inf <= 1e-10 (||K||_inf ||x||_inf + ||r_d||_inf)` and fails otherwise.
 *
 * `solve` is const and reentrant (Eigen's SimplicialLDLT::_solve_impl is const), so it
 * may be called concurrently from OpenMP threads after a single `factorize`.
 * Factorization: Eigen::SimplicialLDLT with AMD ordering (measured: ~52 nonzeros per
 * factor row at 960K cells, 600 MB). Non-copyable. */
class GraphLaplacianSolver
{
  public:
    GraphLaplacianSolver();
    ErrorCode factorize( const Eigen::SparseMatrix< double, Eigen::RowMajor >& A );
    ErrorCode solve( const Eigen::VectorXd& r, Eigen::VectorXd& x, bool min_norm = true ) const;

    Eigen::Index size() const
    {
        return size_;
    }
    size_t factor_nonzeros() const
    {
        return factor_nonzeros_;
    }
    int num_components() const
    {
        return num_components_;
    }
    int num_singular_components() const
    {
        return num_singular_components_;
    }
    double factorization_seconds() const
    {
        return factorization_seconds_;
    }
    /** Component id (0-based, in order of first appearance by row) of every cell. */
    const std::vector< int >& component_of_cell() const
    {
        return component_of_cell_;
    }
    /** 1 if the component has the constant null vector, 0 otherwise. */
    const std::vector< int >& component_is_singular() const
    {
        return component_is_singular_;
    }

  private:
    GraphLaplacianSolver( const GraphLaplacianSolver& );
    GraphLaplacianSolver& operator=( const GraphLaplacianSolver& );

    Eigen::SparseMatrix< double > K_;  // unpinned, ColMajor, for the residual check
    Eigen::SimplicialLDLT< Eigen::SparseMatrix< double >, Eigen::Lower, Eigen::AMDOrdering< int > > ldlt_;
    std::vector< int > component_of_cell_;
    std::vector< int > component_is_singular_;
    std::vector< int > component_size_;
    std::vector< int > pinned_cell_;
    Eigen::Index size_;
    size_t factor_nonzeros_;
    int num_components_;
    int num_singular_components_;
    double factorization_seconds_;
    double K_inf_norm_;
    bool factorized_;
};

/** Keep only the constraint rows of the cells in `constrained_cell_gids`.
 *
 * Under partial source coverage only target cells the source covers completely carry a
 * meaningful divergence integral, so only they are constrained. Rows of `incidence.A` and
 * `divergence_operator` for every other cell are removed; columns are untouched, so edges
 * that bound no kept cell receive no correction and keep the raw transfer. Both operators
 * must list the same cells in the same order; every requested gid must be present. */
ErrorCode restrict_conforming_constraints_to_cells( const std::set< int >& constrained_cell_gids,
                                                    TargetIncidenceOperator& incidence,
                                                    Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                                    std::vector< int >& divergence_target_cell_gids );

/** Coastline constraints: the source domain's rim is a no-flux wall.
 *
 * The source columns flagged in `no_flux_source_columns` (the source rim edges) are removed
 * from `raw_map.weights` and `divergence_operator`, so the map ignores those DOFs, which are
 * zero by assumption. Target edges with a zero covered fraction are removed from
 * `incidence.A`, so they receive no correction and keep their empty rows. Every target cell
 * left with at least one covered edge is then constrained to `A_T w = D_T u`: its edges
 * carry the source divergence integrated over its covered part, partly covered cells
 * included. The other rows are dropped as in restrict_conforming_constraints_to_cells.
 * On a closed constrained component every column sums to zero, since interior source edges
 * cancel and rim columns are absent, so no compatibility repair is needed.
 * `island_cells` counts the dropped cells that still overlap the source (a source island
 * inside one target cell, whose divergence integral vanishes for no-flux data). */
ErrorCode restrict_conforming_constraints_to_coastline(
    const std::vector< bool >& no_flux_source_columns,
    const std::vector< double >& target_edge_fractions,
    RawUniqueEdgeMap& raw_map,
    TargetIncidenceOperator& incidence,
    Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
    std::vector< int >& divergence_target_cell_gids,
    size_t& island_cells );

/** Diagonal edge-multiplicity metric M: M[edge] is the number of target
 * cells incident to that unique edge (1 for a boundary edge, 2 for an
 * interior edge of a manifold 2D mesh). This matches the Mimetic-SphPoly
 * reference's H(div)-conforming-projection metric exactly (a topological
 * multiplicity count, not an edge-length weighting, despite this module's
 * own design notes using "edge-length metric" as a working title). */
ErrorCode assemble_edge_multiplicity_metric( const EdgeDofTopology& target_topology, Eigen::VectorXd& multiplicity );

/** Target-cell divergence integrals D u_s = `rhs`, assembled by summing, for
 * every (target_cell, source_cell) overlap record, that source cell's
 * constant divergence (`SphericalP0Reconstruction::coefficients` row 0,
 * scattered into the shared global source-edge column space through
 * `global_columns`) times the overlap area. `target_cell_gids[row]` gives the
 * row ordering.
 *
 * A source cell whose overlap areas sum to its chart area within the relative
 * `full_coverage_tolerance` is treated as fully covered and its overlap areas
 * are normalized by that sum, so the cell contributes exactly its orientation
 * on each of its edges and an interior source edge's column sums to zero up to
 * summation round-off. This removes the ~1e-12 relative tiling error of a real
 * intersection, which would otherwise leave a closed truncation patch
 * inconsistent. A partly covered source cell (deficit above the tolerance, which
 * includes one whose overlaps are split across ranks) keeps its chart area.
 * The default tolerance is ~20x the largest tiling error measured on 16 km
 * SOMA meshes, so a genuine uncovered fraction above 1e-10 is never absorbed.
 * If given, `normalized_source_cells` receives the number of normalized cells
 * and `max_area_correction` the largest relative correction applied
 * (|sum - area| / area), so the absorbed amount is always reportable. */
ErrorCode assemble_target_divergence_operator( Interface* mb,
                                               const EdgeDofTopology& source_topology,
                                               const EdgeDofTopology& target_topology,
                                               const std::vector< CellOverlapRecord >& overlaps,
                                               Eigen::SparseMatrix< double, Eigen::RowMajor >& D,
                                               std::vector< int >& target_cell_gids,
                                               double full_coverage_tolerance  = 1.0e-10,
                                               size_t* normalized_source_cells = NULL,
                                               double* max_area_correction     = NULL );

/** Enforce the closed-sphere compatibility constraint sum(rhs) == 0, matching
 * the reference prototype's spherical mean-centering step. If
 * `apply_projection` is true, `rhs` is mean-centered in place unconditionally.
 * If false, `rhs` is left unmodified and the pre-projection residual
 * (sum(rhs)) is reported via `residual`, failing with MB_FAILURE if
 * `std::abs(residual) > tolerance`. */
ErrorCode enforce_closed_sphere_compatibility( Eigen::VectorXd& rhs,
                                               double tolerance,
                                               bool apply_projection,
                                               double& residual );

/** Project `rhs` onto the range of `K = A A^T`, component by component.
 *
 * Only a *singular* (closed) component constrains `rhs`: there `K` has the
 * constant null vector, so `K x = r` is solvable if and only if the component's
 * entries sum to zero, and subtracting the component mean is exactly the
 * orthogonal projection onto the range. An *open* component (one with at least
 * one boundary edge, so `A^T 1_C != 0`) has a nonsingular block that admits any
 * right-hand side; centering it would inject a uniform fictitious source, so it
 * is left untouched. `schur` must already be factorized, and its cell count must
 * match `rhs.size()`.
 *
 * `singular_residual` reports `max_C |sum_C(rhs)|` over the singular components
 * *before* centering, i.e. the genuine inconsistency (0 for a well-posed mesh,
 * nonzero only when a closed component's divergence data is itself inconsistent,
 * as under intersection undercoverage). `max_centering_offset` reports the
 * largest per-cell constant actually subtracted, and is 0 when
 * `apply_projection` is false or no component is singular. */
ErrorCode project_singular_component_compatibility( Eigen::VectorXd& rhs,
                                                    const GraphLaplacianSolver& schur,
                                                    bool apply_projection,
                                                    double& singular_residual,
                                                    double& max_centering_offset );

/** Result of the factorized H(div)-conforming projection: the minimal, metric
 * (`M`)-weighted correction of a raw unique-edge flux vector that satisfies
 * the target-cell divergence constraint `A * unique_edge_fluxes ==
 * divergence_rhs` exactly. */
struct ConformingProjectionResult
{
    Eigen::VectorXd unique_edge_fluxes;
    Eigen::VectorXd lambda;
    double max_divergence_residual;
};

/** Solve the factorized H(div)-conforming projection KKT system
 * `[M A^T; A 0] [u_h; -lambda] = [raw_unique_fluxes; divergence_rhs]` via its
 * Schur complement `(A M^-1 A^T) lambda = A M^-1 raw_unique_fluxes -
 * divergence_rhs`, then `u_h = M^-1 (raw_unique_fluxes - A^T lambda)`.
 *
 * The Schur solve uses `GraphLaplacianSolver` (sparse LDLT after per-component
 * nullspace deflation and pinning) and returns `lambda` in the minimum-norm
 * gauge, so the result equals Mimetic-SphPoly's
 * `completeOrthogonalDecomposition`-based `project_target_fluxes_to_hdiv_conforming`
 * to round-off, including for the 1-D constant-mode nullspace induced by a
 * closed-sphere divergence-compatible `divergence_rhs`.
 *
 * All inputs must already be fully and locally assembled for every target
 * edge/cell referenced by `incidence`: in particular, for a distributed run
 * `raw_unique_fluxes` must include a value for every edge incident to
 * `incidence`'s target cells, even an edge whose row was routed away to a
 * different rank by `route_and_deduplicate_edge_map` -- assembling that
 * full local input from a partially-deduplicated distributed map is not yet
 * implemented and is tracked as a known limitation, not handled here. */
ErrorCode solve_hdiv_conforming_projection( const TargetIncidenceOperator& incidence,
                                            const Eigen::VectorXd& edge_multiplicity,
                                            const Eigen::VectorXd& raw_unique_fluxes,
                                            const Eigen::VectorXd& divergence_rhs,
                                            ConformingProjectionResult& result );

/** Default relative truncation tolerance for the production entry points
 * (TempestOnlineMap::GenerateMimeticEdgeWeights, mbtempest). The library core
 * `materialize_hdiv_conforming_map`'s legacy signature stays lossless (0). The
 * value is fixed by the measured sweep in the convergence test
 * (test_mimetic_truncation_sweep): the largest tolerance whose edge-flux error
 * stays within 1% of the lossless map at every tested resolution. */
const double MIMETIC_DEFAULT_TRUNCATION_TOLERANCE = 1.0e-5;

/** Options for `materialize_hdiv_conforming_map`. */
struct ConformingMapOptions
{
    /** Project every column's divergence right-hand side onto the range of
     * `A A^T` before solving, via `project_singular_component_compatibility`.
     * This mean-centers the *closed* (singular) components only and leaves open
     * components alone, so it is safe for meshes with a boundary; a self-map on
     * an open mesh stays exactly the identity. Set false to skip the projection
     * entirely, which then requires the divergence data to be consistent on
     * every closed component. */
    bool apply_closed_sphere_projection;
    /** Relative tolerance for the per-patch feasibility check of the truncation
     * re-projection: a closed (singular) patch component whose divergence sum
     * exceeds this times the column's stored sum |b| is rejected; a smaller leftover is
     * round-off and is mean-centered over the component and reported in
     * `max_compatibility_residual`. */
    double closed_sphere_tolerance;
    /** Relative per-column truncation `tau` in [0, 1): entries with
     * |w| < tau * max|w| are dropped, then the kept entries are re-projected
     * onto the exact divergence constraint (see the options overload). 0 =
     * lossless (every exact-nonzero entry kept, no re-projection). */
    double relative_truncation_tolerance;
    ConformingMapOptions()
        : apply_closed_sphere_projection( true ), closed_sphere_tolerance( 1.0e-10 ),
          relative_truncation_tolerance( 0.0 )
    {
    }
};

/** Diagnostics filled by `materialize_hdiv_conforming_map`. Relative norms are
 * L2 and relative to the untruncated corrected column `w`. */
struct ConformingMapDiagnostics
{
    double relative_truncation_tolerance;
    size_t max_entries_per_column;
    size_t min_entries_per_column;
    double mean_entries_per_column;
    double max_truncation_drop;          ///< max over columns of ||w - w~|| / ||w||
    double max_reprojection_correction;  ///< max over columns of ||w' - w~|| / ||w||
    /** max over columns of ||w - g|| / ||g||: how far the conforming projection moved the
     * raw column g (before truncation). Round-off for a raw map that already satisfies the
     * divergence constraint. */
    double max_projection_correction;
    double max_conservation_residual;    ///< max over columns and cells of |(A w')_c - b_c|
    /** max over columns of |sum_c b_c| BEFORE any mean-centering: the closed-sphere
     * compatibility residual. On a fully covered closed target mesh this is round-off;
     * a large value means the overlap mesh does not cover every source cell (the
     * divergence of that source edge is then only partially accounted for, and
     * mean-centering spreads the deficit over every target cell). */
    double max_compatibility_residual;
    size_t schur_factor_nonzeros;
    int schur_components;
    int schur_singular_components;
    double factorization_seconds;
    double correction_seconds;
    ConformingMapDiagnostics()
        : relative_truncation_tolerance( 0.0 ), max_entries_per_column( 0 ), min_entries_per_column( 0 ),
          mean_entries_per_column( 0.0 ), max_truncation_drop( 0.0 ), max_reprojection_correction( 0.0 ),
          max_projection_correction( 0.0 ), max_conservation_residual( 0.0 ), max_compatibility_residual( 0.0 ),
          schur_factor_nonzeros( 0 ), schur_components( 0 ),
          schur_singular_components( 0 ), factorization_seconds( 0.0 ), correction_seconds( 0.0 )
    {
    }
};

/** Result of materializing the full H(div)-conforming map `W_c` by solving
 * `solve_hdiv_conforming_projection` once per unit source-edge column.
 * Diagnostic fields describe how much denser the conforming map became
 * relative to the raw map and how much it cost to build. Coefficient dropping
 * is controlled by `ConformingMapOptions::relative_truncation_tolerance`
 * (0 = lossless: `matrix` only omits exact-zero entries). */
struct MaterializedConformingMap
{
    Eigen::SparseMatrix< double, Eigen::RowMajor > matrix;
    std::vector< int > target_edge_gids;
    std::vector< int > source_edge_gids;
    size_t raw_nonzeros;
    size_t corrected_nonzeros;
    double fill_ratio;
    double estimated_bytes;
    double assembly_seconds;
    ConformingMapDiagnostics diagnostics;
};

/** Use the raw map itself as the final map, with no projection and no truncation. Only for a
 * raw map that already satisfies `A W = D` to round-off, as the raw maps of the conforming
 * bases do. Nothing here corrects a violation, so the largest entry of `A W - D` is checked
 * and the call fails if it exceeds `residual_tolerance`. It is reported in
 * `max_conservation_residual`. The other arguments are as in `materialize_hdiv_conforming_map`. */
ErrorCode materialize_raw_edge_map( const RawUniqueEdgeMap& raw_map,
                                    const TargetIncidenceOperator& incidence,
                                    const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                    const std::vector< int >& divergence_target_cell_gids,
                                    MaterializedConformingMap& materialized,
                                    double residual_tolerance = 1.0e-10 );

/** Materialize `W_c` by solving `solve_hdiv_conforming_projection` once for
 * every unit column of `raw_map`, deterministically in column order.
 * `raw_map` and `divergence_operator` must share the same source-edge column
 * space (`raw_map.weights.cols() == divergence_operator.cols()`); `incidence`
 * and `divergence_operator` must agree on both row count and the target-cell
 * row ordering (`divergence_target_cell_gids == incidence.target_cell_gids`,
 * checked exactly, not just by size). When `apply_closed_sphere_projection`
 * is true, each column's divergence right-hand side is first projected onto
 * the range of `A A^T` via `project_singular_component_compatibility`, which
 * mean-centers the closed (singular) components only and leaves open ones
 * untouched (itself linear, so the composite `raw_map -> W_c` map remains
 * linear in the source vector). */
ErrorCode materialize_hdiv_conforming_map( const RawUniqueEdgeMap& raw_map,
                                           const TargetIncidenceOperator& incidence,
                                           const Eigen::VectorXd& edge_multiplicity,
                                           const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                           const std::vector< int >& divergence_target_cell_gids,
                                           bool apply_closed_sphere_projection,
                                           double closed_sphere_tolerance,
                                           MaterializedConformingMap& materialized );

/** Options overload of `materialize_hdiv_conforming_map` (the signature above is
 * a lossless wrapper of this one). Everything stays sparse: the Schur
 * complement `A A^T` is factorized once by `GraphLaplacianSolver`, and each
 * source-edge column `j` is corrected as `w = g_j - A^T lambda` with
 * `A A^T lambda = A g_j - b_j`. With `relative_truncation_tolerance = tau > 0`,
 * entries with `|w| < tau * max|w|` are dropped -- except that every edge of
 * every target cell with a stored divergence entry is always kept -- and the
 * kept entries are re-projected onto the exact per-cell divergence constraint
 * (a minimal-change correction solved on the kept patch with the same
 * nullspace-aware solver), so `A w' = b_j` holds to round-off on every cell.
 * The column loop is OpenMP-parallel and bit-for-bit independent of the thread
 * count. Fails if a lossless map would exceed the 32-bit index limit, if a
 * truncated patch cannot conserve (its divergence sum is not zero within
 * `closed_sphere_tolerance` relative to the column's sum |b|), or if any solve fails its
 * residual guard. */
ErrorCode materialize_hdiv_conforming_map( const RawUniqueEdgeMap& raw_map,
                                           const TargetIncidenceOperator& incidence,
                                           const Eigen::VectorXd& edge_multiplicity,
                                           const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                           const std::vector< int >& divergence_target_cell_gids,
                                           const ConformingMapOptions& options,
                                           MaterializedConformingMap& materialized );

#ifdef MOAB_HAVE_MPI
/** \brief Validate that every target edge shared with another rank carries the
 * same edge-ID-tag value on every sharing proc.
 *
 * Assumes the target mesh's edge entities were already parallel-resolved (e.g.
 * via the standard parallel read path, or an explicit
 * ParallelComm::resolve_shared_ents call) before this topology was built --
 * this function only checks agreement, it does not assign or reconcile IDs.
 * Fails with MB_FAILURE on the first mismatch found.
 */
ErrorCode validate_shared_edge_global_ids( Interface* mb, ParallelComm* pcomm, const EdgeDofTopology& topology );

/** \brief Resolve a locally-assembled raw unique-edge map to a globally
 * non-overlapping, deduplicated map.
 *
 * `ConstructCoveringSet`'s geometric (bounding-box) migration guarantees every
 * rank's covering source set contains every source cell overlapping any of its
 * own target cells, so a target edge shared with a neighboring rank is computed
 * redundantly and identically by both of its owning ranks. This function keeps
 * each shared/boundary target edge's row on exactly one rank -- its
 * MOAB-resolved owner (see ParallelComm::get_owner) -- after cross-validating
 * that the non-owning rank's independently computed row agrees with the
 * owner's within `tolerance`. Rows for edges not owned by this rank are routed
 * to their owner via the crystal router and then dropped from `map`; rows for
 * edges owned by this rank are left in place (after validating any matching
 * rows routed in from other ranks). Fails with MB_FAILURE if an owned row
 * disagrees with a routed-in duplicate beyond `tolerance`.
 */
ErrorCode route_and_deduplicate_edge_map( Interface* mb,
                                          ParallelComm* pcomm,
                                          const EdgeDofTopology& target_topology,
                                          RawUniqueEdgeMap& map,
                                          double tolerance = 5.0e-13 );

/** \brief Makes an error on one rank an error on every rank, so that none waits in a collective.
 *
 * Call `agree` right before every other collective operation, and `finish` before a successful
 * return. If a rank returns early, the destructor joins the other ranks' next `agree`, which
 * then fails there. Does nothing on one rank or without a ParallelComm. */
class ParallelErrorSync
{
  public:
    explicit ParallelErrorSync( ParallelComm* pcomm );
    ~ParallelErrorSync();
    /** MB_SUCCESS only if `local` is MB_SUCCESS on every rank. */
    ErrorCode agree( ErrorCode local );
    ErrorCode finish();

  private:
    ParallelErrorSync( const ParallelErrorSync& );
    ParallelErrorSync& operator=( const ParallelErrorSync& );
    // Used in MimeticEdgeMap.cpp, which cppcheck does not see from this header.
    // cppcheck-suppress-begin unusedStructMember
    MPI_Comm comm_;
    bool open_, failed_;
    // cppcheck-suppress-end unusedStructMember
};

/** Find which edges of this rank's covering mesh are on the boundary of the whole source mesh.
 *
 * An edge with one cell in the covering mesh is either on that boundary (a coastline, or the
 * rim of a regional mesh) or has its other cell on a rank that did not send it. `source_set` is
 * this rank's part of the source mesh as it was read, before any cell was sent. The cells on
 * each edge are counted over all ranks, by cell global ID, so ghost cells do no harm.
 * `boundary_edge_gids` receives the edges with one cell in all. Collective. */
ErrorCode find_source_boundary_edges( Interface* mb,
                                      ParallelComm* pcomm,
                                      EntityHandle source_set,
                                      const EdgeDofTopology& covering_topology,
                                      std::set< int >& boundary_edge_gids,
                                      const std::string& edge_id_tag_name = "GLOBAL_ID" );

/** Check that all copies of a target edge's row are the same in every bit: the same source
 * edges, weights and covered fraction. Fails on every rank if any two differ. Looks at the
 * edges with one target cell on this rank, which are those that ranks share. Collective. */
ErrorCode check_shared_target_rows( ParallelComm* pcomm,
                                    const EdgeDofTopology& target_topology,
                                    const RawUniqueEdgeMap& map );
#endif
#endif

}  // namespace moab

#endif
