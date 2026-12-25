#include "moab/Core.hpp"
#include "moab/CartVect.hpp"
#include "moab/IntxMesh/Intx2MeshEdges.hpp"
#include "moab/Remapping/MimeticEdgeMap.hpp"
#include "TestUtil.hpp"
#include "moab/Remapping/MimeticConvergenceFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <set>
#include <vector>

#ifdef MOAB_HAVE_EIGEN3
#include <Eigen/Dense>
#endif
#ifdef MOAB_HAVE_OPENMP
#include <omp.h>
#endif

using namespace moab;

namespace
{

struct TwoTriangleMesh
{
    EntityHandle set;
    EntityHandle vertices[4];
    EntityHandle cells[2];
    Range edges;
};

ErrorCode make_two_triangle_mesh( Interface* mb, TwoTriangleMesh& mesh )
{
    const double coords[12] = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0 };
    MB_CHK_SET_ERR( mb->create_meshset( MESHSET_SET, mesh.set ), "Failed to create test meshset" );
    for( int i = 0; i < 4; ++i )
        MB_CHK_SET_ERR( mb->create_vertex( coords + 3 * i, mesh.vertices[i] ), "Failed to create test vertex" );

    EntityHandle first[3]  = { mesh.vertices[0], mesh.vertices[1], mesh.vertices[2] };
    EntityHandle second[3] = { mesh.vertices[2], mesh.vertices[1], mesh.vertices[3] };
    MB_CHK_SET_ERR( mb->create_element( MBTRI, first, 3, mesh.cells[0] ), "Failed to create first test cell" );
    MB_CHK_SET_ERR( mb->create_element( MBTRI, second, 3, mesh.cells[1] ), "Failed to create second test cell" );
    MB_CHK_SET_ERR( mb->get_adjacencies( mesh.cells, 2, 1, true, mesh.edges, Interface::UNION ),
                    "Failed to create explicit test edges" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.vertices, 4 ), "Failed to add test vertices" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.edges ), "Failed to add test edges" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.cells, 2 ), "Failed to add test cells" );
    return MB_SUCCESS;
}

ErrorCode assign_ids( Interface* mb, const TwoTriangleMesh& mesh )
{
    Tag gid                 = mb->globalId_tag();
    const int vertex_ids[4] = { 10, 40, 20, 30 };
    MB_CHK_SET_ERR( mb->tag_set_data( gid, mesh.vertices, 4, vertex_ids ), "Failed to set vertex IDs" );

    int edge_id = 105;
    for( Range::const_iterator it = mesh.edges.begin(); it != mesh.edges.end(); ++it, --edge_id )
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &( *it ), 1, &edge_id ), "Failed to set edge ID" );
    return MB_SUCCESS;
}

ErrorCode assign_sequential_ids( Interface* mb, const Range& vertices, const Range& edges )
{
    Tag gid = mb->globalId_tag();
    int id  = 1;
    for( Range::const_iterator it = vertices.begin(); it != vertices.end(); ++it, ++id )
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &( *it ), 1, &id ), "Failed to set test vertex ID" );
    id = 101;
    for( Range::const_iterator it = edges.begin(); it != edges.end(); ++it, ++id )
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &( *it ), 1, &id ), "Failed to set test edge ID" );
    return MB_SUCCESS;
}

const EdgeDof* find_edge( const EdgeDofTopology& topology, int low_gid, int high_gid )
{
    const std::vector< EdgeDof >& edges = topology.edges();
    for( std::vector< EdgeDof >::const_iterator it = edges.begin(); it != edges.end(); ++it )
        if( it->low_vertex_gid == low_gid && it->high_vertex_gid == high_gid ) return &( *it );
    return NULL;
}

int edge_column_index( const EdgeDofTopology& topology, int edge_global_id )
{
    const std::vector< EdgeDof >& edges = topology.edges();
    for( size_t i = 0; i < edges.size(); ++i )
        if( edges[i].global_id == edge_global_id ) return static_cast< int >( i );
    return -1;
}

CartVect sphere_point( double x, double y )
{
    CartVect point( 1.0, -y, x );
    point.normalize();
    return point;
}

// Point at parameter t in [0,1] along the great-circle arc from a to b.
CartVect arc_point( const CartVect& a, const CartVect& b, double t )
{
    const double theta = angle_robust( a, b );
    CartVect p         = a * ( std::sin( ( 1.0 - t ) * theta ) / std::sin( theta ) ) +
                 b * ( std::sin( t * theta ) / std::sin( theta ) );
    p.normalize();
    return p;
}

#ifdef MOAB_HAVE_EIGEN3
struct SphericalQuad
{
    EntityHandle set;
    EntityHandle cell;
    EntityHandle vertices[4];
    Range edges;
};

ErrorCode make_spherical_quad( Interface* mb,
                               const double xy[8],
                               int cell_gid,
                               int first_vertex_gid,
                               int first_edge_gid,
                               SphericalQuad& mesh )
{
    MB_CHK_SET_ERR( mb->create_meshset( MESHSET_SET, mesh.set ), "Failed to create spherical test meshset" );
    for( int i = 0; i < 4; ++i )
    {
        const CartVect point = sphere_point( xy[2 * i], xy[2 * i + 1] );
        MB_CHK_SET_ERR( mb->create_vertex( point.array(), mesh.vertices[i] ), "Failed to create spherical vertex" );
    }
    MB_CHK_SET_ERR( mb->create_element( MBQUAD, mesh.vertices, 4, mesh.cell ), "Failed to create spherical quad" );
    MB_CHK_SET_ERR( mb->get_adjacencies( &mesh.cell, 1, 1, true, mesh.edges, Interface::UNION ),
                    "Failed to create spherical edges" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.vertices, 4 ), "Failed to add spherical vertices" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.edges ), "Failed to add spherical edges" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, &mesh.cell, 1 ), "Failed to add spherical cell" );

    Tag gid = mb->globalId_tag();
    int vertex_gids[4];
    for( int i = 0; i < 4; ++i ) vertex_gids[i] = first_vertex_gid + i;
    MB_CHK_SET_ERR( mb->tag_set_data( gid, mesh.vertices, 4, vertex_gids ), "Failed to set spherical vertex IDs" );
    MB_CHK_SET_ERR( mb->tag_set_data( gid, &mesh.cell, 1, &cell_gid ), "Failed to set spherical cell ID" );
    int edge_gid = first_edge_gid;
    for( Range::const_iterator it = mesh.edges.begin(); it != mesh.edges.end(); ++it, ++edge_gid )
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &( *it ), 1, &edge_gid ), "Failed to set spherical edge ID" );
    return MB_SUCCESS;
}

void local_edge_fluxes( const double xy[8], bool harmonic, std::vector< double >& fluxes )
{
    fluxes.resize( 4 );
    for( int i = 0; i < 4; ++i )
    {
        const int j = ( i + 1 ) % 4;
        const double ax = xy[2 * i], ay = xy[2 * i + 1];
        const double bx = xy[2 * j], by = xy[2 * j + 1];
        if( harmonic )
        {
            const double potential_a = ax * ax - ay * ay + 0.35 * ( 2.0 * ax * ay );
            const double potential_b = bx * bx - by * by + 0.35 * ( 2.0 * bx * by );
            fluxes[i]                 = -( potential_b - potential_a );
        }
        else
        {
            const double ux = 0.7, uy = -0.25;
            fluxes[i] = ux * ( by - ay ) - uy * ( bx - ax );
        }
    }
}

std::vector< double > unique_fluxes( const EdgeDofTopology& topology,
                                     EntityHandle cell,
                                     const std::vector< double >& directed )
{
    std::vector< double > values( topology.edges().size(), 0.0 );
    const std::vector< CellEdgeIncidence >& incidences = topology.incidences();
    for( std::vector< CellEdgeIncidence >::const_iterator it = incidences.begin(); it != incidences.end(); ++it )
    {
        if( it->cell != cell ) continue;
        size_t column = 0;
        while( topology.edges()[column].global_id != it->edge_global_id ) ++column;
        values[column] = it->orientation * directed[it->local_edge];
    }
    return values;
}

struct TwoQuadMesh
{
    EntityHandle set;
    EntityHandle vertices[6];
    EntityHandle cells[2];
    Range edges;
};

/** Two quads sharing one edge (vertices 1 and 2), used to test incidence
 * orientation and edge multiplicity against a hand-verified shared edge. `xy` holds the
 * six vertices' gnomonic coordinates. */
ErrorCode make_two_quad_mesh_at( Interface* mb, const double xy[12], TwoQuadMesh& mesh )
{
    MB_CHK_SET_ERR( mb->create_meshset( MESHSET_SET, mesh.set ), "Failed to create two-quad test meshset" );
    for( int i = 0; i < 6; ++i )
    {
        const CartVect point = sphere_point( xy[2 * i], xy[2 * i + 1] );
        MB_CHK_SET_ERR( mb->create_vertex( point.array(), mesh.vertices[i] ), "Failed to create two-quad vertex" );
    }
    EntityHandle quad_a[4] = { mesh.vertices[0], mesh.vertices[1], mesh.vertices[2], mesh.vertices[3] };
    EntityHandle quad_b[4] = { mesh.vertices[1], mesh.vertices[4], mesh.vertices[5], mesh.vertices[2] };
    MB_CHK_SET_ERR( mb->create_element( MBQUAD, quad_a, 4, mesh.cells[0] ), "Failed to create quad A" );
    MB_CHK_SET_ERR( mb->create_element( MBQUAD, quad_b, 4, mesh.cells[1] ), "Failed to create quad B" );
    MB_CHK_SET_ERR( mb->get_adjacencies( mesh.cells, 2, 1, true, mesh.edges, Interface::UNION ),
                    "Failed to create two-quad edges" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.vertices, 6 ), "Failed to add two-quad vertices" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.edges ), "Failed to add two-quad edges" );
    MB_CHK_SET_ERR( mb->add_entities( mesh.set, mesh.cells, 2 ), "Failed to add two-quad cells" );

    Tag gid            = mb->globalId_tag();
    int vertex_gids[6] = { 301, 302, 303, 304, 305, 306 };
    MB_CHK_SET_ERR( mb->tag_set_data( gid, mesh.vertices, 6, vertex_gids ), "Failed to set two-quad vertex IDs" );
    int cell_gids[2] = { 71, 72 };
    MB_CHK_SET_ERR( mb->tag_set_data( gid, mesh.cells, 2, cell_gids ), "Failed to set two-quad cell IDs" );
    int edge_gid = 401;
    for( Range::const_iterator it = mesh.edges.begin(); it != mesh.edges.end(); ++it, ++edge_gid )
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &( *it ), 1, &edge_gid ), "Failed to set two-quad edge ID" );
    return MB_SUCCESS;
}

ErrorCode make_two_quad_mesh( Interface* mb, TwoQuadMesh& mesh )
{
    const double xy[12] = { -0.4, -0.3, 0.0, -0.3, 0.0, 0.3, -0.4, 0.3, 0.4, -0.3, 0.4, 0.3 };
    return make_two_quad_mesh_at( mb, xy, mesh );
}

double chart_polygon_area( const std::vector< Eigen::Vector2d >& chart_vertices )
{
    double area = 0.0;
    for( size_t i = 0; i < chart_vertices.size(); ++i )
    {
        const Eigen::Vector2d& p = chart_vertices[i];
        const Eigen::Vector2d& q = chart_vertices[( i + 1 ) % chart_vertices.size()];
        area += p.x() * q.y() - q.x() * p.y();
    }
    return 0.5 * std::abs( area );
}

void test_spherical_p0_reintegrates_constant_and_harmonic_patches()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad source;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, source ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, source.set ) );

    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, topology, reconstruction ) );
    for( int patch = 0; patch < 2; ++patch )
    {
        std::vector< double > directed;
        local_edge_fluxes( xy, patch == 1, directed );
        const std::vector< double > values = unique_fluxes( topology, source.cell, directed );
        std::vector< double > recovered;
        CHECK_ERR( reintegrate_spherical_p0_fluxes( reconstruction, values, recovered ) );
        CHECK_EQUAL( directed.size(), recovered.size() );
        for( size_t i = 0; i < directed.size(); ++i ) CHECK_REAL_EQUAL( directed[i], recovered[i], 5.0e-13 );
    }
}

// The reintegration input is the global unique-edge vector only. Cell B of the two-quad
// mesh has global columns that are not {0,1,2,3} in local order, so a local-sized vector
// would be silently misread if the layout were inferred from the size; it must be rejected.
void test_spherical_p0_reintegration_requires_global_flux_vector()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[1], topology, reconstruction ) );
    CHECK_EQUAL( 7, reconstruction.global_column_count );
    CHECK_EQUAL( 4, static_cast< int >( reconstruction.global_columns.size() ) );

    const double xy_b[8] = { 0.0, -0.3, 0.4, -0.3, 0.4, 0.3, 0.0, 0.3 };
    std::vector< double > directed;
    local_edge_fluxes( xy_b, false, directed );
    const std::vector< double > global_values = unique_fluxes( topology, mesh.cells[1], directed );
    CHECK_EQUAL( 7, static_cast< int >( global_values.size() ) );
    std::vector< double > recovered;
    CHECK_ERR( reintegrate_spherical_p0_fluxes( reconstruction, global_values, recovered ) );
    CHECK_EQUAL( directed.size(), recovered.size() );
    for( size_t i = 0; i < directed.size(); ++i ) CHECK_REAL_EQUAL( directed[i], recovered[i], 5.0e-13 );

    // The local layout has its own entry point; the global one rejects it and vice versa.
    std::vector< double > local_values( 4 );
    for( size_t k = 0; k < 4; ++k ) local_values[k] = global_values[reconstruction.global_columns[k]];
    CHECK_EQUAL( MB_FAILURE, reintegrate_spherical_p0_fluxes( reconstruction, local_values, recovered ) );
    CHECK_EQUAL( MB_FAILURE, reintegrate_spherical_p0_local_fluxes( reconstruction, global_values, recovered ) );
    std::vector< double > recovered_local;
    CHECK_ERR( reintegrate_spherical_p0_local_fluxes( reconstruction, local_values, recovered_local ) );
    CHECK_EQUAL( directed.size(), recovered_local.size() );
    for( size_t i = 0; i < directed.size(); ++i ) CHECK_REAL_EQUAL( directed[i], recovered_local[i], 5.0e-13 );
}

/** Validates moab_test::geodesic_edge_flux (a chart-independent, textbook RT0/H(div)
 * edge-DOF evaluator built for the convergence tests) against this module's own
 * gnomonic-chart reconstruction machinery: feeding genuinely spherical, geodesic-integral
 * fluxes through build_spherical_p0_reconstruction + reintegrate_spherical_p0_fluxes must
 * recover the same fluxes, exactly as the existing hand-rolled chart-local fixture above
 * does for test_spherical_p0_reintegrates_constant_and_harmonic_patches. If this fails
 * outright (not just at a loose quadrature tolerance), the chart-local reconstruction basis
 * does not simply consume physical geodesic line integrals, and a chart-pushforward
 * (Piola-style) correction would be needed before geodesic_edge_flux can be trusted as
 * ground truth for a convergence study. */
void test_geodesic_edge_flux_matches_reintegration()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad source;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, source ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, source.set ) );

    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, topology, reconstruction ) );

    double coordinates[12];
    CHECK_ERR( core.get_coords( source.vertices, 4, coordinates ) );
    CartVect corners[4];
    for( int i = 0; i < 4; ++i ) corners[i] = CartVect( coordinates + 3 * i );

    std::vector< std::function< CartVect( const CartVect& ) > > fields;
    fields.push_back( moab_test::rigid_rotation_field( CartVect( 0.3, -0.2, 0.5 ) ) );
    fields.push_back( moab_test::harmonic_gradient_field );

    for( size_t f = 0; f < fields.size(); ++f )
    {
        std::vector< double > directed( 4 );
        for( int i = 0; i < 4; ++i )
            directed[i] = moab_test::geodesic_edge_flux( corners[i], corners[( i + 1 ) % 4], fields[f] );

        const std::vector< double > values = unique_fluxes( topology, source.cell, directed );
        std::vector< double > recovered;
        CHECK_ERR( reintegrate_spherical_p0_fluxes( reconstruction, values, recovered ) );
        CHECK_EQUAL( directed.size(), recovered.size() );
        for( size_t i = 0; i < directed.size(); ++i ) CHECK_REAL_EQUAL( directed[i], recovered[i], 1.0e-8 );
    }

    // The rigid-rotation field is exactly divergence-free: the boundary-flux sum of the
    // geodesic fluxes themselves (Gauss's theorem, independent of any reconstruction
    // machinery) must vanish to quadrature precision.
    std::vector< double > rotationDirected( 4 );
    for( int i = 0; i < 4; ++i )
        rotationDirected[i] = moab_test::geodesic_edge_flux( corners[i], corners[( i + 1 ) % 4], fields[0] );
    double boundarySum = 0.0;
    for( int i = 0; i < 4; ++i ) boundarySum += rotationDirected[i];
    CHECK_REAL_EQUAL( 0.0, boundarySum, 1.0e-8 );
}

// The Wachspress basis reproduces every edge DOF of its own cell exactly, whatever the
// DOFs are, and keeps the harmonic basis's divergence row.
void test_wachspress_reintegrates_arbitrary_edge_fluxes()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad source;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, source ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, source.set ) );

    SphericalP0Reconstruction harmonic, wachspress;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, topology, harmonic ) );
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, topology, wachspress, MIMETIC_WACHSPRESS_BASIS ) );
    CHECK_EQUAL( MIMETIC_HARMONIC_BASIS, harmonic.basis );
    CHECK_EQUAL( MIMETIC_WACHSPRESS_BASIS, wachspress.basis );
    CHECK_EQUAL( 1, static_cast< int >( wachspress.coefficients.rows() ) );
    for( Eigen::Index k = 0; k < 4; ++k )
        CHECK_REAL_EQUAL( harmonic.coefficients( 0, k ), wachspress.coefficients( 0, k ), 1.0e-14 );

    const double arbitrary[4] = { 0.013, -0.027, 0.041, 0.006 };
    for( int patch = 0; patch < 3; ++patch )
    {
        std::vector< double > directed;
        if( patch < 2 )
            local_edge_fluxes( xy, patch == 1, directed );
        else
            directed.assign( arbitrary, arbitrary + 4 );
        const std::vector< double > values = unique_fluxes( topology, source.cell, directed );
        std::vector< double > recovered;
        CHECK_ERR( reintegrate_spherical_p0_fluxes( wachspress, values, recovered ) );
        CHECK_EQUAL( directed.size(), recovered.size() );
        for( size_t i = 0; i < directed.size(); ++i ) CHECK_REAL_EQUAL( directed[i], recovered[i], 5.0e-13 );
    }
}

// The flux through any piece of a shared edge is the same from both cells with the
// Wachspress basis: it depends only on the shared edge's DOF, as the great circle angle
// fraction of the piece. Each cell has its own gnomonic chart, so chart length fractions
// would differ; the cells here are asymmetric so that they do.
void test_wachspress_edge_trace_is_shared_between_cells()
{
    Core core;
    const double xy[12] = { -0.45, -0.3, 0.05, -0.35, -0.02, 0.32, -0.38, 0.25, 0.5, -0.22, 0.42, 0.4 };
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh_at( &core, xy, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    SphericalP0Reconstruction a, b;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[0], topology, a, MIMETIC_WACHSPRESS_BASIS ) );
    CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[1], topology, b, MIMETIC_WACHSPRESS_BASIS ) );

    // Global column and orientation of the shared edge (vertices 1 and 2).
    std::vector< EntityHandle > shared;
    const EntityHandle ends[2] = { mesh.vertices[1], mesh.vertices[2] };
    CHECK_ERR( core.get_adjacencies( ends, 2, 1, false, shared ) );
    CHECK_EQUAL( 1, static_cast< int >( shared.size() ) );
    int shared_gid = 0;
    CHECK_ERR( core.tag_get_data( core.globalId_tag(), &shared[0], 1, &shared_gid ) );
    int shared_column = -1;
    for( size_t i = 0; i < topology.edges().size(); ++i )
        if( topology.edges()[i].global_id == shared_gid ) shared_column = static_cast< int >( i );
    CHECK( shared_column >= 0 );
    const double sign = topology.edges()[shared_column].low_vertex == mesh.vertices[1] ? 1.0 : -1.0;

    double coordinates[6];
    CHECK_ERR( core.get_coords( ends, 2, coordinates ) );
    const CartVect p1( coordinates ), p2( coordinates + 3 );
    const double fractions[3] = { 0.17, 0.5, 0.83 };
    for( int f = 0; f < 3; ++f )
    {
        const CartVect point = arc_point( p1, p2, fractions[f] );
        EntityHandle interior;
        CHECK_ERR( core.create_vertex( point.array(), interior ) );
        Eigen::RowVectorXd from_a, from_b;
        CHECK_ERR( spherical_p0_segment_functional( &core, a, mesh.vertices[1], interior, from_a ) );
        CHECK_ERR( spherical_p0_segment_functional( &core, b, mesh.vertices[1], interior, from_b ) );
        const double expected = sign * angle_robust( p1, point ) / angle_robust( p1, p2 );
        for( Eigen::Index k = 0; k < from_a.size(); ++k )
        {
            const double value = k == shared_column ? expected : 0.0;
            CHECK_REAL_EQUAL( value, from_a( k ), 1.0e-13 );
            CHECK_REAL_EQUAL( value, from_b( k ), 1.0e-13 );
        }
    }
}

void test_wachspress_rejects_nonconvex_cell()
{
    Core core;
    // A dart: the second vertex is a reflex corner.
    const double xy[8] = { -0.3, -0.3, 0.0, -0.1, 0.3, -0.3, 0.0, 0.3 };
    SphericalQuad source;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, source ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, source.set ) );
    SphericalP0Reconstruction reconstruction;
    CHECK_EQUAL( MB_FAILURE, build_spherical_p0_reconstruction( &core, source.cell, topology, reconstruction,
                                                                MIMETIC_WACHSPRESS_BASIS ) );
}

// Two asymmetric quads, so that the two gnomonic charts and harmonic fits differ.
const double conforming_test_xy[12] = { -0.45, -0.3, 0.05, -0.35, -0.02, 0.32, -0.38, 0.25, 0.5, -0.22, 0.42, 0.4 };

// The conforming harmonic basis keeps every edge DOF and the divergence of the harmonic
// one, and the flux out of any loop inside the cell is still divergence times chart area.
void test_conforming_harmonic_keeps_dofs_and_divergence()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh_at( &core, conforming_test_xy, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    const double fluxes[7] = { 0.31, -0.74, 0.52, 0.18, -0.93, 0.66, -0.27 };
    const std::vector< double > values( fluxes, fluxes + 7 );
    const Eigen::RowVectorXd dofs = Eigen::Map< const Eigen::RowVectorXd >( fluxes, 7 );
    for( int c = 0; c < 2; ++c )
    {
        SphericalP0Reconstruction harmonic, conforming;
        CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[c], topology, harmonic ) );
        CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[c], topology, conforming,
                                                      MIMETIC_CONFORMING_HARMONIC_BASIS ) );
        CHECK_EQUAL( MIMETIC_CONFORMING_HARMONIC_BASIS, conforming.basis );
        CHECK_EQUAL( 7, static_cast< int >( conforming.global_columns.size() ) );
        double divergence = 0.0;
        for( int k = 0; k < 7; ++k )
        {
            const double expected = spherical_p0_coefficient( harmonic, 0, k );
            CHECK_REAL_EQUAL( expected, spherical_p0_coefficient( conforming, 0, k ), 1.0e-14 );
            divergence += expected * dofs( k );
        }

        std::vector< double > recovered;
        CHECK_ERR( reintegrate_spherical_p0_fluxes( conforming, values, recovered ) );
        CHECK_EQUAL( 4, static_cast< int >( recovered.size() ) );
        for( size_t i = 0; i < topology.incidences().size(); ++i )
        {
            const CellEdgeIncidence& it = topology.incidences()[i];
            if( it.cell != mesh.cells[c] ) continue;
            CHECK_REAL_EQUAL( it.orientation * values[edge_column_index( topology, it.edge_global_id )],
                              recovered[it.local_edge], 1.0e-13 );
        }

        // A triangle inside the cell, counter-clockwise in its chart.
        const double weights[3][4] = { { 0.7, 0.1, 0.1, 0.1 }, { 0.05, 0.8, 0.1, 0.05 }, { 0.1, 0.2, 0.3, 0.4 } };
        std::vector< CartVect > points( 3 );
        EntityHandle corners[3];
        for( int i = 0; i < 3; ++i )
        {
            Eigen::Vector2d xi( 0.0, 0.0 );
            for( int k = 0; k < 4; ++k )
                xi += weights[i][k] * conforming.chart_vertices[k];
            points[i] = conforming.frame_center + xi.x() * conforming.frame_x + xi.y() * conforming.frame_y;
            points[i].normalize();
            CHECK_ERR( core.create_vertex( points[i].array(), corners[i] ) );
        }
        double area = 0.0, outflow = 0.0, harmonic_flux = 0.0, conforming_flux = 0.0;
        CHECK_ERR( overlap_area_in_source_chart( conforming, points, area ) );
        for( int i = 0; i < 3; ++i )
        {
            Eigen::RowVectorXd row, harmonic_row;
            CHECK_ERR( spherical_p0_segment_functional( &core, conforming, corners[i], corners[( i + 1 ) % 3], row ) );
            CHECK_ERR(
                spherical_p0_segment_functional( &core, harmonic, corners[i], corners[( i + 1 ) % 3], harmonic_row ) );
            outflow += row.dot( dofs );
            if( i == 0 )
            {
                conforming_flux = row.dot( dofs );
                harmonic_flux   = harmonic_row.dot( dofs );
            }
        }
        CHECK_REAL_EQUAL( divergence * area, outflow, 1.0e-13 );
        CHECK( std::abs( conforming_flux - harmonic_flux ) > 1.0e-5 );  // the correction is not zero
    }
}

// The flux through a piece of the shared edge is the same from both cells, and is the average
// of the two harmonic fluxes, which differ. On an edge with no neighbour it is the own one.
void test_conforming_harmonic_edge_trace_is_neighbor_average()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh_at( &core, conforming_test_xy, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    SphericalP0Reconstruction conforming[2], harmonic[2];
    for( int c = 0; c < 2; ++c )
    {
        CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[c], topology, harmonic[c] ) );
        CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[c], topology, conforming[c],
                                                      MIMETIC_CONFORMING_HARMONIC_BASIS ) );
    }
    double coordinates[18];
    CHECK_ERR( core.get_coords( mesh.vertices, 6, coordinates ) );
    const double fractions[4] = { 0.0, 0.17, 0.5, 0.83 };
    double largest_jump       = 0.0;
    for( int f = 1; f < 4; ++f )
    {
        // Vertices 1 -> 2 is the shared edge. Vertices 0 -> 1 is a boundary edge of cell 0.
        EntityHandle start, end, rim_end;
        const CartVect v0( coordinates ), v1( coordinates + 3 ), v2( coordinates + 6 );
        CHECK_ERR( core.create_vertex( arc_point( v1, v2, fractions[f - 1] ).array(), start ) );
        CHECK_ERR( core.create_vertex( arc_point( v1, v2, fractions[f] ).array(), end ) );
        CHECK_ERR( core.create_vertex( arc_point( v0, v1, fractions[f] ).array(), rim_end ) );
        Eigen::RowVectorXd h[2], c[2], rim_harmonic, rim_conforming;
        for( int side = 0; side < 2; ++side )
        {
            CHECK_ERR( spherical_p0_segment_functional( &core, harmonic[side], start, end, h[side] ) );
            CHECK_ERR( spherical_p0_segment_functional( &core, conforming[side], start, end, c[side] ) );
        }
        CHECK_REAL_EQUAL( 0.0, ( c[0] - 0.5 * ( h[0] + h[1] ) ).cwiseAbs().maxCoeff(), 1.0e-13 );
        CHECK_REAL_EQUAL( 0.0, ( c[1] - 0.5 * ( h[0] + h[1] ) ).cwiseAbs().maxCoeff(), 1.0e-13 );
        largest_jump = std::max( largest_jump, ( h[0] - h[1] ).cwiseAbs().maxCoeff() );
        CHECK_ERR( spherical_p0_segment_functional( &core, harmonic[0], mesh.vertices[0], rim_end, rim_harmonic ) );
        CHECK_ERR( spherical_p0_segment_functional( &core, conforming[0], mesh.vertices[0], rim_end, rim_conforming ) );
        CHECK_REAL_EQUAL( 0.0, ( rim_conforming - rim_harmonic ).cwiseAbs().maxCoeff(), 1.0e-13 );
    }
    CHECK( largest_jump > 1.0e-3 );
}

void test_overlap_area_in_source_chart_matches_full_cell_and_partitions()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad source;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, source ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, source.set ) );

    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, topology, reconstruction ) );
    const double expected_full_area = chart_polygon_area( reconstruction.chart_vertices );

    double coordinates[12];
    CHECK_ERR( core.get_coords( source.vertices, 4, coordinates ) );
    std::vector< CartVect > full_polygon( 4 );
    for( int i = 0; i < 4; ++i ) full_polygon[i] = CartVect( coordinates + 3 * i );

    double full_area = 0.0;
    CHECK_ERR( overlap_area_in_source_chart( reconstruction, full_polygon, full_area ) );
    CHECK_REAL_EQUAL( expected_full_area, full_area, 5.0e-13 );

    // Partition sanity check: splitting the quad along a diagonal into two
    // triangles must recover the same total area, with no independent area
    // oracle required.
    std::vector< CartVect > triangle_a( 3 ), triangle_b( 3 );
    triangle_a[0] = full_polygon[0];
    triangle_a[1] = full_polygon[1];
    triangle_a[2] = full_polygon[2];
    triangle_b[0] = full_polygon[2];
    triangle_b[1] = full_polygon[3];
    triangle_b[2] = full_polygon[0];

    double area_a = 0.0, area_b = 0.0;
    CHECK_ERR( overlap_area_in_source_chart( reconstruction, triangle_a, area_a ) );
    CHECK_ERR( overlap_area_in_source_chart( reconstruction, triangle_b, area_b ) );
    CHECK( area_a > 0.0 );
    CHECK( area_b > 0.0 );
    CHECK_REAL_EQUAL( expected_full_area, area_a + area_b, 5.0e-13 );
}

void test_overlap_area_in_source_chart_rejects_degenerate_input()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad source;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, source ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, source.set ) );
    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, topology, reconstruction ) );

    std::vector< CartVect > too_few( 2 );
    too_few[0] = CartVect( 1.0, 0.0, 0.0 );
    too_few[1] = CartVect( 0.0, 1.0, 0.0 );
    double area = 0.0;
    CHECK_EQUAL( MB_FAILURE, overlap_area_in_source_chart( reconstruction, too_few, area ) );

    std::vector< CartVect > antipodal( 3 );
    antipodal[0] = -reconstruction.frame_center;
    antipodal[1] = reconstruction.frame_x;
    antipodal[2] = reconstruction.frame_y;
    CHECK_EQUAL( MB_FAILURE, overlap_area_in_source_chart( reconstruction, antipodal, area ) );
}

std::vector< EdgeIntersectionRecord > whole_edge_records( const SphericalQuad& target, int source_gid )
{
    std::vector< EdgeIntersectionRecord > records;
    for( int i = 0; i < 4; ++i )
    {
        const int j = ( i + 1 ) % 4;
        EdgeIntersectionSegment segment;
        segment.subedge           = 0;
        segment.start_vertex      = target.vertices[i];
        segment.end_vertex        = target.vertices[j];
        segment.source_parent_gid = source_gid;
        segment.source_parent_gids.push_back( source_gid );
        segment.orientation = 1;
        EdgeIntersectionRecord record;
        record.target_edge        = 0;
        record.recovered_fraction = 1.0;
        record.segments.push_back( segment );
        records.push_back( record );
    }
    return records;
}

void bind_record_edges( const EdgeDofTopology& target_topology, std::vector< EdgeIntersectionRecord >& records )
{
    const std::vector< CellEdgeIncidence >& incidence = target_topology.incidences();
    CHECK_EQUAL( records.size(), incidence.size() );
    for( size_t i = 0; i < records.size(); ++i )
    {
        records[incidence[i].local_edge].target_edge = incidence[i].edge;
        records[incidence[i].local_edge].segments[0].subedge = incidence[i].edge;
    }
}

void test_raw_unique_edge_identity_map()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad mesh;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    std::vector< EdgeIntersectionRecord > records = whole_edge_records( mesh, 71 );
    bind_record_edges( topology, records );

    RawUniqueEdgeMap map;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, topology, topology, records, map ) );
    CHECK_EQUAL( 4, static_cast< int >( map.weights.rows() ) );
    CHECK_EQUAL( 4, static_cast< int >( map.weights.cols() ) );
    const Eigen::MatrixXd dense( map.weights );
    CHECK_REAL_EQUAL( 0.0, ( dense - Eigen::MatrixXd::Identity( 4, 4 ) ).cwiseAbs().maxCoeff(), 5.0e-13 );
}

// With no neighbours at all the conforming harmonic map is the harmonic map when the rim is
// the source boundary, and an error when the neighbours may be on another rank.
void test_conforming_harmonic_missing_neighbor_and_nonconvex_cell()
{
    Core core;
    const double source_xy[8] = { -0.4, -0.35, 0.42, -0.31, 0.38, 0.37, -0.36, 0.41 };
    const double target_xy[8] = { 0.0, -0.23, 0.25, 0.0, 0.0, 0.29, -0.27, 0.0 };
    SphericalQuad source, target;
    CHECK_ERR( make_spherical_quad( &core, source_xy, 71, 101, 201, source ) );
    CHECK_ERR( make_spherical_quad( &core, target_xy, 81, 301, 401, target ) );
    EdgeDofTopology source_topology, target_topology;
    CHECK_ERR( source_topology.build( &core, source.set ) );
    CHECK_ERR( target_topology.build( &core, target.set ) );
    std::vector< EdgeIntersectionRecord > records = whole_edge_records( target, 71 );
    bind_record_edges( target_topology, records );
    RawUniqueEdgeMap harmonic, conforming, distributed;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, harmonic ) );
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, conforming, 5.0e-13,
                                             MIMETIC_CONFORMING_HARMONIC_BASIS ) );
    CHECK_REAL_EQUAL( 0.0, Eigen::MatrixXd( harmonic.weights - conforming.weights ).cwiseAbs().maxCoeff(), 1.0e-14 );
    CHECK_EQUAL( MB_FAILURE,
                 assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, distributed, 5.0e-13,
                                               MIMETIC_CONFORMING_HARMONIC_BASIS, false ) );
    // The other bases use no neighbours, so the flag does not affect them.
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, distributed, 5.0e-13,
                                             MIMETIC_HARMONIC_BASIS, false ) );

    Core dart_core;
    const double dart_xy[8] = { -0.3, -0.3, 0.0, -0.1, 0.3, -0.3, 0.0, 0.3 };
    SphericalQuad dart;
    CHECK_ERR( make_spherical_quad( &dart_core, dart_xy, 71, 101, 201, dart ) );
    EdgeDofTopology dart_topology;
    CHECK_ERR( dart_topology.build( &dart_core, dart.set ) );
    SphericalP0Reconstruction reconstruction;
    CHECK_EQUAL( MB_FAILURE, build_spherical_p0_reconstruction( &dart_core, dart.cell, dart_topology, reconstruction,
                                                                MIMETIC_CONFORMING_HARMONIC_BASIS ) );
}

// In global ID order the raw map must not depend on the target edge's connectivity, on which
// side's cell the decomposition names for a segment along a source edge, or on handle order.
void test_id_ordered_raw_map_ignores_local_numbering()
{
    // Two source quads that share the edge at x = 0, and a target quad with its left edge on it.
    const double source_xy[12] = { -0.41, -0.33, 0.0, -0.35, 0.0, 0.37, -0.39, 0.36, 0.42, -0.31, 0.38, 0.37 };
    const double target_xy[8]  = { 0.0, -0.13, 0.21, -0.17, 0.19, 0.23, 0.0, 0.18 };
    const MimeticEdgeBasis bases[3] = { MIMETIC_HARMONIC_BASIS, MIMETIC_WACHSPRESS_BASIS,
                                        MIMETIC_CONFORMING_HARMONIC_BASIS };
    for( int b = 0; b < 3; ++b )
    {
        Eigen::MatrixXd ordered[2], plain[2];
        for( int variant = 0; variant < 2; ++variant )
        {
            Core core;
            TwoQuadMesh source;
            SphericalQuad target;
            if( variant == 1 ) CHECK_ERR( make_spherical_quad( &core, target_xy, 81, 301, 401, target ) );
            CHECK_ERR( make_two_quad_mesh_at( &core, source_xy, source ) );
            if( variant == 0 ) CHECK_ERR( make_spherical_quad( &core, target_xy, 81, 301, 401, target ) );
            int cell_gids[2];
            CHECK_ERR( core.tag_get_data( core.globalId_tag(), source.cells, 2, cell_gids ) );
            std::vector< EdgeIntersectionRecord > records = whole_edge_records( target, cell_gids[1] );
            EdgeDofTopology source_topology, target_topology;
            CHECK_ERR( source_topology.build( &core, source.set ) );
            CHECK_ERR( target_topology.build( &core, target.set ) );
            bind_record_edges( target_topology, records );
            // Cut every edge in two at its middle.
            for( size_t r = 0; r < records.size(); ++r )
            {
                EdgeIntersectionSegment first = records[r].segments[0], second = first;
                double xyz[6];
                const EntityHandle ends[2] = { first.start_vertex, first.end_vertex };
                CHECK_ERR( core.get_coords( ends, 2, xyz ) );
                CartVect middle = CartVect( xyz ) + CartVect( xyz + 3 );
                middle.normalize();
                EntityHandle cut;
                CHECK_ERR( core.create_vertex( middle.array(), cut ) );
                first.end_vertex = second.start_vertex = cut;
                // Edge 3 runs along the source edge: name the other cell in the second variant.
                if( r == 3 && variant == 1 )
                    first.source_parent_gids[0] = second.source_parent_gids[0] = cell_gids[0];
                records[r].segments[0] = first;
                records[r].segments.push_back( second );
                if( variant == 0 ) continue;
                // Second variant: turn the edge and its segments around.
                std::reverse( records[r].segments.begin(), records[r].segments.end() );
                for( size_t s = 0; s < 2; ++s )
                    std::swap( records[r].segments[s].start_vertex, records[r].segments[s].end_vertex );
                const EntityHandle* conn = NULL;
                int count                = 0;
                CHECK_ERR( core.get_connectivity( records[r].target_edge, conn, count ) );
                EntityHandle turned[2] = { conn[1], conn[0] };
                CHECK_ERR( core.set_connectivity( records[r].target_edge, turned, 2 ) );
            }
            RawUniqueEdgeMap map;
            CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map, 5.0e-13,
                                                     bases[b], true, true ) );
            ordered[variant] = map.weights;
            CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map, 5.0e-13,
                                                     bases[b], true ) );
            plain[variant] = map.weights;
            // A part of a distributed source mesh has both cells of the shared edge here.
            CHECK_EQUAL( b == 2 ? MB_FAILURE : MB_SUCCESS,
                         assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map, 5.0e-13,
                                                       bases[b], false, true ) );
        }
        CHECK( ( ordered[0].array() == ordered[1].array() ).all() );
        // The harmonic traces of the two cells differ on the shared edge, so the choice of cell matters.
        const double moved = std::max( ( ordered[0] - plain[0] ).cwiseAbs().maxCoeff(),
                                       ( ordered[1] - plain[1] ).cwiseAbs().maxCoeff() );
        CHECK( b == 0 ? moved > 1.0e-6 : moved < 1.0e-14 );
    }
}

// The raw map may stand in for the projected one only if it meets the divergence constraint.
void test_raw_edge_map_is_checked_not_corrected()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad mesh;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    std::vector< EdgeIntersectionRecord > records = whole_edge_records( mesh, 71 );
    bind_record_edges( topology, records );
    RawUniqueEdgeMap raw;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, topology, topology, records, raw, 5.0e-13,
                                             MIMETIC_WACHSPRESS_BASIS, true, true ) );
    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    // For the identity map the required divergence is the incidence operator itself.
    MaterializedConformingMap map;
    CHECK_ERR( materialize_raw_edge_map( raw, incidence, incidence.A, incidence.target_cell_gids, map ) );
    CHECK( ( Eigen::MatrixXd( map.matrix ).array() == Eigen::MatrixXd( raw.weights ).array() ).all() );
    CHECK( map.diagnostics.max_conservation_residual < 1.0e-14 );
    CHECK_EQUAL( static_cast< size_t >( raw.weights.nonZeros() ), map.corrected_nonzeros );
    raw.weights.coeffRef( 1, 1 ) += 1.0e-9;
    CHECK_EQUAL( MB_FAILURE, materialize_raw_edge_map( raw, incidence, incidence.A, incidence.target_cell_gids, map ) );
    raw.weights.coeffRef( 1, 1 ) = std::numeric_limits< double >::quiet_NaN();
    CHECK_EQUAL( MB_FAILURE, materialize_raw_edge_map( raw, incidence, incidence.A, incidence.target_cell_gids, map ) );
}

void test_nonmatching_raw_map_matches_direct_segment_transfer()
{
    Core core;
    const double source_xy[8] = { -0.4, -0.35, 0.42, -0.31, 0.38, 0.37, -0.36, 0.41 };
    const double target_xy[8] = { 0.0, -0.23, 0.25, 0.0, 0.0, 0.29, -0.27, 0.0 };
    SphericalQuad source, target;
    CHECK_ERR( make_spherical_quad( &core, source_xy, 71, 101, 201, source ) );
    CHECK_ERR( make_spherical_quad( &core, target_xy, 81, 301, 401, target ) );
    EdgeDofTopology source_topology, target_topology;
    CHECK_ERR( source_topology.build( &core, source.set ) );
    CHECK_ERR( target_topology.build( &core, target.set ) );
    std::vector< EdgeIntersectionRecord > records = whole_edge_records( target, 71 );
    bind_record_edges( target_topology, records );

    RawUniqueEdgeMap map;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map ) );
    std::vector< double > directed;
    local_edge_fluxes( source_xy, true, directed );
    const std::vector< double > source_values = unique_fluxes( source_topology, source.cell, directed );
    Eigen::VectorXd input( source_values.size() );
    for( size_t i = 0; i < source_values.size(); ++i ) input( i ) = source_values[i];
    const Eigen::VectorXd sparse = map.weights * input;

    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, source_topology, reconstruction ) );
    for( size_t row = 0; row < records.size(); ++row )
    {
        Eigen::RowVectorXd functional;
        CHECK_ERR( spherical_p0_segment_functional( &core, reconstruction, records[row].segments[0].start_vertex,
                                                     records[row].segments[0].end_vertex, functional ) );
        int target_orientation = 0;
        for( std::vector< CellEdgeIncidence >::const_iterator it = target_topology.incidences().begin();
             it != target_topology.incidences().end(); ++it )
            if( it->local_edge == static_cast< int >( row ) ) target_orientation = it->orientation;
        const double direct = target_orientation * functional.dot( input );
        CHECK_REAL_EQUAL( direct, sparse( row ), 5.0e-13 );
    }
}

// Partial source coverage in the raw map. Row 0 is covered only from its start to its
// midpoint, row 3 not at all, rows 1 and 2 completely. The partial row must be the
// reconstructed flux integrated over the covered half only (zero extension of the source,
// no division by the fraction), the uncovered row must be empty, and every row reports its
// covered length fraction. A record that claims to bound a covered cell keeps the strict
// full-coverage check, which is what caught the acos length bug at scale.
void test_raw_map_partial_and_uncovered_rows()
{
    Core core;
    const double source_xy[8] = { -0.4, -0.35, 0.42, -0.31, 0.38, 0.37, -0.36, 0.41 };
    const double target_xy[8] = { 0.0, -0.23, 0.25, 0.0, 0.0, 0.29, -0.27, 0.0 };
    SphericalQuad source, target;
    CHECK_ERR( make_spherical_quad( &core, source_xy, 71, 101, 201, source ) );
    CHECK_ERR( make_spherical_quad( &core, target_xy, 81, 301, 401, target ) );
    EdgeDofTopology source_topology, target_topology;
    CHECK_ERR( source_topology.build( &core, source.set ) );
    CHECK_ERR( target_topology.build( &core, target.set ) );
    std::vector< EdgeIntersectionRecord > records = whole_edge_records( target, 71 );
    bind_record_edges( target_topology, records );

    double xyz[6];
    const EntityHandle ends[2] = { records[0].segments[0].start_vertex, records[0].segments[0].end_vertex };
    CHECK_ERR( core.get_coords( ends, 2, xyz ) );
    const CartVect mid_point = arc_point( CartVect( xyz ), CartVect( xyz + 3 ), 0.5 );
    EntityHandle mid;
    CHECK_ERR( core.create_vertex( mid_point.array(), mid ) );
    records[0].segments[0].end_vertex = mid;
    records[0].recovered_fraction     = 0.5;
    records[0].bounds_covered_cell    = false;
    records[3].segments.clear();
    records[3].recovered_fraction  = 0.0;
    records[3].bounds_covered_cell = false;

    RawUniqueEdgeMap map;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map ) );
    CHECK_EQUAL( (size_t)4, map.target_edge_fractions.size() );
    const double expected_fraction[4] = { 0.5, 1.0, 1.0, 0.0 };
    for( int row = 0; row < 4; ++row )
        CHECK_REAL_EQUAL( expected_fraction[row], map.target_edge_fractions[row], 1.0e-14 );

    std::vector< double > directed;
    local_edge_fluxes( source_xy, true, directed );
    const std::vector< double > source_values = unique_fluxes( source_topology, source.cell, directed );
    Eigen::VectorXd input( source_values.size() );
    for( size_t i = 0; i < source_values.size(); ++i ) input( i ) = source_values[i];
    const Eigen::VectorXd mapped = map.weights * input;

    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, source.cell, source_topology, reconstruction ) );
    int orientation = 0;
    for( std::vector< CellEdgeIncidence >::const_iterator it = target_topology.incidences().begin();
         it != target_topology.incidences().end(); ++it )
        if( it->local_edge == 0 ) orientation = it->orientation;
    Eigen::RowVectorXd half_functional;
    CHECK_ERR( spherical_p0_segment_functional( &core, reconstruction, ends[0], mid, half_functional ) );
    CHECK_REAL_EQUAL( orientation * half_functional.dot( input ), mapped( 0 ), 5.0e-13 );
    CHECK_REAL_EQUAL( 0.0, mapped( 3 ), 0.0 );
    CHECK_EQUAL( 0, static_cast< int >( map.weights.row( 3 ).nonZeros() ) );

    records[0].bounds_covered_cell = true;
    CHECK_EQUAL( MB_FAILURE, assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map ) );
}

// Regression: the coverage check in assemble_raw_unique_edge_map compares the summed sub-arc
// lengths with the target-arc length at an absolute 5e-12. Computed with acos, a sub-arc
// of length theta carries an error of ~eps/theta, so a 6e-7 sub-arc (routine on non-nested
// production meshes; ICOD 80 -> 98 aborted here) failed the check although the chain is
// exact. angle_robust (Kahan) keeps the deviation at roundoff.
void test_raw_map_accepts_very_short_sub_arcs()
{
    Core core;
    const double source_xy[8] = { -0.4, -0.35, 0.42, -0.31, 0.38, 0.37, -0.36, 0.41 };
    const double target_xy[8] = { 0.0, -0.23, 0.25, 0.0, 0.0, 0.29, -0.27, 0.0 };
    SphericalQuad source, target;
    CHECK_ERR( make_spherical_quad( &core, source_xy, 71, 101, 201, source ) );
    CHECK_ERR( make_spherical_quad( &core, target_xy, 81, 301, 401, target ) );
    EdgeDofTopology source_topology, target_topology;
    CHECK_ERR( source_topology.build( &core, source.set ) );
    CHECK_ERR( target_topology.build( &core, target.set ) );

    std::vector< EdgeIntersectionRecord > whole = whole_edge_records( target, 71 );
    bind_record_edges( target_topology, whole );
    RawUniqueEdgeMap reference;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, whole, reference ) );

    // Split the target edge from vertex 0 to vertex 1 at 2e-6 of its gnomonic length. Gnomonic
    // lines are great circles, so the split vertex lies on the edge's arc.
    const double s = 2.0e-6;
    const CartVect split_point = sphere_point( target_xy[0] + s * ( target_xy[2] - target_xy[0] ),
                                               target_xy[1] + s * ( target_xy[3] - target_xy[1] ) );
    EntityHandle split_vertex;
    CHECK_ERR( core.create_vertex( split_point.array(), split_vertex ) );
    std::vector< EdgeIntersectionRecord > records = whole;
    bool split_done = false;
    for( size_t r = 0; r < records.size(); ++r )
    {
        if( records[r].segments[0].start_vertex != target.vertices[0] ||
            records[r].segments[0].end_vertex != target.vertices[1] )
            continue;
        EdgeIntersectionSegment first = records[r].segments[0], second = records[r].segments[0];
        first.end_vertex    = split_vertex;
        second.start_vertex = split_vertex;
        records[r].segments.clear();
        records[r].segments.push_back( first );
        records[r].segments.push_back( second );
        split_done = true;
    }
    CHECK( split_done );

    RawUniqueEdgeMap map;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map ) );
    const Eigen::MatrixXd difference = Eigen::MatrixXd( map.weights ) - Eigen::MatrixXd( reference.weights );
    CHECK_REAL_EQUAL( 0.0, difference.cwiseAbs().maxCoeff(), 5.0e-13 );
}

void test_multi_segment_raw_map_accumulates_across_source_cells()
{
    Core core;
    const double a_xy[8] = { -0.4, -0.3, 0.0, -0.3, 0.0, 0.3, -0.4, 0.3 };
    const double b_xy[8] = { 0.0, -0.3, 0.4, -0.3, 0.4, 0.3, 0.0, 0.3 };
    const double t_xy[8] = { -0.1, -0.1, 0.1, -0.1, 0.1, 0.1, -0.1, 0.1 };
    SphericalQuad a, b, t;
    CHECK_ERR( make_spherical_quad( &core, a_xy, 71, 101, 201, a ) );
    CHECK_ERR( make_spherical_quad( &core, b_xy, 72, 111, 211, b ) );
    CHECK_ERR( make_spherical_quad( &core, t_xy, 90, 301, 401, t ) );

    EntityHandle source_set;
    CHECK_ERR( core.create_meshset( MESHSET_SET, source_set ) );
    CHECK_ERR( core.add_entities( source_set, a.vertices, 4 ) );
    CHECK_ERR( core.add_entities( source_set, b.vertices, 4 ) );
    CHECK_ERR( core.add_entities( source_set, a.edges ) );
    CHECK_ERR( core.add_entities( source_set, b.edges ) );
    CHECK_ERR( core.add_entities( source_set, &a.cell, 1 ) );
    CHECK_ERR( core.add_entities( source_set, &b.cell, 1 ) );

    EdgeDofTopology source_topology, target_topology;
    CHECK_ERR( source_topology.build( &core, source_set ) );
    CHECK_ERR( target_topology.build( &core, t.set ) );

    const CartVect mid_bottom_point = sphere_point( 0.0, -0.1 );
    const CartVect mid_top_point    = sphere_point( 0.0, 0.1 );
    EntityHandle mid_bottom, mid_top;
    CHECK_ERR( core.create_vertex( mid_bottom_point.array(), mid_bottom ) );
    CHECK_ERR( core.create_vertex( mid_top_point.array(), mid_top ) );

    // Local edge index i connects target quad vertex i to vertex (i+1)%4.
    // Edge 0 (bottom) and edge 2 (top) straddle the A/B boundary at x = 0 and
    // are each split into two segments owned by different source cells.
    std::vector< EdgeIntersectionRecord > records( 4 );

    EdgeIntersectionSegment seg_bottom_a;
    seg_bottom_a.subedge           = 0;
    seg_bottom_a.start_vertex      = t.vertices[0];
    seg_bottom_a.end_vertex        = mid_bottom;
    seg_bottom_a.orientation       = 1;
    seg_bottom_a.source_parent_gid = 71;
    seg_bottom_a.source_parent_gids.push_back( 71 );
    EdgeIntersectionSegment seg_bottom_b;
    seg_bottom_b.subedge           = 0;
    seg_bottom_b.start_vertex      = mid_bottom;
    seg_bottom_b.end_vertex        = t.vertices[1];
    seg_bottom_b.orientation       = 1;
    seg_bottom_b.source_parent_gid = 72;
    seg_bottom_b.source_parent_gids.push_back( 72 );
    records[0].recovered_fraction = 1.0;
    records[0].segments.push_back( seg_bottom_a );
    records[0].segments.push_back( seg_bottom_b );

    EdgeIntersectionSegment seg_right;
    seg_right.subedge           = 0;
    seg_right.start_vertex      = t.vertices[1];
    seg_right.end_vertex        = t.vertices[2];
    seg_right.orientation       = 1;
    seg_right.source_parent_gid = 72;
    seg_right.source_parent_gids.push_back( 72 );
    records[1].recovered_fraction = 1.0;
    records[1].segments.push_back( seg_right );

    EdgeIntersectionSegment seg_top_b;
    seg_top_b.subedge           = 0;
    seg_top_b.start_vertex      = t.vertices[2];
    seg_top_b.end_vertex        = mid_top;
    seg_top_b.orientation       = 1;
    seg_top_b.source_parent_gid = 72;
    seg_top_b.source_parent_gids.push_back( 72 );
    EdgeIntersectionSegment seg_top_a;
    seg_top_a.subedge           = 0;
    seg_top_a.start_vertex      = mid_top;
    seg_top_a.end_vertex        = t.vertices[3];
    seg_top_a.orientation       = 1;
    seg_top_a.source_parent_gid = 71;
    seg_top_a.source_parent_gids.push_back( 71 );
    records[2].recovered_fraction = 1.0;
    records[2].segments.push_back( seg_top_b );
    records[2].segments.push_back( seg_top_a );

    EdgeIntersectionSegment seg_left;
    seg_left.subedge           = 0;
    seg_left.start_vertex      = t.vertices[3];
    seg_left.end_vertex        = t.vertices[0];
    seg_left.orientation       = 1;
    seg_left.source_parent_gid = 71;
    seg_left.source_parent_gids.push_back( 71 );
    records[3].recovered_fraction = 1.0;
    records[3].segments.push_back( seg_left );

    const std::vector< CellEdgeIncidence >& target_incidence = target_topology.incidences();
    CHECK_EQUAL( (size_t)4, target_incidence.size() );
    for( size_t i = 0; i < target_incidence.size(); ++i )
        records[target_incidence[i].local_edge].target_edge = target_incidence[i].edge;

    RawUniqueEdgeMap map;
    CHECK_ERR( assemble_raw_unique_edge_map( &core, source_topology, target_topology, records, map ) );
    CHECK_EQUAL( 4, static_cast< int >( map.weights.rows() ) );
    CHECK_EQUAL( 8, static_cast< int >( map.weights.cols() ) );

    std::vector< double > directed_a, directed_b;
    local_edge_fluxes( a_xy, true, directed_a );
    local_edge_fluxes( b_xy, true, directed_b );
    const std::vector< double > unique_a = unique_fluxes( source_topology, a.cell, directed_a );
    const std::vector< double > unique_b = unique_fluxes( source_topology, b.cell, directed_b );
    CHECK_EQUAL( unique_a.size(), unique_b.size() );
    Eigen::VectorXd input( unique_a.size() );
    for( size_t i = 0; i < unique_a.size(); ++i ) input( i ) = unique_a[i] + unique_b[i];
    const Eigen::VectorXd sparse = map.weights * input;

    SphericalP0Reconstruction reconstruction_a, reconstruction_b;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, a.cell, source_topology, reconstruction_a ) );
    CHECK_ERR( build_spherical_p0_reconstruction( &core, b.cell, source_topology, reconstruction_b ) );

    for( size_t row = 0; row < records.size(); ++row )
    {
        int target_orientation = 0;
        for( std::vector< CellEdgeIncidence >::const_iterator it = target_incidence.begin();
             it != target_incidence.end(); ++it )
            if( it->local_edge == static_cast< int >( row ) ) target_orientation = it->orientation;

        double direct = 0.0;
        for( size_t segment_index = 0; segment_index < records[row].segments.size(); ++segment_index )
        {
            const EdgeIntersectionSegment& segment = records[row].segments[segment_index];
            const SphericalP0Reconstruction& selected =
                ( segment.source_parent_gid == 71 ) ? reconstruction_a : reconstruction_b;
            Eigen::RowVectorXd functional;
            CHECK_ERR( spherical_p0_segment_functional( &core, selected, segment.start_vertex, segment.end_vertex,
                                                         functional ) );
            direct += functional.dot( input );
        }
        direct *= target_orientation;
        CHECK_REAL_EQUAL( direct, sparse( row ), 5.0e-13 );
    }
}

void test_target_incidence_operator_signs()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator op;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, op ) );
    CHECK_EQUAL( 2, static_cast< int >( op.target_cell_gids.size() ) );
    CHECK_EQUAL( 71, op.target_cell_gids[0] );
    CHECK_EQUAL( 72, op.target_cell_gids[1] );
    CHECK_EQUAL( 7, static_cast< int >( topology.edges().size() ) );
    CHECK_EQUAL( 2, static_cast< int >( op.A.rows() ) );
    CHECK_EQUAL( 7, static_cast< int >( op.A.cols() ) );

    const Eigen::MatrixXd dense( op.A );
    const EdgeDof* shared = find_edge( topology, 302, 303 );
    CHECK( shared != NULL );
    const int shared_column = edge_column_index( topology, shared->global_id );
    CHECK( shared_column >= 0 );
    // Quad A traverses the shared edge 302->303 (matches the global low->high
    // direction); quad B traverses it 303->302 (reversed).
    CHECK_REAL_EQUAL( 1.0, dense( 0, shared_column ), 1.0e-13 );
    CHECK_REAL_EQUAL( -1.0, dense( 1, shared_column ), 1.0e-13 );

    const EdgeDof* boundary = find_edge( topology, 301, 302 );
    CHECK( boundary != NULL );
    const int boundary_column = edge_column_index( topology, boundary->global_id );
    CHECK( boundary_column >= 0 );
    CHECK_REAL_EQUAL( 1.0, dense( 0, boundary_column ), 1.0e-13 );
    CHECK_REAL_EQUAL( 0.0, dense( 1, boundary_column ), 1.0e-13 );

    for( int row = 0; row < 2; ++row )
    {
        int nonzero = 0;
        for( int col = 0; col < dense.cols(); ++col )
        {
            if( dense( row, col ) == 0.0 ) continue;
            ++nonzero;
            CHECK_REAL_EQUAL( 1.0, std::abs( dense( row, col ) ), 1.0e-13 );
        }
        CHECK_EQUAL( 4, nonzero );
    }
}

void test_edge_multiplicity_metric_counts_incident_cells()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    CHECK_EQUAL( 7, static_cast< int >( multiplicity.size() ) );

    const EdgeDof* shared = find_edge( topology, 302, 303 );
    CHECK( shared != NULL );
    const int shared_column = edge_column_index( topology, shared->global_id );
    CHECK( shared_column >= 0 );
    CHECK_REAL_EQUAL( 2.0, multiplicity( shared_column ), 1.0e-13 );

    double total = 0.0;
    for( Eigen::Index i = 0; i < multiplicity.size(); ++i )
    {
        total += multiplicity( i );
        if( static_cast< int >( i ) != shared_column ) CHECK_REAL_EQUAL( 1.0, multiplicity( i ), 1.0e-13 );
    }
    CHECK_REAL_EQUAL( 8.0, total, 1.0e-13 );
}

void test_target_divergence_operator_exact_for_identity_overlap()
{
    Core core;
    const double xy[8] = { -0.32, -0.21, 0.28, -0.24, 0.35, 0.27, -0.26, 0.31 };
    SphericalQuad mesh;
    CHECK_ERR( make_spherical_quad( &core, xy, 71, 101, 201, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cell, topology, reconstruction ) );
    const double area = chart_polygon_area( reconstruction.chart_vertices );
    CHECK( area > 0.0 );

    std::vector< CellOverlapRecord > overlaps( 1 );
    overlaps[0].target_cell      = mesh.cell;
    overlaps[0].source_cell_gid  = 71;
    overlaps[0].overlap_area     = area;

    Eigen::SparseMatrix< double, Eigen::RowMajor > D;
    std::vector< int > target_cell_gids;
    CHECK_ERR( assemble_target_divergence_operator( &core, topology, topology, overlaps, D, target_cell_gids ) );
    CHECK_EQUAL( 1, static_cast< int >( target_cell_gids.size() ) );
    CHECK_EQUAL( 71, target_cell_gids[0] );
    CHECK_EQUAL( 1, static_cast< int >( D.rows() ) );
    CHECK_EQUAL( static_cast< int >( topology.edges().size() ), static_cast< int >( D.cols() ) );

    const Eigen::MatrixXd dense( D );
    for( int col = 0; col < dense.cols(); ++col )
        CHECK_REAL_EQUAL( area * spherical_p0_coefficient( reconstruction, 0, col ), dense( 0, col ), 5.0e-13 );
}

void test_target_divergence_operator_accumulates_across_source_cells()
{
    Core core;
    const double a_xy[8] = { -0.4, -0.3, 0.0, -0.3, 0.0, 0.3, -0.4, 0.3 };
    const double b_xy[8] = { 0.0, -0.3, 0.4, -0.3, 0.4, 0.3, 0.0, 0.3 };
    SphericalQuad a, b;
    CHECK_ERR( make_spherical_quad( &core, a_xy, 71, 101, 201, a ) );
    CHECK_ERR( make_spherical_quad( &core, b_xy, 72, 111, 211, b ) );

    EntityHandle source_set;
    CHECK_ERR( core.create_meshset( MESHSET_SET, source_set ) );
    CHECK_ERR( core.add_entities( source_set, a.vertices, 4 ) );
    CHECK_ERR( core.add_entities( source_set, b.vertices, 4 ) );
    CHECK_ERR( core.add_entities( source_set, a.edges ) );
    CHECK_ERR( core.add_entities( source_set, b.edges ) );
    CHECK_ERR( core.add_entities( source_set, &a.cell, 1 ) );
    CHECK_ERR( core.add_entities( source_set, &b.cell, 1 ) );

    EdgeDofTopology source_topology;
    CHECK_ERR( source_topology.build( &core, source_set ) );
    // A single target cell (reusing quad A's own topology) straddles both
    // source cells, exercising row-wise accumulation across source parents.
    EdgeDofTopology target_topology;
    CHECK_ERR( target_topology.build( &core, a.set ) );

    SphericalP0Reconstruction reconstruction_a, reconstruction_b;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, a.cell, source_topology, reconstruction_a ) );
    CHECK_ERR( build_spherical_p0_reconstruction( &core, b.cell, source_topology, reconstruction_b ) );
    // Source cell A's overlap with the target is split into two polygon
    // fragments (as a real overlap mesh might produce for a non-convex
    // intersection), so its two records must accumulate onto the *same*
    // divergence-row columns rather than overwrite one another.
    const double area_a1 = 0.45 * chart_polygon_area( reconstruction_a.chart_vertices );
    const double area_a2 = 0.25 * chart_polygon_area( reconstruction_a.chart_vertices );
    const double area_b  = 0.3 * chart_polygon_area( reconstruction_b.chart_vertices );

    std::vector< CellOverlapRecord > overlaps( 3 );
    overlaps[0].target_cell     = a.cell;
    overlaps[0].source_cell_gid = 71;
    overlaps[0].overlap_area    = area_a1;
    overlaps[1].target_cell     = a.cell;
    overlaps[1].source_cell_gid = 71;
    overlaps[1].overlap_area    = area_a2;
    overlaps[2].target_cell     = a.cell;
    overlaps[2].source_cell_gid = 72;
    overlaps[2].overlap_area    = area_b;

    Eigen::SparseMatrix< double, Eigen::RowMajor > D;
    std::vector< int > target_cell_gids;
    CHECK_ERR(
        assemble_target_divergence_operator( &core, source_topology, target_topology, overlaps, D, target_cell_gids ) );
    CHECK_EQUAL( 1, static_cast< int >( target_cell_gids.size() ) );
    CHECK_EQUAL( 71, target_cell_gids[0] );
    CHECK_EQUAL( static_cast< int >( source_topology.edges().size() ), static_cast< int >( D.cols() ) );

    const Eigen::MatrixXd dense( D );
    for( int col = 0; col < dense.cols(); ++col )
    {
        const double expected = ( area_a1 + area_a2 ) * spherical_p0_coefficient( reconstruction_a, 0, col ) +
                                 area_b * spherical_p0_coefficient( reconstruction_b, 0, col );
        CHECK_REAL_EQUAL( expected, dense( 0, col ), 5.0e-13 );
    }
}

void test_target_divergence_operator_renormalizes_fully_covered_source_cells()
{
    // Overlap areas from a real intersection tile a fully covered source cell only to
    // ~1e-12 relative. The operator must then normalize by the summed overlap area so
    // every source cell contributes exactly its orientation (an interior edge's column
    // cancels), while a partly covered source cell keeps its genuine coverage deficit.
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    SphericalP0Reconstruction rec_a, rec_b;
    CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[0], topology, rec_a ) );
    CHECK_ERR( build_spherical_p0_reconstruction( &core, mesh.cells[1], topology, rec_b ) );
    const double area_a = std::fabs( chart_polygon_area( rec_a.chart_vertices ) );
    const double area_b = std::fabs( chart_polygon_area( rec_b.chart_vertices ) );

    // partial: 0 = both cells covered up to round-off; 1 = cell B half covered; 2 = cell B
    // short by 1e-9, a genuine (if tiny) deficit above the default tolerance that must be kept
    for( int partial = 0; partial < 3; ++partial )
    {
        const double deficit_b = partial == 1 ? 0.5 : ( partial == 2 ? 1.0e-9 : 3.0e-12 );
        const double cover_b   = 1.0 - deficit_b;
        std::vector< CellOverlapRecord > overlaps( 3 );
        overlaps[0].target_cell     = mesh.cells[0];
        overlaps[0].source_cell_gid = 71;
        overlaps[0].overlap_area    = 0.6 * area_a;
        overlaps[1].target_cell     = mesh.cells[1];
        overlaps[1].source_cell_gid = 71;
        overlaps[1].overlap_area    = 0.4 * area_a * ( 1.0 + 5.0e-12 );
        overlaps[2].target_cell     = mesh.cells[1];
        overlaps[2].source_cell_gid = 72;
        overlaps[2].overlap_area    = cover_b * area_b;

        Eigen::SparseMatrix< double, Eigen::RowMajor > D;
        std::vector< int > target_cell_gids;
        size_t normalized     = 0;
        double max_correction = -1.0;
        CHECK_ERR( assemble_target_divergence_operator( &core, topology, topology, overlaps, D, target_cell_gids,
                                                        1.0e-10, &normalized, &max_correction ) );
        // cell A (overlaps sum to 1 + 2e-12) is always normalized; cell B only at round-off
        CHECK_EQUAL( static_cast< size_t >( partial == 0 ? 2 : 1 ), normalized );
        CHECK_REAL_EQUAL( partial == 0 ? 3.0e-12 : 2.0e-12, max_correction, 1.0e-15 );
        // the default tolerance must behave the same (guards against loosening it)
        Eigen::SparseMatrix< double, Eigen::RowMajor > D_default;
        CHECK_ERR(
            assemble_target_divergence_operator( &core, topology, topology, overlaps, D_default, target_cell_gids ) );
        CHECK_REAL_EQUAL( 0.0, ( Eigen::MatrixXd( D_default ) - Eigen::MatrixXd( D ) ).cwiseAbs().maxCoeff(), 0.0 );
        const Eigen::MatrixXd dense( D );
        for( int col = 0; col < dense.cols(); ++col )
        {
            // full-cell integral of a source cell's divergence is its orientation on the edge
            const double kept_b   = partial == 0 ? 1.0 : cover_b;
            const double expected = area_a * spherical_p0_coefficient( rec_a, 0, col ) +
                                    kept_b * area_b * spherical_p0_coefficient( rec_b, 0, col );
            CHECK_REAL_EQUAL( expected, dense.col( col ).sum(), 1.0e-15 );
        }
    }
}

void test_closed_sphere_compatibility_mean_centers_divergence_residual()
{
    Eigen::VectorXd rhs( 4 );
    rhs << 1.0, 2.0, 3.0, 4.0;
    double residual = 0.0;
    CHECK_ERR( enforce_closed_sphere_compatibility( rhs, 1.0e-10, true, residual ) );
    CHECK_REAL_EQUAL( 10.0, residual, 1.0e-13 );
    CHECK_REAL_EQUAL( 0.0, rhs.sum(), 1.0e-13 );
    CHECK_REAL_EQUAL( -1.5, rhs( 0 ), 1.0e-13 );
    CHECK_REAL_EQUAL( 1.5, rhs( 3 ), 1.0e-13 );

    Eigen::VectorXd tolerant( 3 );
    tolerant << 1.0, -1.0, 1.0e-12;
    double tolerant_residual = 0.0;
    CHECK_ERR( enforce_closed_sphere_compatibility( tolerant, 1.0e-10, false, tolerant_residual ) );
    CHECK_REAL_EQUAL( 1.0e-12, tolerant_residual, 1.0e-13 );
    CHECK_REAL_EQUAL( 1.0e-12, tolerant( 2 ), 1.0e-13 );

    Eigen::VectorXd incompatible( 2 );
    incompatible << 1.0, 2.0;
    double incompatible_residual = 0.0;
    CHECK_EQUAL( MB_FAILURE,
                enforce_closed_sphere_compatibility( incompatible, 1.0e-10, false, incompatible_residual ) );
}

void test_hdiv_conforming_projection_enforces_divergence_constraint()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator op;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, op ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    CHECK_EQUAL( 7, static_cast< int >( op.A.cols() ) );

    Eigen::VectorXd raw_fluxes( 7 );
    raw_fluxes << 0.30, -0.20, 0.50, 0.10, -0.40, 0.25, 0.15;
    Eigen::VectorXd divergence_rhs( 2 );
    divergence_rhs << 0.05, -0.05;

    ConformingProjectionResult result;
    CHECK_ERR( solve_hdiv_conforming_projection( op, multiplicity, raw_fluxes, divergence_rhs, result ) );
    CHECK_EQUAL( 7, static_cast< int >( result.unique_edge_fluxes.size() ) );
    CHECK_EQUAL( 2, static_cast< int >( result.lambda.size() ) );
    CHECK_REAL_EQUAL( 0.0, result.max_divergence_residual, 5.0e-13 );

    const Eigen::MatrixXd dense_A( op.A );
    const Eigen::VectorXd divergence_after = dense_A * result.unique_edge_fluxes;
    for( int row = 0; row < 2; ++row ) CHECK_REAL_EQUAL( divergence_rhs( row ), divergence_after( row ), 5.0e-13 );
}

void test_hdiv_conforming_projection_leaves_already_stationary_flux_unchanged()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator op;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, op ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );

    // The solve's KKT stationarity condition is u + A^T*lambda == g (an unweighted
    // minimum-norm correction; edge_multiplicity is validated but not used to scale this
    // solve -- see solve_hdiv_conforming_projection's comment), so construct u0 so that
    // lambda == 0 already satisfies both KKT equations exactly: set g := u0 (stationarity
    // with lambda=0) and divergence_rhs := A*u0 (the constraint, already satisfied by u0
    // itself).
    Eigen::VectorXd u0( 7 );
    u0 << 0.12, -0.08, 0.33, -0.19, 0.27, -0.05, 0.21;
    const Eigen::VectorXd g = u0;
    const Eigen::MatrixXd dense_A( op.A );
    const Eigen::VectorXd divergence_rhs = dense_A * u0;

    ConformingProjectionResult result;
    CHECK_ERR( solve_hdiv_conforming_projection( op, multiplicity, g, divergence_rhs, result ) );
    CHECK_REAL_EQUAL( 0.0, result.max_divergence_residual, 5.0e-13 );
    CHECK_EQUAL( 2, static_cast< int >( result.lambda.size() ) );
    for( int i = 0; i < result.lambda.size(); ++i ) CHECK_REAL_EQUAL( 0.0, result.lambda( i ), 5.0e-13 );
    for( int i = 0; i < u0.size(); ++i ) CHECK_REAL_EQUAL( u0( i ), result.unique_edge_fluxes( i ), 5.0e-13 );
}

void test_hdiv_conforming_projection_rejects_mismatched_sizes_and_nonpositive_metric()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator op;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, op ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );

    Eigen::VectorXd raw_fluxes       = Eigen::VectorXd::Zero( 7 );
    Eigen::VectorXd divergence_rhs   = Eigen::VectorXd::Zero( 2 );
    ConformingProjectionResult result;

    Eigen::VectorXd wrong_length_fluxes = Eigen::VectorXd::Zero( 6 );
    CHECK_EQUAL( MB_FAILURE,
                solve_hdiv_conforming_projection( op, multiplicity, wrong_length_fluxes, divergence_rhs, result ) );

    Eigen::VectorXd wrong_length_rhs = Eigen::VectorXd::Zero( 3 );
    CHECK_EQUAL( MB_FAILURE,
                solve_hdiv_conforming_projection( op, multiplicity, raw_fluxes, wrong_length_rhs, result ) );

    Eigen::VectorXd nonpositive_metric = multiplicity;
    nonpositive_metric( 0 )            = 0.0;
    CHECK_EQUAL( MB_FAILURE,
                solve_hdiv_conforming_projection( op, nonpositive_metric, raw_fluxes, divergence_rhs, result ) );
}

/** Hand-built raw map (7 target edges x 3 source edges) and divergence
 * operator (2 target cells x 3 source edges) over an arbitrary source-edge
 * space, decoupled from any real source mesh. This exercises
 * `materialize_hdiv_conforming_map`'s linear-algebra contract -- that its
 * column-by-column factorized solve reproduces dense matrix application --
 * independent of the raw-map, incidence and divergence assembly (covered by their own
 * tests). */
void build_materialize_test_fixtures( const EdgeDofTopology& topology, RawUniqueEdgeMap& raw_map,
                                      Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator )
{
    raw_map.weights.resize( 7, 3 );
    std::vector< Eigen::Triplet< double > > raw_triplets;
    raw_triplets.push_back( Eigen::Triplet< double >( 0, 0, 1.0 ) );
    raw_triplets.push_back( Eigen::Triplet< double >( 1, 0, -0.5 ) );
    raw_triplets.push_back( Eigen::Triplet< double >( 2, 1, 0.8 ) );
    raw_triplets.push_back( Eigen::Triplet< double >( 3, 1, 0.2 ) );
    raw_triplets.push_back( Eigen::Triplet< double >( 4, 2, 1.2 ) );
    raw_triplets.push_back( Eigen::Triplet< double >( 5, 2, -0.3 ) );
    raw_triplets.push_back( Eigen::Triplet< double >( 6, 0, 0.4 ) );
    raw_map.weights.setFromTriplets( raw_triplets.begin(), raw_triplets.end() );
    raw_map.weights.makeCompressed();
    for( size_t i = 0; i < topology.edges().size(); ++i )
        raw_map.target_edge_gids.push_back( topology.edges()[i].global_id );
    raw_map.source_edge_gids.push_back( 901 );
    raw_map.source_edge_gids.push_back( 902 );
    raw_map.source_edge_gids.push_back( 903 );

    divergence_operator.resize( 2, 3 );
    std::vector< Eigen::Triplet< double > > divergence_triplets;
    divergence_triplets.push_back( Eigen::Triplet< double >( 0, 0, 0.6 ) );
    divergence_triplets.push_back( Eigen::Triplet< double >( 0, 1, -0.1 ) );
    divergence_triplets.push_back( Eigen::Triplet< double >( 1, 1, 0.3 ) );
    divergence_triplets.push_back( Eigen::Triplet< double >( 1, 2, -0.6 ) );
    divergence_operator.setFromTriplets( divergence_triplets.begin(), divergence_triplets.end() );
    divergence_operator.makeCompressed();
}

void test_materialized_conforming_map_matches_factorized_application()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );

    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );

    MaterializedConformingMap materialized;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, false, 5.0e-13, materialized ) );
    CHECK_EQUAL( 7, static_cast< int >( materialized.matrix.rows() ) );
    CHECK_EQUAL( 3, static_cast< int >( materialized.matrix.cols() ) );
    CHECK_EQUAL( static_cast< size_t >( raw_map.weights.nonZeros() ), materialized.raw_nonzeros );
    CHECK( materialized.corrected_nonzeros > 0 );
    CHECK( materialized.fill_ratio > 0.0 );
    CHECK( materialized.estimated_bytes > 0.0 );
    CHECK( materialized.assembly_seconds >= 0.0 );
    CHECK_EQUAL( raw_map.target_edge_gids.size(), materialized.target_edge_gids.size() );
    CHECK_EQUAL( raw_map.source_edge_gids.size(), materialized.source_edge_gids.size() );

    const Eigen::MatrixXd dense_Wc( materialized.matrix );
    const double test_vectors[3][3] = { { 1.0, 0.0, 0.0 }, { 0.3, -0.7, 1.1 }, { -0.4, 0.9, 0.2 } };
    for( int t = 0; t < 3; ++t )
    {
        Eigen::VectorXd u_s( 3 );
        u_s << test_vectors[t][0], test_vectors[t][1], test_vectors[t][2];
        const Eigen::VectorXd materialized_result = dense_Wc * u_s;

        const Eigen::VectorXd g = raw_map.weights * u_s;
        const Eigen::VectorXd b = divergence_operator * u_s;
        ConformingProjectionResult factorized;
        CHECK_ERR( solve_hdiv_conforming_projection( incidence, multiplicity, g, b, factorized ) );

        CHECK_EQUAL( 7, static_cast< int >( factorized.unique_edge_fluxes.size() ) );
        for( int row = 0; row < 7; ++row )
            CHECK_REAL_EQUAL( factorized.unique_edge_fluxes( row ), materialized_result( row ), 5.0e-13 );
    }
}

// The materialized map must equal the factorized solve column by column, including whatever
// compatibility projection applies. The two-quad mesh is open, so the per-component rule
// centers nothing here and the reference uses the un-projected right-hand side; the closed
// case is covered by test_closed_component_divergence_is_still_mean_centered.
void test_materialized_conforming_map_applies_component_compatibility_per_column()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );

    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );

    MaterializedConformingMap materialized;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, true, 5.0e-13, materialized ) );
    const Eigen::MatrixXd dense_Wc( materialized.matrix );

    Eigen::VectorXd u_s( 3 );
    u_s << 0.3, -0.7, 1.1;
    const Eigen::VectorXd materialized_result = dense_Wc * u_s;

    const Eigen::VectorXd g = raw_map.weights * u_s;
    Eigen::VectorXd b       = divergence_operator * u_s;
    GraphLaplacianSolver schur;
    CHECK_ERR( schur.factorize( incidence.A ) );
    CHECK_EQUAL( 0, schur.num_singular_components() );  // open mesh: nothing to center
    double singular_residual = 0.0, centering_offset = 0.0;
    const Eigen::VectorXd b_before = b;
    CHECK_ERR( project_singular_component_compatibility( b, schur, true, singular_residual, centering_offset ) );
    CHECK_REAL_EQUAL( 0.0, ( b - b_before ).cwiseAbs().maxCoeff(), 0.0 );
    CHECK_REAL_EQUAL( 0.0, singular_residual, 0.0 );
    CHECK_REAL_EQUAL( 0.0, centering_offset, 0.0 );
    ConformingProjectionResult factorized;
    CHECK_ERR( solve_hdiv_conforming_projection( incidence, multiplicity, g, b, factorized ) );

    for( int row = 0; row < 7; ++row )
        CHECK_REAL_EQUAL( factorized.unique_edge_fluxes( row ), materialized_result( row ), 5.0e-13 );
}

// Builds the self-map fixtures for a mesh used as both source and target: the raw transfer
// is the identity, and the divergence operator IS the incidence operator, because the
// divergence of a unit flux on edge e integrated over a cell is that cell's signed
// incidence with e. Any correction the conforming projection then applies is spurious.
void build_self_map_fixtures( const EdgeDofTopology& topology,
                              const TargetIncidenceOperator& incidence,
                              RawUniqueEdgeMap& raw_map,
                              Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator )
{
    const Eigen::Index n = incidence.A.cols();
    raw_map.weights.resize( n, n );
    raw_map.weights.setIdentity();
    raw_map.weights.makeCompressed();
    for( size_t i = 0; i < topology.edges().size(); ++i )
    {
        raw_map.target_edge_gids.push_back( topology.edges()[i].global_id );
        raw_map.source_edge_gids.push_back( topology.edges()[i].global_id );
    }
    divergence_operator = incidence.A;
    divergence_operator.makeCompressed();
}

// A self-map on an OPEN mesh must come out exactly the identity. The two-quad mesh has 7
// edges, 6 of them on the boundary with a single adjacent cell, so a boundary-edge column's
// divergence column legitimately sums to +-1: in an open domain a boundary edge is a real
// net source. Mean-centering such a column is required only on CLOSED components, where
// A*A^T is singular and the right-hand side must lie in its range. Applying it here injects
// a uniform fictitious source into every cell, so the Laplacian solve returns a global
// potential and the identity column fills in across the whole mesh (observed on a 29,591-cell
// regional ocean mesh: 1,253 boundary columns held 99.1% of the map's 111M entries).
void test_open_mesh_self_map_is_exact_identity()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );

    const Eigen::Index n = incidence.A.cols();
    CHECK_EQUAL( 7, static_cast< int >( n ) );
    int boundary_edges = 0;
    for( Eigen::Index e = 0; e < n; ++e )
        if( multiplicity( e ) == 1.0 ) ++boundary_edges;
    CHECK_EQUAL( 6, boundary_edges );

    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_self_map_fixtures( topology, incidence, raw_map, divergence_operator );

    // Both the lossless and the truncated path must reproduce the identity exactly.
    const double taus[2] = { 0.0, MIMETIC_DEFAULT_TRUNCATION_TOLERANCE };
    for( int k = 0; k < 2; ++k )
    {
        ConformingMapOptions options;
        options.apply_closed_sphere_projection = true;
        options.closed_sphere_tolerance        = 5.0e-13;
        options.relative_truncation_tolerance  = taus[k];
        MaterializedConformingMap materialized;
        CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                    incidence.target_cell_gids, options, materialized ) );
        const Eigen::MatrixXd dense( materialized.matrix );
        CHECK_REAL_EQUAL( 0.0, ( dense - Eigen::MatrixXd::Identity( n, n ) ).cwiseAbs().maxCoeff(), 5.0e-13 );
        // No singular component means nothing to center: no inconsistency, nothing spread.
        CHECK_REAL_EQUAL( 0.0, materialized.diagnostics.max_compatibility_residual, 0.0 );
        CHECK( materialized.diagnostics.max_conservation_residual <= 5.0e-13 );
    }
}

// Only fully covered target cells are constrained under partial coverage. Restricting the
// two-quad mesh to cell 71 must keep exact conservation on that cell, while the edges that
// belong to cell 72 alone receive no correction at all: their rows equal the raw transfer.
// The shared edge is corrected, since it bounds the constrained cell.
void test_restricted_constraints_conserve_kept_cells_only()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );
    const Eigen::MatrixXd full_A( incidence.A );
    const Eigen::MatrixXd full_D( divergence_operator );
    const std::vector< int > all_gids = incidence.target_cell_gids;
    CHECK_EQUAL( 2, static_cast< int >( all_gids.size() ) );

    std::vector< int > divergence_gids = incidence.target_cell_gids;
    std::set< int > keep;
    keep.insert( 71 );
    CHECK_ERR( restrict_conforming_constraints_to_cells( keep, incidence, divergence_operator, divergence_gids ) );
    CHECK_EQUAL( 1, static_cast< int >( incidence.A.rows() ) );
    CHECK_EQUAL( 1, static_cast< int >( divergence_operator.rows() ) );
    CHECK_EQUAL( 71, incidence.target_cell_gids[0] );
    CHECK_EQUAL( 71, divergence_gids[0] );
    const int kept_row = all_gids[0] == 71 ? 0 : 1, dropped_row = 1 - kept_row;

    for( int k = 0; k < 2; ++k )
    {
        ConformingMapOptions options;
        options.relative_truncation_tolerance = k == 0 ? 0.0 : MIMETIC_DEFAULT_TRUNCATION_TOLERANCE;
        MaterializedConformingMap materialized;
        CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                    divergence_gids, options, materialized ) );
        const Eigen::MatrixXd W( materialized.matrix );
        const Eigen::MatrixXd raw( raw_map.weights );
        const Eigen::RowVectorXd conserved = full_A.row( kept_row ) * W - full_D.row( kept_row );
        CHECK_REAL_EQUAL( 0.0, conserved.cwiseAbs().maxCoeff(), 5.0e-13 );
        for( int e = 0; e < 7; ++e )
            if( full_A( dropped_row, e ) != 0.0 && full_A( kept_row, e ) == 0.0 )
                CHECK_REAL_EQUAL( 0.0, ( W.row( e ) - raw.row( e ) ).cwiseAbs().maxCoeff(), 0.0 );
    }

    std::set< int > unknown;
    unknown.insert( 999 );
    CHECK_EQUAL( MB_FAILURE,
                 restrict_conforming_constraints_to_cells( unknown, incidence, divergence_operator, divergence_gids ) );
}

// Coastline restriction on the two-quad mesh: a no-flux source column disappears from the
// raw map and divergence operator, uncovered target edges leave the constraints and keep
// empty rows, a cell keeping one covered edge stays constrained, and a cell with none is
// dropped and counted as an island when it still has divergence entries.
void test_coastline_constraints_drop_rim_columns_and_uncovered_edges()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    TargetIncidenceOperator full_incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, full_incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    RawUniqueEdgeMap full_raw;
    Eigen::SparseMatrix< double, Eigen::RowMajor > full_divergence;
    build_materialize_test_fixtures( topology, full_raw, full_divergence );
    const Eigen::MatrixXd full_A( full_incidence.A );
    const int row_a = full_incidence.target_cell_gids[0] == 71 ? 0 : 1, row_b = 1 - row_a;

    std::vector< bool > no_flux( 3, false );
    no_flux[2] = true;
    for( int scenario = 0; scenario < 2; ++scenario )
    {
        // Edges of cell B only are uncovered; the shared edge is partly covered in scenario
        // 0 (B keeps it, so B stays constrained) and uncovered in scenario 1.
        std::vector< double > fractions( 7, 1.0 );
        for( int e = 0; e < 7; ++e )
        {
            if( full_A( row_b, e ) != 0.0 && full_A( row_a, e ) == 0.0 ) fractions[e] = 0.0;
            if( full_A( row_b, e ) != 0.0 && full_A( row_a, e ) != 0.0 ) fractions[e] = scenario == 0 ? 0.4 : 0.0;
        }
        RawUniqueEdgeMap raw_map                                       = full_raw;
        TargetIncidenceOperator incidence                              = full_incidence;
        Eigen::SparseMatrix< double, Eigen::RowMajor > divergence      = full_divergence;
        std::vector< int > divergence_gids                             = incidence.target_cell_gids;
        size_t islands                                                 = 99;
        CHECK_ERR( restrict_conforming_constraints_to_coastline( no_flux, fractions, raw_map, incidence, divergence,
                                                                 divergence_gids, islands ) );
        CHECK_REAL_EQUAL( 0.0, Eigen::MatrixXd( raw_map.weights ).col( 2 ).cwiseAbs().maxCoeff(), 0.0 );
        CHECK_REAL_EQUAL( 0.0, Eigen::MatrixXd( divergence ).col( 2 ).cwiseAbs().maxCoeff(), 0.0 );
        const Eigen::MatrixXd A( incidence.A );
        for( int e = 0; e < 7; ++e )
            if( fractions[e] == 0.0 ) CHECK_REAL_EQUAL( 0.0, A.col( e ).cwiseAbs().maxCoeff(), 0.0 );
        CHECK_EQUAL( scenario == 0 ? 2 : 1, static_cast< int >( incidence.target_cell_gids.size() ) );
        CHECK_EQUAL( (size_t)( scenario == 0 ? 0 : 1 ), islands );
        CHECK( incidence.target_cell_gids == divergence_gids );

        MaterializedConformingMap materialized;
        CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence, divergence_gids,
                                                    ConformingMapOptions(), materialized ) );
        const Eigen::MatrixXd W( materialized.matrix );
        CHECK_REAL_EQUAL( 0.0, ( A * W - Eigen::MatrixXd( divergence ) ).cwiseAbs().maxCoeff(), 5.0e-13 );
        CHECK_REAL_EQUAL( 0.0, W.col( 2 ).cwiseAbs().maxCoeff(), 0.0 );
        for( int e = 0; e < 7; ++e )
            if( fractions[e] == 0.0 )
                CHECK_REAL_EQUAL( 0.0, ( W.row( e ) - Eigen::MatrixXd( raw_map.weights ).row( e ) ).cwiseAbs().maxCoeff(),
                                  0.0 );
    }

    RawUniqueEdgeMap raw_map                                  = full_raw;
    TargetIncidenceOperator incidence                         = full_incidence;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence = full_divergence;
    std::vector< int > divergence_gids                        = incidence.target_cell_gids;
    size_t islands                                            = 0;
    CHECK_EQUAL( MB_FAILURE, restrict_conforming_constraints_to_coastline( std::vector< bool >( 2, false ),
                                                                           std::vector< double >( 7, 1.0 ), raw_map,
                                                                           incidence, divergence, divergence_gids,
                                                                           islands ) );
    CHECK_EQUAL( MB_FAILURE, restrict_conforming_constraints_to_coastline( no_flux, std::vector< double >( 6, 1.0 ),
                                                                           raw_map, incidence, divergence,
                                                                           divergence_gids, islands ) );
}

void test_materialized_conforming_map_rejects_incompatible_operators()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );

    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );

    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );
    MaterializedConformingMap materialized;

    RawUniqueEdgeMap wrong_row_count_map  = raw_map;
    wrong_row_count_map.weights.resize( 6, 3 );
    wrong_row_count_map.weights.setZero();
    CHECK_EQUAL( MB_FAILURE,
                materialize_hdiv_conforming_map( wrong_row_count_map, incidence, multiplicity, divergence_operator,
                                                 incidence.target_cell_gids, false, 5.0e-13, materialized ) );

    Eigen::SparseMatrix< double, Eigen::RowMajor > wrong_col_divergence( 2, 2 );
    CHECK_EQUAL( MB_FAILURE,
                materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, wrong_col_divergence,
                                                 incidence.target_cell_gids, false, 5.0e-13, materialized ) );

    Eigen::SparseMatrix< double, Eigen::RowMajor > wrong_row_divergence( 3, 3 );
    CHECK_EQUAL( MB_FAILURE,
                materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, wrong_row_divergence,
                                                 incidence.target_cell_gids, false, 5.0e-13, materialized ) );

    std::vector< int > reordered_gids = incidence.target_cell_gids;
    std::reverse( reordered_gids.begin(), reordered_gids.end() );
    CHECK_EQUAL( MB_FAILURE,
                materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                 reordered_gids, false, 5.0e-13, materialized ) );
}

// ---- hand-built incidence fixtures for GraphLaplacianSolver (no geometry needed) ----
typedef Eigen::SparseMatrix< double, Eigen::RowMajor > RowSparse;

// Closed tetrahedron surface: 4 triangular cells, 6 edges, consistently oriented.
// Vertices 0..3; edges (lowGID->highGID): e0=01 e1=02 e2=03 e3=12 e4=13 e5=23.
// Cell traversal orders (outward CCW): c0=(0,1,2) c1=(0,3,1) c2=(0,2,3) c3=(1,3,2).
// Sign = +1 if the cell traverses the edge low->high, -1 otherwise.
RowSparse tetrahedron_incidence()
{
    std::vector< Eigen::Triplet< double > > t;
    t.push_back( Eigen::Triplet< double >( 0, 0, 1 ) );
    t.push_back( Eigen::Triplet< double >( 0, 3, 1 ) );
    t.push_back( Eigen::Triplet< double >( 0, 1, -1 ) );  // c0: 0->1, 1->2, 2->0
    t.push_back( Eigen::Triplet< double >( 1, 2, 1 ) );
    t.push_back( Eigen::Triplet< double >( 1, 4, -1 ) );
    t.push_back( Eigen::Triplet< double >( 1, 0, -1 ) );  // c1: 0->3, 3->1, 1->0
    t.push_back( Eigen::Triplet< double >( 2, 1, 1 ) );
    t.push_back( Eigen::Triplet< double >( 2, 5, 1 ) );
    t.push_back( Eigen::Triplet< double >( 2, 2, -1 ) );  // c2: 0->2, 2->3, 3->0
    t.push_back( Eigen::Triplet< double >( 3, 4, 1 ) );
    t.push_back( Eigen::Triplet< double >( 3, 5, -1 ) );
    t.push_back( Eigen::Triplet< double >( 3, 3, -1 ) );  // c3: 1->3, 3->2, 2->1
    RowSparse A( 4, 6 );
    A.setFromTriplets( t.begin(), t.end() );
    return A;
}

// Open strip of two quads sharing one edge: 2 cells, 7 edges (boundary edges have one cell).
RowSparse open_two_quad_incidence()
{
    std::vector< Eigen::Triplet< double > > t;
    for( int e = 0; e < 4; ++e ) t.push_back( Eigen::Triplet< double >( 0, e, ( e % 2 ) ? -1.0 : 1.0 ) );
    t.push_back( Eigen::Triplet< double >( 1, 3, 1 ) );  // shared edge, opposite sign to cell 0's -1
    for( int e = 4; e < 7; ++e ) t.push_back( Eigen::Triplet< double >( 1, e, ( e % 2 ) ? 1.0 : -1.0 ) );
    RowSparse A( 2, 7 );
    A.setFromTriplets( t.begin(), t.end() );
    return A;
}

// Block-diagonal: two disjoint closed tetrahedra (8 cells, 12 edges).
RowSparse two_tetrahedra_incidence()
{
    RowSparse T = tetrahedron_incidence();
    std::vector< Eigen::Triplet< double > > t;
    for( int k = 0; k < T.outerSize(); ++k )
        for( RowSparse::InnerIterator it( T, k ); it; ++it )
        {
            t.push_back( Eigen::Triplet< double >( (int)it.row(), (int)it.col(), it.value() ) );
            t.push_back( Eigen::Triplet< double >( (int)it.row() + 4, (int)it.col() + 6, it.value() ) );
        }
    RowSparse A( 8, 12 );
    A.setFromTriplets( t.begin(), t.end() );
    return A;
}

Eigen::VectorXd minimum_norm_dense_solve( const RowSparse& A, const Eigen::VectorXd& r )
{
    const Eigen::MatrixXd Ad( A );
    const Eigen::MatrixXd K = Ad * Ad.transpose();
    return K.completeOrthogonalDecomposition().solve( r );
}

// Centering must still happen on CLOSED components. A tetrahedron surface is closed (every
// edge has two cells), so A*A^T is singular and an inconsistent right-hand side is not
// solvable as given. Perturbing one divergence column to sum to delta mimics the
// intersection undercoverage seen at coarse cubed-sphere levels: centering spreads delta/4
// over the four cells, the map is still produced rather than failing the patch feasibility
// check, and both the inconsistency and the spread offset are reported.
void test_closed_component_divergence_is_still_mean_centered()
{
    const double delta = 0.25;
    TargetIncidenceOperator incidence;
    incidence.A = tetrahedron_incidence();
    for( int c = 0; c < 4; ++c ) incidence.target_cell_gids.push_back( c + 1 );
    const Eigen::VectorXd multiplicity = Eigen::VectorXd::Constant( 6, 2.0 );

    RawUniqueEdgeMap raw_map;
    raw_map.weights.resize( 6, 6 );
    raw_map.weights.setIdentity();
    raw_map.weights.makeCompressed();
    for( int i = 0; i < 6; ++i )
    {
        raw_map.target_edge_gids.push_back( i + 1 );
        raw_map.source_edge_gids.push_back( i + 1 );
    }
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator = incidence.A;
    divergence_operator.coeffRef( 0, 0 ) += delta;  // column 0 now sums to delta, not 0
    divergence_operator.makeCompressed();

    ConformingMapOptions options;
    options.apply_closed_sphere_projection = true;
    options.closed_sphere_tolerance        = 5.0e-13;
    options.relative_truncation_tolerance  = MIMETIC_DEFAULT_TRUNCATION_TOLERANCE;
    MaterializedConformingMap materialized;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, options, materialized ) );
    CHECK_REAL_EQUAL( delta, materialized.diagnostics.max_compatibility_residual, 1.0e-13 );
    CHECK_REAL_EQUAL( delta / 4.0, materialized.diagnostics.max_conservation_residual, 1.0e-13 );
}

void test_graph_laplacian_solver_closed_component_matches_minimum_norm()
{
    const RowSparse A = tetrahedron_incidence();
    GraphLaplacianSolver solver;
    CHECK_ERR( solver.factorize( A ) );
    CHECK_EQUAL( 4, (int)solver.size() );
    CHECK_EQUAL( 1, solver.num_components() );
    CHECK_EQUAL( 1, solver.num_singular_components() );
    CHECK( solver.factor_nonzeros() > 0 );

    Eigen::VectorXd r( 4 );
    r << 0.3, -0.1, 0.5, -0.7;  // consistent (sums to 0)
    Eigen::VectorXd x;
    CHECK_ERR( solver.solve( r, x ) );
    const Eigen::VectorXd x_ref = minimum_norm_dense_solve( A, r );
    for( int i = 0; i < 4; ++i ) CHECK_REAL_EQUAL( x_ref( i ), x( i ), 5.0e-13 );

    Eigen::VectorXd r_bad = r;
    r_bad.array() += 0.37;  // inconsistent: COD least-squares, we deflate
    CHECK_ERR( solver.solve( r_bad, x ) );
    const Eigen::VectorXd x_ref_bad = minimum_norm_dense_solve( A, r_bad );
    const Eigen::VectorXd diff      = A.transpose() * ( x - x_ref_bad );
    for( int i = 0; i < 6; ++i ) CHECK_REAL_EQUAL( 0.0, diff( i ), 5.0e-13 );
    for( int i = 0; i < 4; ++i ) CHECK_REAL_EQUAL( x_ref_bad( i ), x( i ), 5.0e-13 );
}

void test_graph_laplacian_solver_open_component_is_nonsingular()
{
    const RowSparse A = open_two_quad_incidence();
    GraphLaplacianSolver solver;
    CHECK_ERR( solver.factorize( A ) );
    CHECK_EQUAL( 1, solver.num_components() );
    CHECK_EQUAL( 0, solver.num_singular_components() );
    Eigen::VectorXd r( 2 );
    r << 0.25, 0.4;  // need not sum to zero on an open mesh
    Eigen::VectorXd x;
    CHECK_ERR( solver.solve( r, x ) );
    const Eigen::VectorXd Kx = A * ( A.transpose() * x );
    for( int i = 0; i < 2; ++i ) CHECK_REAL_EQUAL( r( i ), Kx( i ), 5.0e-13 );
}

void test_graph_laplacian_solver_two_components_pinned_independently()
{
    const RowSparse A = two_tetrahedra_incidence();
    GraphLaplacianSolver solver;
    CHECK_ERR( solver.factorize( A ) );
    CHECK_EQUAL( 2, solver.num_components() );
    CHECK_EQUAL( 2, solver.num_singular_components() );
    CHECK_EQUAL( solver.component_of_cell()[0], solver.component_of_cell()[3] );
    CHECK( solver.component_of_cell()[0] != solver.component_of_cell()[4] );

    Eigen::VectorXd r( 8 );
    r << 0.3, -0.1, 0.5, -0.7, 1.0, 2.0, -1.5, -1.5;
    r( 4 ) += 0.2;  // make the second component inconsistent only
    Eigen::VectorXd x;
    CHECK_ERR( solver.solve( r, x ) );
    const Eigen::VectorXd x_ref = minimum_norm_dense_solve( A, r );
    for( int i = 0; i < 8; ++i ) CHECK_REAL_EQUAL( x_ref( i ), x( i ), 5.0e-13 );
}

void test_graph_laplacian_solver_rejects_inconsistent_orientation()
{
    RowSparse A = tetrahedron_incidence();
    // Flip every sign of cell 3 -> its edges now carry equal signs with their neighbours.
    for( RowSparse::InnerIterator it( A, 3 ); it; ++it ) it.valueRef() = -it.value();
    GraphLaplacianSolver solver;
    CHECK_EQUAL( MB_FAILURE, solver.factorize( A ) );
}

void test_graph_laplacian_solver_rejects_size_mismatch()
{
    const RowSparse A = tetrahedron_incidence();
    GraphLaplacianSolver solver;
    CHECK_ERR( solver.factorize( A ) );
    Eigen::VectorXd r( 3 ), x;
    r.setZero();
    CHECK_EQUAL( MB_FAILURE, solver.solve( r, x ) );
}

void test_hdiv_conforming_projection_closed_mesh_matches_dense_minimum_norm()
{
    const RowSparse A = tetrahedron_incidence();
    TargetIncidenceOperator op;
    op.A = A;
    op.target_cell_gids.assign( 4, 0 );
    for( int i = 0; i < 4; ++i ) op.target_cell_gids[i] = i + 1;
    const Eigen::VectorXd multiplicity = Eigen::VectorXd::Constant( 6, 2.0 );
    Eigen::VectorXd g( 6 ), b( 4 );
    g << 0.3, -0.2, 0.5, 0.1, -0.4, 0.25;
    b << 0.05, -0.02, -0.01, -0.02;  // sums to zero
    ConformingProjectionResult result;
    CHECK_ERR( solve_hdiv_conforming_projection( op, multiplicity, g, b, result ) );
    const Eigen::MatrixXd Ad( A );
    const Eigen::MatrixXd K          = Ad * Ad.transpose();
    const Eigen::VectorXd lambda_ref = K.completeOrthogonalDecomposition().solve( Ad * g - b );
    const Eigen::VectorXd w_ref      = g - Ad.transpose() * lambda_ref;
    for( int i = 0; i < 4; ++i ) CHECK_REAL_EQUAL( lambda_ref( i ), result.lambda( i ), 5.0e-13 );
    for( int i = 0; i < 6; ++i ) CHECK_REAL_EQUAL( w_ref( i ), result.unique_edge_fluxes( i ), 5.0e-13 );
    CHECK_REAL_EQUAL( 0.0, result.max_divergence_residual, 5.0e-13 );
}

void test_materialized_conforming_map_options_overload_lossless_matches_legacy()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );

    MaterializedConformingMap legacy, with_options;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, false, 5.0e-13, legacy ) );
    ConformingMapOptions options;
    options.apply_closed_sphere_projection = false;
    options.closed_sphere_tolerance        = 5.0e-13;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, options, with_options ) );
    const Eigen::MatrixXd a( legacy.matrix ), b( with_options.matrix );
    CHECK_EQUAL( (int)a.rows(), (int)b.rows() );
    for( int i = 0; i < a.rows(); ++i )
        for( int j = 0; j < a.cols(); ++j ) CHECK_REAL_EQUAL( a( i, j ), b( i, j ), 5.0e-13 );
    CHECK_REAL_EQUAL( 0.0, with_options.diagnostics.relative_truncation_tolerance, 0.0 );
    CHECK_REAL_EQUAL( 0.0, with_options.diagnostics.max_truncation_drop, 0.0 );
    CHECK_REAL_EQUAL( 0.0, with_options.diagnostics.max_reprojection_correction, 0.0 );
    CHECK( with_options.diagnostics.max_conservation_residual <= 5.0e-13 );
    CHECK( with_options.diagnostics.schur_factor_nonzeros > 0 );
    CHECK_EQUAL( 1, with_options.diagnostics.schur_components );
    CHECK( with_options.diagnostics.max_entries_per_column >= with_options.diagnostics.min_entries_per_column );
}

void test_materialized_conforming_map_rejects_invalid_truncation_tolerance()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );
    MaterializedConformingMap out;
    ConformingMapOptions options;
    options.relative_truncation_tolerance = -1.0e-3;
    CHECK_EQUAL( MB_FAILURE, materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                              incidence.target_cell_gids, options, out ) );
    options.relative_truncation_tolerance = 1.0;
    CHECK_EQUAL( MB_FAILURE, materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                              incidence.target_cell_gids, options, out ) );
}

// Closed periodic N x N quad grid. Cell (i,j) -> row i*N+j. Horizontal edge h(i,j) sits
// between cells (i,j) and (i,j+1 mod N) and has index i*N+j; vertical edge v(i,j) sits
// between cells (i,j) and (i+1 mod N, j) and has index N*N + i*N+j. Each cell takes +1 on
// its right/bottom edges and -1 on its left/top edges, so every edge has opposite signs
// in its two cells (A^T 1 == 0 exactly).
RowSparse torus_incidence( int N )
{
    std::vector< Eigen::Triplet< double > > t;
    for( int i = 0; i < N; ++i )
        for( int j = 0; j < N; ++j )
        {
            const int cell = i * N + j;
            t.push_back( Eigen::Triplet< double >( cell, i * N + j, 1.0 ) );                              // right
            t.push_back( Eigen::Triplet< double >( cell, i * N + ( j + N - 1 ) % N, -1.0 ) );             // left
            t.push_back( Eigen::Triplet< double >( cell, N * N + i * N + j, 1.0 ) );                      // bottom
            t.push_back( Eigen::Triplet< double >( cell, N * N + ( ( i + N - 1 ) % N ) * N + j, -1.0 ) );  // top
        }
    RowSparse A( N * N, 2 * N * N );
    A.setFromTriplets( t.begin(), t.end() );
    return A;
}

// Three synthetic "source edge" columns on the N=8 torus: raw flux concentrated on a few
// edges near cells 0/1 (plus one tiny far-field entry per column) and a dipole divergence
// on two adjacent cells, so the corrected columns have a localized core and a decaying tail.
void build_torus_materialize_fixtures( RawUniqueEdgeMap& raw_map,
                                       Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence )
{
    const int N = 8, E = 2 * N * N, C = N * N;
    raw_map.target_edge_gids.clear();
    raw_map.source_edge_gids.clear();
    for( int i = 0; i < E; ++i ) raw_map.target_edge_gids.push_back( i + 1 );
    for( int j = 0; j < 3; ++j ) raw_map.source_edge_gids.push_back( j + 1 );
    std::vector< Eigen::Triplet< double > > g, d;
    g.push_back( Eigen::Triplet< double >( 0, 0, 1.0 ) );
    g.push_back( Eigen::Triplet< double >( N * N + 0, 0, 0.3 ) );
    g.push_back( Eigen::Triplet< double >( 5 * N + 5, 0, 1.0e-6 ) );
    g.push_back( Eigen::Triplet< double >( 1, 1, 0.7 ) );
    g.push_back( Eigen::Triplet< double >( N * N + 1, 1, -0.3 ) );
    g.push_back( Eigen::Triplet< double >( N * N + 6 * N + 2, 1, 2.0e-6 ) );
    g.push_back( Eigen::Triplet< double >( 2 * N + 2, 2, 0.9 ) );
    g.push_back( Eigen::Triplet< double >( N * N + 2 * N + 2, 2, 3.0e-6 ) );
    d.push_back( Eigen::Triplet< double >( 0, 0, 0.4 ) );
    d.push_back( Eigen::Triplet< double >( 1, 0, -0.4 ) );
    d.push_back( Eigen::Triplet< double >( 1, 1, 0.2 ) );
    d.push_back( Eigen::Triplet< double >( N + 1, 1, -0.2 ) );
    d.push_back( Eigen::Triplet< double >( 2 * N + 2, 2, 0.5 ) );
    d.push_back( Eigen::Triplet< double >( 2 * N + 3, 2, -0.5 ) );
    raw_map.weights.resize( E, 3 );
    raw_map.weights.setFromTriplets( g.begin(), g.end() );
    divergence.resize( C, 3 );
    divergence.setFromTriplets( d.begin(), d.end() );
}

void torus_incidence_operator( TargetIncidenceOperator& incidence, Eigen::VectorXd& multiplicity )
{
    const int N = 8;
    incidence.A = torus_incidence( N );
    incidence.target_cell_gids.clear();
    for( int i = 0; i < N * N; ++i ) incidence.target_cell_gids.push_back( i + 1 );
    multiplicity = Eigen::VectorXd::Constant( 2 * N * N, 2.0 );
}

void test_truncated_conforming_map_conserves_exactly_and_reports_drop()
{
    TargetIncidenceOperator incidence;
    Eigen::VectorXd multiplicity;
    torus_incidence_operator( incidence, multiplicity );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence;
    build_torus_materialize_fixtures( raw_map, divergence );

    ConformingMapOptions lossless, truncated;
    lossless.apply_closed_sphere_projection = truncated.apply_closed_sphere_projection = true;
    truncated.relative_truncation_tolerance                                             = 1.0e-2;
    MaterializedConformingMap exact, approx;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence,
                                                incidence.target_cell_gids, lossless, exact ) );
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence,
                                                incidence.target_cell_gids, truncated, approx ) );

    CHECK( approx.matrix.nonZeros() < exact.matrix.nonZeros() );
    CHECK( approx.diagnostics.max_truncation_drop > 0.0 );
    CHECK( approx.diagnostics.max_truncation_drop < 1.0e-1 );
    CHECK( approx.diagnostics.max_conservation_residual <= 1.0e-12 );
    const Eigen::MatrixXd Wc( approx.matrix ), Ad( incidence.A ), Dd( divergence );
    const Eigen::MatrixXd residual = Ad * Wc - Dd;  // per column: A w' - b, b already sums to 0 per column
    for( int j = 0; j < 3; ++j )
        for( int c = 0; c < Ad.rows(); ++c ) CHECK_REAL_EQUAL( 0.0, residual( c, j ), 1.0e-12 );
    // kept support contains every edge of every cell with b != 0
    for( int j = 0; j < 3; ++j )
        for( int c = 0; c < Ad.rows(); ++c )
            if( Dd( c, j ) != 0.0 )
                for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( incidence.A, c ); it; ++it )
                    CHECK( approx.matrix.coeff( it.col(), j ) != 0.0 || exact.matrix.coeff( it.col(), j ) == 0.0 );
    // truncation error is small relative to the lossless map. Measured on this exact
    // fixture with a dense reference (N=8, tau=1e-2): 31-90 of 128 entries dropped per
    // column, relative L2 drop 2.4%-4.3% before re-projection; 0.15 leaves margin.
    const Eigen::MatrixXd We( exact.matrix );
    CHECK( ( Wc - We ).norm() / We.norm() < 1.5e-1 );
}

void test_truncated_conforming_map_diagnostics_monotone_in_tau()
{
    TargetIncidenceOperator incidence;
    Eigen::VectorXd multiplicity;
    torus_incidence_operator( incidence, multiplicity );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence;
    build_torus_materialize_fixtures( raw_map, divergence );
    const double taus[3] = { 1.0e-3, 1.0e-2, 1.0e-1 };
    double previous_drop = -1.0;
    size_t previous_nnz  = static_cast< size_t >( 1 ) << 30;
    for( int k = 0; k < 3; ++k )
    {
        ConformingMapOptions options;
        options.relative_truncation_tolerance = taus[k];
        MaterializedConformingMap out;
        CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence,
                                                    incidence.target_cell_gids, options, out ) );
        CHECK( out.diagnostics.max_truncation_drop >= previous_drop );
        CHECK( static_cast< size_t >( out.matrix.nonZeros() ) <= previous_nnz );
        CHECK( out.diagnostics.max_conservation_residual <= 1.0e-12 );
        previous_drop = out.diagnostics.max_truncation_drop;
        previous_nnz  = static_cast< size_t >( out.matrix.nonZeros() );
    }
}

void test_truncated_conforming_map_rejects_infeasible_patch()
{
    // apply_closed_sphere_projection = false and a divergence column that does NOT sum to
    // zero: the kept patch's constraint sum is nonzero, so re-projection must refuse rather
    // than silently deflate it away.
    Core core;  // initializes MOAB's error handler so the rejection message is printed
    TargetIncidenceOperator incidence;
    Eigen::VectorXd multiplicity;
    torus_incidence_operator( incidence, multiplicity );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence;
    build_torus_materialize_fixtures( raw_map, divergence );
    divergence.coeffRef( 0, 0 ) = 0.45;  // column 0 now sums to +0.05
    ConformingMapOptions options;
    options.apply_closed_sphere_projection = false;
    options.closed_sphere_tolerance        = 1.0e-12;
    options.relative_truncation_tolerance  = 1.0e-2;
    MaterializedConformingMap out;
    CHECK_EQUAL( MB_FAILURE, materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence,
                                                              incidence.target_cell_gids, options, out ) );
}

void test_truncated_conforming_map_absorbs_roundoff_patch_inconsistency()
{
    // A divergence column whose entries miss exact cancellation at round-off level (as
    // overlap areas from a real intersection do). Closed-sphere centering spreads the
    // global sum over all 64 cells, so a truncated patch that does not cover every cell
    // keeps a round-off-sized leftover; with default options it must be absorbed (and
    // reported), not rejected.
    TargetIncidenceOperator incidence;
    Eigen::VectorXd multiplicity;
    torus_incidence_operator( incidence, multiplicity );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence;
    build_torus_materialize_fixtures( raw_map, divergence );
    const double inconsistency  = 4.0e-11;  // ~5e-11 relative to the column's sum |b| = 0.8
    divergence.coeffRef( 0, 0 ) = 0.4 + inconsistency;
    ConformingMapOptions options;
    options.relative_truncation_tolerance = 1.0e-1;
    MaterializedConformingMap out;
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence,
                                                incidence.target_cell_gids, options, out ) );
    CHECK( out.diagnostics.max_conservation_residual <= inconsistency );
    CHECK( out.diagnostics.max_compatibility_residual >= 0.99 * inconsistency );
    // conservation against the uncentered column: A w' - b sums to -inconsistency and
    // is spread over the cells, so no single cell is off by more than the inconsistency
    const Eigen::MatrixXd residual =
        Eigen::MatrixXd( incidence.A ) * Eigen::MatrixXd( out.matrix ) - Eigen::MatrixXd( divergence );
    CHECK_REAL_EQUAL( -inconsistency, residual.col( 0 ).sum(), 1.0e-15 );
    CHECK( residual.col( 0 ).cwiseAbs().maxCoeff() <= inconsistency );
}

#ifdef MOAB_HAVE_OPENMP
void test_materialized_conforming_map_is_thread_count_independent()
{
    Core core;
    TwoQuadMesh mesh;
    CHECK_ERR( make_two_quad_mesh( &core, mesh ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    TargetIncidenceOperator incidence;
    CHECK_ERR( assemble_target_incidence_operator( &core, topology, incidence ) );
    Eigen::VectorXd multiplicity;
    CHECK_ERR( assemble_edge_multiplicity_metric( topology, multiplicity ) );
    RawUniqueEdgeMap raw_map;
    Eigen::SparseMatrix< double, Eigen::RowMajor > divergence_operator;
    build_materialize_test_fixtures( topology, raw_map, divergence_operator );
    ConformingMapOptions options;
    options.apply_closed_sphere_projection = false;
    options.closed_sphere_tolerance        = 5.0e-13;
    const int saved = omp_get_max_threads();
    MaterializedConformingMap one, four;
    omp_set_num_threads( 1 );
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, options, one ) );
    omp_set_num_threads( 4 );
    CHECK_ERR( materialize_hdiv_conforming_map( raw_map, incidence, multiplicity, divergence_operator,
                                                incidence.target_cell_gids, options, four ) );
    omp_set_num_threads( saved );
    CHECK_EQUAL( (int)one.matrix.nonZeros(), (int)four.matrix.nonZeros() );
    CHECK( 0 == std::memcmp( one.matrix.valuePtr(), four.matrix.valuePtr(),
                             sizeof( double ) * static_cast< size_t >( one.matrix.nonZeros() ) ) );
    CHECK( 0 == std::memcmp( one.matrix.innerIndexPtr(), four.matrix.innerIndexPtr(),
                             sizeof( int ) * static_cast< size_t >( one.matrix.nonZeros() ) ) );
}
#endif
#endif

void check_invalid_tag_schema( Core& core,
                               const TwoTriangleMesh& mesh,
                               const char* edge_tag_name,
                               const char* vertex_tag_name )
{
    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set, edge_tag_name, vertex_tag_name ) );
    std::string error;
    CHECK_ERR( core.get_last_error( error ) );
    CHECK( error.find( "scalar integer tag" ) != std::string::npos );
}

void test_deterministic_topology_and_incidence()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );

    EdgeDofTopology topology;
    CHECK_ERR( topology.build( &core, mesh.set ) );
    CHECK_EQUAL( (size_t)5, topology.edges().size() );
    CHECK_EQUAL( (size_t)6, topology.incidences().size() );

    for( size_t i = 1; i < topology.edges().size(); ++i )
        CHECK( topology.edges()[i - 1].global_id < topology.edges()[i].global_id );

    const EdgeDof* shared = find_edge( topology, 20, 40 );
    CHECK( shared != NULL );
    CHECK_EQUAL( mesh.vertices[2], shared->low_vertex );
    CHECK_EQUAL( mesh.vertices[1], shared->high_vertex );

    int first_sign                                    = 0;
    int second_sign                                   = 0;
    const std::vector< CellEdgeIncidence >& incidence = topology.incidences();
    for( std::vector< CellEdgeIncidence >::const_iterator it = incidence.begin(); it != incidence.end(); ++it )
    {
        if( it->edge_global_id != shared->global_id ) continue;
        if( it->cell == mesh.cells[0] ) first_sign = it->orientation;
        if( it->cell == mesh.cells[1] ) second_sign = it->orientation;
    }
    CHECK_EQUAL( -1, first_sign );
    CHECK_EQUAL( 1, second_sign );
}

void test_topology_rejects_invalid_ids_and_connectivity()
{
    {
        Core core;
        TwoTriangleMesh mesh;
        CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
        EdgeDofTopology topology;
        CHECK_EQUAL( MB_TAG_NOT_FOUND, topology.build( &core, mesh.set, "NO_EDGE_IDS" ) );
    }
    {
        Core core;
        TwoTriangleMesh mesh;
        CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
        CHECK_ERR( assign_ids( &core, mesh ) );
        const int invalid = -2;
        Tag gid           = core.globalId_tag();
        EntityHandle edge = mesh.edges.front();
        CHECK_ERR( core.tag_set_data( gid, &edge, 1, &invalid ) );
        EdgeDofTopology topology;
        CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
    }
    {
        Core core;
        TwoTriangleMesh mesh;
        CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
        CHECK_ERR( assign_ids( &core, mesh ) );
        Tag gid                    = core.globalId_tag();
        EntityHandle edge_pair[2]  = { mesh.edges[0], mesh.edges[1] };
        const int duplicate_ids[2] = { 77, 77 };
        CHECK_ERR( core.tag_set_data( gid, edge_pair, 2, duplicate_ids ) );
        EdgeDofTopology topology;
        CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
    }
    {
        Core core;
        TwoTriangleMesh mesh;
        CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
        CHECK_ERR( assign_ids( &core, mesh ) );
        Tag gid                    = core.globalId_tag();
        const int duplicate_ids[2] = { 12, 12 };
        CHECK_ERR( core.tag_set_data( gid, mesh.vertices, 2, duplicate_ids ) );
        EdgeDofTopology topology;
        CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
    }
    {
        Core core;
        TwoTriangleMesh mesh;
        CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
        CHECK_ERR( assign_ids( &core, mesh ) );
        EntityHandle duplicate_conn[2] = { mesh.vertices[0], mesh.vertices[0] };
        CHECK_ERR( core.set_connectivity( mesh.edges.front(), duplicate_conn, 2 ) );
        EdgeDofTopology topology;
        CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
    }
}

void test_topology_rejects_wrong_type_edge_id_tag()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );
    double default_value = 1.0;
    Tag tag;
    CHECK_ERR(
        core.tag_get_handle( "DOUBLE_EDGE_ID", 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT, &default_value ) );
    check_invalid_tag_schema( core, mesh, "DOUBLE_EDGE_ID", "GLOBAL_ID" );
}

void test_topology_rejects_wrong_length_edge_id_tag()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );
    const int default_value[2] = { 1, 2 };
    Tag tag;
    CHECK_ERR(
        core.tag_get_handle( "VECTOR_EDGE_ID", 2, MB_TYPE_INTEGER, tag, MB_TAG_DENSE | MB_TAG_CREAT, default_value ) );
    check_invalid_tag_schema( core, mesh, "VECTOR_EDGE_ID", "GLOBAL_ID" );
}

void test_topology_rejects_wrong_type_vertex_id_tag()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );
    double default_value = 1.0;
    Tag tag;
    CHECK_ERR( core.tag_get_handle( "DOUBLE_VERTEX_ID", 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_value ) );
    check_invalid_tag_schema( core, mesh, "GLOBAL_ID", "DOUBLE_VERTEX_ID" );
}

void test_topology_rejects_wrong_length_vertex_id_tag()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );
    const int default_value[2] = { 1, 2 };
    Tag tag;
    CHECK_ERR( core.tag_get_handle( "VECTOR_VERTEX_ID", 2, MB_TYPE_INTEGER, tag, MB_TAG_DENSE | MB_TAG_CREAT,
                                    default_value ) );
    check_invalid_tag_schema( core, mesh, "GLOBAL_ID", "VECTOR_VERTEX_ID" );
}

void test_topology_rejects_missing_explicit_edge()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );
    const EntityHandle omitted = mesh.edges.front();
    CHECK_ERR( core.remove_entities( mesh.set, &omitted, 1 ) );

    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
}

void test_topology_rejects_nonpositive_endpoint_gid()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );
    const int invalid = 0;
    Tag gid           = core.globalId_tag();
    CHECK_ERR( core.tag_set_data( gid, mesh.vertices, 1, &invalid ) );

    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
}

void test_topology_rejects_duplicate_endpoint_gid_pair()
{
    Core core;
    TwoTriangleMesh mesh;
    CHECK_ERR( make_two_triangle_mesh( &core, mesh ) );
    CHECK_ERR( assign_ids( &core, mesh ) );

    const EntityHandle* conn = NULL;
    int conn_size            = 0;
    CHECK_ERR( core.get_connectivity( mesh.edges.front(), conn, conn_size ) );
    EntityHandle duplicate;
    CHECK_ERR( core.create_element( MBEDGE, conn, conn_size, duplicate ) );
    CHECK_ERR( core.add_entities( mesh.set, &duplicate, 1 ) );
    const int duplicate_gid = 200;
    Tag gid                 = core.globalId_tag();
    CHECK_ERR( core.tag_set_data( gid, &duplicate, 1, &duplicate_gid ) );

    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, mesh.set ) );
}

void test_topology_rejects_more_than_two_cells_per_edge()
{
    Core core;
    EntityHandle set;
    CHECK_ERR( core.create_meshset( MESHSET_SET, set ) );
    const double coords[15] = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 1.0, 0.0, 0.5, -1.0, 0.0, 0.5, 0.0, 1.0 };
    Range vertices;
    CHECK_ERR( core.create_vertices( coords, 5, vertices ) );
    EntityHandle cell_conn[9] = { vertices[0], vertices[1], vertices[2], vertices[1], vertices[0],
                                  vertices[3], vertices[0], vertices[1], vertices[4] };
    EntityHandle cells[3];
    for( int i = 0; i < 3; ++i )
        CHECK_ERR( core.create_element( MBTRI, cell_conn + 3 * i, 3, cells[i] ) );
    Range edges;
    CHECK_ERR( core.get_adjacencies( cells, 3, 1, true, edges, Interface::UNION ) );
    CHECK_ERR( core.add_entities( set, vertices ) );
    CHECK_ERR( core.add_entities( set, edges ) );
    CHECK_ERR( core.add_entities( set, cells, 3 ) );
    CHECK_ERR( assign_sequential_ids( &core, vertices, edges ) );

    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, set ) );
}

void test_topology_rejects_same_oriented_duplicate_cells()
{
    Core core;
    EntityHandle set;
    CHECK_ERR( core.create_meshset( MESHSET_SET, set ) );
    const double coords[9] = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 };
    Range vertices;
    CHECK_ERR( core.create_vertices( coords, 3, vertices ) );
    EntityHandle conn[3] = { vertices[0], vertices[1], vertices[2] };
    EntityHandle cells[2];
    CHECK_ERR( core.create_element( MBTRI, conn, 3, cells[0] ) );
    CHECK_ERR( core.create_element( MBTRI, conn, 3, cells[1] ) );
    Range edges;
    CHECK_ERR( core.get_adjacencies( cells, 2, 1, true, edges, Interface::UNION ) );
    CHECK_ERR( core.add_entities( set, vertices ) );
    CHECK_ERR( core.add_entities( set, edges ) );
    CHECK_ERR( core.add_entities( set, cells, 2 ) );
    CHECK_ERR( assign_sequential_ids( &core, vertices, edges ) );

    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, set ) );
}

void test_topology_rejects_one_cell_referencing_edge_twice()
{
    Core core;
    EntityHandle set;
    CHECK_ERR( core.create_meshset( MESHSET_SET, set ) );
    const double coords[9] = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 1.0, 0.0 };
    Range vertices;
    CHECK_ERR( core.create_vertices( coords, 3, vertices ) );
    EntityHandle conn[4] = { vertices[0], vertices[1], vertices[2], vertices[1] };
    EntityHandle cell;
    CHECK_ERR( core.create_element( MBPOLYGON, conn, 4, cell ) );
    Range edges;
    CHECK_ERR( core.get_adjacencies( &cell, 1, 1, true, edges, Interface::UNION ) );
    CHECK_ERR( core.add_entities( set, vertices ) );
    CHECK_ERR( core.add_entities( set, edges ) );
    CHECK_ERR( core.add_entities( set, &cell, 1 ) );
    CHECK_ERR( assign_sequential_ids( &core, vertices, edges ) );

    EdgeDofTopology topology;
    CHECK_EQUAL( MB_FAILURE, topology.build( &core, set ) );
}

class TestIntx2MeshEdges : public Intx2MeshEdges
{
  public:
    explicit TestIntx2MeshEdges( Interface* mb ) : Intx2MeshEdges( mb ) {}

    void set_edge_split_sets( EntityHandle target_set, EntityHandle overlap_set )
    {
        mbs2   = target_set;
        outSet = overlap_set;
    }

    ErrorCode record( EntityHandle target_edge,
                      std::vector< EntityHandle >& subedges,
                      std::vector< EntityHandle >& subedge_vertices,
                      Tag source_parent_tag,
                      double recovered_fraction = 1.0 )
    {
        const EntityHandle* target_conn = NULL;
        int count                       = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( target_edge, target_conn, count ),
                        "Failed to get test target-edge connectivity" );
        return recordEdgeDecomposition( target_edge, subedges, subedge_vertices, target_conn, recovered_fraction,
                                        source_parent_tag );
    }
};

void test_ordered_decomposition_preserves_orientation_and_parent()
{
    Core core;
    const double coords[15] = { 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.25, 0.5, 0.0, 0.75, 0.5, 0.0 };
    EntityHandle vertices[5];
    for( int i = 0; i < 5; ++i )
        CHECK_ERR( core.create_vertex( coords + 3 * i, vertices[i] ) );

    EntityHandle target_conn[2]  = { vertices[0], vertices[2] };
    EntityHandle reverse_conn[2] = { vertices[1], vertices[0] };
    EntityHandle forward_conn[2] = { vertices[1], vertices[2] };
    EntityHandle target_edge, reverse_edge, forward_edge;
    CHECK_ERR( core.create_element( MBEDGE, target_conn, 2, target_edge ) );
    CHECK_ERR( core.create_element( MBEDGE, reverse_conn, 2, reverse_edge ) );
    CHECK_ERR( core.create_element( MBEDGE, forward_conn, 2, forward_edge ) );

    EntityHandle first_poly_conn[3]  = { vertices[0], vertices[1], vertices[3] };
    EntityHandle second_poly_conn[3] = { vertices[1], vertices[2], vertices[4] };
    EntityHandle polygons[2];
    CHECK_ERR( core.create_element( MBTRI, first_poly_conn, 3, polygons[0] ) );
    CHECK_ERR( core.create_element( MBTRI, second_poly_conn, 3, polygons[1] ) );
    int default_parent = 0;
    Tag parent_tag;
    CHECK_ERR( core.tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, parent_tag, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_parent ) );
    const int parent_ids[2] = { 31, 47 };
    CHECK_ERR( core.tag_set_data( parent_tag, polygons, 2, parent_ids ) );

    std::vector< EntityHandle > subedges;
    subedges.push_back( forward_edge );
    subedges.push_back( reverse_edge );
    std::vector< EntityHandle > endpoints;
    endpoints.push_back( vertices[1] );
    endpoints.push_back( vertices[2] );
    endpoints.push_back( vertices[1] );
    endpoints.push_back( vertices[0] );

    TestIntx2MeshEdges worker( &core );
    CHECK_ERR( worker.record( target_edge, subedges, endpoints, parent_tag ) );
    const std::vector< EdgeIntersectionRecord >& records = worker.edge_decompositions();
    CHECK_EQUAL( (size_t)1, records.size() );
    CHECK_EQUAL( target_edge, records[0].target_edge );
    CHECK_REAL_EQUAL( 1.0, records[0].recovered_fraction, 0.0 );
    CHECK_EQUAL( (size_t)2, records[0].segments.size() );
    CHECK_EQUAL( vertices[0], records[0].segments[0].start_vertex );
    CHECK_EQUAL( vertices[1], records[0].segments[0].end_vertex );
    CHECK_EQUAL( -1, records[0].segments[0].orientation );
    CHECK_EQUAL( 31, records[0].segments[0].source_parent_gid );
    CHECK_EQUAL( vertices[1], records[0].segments[1].start_vertex );
    CHECK_EQUAL( vertices[2], records[0].segments[1].end_vertex );
    CHECK_EQUAL( 1, records[0].segments[1].orientation );
    CHECK_EQUAL( 47, records[0].segments[1].source_parent_gid );
}

void test_decomposition_preserves_distinct_source_parents()
{
    Core core;
    const double coords[12] = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 1.0, 0.0, 0.5, -1.0, 0.0 };
    EntityHandle vertices[4];
    for( int i = 0; i < 4; ++i )
        CHECK_ERR( core.create_vertex( coords + 3 * i, vertices[i] ) );
    EntityHandle edge_conn[2] = { vertices[0], vertices[1] };
    EntityHandle edge;
    CHECK_ERR( core.create_element( MBEDGE, edge_conn, 2, edge ) );
    EntityHandle first_conn[3]  = { vertices[0], vertices[1], vertices[2] };
    EntityHandle second_conn[3] = { vertices[1], vertices[0], vertices[3] };
    EntityHandle polygons[2];
    CHECK_ERR( core.create_element( MBTRI, first_conn, 3, polygons[0] ) );
    CHECK_ERR( core.create_element( MBTRI, second_conn, 3, polygons[1] ) );
    int default_parent = 0;
    Tag parent_tag;
    CHECK_ERR( core.tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, parent_tag, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_parent ) );
    const int parent_ids[2] = { 8, 9 };
    CHECK_ERR( core.tag_set_data( parent_tag, polygons, 2, parent_ids ) );
    std::vector< EntityHandle > subedges( 1, edge );
    std::vector< EntityHandle > endpoints;
    endpoints.push_back( vertices[0] );
    endpoints.push_back( vertices[1] );

    TestIntx2MeshEdges worker( &core );
    CHECK_ERR( worker.record( edge, subedges, endpoints, parent_tag ) );
    const EdgeIntersectionSegment& segment = worker.edge_decompositions()[0].segments[0];
    CHECK_EQUAL( 8, segment.source_parent_gid );
    const int expected[2] = { 8, 9 };
    CHECK_ARRAYS_EQUAL( expected, 2, &segment.source_parent_gids[0], segment.source_parent_gids.size() );
}

void test_identity_decomposition_accepts_equal_parents_and_fraction()
{
    Core core;
    const double coords[12] = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 1.0, 0.0, 0.5, -1.0, 0.0 };
    EntityHandle vertices[4];
    for( int i = 0; i < 4; ++i )
        CHECK_ERR( core.create_vertex( coords + 3 * i, vertices[i] ) );
    EntityHandle edge_conn[2] = { vertices[0], vertices[1] };
    EntityHandle edge;
    CHECK_ERR( core.create_element( MBEDGE, edge_conn, 2, edge ) );
    EntityHandle first_conn[3]  = { vertices[0], vertices[1], vertices[2] };
    EntityHandle second_conn[3] = { vertices[1], vertices[0], vertices[3] };
    EntityHandle polygons[2];
    CHECK_ERR( core.create_element( MBTRI, first_conn, 3, polygons[0] ) );
    CHECK_ERR( core.create_element( MBTRI, second_conn, 3, polygons[1] ) );
    int default_parent = 0;
    Tag parent_tag;
    CHECK_ERR( core.tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, parent_tag, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_parent ) );
    const int parent_ids[2] = { 13, 13 };
    CHECK_ERR( core.tag_set_data( parent_tag, polygons, 2, parent_ids ) );
    std::vector< EntityHandle > subedges( 1, edge );
    std::vector< EntityHandle > endpoints;
    endpoints.push_back( vertices[0] );
    endpoints.push_back( vertices[1] );

    TestIntx2MeshEdges worker( &core );
    CHECK_ERR( worker.record( edge, subedges, endpoints, parent_tag, 0.625 ) );
    const std::vector< EdgeIntersectionRecord >& records = worker.edge_decompositions();
    CHECK_EQUAL( (size_t)1, records.size() );
    CHECK_REAL_EQUAL( 0.625, records[0].recovered_fraction, 0.0 );
    CHECK_EQUAL( (size_t)1, records[0].segments.size() );
    CHECK_EQUAL( edge, records[0].segments[0].subedge );
    CHECK_EQUAL( vertices[0], records[0].segments[0].start_vertex );
    CHECK_EQUAL( vertices[1], records[0].segments[0].end_vertex );
    CHECK_EQUAL( 1, records[0].segments[0].orientation );
    CHECK_EQUAL( 13, records[0].segments[0].source_parent_gid );
}

void test_edge_splits_public_identity_workflow()
{
    Core core;
    EntityHandle target_set, overlap_set;
    CHECK_ERR( core.create_meshset( MESHSET_SET, target_set ) );
    CHECK_ERR( core.create_meshset( MESHSET_SET, overlap_set ) );
    const double coords[12] = { 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -1.0 };
    Range vertices;
    CHECK_ERR( core.create_vertices( coords, 4, vertices ) );
    EntityHandle target_conn[6] = { vertices[0], vertices[1], vertices[2], vertices[1], vertices[0], vertices[3] };
    EntityHandle target_cells[2], overlap_cells[2];
    for( int i = 0; i < 2; ++i )
    {
        CHECK_ERR( core.create_element( MBTRI, target_conn + 3 * i, 3, target_cells[i] ) );
        CHECK_ERR( core.create_element( MBTRI, target_conn + 3 * i, 3, overlap_cells[i] ) );
    }
    CHECK_ERR( core.add_entities( target_set, target_cells, 2 ) );
    CHECK_ERR( core.add_entities( overlap_set, overlap_cells, 2 ) );
    Range edges;
    CHECK_ERR( core.get_adjacencies( target_cells, 2, 1, true, edges, Interface::UNION ) );

    Tag gid                  = core.globalId_tag();
    const int target_gids[2] = { 5, 6 };
    CHECK_ERR( core.tag_set_data( gid, target_cells, 2, target_gids ) );
    int default_parent = 0;
    Tag target_parent, source_parent;
    CHECK_ERR( core.tag_get_handle( "TargetParent", 1, MB_TYPE_INTEGER, target_parent, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_parent ) );
    CHECK_ERR( core.tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, source_parent, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_parent ) );
    const int source_gids[2] = { 23, 11 };
    CHECK_ERR( core.tag_set_data( target_parent, overlap_cells, 2, target_gids ) );
    CHECK_ERR( core.tag_set_data( source_parent, overlap_cells, 2, source_gids ) );

    const double default_value = 0.0;
    Tag tag;
    CHECK_ERR( core.tag_get_handle( "edge_recovery_fraction", 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT,
                                    &default_value ) );
    CHECK_ERR(
        core.tag_get_handle( "num_sub_ents", 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT, &default_value ) );
    CHECK_ERR( core.tag_get_handle( "area_diff", 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT, &default_value ) );
    CHECK_ERR( core.tag_get_handle( "area", 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT, &default_value ) );

    TestIntx2MeshEdges worker( &core );
    worker.set_edge_split_sets( target_set, overlap_set );
    CHECK_ERR( worker.EdgeSplits( 1.0e-12 ) );
    const std::vector< EdgeIntersectionRecord >& records = worker.edge_decompositions();
    CHECK_EQUAL( edges.size(), records.size() );
    int shared_records = 0;
    for( std::vector< EdgeIntersectionRecord >::const_iterator it = records.begin(); it != records.end(); ++it )
    {
        CHECK_REAL_EQUAL( 1.0, it->recovered_fraction, 0.0 );
        CHECK_EQUAL( (size_t)1, it->segments.size() );
        CHECK_EQUAL( it->target_edge, it->segments[0].subedge );
        CHECK_EQUAL( 1, it->segments[0].orientation );
        const EdgeIntersectionSegment& segment = it->segments[0];
        if( segment.source_parent_gids.size() == 2 )
        {
            const int expected[2] = { 11, 23 };
            CHECK_ARRAYS_EQUAL( expected, 2, &segment.source_parent_gids[0], segment.source_parent_gids.size() );
            CHECK_EQUAL( 11, segment.source_parent_gid );
            ++shared_records;
        }
    }
    CHECK_EQUAL( 1, shared_records );
}

// Builds two spherical target triangles T1 = (v0, v1, v2) and T2 = (v1, v0, v3) sharing the
// edge v0-v1, plus the edge-split tags EdgeSplits looks up by name. Overlap polygons are
// added by the caller, all with TargetParent = T1 (gid 5); T2 (gid 6) is never covered.
struct PartialSplitFixture
{
    Core core;
    EntityHandle target_set, overlap_set;
    EntityHandle v[4];
    EntityHandle cells[2];
    Tag target_parent, source_parent;
    PartialSplitFixture()
    {
        CHECK_ERR( core.create_meshset( MESHSET_SET, target_set ) );
        CHECK_ERR( core.create_meshset( MESHSET_SET, overlap_set ) );
        const CartVect p[4] = { sphere_point( -0.2, 0.0 ), sphere_point( 0.2, 0.0 ), sphere_point( 0.0, 0.3 ),
                                sphere_point( 0.0, -0.3 ) };
        for( int i = 0; i < 4; ++i ) CHECK_ERR( core.create_vertex( p[i].array(), v[i] ) );
        const EntityHandle t1[3] = { v[0], v[1], v[2] }, t2[3] = { v[1], v[0], v[3] };
        CHECK_ERR( core.create_element( MBTRI, t1, 3, cells[0] ) );
        CHECK_ERR( core.create_element( MBTRI, t2, 3, cells[1] ) );
        CHECK_ERR( core.add_entities( target_set, cells, 2 ) );
        Range edges;
        CHECK_ERR( core.get_adjacencies( cells, 2, 1, true, edges, Interface::UNION ) );
        const int gids[2] = { 5, 6 };
        CHECK_ERR( core.tag_set_data( core.globalId_tag(), cells, 2, gids ) );
        int zero = 0;
        CHECK_ERR( core.tag_get_handle( "TargetParent", 1, MB_TYPE_INTEGER, target_parent,
                                        MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
        CHECK_ERR( core.tag_get_handle( "SourceParent", 1, MB_TYPE_INTEGER, source_parent,
                                        MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
        const double dzero = 0.0;
        Tag tag;
        const char* names[4] = { "edge_recovery_fraction", "num_sub_ents", "area_diff", "area" };
        for( int i = 0; i < 4; ++i )
            CHECK_ERR(
                core.tag_get_handle( names[i], 1, MB_TYPE_DOUBLE, tag, MB_TAG_DENSE | MB_TAG_CREAT, &dzero ) );
    }
    CartVect point( int i )
    {
        double xyz[3];
        CHECK_ERR( core.get_coords( &v[i], 1, xyz ) );
        return CartVect( xyz );
    }
    EntityHandle add_overlap_triangle( EntityHandle a, EntityHandle b, EntityHandle c, int source_gid )
    {
        const EntityHandle conn[3] = { a, b, c };
        EntityHandle tri;
        CHECK_ERR( core.create_element( MBTRI, conn, 3, tri ) );
        CHECK_ERR( core.add_entities( overlap_set, &tri, 1 ) );
        const int target_gid = 5;
        CHECK_ERR( core.tag_set_data( target_parent, &tri, 1, &target_gid ) );
        CHECK_ERR( core.tag_set_data( source_parent, &tri, 1, &source_gid ) );
        return tri;
    }
    EntityHandle vertex_at( const CartVect& p )
    {
        EntityHandle h;
        CHECK_ERR( core.create_vertex( p.array(), h ) );
        return h;
    }
    const EdgeIntersectionRecord* find( const std::vector< EdgeIntersectionRecord >& records, EntityHandle a,
                                        EntityHandle b )
    {
        for( size_t i = 0; i < records.size(); ++i )
        {
            const EntityHandle* conn = NULL;
            int n                    = 0;
            CHECK_ERR( core.get_connectivity( records[i].target_edge, conn, n ) );
            if( ( conn[0] == a && conn[1] == b ) || ( conn[0] == b && conn[1] == a ) ) return &records[i];
        }
        return NULL;
    }
};

// A target that the source only partly covers. T1 is half covered by one overlap triangle
// (v0, m, v2), m the midpoint of arc v0-v1; T2 is not covered at all. Neither cell is fully
// covered, so the old EdgeSplits produced no records and the raw map then aborted with "Not
// every target edge has a decomposition". Every target edge must now get a record carrying
// its covered length fraction: 1/2 for v0-v1, 1 for v0-v2 (wholly inside the overlap), and 0
// for v1-v2 and both edges of T2. None of them bounds a fully covered cell.
void test_edge_splits_records_partial_and_uncovered_edges()
{
    PartialSplitFixture f;
    const EntityHandle m = f.vertex_at( arc_point( f.point( 0 ), f.point( 1 ), 0.5 ) );
    f.add_overlap_triangle( f.v[0], m, f.v[2], 41 );

    TestIntx2MeshEdges worker( &f.core );
    worker.set_edge_split_sets( f.target_set, f.overlap_set );
    CHECK_ERR( worker.EdgeSplits( 1.0e-12 ) );
    CHECK_EQUAL( (size_t)0, worker.covered_target_cells().size() );
    const std::vector< EdgeIntersectionRecord >& records = worker.edge_decompositions();
    CHECK_EQUAL( (size_t)5, records.size() );

    const EdgeIntersectionRecord* half = f.find( records, f.v[0], f.v[1] );
    CHECK( half != NULL );
    CHECK_REAL_EQUAL( 0.5, half->recovered_fraction, 1.0e-12 );
    CHECK( !half->bounds_covered_cell );
    CHECK_EQUAL( (size_t)1, half->segments.size() );
    CHECK_EQUAL( f.v[0], half->segments[0].start_vertex );
    CHECK_EQUAL( m, half->segments[0].end_vertex );
    CHECK_EQUAL( 41, half->segments[0].source_parent_gid );

    const EdgeIntersectionRecord* whole = f.find( records, f.v[0], f.v[2] );
    CHECK( whole != NULL );
    CHECK_REAL_EQUAL( 1.0, whole->recovered_fraction, 1.0e-12 );
    CHECK( !whole->bounds_covered_cell );
    CHECK_EQUAL( (size_t)1, whole->segments.size() );

    const EntityHandle zero_pairs[3][2] = { { f.v[1], f.v[2] }, { f.v[1], f.v[3] }, { f.v[0], f.v[3] } };
    for( int k = 0; k < 3; ++k )
    {
        const EdgeIntersectionRecord* none = f.find( records, zero_pairs[k][0], zero_pairs[k][1] );
        CHECK( none != NULL );
        CHECK_REAL_EQUAL( 0.0, none->recovered_fraction, 0.0 );
        CHECK_EQUAL( (size_t)0, none->segments.size() );
    }
}

// A jagged source rim can enter and leave one target edge more than once. Two overlap
// triangles cover v0-v1 over [0, 1/4] and [3/4, 1]: the record must keep both stretches in
// arc order with the gap between them, and report the summed fraction 1/2.
void test_edge_splits_orders_disjoint_covered_stretches()
{
    PartialSplitFixture f;
    const CartVect a = f.point( 0 ), b = f.point( 1 );
    const EntityHandle q1 = f.vertex_at( arc_point( a, b, 0.25 ) );
    const EntityHandle q3 = f.vertex_at( arc_point( a, b, 0.75 ) );
    f.add_overlap_triangle( q3, f.v[1], f.v[2], 52 );  // added first, so order is not insertion order
    f.add_overlap_triangle( f.v[0], q1, f.v[2], 51 );

    TestIntx2MeshEdges worker( &f.core );
    worker.set_edge_split_sets( f.target_set, f.overlap_set );
    CHECK_ERR( worker.EdgeSplits( 1.0e-12 ) );
    const EdgeIntersectionRecord* r = f.find( worker.edge_decompositions(), f.v[0], f.v[1] );
    CHECK( r != NULL );
    CHECK_REAL_EQUAL( 0.5, r->recovered_fraction, 1.0e-12 );
    CHECK_EQUAL( (size_t)2, r->segments.size() );
    CHECK_EQUAL( f.v[0], r->segments[0].start_vertex );
    CHECK_EQUAL( q1, r->segments[0].end_vertex );
    CHECK_EQUAL( 51, r->segments[0].source_parent_gid );
    CHECK_EQUAL( q3, r->segments[1].start_vertex );
    CHECK_EQUAL( f.v[1], r->segments[1].end_vertex );
    CHECK_EQUAL( 52, r->segments[1].source_parent_gid );
}

}  // namespace

// Regression for the edge-recovery-fraction check in Intx2MeshEdges::EdgeSplits. The
// fraction is (sum of sub-arc lengths) / (arc length) and is compared to 1 at 5e-12. With
// acos(u . v) the sub-arc lengths carry an absolute error of ~eps / theta, which at CS 104
// -> CS 128 (edge ~9e-3, shortest sub-arc ~7e-4) produced deviations up to 5.3e-11 on
// 50,343 of 196,608 complete chains and aborted the production-scale map.
void test_angle_robust_is_accurate_for_short_arcs()
{
    const double eps = std::numeric_limits< double >::epsilon();
    const double thetas[] = { 1.0e-9, 1.0e-7, 7.0e-4, 1.0e-2, 0.5, 2.0, M_PI - 1.0e-7 };
    for( size_t i = 0; i < sizeof( thetas ) / sizeof( thetas[0] ); ++i )
    {
        const double theta = thetas[i];
        const CartVect u( 1.0, 0.0, 0.0 );
        const CartVect v( std::cos( theta ), std::sin( theta ), 0.0 );
        const double measured = angle_robust( u, v );
        CHECK( std::abs( measured - theta ) <= 8.0 * eps * theta );
    }

    // The production failure mode: a 9e-3 arc split at 7e-4 must have sub-arcs summing to
    // the full arc far inside the 5e-12 recovery tolerance.
    const double phi0 = 0.82, L1 = 7.0e-4, L = 9.0e-3;
    const CartVect v0( std::cos( phi0 ), std::sin( phi0 ), 0.0 );
    const CartVect vm( std::cos( phi0 + L1 ), std::sin( phi0 + L1 ), 0.0 );
    const CartVect v1( std::cos( phi0 + L ), std::sin( phi0 + L ), 0.0 );
    const double fraction = ( angle_robust( v0, vm ) + angle_robust( vm, v1 ) ) / angle_robust( v0, v1 );
    CHECK( std::abs( fraction - 1.0 ) <= 1.0e-14 );
}

int main()
{
    int failures = 0;
    failures += RUN_TEST( test_angle_robust_is_accurate_for_short_arcs );
    failures += RUN_TEST( test_deterministic_topology_and_incidence );
    failures += RUN_TEST( test_topology_rejects_invalid_ids_and_connectivity );
    failures += RUN_TEST( test_topology_rejects_wrong_type_edge_id_tag );
    failures += RUN_TEST( test_topology_rejects_wrong_length_edge_id_tag );
    failures += RUN_TEST( test_topology_rejects_wrong_type_vertex_id_tag );
    failures += RUN_TEST( test_topology_rejects_wrong_length_vertex_id_tag );
    failures += RUN_TEST( test_topology_rejects_missing_explicit_edge );
    failures += RUN_TEST( test_topology_rejects_nonpositive_endpoint_gid );
    failures += RUN_TEST( test_topology_rejects_duplicate_endpoint_gid_pair );
    failures += RUN_TEST( test_topology_rejects_more_than_two_cells_per_edge );
    failures += RUN_TEST( test_topology_rejects_same_oriented_duplicate_cells );
    failures += RUN_TEST( test_topology_rejects_one_cell_referencing_edge_twice );
    failures += RUN_TEST( test_ordered_decomposition_preserves_orientation_and_parent );
    failures += RUN_TEST( test_decomposition_preserves_distinct_source_parents );
    failures += RUN_TEST( test_identity_decomposition_accepts_equal_parents_and_fraction );
    failures += RUN_TEST( test_edge_splits_public_identity_workflow );
    failures += RUN_TEST( test_edge_splits_records_partial_and_uncovered_edges );
    failures += RUN_TEST( test_edge_splits_orders_disjoint_covered_stretches );
#ifdef MOAB_HAVE_EIGEN3
    failures += RUN_TEST( test_spherical_p0_reintegrates_constant_and_harmonic_patches );
    failures += RUN_TEST( test_spherical_p0_reintegration_requires_global_flux_vector );
    failures += RUN_TEST( test_geodesic_edge_flux_matches_reintegration );
    failures += RUN_TEST( test_wachspress_reintegrates_arbitrary_edge_fluxes );
    failures += RUN_TEST( test_wachspress_edge_trace_is_shared_between_cells );
    failures += RUN_TEST( test_wachspress_rejects_nonconvex_cell );
    failures += RUN_TEST( test_conforming_harmonic_keeps_dofs_and_divergence );
    failures += RUN_TEST( test_conforming_harmonic_edge_trace_is_neighbor_average );
    failures += RUN_TEST( test_conforming_harmonic_missing_neighbor_and_nonconvex_cell );
    failures += RUN_TEST( test_overlap_area_in_source_chart_matches_full_cell_and_partitions );
    failures += RUN_TEST( test_overlap_area_in_source_chart_rejects_degenerate_input );
    failures += RUN_TEST( test_raw_unique_edge_identity_map );
    failures += RUN_TEST( test_id_ordered_raw_map_ignores_local_numbering );
    failures += RUN_TEST( test_raw_edge_map_is_checked_not_corrected );
    failures += RUN_TEST( test_nonmatching_raw_map_matches_direct_segment_transfer );
    failures += RUN_TEST( test_raw_map_accepts_very_short_sub_arcs );
    failures += RUN_TEST( test_raw_map_partial_and_uncovered_rows );
    failures += RUN_TEST( test_multi_segment_raw_map_accumulates_across_source_cells );
    failures += RUN_TEST( test_target_incidence_operator_signs );
    failures += RUN_TEST( test_edge_multiplicity_metric_counts_incident_cells );
    failures += RUN_TEST( test_target_divergence_operator_exact_for_identity_overlap );
    failures += RUN_TEST( test_target_divergence_operator_accumulates_across_source_cells );
    failures += RUN_TEST( test_target_divergence_operator_renormalizes_fully_covered_source_cells );
    failures += RUN_TEST( test_closed_sphere_compatibility_mean_centers_divergence_residual );
    failures += RUN_TEST( test_graph_laplacian_solver_closed_component_matches_minimum_norm );
    failures += RUN_TEST( test_graph_laplacian_solver_open_component_is_nonsingular );
    failures += RUN_TEST( test_graph_laplacian_solver_two_components_pinned_independently );
    failures += RUN_TEST( test_graph_laplacian_solver_rejects_inconsistent_orientation );
    failures += RUN_TEST( test_graph_laplacian_solver_rejects_size_mismatch );
    failures += RUN_TEST( test_hdiv_conforming_projection_closed_mesh_matches_dense_minimum_norm );
    failures += RUN_TEST( test_materialized_conforming_map_options_overload_lossless_matches_legacy );
    failures += RUN_TEST( test_materialized_conforming_map_rejects_invalid_truncation_tolerance );
    failures += RUN_TEST( test_truncated_conforming_map_conserves_exactly_and_reports_drop );
    failures += RUN_TEST( test_truncated_conforming_map_diagnostics_monotone_in_tau );
    failures += RUN_TEST( test_truncated_conforming_map_rejects_infeasible_patch );
    failures += RUN_TEST( test_truncated_conforming_map_absorbs_roundoff_patch_inconsistency );
#ifdef MOAB_HAVE_OPENMP
    failures += RUN_TEST( test_materialized_conforming_map_is_thread_count_independent );
#endif
    failures += RUN_TEST( test_hdiv_conforming_projection_enforces_divergence_constraint );
    failures += RUN_TEST( test_hdiv_conforming_projection_leaves_already_stationary_flux_unchanged );
    failures += RUN_TEST( test_hdiv_conforming_projection_rejects_mismatched_sizes_and_nonpositive_metric );
    failures += RUN_TEST( test_materialized_conforming_map_matches_factorized_application );
    failures += RUN_TEST( test_materialized_conforming_map_applies_component_compatibility_per_column );
    failures += RUN_TEST( test_open_mesh_self_map_is_exact_identity );
    failures += RUN_TEST( test_closed_component_divergence_is_still_mean_centered );
    failures += RUN_TEST( test_restricted_constraints_conserve_kept_cells_only );
    failures += RUN_TEST( test_coastline_constraints_drop_rim_columns_and_uncovered_edges );
    failures += RUN_TEST( test_materialized_conforming_map_rejects_incompatible_operators );
#endif
    return failures;
}
