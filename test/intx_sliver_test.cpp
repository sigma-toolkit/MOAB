/**
 * A legitimate overlap polygon can be smaller than 1e-13 sr: where a target edge crosses a source
 * edge at a shallow angle it cuts off a thin triangle. Dropping such a piece loses its area, so the
 * overlap mesh no longer tiles the target and the map is no longer conservative to roundoff.
 *
 * Source: two quads sharing the edge z = 0. Target: two quads sharing an edge tilted from (-a, 0)
 * to (a, h), with h well above the vertex collapse distance. Target cell 1 then overlaps source
 * cell 2 in a triangle of area ~a*h = 8e-14. The intersection must keep it by default, so the
 * overlap area equals the target area to roundoff; with an explicit sliver tolerance above that
 * area, the piece goes away.
 */

#include "TestUtil.hpp"
#include "moab/Core.hpp"
#include "moab/earthsystem/intx_mesh/Intx2MeshOnSphere.hpp"
#include "moab/earthsystem/intx_mesh/IntxUtils.hpp"

#include <cmath>
#include <vector>

using namespace moab;

void test_sliver_kept_by_default();
void test_sliver_dropped_on_request();

int main()
{
    int result = 0;
    result += RUN_TEST( test_sliver_kept_by_default );
    result += RUN_TEST( test_sliver_dropped_on_request );
    return result;
}

static const double a = 0.004, h = 2.e-11;

// Quad with gnomonic coordinates (y, z) on the tangent plane at (1, 0, 0), projected onto the unit
// sphere.
static EntityHandle make_quad( Interface* mb, EntityHandle set, const double yz[8], int gid )
{
    EntityHandle v[4], q;
    Tag gidTag = mb->globalId_tag();
    for( int i = 0; i < 4; i++ )
    {
        double y = yz[2 * i], z = yz[2 * i + 1], r = sqrt( 1 + y * y + z * z );
        double c[3] = { 1 / r, y / r, z / r };
        CHECK_ERR( mb->create_vertex( c, v[i] ) );
        int vgid = 100 * gid + i + 1;
        CHECK_ERR( mb->tag_set_data( gidTag, &v[i], 1, &vgid ) );
    }
    CHECK_ERR( mb->create_element( MBQUAD, v, 4, q ) );
    CHECK_ERR( mb->tag_set_data( gidTag, &q, 1, &gid ) );
    CHECK_ERR( mb->add_entities( set, &q, 1 ) );
    CHECK_ERR( mb->add_entities( set, v, 4 ) );
    return q;
}

// Returns the number of overlap cells; fills the overlap and target areas.
static int intersect( bool set_sliver_tol, double sliver_tol, double& intx_area, double& tgt_area )
{
    Core moab;
    Interface* mb = &moab;
    EntityHandle src, tgt, out;
    CHECK_ERR( mb->create_meshset( MESHSET_SET, src ) );
    CHECK_ERR( mb->create_meshset( MESHSET_SET, tgt ) );
    CHECK_ERR( mb->create_meshset( MESHSET_SET, out ) );

    const double s1[8] = { -a, -a, a, -a, a, 0, -a, 0 };
    const double s2[8] = { -a, 0, a, 0, a, a, -a, a };
    const double t1[8] = { -a, -a, a, -a, a, h, -a, 0 };
    const double t2[8] = { -a, 0, a, h, a, a, -a, a };
    make_quad( mb, src, s1, 1 );
    make_quad( mb, src, s2, 2 );
    make_quad( mb, tgt, t1, 1 );
    make_quad( mb, tgt, t2, 2 );

    Intx2MeshOnSphere worker( mb );
    worker.set_error_tolerance( 1.e-12 );
    worker.set_box_error( 1.e-7 );
    worker.set_radius_source_mesh( 1.0 );
    worker.set_radius_destination_mesh( 1.0 );
    if( set_sliver_tol ) worker.set_sliver_area_tolerance( sliver_tol );
    CHECK_ERR( worker.FindMaxEdges( src, tgt ) );
    CHECK_ERR( worker.intersect_meshes_kdtree( src, tgt, out ) );

    IntxAreaUtils areaAdaptor;
    intx_area = areaAdaptor.area_on_sphere( mb, out, 1.0 );
    tgt_area  = areaAdaptor.area_on_sphere( mb, tgt, 1.0 );
    int n     = 0;
    CHECK_ERR( mb->get_number_entities_by_dimension( out, 2, n ) );
    return n;
}

void test_sliver_kept_by_default()
{
    double intx_area, tgt_area;
    int n = intersect( false, 0.0, intx_area, tgt_area );
    CHECK_EQUAL( 3, n );  // s1/t1, s2/t2 and the thin s2/t1 triangle
    CHECK_REAL_EQUAL( tgt_area, intx_area, 1.e-15 * tgt_area );
}

void test_sliver_dropped_on_request()
{
    double intx_area, tgt_area;
    int n = intersect( true, 1.e-13, intx_area, tgt_area );
    CHECK_EQUAL( 2, n );
    // the lost piece is the ~8e-14 triangle
    CHECK( tgt_area - intx_area > 1.e-14 );
    CHECK( tgt_area - intx_area < 1.e-13 );
}
