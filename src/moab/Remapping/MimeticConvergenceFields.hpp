#ifndef MOAB_REMAPPING_MIMETIC_CONVERGENCE_FIELDS_HPP
#define MOAB_REMAPPING_MIMETIC_CONVERGENCE_FIELDS_HPP

#include "moab/CartVect.hpp"
#include <cmath>
#include <functional>

// Ground-truth helpers for the mimetic edge-flux scheme: analytical tangential
// vector fields on the unit sphere with known surface divergence, and a chart-independent
// evaluator for the textbook RT0/H(div) edge-flux DOF (the geodesic line integral of a
// field's normal component along an edge), used to build "exact" edge-flux tags without
// going through any of the gnomonic-chart machinery under test. Shared between the
// mimetic convergence tests and the mbtempest `--verify` CLI path so both use identical,
// already-validated ground truth.

namespace moab_test
{

inline moab::CartVect tangential_project( const moab::CartVect& point, const moab::CartVect& field )
{
    moab::CartVect unit = point;
    unit.normalize();
    return field - ( field % unit ) * unit;
}

/** Rigid-body rotation field F(p) = omega x p: exactly tangential and exactly
 * divergence-free everywhere on the sphere, for any omega. */
inline std::function< moab::CartVect( const moab::CartVect& ) > rigid_rotation_field( const moab::CartVect& omega )
{
    return [omega]( const moab::CartVect& point ) { return omega * point; };
}

/** Tangential surface gradient of the degree-2 zonal spherical harmonic Y = 3z^2 - 1
 * (up to a constant factor): F(p) = tangential part of grad_3d(3 z^2) = (0,0,6z). Its
 * surface divergence is the Laplace-Beltrami eigenvalue relation for a degree-l harmonic,
 * div_S(grad_S Y_l) = -l(l+1) Y_l; for l=2, Y = 3z^2-1, this gives
 * div_S(F) = -6 * (3 z^2 - 1). */
inline moab::CartVect harmonic_gradient_field( const moab::CartVect& point )
{
    moab::CartVect unit = point;
    unit.normalize();
    const moab::CartVect grad3d( 0.0, 0.0, 6.0 * unit[2] );
    return tangential_project( unit, grad3d );
}

inline double harmonic_gradient_divergence( const moab::CartVect& point )
{
    moab::CartVect unit = point;
    unit.normalize();
    const double z = unit[2];
    return -6.0 * ( 3.0 * z * z - 1.0 );
}

namespace detail
{
// 10-point Gauss-Legendre nodes/weights on [-1, 1] (Abramowitz & Stegun 25.4).
static const double gauss10_x[10] = { -0.9739065285171717, -0.8650633666889845, -0.6794095682990244,
                                      -0.4333953941292472, -0.1488743389816312, 0.1488743389816312,
                                      0.4333953941292472,  0.6794095682990244,  0.8650633666889845,
                                      0.9739065285171717 };
static const double gauss10_w[10] = { 0.0666713443086881, 0.1494513491505806, 0.2190863625159820,
                                      0.2692667193099963, 0.2955242247147529, 0.2955242247147529,
                                      0.2692667193099963, 0.2190863625159820, 0.1494513491505806,
                                      0.0666713443086881 };
}  // namespace detail

/** Geodesic edge-flux DOF: the textbook RT0/H(div) definition, computed without any
 * reference to a gnomonic chart. `lowPoint`/`highPoint` need not be unit vectors (they are
 * normalized here); `tangentField` must return a vector tangent to the sphere at the point
 * it is evaluated at (e.g. via `tangential_project`). The edge is parametrized by spherical
 * linear interpolation (slerp) in arc angle, and the normal convention is
 * n(s) = tangent(s) x radial(s) -- outward for a counter-clockwise cell boundary traversed
 * low -> high, matching cell_geometry's own outward-normal convention in MimeticEdgeMap.cpp
 * (confirmed empirically: this sign, not its negation, reproduces the correct absolute sign
 * of a known-divergence field's boundary-flux sum against an independent closed-form
 * divergence integral -- the self-consistency reintegration check alone cannot distinguish
 * the two, since a uniform sign flip cancels out of that check). */
inline double geodesic_edge_flux( moab::CartVect lowPoint,
                                  moab::CartVect highPoint,
                                  const std::function< moab::CartVect( const moab::CartVect& ) >& tangentField )
{
    lowPoint.normalize();
    highPoint.normalize();
    const double cosOmega = std::max( -1.0, std::min( 1.0, lowPoint % highPoint ) );
    const double omega    = std::acos( cosOmega );
    if( omega < 1.0e-14 ) return 0.0;
    const double sinOmega = std::sin( omega );

    double integral = 0.0;
    for( int i = 0; i < 10; ++i )
    {
        const double t = 0.5 * ( detail::gauss10_x[i] + 1.0 );

        const double s0 = std::sin( ( 1.0 - t ) * omega ) / sinOmega;
        const double s1 = std::sin( t * omega ) / sinOmega;
        moab::CartVect point = s0 * lowPoint + s1 * highPoint;
        point.normalize();

        // d(point)/dt, un-normalized; its direction is the local tangent.
        const double ds0 = -omega * std::cos( ( 1.0 - t ) * omega ) / sinOmega;
        const double ds1 = omega * std::cos( t * omega ) / sinOmega;
        moab::CartVect tangent = ds0 * lowPoint + ds1 * highPoint;
        tangent.normalize();

        const moab::CartVect normal = tangent * point;  // tangent x radial (outward-for-CCW convention)

        const double weight = 0.5 * detail::gauss10_w[i] * omega;  // ds = omega * dt
        integral += weight * ( tangentField( point ) % normal );
    }
    return integral;
}

/** Exact area of a spherical triangle with unit vertices a, b, c (Van Oosterom & Strackee's
 * solid-angle formula) -- used as the exact weight for each leaf triangle of the recursive
 * subdivision below, so area accumulates exactly regardless of subdivision depth. */
inline double spherical_triangle_area( const moab::CartVect& a, const moab::CartVect& b, const moab::CartVect& c )
{
    const double numerator   = a % ( b * c );
    const double denominator = 1.0 + ( a % b ) + ( b % c ) + ( c % a );
    return std::abs( 2.0 * std::atan2( numerator, denominator ) );
}

namespace detail
{
inline void subdivide_and_integrate( const moab::CartVect& a,
                                     const moab::CartVect& b,
                                     const moab::CartVect& c,
                                     int depth,
                                     const std::function< double( const moab::CartVect& ) >& scalarField,
                                     double& integral )
{
    if( depth <= 0 )
    {
        moab::CartVect centroid = a + b + c;
        centroid.normalize();
        integral += spherical_triangle_area( a, b, c ) * scalarField( centroid );
        return;
    }
    moab::CartVect ab = a + b;
    ab.normalize();
    moab::CartVect bc = b + c;
    bc.normalize();
    moab::CartVect ca = c + a;
    ca.normalize();
    subdivide_and_integrate( a, ab, ca, depth - 1, scalarField, integral );
    subdivide_and_integrate( ab, b, bc, depth - 1, scalarField, integral );
    subdivide_and_integrate( ca, bc, c, depth - 1, scalarField, integral );
    subdivide_and_integrate( ab, bc, ca, depth - 1, scalarField, integral );
}
}  // namespace detail

/** Exact-area, recursively-refined integral of `scalarField` over the spherical polygon
 * given by `polygonVertices` (fan-triangulated from vertex 0, so the polygon must be
 * convex), without reusing any of the gnomonic-chart machinery this header exists to test
 * against. Accuracy is controlled by `subdivisionDepth` (4^depth leaf triangles per fan
 * triangle); depth 6 is comfortably more accurate than the discretization error this is
 * used to measure at every resolution in the convergence sweep. */
inline double exact_cell_divergence_integral( const std::vector< moab::CartVect >& polygonVertices,
                                              const std::function< double( const moab::CartVect& ) >& scalarField,
                                              int subdivisionDepth = 6 )
{
    double integral = 0.0;
    for( size_t i = 1; i + 1 < polygonVertices.size(); ++i )
        detail::subdivide_and_integrate( polygonVertices[0], polygonVertices[i], polygonVertices[i + 1],
                                         subdivisionDepth, scalarField, integral );
    return integral;
}

}  // namespace moab_test

#endif
