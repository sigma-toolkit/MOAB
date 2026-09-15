/*
 * spherical_area_test.cpp
 *
 *  Created on: Feb 1, 2013
 */
#include <iostream>
#include "moab/Core.hpp"
#include "moab/Interface.hpp"
#include "moab/earthsystem/intx_mesh/IntxUtils.hpp"
#include "TestUtil.hpp"

using namespace moab;

void test_area_methods();
void test_girard_near_degenerate();

int main( int /* argc*/, char** /* argv[]*/ )
{
    int err = RUN_TEST( test_area_methods );
    err += RUN_TEST( test_girard_near_degenerate );
    return err;
}

void test_area_methods()
{
    // check command line arg
    const char* filename_mesh = STRINGIFY( MESHDIR ) "/mbcslam/eulerHomme.vtk";

    // read input mesh in a set
    Core moab;
    Interface* mb = &moab;  // global
    EntityHandle sf;
    ErrorCode rval = mb->create_meshset( MESHSET_SET, sf );CHECK_ERR( rval );

    rval = mb->load_file( filename_mesh, &sf );CHECK_ERR( rval );

    double R = 6.;  // should be input
    // compare total area with 4*M_PI * R^2

    const double area_sphere = R * R * M_PI * 4.;
    std::cout << "total area of the sphere        :  " << area_sphere << "\n";

    // these points are with y ~= 0, so the area should be very small, almost a straight line
    moab::CartVect A( 0.7559216072813667, 1.3869640030799363e-12, 0.6546621446556653 );
    moab::CartVect B( 0.73293621004279086, 0, 0.6802973702786963 );
    moab::CartVect C( 0.71518048029913428, -1.0371405131037345e-12, 0.69893982616467032 );
    {
        moab::IntxAreaUtils areaAdaptor( moab::IntxAreaUtils::Girard );  // use_lHuiller = true
        double area1 = areaAdaptor.area_on_sphere( mb, sf, R );
        std::cout << "total area with Girard          :  " << area1
                  << " rel error:" << fabs( ( area1 - area_sphere ) / area_sphere ) << "\n";
        CHECK_REAL_EQUAL( area_sphere, area1, 1.e-12 * area_sphere );

        std::cout << "  area triangle: " << areaAdaptor.area_spherical_triangle( A.array(), B.array(), C.array(), 1. )
                  << "\n";
    }

    {
        moab::IntxAreaUtils areaAdaptor( moab::IntxAreaUtils::lHuiller );
        double area2 = areaAdaptor.area_on_sphere( mb, sf, R );
        std::cout << "total area with l'Huiller       : " << area2
                  << " rel error:" << fabs( ( area2 - area_sphere ) / area_sphere ) << "\n";
        std::cout << "  area triangle: " << areaAdaptor.area_spherical_triangle( A.array(), B.array(), C.array(), 1. )
                  << "\n";
    }

#ifdef MOAB_HAVE_TEMPESTREMAP
    {
        moab::IntxAreaUtils areaAdaptor( moab::IntxAreaUtils::GaussQuadrature );
        double area3 = areaAdaptor.area_on_sphere( mb, sf, R );
        std::cout << "total area with GaussQuadrature : " << area3
                  << " rel error:" << fabs( ( area3 - area_sphere ) / area_sphere ) << "\n";
        std::cout << "  area triangle: " << areaAdaptor.area_spherical_triangle( A.array(), B.array(), C.array(), 1. )
                  << "\n";
    }

#endif
}

// Girard must agree with VOS on overlap polygons that have near-coincident vertices (from a
// cs120 x rll1440 intersection). Summing interior angles used to add 2*pi to the first and
// third, and acos-based angles lost ~1e-9 on the second.
void test_girard_near_degenerate()
{
    moab::IntxAreaUtils girard( moab::IntxAreaUtils::Girard );
    moab::IntxAreaUtils vos( moab::IntxAreaUtils::VanOosteromStrackee );

    // quad with a 1.3e-12 edge
    const double quad[] = { 0.99785654851133831, 0.002176988733164199,   -0.065403129230143006,
                            0.99785655866936251, 0.0021769887553255893,  -0.065402974248086984,
                            0.99785892323860359, 1.3065738471615598e-12, -0.065403129230143117,
                            0.99785892323860348, 0,                      -0.065403129230143006 };
    // triangle with edges ~5e-8
    const double tri[] = { 0.69716998079207948, 0.31405217688607701, -0.64445732835889735,
                           0.69716999294337356, 0.31405218235982796, -0.64445731254627392,
                           0.69717001009088897, 0.31405211176637132, -0.64445732839727421 };
    // pentagon whose first vertex repeats as the third, with a 4.8e-12 spike between them
    const double spike[] = { 6.1227094034254285e-17, 0.999914327574007,   -0.013089595571344394,
                             4.8456057094745893e-12, 0.99991432757400689, -0.013089595571344464,
                             6.1227094034254285e-17, 0.999914327574007,   -0.013089595571344394,
                             0.002181472927135717,   0.9999119483629606,  -0.013089564425765773,
                             0.002181472926246218,   0.99991194795524396, -0.013089595571344394 };
    const double* polys[] = { quad, tri, spike };
    const int nv[]        = { 4, 3, 5 };
    for( int k = 0; k < 3; k++ )
    {
        double ag = girard.area_spherical_polygon( polys[k], nv[k], 1. );
        double av = vos.area_spherical_polygon( polys[k], nv[k], 1. );
        std::cout << "  polygon " << k << ": girard " << ag << " vos " << av << "\n";
        CHECK_REAL_EQUAL( av, ag, 1.e-14 );
    }
}
