// Lloyd smoothing of a quad grid built in memory, so the test needs no mesh file or I/O library.
// With the skin fixed, the uniform grid is the only fixed point of the Lloyd iteration, so a perturbed
// grid has to relax back to it.

#include "TestUtil.hpp"
#include "moab/Core.hpp"
#include "moab/LloydSmoother.hpp"

#include <cmath>
#include <iostream>
#include <vector>

using namespace moab;

void test_smooth_coords();
void test_smooth_coords_tag();
void test_centroid_tag_removed();
void test_no_elements();

int main()
{
    int err = 0;
    err += RUN_TEST( test_smooth_coords );
    err += RUN_TEST( test_smooth_coords_tag );
    err += RUN_TEST( test_centroid_tag_removed );
    err += RUN_TEST( test_no_elements );
    return err;
}

static const int N    = 6;  // vertices per side
static const double H = 1.0 / ( N - 1 );

// Unit square split into (N-1)x(N-1) quads; interior vertices are moved by a fixed, non-symmetric amount.
static void make_perturbed_grid( Interface& mb, std::vector< EntityHandle >& verts, Range& quads )
{
    verts.resize( N * N );
    for( int j = 0; j < N; j++ )
        for( int i = 0; i < N; i++ )
        {
            double x[3] = { i * H, j * H, 0.0 };
            if( i > 0 && i < N - 1 && j > 0 && j < N - 1 )
            {
                x[0] += 0.3 * H * std::sin( 1.0 + i + 2 * j );
                x[1] += 0.3 * H * std::cos( 2.0 + 3 * i + j );
            }
            CHECK_ERR( mb.create_vertex( x, verts[j * N + i] ) );
        }
    for( int j = 0; j < N - 1; j++ )
        for( int i = 0; i < N - 1; i++ )
        {
            EntityHandle conn[4] = { verts[j * N + i], verts[j * N + i + 1], verts[( j + 1 ) * N + i + 1],
                                     verts[( j + 1 ) * N + i] };
            EntityHandle q;
            CHECK_ERR( mb.create_element( MBQUAD, conn, 4, q ) );
            quads.insert( q );
        }
}

static void check_uniform( const std::vector< double >& xyz, double tol )
{
    for( int j = 0; j < N; j++ )
        for( int i = 0; i < N; i++ )
        {
            const double* x = &xyz[3 * ( j * N + i )];
            CHECK_REAL_EQUAL( i * H, x[0], tol );
            CHECK_REAL_EQUAL( j * H, x[1], tol );
            CHECK_REAL_EQUAL( 0.0, x[2], tol );
        }
}

void test_smooth_coords()
{
    Core mb;
    std::vector< EntityHandle > verts;
    Range quads;
    make_perturbed_grid( mb, verts, quads );

    LloydSmoother ll( &mb, NULL, quads, 0, 0, 1.0e-12 );
    CHECK_ERR( ll.perform_smooth() );
    CHECK( ll.num_its() > 1 );

    std::vector< double > xyz( 3 * verts.size() );
    CHECK_ERR( mb.get_coords( &verts[0], verts.size(), &xyz[0] ) );
    check_uniform( xyz, 1.0e-9 );
}

void test_smooth_coords_tag()
{
    Core mb;
    std::vector< EntityHandle > verts;
    Range quads;
    make_perturbed_grid( mb, verts, quads );

    std::vector< double > orig( 3 * verts.size() );
    CHECK_ERR( mb.get_coords( &verts[0], verts.size(), &orig[0] ) );
    Tag ctag;
    CHECK_ERR( mb.tag_get_handle( "vpos", 3, MB_TYPE_DOUBLE, ctag, MB_TAG_CREAT | MB_TAG_DENSE ) );
    CHECK_ERR( mb.tag_set_data( ctag, &verts[0], verts.size(), &orig[0] ) );

    // default tolerance: relative to the bounding box, with the residual reported along the way
    LloydSmoother ll( &mb, NULL, quads, ctag );
    ll.report_its( 1 );
    CHECK_ERR( ll.perform_smooth() );

    std::vector< double > xyz( 3 * verts.size() );
    CHECK_ERR( mb.tag_get_data( ctag, &verts[0], verts.size(), &xyz[0] ) );
    check_uniform( xyz, 1.0e-4 );

    // smoothing a tag leaves the coordinates alone
    std::vector< double > after( 3 * verts.size() );
    CHECK_ERR( mb.get_coords( &verts[0], verts.size(), &after[0] ) );
    for( size_t k = 0; k < orig.size(); k++ )
        CHECK_REAL_EQUAL( orig[k], after[k], 0.0 );
}

void test_centroid_tag_removed()
{
    Core mb;
    std::vector< EntityHandle > verts;
    Range quads;
    make_perturbed_grid( mb, verts, quads );

    // the smoother made the fixed-vertex tag itself, and deletes that one only when it goes away
    {
        std::vector< Tag > before, after;
        LloydSmoother ll( &mb, NULL, quads );
        CHECK_ERR( ll.perform_smooth() );
        CHECK_ERR( mb.tag_get_tags( before ) );
        // a second pass must still work after the first removed its work tag, and must not add another
        CHECK_ERR( ll.perform_smooth() );
        CHECK_ERR( mb.tag_get_tags( after ) );
        CHECK_EQUAL( before.size(), after.size() );
    }

    Tag centroid;
    CHECK_EQUAL( MB_TAG_NOT_FOUND, mb.tag_get_handle( "LLOYD_SMOOTHER_CENTROID", 3, MB_TYPE_DOUBLE, centroid ) );
}

void test_no_elements()
{
    Core mb;
    Range empty;
    LloydSmoother ll( &mb, NULL, empty );
    CHECK_EQUAL( MB_FAILURE, ll.perform_smooth() );
}
