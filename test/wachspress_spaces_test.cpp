#include "moab/Core.hpp"
#include "moab/Remapping/WachspressSpaces.hpp"
#include "TestUtil.hpp"

#include <cmath>
#include <vector>

using namespace moab;

#ifndef MOAB_HAVE_EIGEN3

int main()
{
    return 0;
}

#else

typedef Eigen::Vector2d Vec2;
typedef std::vector< Vec2 > Polygon;

// irregular convex polygons with 3 to 7 vertices, one very short edge, and a rectangle
static std::vector< Polygon > polygons()
{
    std::vector< Polygon > list;
    for( int n = 3; n < 8; ++n )
    {
        Polygon p;
        for( int i = 0; i < n; ++i )
        {
            const double a = 2.0 * M_PI * ( i + 0.25 * std::sin( 3.0 * i + n ) ) / n;
            p.push_back( Vec2( 5.0 + 1.3 * std::cos( a ), -2.0 + 0.8 * std::sin( a ) ) );
        }
        list.push_back( p );
    }
    const Vec2 rect[4] = { Vec2( 0, 0 ), Vec2( 3, 0 ), Vec2( 3, 1 ), Vec2( 0, 1 ) };
    list.push_back( Polygon( rect, rect + 4 ) );
    const Vec2 tiny[5] = { Vec2( 0, 0 ), Vec2( 1, 0 ), Vec2( 1.001, 0.0008 ), Vec2( 1, 1 ), Vec2( 0, 1 ) };
    list.push_back( Polygon( tiny, tiny + 5 ) );
    return list;
}

static std::vector< Vec2 > inner_points( const WachspressPolygon& cell )
{
    std::vector< Vec2 > x;
    std::vector< double > w;
    cell.quadrature( 4, x, w, 0.0 );
    return x;
}

// distance of the samples of f to the span of the sampled basis
static double misfit( const Eigen::MatrixXd& basis, const Eigen::VectorXd& f )
{
    return ( basis * basis.colPivHouseholderQr().solve( f ) - f ).lpNorm< Eigen::Infinity >() /
           f.lpNorm< Eigen::Infinity >();
}

void test_spaces_contain_polynomials()
{
    const std::vector< Polygon > list = polygons();
    for( size_t c = 0; c < list.size(); ++c )
        for( int order = 0; order < 2; ++order )
        {
            WachspressPolygon cell;
            CHECK_ERR( cell.init( list[c], order ) );
            const std::vector< Vec2 > x = inner_points( cell );
            const int m                 = static_cast< int >( x.size() );
            Eigen::MatrixXd flux( 2 * m, cell.num_flux() ), scalar( m, cell.num_scalar() );
            WachspressPolygon::Values v;
            for( int q = 0; q < m; ++q )
            {
                cell.evaluate( x[q], v );
                flux.middleRows( 2 * q, 2 ) = v.flux.transpose();
                scalar.row( q )             = v.scalar.transpose();
            }
            CHECK_EQUAL( cell.num_flux(), static_cast< int >( flux.colPivHouseholderQr().rank() ) );
            CHECK_EQUAL( cell.num_scalar(), static_cast< int >( scalar.colPivHouseholderQr().rank() ) );
            for( int i = 0; i <= order + 1; ++i )
                for( int j = 0; i + j <= order + 1; ++j )
                {
                    Eigen::VectorXd s( m ), fx = Eigen::VectorXd::Zero( 2 * m ), fy = fx, radial = fx;
                    for( int q = 0; q < m; ++q )
                    {
                        s( q )          = std::pow( x[q].x(), i ) * std::pow( x[q].y(), j );
                        fx( 2 * q )     = s( q );
                        fy( 2 * q + 1 ) = s( q );
                        radial.segment( 2 * q, 2 ) = s( q ) * x[q];
                    }
                    CHECK( misfit( scalar, s ) < 1.0e-9 );
                    if( i + j > order ) continue;
                    CHECK( misfit( flux, fx ) < 1.0e-9 );
                    CHECK( misfit( flux, fy ) < 1.0e-9 );
                    CHECK( misfit( flux, radial ) < 1.0e-9 );
                }
        }
}

// normal trace on edge i: 1 for flux function i, 2 - 4 r for its moment, 0 for everything else
void test_normal_traces()
{
    const std::vector< Polygon > list = polygons();
    for( size_t c = 0; c < list.size(); ++c )
        for( int order = 0; order < 2; ++order )
        {
            WachspressPolygon cell;
            CHECK_ERR( cell.init( list[c], order ) );
            WachspressPolygon::Values v;
            const int n = cell.num_edges();
            for( int i = 0; i < n; ++i )
                for( int q = 0; q <= 8; ++q )
                {
                    const double r = q / 8.0;
                    const Vec2 d   = cell.vertex( ( i + 1 ) % n ) - cell.vertex( i );
                    cell.evaluate( cell.vertex( i ) + r * d, v );
                    for( int f = 0; f < cell.num_flux(); ++f )
                    {
                        const double expected = f == i ? 1.0 : order && f == n + i ? 2.0 - 4.0 * r : 0.0;
                        CHECK_REAL_EQUAL( expected, v.flux( f, 0 ) * d.y() - v.flux( f, 1 ) * d.x(), 1.0e-10 );
                    }
                }
        }
}

// int_cell div v and the discrete Stokes identities int_cell curl s = boundary integral, which
// fail silently when the quadrature misses a short edge
void test_quadrature_on_short_edges()
{
    const std::vector< Polygon > list = polygons();
    for( size_t c = 0; c < list.size(); ++c )
        for( int order = 0; order < 2; ++order )
        {
            WachspressPolygon cell;
            CHECK_ERR( cell.init( list[c], order ) );
            double error[2];
            for( int graded = 0; graded < 2; ++graded )
            {
                std::vector< Vec2 > x;
                std::vector< double > w;
                cell.quadrature( 6, x, w, graded ? 3.0 : 0.0 );
                WachspressPolygon::Values v;
                Eigen::MatrixXd sum = Eigen::MatrixXd::Zero( cell.num_scalar(), 2 );
                double area         = 0.0;
                for( size_t q = 0; q < x.size(); ++q )
                {
                    cell.evaluate( x[q], v );
                    sum += w[q] * v.scalar_curl;
                    area += w[q];
                }
                CHECK_REAL_EQUAL( cell.area(), area, 1.0e-12 * cell.area() );
                // int curl s = int s t over the boundary: each boundary function has a known edge mean
                const int n = cell.num_edges();
                for( int i = 0; i < n; ++i )
                {
                    const int j       = ( i + 1 ) % n;
                    const Vec2 d      = cell.vertex( j ) - cell.vertex( i );
                    const double mean = order ? 1.0 / 3.0 : 0.5;
                    // curl s = ( s_y, -s_x ), so its integral is minus the boundary integral of s t
                    sum.row( i ) += mean * d.transpose();
                    sum.row( j ) += mean * d.transpose();
                    if( order ) sum.row( n + i ) += mean * d.transpose();
                }
                error[graded] = sum.cwiseAbs().maxCoeff();
            }
            CHECK( error[1] < 2.0e-3 * std::sqrt( cell.area() ) );
            if( c + 1 == list.size() ) CHECK( error[1] < 0.2 * error[0] );
        }
}

// On a small cell the gnomonic chart is flat, so the order 0 flux space and the basis the mimetic
// edge map uses give the same flux through a segment inside the cell.
void test_matches_mimetic_edge_basis()
{
    Core core;
    Interface* mb = &core;
    const double size = 1.0e-4;
    const int n       = 5;
    EntityHandle vertices[n], cell, inside[2];
    Polygon p;
    for( int i = 0; i < n; ++i )
    {
        const double a = 2.0 * M_PI * ( i + 0.2 * std::sin( 3.0 * i ) ) / n;
        p.push_back( size * Vec2( 1.2 * std::cos( a ), std::sin( a ) ) );
        const double x[3] = { p[i].x(), p[i].y(), std::sqrt( 1.0 - p[i].squaredNorm() ) };
        CHECK_ERR( mb->create_vertex( x, vertices[i] ) );
    }
    CHECK_ERR( mb->create_element( MBPOLYGON, vertices, n, cell ) );
    EntityHandle set;
    CHECK_ERR( mb->create_meshset( MESHSET_SET, set ) );
    Range edges;
    CHECK_ERR( mb->get_adjacencies( &cell, 1, 1, true, edges ) );
    CHECK_ERR( mb->add_entities( set, edges ) );
    CHECK_ERR( mb->add_entities( set, &cell, 1 ) );
    int id = 0;
    for( int i = 0; i < n; ++i ) CHECK_ERR( mb->tag_set_data( mb->globalId_tag(), vertices + i, 1, &++id ) );
    for( Range::iterator it = edges.begin(); it != edges.end(); ++it )
        CHECK_ERR( mb->tag_set_data( mb->globalId_tag(), &*it, 1, &++id ) );
    EdgeDofTopology topology;
    CHECK_ERR( topology.build( mb, set ) );
    SphericalP0Reconstruction reconstruction;
    CHECK_ERR( build_spherical_p0_reconstruction( mb, cell, topology, reconstruction, MIMETIC_WACHSPRESS_BASIS ) );

    const Vec2 end[2] = { size * Vec2( -0.5, 0.1 ), size * Vec2( 0.4, 0.45 ) };
    for( int e = 0; e < 2; ++e )
    {
        const double x[3] = { end[e].x(), end[e].y(), std::sqrt( 1.0 - end[e].squaredNorm() ) };
        CHECK_ERR( mb->create_vertex( x, inside[e] ) );
    }
    Eigen::RowVectorXd row;
    CHECK_ERR( spherical_p0_segment_functional( mb, reconstruction, inside[0], inside[1], row ) );

    WachspressPolygon space;
    CHECK_ERR( space.init( p, 0 ) );
    std::vector< double > r, w;
    WachspressPolygon::gauss_unit_interval( 10, r, w );
    Eigen::VectorXd flux = Eigen::VectorXd::Zero( n );
    const Vec2 d         = end[1] - end[0];
    WachspressPolygon::Values v;
    for( size_t q = 0; q < r.size(); ++q )
    {
        space.evaluate( end[0] + r[q] * d - space.centroid(), v );
        flux += w[q] * ( v.flux.col( 0 ) * d.y() - v.flux.col( 1 ) * d.x() );
    }
    double largest = 0.0;
    for( size_t i = 0; i < topology.incidences().size(); ++i )
    {
        const CellEdgeIncidence& inc = topology.incidences()[i];
        const double mapped          = inc.orientation * row( reconstruction.global_columns[inc.local_edge] );
        largest                      = std::max( largest, std::abs( mapped ) );
        CHECK_REAL_EQUAL( mapped, flux( inc.local_edge ), 1.0e-7 );
    }
    CHECK( largest > 0.1 );
}

void test_rejects_bad_cells()
{
    WachspressPolygon cell;
    const Vec2 dart[4] = { Vec2( 0, 0 ), Vec2( 1, 0 ), Vec2( 0.2, 0.2 ), Vec2( 0, 1 ) };
    const Vec2 flat[4] = { Vec2( 0, 0 ), Vec2( 1, 0 ), Vec2( 2, 0 ), Vec2( 0, 1 ) };
    Polygon reversed   = polygons()[2];
    std::reverse( reversed.begin(), reversed.end() );
    CHECK( MB_SUCCESS != cell.init( Polygon( dart, dart + 4 ), 0 ) );
    CHECK( MB_SUCCESS != cell.init( Polygon( flat, flat + 4 ), 0 ) );
    CHECK( MB_SUCCESS != cell.init( reversed, 0 ) );
    CHECK( MB_SUCCESS != cell.init( polygons()[0], 2 ) );
}

int main()
{
    int failures = 0;
    failures += RUN_TEST( test_spaces_contain_polynomials );
    failures += RUN_TEST( test_normal_traces );
    failures += RUN_TEST( test_quadrature_on_short_edges );
    failures += RUN_TEST( test_matches_mimetic_edge_basis );
    failures += RUN_TEST( test_rejects_bad_cells );
    return failures;
}

#endif
