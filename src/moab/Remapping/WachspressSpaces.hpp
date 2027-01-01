#ifndef MOAB_REMAPPING_WACHSPRESS_SPACES_HPP
#define MOAB_REMAPPING_WACHSPRESS_SPACES_HPP

#include "moab/Remapping/MimeticEdgeMap.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#include <cmath>
#include <vector>

namespace moab
{

/** \brief Finite element spaces on one planar, strictly convex polygon, for solvers.
 *
 * Three spaces that form a discrete complex, scalar --curl--> flux --div--> pressure, with
 * curl s = (ds/dy, -ds/dx):
 *
 * order 0
 *   - scalar: the n Wachspress coordinates, one dof per vertex.
 *   - flux: one dof per edge, the OUTWARD flux. This is the span MIMETIC_WACHSPRESS_BASIS uses
 *     (Whitney forms of Gillette, Rand and Bajaj, arXiv 1405.6978), here written as
 *     x / (2 area) + curl( sum_i s_i lambda_i ). The two forms are equal.
 *   - pressure: constants.
 *
 * order 1
 *   - scalar: 2n quadratic serendipity functions made of products lambda_a lambda_b, after
 *     Rand, Gillette and Bajaj (Math. Comp. 83, 2014). Bernstein form: one dof per vertex, one per edge.
 *     The weights of the diagonal products are the least norm solution of the six
 *     quadratic precision conditions, not the closed form of that paper.
 *   - flux: curl(scalar) + x P1. Dofs: outward flux per edge, one linear moment per edge (the
 *     same sign from both cells), two interior functions with zero normal trace.
 *   - pressure: linears.
 *
 * Flux normal traces on an edge depend on that edge's dofs only, so the space is H(div)
 * conforming, and the divergence of every flux function is in the pressure space. All points
 * are relative to `centroid()`. Cells that are not strictly convex are rejected. */
class WachspressPolygon
{
  public:
    struct Values
    {
        Eigen::VectorXd scalar;
        Eigen::MatrixX2d scalar_curl;
        Eigen::MatrixX2d flux;
        Eigen::VectorXd divergence;
        Eigen::VectorXd pressure;
    };

    ErrorCode init( const std::vector< Eigen::Vector2d >& polygon, int space_order )
    {
        n_     = static_cast< int >( polygon.size() );
        order_ = space_order;
        if( n_ < 3 || order_ < 0 || order_ > 1 )
            MB_CHK_SET_ERR( MB_FAILURE, "Wachspress spaces need a polygon and order 0 or 1" );

        centroid_.setZero();
        area_ = 0.0;
        for( int i = 0; i < n_; ++i )
        {
            const Eigen::Vector2d a = polygon[i] - polygon[0], b = polygon[next( i )] - polygon[0];
            area_ += 0.5 * cross( a, b );
            centroid_ += ( a + b ) * cross( a, b ) / 6.0;
        }
        if( area_ <= 0.0 ) MB_CHK_SET_ERR( MB_FAILURE, "Polygon is degenerate or not counter-clockwise" );
        centroid_ = polygon[0] + centroid_ / area_;
        scale_    = std::sqrt( area_ );

        vertices_.resize( n_ );
        for( int i = 0; i < n_; ++i ) vertices_[i] = polygon[i] - centroid_;
        fan_area_.resize( n_ );
        for( int i = 0; i < n_; ++i )
        {
            const Eigen::Vector2d e0 = vertices_[i] - vertices_[( i + n_ - 1 ) % n_];
            const Eigen::Vector2d e1 = vertices_[next( i )] - vertices_[i];
            if( cross( e0, e1 ) <= 1.0e-10 * e0.norm() * e1.norm() )
                MB_CHK_SET_ERR( MB_FAILURE,
                                "Wachspress spaces need a strictly convex cell, vertex " << i << " is not" );
            fan_area_[i] = 0.5 * cross( vertices_[i], vertices_[next( i )] );
        }
        if( order_ == 1 ) build_serendipity_weights();
        build_potentials();
        return MB_SUCCESS;
    }

    int num_edges() const { return n_; }
    int num_scalar() const { return n_ * ( 1 + order_ ); }
    int num_flux() const { return order_ == 0 ? n_ : 2 * n_ + 2; }
    int num_pressure() const { return 1 + 2 * order_; }
    double area() const { return area_; }
    const Eigen::Vector2d& centroid() const { return centroid_; }
    /** Vertex relative to the centroid */
    const Eigen::Vector2d& vertex( int i ) const { return vertices_[i]; }

    void evaluate( const Eigen::Vector2d& x, Values& v ) const
    {
        std::vector< double > l;
        std::vector< Eigen::Vector2d > g;
        planar_wachspress_coordinates( vertices_, x, l, g );

        v.scalar.resize( num_scalar() );
        v.scalar_curl.resize( num_scalar(), 2 );
        if( order_ == 0 )
            for( int i = 0; i < n_; ++i ) set_scalar( v, i, l[i], g[i] );
        else
        {
            for( int i = 0; i < n_; ++i )
            {
                const int j = next( i );
                set_scalar( v, i, l[i] * l[i], 2.0 * l[i] * g[i] );
                set_scalar( v, n_ + i, 2.0 * l[i] * l[j], 2.0 * ( l[i] * g[j] + l[j] * g[i] ) );
            }
            for( size_t d = 0; d < diagonals_.size(); ++d )
            {
                const int a = diagonals_[d].first, b = diagonals_[d].second;
                const Eigen::Vector2d grad = 2.0 * ( l[a] * g[b] + l[b] * g[a] );
                v.scalar += 2.0 * l[a] * l[b] * weights_.col( d );
                v.scalar_curl += weights_.col( d ) * Eigen::RowVector2d( grad.y(), -grad.x() );
            }
        }

        v.flux.noalias() = potentials_.transpose() * v.scalar_curl;
        v.divergence     = Eigen::VectorXd::Zero( num_flux() );
        for( int i = 0; i < n_; ++i )
        {
            v.flux.row( i ) += x.transpose() / ( 2.0 * area_ );
            v.divergence( i ) = 1.0 / area_;
        }
        v.pressure      = Eigen::VectorXd::Ones( num_pressure() );
        for( int c = 0; c < 2 * order_; ++c )
        {
            const double q = x( c ) / scale_;
            v.flux.row( 2 * n_ + c ) += x.transpose() * q;
            v.divergence( 2 * n_ + c ) = 3.0 * q;
            v.pressure( 1 + c )        = q;
        }
    }

    /** Quadrature on the polygon: a collapsed Gauss rule with `points` x `points` nodes on the
     * triangles of the centroid fan. The basis is rational, so no rule is exact. Near a short edge it
     * varies on the length of that edge, and a fixed rule then loses accuracy without any sign of
     * it. So a triangle is split in four while it is larger than `grading` times its distance to
     * (or the length of) some edge. */
    void quadrature( int points,
                     std::vector< Eigen::Vector2d >& x,
                     std::vector< double >& w,
                     double grading = 3.0 ) const
    {
        x.clear();
        w.clear();
        std::vector< double > r, rw;
        gauss_unit_interval( points, r, rw );
        std::vector< Triangle > todo;
        for( int i = 0; i < n_; ++i )
            todo.push_back( Triangle( Eigen::Vector2d( 0.0, 0.0 ), vertices_[i], vertices_[next( i )] ) );
        while( !todo.empty() )
        {
            const Triangle t = todo.back();
            todo.pop_back();
            const Eigen::Vector2d ab = 0.5 * ( t.a + t.b ), bc = 0.5 * ( t.b + t.c ), ca = 0.5 * ( t.c + t.a );
            if( grading > 0.0 && too_large( t, ab, bc, ca, grading ) )
            {
                todo.push_back( Triangle( t.a, ab, ca ) );
                todo.push_back( Triangle( ab, t.b, bc ) );
                todo.push_back( Triangle( ca, bc, t.c ) );
                todo.push_back( Triangle( ab, bc, ca ) );
                continue;
            }
            const double jacobian = std::abs( cross( t.b - t.a, t.c - t.a ) );
            for( int i = 0; i < points; ++i )
                for( int j = 0; j < points; ++j )
                {
                    x.push_back( t.a + r[i] * ( ( t.b - t.a ) * ( 1.0 - r[j] ) + ( t.c - t.a ) * r[j] ) );
                    w.push_back( jacobian * rw[i] * r[i] * rw[j] );
                }
        }
    }

    /** Gauss Legendre nodes and weights on [0, 1] */
    static void gauss_unit_interval( int points, std::vector< double >& x, std::vector< double >& w )
    {
        x.resize( points );
        w.resize( points );
        for( int i = 0; i < points; ++i )
        {
            double z = std::cos( M_PI * ( i + 0.75 ) / ( points + 0.5 ) ), derivative = 1.0;
            for( int it = 0; it < 50; ++it )
            {
                double p0 = 1.0, p1 = z;
                for( int k = 2; k <= points; ++k )
                {
                    const double p2 = ( ( 2.0 * k - 1.0 ) * z * p1 - ( k - 1.0 ) * p0 ) / k;
                    p0              = p1;
                    p1              = p2;
                }
                derivative        = points * ( z * p1 - p0 ) / ( z * z - 1.0 );
                const double step = p1 / derivative;
                z -= step;
                if( std::abs( step ) < 1.0e-15 ) break;
            }
            x[i] = 0.5 * ( 1.0 - z );
            w[i] = 1.0 / ( ( 1.0 - z * z ) * derivative * derivative );
        }
    }

  private:
    struct Triangle
    {
        Eigen::Vector2d a, b, c;
        Triangle( const Eigen::Vector2d& p, const Eigen::Vector2d& q, const Eigen::Vector2d& r )
            : a( p ), b( q ), c( r )
        {
        }
    };

    static double cross( const Eigen::Vector2d& a, const Eigen::Vector2d& b ) { return a.x() * b.y() - a.y() * b.x(); }
    int next( int i ) const { return ( i + 1 ) % n_; }

    static void set_scalar( Values& v, int i, double value, const Eigen::Vector2d& grad )
    {
        v.scalar( i ) = value;
        v.scalar_curl.row( i ) << grad.y(), -grad.x();
    }

    bool too_large( const Triangle& t, const Eigen::Vector2d& ab, const Eigen::Vector2d& bc, const Eigen::Vector2d& ca,
                    double grading ) const
    {
        const double size = std::max( ( t.a - t.b ).norm(), std::max( ( t.b - t.c ).norm(), ( t.c - t.a ).norm() ) );
        const Eigen::Vector2d probe[7] = { t.a, t.b, t.c, ab, bc, ca, ( t.a + t.b + t.c ) / 3.0 };
        for( int i = 0; i < n_; ++i )
        {
            const Eigen::Vector2d middle = 0.5 * ( vertices_[i] + vertices_[next( i )] );
            double distance              = ( probe[0] - middle ).norm();
            for( int p = 1; p < 7; ++p ) distance = std::min( distance, ( probe[p] - middle ).norm() );
            if( size > grading * std::max( distance, ( vertices_[next( i )] - vertices_[i] ).norm() ) ) return true;
        }
        return false;
    }

    // Each quadratic q is sum_ab Q(v_a, v_b) lambda_a lambda_b with Q its polar form. Moving every
    // diagonal product onto the boundary products keeps this exact when, for each diagonal d = (a, b),
    // sum_i w_id Q(v_i, v_i) + sum_i w_(n+i)d Q(v_i, v_(i+1)) = Q(v_a, v_b) for all quadratics.
    void build_serendipity_weights()
    {
        diagonals_.clear();
        for( int a = 0; a < n_; ++a )
            for( int b = a + 2; b < n_; ++b )
                if( a != 0 || b != n_ - 1 ) diagonals_.push_back( std::make_pair( a, b ) );
        weights_ = Eigen::MatrixXd::Zero( 2 * n_, static_cast< Eigen::Index >( diagonals_.size() ) );
        if( diagonals_.empty() ) return;
        Eigen::MatrixXd lhs( 6, 2 * n_ ), rhs( 6, weights_.cols() );
        for( int i = 0; i < n_; ++i )
        {
            lhs.col( i )      = polar( i, i );
            lhs.col( n_ + i ) = polar( i, next( i ) );
        }
        for( size_t d = 0; d < diagonals_.size(); ++d )
            rhs.col( d ) = polar( diagonals_[d].first, diagonals_[d].second );
        weights_ = lhs.completeOrthogonalDecomposition().solve( rhs );
    }

    Eigen::Matrix< double, 6, 1 > polar( int a, int b ) const
    {
        const Eigen::Vector2d p = vertices_[a] / scale_, q = vertices_[b] / scale_;
        Eigen::Matrix< double, 6, 1 > value;
        value << 1.0, 0.5 * ( p.x() + q.x() ), 0.5 * ( p.y() + q.y() ), p.x() * q.x(), p.y() * q.y(),
            0.5 * ( p.x() * q.y() + p.y() * q.x() );
        return value;
    }

    // Column f holds the scalar coefficients whose curl, added to the radial part of flux function f,
    // gives that function its normal trace: (scalar jump along an edge) = (wanted flux) - (radial flux).
    void build_potentials()
    {
        potentials_ = Eigen::MatrixXd::Zero( num_scalar(), num_flux() );
        for( int f = 0; f < n_; ++f )
        {
            for( int i = 0; i + 1 < n_; ++i )
                potentials_( i + 1, f ) = potentials_( i, f ) + ( i == f ? 1.0 : 0.0 ) - fan_area_[i] / area_;
            if( order_ == 1 )
                for( int i = 0; i < n_; ++i )
                    potentials_( n_ + i, f ) = 0.5 * ( potentials_( i, f ) + potentials_( next( i ), f ) );
        }
        if( order_ == 0 ) return;
        for( int i = 0; i < n_; ++i ) potentials_( n_ + i, n_ + i ) = 1.0;
        for( int c = 0; c < 2; ++c )
        {
            const int f = 2 * n_ + c;
            for( int i = 0; i < n_; ++i )
            {
                const double q0 = vertices_[i]( c ) / scale_, q1 = vertices_[next( i )]( c ) / scale_;
                if( i + 1 < n_ ) potentials_( i + 1, f ) = potentials_( i, f ) - fan_area_[i] * ( q0 + q1 );
                potentials_( n_ + i, f ) = potentials_( i, f ) - fan_area_[i] * q0;
            }
        }
    }

    int n_ = 0, order_ = 0;
    double area_ = 0.0, scale_ = 1.0;
    Eigen::Vector2d centroid_ = Eigen::Vector2d::Zero();
    std::vector< Eigen::Vector2d > vertices_;
    std::vector< double > fan_area_;
    std::vector< std::pair< int, int > > diagonals_;
    Eigen::MatrixXd weights_;     ///< serendipity functions x diagonals
    Eigen::MatrixXd potentials_;  ///< scalar functions x flux functions
};

}  // namespace moab

#endif  // MOAB_HAVE_EIGEN3

#endif
