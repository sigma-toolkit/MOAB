/** @example WachspressFlow2D.cpp
 * \brief Incompressible Navier Stokes in 2D on convex polygons with the Wachspress flux basis \n
 *
 * <b>To run</b>: ./WachspressFlow2D --mesh hex -n 16 --order 1 \n
 * <b>Self check</b>: ./WachspressFlow2D --verify \n
 *
 * Serial demonstration on the plane. It uses the edge flux basis of MimeticEdgeMap (MIMETIC_WACHSPRESS_BASIS)
 * as a finite element in a flow solver instead of a remapper. Unknowns are edge fluxes u, vertex vorticity w
 * and cell Bernoulli pressure P = p + |u|^2 / 2:
 *
 *     ( w, s ) - ( u, curl s )                          = boundary integral of s (g . t)
 *     ( u_t, v ) + ( w z x u, v ) + nu ( curl w, v ) - ( P, div v ) = ( f, v )
 *     ( div u, q )                                      = 0
 *
 * The normal velocity on the boundary is imposed strongly and the tangential one weakly (first line).
 * The mesh is the box [-1/2, 1/2]^2, generated or read from a file.
 *
 * Two time steppers, both BDF with linearly implicit convection:
 *  - coupled:   one saddle point solve per step. div u is zero at every point, up to the linear solver.
 *  - splitting: the consistent splitting of Nebulishvili et al., arXiv 2612.47581: one pressure Poisson solve
 *               and one momentum solve per step, with their Leray projection of the old velocities. Here the
 *               Poisson problem is solved in mixed form on the same spaces.
 *
 * Time step: the vorticity in the convective term is extrapolated, which limits dt. On the cavity at Re 400 every
 * run with dt |u| / h up to 0.5 (order 0) or 0.25 (order 1) was right. Above that explicit convection blows up, and
 * implicit convection can stay bounded with a wrong, unsteady flow. The code warns above these values.
 *
 * The interior penalty viscosity of that paper is not used: on order 0 spaces it converges to a wrong solution,
 * because their gradients miss the shear. */

#include "moab/Core.hpp"
#include "moab/ProgOptions.hpp"
#include "moab/Remapping/WachspressSpaces.hpp"

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>

#ifndef MOAB_HAVE_EIGEN3

int main()
{
    std::cout << "WachspressFlow2D needs MOAB built with Eigen3.\n";
    return 0;
}

#else

#include <Eigen/SparseLU>

using namespace moab;

typedef Eigen::Vector2d Vec2;
typedef Eigen::VectorXd Vec;
typedef Eigen::SparseMatrix< double > SpMat;
typedef Eigen::Triplet< double > Trip;

struct Options
{
    std::string mesh = "quad", file, output, problem = "vortex", scheme = "coupled";
    int n = 16, order = 0, bdf = 2, pressure_order = 0, quadrature = 6;
    double nu = 0.025, dt = 0.01, time = 0.2, jitter = 0.25, gradient_force = 0.0, grading = 3.0;
    bool periodic = false, no_leray = false, explicit_convection = false, no_convection = false;
};

// ---------------------------------------------------------------------------------------------- problems

/** Boundary data, initial data and, for the vortex, the exact solution. */
struct Problem
{
    bool cavity;
    double nu, beta;

    // the vortex is eq. 24 of arXiv 2612.47581. beta adds the gradient force f = beta grad( x^3 + y^3 ).
    Vec2 velocity( const Vec2& x, double t ) const
    {
        if( cavity ) return Vec2( x.y() > 0.5 - 1.0e-9 ? 1.0 : 0.0, 0.0 );
        const double q = 2.0 * M_PI, decay = std::exp( -q * q * nu * t );
        return decay * Vec2( -std::sin( q * x.y() ), std::sin( q * x.x() ) );
    }
    double vorticity( const Vec2& x, double t ) const
    {
        const double q = 2.0 * M_PI;
        return q * std::exp( -q * q * nu * t ) * ( std::cos( q * x.x() ) + std::cos( q * x.y() ) );
    }
    double bernoulli( const Vec2& x, double t ) const
    {
        const double q = 2.0 * M_PI, decay = std::exp( -q * q * nu * t );
        return -std::cos( q * x.x() ) * std::cos( q * x.y() ) * decay * decay + 0.5 * velocity( x, t ).squaredNorm() +
               beta * ( x.x() * x.x() * x.x() + x.y() * x.y() * x.y() );
    }
    Vec2 force( const Vec2& x ) const { return 3.0 * beta * Vec2( x.x() * x.x(), x.y() * x.y() ); }
};

// ---------------------------------------------------------------------------------------------- mesh

typedef std::vector< Vec2 > Polygon;

static Polygon clip( const Polygon& p, int axis, double side )
{
    Polygon out;
    for( size_t i = 0; i < p.size(); ++i )
    {
        const Vec2 &a = p[i], &b = p[( i + 1 ) % p.size()];
        const double da = side * a( axis ) - 0.5, db = side * b( axis ) - 0.5;
        if( da <= 1.0e-13 ) out.push_back( a );
        if( ( da < -1.0e-13 && db > 1.0e-13 ) || ( da > 1.0e-13 && db < -1.0e-13 ) )
            out.push_back( a + ( b - a ) * ( da / ( da - db ) ) );
    }
    return out;
}

static std::vector< Polygon > generate( const Options& opt )
{
    std::vector< Polygon > cells;
    const int n = opt.n;
    if( opt.mesh == "hex" )
    {
        // honeycomb with n columns, clipped to the box so that opposite sides match
        const int rows  = 2 * std::max( 1, static_cast< int >( std::lround( n / std::sqrt( 3.0 ) ) ) );
        const double dx = 1.0 / n, dy = 1.0 / rows;
        for( int j = 0; j <= rows; ++j )
            for( int i = 0; i <= n; ++i )
            {
                const Vec2 c( -0.5 + ( i + 0.5 * ( j % 2 ) ) * dx, -0.5 + j * dy );
                const double hx[6] = { 0.0, 0.5, 0.5, 0.0, -0.5, -0.5 };
                const double hy[6] = { -2.0 / 3.0, -1.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0, -1.0 / 3.0 };
                Polygon p( 6 );
                for( int k = 0; k < 6; ++k ) p[k] = c + Vec2( hx[k] * dx, hy[k] * dy );
                for( int axis = 0; axis < 2; ++axis )
                    for( int side = -1; side < 2; side += 2 ) p = clip( p, axis, side );
                double area = 0.0;
                for( size_t k = 0; k < p.size(); ++k )
                {
                    const Vec2 a = p[k] - p[0], b = p[( k + 1 ) % p.size()] - p[0];
                    area += 0.5 * ( a.x() * b.y() - a.y() * b.x() );
                }
                if( p.size() > 2 && area > 1.0e-12 ) cells.push_back( p );
            }
        return cells;
    }
    // quad, smooth or jitter: n x n quadrilaterals. The jitter is a fixed hash, the same on every machine.
    std::vector< Vec2 > v( ( n + 1 ) * ( n + 1 ) );
    for( int i = 0; i <= n; ++i )
        for( int j = 0; j <= n; ++j )
        {
            Vec2 x( -0.5 + double( i ) / n, -0.5 + double( j ) / n );
            if( opt.mesh == "smooth" )
                x += Vec2::Constant( 0.05 * std::sin( 2.0 * M_PI * x.x() ) * std::sin( 2.0 * M_PI * x.y() ) );
            if( opt.mesh == "jitter" && i && j && i < n && j < n )
                for( int c = 0; c < 2; ++c )
                {
                    const double r = std::sin( 12.9898 * i + 78.233 * j + 37.719 * c ) * 43758.5453;
                    x( c ) += opt.jitter / n * ( 2.0 * ( r - std::floor( r ) ) - 1.0 );
                }
            v[i * ( n + 1 ) + j] = x;
        }
    for( int i = 0; i < n; ++i )
        for( int j = 0; j < n; ++j )
        {
            const int a = i * ( n + 1 ) + j;
            Polygon p( 4 );
            p[0] = v[a], p[1] = v[a + n + 1], p[2] = v[a + n + 2], p[3] = v[a + 1];
            cells.push_back( p );
        }
    return cells;
}

/** Create the polygons as MOAB cells, or read a file, then number vertices and edges from 1. */
static ErrorCode make_mesh( Interface* mb, const Options& opt )
{
    if( !opt.file.empty() )
        MB_CHK_SET_ERR( mb->load_file( opt.file.c_str() ), "Cannot read " << opt.file );
    else
    {
        std::map< std::pair< long, long >, EntityHandle > known;
        const std::vector< Polygon > cells = generate( opt );
        for( size_t c = 0; c < cells.size(); ++c )
        {
            std::vector< EntityHandle > conn;
            for( size_t k = 0; k < cells[c].size(); ++k )
            {
                // look one cell around in the key grid, so that rounding never splits a vertex
                const long kx = std::lround( cells[c][k].x() * 1.0e9 ), ky = std::lround( cells[c][k].y() * 1.0e9 );
                EntityHandle vertex = 0;
                for( long dx = -1; dx < 2 && !vertex; ++dx )
                    for( long dy = -1; dy < 2 && !vertex; ++dy )
                    {
                        std::map< std::pair< long, long >, EntityHandle >::const_iterator it =
                            known.find( std::make_pair( kx + dx, ky + dy ) );
                        if( it != known.end() ) vertex = it->second;
                    }
                if( !vertex )
                {
                    const double x[3] = { cells[c][k].x(), cells[c][k].y(), 0.0 };
                    MB_CHK_ERR( mb->create_vertex( x, vertex ) );
                    known[std::make_pair( kx, ky )] = vertex;
                }
                if( conn.empty() || ( conn.back() != vertex && conn.front() != vertex ) ) conn.push_back( vertex );
            }
            EntityHandle cell;
            const int size        = static_cast< int >( conn.size() );
            const EntityType type = size == 3 ? MBTRI : size == 4 ? MBQUAD : MBPOLYGON;
            MB_CHK_ERR( mb->create_element( type, &conn[0], size, cell ) );
        }
    }
    Range cells, edges, vertices;
    MB_CHK_ERR( mb->get_entities_by_dimension( 0, 2, cells ) );
    if( cells.empty() ) MB_CHK_SET_ERR( MB_FAILURE, "The mesh has no 2D cells" );
    MB_CHK_ERR( mb->get_adjacencies( cells, 1, true, edges, Interface::UNION ) );
    MB_CHK_ERR( mb->get_connectivity( cells, vertices ) );
    const Range* sets[2] = { &vertices, &edges };
    for( int s = 0; s < 2; ++s )
    {
        std::vector< int > ids( sets[s]->size() );
        for( size_t i = 0; i < ids.size(); ++i ) ids[i] = static_cast< int >( i ) + 1;
        MB_CHK_ERR( mb->tag_set_data( mb->globalId_tag(), *sets[s], &ids[0] ) );
    }
    return MB_SUCCESS;
}

// ---------------------------------------------------------------------------------------------- discrete spaces

/** Linear system with prescribed values on some unknowns. */
class ConstrainedSolver
{
  public:
    ErrorCode factor( const std::vector< Trip >& entries, int size, const std::vector< int >& fixed )
    {
        if( free_.empty() )
        {
            index_.assign( size, 0 );
            for( size_t i = 0; i < fixed.size(); ++i ) index_[fixed[i]] = -1 - static_cast< int >( i );
            for( int i = 0; i < size; ++i )
                if( index_[i] >= 0 )
                {
                    index_[i] = static_cast< int >( free_.size() );
                    free_.push_back( i );
                }
        }
        std::vector< Trip > inner, outer;
        inner.reserve( entries.size() );
        for( size_t k = 0; k < entries.size(); ++k )
        {
            const int r = index_[entries[k].row()], c = index_[entries[k].col()];
            if( r < 0 ) continue;
            if( c >= 0 ) inner.push_back( Trip( r, c, entries[k].value() ) );
            else outer.push_back( Trip( r, -1 - c, entries[k].value() ) );
        }
        const int m = static_cast< int >( free_.size() );
        SpMat a( m, m );
        a.setFromTriplets( inner.begin(), inner.end() );
        coupling_.resize( m, static_cast< int >( fixed.size() ) );
        coupling_.setFromTriplets( outer.begin(), outer.end() );
        if( !analyzed_ ) lu_.analyzePattern( a );
        analyzed_ = true;
        lu_.factorize( a );
        if( lu_.info() != Eigen::Success ) MB_CHK_SET_ERR( MB_FAILURE, "Sparse LU failed: " << lu_.lastErrorMessage() );
        return MB_SUCCESS;
    }
    Vec solve( const Vec& rhs, const Vec& values ) const
    {
        Vec b( static_cast< Eigen::Index >( free_.size() ) );
        for( size_t i = 0; i < free_.size(); ++i ) b( i ) = rhs( free_[i] );
        if( values.size() ) b -= coupling_ * values;
        const Vec y = lu_.solve( b );
        Vec x( static_cast< Eigen::Index >( index_.size() ) );
        for( size_t i = 0; i < index_.size(); ++i ) x( i ) = index_[i] >= 0 ? y( index_[i] ) : values( -1 - index_[i] );
        return x;
    }

  private:
    std::vector< int > index_, free_;
    SpMat coupling_;
    Eigen::SparseLU< SpMat > lu_;
    bool analyzed_ = false;
};

struct Cell
{
    WachspressPolygon space;
    EntityHandle handle;
    Vec sign;                                ///< per flux function, +1 when outward is the edge's own direction
    std::vector< int > flux, scalar;         ///< global dofs
    int pressure;                            ///< first pressure dof
    std::vector< Eigen::MatrixXd > rotation;  ///< per scalar function s: ( s z x u_j, u_i )
};

struct BoundaryEdge
{
    int cell, local, edge;
};

class Discretization
{
  public:
    int nf, ns, np, edges, vertices;
    std::vector< Cell > cells;
    std::vector< BoundaryEdge > boundary;
    std::vector< int > fixed_flux;
    /// mass( flux, flux ), curl( flux, scalar ), divergence( pressure, flux ), scalar_mass( scalar, scalar )
    std::vector< Trip > mass, curl, divergence, scalar_mass;
    SpMat M, K, B, M0;
    Options opt;

    ErrorCode build( Interface* mb, const Options& options )
    {
        opt = options;
        EdgeDofTopology topology;
        MB_CHK_ERR( topology.build( mb, 0 ) );
        Range all, verts;
        MB_CHK_ERR( mb->get_entities_by_dimension( 0, 2, all ) );
        MB_CHK_ERR( mb->get_connectivity( all, verts ) );

        // dof numbers. With periodic sides, entities that differ by a unit shift share one number.
        std::vector< int > edge_dof( topology.edges().size() ), edge_sign( edge_dof.size(), 1 ),
            vertex_dof( verts.size() );
        std::vector< double > x( 3 * verts.size() );
        MB_CHK_ERR( mb->get_coords( verts, &x[0] ) );
        std::map< std::pair< long, long >, int > vkey, ekey;
        for( size_t i = 0; i < vertex_dof.size(); ++i )
            vertex_dof[i] = number( vkey, Vec2( x[3 * i], x[3 * i + 1] ), static_cast< int >( i ) );
        for( size_t e = 0; e < edge_dof.size(); ++e )
        {
            const int a = verts.index( topology.edges()[e].low_vertex ),
                      b = verts.index( topology.edges()[e].high_vertex );
            const Vec2 p( x[3 * a], x[3 * a + 1] ), q( x[3 * b], x[3 * b + 1] ), d = q - p;
            edge_dof[e]  = number( ekey, 0.5 * ( p + q ), static_cast< int >( e ) );
            edge_sign[e] = !opt.periodic || d.x() > 1.0e-12 || ( std::abs( d.x() ) <= 1.0e-12 && d.y() > 0.0 ) ? 1 : -1;
        }
        edges    = opt.periodic ? static_cast< int >( ekey.size() ) : static_cast< int >( edge_dof.size() );
        vertices = opt.periodic ? static_cast< int >( vkey.size() ) : static_cast< int >( vertex_dof.size() );

        const int k = opt.order, nc = static_cast< int >( all.size() );
        nf = edges * ( 1 + k ) + 2 * k * nc;
        ns = vertices + k * edges;
        np = nc * ( 1 + 2 * k );
        cells.resize( nc );
        std::vector< int > uses( edges, 0 );
        for( int c = 0; c < nc; ++c )
        {
            Cell& cell  = cells[c];
            cell.handle = all[c];
            const EntityHandle* conn;
            int n;
            MB_CHK_ERR( mb->get_connectivity( cell.handle, conn, n ) );
            Polygon p( n );
            for( int i = 0; i < n; ++i )
            {
                const int v = verts.index( conn[i] );
                p[i]        = Vec2( x[3 * v], x[3 * v + 1] );
                cell.scalar.push_back( vertex_dof[v] );
            }
            MB_CHK_SET_ERR( cell.space.init( p, k ), "Cell " << c + 1 << " cannot carry the Wachspress spaces" );
            cell.sign = Vec::Ones( cell.space.num_flux() );
            cell.flux.resize( cell.space.num_flux() );
            cell.pressure = c * ( 1 + 2 * k );
        }
        for( size_t i = 0; i < topology.incidences().size(); ++i )
        {
            const CellEdgeIncidence& inc = topology.incidences()[i];
            Cell& cell                   = cells[all.index( inc.cell )];
            const int e                  = inc.edge_global_id - 1;  // make_mesh numbers the edges from 1
            cell.flux[inc.local_edge]    = edge_dof[e];
            cell.sign( inc.local_edge )  = inc.orientation * edge_sign[e];
            ++uses[edge_dof[e]];
        }
        for( int c = 0; c < nc; ++c )
        {
            Cell& cell  = cells[c];
            const int n = cell.space.num_edges();
            for( int i = 0; i < n; ++i )
            {
                if( uses[cell.flux[i]] == 1 )
                {
                    const BoundaryEdge be = { c, i, cell.flux[i] };
                    boundary.push_back( be );
                }
                if( k ) cell.flux[n + i] = edges + cell.flux[i], cell.scalar.push_back( vertices + cell.flux[i] );
            }
            if( k ) cell.flux[2 * n] = 2 * edges + 2 * c, cell.flux[2 * n + 1] = 2 * edges + 2 * c + 1;
        }
        for( int m = 0; m <= k; ++m )
            for( size_t b = 0; b < boundary.size(); ++b ) fixed_flux.push_back( m * edges + boundary[b].edge );
        assemble();
        return MB_SUCCESS;
    }

    /** Basis values at the cell's quadrature points, with global signs. fn( point, weight, values ). */
    template < typename Function >
    void integrate( const Cell& cell, Function fn ) const
    {
        std::vector< Vec2 > x;
        std::vector< double > w;
        cell.space.quadrature( opt.quadrature, x, w, opt.grading );
        WachspressPolygon::Values v;
        for( size_t q = 0; q < x.size(); ++q )
        {
            cell.space.evaluate( x[q], v );
            v.flux       = cell.sign.asDiagonal() * v.flux;
            v.divergence = cell.sign.cwiseProduct( v.divergence );
            fn( x[q] + cell.space.centroid(), w[q], v );
        }
    }

    /** entries of ( w z x u, v ) for the vorticity dofs w */
    void convection( const Vec& w, double factor, std::vector< Trip >& out ) const
    {
        for( size_t c = 0; c < cells.size(); ++c )
        {
            const Cell& cell  = cells[c];
            Eigen::MatrixXd a = Eigen::MatrixXd::Zero( cell.flux.size(), cell.flux.size() );
            for( size_t s = 0; s < cell.scalar.size(); ++s ) a += factor * w( cell.scalar[s] ) * cell.rotation[s];
            scatter( a, cell.flux, cell.flux, out );
        }
    }
    Vec convect( const Vec& w, const Vec& u ) const
    {
        std::vector< Trip > t;
        convection( w, 1.0, t );
        SpMat a( nf, nf );
        a.setFromTriplets( t.begin(), t.end() );
        return a * u;
    }

    template < typename Field >
    Vec flux_load( const Field& f ) const
    {
        Vec b = Vec::Zero( nf );
        for( size_t c = 0; c < cells.size(); ++c )
            integrate( cells[c], [&]( const Vec2& x, double w, const WachspressPolygon::Values& v ) {
                const Vec local = w * ( v.flux * f( x ) );
                for( size_t i = 0; i < cells[c].flux.size(); ++i ) b( cells[c].flux[i] ) += local( i );
            } );
        return b;
    }

    /** Flux dofs of a field on the boundary, and the integral of s ( g . t ) against the scalar functions. */
    template < typename Field >
    void boundary_data( const Field& g, Vec& normal, Vec& tangential ) const
    {
        const int nb = static_cast< int >( boundary.size() );
        normal       = Vec::Zero( nb * ( 1 + opt.order ) );
        tangential   = Vec::Zero( ns );
        std::vector< double > r, w;
        WachspressPolygon::gauss_unit_interval( 10, r, w );
        WachspressPolygon::Values v;
        for( int b = 0; b < nb; ++b )
        {
            const Cell& cell = cells[boundary[b].cell];
            const int i      = boundary[b].local;
            const Vec2 p = cell.space.vertex( i ), d = cell.space.vertex( ( i + 1 ) % cell.space.num_edges() ) - p;
            for( size_t q = 0; q < r.size(); ++q )
            {
                const Vec2 x = p + r[q] * d, value = g( x + cell.space.centroid() );
                const double flux = value.x() * d.y() - value.y() * d.x();
                normal( b ) += cell.sign( i ) * w[q] * flux;
                if( opt.order ) normal( nb + b ) += 0.75 * ( 2.0 - 4.0 * r[q] ) * w[q] * flux;
                cell.space.evaluate( x, v );
                for( size_t s = 0; s < cell.scalar.size(); ++s )
                    tangential( cell.scalar[s] ) += w[q] * value.dot( d ) * v.scalar( s );
            }
        }
    }

    double divergence_norm( const Vec& u ) const
    {
        double sum = 0.0;
        for( size_t c = 0; c < cells.size(); ++c )
        {
            const Vec local = gather( u, cells[c].flux );
            integrate( cells[c], [&]( const Vec2&, double w, const WachspressPolygon::Values& v ) {
                sum += w * std::pow( v.divergence.dot( local ), 2 );
            } );
        }
        return std::sqrt( sum );
    }

    static Vec gather( const Vec& x, const std::vector< int >& dofs )
    {
        Vec local( static_cast< Eigen::Index >( dofs.size() ) );
        for( size_t i = 0; i < dofs.size(); ++i ) local( i ) = x( dofs[i] );
        return local;
    }

  private:
    int number( std::map< std::pair< long, long >, int >& known, Vec2 x, int index ) const
    {
        if( !opt.periodic ) return index;
        for( int c = 0; c < 2; ++c ) x( c ) += 0.5 - std::floor( x( c ) + 0.5 );
        const long period = 100000000;
        const std::pair< long, long > key( std::lround( x.x() * period ) % period,
                                           std::lround( x.y() * period ) % period );
        for( long dx = -1; dx < 2; ++dx )
            for( long dy = -1; dy < 2; ++dy )
            {
                std::map< std::pair< long, long >, int >::const_iterator it = known.find(
                    std::make_pair( ( key.first + dx + period ) % period, ( key.second + dy + period ) % period ) );
                if( it != known.end() ) return it->second;
            }
        const int next = static_cast< int >( known.size() );
        known[key]     = next;
        return next;
    }

    static void scatter( const Eigen::MatrixXd& a, const std::vector< int >& r, const std::vector< int >& c,
                         std::vector< Trip >& out )
    {
        for( size_t i = 0; i < r.size(); ++i )
            for( size_t j = 0; j < c.size(); ++j ) out.push_back( Trip( r[i], c[j], a( i, j ) ) );
    }

    void assemble()
    {
        for( size_t c = 0; c < cells.size(); ++c )
        {
            Cell& cell = cells[c];
            const Eigen::Index f = cell.space.num_flux(), s = cell.space.num_scalar(), p = cell.space.num_pressure();
            Eigen::MatrixXd m = Eigen::MatrixXd::Zero( f, f ), k = Eigen::MatrixXd::Zero( f, s ),
                            b = Eigen::MatrixXd::Zero( p, f ), m0 = Eigen::MatrixXd::Zero( s, s );
            cell.rotation.assign( s, Eigen::MatrixXd::Zero( f, f ) );
            integrate( cell, [&]( const Vec2&, double w, const WachspressPolygon::Values& v ) {
                m.noalias() += w * v.flux * v.flux.transpose();
                k.noalias() += w * v.flux * v.scalar_curl.transpose();
                b.noalias() += w * v.pressure * v.divergence.transpose();
                m0.noalias() += w * v.scalar * v.scalar.transpose();
                const Eigen::MatrixXd cross = v.flux.col( 1 ) * v.flux.col( 0 ).transpose();
                for( Eigen::Index i = 0; i < s; ++i )
                    cell.rotation[i].noalias() += w * v.scalar( i ) * ( cross - cross.transpose() );
            } );
            std::vector< int > pd( p );
            for( int i = 0; i < p; ++i ) pd[i] = cell.pressure + i;
            scatter( m, cell.flux, cell.flux, mass );
            scatter( k, cell.flux, cell.scalar, curl );
            scatter( b, pd, cell.flux, divergence );
            scatter( m0, cell.scalar, cell.scalar, scalar_mass );
        }
        M.resize( nf, nf ), K.resize( nf, ns ), B.resize( np, nf ), M0.resize( ns, ns );
        M.setFromTriplets( mass.begin(), mass.end() );
        K.setFromTriplets( curl.begin(), curl.end() );
        B.setFromTriplets( divergence.begin(), divergence.end() );
        M0.setFromTriplets( scalar_mass.begin(), scalar_mass.end() );
    }
};

static void append( std::vector< Trip >& out, const std::vector< Trip >& block, int row, int col, double factor,
                    bool transpose = false )
{
    for( size_t i = 0; i < block.size(); ++i )
        out.push_back( transpose ? Trip( row + block[i].col(), col + block[i].row(), factor * block[i].value() )
                                 : Trip( row + block[i].row(), col + block[i].col(), factor * block[i].value() ) );
}

// ---------------------------------------------------------------------------------------------- flow solver

struct Result
{
    double velocity = 0.0, vorticity = 0.0, pressure = 0.0, divergence = 0.0, max_divergence = 0.0, energy = 0.0;
    double change = 0.0;  ///< max |u_new - u_old| / dt of the last step
    size_t cells  = 0;
    bool stable   = true;
};

class FlowSolver
{
  public:
    const Discretization& d;
    Problem problem;
    Vec u, w, P;
    double t = 0.0;

    FlowSolver( const Discretization& discretization, const Problem& p ) : d( discretization ), problem( p ) {}

    ErrorCode run( Result& result, bool print )
    {
        // BDF history weights, extrapolation weights, and the weight of the new value
        static const double history[3][3]       = { { 1.0, 0.0, 0.0 }, { 2.0, -0.5, 0.0 }, { 3.0, -1.5, 1.0 / 3.0 } };
        static const double extrapolation[3][3] = { { 1.0, 0.0, 0.0 }, { 2.0, -1.0, 0.0 }, { 3.0, -3.0, 1.0 } };
        static const double lead[3]             = { 1.0, 1.5, 11.0 / 6.0 };
        const Options& opt                      = d.opt;
        const int J = opt.bdf, Jp = opt.pressure_order > 0 ? opt.pressure_order : J;
        const double dt = opt.dt, a0 = lead[J - 1] / dt;
        const int steps = static_cast< int >( std::lround( opt.time / dt ) );

        const Vec force = problem.beta != 0.0
                              ? d.flux_load( [&]( const Vec2& x ) { return problem.force( x ); } )
                              : Vec( Vec::Zero( d.nf ) );
        std::vector< Vec > U, W;
        for( int i = 0; i < J; ++i ) MB_CHK_ERR( start( -i * dt, U, W ) );

        ConstrainedSolver momentum;
        bool factored = false;
        for( int step = 1; step <= steps; ++step )
        {
            t          = step * dt;
            Vec hist   = Vec::Zero( d.nf ), ws = Vec::Zero( d.ns ), us = Vec::Zero( d.nf ), wp = Vec::Zero( d.ns );
            for( int i = 0; i < J; ++i )
            {
                hist += history[J - 1][i] / dt * U[i];
                ws += extrapolation[J - 1][i] * W[i];
                us += extrapolation[J - 1][i] * U[i];
            }
            for( int i = 0; i < Jp; ++i ) wp += extrapolation[Jp - 1][i] * W[i];
            hist = d.M * hist;
            Vec normal, tangential;
            boundary( t, normal, tangential );
            Vec rhs = force + hist;
            if( opt.explicit_convection && !opt.no_convection ) rhs -= d.convect( ws, us );

            const bool split = opt.scheme == "splitting";
            if( split )
                MB_CHK_ERR( poisson( force, hist, wp, U, W, extrapolation[J - 1], history[J - 1], a0 * normal ) );

            const int size = d.nf + d.ns + ( split ? 0 : d.np );
            if( !factored || ( !opt.explicit_convection && !opt.no_convection ) )
            {
                std::vector< Trip > a;
                append( a, d.mass, 0, 0, a0 );
                if( !opt.explicit_convection && !opt.no_convection ) d.convection( ws, 1.0, a );
                append( a, d.curl, 0, d.nf, problem.nu );
                append( a, d.curl, d.nf, 0, -1.0, true );
                append( a, d.scalar_mass, d.nf, d.nf, 1.0 );
                std::vector< int > fixed = d.fixed_flux;
                if( !split )
                {
                    append( a, d.divergence, 0, d.nf + d.ns, -1.0, true );
                    append( a, d.divergence, d.nf + d.ns, 0, 1.0 );
                    fixed.push_back( d.nf + d.ns );  // the pressure is known up to a constant
                }
                MB_CHK_ERR( momentum.factor( a, size, fixed ) );
                factored = true;
            }
            if( split ) rhs += d.B.transpose() * P;
            Vec b( size );
            b.head( d.nf )         = rhs;
            b.segment( d.nf, d.ns ) = tangential;
            if( !split ) b.tail( d.np ).setZero();
            Vec values = normal;
            if( !split )
            {
                values.conservativeResize( normal.size() + 1 );
                values( normal.size() ) = 0.0;
            }
            const Vec x = momentum.solve( b, values );
            U.insert( U.begin(), x.head( d.nf ) );
            W.insert( W.begin(), x.segment( d.nf, d.ns ) );
            if( !split ) P = x.tail( d.np );
            result.change = ( U[0] - U[1] ).lpNorm< Eigen::Infinity >() / dt;
            U.pop_back();
            W.pop_back();

            result.energy     = 0.5 * U[0].dot( d.M * U[0] );
            result.divergence = d.divergence_norm( U[0] );
            result.max_divergence = std::max( result.max_divergence, result.divergence );
            if( print )
                std::cout << "step " << step << " t " << t << " energy " << std::setprecision( 12 ) << result.energy
                          << std::setprecision( 6 ) << " div " << result.divergence << " change " << result.change
                          << "\n";
            if( !std::isfinite( result.energy ) || result.energy > 1.0e6 )
            {
                result.stable = false;
                break;
            }
        }
        u = U[0], w = W[0];
        if( !problem.cavity ) errors( result );
        return MB_SUCCESS;
    }

    /** Relative L2 errors against the exact vortex. The pressure mean is removed. */
    void errors( Result& r ) const
    {
        double eu = 0, nu = 0, ew = 0, nw = 0, ep = 0, np = 0, mean = 0, exact_mean = 0, area = 0;
        for( int pass = 0; pass < 2; ++pass )
            for( size_t c = 0; c < d.cells.size(); ++c )
            {
                const Cell& cell = d.cells[c];
                const Vec lu = Discretization::gather( u, cell.flux ), lw = Discretization::gather( w, cell.scalar ),
                          lp = P.segment( cell.pressure, cell.space.num_pressure() );
                d.integrate( cell, [&]( const Vec2& x, double q, const WachspressPolygon::Values& v ) {
                    const double ph = v.pressure.dot( lp ), pe = problem.bernoulli( x, t );
                    if( pass == 0 )
                    {
                        mean += q * ph, exact_mean += q * pe, area += q;
                        return;
                    }
                    const Vec2 uh = v.flux.transpose() * lu, ue = problem.velocity( x, t );
                    const double we = problem.vorticity( x, t );
                    eu += q * ( uh - ue ).squaredNorm(), nu += q * ue.squaredNorm();
                    ew += q * std::pow( v.scalar.dot( lw ) - we, 2 ), nw += q * we * we;
                    ep += q * std::pow( ( ph - mean / area ) - ( pe - exact_mean / area ), 2 );
                    np += q * std::pow( pe - exact_mean / area, 2 );
                } );
            }
        r.velocity = std::sqrt( eu / nu ), r.vorticity = std::sqrt( ew / nw ), r.pressure = std::sqrt( ep / np );
    }

    /** Velocity at a point, averaged over the cells that hold it (the tangential part jumps across edges) */
    Vec2 sample( const Vec2& x ) const
    {
        Vec2 sum( 0.0, 0.0 );
        int count = 0;
        for( size_t c = 0; c < d.cells.size(); ++c )
        {
            const WachspressPolygon& s = d.cells[c].space;
            const Vec2 y               = x - s.centroid();
            bool inside                = true;
            for( int i = 0; i < s.num_edges() && inside; ++i )
            {
                const Vec2 a = s.vertex( i ), e = s.vertex( ( i + 1 ) % s.num_edges() ) - a, r = y - a;
                inside       = e.x() * r.y() - e.y() * r.x() >= -1.0e-12;
            }
            if( !inside ) continue;
            WachspressPolygon::Values v;
            s.evaluate( y, v );
            sum += v.flux.transpose() * d.cells[c].sign.cwiseProduct( Discretization::gather( u, d.cells[c].flux ) );
            ++count;
        }
        return sum / count;
    }

    ErrorCode write( Interface* mb, const std::string& file ) const
    {
        Tag vel, pre, vort;
        MB_CHK_ERR( mb->tag_get_handle( "VELOCITY", 3, MB_TYPE_DOUBLE, vel, MB_TAG_DENSE | MB_TAG_CREAT ) );
        MB_CHK_ERR( mb->tag_get_handle( "BERNOULLI_PRESSURE", 1, MB_TYPE_DOUBLE, pre, MB_TAG_DENSE | MB_TAG_CREAT ) );
        MB_CHK_ERR( mb->tag_get_handle( "VORTICITY", 1, MB_TYPE_DOUBLE, vort, MB_TAG_DENSE | MB_TAG_CREAT ) );
        WachspressPolygon::Values v;
        for( size_t c = 0; c < d.cells.size(); ++c )
        {
            const Cell& cell = d.cells[c];
            cell.space.evaluate( Vec2( 0.0, 0.0 ), v );
            const Vec2 x = v.flux.transpose() * cell.sign.cwiseProduct( Discretization::gather( u, cell.flux ) );
            const double value[3] = { x.x(), x.y(), 0.0 };
            MB_CHK_ERR( mb->tag_set_data( vel, &cell.handle, 1, value ) );
            MB_CHK_ERR( mb->tag_set_data( pre, &cell.handle, 1, &P( cell.pressure ) ) );
            const EntityHandle* conn;
            int n;
            MB_CHK_ERR( mb->get_connectivity( cell.handle, conn, n ) );
            for( int i = 0; i < n; ++i ) MB_CHK_ERR( mb->tag_set_data( vort, conn + i, 1, &w( cell.scalar[i] ) ) );
        }
        Range cells;
        MB_CHK_ERR( mb->get_entities_by_dimension( 0, 2, cells ) );
        EntityHandle set;
        MB_CHK_ERR( mb->create_meshset( MESHSET_SET, set ) );
        MB_CHK_ERR( mb->add_entities( set, cells ) );
        return mb->write_file( file.c_str(), 0, 0, &set, 1 );
    }

  private:
    ConstrainedSolver leray_;
    bool leray_ready_ = false;

    void boundary( double time, Vec& normal, Vec& tangential ) const
    {
        d.boundary_data( [&]( const Vec2& x ) { return problem.velocity( x, time ); }, normal, tangential );
    }

    /** Mixed Poisson problem: z in the flux space with div z = 0 and given normal trace, and p with
     * ( z, v ) - ( p, div v ) = rhs( v ). z is the discrete Leray projection of rhs. */
    ErrorCode leray( const Vec& rhs, const Vec& normal, Vec& z, Vec& p )
    {
        if( !leray_ready_ )
        {
            std::vector< Trip > a;
            append( a, d.mass, 0, 0, 1.0 );
            append( a, d.divergence, 0, d.nf, -1.0, true );
            append( a, d.divergence, d.nf, 0, 1.0 );
            std::vector< int > fixed = d.fixed_flux;
            fixed.push_back( d.nf );
            MB_CHK_ERR( leray_.factor( a, d.nf + d.np, fixed ) );
            leray_ready_ = true;
        }
        Vec b = Vec::Zero( d.nf + d.np ), values = Vec::Zero( normal.size() + 1 );
        b.head( d.nf )               = rhs;
        values.head( normal.size() ) = normal;
        const Vec x                  = leray_.solve( b, values );
        z                            = x.head( d.nf );
        p                            = x.tail( d.np );
        return MB_SUCCESS;
    }

    /** Start values: projections of the exact solution at times 0, -dt, ... for the vortex, fluid at rest for
     * the cavity. The projections are close to the discrete trajectory but not on it. So with BDF2 and BDF3 a
     * first order error in dt stays, of the size of the spatial error. */
    ErrorCode start( double time, std::vector< Vec >& U, std::vector< Vec >& W )
    {
        Vec z = Vec::Zero( d.nf ), normal, tangential;
        boundary( time, normal, tangential );
        if( !problem.cavity )
        {
            const Vec load = d.flux_load( [&]( const Vec2& x ) { return problem.velocity( x, time ); } );
            MB_CHK_ERR( leray( load, normal, z, P ) );
        }
        ConstrainedSolver mass;
        MB_CHK_ERR( mass.factor( d.scalar_mass, d.ns, std::vector< int >() ) );
        U.push_back( z );
        W.push_back( mass.solve( d.K.transpose() * z + tangential, Vec() ) );
        return MB_SUCCESS;
    }

    /** Pressure step of the splitting. The consistent boundary condition of the paper, with its nu curl curl u
     * term, is natural here: nu curl w is in the flux space because w is continuous. */
    ErrorCode poisson( const Vec& force, const Vec& hist, const Vec& wp, const std::vector< Vec >& U,
                       const std::vector< Vec >& W, const double* extrapolation, const double* history, Vec normal )
    {
        Vec f = force - problem.nu * ( d.K * wp );
        if( !d.opt.no_convection )
            for( size_t i = 0; i < U.size(); ++i ) f -= extrapolation[i] * d.convect( W[i], U[i] );
        if( d.opt.no_leray )
            for( size_t i = 0; i < U.size(); ++i )
            {
                Vec old, tangential;
                boundary( t - ( i + 1 ) * d.opt.dt, old, tangential );
                normal -= history[i] / d.opt.dt * old;
            }
        else f += hist;
        Vec z;
        return leray( f, normal, z, P );
    }
};

// ---------------------------------------------------------------------------------------------- driver

static ErrorCode simulate( const Options& opt, Result& result, bool print )
{
    Core core;
    Interface* mb = &core;
    MB_CHK_ERR( make_mesh( mb, opt ) );
    Discretization d;
    MB_CHK_ERR( d.build( mb, opt ) );
    const Problem problem = { opt.problem == "cavity", opt.nu, opt.gradient_force };
    FlowSolver solver( d, problem );
    result.cells = d.cells.size();
    // both problems have a top speed of one
    const double courant = opt.dt * std::sqrt( static_cast< double >( d.cells.size() ) );
    if( !opt.no_convection && courant > ( opt.order == 0 ? 0.5 : 0.25 ) * ( 1.0 + 1.0e-9 ) )
        std::cerr << "warning: dt |u| / h = " << courant << " is above the tested limit of "
                  << ( opt.order == 0 ? 0.5 : 0.25 ) << ", the flow can be wrong. Halve dt to check.\n";
    MB_CHK_ERR( solver.run( result, print ) );
    if( print )
    {
        std::cout << "cells " << d.cells.size() << " flux " << d.nf << " vorticity " << d.ns << " pressure " << d.np
                  << "\n";
        if( problem.cavity )
            for( int i = 0; i <= 128; ++i )  // the points of Ghia, Ghia and Shin (1982) are among these
            {
                const double s = -0.5 + i / 128.0;
                std::cout << "centerline " << s + 0.5 << " u " << solver.sample( Vec2( 0.0, s ) ).x() << " v "
                          << solver.sample( Vec2( s, 0.0 ) ).y() << "\n";
            }
    }
    if( !opt.output.empty() ) MB_CHK_ERR( solver.write( mb, opt.output ) );
    return MB_SUCCESS;
}

static void report( const Options& opt, const Result& r )
{
    std::cout << std::scientific << std::setprecision( 4 ) << ( opt.file.empty() ? opt.mesh : opt.file ) << " n "
              << opt.n << " cells " << r.cells << " order " << opt.order << " " << opt.scheme << " bdf " << opt.bdf
              << " dt " << opt.dt << " u " << r.velocity << " w " << r.vorticity << " P " << r.pressure << " div "
              << r.divergence << " energy " << r.energy << ( r.stable ? "" : " UNSTABLE" ) << "\n"
              << std::defaultfloat << std::setprecision( 6 );
}

static ErrorCode verify( Options opt, int& failures )
{
    opt.dt = 0.01, opt.time = 0.05;
    const char* meshes[3] = { "quad", "jitter", "hex" };
    for( int m = 0; m < 3; ++m )
        for( opt.order = 0; opt.order < 2; ++opt.order )
            for( int s = 0; s < 2; ++s )
            {
                opt.mesh   = meshes[m];
                opt.scheme = s ? "splitting" : "coupled";
                Result r[2];
                for( int l = 0; l < 2; ++l )
                {
                    opt.n = 8 << l;
                    MB_CHK_ERR( simulate( opt, r[l], false ) );
                    report( opt, r[l] );
                }
                // the honeycomb does not double exactly, so measure h as one over the root of the cell count
                const double h  = 0.5 * std::log( double( r[1].cells ) / double( r[0].cells ) );
                const double ru = std::log( r[0].velocity / r[1].velocity ) / h;
                const double rp = std::log( r[0].pressure / r[1].pressure ) / h;
                const bool ok = ru > opt.order + 0.8 && rp > opt.order + 0.8 && ( s || r[1].max_divergence < 1.0e-9 );
                std::cout << ( ok ? "PASS" : "FAIL" ) << " velocity rate " << ru << " pressure rate " << rp << "\n";
                failures += !ok;
            }
    return MB_SUCCESS;
}

int main( int argc, char** argv )
{
    Options opt;
    bool check = false, quiet = false;
    ProgOptions po( "2D incompressible flow on convex polygons with the Wachspress flux basis (serial)" );
    po.addOpt< std::string >( "mesh", "quad, smooth, jitter or hex (default quad)", &opt.mesh );
    po.addOpt< std::string >( "file,f", "read the mesh of the box [-1/2, 1/2]^2 from this file instead", &opt.file );
    po.addOpt< std::string >( "output,o", "write velocity, pressure and vorticity to this file", &opt.output );
    po.addOpt< std::string >( "problem", "vortex (exact solution) or cavity (lid driven) (default vortex)",
                              &opt.problem );
    po.addOpt< std::string >( "scheme", "coupled or splitting (default coupled)", &opt.scheme );
    po.addOpt< int >( "cells,n", "cells per side (default 16)", &opt.n );
    po.addOpt< int >( "order", "0 or 1 (default 0)", &opt.order );
    po.addOpt< int >( "bdf", "1, 2 or 3 (default 2)", &opt.bdf );
    po.addOpt< int >( "pressure_order", "extrapolation order of the viscous pressure term (default: bdf)",
                      &opt.pressure_order );
    po.addOpt< int >( "quadrature", "Gauss points per direction on a triangle (default 6)", &opt.quadrature );
    po.addOpt< double >( "grading", "refine the quadrature near short edges, 0 for never (default 3)", &opt.grading );
    po.addOpt< double >( "nu", "viscosity (default 0.025)", &opt.nu );
    po.addOpt< double >( "dt", "time step (default 0.01)", &opt.dt );
    po.addOpt< double >( "time", "end time (default 0.2)", &opt.time );
    po.addOpt< double >( "gradient_force", "add this multiple of a gradient force (default 0)", &opt.gradient_force );
    po.addOpt< void >( "periodic", "identify opposite sides of the box", &opt.periodic );
    po.addOpt< void >( "no_leray", "splitting without the Leray projection of the old velocities", &opt.no_leray );
    po.addOpt< void >( "explicit_convection", "extrapolate the convective term", &opt.explicit_convection );
    po.addOpt< void >( "no_convection", "solve the unsteady Stokes equations", &opt.no_convection );
    po.addOpt< void >( "quiet", "print the final line only", &quiet );
    po.addOpt< void >( "verify", "run the convergence self check and return the number of failures", &check );
    po.parseCommandLine( argc, argv );

    const bool mesh_ok = opt.mesh == "quad" || opt.mesh == "smooth" || opt.mesh == "jitter" || opt.mesh == "hex";
    if( !mesh_ok || ( opt.problem != "vortex" && opt.problem != "cavity" ) ||
        ( opt.scheme != "coupled" && opt.scheme != "splitting" ) || opt.bdf < 1 || opt.bdf > 3 || opt.order < 0 ||
        opt.order > 1 || opt.pressure_order < 0 || opt.pressure_order > opt.bdf || opt.n < 1 || opt.dt <= 0.0 )
    {
        std::cerr << "Invalid option value, see --help\n";
        return 1;
    }
    if( check )
    {
        int failures = 0;
        MB_CHK_ERR( verify( opt, failures ) );
        return failures;
    }
    Result result;
    MB_CHK_ERR( simulate( opt, result, !quiet ) );
    if( opt.problem == "vortex" ) report( opt, result );
    return result.stable ? 0 : 2;
}

#endif
