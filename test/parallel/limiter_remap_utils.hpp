/*
 * limiter_remap_utils.hpp: whole meshes, fields with exact cell means, and partitions for
 * limiter_remap_test.cpp. Every rank knows the whole mesh and takes the cells owner_of() gives it.
 */
#ifndef LIMITER_REMAP_UTILS_HPP
#define LIMITER_REMAP_UTILS_HPP

#include "moab/Remapping/IntegerReprosum.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace limiter_remap
{

inline void die()
{
#ifdef MOAB_HAVE_MPI
    MPI_Abort( MPI_COMM_WORLD, 1 );
#endif
    std::exit( 1 );
}

typedef std::array< double, 3 > Point;

inline double dot( const Point& a, const Point& b )
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// ------------------------------------------------------------------------------------------------
// Meshes
// ------------------------------------------------------------------------------------------------

// A whole mesh, known to every rank. Cell i has global id i + 1, vertex i has global id i + 1.
struct GlobalMesh
{
    std::string name;
    std::vector< Point > node;
    std::vector< std::vector< int > > cell;
};

inline GlobalMesh generate( bool hexagons, int resolution )
{
    Mesh m;
    const int rc = hexagons ? GenerateICOMesh( m, resolution, true, "", "NetCDF4" )
                            : GenerateCSMesh( m, resolution, "", "NetCDF4" );
    if( rc )
    {
        fprintf( stderr, "TempestRemap mesh generation failed\n" );
        die();
    }
    GlobalMesh g;
    g.name = ( hexagons ? "hex" : "cs" ) + std::to_string( resolution );
    for( size_t i = 0; i < m.nodes.size(); ++i )
        g.node.push_back( Point{ { (double)m.nodes[i].x, (double)m.nodes[i].y, (double)m.nodes[i].z } } );
    for( size_t i = 0; i < m.faces.size(); ++i )
    {
        std::vector< int > c;
        for( size_t k = 0; k < m.faces[i].edges.size(); ++k )
        {
            const int v = m.faces[i][k];
            if( c.empty() || ( c.back() != v && c.front() != v ) ) c.push_back( v );
        }
        g.cell.push_back( c );
    }
    return g;
}

// ------------------------------------------------------------------------------------------------
// Fields
// ------------------------------------------------------------------------------------------------

enum
{
    kY22,
    kY32,
    kBells,
    kCylinders,
    kMix,
    kNaN,   // cylinders with one source cell set to NaN
    kFill,  // cylinders with one source cell set to 1e30, an unmasked fill value
    kNumFields
};
const int kNumSmooth           = 5;  // the first five have an exact answer
const char* const kFieldName[] = { "Y22", "Y32_16", "bells", "cylinders", "mix", "nan", "fill" };
const double kPi               = 3.14159265358979323846;

inline Point on_sphere( double lon, double lat )
{
    return Point{ { std::cos( lat ) * std::cos( lon ), std::cos( lat ) * std::sin( lon ), std::sin( lat ) } };
}

// The point values of the basic fields: Y22, Y32_16, bells and the indicator of the slotted cylinders.
// Bells and cylinders have radius 1/2 around the two centres of the usual transport tests.
inline std::array< double, 4 > evaluate( const Point& x )
{
    static const double lon0[2] = { 5 * kPi / 6, 7 * kPi / 6 }, lat0[2] = { 0.35, -0.25 };
    static const Point centre[2] = { on_sphere( lon0[0], lat0[0] ), on_sphere( lon0[1], lat0[1] ) };
    const double lat             = std::asin( std::max( -1.0, std::min( 1.0, x[2] ) ) );
    double lon                   = std::atan2( x[1], x[0] );
    std::array< double, 4 > f;
    f[0] = 2.0 + std::cos( lat ) * std::cos( lat ) * std::cos( 2 * lon );
    f[1] = 2.0 + std::pow( std::sin( 2 * lat ), 16 ) * std::cos( 16 * lon );
    f[2] = f[3] = 0.0;
    if( lon < 0 ) lon += 2 * kPi;
    for( int c = 0; c < 2; ++c )
    {
        const double r = std::acos( std::max( -1.0, std::min( 1.0, dot( x, centre[c] ) ) ) );
        if( r > 0.5 ) continue;
        f[2] += 0.5 * ( 1.0 + std::cos( 2 * kPi * r ) );
        // the slot opens towards the pole in one cylinder and towards the equator in the other
        const double up = ( c ? -1.0 : 1.0 ) * ( lat - lat0[c] );
        if( !( std::fabs( lon - lon0[c] ) < 1.0 / 12 && up > -5.0 / 24 ) ) f[3] = 1.0;
    }
    return f;
}

// Means over cells with great circle edges: fan triangles around the centroid, each cut into n^2
// pieces, one point per piece weighted with its solid angle.
inline std::vector< std::vector< double > > cell_means( const GlobalMesh& g )
{
    const int n = 12;
    std::vector< std::vector< double > > out( kNumFields, std::vector< double >( g.cell.size() ) );
    for( size_t i = 0; i < g.cell.size(); ++i )
    {
        const std::vector< int >& c = g.cell[i];
        Point mid                   = { { 0, 0, 0 } };
        for( size_t k = 0; k < c.size(); ++k )
            for( int d = 0; d < 3; ++d )
                mid[d] += g.node[c[k]][d] / c.size();
        double area = 0.0, sum[4] = { 0, 0, 0, 0 };
        for( size_t k = 0; k < c.size(); ++k )
        {
            const Point &a = g.node[c[k]], &b = g.node[c[( k + 1 ) % c.size()]];
            Point u, v;
            for( int d = 0; d < 3; ++d )
            {
                u[d] = a[d] - mid[d];
                v[d] = b[d] - mid[d];
            }
            const Point normal = {
                { u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0] } };
            const double height = std::fabs( dot( normal, mid ) );
            for( int p = 0; p < n; ++p )
                for( int q = 0; q < 2 * ( n - p ) - 1; ++q )
                {
                    // centroid of an upright (even q) or an inverted (odd q) piece
                    const double s = ( p + ( q % 2 ? 2.0 : 1.0 ) / 3 ) / n,
                                 t = ( q / 2 + ( q % 2 ? 2.0 : 1.0 ) / 3 ) / n;
                    Point x;
                    for( int d = 0; d < 3; ++d )
                        x[d] = mid[d] + s * u[d] + t * v[d];
                    const double r = std::sqrt( dot( x, x ) ), w = height / ( r * r * r );
                    for( int d = 0; d < 3; ++d )
                        x[d] /= r;
                    const std::array< double, 4 > f = evaluate( x );
                    for( int j = 0; j < 4; ++j )
                        sum[j] += w * f[j];
                    area += w;
                }
        }
        out[kY22][i]       = sum[0] / area;
        out[kY32][i]       = sum[1] / area;
        out[kBells][i]     = sum[2] / area;
        out[kCylinders][i] = 0.1 + 0.9 * ( sum[3] / area );
        out[kMix][i]       = sum[0] / area + sum[3] / area;
        out[kNaN][i] = out[kFill][i] = out[kCylinders][i];
    }
    const size_t bad = g.cell.size() / 3;
    out[kNaN][bad]   = std::numeric_limits< double >::quiet_NaN();
    out[kFill][bad]  = 1e30;
    return out;
}

// ------------------------------------------------------------------------------------------------
// Partitions
// ------------------------------------------------------------------------------------------------

enum Partition
{
    Blocks,
    Uneven,     // shares 1 : 2 : 4 : 8 ...
    Scattered,  // neighbours are almost never on the same rank
    OneEmpty    // blocks, but the last rank owns no target cell and the first no source cell
};
const char* const kPartitionName[] = { "blocks", "uneven", "scattered", "one empty" };

inline int owner_of( int i, int n, Partition how, bool target, int np )
{
    if( np == 1 ) return 0;
    switch( how )
    {
        case Uneven: {
            const double x = ( i + 0.5 ) / n * ( std::pow( 2.0, np ) - 1.0 ) + 1.0;
            return std::min( np - 1, (int)std::floor( std::log2( x ) ) );
        }
        case Scattered:
            return (int)( ( ( i * 2654435761ull ) >> 7 ) % (unsigned)np );
        case OneEmpty:
            return (int)( (long long)i * ( np - 1 ) / n ) + ( target ? 0 : 1 );
        default:
            return (int)( (long long)i * np / n );
    }
}

// ------------------------------------------------------------------------------------------------
// The nonlinear map of E3SM's MCT driver, as a reference for bits
// ------------------------------------------------------------------------------------------------

typedef std::vector< std::vector< std::pair< int, double > > > SparseRows;

/**
 * Transcription of seq_nlmap_avNormArr and sMat_avMult_and_calc_bounds, driver-mct/main/seq_nlmap_mod.F90 of
 * E3SM (A. M. Bradley), for one field of a conservative map with a2s_cons false. On one rank.
 * Keep the order of the operations: it decides the last bit. The global sums are exact sums rounded once, for
 * which moab::IntegerReprosum stands in for shr_reprosum_calc.
 *
 * \param high  high-order map, entries in the order of the map file
 * \param low   low-order map
 * \param area  aream of the target cells
 * \param x     source field, already multiplied by \p frac
 * \param frac  norm8wt of the source cells. Empty: a map without normalization, lnorm false
 * \return       target field, empty where the driver stops the run because a sum has a NaN or an infinity in it
 */
inline std::vector< double > mct_nlmap( const SparseRows& high,
                                        const SparseRows& low,
                                        const std::vector< double >& area,
                                        const std::vector< double >& x,
                                        const std::vector< double >& frac )
{
    const size_t n = high.size();
    const bool lnorm = !frac.empty();
    std::vector< double > ylow( n, 0.0 ), norm( n, 0.0 ), y( n, 0.0 ), lo( n, 1e300 ), hi( n, -1e300 );
    for( size_t j = 0; j < n; ++j )
    {
        for( const auto& e : low[j] )
        {
            ylow[j] += e.second * x[e.first];
            if( lnorm ) norm[j] += e.second * frac[e.first];
        }
        for( const auto& e : high[j] )
        {
            y[j] += e.second * x[e.first];
            if( e.second == 0.0 || ( lnorm && frac[e.first] == 0.0 ) ) continue;
            const double v = lnorm ? x[e.first] / frac[e.first] : x[e.first];
            lo[j]          = std::min( lo[j], v );
            hi[j]          = std::max( hi[j], v );
        }
        if( lo[j] > hi[j] ) lo[j] = hi[j] = 0.0;
        if( ylow[j] == 0.0 ) y[j] = lo[j] = hi[j] = 0.0;
    }
    double gmin = 1e300, gmax = -1e300;
    for( size_t j = 0; j < n; ++j )
    {
        gmin = std::min( gmin, lo[j] );
        gmax = std::max( gmax, hi[j] );
        if( !lnorm ) continue;
        lo[j] *= norm[j];
        hi[j] *= norm[j];
    }
    std::vector< double > massLow( n ), massHigh( n ), clip( n, 0.0 ), down( n ), up( n );
    for( size_t j = 0; j < n; ++j )
    {
        massLow[j]  = ylow[j] * area[j];
        massHigh[j] = y[j] * area[j];
        double v    = y[j];
        if( v < lo[j] )
        {
            clip[j] = ( v - lo[j] ) * area[j];
            v       = lo[j];
        }
        else if( v > hi[j] )
        {
            clip[j] = ( v - hi[j] ) * area[j];
            v       = hi[j];
        }
        down[j] = ( v - lo[j] ) * area[j];
        up[j]   = ( hi[j] - v ) * area[j];
        if( !std::isfinite( massLow[j] + massHigh[j] + clip[j] + down[j] + up[j] ) ) return std::vector< double >();
    }
#ifdef MOAB_HAVE_MPI
    const moab::IntegerReprosum exact( MPI_COMM_SELF );
#else
    const moab::IntegerReprosum exact;
#endif
    const double dm  = exact.sum( clip ) + ( exact.sum( massLow ) - exact.sum( massHigh ) );
    const double cap = dm > 0.0 ? exact.sum( up ) : exact.sum( down );
    if( dm != 0.0 && cap != 0.0 )
        for( size_t j = 0; j < n; ++j )
        {
            const double v = std::max( lo[j], std::min( hi[j], y[j] ) );
            y[j]           = v + ( ( dm > 0.0 ? hi[j] - v : v - lo[j] ) / cap ) * dm;
        }
    for( size_t j = 0; j < n; ++j )
        if( ylow[j] != 0.0 ) y[j] = std::max( gmin, std::min( gmax, y[j] ) );
    return y;
}

}  // namespace limiter_remap

#endif  // LIMITER_REMAP_UTILS_HPP
