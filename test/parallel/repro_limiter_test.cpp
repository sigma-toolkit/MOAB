/*
 * repro_limiter_test.cpp
 *
 * Bit-for-bit and property tests of moab::ReproLimiter on synthetic data, no mesh files needed.
 *
 * Every rank builds the whole problem and limits it alone on MPI_COMM_SELF. Then the same cells are dealt
 * out over MPI_COMM_WORLD in several ways (blocks, very uneven blocks, scattered, ranks with no cells, all
 * cells on the last rank), in a shuffled local order, and limited in parallel. Each value must have the same
 * bits as the serial one. Conservation, bounds, bounds that cannot hold the mass, NaN and huge values are checked too.
 * Without MPI the second problem is the same cells in a shuffled order. limiter_remap_test.cpp covers real meshes.
 */
#include "moab/Remapping/ReproLimiter.hpp"
#include "moab/MOABConfig.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

#ifdef MOAB_HAVE_MPI
#define SELF_COMM  MPI_COMM_SELF
#define WORLD_COMM MPI_COMM_WORLD
#else
#define SELF_COMM  0
#define WORLD_COMM 0
#endif

using moab::MB_SUCCESS;
using moab::ReproLimiter;

static int g_rank = 0, g_size = 1, g_fail = 0;
// fmt is a string literal and needs at least one argument
#define CHECK( cond, fmt, ... )                                                             \
    do                                                                                      \
    {                                                                                       \
        if( !( cond ) )                                                                     \
        {                                                                                   \
            ++g_fail;                                                                       \
            printf( "[%d] FAIL %s:%d " fmt "\n", g_rank, __FILE__, __LINE__, __VA_ARGS__ ); \
        }                                                                                   \
    } while( 0 )

struct Problem
{
    std::vector< int > gid;
    std::vector< double > xyz, area, lo, hi, y, ref;
    std::vector< int > pc, ps;           // pieces: cell, source gid
    std::vector< double > parea, pmass;  // piece area and mass
};

enum Kind
{
    Random,
    Flat,       // large regions where lo == hi
    TooMuch,    // mass above what the upper bounds hold
    TooLittle,  // mass below what the lower bounds hold
    WithNaN,
    WithFill  // a few cells at 1e30
};

// n cells at random points. Each overlaps 1 to 6 of n/3 "source cells"; the bounds contain every source value,
// as bounds built from source data do.
static Problem make( int n, Kind kind, unsigned seed, bool masked )
{
    std::mt19937_64 g( seed );
    std::uniform_real_distribution< double > u( 0.0, 1.0 );
    Problem q;
    const int ns = std::max( 1, n / 3 );
    std::vector< double > src( ns );
    for( int s = 0; s < ns; ++s )
        src[s] = kind == Flat ? ( s % 7 == 0 ? u( g ) : ( s < ns / 2 ? 0.1 : 1.0 ) ) : u( g );
    std::vector< double > over;
    std::vector< int > ptr( 1, 0 );
    for( int i = 0; i < n; ++i )
    {
        q.gid.push_back( 3 * i + 1 );
        const double z = 2 * u( g ) - 1, t = 6.283185307179586 * u( g ), r = std::sqrt( 1 - z * z );
        q.xyz.insert( q.xyz.end(), { r * std::cos( t ), r * std::sin( t ), z } );
        const int k = 1 + (int)( 5.999 * u( g ) ), s0 = (int)( ( ns - 1e-9 ) * u( g ) );
        for( int j = 0; j < k; ++j )
        {
            const int s = ( s0 + j ) % ns;
            q.pc.push_back( i );
            q.ps.push_back( 1000 + s );
            q.parea.push_back( ( 0.05 + u( g ) ) / n );
            over.push_back( ( kind == Flat && s % 7 ) ? 0.0 : 0.6 * ( u( g ) - 0.5 ) );
        }
        ptr.push_back( (int)q.pc.size() );
    }
    // a conservative projection: inside each source cell the deviations average to zero
    std::vector< double > sa( ns, 0.0 ), so( ns, 0.0 );
    for( size_t p = 0; p < q.pc.size(); ++p )
    {
        sa[q.ps[p] - 1000] += q.parea[p];
        so[q.ps[p] - 1000] += q.parea[p] * over[p];
    }
    for( int i = 0; i < n; ++i )
    {
        double a = 0, m = 0, lo = 1e300, hi = -1e300, rf = 0;
        for( int p = ptr[i]; p < ptr[i + 1]; ++p )
        {
            const int s    = q.ps[p] - 1000;
            const double w = q.parea[p];
            q.pmass.push_back( w * ( src[s] + ( over[p] - so[s] / sa[s] ) ) );
            a += w;
            m += q.pmass.back();
            rf += w * src[s];
            lo = std::min( lo, src[s] );
            hi = std::max( hi, src[s] );
        }
        q.area.push_back( a );
        q.y.push_back( m / a );
        q.lo.push_back( lo );
        q.hi.push_back( hi );
        q.ref.push_back( kind == TooMuch ? 1.6 * a : ( kind == TooLittle ? -0.3 * a : rf ) );
    }
    if( kind == WithNaN )
        for( int i = 0; i < n; i += 17 )
        {
            q.y[i] = std::numeric_limits< double >::quiet_NaN();
            for( int p = ptr[i]; p < ptr[i + 1]; ++p )
                q.pmass[p] = q.y[i];
        }
    if( kind == WithFill )
        for( int i = 0; i < n; i += 29 )
            q.y[i] = q.lo[i] = q.hi[i] = 1e30, q.ref[i] = 1e30 * q.area[i];
    if( masked && n > 10 ) q.area[n / 2] = 0.0;
    return q;
}

static std::vector< int > deal( int n, int how )
{
    std::vector< int > owner( n );
    for( int i = 0; i < n; ++i )
        switch( how )
        {
            case 0:
                owner[i] = (int)( (long long)i * g_size / n );
                break;  // blocks
            case 1:
                owner[i] = std::min( g_size - 1, (int)std::log2( 1.0 + i ) );
                break;  // 1, 2, 4, ... cells
            case 2:
                owner[i] = ( i * 7919 + i / 5 ) % g_size;
                break;  // scattered
            case 3:
                owner[i] = 2 * ( ( i * 31 ) % ( ( g_size + 1 ) / 2 ) );
                break;  // odd ranks empty
            default:
                owner[i] = g_size - 1;  // all on the last rank
        }
    return owner;
}

static bool same_bits( double a, double b )
{
    return 0 == std::memcmp( &a, &b, sizeof( double ) );
}

static int run( ReproLimiter& lim,
                int method,
                const Problem& q,
                const std::vector< int >& cells,
                std::vector< double >& y,
                ReproLimiter::Report& rep )
{
    std::vector< int > gid, pc, ps, loc( q.gid.size(), -1 );
    std::vector< double > xyz, area, lo, hi, ref, pa, pm;
    for( size_t i = 0; i < cells.size(); ++i )
    {
        const int c = cells[i];
        loc[c]      = (int)i;
        gid.push_back( q.gid[c] );
        for( int d = 0; d < 3; ++d )
            xyz.push_back( q.xyz[3 * c + d] );
        area.push_back( q.area[c] );
        lo.push_back( q.lo[c] );
        hi.push_back( q.hi[c] );
        ref.push_back( q.ref[c] );
        y.push_back( q.y[c] );
    }
    for( size_t p = 0; p < q.pc.size(); ++p )
    {
        const size_t r = q.pc.size() - 1 - p;  // not the order they were made in
        if( loc[q.pc[r]] < 0 ) continue;
        pc.push_back( loc[q.pc[r]] );
        ps.push_back( q.ps[r] );
        pa.push_back( q.parea[r] );
        pm.push_back( q.pmass[r] );
    }
    if( MB_SUCCESS != lim.SetupCells( gid, xyz, area ) ) return 1;
    if( method == 1 && MB_SUCCESS != lim.SetupRows( pc, ps, pa ) ) return 2;
    if( method == 3 && MB_SUCCESS != lim.SetupNeighbours( pc, ps ) ) return 2;
    moab::ErrorCode rv = method == 0   ? lim.ApplyTree( lo, hi, ref, y, &rep )
                         : method == 1 ? lim.ApplyRows( lo, hi, pm, y, &rep )
                         : method == 3 ? lim.ApplyNearCaas( lo, hi, ref, y, &rep )
                                       : lim.ApplyCaas( area, lo, hi, ref, y, &rep );
    return rv == MB_SUCCESS ? 0 : 3;
}

static double mass( const Problem& q, const std::vector< double >& y )
{
    long double s = 0;
    for( size_t i = 0; i < y.size(); ++i )
        if( q.area[i] > 0 && std::isfinite( y[i] ) && std::isfinite( q.y[i] ) ) s += (long double)y[i] * q.area[i];
    return (double)s;
}

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
    MPI_Comm_rank( MPI_COMM_WORLD, &g_rank );
    MPI_Comm_size( MPI_COMM_WORLD, &g_size );
#else
    (void)argc;
    (void)argv;
#endif
    const char* name[4]  = { "tree", "rows", "caas", "near" };
    const char* kname[6] = { "random", "flat", "too much", "too little", "nan", "fill" };
    const int sizes[]    = { 1, 2, 5, 16, 17, 64, 65, 400, 4097 };
    long long compared = 0, changed = 0;
    for( int n : sizes )
        for( int kind = 0; kind < 6; ++kind )
            for( int method = 0; method < 4; ++method )
            {
                const Problem q = make( n, (Kind)kind, 100 * n + kind, method != 1 );
                std::vector< int > all( n );
                std::iota( all.begin(), all.end(), 0 );
                std::vector< double > serial;
                ReproLimiter::Report rep;
                {
                    ReproLimiter lim( SELF_COMM );
                    const int rc = run( lim, method, q, all, serial, rep );
                    CHECK( rc == 0, "serial rc %d", rc );
                }
                // properties of the serial answer
                long double target = 0, mag = 0;
                for( int i = 0; i < n; ++i )
                    if( q.area[i] > 0 && std::isfinite( q.y[i] ) )
                    {
                        target += method == 1 ? (long double)q.y[i] * q.area[i] : (long double)q.ref[i];
                        mag += std::fabs( q.ref[i] ) + std::fabs( q.y[i] ) * q.area[i];
                    }
                const bool canHold = kind != TooMuch && kind != TooLittle;
                if( kind != WithFill && ( method < 2 || canHold ) )
                    CHECK( std::fabs( (double)( mass( q, serial ) - target ) ) <= 1e-14 * (double)mag,
                           "%s %s n %d mass %.3e", name[method], kname[kind], n,
                           (double)( mass( q, serial ) - target ) );
                if( method != 1 && !canHold )
                    CHECK( rep.massShortfall != 0.0, "%s %s n %d: shortfall not reported", name[method], kname[kind],
                           n );
                if( method != 1 && canHold && kind != WithNaN && kind != WithFill )
                    CHECK( std::fabs( rep.massShortfall ) <= 1e-14 * (double)mag, "%s %s n %d shortfall %.3e",
                           name[method], kname[kind], n, rep.massShortfall );
                int out = 0, nanIn = 0, nanOut = 0;
                for( int i = 0; i < n; ++i )
                {
                    nanIn += !std::isfinite( q.y[i] );
                    nanOut += !std::isfinite( serial[i] );
                    if( std::isfinite( serial[i] ) && ( serial[i] < q.lo[i] || serial[i] > q.hi[i] ) ) ++out;
                    if( !same_bits( serial[i], q.y[i] ) ) ++changed;
                }
                CHECK( nanIn == nanOut, "%s %s n %d: %d NaN in, %d out", name[method], kname[kind], n, nanIn, nanOut );
                if( ( method == 1 && kind != WithNaN && kind != WithFill ) ||
                    ( method != 1 && canHold && rep.massShortfall == 0.0 ) )
                    CHECK( out == 0, "%s %s n %d: %d cells out of bounds", name[method], kname[kind], n, out );

                for( int how = 0; how < 5; ++how )
                {
                    const std::vector< int > owner = deal( n, how );
                    std::vector< int > mine;
                    for( int i = 0; i < n; ++i )
                        if( owner[i] == g_rank ) mine.push_back( i );
                    std::mt19937 g( 7 * g_rank + how );
                    std::shuffle( mine.begin(), mine.end(), g );
                    std::vector< double > y;
                    ReproLimiter lim( WORLD_COMM );
                    const int rc = run( lim, method, q, mine, y, rep );
                    CHECK( rc == 0, "parallel rc %d", rc );
                    int diff = 0;
                    for( size_t i = 0; i < mine.size(); ++i )
                        diff += !same_bits( y[i], serial[mine[i]] );
                    compared += (long long)mine.size();
                    CHECK( diff == 0, "%s %s n %d deal %d: %d of %d values differ from serial", name[method],
                           kname[kind], n, how, diff, (int)mine.size() );
                }
            }
    {  // a cell owned twice must be refused, on every rank
        ReproLimiter lim( WORLD_COMM );
        if( g_size > 1 && g_rank == 0 ) printf( "(one error message about a doubly owned cell is expected)\n" );
        const moab::ErrorCode rv = lim.SetupCells( std::vector< int >( 1, 5 ), std::vector< double >( 3, 0.5 ),
                                                   std::vector< double >( 1, 1.0 ) );
        CHECK( ( rv == MB_SUCCESS ) == ( g_size == 1 ), "%s", "doubly owned cell accepted" );
    }
    long long glob[2] = { g_fail, compared };
#ifdef MOAB_HAVE_MPI
    const long long loc[2] = { glob[0], glob[1] };
    MPI_Allreduce( loc, glob, 2, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD );
#endif
    if( !g_rank )
        printf( "%s: %lld values compared with serial bits on %d ranks, limiters changed %lld serial values, %lld "
                "failures\n",
                glob[0] ? "FAIL" : "PASS", glob[1], g_size, changed, glob[0] );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return glob[0] ? 1 : 0;
}
