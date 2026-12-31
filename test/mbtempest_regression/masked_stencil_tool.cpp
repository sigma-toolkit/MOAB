/**
 * @file masked_stencil_tool.cpp
 * @brief Helpers for the masked high-order FV regression cases of the mbtempest suite.
 *
 *   masked_stencil_tool mask <in.h5m> <out.h5m>
 *       Tag GRID_IMASK on every cell: 0 (land) inside the land region below, 1 elsewhere.
 *   masked_stencil_tool stencil <source.h5m> <serial dump> [<rank dump> ...]
 *       Check MBTEMPEST_DUMP_STENCIL output: no stencil holds or belongs to a land cell (a source
 *       without GRID_IMASK has none); with
 *       rank dumps, every stencil a rank builds is the serial one, entry for entry and in order,
 *       and the ranks together build every serial stencil.
 *   masked_stencil_tool apply <serial dump> <rank dump> [<rank dump> ...]
 *       Check MBTEMPEST_DUMP_APPLY output: every owned target row of the parallel apply is the
 *       serial result, as printed to 17 digits.
 *   masked_stencil_tool zeroland <masked.h5m with AnalyticalSolnSrcExact> <out.h5m>
 *       Copy AnalyticalSolnSrcExact to SrcWet, set to 0 on land, as land holds in ocean data.
 *   masked_stencil_tool coastal <tgt exact.h5m> <tgt projected.h5m> <h>
 *       Area-weighted L2 and Linf of ProjectedSolnTgt - AnalyticalSolnTgtExact over coastal
 *       target cells: those clear of every land source cell (h = source cell diameter, in
 *       radians; land is decided by source cell centroid) and within 3*h beyond that.
 *
 * Land is a union of two spherical caps with a small wet lake cut out of the first, so the
 * coastline has convex and concave parts and the lake cells have too few wet neighbours for
 * a high-order stencil.
 */

#include "moab/Core.hpp"
#include "moab/Range.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace moab;

namespace
{
struct Cap
{
    double lon, lat, radius;  // degrees
};
const Cap kLand[] = { { 20.0, 10.0, 30.0 }, { 50.0, 35.0, 15.0 } };
const Cap kLake   = { 15.0, 5.0, 3.5 };
const double kDeg = M_PI / 180.0;

void unit( double lon, double lat, double x[3] )
{
    x[0] = cos( lat * kDeg ) * cos( lon * kDeg );
    x[1] = cos( lat * kDeg ) * sin( lon * kDeg );
    x[2] = sin( lat * kDeg );
}

double angle( const double a[3], const double b[3] )
{
    const double c[3] = { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
    return atan2( sqrt( c[0] * c[0] + c[1] * c[1] + c[2] * c[2] ), a[0] * b[0] + a[1] * b[1] + a[2] * b[2] );
}

// Signed angular distance from a unit point to the land region (negative inside land)
double landDistance( const double p[3] )
{
    double c[3];
    unit( kLake.lon, kLake.lat, c );
    const double dLake = angle( p, c ) - kLake.radius * kDeg;  // < 0 inside the lake
    double d           = 1e30;
    for( const Cap& cap : kLand )
    {
        unit( cap.lon, cap.lat, c );
        d = std::min( d, angle( p, c ) - cap.radius * kDeg );
    }
    if( d < 0 && dLake < 0 ) d = -dLake;  // in the lake: wet, distance to its shore
    return d;
}

#define CHK( rval, msg )                                        \
    if( MB_SUCCESS != ( rval ) )                                \
    {                                                           \
        std::cerr << "error: " << msg << " (" << rval << ")\n"; \
        return 1;                                               \
    }

// Unit centroid (vertex average) of each cell and its angular radius (max centroid-vertex angle)
ErrorCode cellGeometry( Interface& mb, const Range& cells, std::vector< double >& ctr, std::vector< double >& rad )
{
    ctr.assign( 3 * cells.size(), 0.0 );
    rad.assign( cells.size(), 0.0 );
    size_t i = 0;
    for( EntityHandle c : cells )
    {
        const EntityHandle* conn;
        int n;
        ErrorCode rval = mb.get_connectivity( c, conn, n );
        if( MB_SUCCESS != rval ) return rval;
        std::vector< double > xyz( 3 * n );
        rval = mb.get_coords( conn, n, xyz.data() );
        if( MB_SUCCESS != rval ) return rval;
        double* p = &ctr[3 * i];
        for( int k = 0; k < n; k++ )
            for( int d = 0; d < 3; d++ )
                p[d] += xyz[3 * k + d];
        const double r = sqrt( p[0] * p[0] + p[1] * p[1] + p[2] * p[2] );
        for( int d = 0; d < 3; d++ )
            p[d] /= r;
        for( int k = 0; k < n; k++ )
        {
            double v[3]     = { xyz[3 * k], xyz[3 * k + 1], xyz[3 * k + 2] };
            const double rv = sqrt( v[0] * v[0] + v[1] * v[1] + v[2] * v[2] );
            for( int d = 0; d < 3; d++ )
                v[d] /= rv;
            rad[i] = std::max( rad[i], angle( p, v ) );
        }
        i++;
    }
    return MB_SUCCESS;
}

ErrorCode loadCells( Interface& mb, const char* file, Range& cells )
{
    ErrorCode rval = mb.load_file( file );
    if( MB_SUCCESS != rval ) return rval;
    return mb.get_entities_by_dimension( 0, 2, cells );
}

int doMask( const char* in, const char* out )
{
    Core mb;
    Range cells;
    CHK( loadCells( mb, in, cells ), "cannot load " << in );
    std::vector< double > ctr, rad;
    CHK( cellGeometry( mb, cells, ctr, rad ), "cell geometry" );
    std::vector< int > mask( cells.size() );
    size_t nland = 0;
    for( size_t i = 0; i < cells.size(); i++ )
    {
        mask[i] = landDistance( &ctr[3 * i] ) < 0 ? 0 : 1;
        if( !mask[i] ) nland++;
    }
    Tag tag;
    int def = 1;
    CHK( mb.tag_get_handle( "GRID_IMASK", 1, MB_TYPE_INTEGER, tag, MB_TAG_DENSE | MB_TAG_CREAT, &def ),
         "GRID_IMASK tag" );
    CHK( mb.tag_set_data( tag, cells, mask.data() ), "set GRID_IMASK" );
    CHK( mb.write_file( out ), "cannot write " << out );
    std::cout << "masked " << nland << " of " << cells.size() << " cells\n";
    return 0;
}

// GLOBAL_IDs of the land cells
int landIds( const char* file, std::set< int >& land )
{
    Core mb;
    Range cells;
    CHK( loadCells( mb, file, cells ), "cannot load " << file );
    Tag tag;
    if( MB_SUCCESS != mb.tag_get_handle( "GRID_IMASK", 1, MB_TYPE_INTEGER, tag ) ) return 0;  // unmasked: no land
    std::vector< int > mask( cells.size() ), gid( cells.size() );
    CHK( mb.tag_get_data( tag, cells, mask.data() ), "get GRID_IMASK" );
    CHK( mb.tag_get_data( mb.globalId_tag(), cells, gid.data() ), "get GLOBAL_ID" );
    for( size_t i = 0; i < cells.size(); i++ )
        if( !mask[i] ) land.insert( gid[i] );
    return 0;
}

// "<src> <n> <gid>:<dist> ..." -> src -> rest of line
int readStencils( const char* file, std::map< int, std::string >& out, size_t& nlines )
{
    std::ifstream in( file );
    if( !in )
    {
        std::cerr << "error: cannot read " << file << "\n";
        return 1;
    }
    std::string line;
    nlines = 0;
    while( std::getline( in, line ) )
    {
        std::istringstream ss( line );
        int src;
        if( !( ss >> src ) ) continue;
        std::string rest;
        std::getline( ss, rest );
        nlines++;
        auto it = out.find( src );
        if( it != out.end() && it->second != rest )
        {
            std::cerr << "FAIL: " << file << " has two different stencils for cell " << src << "\n";
            return 1;
        }
        out[src] = rest;
    }
    return 0;
}

int doStencil( int nfiles, char** files, const char* masked )
{
    std::set< int > land;
    if( landIds( masked, land ) ) return 1;
    int nfail = 0;
    std::map< int, std::string > serial;
    std::set< int > seen;
    for( int f = 0; f < nfiles; f++ )
    {
        std::map< int, std::string > st;
        size_t nlines;
        if( readStencils( files[f], st, nlines ) ) return 1;
        size_t nmax = 0, nlong = 0;
        for( const auto& kv : st )
        {
            if( land.count( kv.first ) )
            {
                std::cerr << "FAIL: " << files[f] << ": land cell " << kv.first << " has a stencil\n";
                nfail++;
            }
            std::istringstream ss( kv.second );
            size_t n;
            ss >> n;
            nmax = std::max( nmax, n );
            std::string tok;
            int maxdist = 0;
            while( ss >> tok )
            {
                const size_t c = tok.find( ':' );
                const int g    = std::atoi( tok.substr( 0, c ).c_str() );
                maxdist        = std::max( maxdist, std::atoi( tok.substr( c + 1 ).c_str() ) );
                if( land.count( g ) )
                {
                    std::cerr << "FAIL: " << files[f] << ": stencil of " << kv.first << " holds land cell " << g
                              << "\n";
                    nfail++;
                }
            }
            if( maxdist > 3 ) nlong++;
            if( f > 0 )
            {
                auto it = serial.find( kv.first );
                if( it == serial.end() )
                {
                    std::cerr << "FAIL: " << files[f] << ": cell " << kv.first << " has no serial stencil\n";
                    nfail++;
                }
                else if( it->second != kv.second )
                {
                    std::cerr << "FAIL: " << files[f] << ": stencil of " << kv.first << " differs from serial\n"
                              << "  serial:" << it->second << "\n  rank:  " << kv.second << "\n";
                    nfail++;
                }
                seen.insert( kv.first );
            }
        }
        if( f == 0 ) serial = st;
        std::cout << files[f] << ": " << st.size() << " stencils, " << nlong << " reaching beyond distance 3\n";
    }
    if( nfiles > 1 )
        for( const auto& kv : serial )
            if( !seen.count( kv.first ) )
            {
                std::cerr << "FAIL: no rank built the stencil of cell " << kv.first << "\n";
                nfail++;
            }
    std::cout << ( nfail ? "FAILED" : "PASSED" ) << " (" << land.size() << " land cells)\n";
    return nfail ? 1 : 0;
}

int doApply( int nfiles, char** files )
{
    std::map< long, std::string > serial;
    int nfail = 0;
    std::set< long > seen;
    for( int f = 0; f < nfiles; f++ )
    {
        std::ifstream in( files[f] );
        if( !in )
        {
            std::cerr << "error: cannot read " << files[f] << "\n";
            return 1;
        }
        std::string kind, val;
        long gdof;
        int owned;
        std::string line;
        while( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            if( !( ss >> kind ) || kind != "R" ) continue;
            ss >> gdof >> owned >> val;
            if( !owned ) continue;
            if( f == 0 )
                serial[gdof] = val;
            else
            {
                if( !seen.insert( gdof ).second )
                {
                    std::cerr << "FAIL: row " << gdof << " owned by two ranks\n";
                    nfail++;
                }
                auto it = serial.find( gdof );
                if( it == serial.end() || it->second != val )
                {
                    std::cerr << "FAIL: row " << gdof << ": serial " << ( it == serial.end() ? "-" : it->second )
                              << ", " << files[f] << " " << val << "\n";
                    nfail++;
                }
            }
        }
    }
    if( seen.size() != serial.size() )
    {
        std::cerr << "FAIL: " << seen.size() << " owned rows in parallel, " << serial.size() << " in serial\n";
        nfail++;
    }
    std::cout << ( nfail ? "FAILED" : "PASSED" ) << " (" << serial.size() << " target rows)\n";
    return nfail ? 1 : 0;
}

int doZeroLand( const char* in, const char* out )
{
    Core mb;
    Range cells;
    CHK( loadCells( mb, in, cells ), "cannot load " << in );
    Tag mtag, stag, wtag;
    CHK( mb.tag_get_handle( "GRID_IMASK", 1, MB_TYPE_INTEGER, mtag ), "no GRID_IMASK" );
    CHK( mb.tag_get_handle( "AnalyticalSolnSrcExact", 1, MB_TYPE_DOUBLE, stag ), "no AnalyticalSolnSrcExact" );
    CHK( mb.tag_get_handle( "SrcWet", 1, MB_TYPE_DOUBLE, wtag, MB_TAG_DENSE | MB_TAG_CREAT ), "SrcWet tag" );
    std::vector< int > mask( cells.size() );
    std::vector< double > v( cells.size() );
    CHK( mb.tag_get_data( mtag, cells, mask.data() ), "get mask" );
    CHK( mb.tag_get_data( stag, cells, v.data() ), "get field" );
    for( size_t i = 0; i < cells.size(); i++ )
        if( !mask[i] ) v[i] = 0.0;
    CHK( mb.tag_set_data( wtag, cells, v.data() ), "set SrcWet" );
    CHK( mb.write_file( out ), "cannot write " << out );
    return 0;
}

int doCoastal( const char* exactFile, const char* projFile, double h )
{
    Core mbe, mbp;
    Range ce, cp;
    CHK( loadCells( mbe, exactFile, ce ), "cannot load " << exactFile );
    CHK( loadCells( mbp, projFile, cp ), "cannot load " << projFile );
    Tag te, tp;
    CHK( mbe.tag_get_handle( "AnalyticalSolnTgtExact", 1, MB_TYPE_DOUBLE, te ), "no AnalyticalSolnTgtExact" );
    CHK( mbp.tag_get_handle( "ProjectedSolnTgt", 1, MB_TYPE_DOUBLE, tp ), "no ProjectedSolnTgt" );
    std::vector< int > ge( ce.size() ), gp( cp.size() );
    std::vector< double > ve( ce.size() ), vp( cp.size() );
    CHK( mbe.tag_get_data( mbe.globalId_tag(), ce, ge.data() ), "gid" );
    CHK( mbp.tag_get_data( mbp.globalId_tag(), cp, gp.data() ), "gid" );
    CHK( mbe.tag_get_data( te, ce, ve.data() ), "exact" );
    CHK( mbp.tag_get_data( tp, cp, vp.data() ), "projected" );
    std::map< int, double > proj;
    for( size_t i = 0; i < cp.size(); i++ )
        proj[gp[i]] = vp[i];
    std::vector< double > ctr, rad;
    CHK( cellGeometry( mbe, ce, ctr, rad ), "geometry" );
    // cell areas from the map generation (aream); vertex-radius squared if absent
    std::vector< double > area( ce.size() );
    Tag ta;
    const bool haveArea = MB_SUCCESS == mbe.tag_get_handle( "aream", 1, MB_TYPE_DOUBLE, ta ) &&
                          MB_SUCCESS == mbe.tag_get_data( ta, ce, area.data() );
    double se2 = 0, sx2 = 0, linf = 0, xinf = 0;
    size_t n = 0;
    for( size_t i = 0; i < ce.size(); i++ )
    {
        const double d = landDistance( &ctr[3 * i] );
        if( d <= rad[i] + h || d > rad[i] + 4.0 * h ) continue;
        auto it = proj.find( ge[i] );
        if( it == proj.end() ) continue;
        const double w   = haveArea ? area[i] : rad[i] * rad[i];
        const double err = it->second - ve[i];
        se2 += w * err * err;
        sx2 += w * ve[i] * ve[i];
        linf = std::max( linf, std::fabs( err ) );
        xinf = std::max( xinf, std::fabs( ve[i] ) );
        n++;
    }
    if( !haveArea ) printf( "(no aream tag: weights are cell radius squared)\n" );
    printf( "coastal cells %zu  relL2 %.6e  relLinf %.6e\n", n, sqrt( se2 / sx2 ), linf / xinf );
    return 0;
}
}  // namespace

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#endif
    int rc                = 2;
    const std::string cmd = argc > 1 ? argv[1] : "";
    if( cmd == "mask" && argc == 4 )
        rc = doMask( argv[2], argv[3] );
    else if( cmd == "stencil" && argc >= 4 )
        rc = doStencil( argc - 3, argv + 3, argv[2] );
    else if( cmd == "apply" && argc >= 4 )
        rc = doApply( argc - 2, argv + 2 );
    else if( cmd == "zeroland" && argc == 4 )
        rc = doZeroLand( argv[2], argv[3] );
    else if( cmd == "coastal" && argc == 5 )
        rc = doCoastal( argv[2], argv[3], std::atof( argv[4] ) );
    else
        std::cerr << "usage: " << argv[0]
                  << " mask <in> <out> | stencil <masked> <serial> [rank ...] | apply <serial> <rank> [...]"
                     " | zeroland <in> <out> | coastal <exact> <projected> <h>\n";
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return rc;
}
