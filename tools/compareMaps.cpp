/*
 * compareMaps.cpp
 * this tool will take 2 existing map files in nc format, and compare their sparse matrices
 * it also compares areas, fractions, and cell centres and corners (as points on the sphere)
 *
 * example of usage:
 * ./mbcmpmaps -i map1.nc -j map2.nc
 * will look for row, col, S entries, and use eigen3 sparse matrix constructor
 *
 * can be built only if netcdf and eigen3 are available
 *
 *
 */
#include "moab/MOABConfig.h"

#ifndef MOAB_HAVE_EIGEN3
#error compareMaps tool requires eigen3 configuration
#endif

#include "moab/ProgOptions.hpp"

#include "netcdf.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <queue>
#include <Eigen/Sparse>
#define ERR_NC( e )                                \
    {                                              \
        printf( "Error: %s\n", nc_strerror( e ) ); \
        exit( 2 );                                 \
    }

// copy from ReadNCDF.cpp some useful macros for reading from a netcdf file (exodus?)
// ncFile is an integer initialized when opening the nc file in read mode

int ncFile1;

#define GET_DIM1( ncdim, name, val )                            \
    {                                                           \
        int gdfail = nc_inq_dimid( ncFile1, name, &( ncdim ) ); \
        if( NC_NOERR == gdfail )                                \
        {                                                       \
            size_t tmp_val;                                     \
            gdfail = nc_inq_dimlen( ncFile1, ncdim, &tmp_val ); \
            if( NC_NOERR != gdfail )                            \
            {                                                   \
                ERR_NC( gdfail )                                \
            }                                                   \
            else                                                \
                ( val ) = tmp_val;                              \
        }                                                       \
        else                                                    \
            ( val ) = 0;                                        \
    }

#define GET_VAR1( name, id, dims )                                     \
    {                                                                  \
        ( id )     = -1;                                               \
        int gvfail = nc_inq_varid( ncFile1, name, &( id ) );           \
        if( NC_NOERR == gvfail )                                       \
        {                                                              \
            int ndims;                                                 \
            gvfail = nc_inq_varndims( ncFile1, id, &ndims );           \
            if( NC_NOERR == gvfail )                                   \
            {                                                          \
                ( dims ).resize( ndims );                              \
                gvfail = nc_inq_vardimid( ncFile1, id, &( dims )[0] ); \
                if( NC_NOERR != gvfail )                               \
                {                                                      \
                    ERR_NC( gvfail )                                   \
                }                                                      \
            }                                                          \
        }                                                              \
    }

#define GET_1D_INT_VAR1( name, id, vals )                                               \
    {                                                                                   \
        GET_VAR1( name, id, vals );                                                     \
        if( -1 != ( id ) )                                                              \
        {                                                                               \
            size_t ntmp;                                                                \
            int ivfail = nc_inq_dimlen( ncFile1, ( vals )[0], &ntmp );                  \
            if( NC_NOERR != ivfail )                                                    \
            {                                                                           \
                ERR_NC( ivfail )                                                        \
            }                                                                           \
            ( vals ).resize( ntmp );                                                    \
            size_t ntmp1 = 0;                                                           \
            ivfail       = nc_get_vara_int( ncFile1, id, &ntmp1, &ntmp, &( vals )[0] ); \
            if( NC_NOERR != ivfail )                                                    \
            {                                                                           \
                ERR_NC( ivfail )                                                        \
            }                                                                           \
        }                                                                               \
    }

#define GET_1D_DBL_VAR1( name, id, vals )                                                  \
    {                                                                                      \
        std::vector< int > dum_dims;                                                       \
        GET_VAR1( name, id, dum_dims );                                                    \
        if( -1 != ( id ) )                                                                 \
        {                                                                                  \
            size_t ntmp;                                                                   \
            int dvfail = nc_inq_dimlen( ncFile1, dum_dims[0], &ntmp );                     \
            if( NC_NOERR != dvfail )                                                       \
            {                                                                              \
                ERR_NC( dvfail )                                                           \
            }                                                                              \
            ( vals ).resize( ntmp );                                                       \
            size_t ntmp1 = 0;                                                              \
            dvfail       = nc_get_vara_double( ncFile1, id, &ntmp1, &ntmp, &( vals )[0] ); \
            if( NC_NOERR != dvfail )                                                       \
            {                                                                              \
                ERR_NC( dvfail )                                                           \
            }                                                                              \
        }                                                                                  \
    }

int ncFile2;

#define GET_DIM2( ncdim, name, val )                            \
    {                                                           \
        int gdfail = nc_inq_dimid( ncFile2, name, &( ncdim ) ); \
        if( NC_NOERR == gdfail )                                \
        {                                                       \
            size_t tmp_val;                                     \
            gdfail = nc_inq_dimlen( ncFile2, ncdim, &tmp_val ); \
            if( NC_NOERR != gdfail )                            \
            {                                                   \
                ERR_NC( gdfail )                                \
            }                                                   \
            else                                                \
                ( val ) = tmp_val;                              \
        }                                                       \
        else                                                    \
            ( val ) = 0;                                        \
    }

#define GET_VAR2( name, id, dims )                                     \
    {                                                                  \
        ( id )     = -1;                                               \
        int gvfail = nc_inq_varid( ncFile2, name, &( id ) );           \
        if( NC_NOERR == gvfail )                                       \
        {                                                              \
            int ndims;                                                 \
            gvfail = nc_inq_varndims( ncFile2, id, &ndims );           \
            if( NC_NOERR == gvfail )                                   \
            {                                                          \
                ( dims ).resize( ndims );                              \
                gvfail = nc_inq_vardimid( ncFile2, id, &( dims )[0] ); \
                if( NC_NOERR != gvfail )                               \
                {                                                      \
                    ERR_NC( gvfail )                                   \
                }                                                      \
            }                                                          \
        }                                                              \
    }

#define GET_1D_INT_VAR2( name, id, vals )                                               \
    {                                                                                   \
        GET_VAR2( name, id, vals );                                                     \
        if( -1 != ( id ) )                                                              \
        {                                                                               \
            size_t ntmp;                                                                \
            int ivfail = nc_inq_dimlen( ncFile2, ( vals )[0], &ntmp );                  \
            if( NC_NOERR != ivfail )                                                    \
            {                                                                           \
                ERR_NC( ivfail )                                                        \
            }                                                                           \
            ( vals ).resize( ntmp );                                                    \
            size_t ntmp1 = 0;                                                           \
            ivfail       = nc_get_vara_int( ncFile2, id, &ntmp1, &ntmp, &( vals )[0] ); \
            if( NC_NOERR != ivfail )                                                    \
            {                                                                           \
                ERR_NC( ivfail )                                                        \
            }                                                                           \
        }                                                                               \
    }

#define GET_1D_DBL_VAR2( name, id, vals )                                                  \
    {                                                                                      \
        std::vector< int > dum_dims;                                                       \
        GET_VAR2( name, id, dum_dims );                                                    \
        if( -1 != ( id ) )                                                                 \
        {                                                                                  \
            size_t ntmp;                                                                   \
            int dvfail = nc_inq_dimlen( ncFile2, dum_dims[0], &ntmp );                     \
            if( NC_NOERR != dvfail )                                                       \
            {                                                                              \
                ERR_NC( dvfail )                                                           \
            }                                                                              \
            ( vals ).resize( ntmp );                                                       \
            size_t ntmp1 = 0;                                                              \
            dvfail       = nc_get_vara_double( ncFile2, id, &ntmp1, &ntmp, &( vals )[0] ); \
            if( NC_NOERR != dvfail )                                                       \
            {                                                                              \
                ERR_NC( dvfail )                                                           \
            }                                                                              \
        }                                                                                  \
    }

#define GET_2D_DBL_VAR1( name, id, vals )                                                   \
    {                                                                                       \
        std::vector< int > dum_dims;                                                        \
        GET_VAR1( name, id, dum_dims );                                                     \
        if( -1 != ( id ) )                                                                  \
        {                                                                                   \
            size_t ntmp[2];                                                                 \
            int dvfail = nc_inq_dimlen( ncFile1, dum_dims[0], &ntmp[0] );                   \
            if( NC_NOERR != dvfail )                                                        \
            {                                                                               \
                ERR_NC( dvfail )                                                            \
            }                                                                               \
            dvfail = nc_inq_dimlen( ncFile1, dum_dims[1], &ntmp[1] );                       \
            if( NC_NOERR != dvfail )                                                        \
            {                                                                               \
                ERR_NC( dvfail )                                                            \
            }                                                                               \
            ( vals ).resize( ntmp[0] * ntmp[1] );                                           \
            size_t ntmp1[2] = { 0, 0 };                                                     \
            dvfail          = nc_get_vara_double( ncFile1, id, ntmp1, ntmp, &( vals )[0] ); \
            if( NC_NOERR != dvfail )                                                        \
            {                                                                               \
                ERR_NC( dvfail )                                                            \
            }                                                                               \
        }                                                                                   \
    }

#define GET_2D_DBL_VAR2( name, id, vals )                                                   \
    {                                                                                       \
        std::vector< int > dum_dims;                                                        \
        GET_VAR2( name, id, dum_dims );                                                     \
        if( -1 != ( id ) )                                                                  \
        {                                                                                   \
            size_t ntmp[2];                                                                 \
            int dvfail = nc_inq_dimlen( ncFile2, dum_dims[0], &ntmp[0] );                   \
            if( NC_NOERR != dvfail )                                                        \
            {                                                                               \
                ERR_NC( dvfail )                                                            \
            }                                                                               \
            dvfail = nc_inq_dimlen( ncFile2, dum_dims[1], &ntmp[1] );                       \
            if( NC_NOERR != dvfail )                                                        \
            {                                                                               \
                ERR_NC( dvfail )                                                            \
            }                                                                               \
            ( vals ).resize( ntmp[0] * ntmp[1] );                                           \
            size_t ntmp1[2] = { 0, 0 };                                                     \
            dvfail          = nc_get_vara_double( ncFile2, id, ntmp1, ntmp, &( vals )[0] ); \
            if( NC_NOERR != dvfail )                                                        \
            {                                                                               \
                ERR_NC( dvfail )                                                            \
            }                                                                               \
        }                                                                                   \
    }

typedef Eigen::Map< Eigen::VectorXd > EigenV;

// Largest difference norm seen over the metadata fields (areas, fractions, coordinates).
// The weight matrix alone does not make two maps equal: area_b normalises the projection and
// frac_a/frac_b carry the masking, so a serial-vs-parallel comparison that looks only at S can
// pass while the fields a consumer reads differ.
static double g_max_field_diff = 0.0;
// Largest difference norm over area_a/area_b alone: the fields that enter the weights.
static double g_max_area_diff = 0.0;

void diff_vect( const char* var_name, int n )
{
    // compare frac_a between maps
    std::vector< double > fraca1( n ), fraca2( n );
    int idfa1, idfa2;
    GET_1D_DBL_VAR1( var_name, idfa1, fraca1 );
    EigenV fa1( fraca1.data(), n );
    GET_1D_DBL_VAR2( var_name, idfa2, fraca2 );
    EigenV fa2( fraca2.data(), n );

    EigenV diff( fraca2.data(), n );
    diff = fa1 - fa2;

    int imin, imax;
    double minV = diff.minCoeff( &imin );
    double maxV = diff.maxCoeff( &imax );
    std::cout << var_name << " diff norm: " << diff.norm() << " min at " << imin << " : " << minV << " max at " << imax
              << " : " << maxV << "\n";
    if( diff.norm() > g_max_field_diff ) g_max_field_diff = diff.norm();
    if( ( std::string( var_name ) == "area_a" || std::string( var_name ) == "area_b" ) && diff.norm() > g_max_area_diff )
        g_max_area_diff = diff.norm();
    return;
}

// Cell centres and corners are compared as points on the unit sphere, not as longitude/latitude
// pairs: the same point can be written with longitude 0 or 360, any longitude names a pole, and
// the distance between two points is the chord between them, wherever they are. A map that equals
// another bit for bit still compares as exactly 0, since the conversion is the same for both.
// Longitudes are reduced to [0, 360) first (fmod is exact) and a latitude of +-90 is the pole
// itself, so that 0 vs 360, or a pole named by two longitudes, is also exactly 0 rather than the
// 1e-16 that cos(pi/2) and sin(2 pi) in floating point would give.
static void lonlat_deg_to_xyz( double lon, double lat, double p[3] )
{
    const double d2r = M_PI / 180.0;
    if( fabs( lat ) == 90.0 )
    {
        p[0] = p[1] = 0.0;
        p[2]        = ( lat > 0 ? 1.0 : -1.0 );
        return;
    }
    lon = fmod( lon, 360.0 );
    if( lon < 0.0 ) lon += 360.0;
    if( lon == 360.0 ) lon = 0.0;  // a tiny negative longitude rounds up to 360 above
    p[0]             = cos( lat * d2r ) * cos( lon * d2r );
    p[1]             = cos( lat * d2r ) * sin( lon * d2r );
    p[2]             = sin( lat * d2r );
}

// True if both maps have both variables; otherwise say so (h5mtoscrip writes no coordinates
// without -c, for instance) and skip them.
static bool in_both_maps( const std::string& xn, const std::string& yn )
{
    int id;
    if( nc_inq_varid( ncFile1, xn.c_str(), &id ) == NC_NOERR && nc_inq_varid( ncFile1, yn.c_str(), &id ) == NC_NOERR &&
        nc_inq_varid( ncFile2, xn.c_str(), &id ) == NC_NOERR && nc_inq_varid( ncFile2, yn.c_str(), &id ) == NC_NOERR )
        return true;
    std::cout << xn << "/" << yn << ": not in both maps, not compared\n";
    return false;
}

static double chord( const double p[3], const double q[3] )
{
    return sqrt( ( p[0] - q[0] ) * ( p[0] - q[0] ) + ( p[1] - q[1] ) * ( p[1] - q[1] ) +
                 ( p[2] - q[2] ) * ( p[2] - q[2] ) );
}

// xc/yc of one side: one point per cell.
void diff_centres( char side, int n )
{
    const std::string xn = std::string( "xc_" ) + side, yn = std::string( "yc_" ) + side;
    if( !in_both_maps( xn, yn ) ) return;
    std::vector< double > x1( n ), y1( n ), x2( n ), y2( n );
    int id;
    GET_1D_DBL_VAR1( xn.c_str(), id, x1 );
    GET_1D_DBL_VAR1( yn.c_str(), id, y1 );
    GET_1D_DBL_VAR2( xn.c_str(), id, x2 );
    GET_1D_DBL_VAR2( yn.c_str(), id, y2 );

    int nbits = 0, imax = 0;
    double sum2 = 0.0, dmax = 0.0;
    for( int i = 0; i < n; i++ )
    {
        if( x1[i] != x2[i] || y1[i] != y2[i] ) nbits++;
        double p[3], q[3];
        lonlat_deg_to_xyz( x1[i], y1[i], p );
        lonlat_deg_to_xyz( x2[i], y2[i], q );
        const double d = chord( p, q );
        sum2 += d * d;
        if( d > dmax ) dmax = d, imax = i;
    }
    const double dnorm = sqrt( sum2 );
    std::cout << xn << "/" << yn << ": " << nbits << " of " << n << " cells differ in lon/lat; as points, chord diff norm: "
              << dnorm << " max: " << dmax << " at cell " << imax + 1 << "\n";
    if( dnorm > g_max_field_diff ) g_max_field_diff = dnorm;
}

// The corners of cell i as points, dropping each one within mergeTol of the previous kept point
// (cyclically). This is the cell as a mesh sees it: a SCRIP lat-lon cell at a pole lists the pole
// twice with different longitudes, the mesh merges them into one vertex, and the writer pads the
// shorter list with a repeated corner.
static void cell_polygon( const std::vector< double >& lon, const std::vector< double >& lat, int i, int nv,
                          std::vector< std::array< double, 3 > >& poly )
{
    const double mergeTol = 1.e-12;  // the SCRIP reader's vertex merge tolerance
    poly.clear();
    for( int j = 0; j < nv; j++ )
    {
        std::array< double, 3 > p;
        lonlat_deg_to_xyz( lon[(size_t)i * nv + j], lat[(size_t)i * nv + j], p.data() );
        if( poly.empty() || chord( p.data(), poly.back().data() ) >= mergeTol ) poly.push_back( p );
    }
    while( poly.size() > 1 && chord( poly.front().data(), poly.back().data() ) < mergeTol )
        poly.pop_back();
}

// xv/yv of one side. Two cells agree when their polygons have the same corners in the same cyclic
// order; the start corner may differ. The distance of a cell is the largest corner chord at the
// best start; polygons with different corner counts are reported separately.
void diff_corners( char side, int n, int nv1, int nv2 )
{
    const std::string xn = std::string( "xv_" ) + side, yn = std::string( "yv_" ) + side;
    if( !in_both_maps( xn, yn ) ) return;
    std::vector< double > x1, y1, x2, y2;
    int id;
    GET_2D_DBL_VAR1( xn.c_str(), id, x1 );
    GET_2D_DBL_VAR1( yn.c_str(), id, y1 );
    GET_2D_DBL_VAR2( xn.c_str(), id, x2 );
    GET_2D_DBL_VAR2( yn.c_str(), id, y2 );

    int nbits = 0, nshifted = 0, ncount = 0, imax = 0;
    double sum2 = 0.0, dmax = 0.0;
    std::vector< std::array< double, 3 > > P, Q;
    for( int i = 0; i < n; i++ )
    {
        bool same = ( nv1 == nv2 );
        for( int j = 0; same && j < nv1; j++ )
            same = x1[(size_t)i * nv1 + j] == x2[(size_t)i * nv2 + j] && y1[(size_t)i * nv1 + j] == y2[(size_t)i * nv2 + j];
        if( same ) continue;
        nbits++;
        cell_polygon( x1, y1, i, nv1, P );
        cell_polygon( x2, y2, i, nv2, Q );
        if( P.size() != Q.size() )
        {
            if( ncount == 0 )
                std::cout << "   " << xn << "/" << yn << " cell " << i + 1 << " has " << P.size() << " distinct corners in map 1, "
                          << Q.size() << " in map 2\n";
            ncount++;
            continue;
        }
        const size_t m = P.size();
        double best    = HUGE_VAL;
        size_t kbest   = 0;
        for( size_t k = 0; k < m; k++ )
        {
            double d = 0.0;
            for( size_t j = 0; j < m && d < best; j++ )
                d = std::max( d, chord( P[j].data(), Q[( j + k ) % m].data() ) );
            if( d < best ) best = d, kbest = k;
        }
        if( kbest != 0 ) nshifted++;
        sum2 += best * best;
        if( best > dmax ) dmax = best, imax = i;
    }
    const double dnorm = sqrt( sum2 );
    std::cout << xn << "/" << yn << ": " << nbits << " of " << n << " cells differ in lon/lat; as polygons, chord diff norm: "
              << dnorm << " max: " << dmax << " at cell " << imax + 1 << " (" << nshifted
              << " start at another corner, " << ncount << " with a different corner count)\n";
    if( dnorm > g_max_field_diff ) g_max_field_diff = dnorm;
    if( ncount > 0 ) g_max_field_diff = HUGE_VAL;
}

typedef Eigen::Triplet< double > Triplet;

struct CompareTriplets
{
    bool operator()( Triplet& a, Triplet& b )
    {
        return fabs( a.value() ) > fabs( b.value() );
    }
};

int main( int argc, char* argv[] )
{

    ProgOptions opts;

    std::string inputfile1, inputfile2;
    opts.addOpt< std::string >( "firstMap,i", "input filename 1", &inputfile1 );
    opts.addOpt< std::string >( "secondMap,j", "input second map", &inputfile2 );
    int print_diff = 10;
    opts.addOpt< int >( "print_differences,p", "number of differing entries to print (default 10)", &print_diff );
    double tolerance = -1.0;
    opts.addOpt< double >( "tolerance,t", "tolerance for pass/fail (exit code 1 if diff norm exceeds this)", &tolerance );
    // An absolute bound on ||W1-W2|| is a different bound per map: the norm accumulates over
    // every nonzero, so the same few-ulp-per-weight agreement reads as 1e-12 on a 38k-entry map
    // and 1e-11 on a 3.8M-entry one. Dividing by ||W1|| gives a size-independent measure, so one
    // number can hold across the suite without being slack on the small maps.
    double rel_tolerance = -1.0;
    opts.addOpt< double >( "rel_tolerance,r",
                           "relative tolerance for pass/fail: compare ||W1-W2||/||W1|| instead of ||W1-W2||, so the "
                           "bound does not tighten per weight as the map grows. Combined with -t when both are given",
                           &rel_tolerance );
    bool check_areas = false;
    opts.addOpt< void >( "check_areas,A",
                         "also apply the tolerance to area_a/area_b (the fields the weights are normalised by), "
                         "but not to frac or the coordinate arrays whose conventions differ between map writers",
                         &check_areas );
    bool check_fields = false;
    opts.addOpt< void >( "check_fields,a",
                         "also apply the tolerance to area_a/b, frac_a/b, xc/yc and the vertex arrays, not just to "
                         "the weight matrix",
                         &check_fields );

    opts.parseCommandLine( argc, argv );

    // Open netcdf/exodus file
    int fail = nc_open( inputfile1.c_str(), 0, &ncFile1 );
    if( NC_NOWRITE != fail )
    {
        ERR_NC( fail )
    }

    std::cout << " opened " << inputfile1 << " for map 1 \n";

    fail = nc_open( inputfile2.c_str(), 0, &ncFile2 );
    if( NC_NOWRITE != fail )
    {
        ERR_NC( fail )
    }

    std::cout << " opened " << inputfile2 << " for map 2 \n";
    int temp_dim;
    int na1, nb1, ns1, na2, nb2, ns2, nv_a, nv_b, nv_a2, nv_b2;
    GET_DIM1( temp_dim, "n_a", na1 );
    GET_DIM2( temp_dim, "n_a", na2 );
    GET_DIM1( temp_dim, "n_b", nb1 );
    GET_DIM2( temp_dim, "n_b", nb2 );
    GET_DIM1( temp_dim, "n_s", ns1 );
    GET_DIM2( temp_dim, "n_s", ns2 );
    GET_DIM1( temp_dim, "nv_a", nv_a );
    GET_DIM2( temp_dim, "nv_a", nv_a2 );
    GET_DIM1( temp_dim, "nv_b", nv_b );
    GET_DIM2( temp_dim, "nv_b", nv_b2 );
    // Corner arrays are compared as polygons, so maps padded to different widths still compare.
    if( nv_a != nv_a2 || nv_b != nv_b2 )
        std::cout << " different nv dimensions: nv_a " << nv_a << " vs " << nv_a2 << ", nv_b " << nv_b << " vs " << nv_b2
                  << "\n";
    std::cout << " n_a, n_b, n_s : " << na1 << ", " << nb1 << ", " << ns1 << " for map 1 \n";

    std::cout << " n_a, n_b, n_s : " << na2 << ", " << nb2 << ", " << ns2 << " for map 2 \n";
    if( na1 != na2 || nb1 != nb2 )
    {
        std::cout << " different dimensions bail out \n";
        return 1;
    }
    std::vector< int > col1( ns1 ), row1( ns1 );
    std::vector< int > col2( ns2 ), row2( ns2 );

    std::vector< double > val1( ns1 ), val2( ns2 );

    int idrow1, idcol1, idrow2, idcol2, ids1, ids2;
    GET_1D_INT_VAR1( "row", idrow1, row1 );
    GET_1D_INT_VAR1( "col", idcol1, col1 );
    GET_1D_DBL_VAR1( "S", ids1, val1 );
    GET_1D_INT_VAR2( "row", idrow2, row2 );
    GET_1D_INT_VAR2( "col", idcol2, col2 );
    GET_1D_DBL_VAR2( "S", ids2, val2 );

    // first matrix

    std::vector< Triplet > tripletList;
    tripletList.reserve( ns1 );
    for( int iv = 0; iv < ns1; iv++ )
    {
        tripletList.push_back( Triplet( row1[iv] - 1, col1[iv] - 1, val1[iv] ) );
    }
    Eigen::SparseMatrix< double > weight1( nb1, na1 );

    weight1.setFromTriplets( tripletList.begin(), tripletList.end() );
    weight1.makeCompressed();

    if( ns1 != ns2 ) tripletList.resize( ns2 );
    for( int iv = 0; iv < ns2; iv++ )
    {
        tripletList[iv] = Triplet( row2[iv] - 1, col2[iv] - 1, val2[iv] );
    }
    Eigen::SparseMatrix< double > weight2( nb2, na2 );

    weight2.setFromTriplets( tripletList.begin(), tripletList.end() );
    weight2.makeCompressed();

    // default storage type is column major
    Eigen::SparseMatrix< double > diff = weight1 - weight2;
    diff.makeCompressed();  // is it needed or not ?
    auto coeffs = diff.coeffs();
    double maxv = coeffs.maxCoeff();
    double minv = coeffs.minCoeff();
    std::cout << " euclidian norm for difference: " << diff.norm()
              << " \n squared norm for difference: " << diff.squaredNorm() << "\n"
              << " minv: " << minv << " maxv: " << maxv << "\n";

    // print out the largest print_diff absolute values and position in diff sparse matrix, but only
    // when the difference fails the tolerance given (any nonzero difference if none was given)
    const double absNorm = diff.norm(), w1Norm = weight1.norm();
    bool listDiffs       = ( tolerance >= 0.0 ? absNorm > tolerance : absNorm > 0.0 );
    if( rel_tolerance >= 0.0 )
        listDiffs = ( tolerance >= 0.0 && listDiffs ) || ( w1Norm > 0.0 ? absNorm / w1Norm : absNorm ) > rel_tolerance;
    std::priority_queue< Triplet, std::vector< Triplet >, CompareTriplets > largestDiffs;

    for( int k = 0; listDiffs && ( k < diff.outerSize() ); ++k )  // this is by column
    {
        for( Eigen::SparseMatrix< double >::InnerIterator it( diff, k ); ( it ); ++it )
        {
            double val = it.value();
            Triplet tp( it.row(), it.col(), val );
            largestDiffs.push( tp );
            if( largestDiffs.size() > (size_t)print_diff ) largestDiffs.pop();
        }
    }
    std::cout << std::setprecision( 16 );
    int counter = 0;
    while( !largestDiffs.empty() )
    {
        Triplet tp = largestDiffs.top();
        largestDiffs.pop();

        int row = tp.row();
        int col = tp.col();
        std::cout << " counter:" << counter << "\t col: " << col + 1 << "\t row: " << row + 1
                  << "\t diff: " << tp.value();
        std::cout << "\t map1: " << weight1.coeffRef( row, col ) << "\t map2: " << weight2.coeffRef( row, col )
                  << "\n";  // row index
        counter++;
    }

    // compare frac_a between maps
    diff_vect( "frac_a", na1 );
    diff_vect( "frac_b", nb1 );
    diff_vect( "area_a", na1 );
    diff_vect( "area_b", nb1 );
    diff_centres( 'a', na1 );
    diff_centres( 'b', nb1 );
    diff_corners( 'a', na1, nv_a, nv_a2 );
    diff_corners( 'b', nb1, nv_b, nv_b2 );

    double diffNorm = diff.norm();

    // ||W1|| is the reference the relative bound is taken against. A zero reference means map 1
    // has no weights at all, in which case any difference is total: report it rather than
    // dividing by zero.
    const double refNorm = weight1.norm();
    const double relDiffNorm = ( refNorm > 0.0 ? diffNorm / refNorm : ( diffNorm > 0.0 ? HUGE_VAL : 0.0 ) );
    if( rel_tolerance >= 0.0 )
    {
        std::cout << " relative diff norm: " << std::setprecision( 16 ) << relDiffNorm << " ( ||W1-W2|| " << diffNorm
                  << " / ||W1|| " << refNorm << " )\n";
    }

    if( tolerance >= 0.0 && diffNorm > tolerance )
    {
        std::cout << " FAILED: diff norm " << std::setprecision( 16 ) << diffNorm << " exceeds tolerance " << tolerance
                  << "\n";
        return 1;
    }
    if( rel_tolerance >= 0.0 && relDiffNorm > rel_tolerance )
    {
        std::cout << " FAILED: relative diff norm " << std::setprecision( 16 ) << relDiffNorm
                  << " exceeds relative tolerance " << rel_tolerance << "\n";
        return 1;
    }
    if( check_areas && tolerance >= 0.0 && g_max_area_diff > tolerance )
    {
        std::cout << " FAILED: largest area diff norm " << std::setprecision( 16 ) << g_max_area_diff
                  << " exceeds tolerance " << tolerance << "\n";
        return 1;
    }
    if( check_fields && tolerance >= 0.0 && g_max_field_diff > tolerance )
    {
        std::cout << " FAILED: largest field (area/frac/coordinate) diff norm " << std::setprecision( 16 )
                  << g_max_field_diff << " exceeds tolerance " << tolerance << "\n";
        return 1;
    }

    if( tolerance >= 0.0 )
    {
        std::cout << " PASSED: diff norm " << std::setprecision( 16 ) << diffNorm << " within tolerance " << tolerance
                  << "\n";
    }
    if( rel_tolerance >= 0.0 )
    {
        std::cout << " PASSED: relative diff norm " << std::setprecision( 16 ) << relDiffNorm
                  << " within relative tolerance " << rel_tolerance << "\n";
    }

    return 0;
}
