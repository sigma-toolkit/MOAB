/*
 * limiter_remap_test: the bounds-preserving limiters of TempestOnlineMap on real spherical remaps.
 *
 * repro_limiter_test checks moab::ReproLimiter on synthetic numbers. This test goes through the
 * whole path a user takes: meshes, coverage with ghost layers, overlap mesh, high-order FV map,
 * projection, limiter. Meshes are built in memory with TempestRemap's generators (cubed sphere to
 * hexagons and back), so no mesh files are needed.
 *
 * Five fields, from very smooth to discontinuous, as exact cell means (see "Fields" below):
 *     Y22, Y32_16, two cosine bells, two slotted cylinders, Y22 + cylinders.
 *
 * Limiters, by the name used in the table this test prints:
 *     caas    LIMITER_CAAS    clip-and-assured-sum, one global correction
 *     tree    LIMITER_TREE    quasi-local tree-based limiter (QLT) on a fixed tree
 *     rows    LIMITER_ROWS    row projection, mass moves inside one source cell only
 *     caas2   CAAS_LOCAL      with a low-order companion map (ApplyWeightsWithDualMap)
 *     tree2   LIMITER_TREE    with a low-order companion map
 *
 * What is checked, for each map:
 *     1. Bits.      Every value on N ranks equals the one-rank value in every bit, for blocks, very
 *                   uneven blocks, scattered cells, and a partition where one rank owns no target
 *                   cell and another no source cell. Also for a field with a NaN and one with 1e30.
 *     2. Bounds.    No value leaves the range of the source cells it may depend on, not even by one bit.
 *     3. Mass.      The global mass of the source is kept to roundoff.
 *     4. Accuracy.  The ordering of the methods found in the study behind these limiters holds:
 *                   on cylinders tree beats caas and rows beats tree, on smooth fields no method
 *                   is far from caas.
 *     5. Locality.  tree and rows change fewer cells than caas on Y32_16, and put less of the
 *                   correction on cells that are not next to a violation.
 *     6. Refusals.  Unsupported uses return an error instead of a wrong field.
 *     7. Old modes. CAAS_GLOBAL and CAAS_LOCAL run to the end when a rank has no mass defect of
 *                   its own, and agree with one rank to roundoff. They are not expected to be
 *                   bit-for-bit. Before the collective was made unconditional this aborted.
 *                   Left out where a rank owns no target cell, which they do not support.
 *
 * Run it on 1, 2, 4 and 5 ranks. Without MPI the checks of 1 are skipped.
 */
#include "moab/Core.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"
#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#include "moab_mpi.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

using namespace moab;

namespace
{

int g_rank = 0, g_size = 1, g_fail = 0;

#define CHECK( cond, ... )                                            \
    do                                                                \
    {                                                                 \
        if( !( cond ) )                                               \
        {                                                             \
            ++g_fail;                                                 \
            printf( "[%d] FAIL %s:%d ", g_rank, __FILE__, __LINE__ ); \
            printf( __VA_ARGS__ );                                    \
            printf( "\n" );                                           \
        }                                                             \
    } while( 0 )

// Setup errors leave the ranks in different places, so there is nothing to continue with.
#define REQUIRE( call )                                                                    \
    do                                                                                     \
    {                                                                                      \
        if( MB_SUCCESS != ( call ) )                                                       \
        {                                                                                  \
            fprintf( stderr, "[%d] FATAL %s:%d " #call "\n", g_rank, __FILE__, __LINE__ ); \
            die();                                                                         \
        }                                                                                  \
    } while( 0 )

void die()
{
#ifdef MOAB_HAVE_MPI
    MPI_Abort( MPI_COMM_WORLD, 1 );
#endif
    std::exit( 1 );
}

typedef std::array< double, 3 > Point;

double dot( const Point& a, const Point& b )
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

GlobalMesh generate( bool hexagons, int resolution )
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

Point on_sphere( double lon, double lat )
{
    return Point{ { std::cos( lat ) * std::cos( lon ), std::cos( lat ) * std::sin( lon ), std::sin( lat ) } };
}

// The point values of the basic fields: Y22, Y32_16, bells and the indicator of the slotted cylinders.
// Bells and cylinders have radius 1/2 around the two centres of the usual transport tests.
std::array< double, 4 > evaluate( const Point& x )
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
std::vector< std::vector< double > > cell_means( const GlobalMesh& g )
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

int owner_of( int i, int n, Partition how, bool target, int np )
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
// One pair of maps on one communicator
// ------------------------------------------------------------------------------------------------

struct Method
{
    const char* name;
    TempestOnlineMap::CAASType type;
    bool dual;  // apply with the low-order companion map
};
const Method kMethods[] = {
    { "none", TempestOnlineMap::CAAS_NONE, false },    { "caas", TempestOnlineMap::LIMITER_CAAS, false },
    { "tree", TempestOnlineMap::LIMITER_TREE, false }, { "rows", TempestOnlineMap::LIMITER_ROWS, false },
    { "caas2", TempestOnlineMap::CAAS_LOCAL, true },   { "tree2", TempestOnlineMap::LIMITER_TREE, true } };
const int kNumMethods = 6;
enum
{
    mNone,
    mCaas,
    mTree,
    mRows,
    mCaas2,
    mTree2
};

class Remap
{
  public:
#ifdef MOAB_HAVE_MPI
    Remap( const GlobalMesh& src, const GlobalMesh& tgt, int order, Partition how, MPI_Comm comm )
        : pcomm( &mb, comm, &pcommIndex ), remapper( &mb, &pcomm )
    {
        MPI_Comm_rank( comm, &rank );
        MPI_Comm_size( comm, &np );
#else
    Remap( const GlobalMesh& src, const GlobalMesh& tgt, int order, Partition how ) : remapper( &mb )
    {
#endif
        remapper.meshValidate     = true;
        remapper.constructEdgeMap = false;
        REQUIRE( remapper.initialize() );
        addMesh( src, Remapper::SourceMesh, how );
        addMesh( tgt, Remapper::TargetMesh, how );
        REQUIRE( remapper.ConvertMeshToTempest( Remapper::SourceMesh ) );
        REQUIRE( remapper.ConvertMeshToTempest( Remapper::TargetMesh ) );
        // as mbtempest does: a fit of order p needs p + 1 layers of ghost cells
        REQUIRE( remapper.ConstructCoveringSet( 1e-12, 1.0, 1.0, 1e-7, false, false, order > 1 ? order + 1 : 0 ) );
        REQUIRE( remapper.ComputeOverlapMesh( true, false ) );

        GenerateOfflineMapAlgorithmOptions options;
        options.nPout     = 1;
        options.fNoCheck  = true;
        options.fMonotone = false;
        high.reset( new TempestOnlineMap( &remapper ) );
        options.nPin = order;
        REQUIRE( high->GenerateRemappingWeights( "fv", "fv", options, "GLOBAL_ID", "GLOBAL_ID" ) );
        low.reset( new TempestOnlineMap( &remapper ) );
        options.nPin = 1;
        REQUIRE( low->GenerateRemappingWeights( "fv", "fv", options, "GLOBAL_ID", "GLOBAL_ID" ) );

        const double zero = 0.0;
        REQUIRE( mb.tag_get_handle( "limiter_src", 1, MB_TYPE_DOUBLE, srcTag, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
        REQUIRE( mb.tag_get_handle( "limiter_tgt", 1, MB_TYPE_DOUBLE, tgtTag, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
        ids( Remapper::CoveringMesh, srcGid );
        ids( Remapper::TargetMesh, tgtGid );
    }

    ~Remap()
    {
        high.reset();
        low.reset();
        remapper.clear();
    }

    // Project the field (indexed by global id - 1) and limit it. Values are in the order of tgtGid.
    ErrorCode apply( const std::vector< double >& field, const Method& m, std::vector< double >& y )
    {
        const std::vector< EntityHandle >& s = remapper.GetMeshEntitiesOrdered( Remapper::CoveringMesh );
        const std::vector< EntityHandle >& t = remapper.GetMeshEntitiesOrdered( Remapper::TargetMesh );
        std::vector< double > x( s.size() );
        for( size_t i = 0; i < s.size(); ++i )
            x[i] = field[srcGid[i] - 1];
        // an empty list means "the whole mesh" to MOAB
        if( !s.empty() ) MB_CHK_ERR( mb.tag_set_data( srcTag, s.data(), (int)s.size(), x.data() ) );
        const ErrorCode rval = m.dual ? high->ApplyWeightsWithDualMap( srcTag, tgtTag, low.get(), m.type )
                                      : high->ApplyWeights( srcTag, tgtTag, false, m.type );
        y.assign( t.size(), 0.0 );
        if( MB_SUCCESS == rval && !t.empty() )
            MB_CHK_ERR( mb.tag_get_data( tgtTag, t.data(), (int)t.size(), y.data() ) );
        return rval;
    }

    ErrorCode applyTransposed( TempestOnlineMap::CAASType type )
    {
        return high->ApplyWeights( srcTag, tgtTag, true, type );
    }

    std::vector< int > srcGid, tgtGid;  // covering source cells, owned target cells
    Mesh* overlap()
    {
        return remapper.GetMesh( Remapper::OverlapMesh );
    }
    Mesh* target()
    {
        return remapper.GetMesh( Remapper::TargetMesh );
    }

  private:
    // Create this rank's share of a mesh. Ids are those of the global mesh, never renumbered.
    void addMesh( const GlobalMesh& g, Remapper::IntersectionContext ctx, Partition how )
    {
        EntityHandle set = remapper.GetMeshSet( ctx );
        const Tag gid    = mb.globalId_tag();
        std::map< int, EntityHandle > vertex;
        Range cells;
        for( int i = 0; i < (int)g.cell.size(); ++i )
        {
            if( owner_of( i, (int)g.cell.size(), how, ctx == Remapper::TargetMesh, np ) != rank ) continue;
            std::vector< EntityHandle > conn;
            for( size_t k = 0; k < g.cell[i].size(); ++k )
            {
                const int v = g.cell[i][k];
                if( !vertex.count( v ) )
                {
                    const int id = v + 1;
                    REQUIRE( mb.create_vertex( g.node[v].data(), vertex[v] ) );
                    REQUIRE( mb.tag_set_data( gid, &vertex[v], 1, &id ) );
                }
                conn.push_back( vertex[v] );
            }
            EntityHandle e;
            const int id = i + 1;
            REQUIRE( mb.create_element( conn.size() == 4 ? MBQUAD : MBPOLYGON, conn.data(), (int)conn.size(), e ) );
            REQUIRE( mb.tag_set_data( gid, &e, 1, &id ) );
            cells.insert( e );
        }
        Range verts;
        if( !cells.empty() ) REQUIRE( mb.get_connectivity( cells, verts ) );
        REQUIRE( mb.add_entities( set, verts ) );
        REQUIRE( mb.add_entities( set, cells ) );
#ifdef MOAB_HAVE_MPI
        if( np > 1 ) REQUIRE( pcomm.resolve_shared_ents( set, cells, 2, -1, nullptr, &gid ) );
#endif
        remapper.SetMeshSet( ctx, set, &cells );
    }

    void ids( Remapper::IntersectionContext ctx, std::vector< int >& gid )
    {
        const std::vector< EntityHandle >& e = remapper.GetMeshEntitiesOrdered( ctx );
        gid.resize( e.size() );
        if( !e.empty() ) REQUIRE( mb.tag_get_data( mb.globalId_tag(), e.data(), (int)e.size(), gid.data() ) );
    }

    Core mb;
#ifdef MOAB_HAVE_MPI
    int pcommIndex = 0;
    ParallelComm pcomm;
#endif
    int rank = 0, np = 1;
    TempestRemapper remapper;
    std::unique_ptr< TempestOnlineMap > high, low;
    Tag srcTag = 0, tgtTag = 0;
};

// ------------------------------------------------------------------------------------------------
// Checks
// ------------------------------------------------------------------------------------------------

bool same_bits( double a, double b )
{
    return 0 == std::memcmp( &a, &b, sizeof( double ) );
}

// What one rank gives, in global id order, and what the quality checks need to know about the mesh.
struct Reference
{
    std::vector< std::vector< double > > y[kNumMethods];  // [method][field][cell]
    std::vector< std::vector< double > > old[2];          // CAAS_GLOBAL and CAAS_LOCAL
    std::vector< double > area;                           // target cells
    std::vector< std::set< int > > feeds, reach;          // source cells overlapped, and with vertex neighbours
    std::vector< double > srcMass;                        // per field, over the overlap
};

const Method kOld[2] = { { "global", TempestOnlineMap::CAAS_GLOBAL, false },
                         { "local", TempestOnlineMap::CAAS_LOCAL, false } };

Reference serial( const GlobalMesh& src,
                  const GlobalMesh& tgt,
                  int order,
                  const std::vector< std::vector< double > >& field )
{
#ifdef MOAB_HAVE_MPI
    Remap r( src, tgt, order, Blocks, MPI_COMM_SELF );
#else
    Remap r( src, tgt, order, Blocks );
#endif
    const size_t nt = tgt.cell.size();
    Reference ref;
    std::vector< double > y;
    for( int m = 0; m < kNumMethods + 2; ++m )
        for( int f = 0; f < kNumFields; ++f )
        {
            if( m >= kNumMethods && f >= kNumSmooth ) continue;
            const Method& method = m < kNumMethods ? kMethods[m] : kOld[m - kNumMethods];
            REQUIRE( r.apply( field[f], method, y ) );
            std::vector< double > g( nt );
            for( size_t i = 0; i < y.size(); ++i )
                g[r.tgtGid[i] - 1] = y[i];
            ( m < kNumMethods ? ref.y[m] : ref.old[m - kNumMethods] ).push_back( g );
        }

    ref.area.resize( nt );
    for( size_t i = 0; i < nt; ++i )
        ref.area[r.tgtGid[i] - 1] = r.target()->vecFaceArea[i];
    ref.feeds.resize( nt );
    ref.srcMass.assign( kNumFields, 0.0 );
    const Mesh* ov = r.overlap();
    for( size_t i = 0; i < ov->faces.size(); ++i )
    {
        const int s = r.srcGid[ov->vecSourceFaceIx[i]] - 1, t = r.tgtGid[ov->vecTargetFaceIx[i]] - 1;
        ref.feeds[t].insert( s );
        for( int f = 0; f < kNumSmooth; ++f )
            ref.srcMass[f] += ov->vecFaceArea[i] * field[f][s];
    }
    // the bounds of a map of order > 1 reach one layer of vertex neighbours further
    std::vector< std::vector< int > > at( src.node.size() );
    for( size_t s = 0; s < src.cell.size(); ++s )
        for( int v : src.cell[s] )
            at[v].push_back( (int)s );
    ref.reach = ref.feeds;
    if( order > 1 )
        for( size_t t = 0; t < nt; ++t )
            for( int s : ref.feeds[t] )
                for( int v : src.cell[s] )
                    ref.reach[t].insert( at[v].begin(), at[v].end() );
    return ref;
}

double l2_error( const Reference& ref, const std::vector< double >& y, const std::vector< double >& exact )
{
    double e = 0, n = 0;
    for( size_t i = 0; i < y.size(); ++i )
    {
        e += ref.area[i] * ( y[i] - exact[i] ) * ( y[i] - exact[i] );
        n += ref.area[i] * exact[i] * exact[i];
    }
    return std::sqrt( e / n );
}

// Checks 2 to 5, on the one-rank result. Prints the table of the study for this pair of meshes.
void check_quality( const Reference& ref,
                    const std::string& name,
                    const std::vector< std::vector< double > >& source,
                    const std::vector< std::vector< double > >& exact )
{
    const size_t nt = ref.area.size();
    printf( "\n%s\n%-10s %-6s %11s %8s %9s %9s %7s %8s\n", name.c_str(), "field", "method", "L2 error", "/ caas",
            "bounds", "mass", "cells", "remote" );
    for( int f = 0; f < kNumSmooth; ++f )
    {
        std::vector< double > lo( nt, 1e300 ), hi( nt, -1e300 );
        double fmin = 1e300, fmax = -1e300;
        for( size_t t = 0; t < nt; ++t )
            for( int s : ref.reach[t] )
            {
                lo[t] = std::min( lo[t], source[f][s] );
                hi[t] = std::max( hi[t], source[f][s] );
                fmin  = std::min( fmin, lo[t] );
                fmax  = std::max( fmax, hi[t] );
            }
        const double range = fmax - fmin;

        // cells that share a source cell with an out-of-bounds cell of the unlimited projection
        const std::vector< double >& raw = ref.y[mNone][f];
        std::set< int > active;
        int violations = 0;
        for( size_t t = 0; t < nt; ++t )
            if( raw[t] < lo[t] - 1e-9 * range || raw[t] > hi[t] + 1e-9 * range )
            {
                ++violations;
                active.insert( ref.feeds[t].begin(), ref.feeds[t].end() );
            }
        CHECK( violations > 0, "%s %s: nothing to limit, the test is empty", name.c_str(), kFieldName[f] );

        double err[kNumMethods], remote[kNumMethods];
        int cells[kNumMethods];
        for( int m = 0; m < kNumMethods; ++m )
        {
            const std::vector< double >& y = ref.y[m][f];
            double out = 0, far = 0, all = 0;
            long double mass = 0;
            cells[m]         = 0;
            for( size_t t = 0; t < nt; ++t )
            {
                out = std::max( out, std::max( y[t] - hi[t], lo[t] - y[t] ) / range );
                mass += (long double)ref.area[t] * y[t];
                const double change = ref.area[t] * std::fabs( y[t] - raw[t] );
                bool near           = false;
                for( int s : ref.feeds[t] )
                    near = near || active.count( s );
                all += change;
                if( !near ) far += change;
                if( !same_bits( y[t], raw[t] ) ) ++cells[m];
            }
            const double dm = (double)( mass / ref.srcMass[f] - 1 );
            err[m]          = l2_error( ref, y, exact[f] );
            remote[m]       = all > 0 ? far / all : 0.0;
            CHECK( std::fabs( dm ) < 2e-14, "%s %s %s: relative mass error %.2e", name.c_str(), kFieldName[f],
                   kMethods[m].name, dm );
            // The two-map path bounds a cell by the whole stencil of its high-order row, which is wider
            // than the range used here, so the strict check covers the overlap-based limiters only.
            if( m == mCaas || m == mTree || m == mRows )
                CHECK( out <= 0.0, "%s %s %s: out of bounds by %.2e of the range", name.c_str(), kFieldName[f],
                       kMethods[m].name, out );
            printf( "%-10s %-6s %11.3e %8.3f %9.1e %9.1e %7d %7.1f%%\n", kFieldName[f], kMethods[m].name, err[m],
                    m ? err[m] / err[mCaas] : 0.0, out, dm, cells[m], 100 * remote[m] );
        }

        if( f == kCylinders )
        {
            CHECK( err[mTree] < err[mCaas], "%s: tree is not better than caas on cylinders", name.c_str() );
            CHECK( err[mRows] < err[mTree], "%s: rows is not better than tree on cylinders", name.c_str() );
            CHECK( err[mTree2] < err[mCaas2], "%s: tree2 is not better than caas2 on cylinders", name.c_str() );
        }
        if( f == kY22 || f == kY32 || f == kMix )
            CHECK( err[mTree] < 1.5 * err[mCaas] && err[mRows] < 1.5 * err[mCaas],
                   "%s %s: error of tree %.3f and rows %.3f times that of caas", name.c_str(), kFieldName[f],
                   err[mTree] / err[mCaas], err[mRows] / err[mCaas] );
        if( f == kY32 )
            CHECK( 2 * cells[mTree] < cells[mCaas] && 2 * cells[mRows] < cells[mCaas],
                   "%s: cells changed: caas %d, tree %d, rows %d", name.c_str(), cells[mCaas], cells[mTree],
                   cells[mRows] );
        if( f == kBells )
            CHECK( remote[mTree] < 0.5 * remote[mCaas] && remote[mRows] < 0.01,
                   "%s: remote share of the correction: caas %.3f, tree %.3f, rows %.3f", name.c_str(), remote[mCaas],
                   remote[mTree], remote[mRows] );
    }

    // A NaN source cell: exactly the cells whose projection is NaN stay NaN.
    for( int m = mCaas; m <= mRows; ++m )
    {
        int differ = 0;
        for( size_t t = 0; t < nt; ++t )
            differ += std::isnan( ref.y[m][kNaN][t] ) != std::isnan( ref.y[mNone][kNaN][t] );
        CHECK( differ == 0, "%s %s: NaN set differs in %d cells", name.c_str(), kMethods[m].name, differ );
    }
    // A 1e30 source cell destroys the global sums of caas and of the upper tree levels, which is a known
    // limit (mask fill values first). Rows have no global sum: cells out of its reach keep their value.
    int spoiled = 0, touched = 0;
    for( size_t t = 0; t < nt; ++t )
        if( std::fabs( ref.y[mRows][kFill][t] - ref.y[mRows][kCylinders][t] ) > 1e-12 ) ++spoiled;
    std::set< int > hit;
    for( size_t s = 0; s < source[kFill].size(); ++s )
        if( source[kFill][s] == 1e30 ) hit.insert( (int)s );
    for( size_t t = 0; t < nt; ++t )
        for( int s : ref.reach[t] )
            if( hit.count( s ) )
            {
                ++touched;
                break;
            }
    printf( "fill value: %d cells reach it, rows changes %d\n", touched, spoiled );
    CHECK( spoiled < 10 * touched, "%s: rows spread a fill value to %d cells", name.c_str(), spoiled );
}

#ifdef MOAB_HAVE_MPI
// Checks 1, 6 and 7.
void check_parallel( const Reference& ref,
                     const std::string& name,
                     const GlobalMesh& src,
                     const GlobalMesh& tgt,
                     int order,
                     Partition how,
                     const std::vector< std::vector< double > >& field )
{
    Remap r( src, tgt, order, how, MPI_COMM_WORLD );
    std::vector< double > y;
    for( int m = 0; m < kNumMethods; ++m )
        for( int f = 0; f < kNumFields; ++f )
        {
            // the existing two-map CAAS puts the NaN into its global sums, and what comes out depends on
            // the partition; only the methods that leave such cells out are held to equal bits here
            if( m == mCaas2 && f == kNaN ) continue;
            REQUIRE( r.apply( field[f], kMethods[m], y ) );
            int differ = 0;
            for( size_t i = 0; i < y.size(); ++i )
            {
                const double a = y[i], b = ref.y[m][f][r.tgtGid[i] - 1];
                differ += !( same_bits( a, b ) || ( std::isnan( a ) && std::isnan( b ) ) );
            }
            CHECK( differ == 0, "%s, %s: %s %s: %d of %d values differ from one rank", name.c_str(),
                   kPartitionName[how], kMethods[m].name, kFieldName[f], differ, (int)y.size() );
        }
    if( how == OneEmpty ) return;  // the old modes read the first cell of a rank without checking there is one
    for( int m = 0; m < 2; ++m )
        for( int f = 0; f < kNumSmooth; ++f )
        {
            REQUIRE( r.apply( field[f], kOld[m], y ) );
            double worst = 0;
            for( size_t i = 0; i < y.size(); ++i )
                worst = std::max( worst, std::fabs( y[i] - ref.old[m][f][r.tgtGid[i] - 1] ) );
            CHECK( worst < 1e-12, "%s, %s: old mode %s %s is off by %.2e", name.c_str(), kPartitionName[how],
                   kOld[m].name, kFieldName[f], worst );
        }
}
#endif

void check_refusals( const GlobalMesh& src, const GlobalMesh& tgt, const std::vector< double >& field )
{
#ifdef MOAB_HAVE_MPI
    Remap r( src, tgt, 2, Blocks, MPI_COMM_WORLD );
#else
    Remap r( src, tgt, 2, Blocks );
#endif
    if( !g_rank ) printf( "\n(two error messages about limiters are expected here)\n" ), fflush( stdout );
    std::vector< double > y;
    const Method rowsWithTwoMaps = { "rows2", TempestOnlineMap::LIMITER_ROWS, true };
    CHECK( MB_SUCCESS != r.apply( field, rowsWithTwoMaps, y ), "rows accepted a pair of maps" );
    CHECK( MB_SUCCESS != r.applyTransposed( TempestOnlineMap::LIMITER_TREE ), "tree accepted a transposed map" );
}

// The reference is needed in every bit on every rank; one rank computes it.
void share( Reference& ref, size_t nt )
{
#ifdef MOAB_HAVE_MPI
    for( int m = 0; m < kNumMethods + 2; ++m )
    {
        std::vector< std::vector< double > >& y = m < kNumMethods ? ref.y[m] : ref.old[m - kNumMethods];
        y.resize( m < kNumMethods ? kNumFields : kNumSmooth, std::vector< double >( nt ) );
        for( size_t f = 0; f < y.size(); ++f )
            MPI_Bcast( y[f].data(), (int)nt, MPI_DOUBLE, 0, MPI_COMM_WORLD );
    }
#else
    (void)ref;
    (void)nt;
#endif
}

}  // namespace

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
    {
        const GlobalMesh cs = generate( false, 15 ), hex = generate( true, 12 );
        const std::vector< std::vector< double > > onCs = cell_means( cs ), onHex = cell_means( hex );
        struct
        {
            const GlobalMesh *src, *tgt;
            const std::vector< std::vector< double > >*fs, *ft;
            int order;
        } const maps[] = { { &cs, &hex, &onCs, &onHex, 3 }, { &hex, &cs, &onHex, &onCs, 2 } };
        for( const auto& m : maps )
        {
            const std::string name = m.src->name + " to " + m.tgt->name + ", order " + std::to_string( m.order );
            Reference ref;
            if( !g_rank )
            {
                ref = serial( *m.src, *m.tgt, m.order, *m.fs );
                check_quality( ref, name, *m.fs, *m.ft );
                fflush( stdout );
            }
            share( ref, m.tgt->cell.size() );
#ifdef MOAB_HAVE_MPI
            if( g_size > 1 )
                for( Partition how : { Blocks, Uneven, Scattered, OneEmpty } )
                    check_parallel( ref, name, *m.src, *m.tgt, m.order, how, *m.fs );
#endif
        }
        check_refusals( cs, hex, onCs[kCylinders] );
    }
    int failures = g_fail;
#ifdef MOAB_HAVE_MPI
    MPI_Allreduce( &g_fail, &failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
#endif
    if( !g_rank ) printf( "%s: %d failed checks on %d ranks\n", failures ? "FAIL" : "PASS", failures, g_size );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return failures ? 1 : 0;
}
