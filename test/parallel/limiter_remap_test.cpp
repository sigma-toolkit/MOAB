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
 *     caas    CAAS_LOCAL      clip-and-assured-sum, one global correction
 *     tree    QLT_TREE        quasi-local tree-based limiter (QLT) on a fixed tree
 *     rows    ROW_PROJECTION  row projection, mass moves inside one source cell only
 *     global  CAAS_GLOBAL     as caas, with one pair of bounds for the whole field
 *     caas2   CAAS_LOCAL      with a low-order companion map (ApplyWeightsWithDualMap)
 *     tree2   QLT_TREE        with a low-order companion map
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
 *     6. Types.     Unsupported uses and unknown numbers return an error instead of a wrong field. The
 *                   numbers keep their meaning. With two maps both CAAS types give the same bits.
 *     7. Ghosts.    At order 1 every type gives equal bits without ghost cells. Above that, tree and rows
 *                   take their bounds from neighbours too and are refused without a ghost layer.
 *     8. Coverage.  With a source mesh that leaves part of the target uncovered: equal bits, mass and bounds
 *                   hold, and cells that nothing covers stay zero.
 *
 * Run it on 1, 2, 4 and 5 ranks. Without MPI the checks of 1 are skipped.
 */
#include "moab/Core.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"
#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#include "limiter_remap_utils.hpp"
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
using namespace limiter_remap;

namespace
{

int g_rank = 0, g_size = 1, g_fail = 0;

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
    { "none", TempestOnlineMap::CAAS_NONE, false },   { "caas", TempestOnlineMap::CAAS_LOCAL, false },
    { "tree", TempestOnlineMap::QLT_TREE, false },    { "rows", TempestOnlineMap::ROW_PROJECTION, false },
    { "global", TempestOnlineMap::CAAS_GLOBAL, false }, { "caas2", TempestOnlineMap::CAAS_LOCAL, true },
    { "tree2", TempestOnlineMap::QLT_TREE, true } };
const int kNumMethods = 7;
enum
{
    mNone,
    mCaas,
    mTree,
    mRows,
    mGlobal,
    mCaas2,
    mTree2
};

class Remap
{
  public:
#ifdef MOAB_HAVE_MPI
    Remap( const GlobalMesh& src, const GlobalMesh& tgt, int order, Partition how, MPI_Comm comm, int ghosts = -1 )
        : pcomm( &mb, comm, &pcommIndex ), remapper( &mb, &pcomm )
    {
        MPI_Comm_rank( comm, &rank );
        MPI_Comm_size( comm, &np );
#else
    Remap( const GlobalMesh& src, const GlobalMesh& tgt, int order, Partition how, int ghosts = -1 ) : remapper( &mb )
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
        if( ghosts < 0 ) ghosts = order > 1 ? order + 1 : 0;
        REQUIRE( remapper.ConstructCoveringSet( 1e-12, 1.0, 1.0, 1e-7, false, false, ghosts ) );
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
    std::vector< double > area;                           // target cells
    std::vector< std::set< int > > feeds, reach;          // source cells overlapped, and with vertex neighbours
    std::vector< double > srcMass;                        // per field, over the overlap
};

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
    for( int m = 0; m < kNumMethods; ++m )
        for( int f = 0; f < kNumFields; ++f )
        {
            REQUIRE( r.apply( field[f], kMethods[m], y ) );
            std::vector< double > g( nt );
            for( size_t i = 0; i < y.size(); ++i )
                g[r.tgtGid[i] - 1] = y[i];
            ref.y[m].push_back( g );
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
        std::vector< double > lo0( nt, 1e300 ), hi0( nt, -1e300 );  // CAAS_LOCAL: the overlapped source cells only
        for( size_t t = 0; t < nt; ++t )
            for( int s : ref.feeds[t] )
            {
                lo0[t] = std::min( lo0[t], source[f][s] );
                hi0[t] = std::max( hi0[t], source[f][s] );
            }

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
                out = std::max( out, m == mCaas ? std::max( y[t] - hi0[t], lo0[t] - y[t] ) / range
                                                : std::max( y[t] - hi[t], lo[t] - y[t] ) / range );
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
    for( int m = mCaas; m <= mGlobal; ++m )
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
// Check 1.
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
}
#endif

void check_refusals( const GlobalMesh& src, const GlobalMesh& tgt, const std::vector< double >& field )
{
#ifdef MOAB_HAVE_MPI
    Remap r( src, tgt, 2, Blocks, MPI_COMM_WORLD );
#else
    Remap r( src, tgt, 2, Blocks );
#endif
    if( !g_rank ) printf( "\n(five error messages about limiters are expected here)\n" ), fflush( stdout );
    std::vector< double > y;
    const Method rowsWithTwoMaps = { "rows2", TempestOnlineMap::ROW_PROJECTION, true };
    CHECK( MB_SUCCESS != r.apply( field, rowsWithTwoMaps, y ), "%s", "rows accepted a pair of maps" );
    CHECK( MB_SUCCESS != r.applyTransposed( TempestOnlineMap::QLT_TREE ), "%s", "tree accepted a transposed map" );

    // A map read from a file comes without overlap cells.
    {
#ifdef MOAB_HAVE_MPI
        Remap bare( src, tgt, 1, Blocks, MPI_COMM_WORLD );
#else
        Remap bare( src, tgt, 1, Blocks );
#endif
        bare.overlap()->Clear();
        CHECK( MB_SUCCESS != bare.apply( field, kMethods[mCaas], y ), "%s", "CAAS accepted one map without overlap" );
        REQUIRE( bare.apply( field, kMethods[mCaas2], y ) );  // two maps need no overlap mesh
    }

    // The numbers that mbtempest and iMOAB take. They are fixed, because callers pass them as integers.
    const TempestOnlineMap::CAASType types[] = {
        TempestOnlineMap::CAAS_NONE, TempestOnlineMap::CAAS_GLOBAL, TempestOnlineMap::CAAS_LOCAL,
        TempestOnlineMap::QLT_TREE, TempestOnlineMap::ROW_PROJECTION };
    for( int number = 0; number < 5; ++number )
    {
        TempestOnlineMap::CAASType type = TempestOnlineMap::CAAS_NONE;
        CHECK( MB_SUCCESS == TempestOnlineMap::GetLimiterType( number, type ) && type == types[number],
               "number %d gives type %d", number, (int)type );
    }
    for( int number : { -1, 5 } )
    {
        TempestOnlineMap::CAASType type = TempestOnlineMap::CAAS_LOCAL;
        CHECK( MB_SUCCESS != TempestOnlineMap::GetLimiterType( number, type ) && type == TempestOnlineMap::CAAS_LOCAL,
               "number %d was accepted", number );
    }

    // With two maps the maps set the bounds, so both CAAS types are the same filter.
    std::vector< double > y2;
    const Method global2 = { "global2", TempestOnlineMap::CAAS_GLOBAL, true };
    REQUIRE( r.apply( field, kMethods[mCaas2], y2 ) );
    REQUIRE( r.apply( field, global2, y ) );
    int differ = 0;
    for( size_t i = 0; i < y.size(); ++i )
        differ += !same_bits( y[i], y2[i] );
    CHECK( differ == 0, "two maps: CAAS_GLOBAL differs from CAAS_LOCAL in %d of %d values", differ, (int)y.size() );
}

// One remap on one rank, and the same on all of them with scattered cells and no more ghost layers than given.
struct Pair
{
#ifdef MOAB_HAVE_MPI
    Pair( const GlobalMesh& src, const GlobalMesh& tgt, int order, int ghosts )
        : one( src, tgt, order, Blocks, MPI_COMM_SELF ), all( src, tgt, order, Scattered, MPI_COMM_WORLD, ghosts )
#else
    Pair( const GlobalMesh& src, const GlobalMesh& tgt, int order, int ghosts )
        : one( src, tgt, order, Blocks ), all( src, tgt, order, Scattered, ghosts )
#endif
    {
    }
    // Returns the one-rank result in global id order.
    std::vector< double > compare( const std::vector< double >& field, int m, const char* what )
    {
        std::vector< double > y, g( one.tgtGid.size() );
        REQUIRE( one.apply( field, kMethods[m], y ) );
        for( size_t i = 0; i < y.size(); ++i )
            g[one.tgtGid[i] - 1] = y[i];
        REQUIRE( all.apply( field, kMethods[m], y ) );
        int differ = 0;
        for( size_t i = 0; i < y.size(); ++i )
        {
            const double b = g[all.tgtGid[i] - 1];
            differ += !( same_bits( y[i], b ) || ( std::isnan( y[i] ) && std::isnan( b ) ) );
        }
        CHECK( differ == 0, "%s, %s: %d of %d values differ from one rank", what, kMethods[m].name, differ,
               (int)y.size() );
        return g;
    }
    Remap one, all;
};

// Check 7.
void check_ghosts( const GlobalMesh& src, const GlobalMesh& tgt, const std::vector< std::vector< double > >& field )
{
    Pair first( src, tgt, 1, 0 );
    for( int m = 0; m < kNumMethods; ++m )
        for( int f = 0; f < kNumFields; ++f )
            first.compare( field[f], m, "order 1, no ghosts" );
#ifdef MOAB_HAVE_MPI
    if( g_size == 1 ) return;
    Remap without( src, tgt, 2, Blocks, MPI_COMM_WORLD, 0 );
    if( !g_rank ) printf( "\n(two error messages about ghost cells are expected here)\n" ), fflush( stdout );
    std::vector< double > y;
    for( int m : { mTree, mRows } )
        CHECK( MB_SUCCESS != without.apply( field[kCylinders], kMethods[m], y ),
               "%s took bounds from neighbours without a ghost layer", kMethods[m].name );
#endif
}

// Check 8.
void check_partial_coverage( const GlobalMesh& whole, const GlobalMesh& tgt )
{
    GlobalMesh src = whole;
    src.cell.clear();
    for( const std::vector< int >& c : whole.cell )
    {
        double z = 0;
        for( int v : c )
            z += whole.node[v][2];
        if( z < 0.35 * (double)c.size() ) src.cell.push_back( c );
    }
    const std::vector< std::vector< double > > field = cell_means( src );
    for( int order : { 1, 2 } )
    {
        Pair p( src, tgt, order, order > 1 ? order + 1 : 0 );
        const size_t nt = tgt.cell.size();
        const Mesh* ov  = p.one.overlap();
        for( int f : { (int)kY32, (int)kMix } )
        {
            std::vector< double > covered( nt, 0.0 ), lo( nt, 1e300 ), hi( nt, -1e300 ), area( nt );
            long double want = 0;
            for( size_t i = 0; i < ov->faces.size(); ++i )
            {
                const int t    = p.one.tgtGid[ov->vecTargetFaceIx[i]] - 1;
                const double v = field[f][p.one.srcGid[ov->vecSourceFaceIx[i]] - 1];
                covered[t] += ov->vecFaceArea[i];
                lo[t] = std::min( lo[t], v );
                hi[t] = std::max( hi[t], v );
                want += (long double)v * ov->vecFaceArea[i];
            }
            double total = 0;
            for( size_t i = 0; i < nt; ++i )
                area[p.one.tgtGid[i] - 1] = p.one.target()->vecFaceArea[i];
            for( size_t t = 0; t < nt; ++t )
                total += area[t];
            for( int m = mNone; m <= mGlobal; ++m )
            {
                const std::vector< double > y = p.compare( field[f], m, "partial coverage" );
                long double mass              = 0;
                int out = 0, partial = 0, empty = 0;
                for( size_t t = 0; t < nt; ++t )
                {
                    mass += (long double)y[t] * area[t];
                    if( covered[t] == 0.0 )
                    {
                        ++empty;
                        out += y[t] != 0.0;
                        continue;
                    }
                    partial += covered[t] < 0.99 * area[t];
                    const double mean = y[t] * area[t] / covered[t];
                    // bounds of CAAS_LOCAL, and of tree and rows at order 1
                    if( m == mCaas || ( order == 1 && ( m == mTree || m == mRows ) ) )
                        out += mean < lo[t] - 1e-13 || mean > hi[t] + 1e-13;
                }
                CHECK( empty > 0 && partial > 0, "%d empty and %d partly covered cells, the test is empty", empty,
                       partial );
                CHECK( out == 0, "partial coverage, order %d, %s %s: %d cells out of bounds", order, kFieldName[f],
                       kMethods[m].name, out );
                CHECK( std::fabs( (double)( mass - want ) ) < 1e-13 * total,
                       "partial coverage, order %d, %s %s: mass off by %.2e", order, kFieldName[f], kMethods[m].name,
                       (double)( mass - want ) );
            }
        }
    }
}

// The reference is needed in every bit on every rank; one rank computes it.
void share( Reference& ref, size_t nt )
{
#ifdef MOAB_HAVE_MPI
    for( int m = 0; m < kNumMethods; ++m )
    {
        std::vector< std::vector< double > >& y = ref.y[m];
        y.resize( kNumFields, std::vector< double >( nt ) );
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
        check_ghosts( cs, hex, onCs );
        check_partial_coverage( cs, hex );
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
