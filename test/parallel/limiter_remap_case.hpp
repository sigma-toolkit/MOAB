/*
 * limiter_remap_case: one remap for limiter_remap_test, from meshes in memory to a limited field.
 *
 * Remap owns everything that one pair of meshes needs on one communicator: the two meshes, the coverage, the
 * overlap mesh, a high-order map and its low-order companion. The checks themselves are in the test.
 */
#ifndef LIMITER_REMAP_CASE_HPP
#define LIMITER_REMAP_CASE_HPP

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
#include <cstdio>
#include <map>
#include <memory>
#include <vector>

namespace limiter_remap
{

using namespace moab;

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
    TempestOnlineMap::CAASType type;
    bool dual;  // apply with the low-order companion map
};
const Method kMethods[] = {  // in the order of the enum below
    { TempestOnlineMap::CAAS_NONE, false },   { TempestOnlineMap::CAAS_LOCAL, false },
    { TempestOnlineMap::QLT_TREE, false },    { TempestOnlineMap::ROW_PROJECTION, false },
    { TempestOnlineMap::CAAS_GLOBAL, false }, { TempestOnlineMap::CAAS_LOCAL, true },
    { TempestOnlineMap::QLT_TREE, true },     { TempestOnlineMap::CAAS_GLOBAL, true } };
const int kNumMethods = 8;
enum
{
    mNone,
    mCaas,
    mTree,
    mRows,
    mGlobal,
    mCaas2,
    mTree2,
    mGlobal2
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

    // Put the fractions (by global id - 1) on the norm8wt tag, as E3SM's driver does for a normalized map.
    void setNorm( const std::vector< double >& frac )
    {
        const std::vector< EntityHandle >& s = remapper.GetMeshEntitiesOrdered( Remapper::CoveringMesh );
        std::vector< double > w( s.size() );
        for( size_t i = 0; i < s.size(); ++i )
            w[i] = frac[srcGid[i] - 1];
        const double zero = 0.0;
        Tag norm;
        REQUIRE( mb.tag_get_handle( "norm8wt", 1, MB_TYPE_DOUBLE, norm, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
        if( !s.empty() ) REQUIRE( mb.tag_set_data( norm, s.data(), (int)s.size(), w.data() ) );
    }

    // On one rank: a map as rows of (source cell, weight) in ascending source id, both counted from 0.
    SparseRows rows( bool lowOrder )
    {
        TempestOnlineMap& map                 = lowOrder ? *low : *high;
        const TempestOnlineMap::WeightMatrix& A = map.GetWeightMatrix();
        const std::vector< int >&rowOf = map.GetRowDofMap(), &colOf = map.GetColDofMap();
        std::vector< int > source( A.cols(), -1 );
        for( size_t i = 0; i < srcGid.size(); ++i )
            if( colOf[i] >= 0 ) source[colOf[i]] = srcGid[i] - 1;
        SparseRows out( tgtGid.size() );
        for( size_t i = 0; i < tgtGid.size(); ++i )
        {
            for( TempestOnlineMap::WeightMatrix::InnerIterator it( A, rowOf[i] ); it; ++it )
                out[tgtGid[i] - 1].push_back( { source[it.col()], it.value() } );
            std::sort( out[tgtGid[i] - 1].begin(), out[tgtGid[i] - 1].end() );
        }
        return out;
    }

    std::vector< double > targetAreas()
    {
        const std::vector< EntityHandle >& t = remapper.GetMeshEntitiesOrdered( Remapper::TargetMesh );
        Tag aream;
        std::vector< double > a( t.size() ), g( t.size() );
        REQUIRE( mb.tag_get_handle( "aream", aream ) );
        REQUIRE( mb.tag_get_data( aream, t.data(), (int)t.size(), a.data() ) );
        for( size_t i = 0; i < t.size(); ++i )
            g[tgtGid[i] - 1] = a[i];
        return g;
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

}  // namespace limiter_remap

#endif  // LIMITER_REMAP_CASE_HPP
