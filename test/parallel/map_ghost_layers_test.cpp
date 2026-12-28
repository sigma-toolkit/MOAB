/*
 * map_ghost_layers_test.cpp
 *
 * Bilinear maps, inverse distance maps and maps of order 2 or more read the neighbors of the source cells.
 * With enough source ghost layers each rank has to compute the weights of the map on 1 rank, in every bit.
 * With fewer layers every rank has to return an error, for both kinds of covering boxes.
 */
#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#include "moab_mpi.h"
#include "TestUtil.hpp"
#include "covering_test_meshes.hpp"

#include <iostream>
#include <set>
#include <sstream>
#include <string>

static int ranks = 1;

typedef std::map< std::pair< int, int >, double > Weights;  // by target and source cell

struct Method
{
    const char* name;  // of the finite volume method, or empty for a reconstruction
    int order;
    int layers;  // that it needs
};
static const Method methods[] = { { "", 2, 1 },      { "", 3, 2 },         { "", 4, 3 },
                                  { "bilin", 1, 1 }, { "intbilin", 1, 1 }, { "delaunay", 1, 1 },
                                  { "invdist", 1, 2 } };

static ErrorCode compute( MPI_Comm comm,
                          const TestMesh& source,
                          const TestMesh& target,
                          Partition partition,
                          const Method& method,
                          bool gnomonic,
                          int layers,
                          Weights& weights )
{
    Core mb;
    ParallelComm pc( &mb, comm );
    TempestRemapper remapper( &mb, &pc );
    remapper.constructEdgeMap = true;
    MB_CHK_ERR( remapper.initialize( false ) );
    MB_CHK_ERR( create( mb, pc, source, partition, remapper.GetMeshSet( Remapper::SourceMesh ) ) );
    MB_CHK_ERR( create( mb, pc, target, partition, remapper.GetMeshSet( Remapper::TargetMesh ) ) );
    MB_CHK_ERR( mb.create_meshset( MESHSET_SET, remapper.GetMeshSet( Remapper::OverlapMesh ) ) );
    MB_CHK_ERR( remapper.ConvertMeshToTempest( Remapper::SourceMesh ) );
    MB_CHK_ERR( remapper.ConvertMeshToTempest( Remapper::TargetMesh ) );
    MB_CHK_ERR( remapper.ConstructCoveringSet( 1.e-12, 1., 1., 1.e-10, false, gnomonic, layers ) );
    MB_CHK_ERR( remapper.ComputeOverlapMesh( true, false ) );

    TempestOnlineMap map( &remapper );
    GenerateOfflineMapAlgorithmOptions options;
    options.nPin      = method.order;
    options.nPout     = 1;
    options.fNoCheck  = true;
    options.strMethod = method.name;
    MB_CHK_ERR( map.GenerateRemappingWeights( "fv", "fv", options, "GLOBAL_ID", "GLOBAL_ID" ) );

    TempestOnlineMap::WeightMatrix& matrix = map.GetWeightMatrix();
    for( int row = 0; row < matrix.outerSize(); row++ )
        for( TempestOnlineMap::WeightMatrix::InnerIterator it( matrix, row ); it; ++it )
            if( it.value() != 0. )
                weights[std::make_pair( map.GetRowGlobalDoF( row ), map.GetColGlobalDoF( (int)it.col() ) )] = it.value();
    return MB_SUCCESS;
}

enum Outcome
{
    SAME,
    DIFFERENT,
    STOPPED,  // with an error on every rank
    MIXED     // an error on some of the ranks
};

static Outcome run( const TestMesh& source,
                    const TestMesh& target,
                    Partition partition,
                    const Method& method,
                    bool gnomonic,
                    int layers,
                    const Weights& serial )
{
    // The library announces each step, and prints the errors that this test asks for.
    std::stringstream quiet;
    std::streambuf* out = std::cout.rdbuf( quiet.rdbuf() );
    Weights weights;
    const ErrorCode rval = compute( MPI_COMM_WORLD, source, target, partition, method, gnomonic, layers, weights );
    std::cout.rdbuf( out );

    // Each weight is on 1 rank, so the numbers of weights show whether one is missing.
    long local[4] = { rval != MB_SUCCESS, rval == MB_SUCCESS, 0, (long)weights.size() }, global[4];
    for( const Weights::value_type& w : weights )
    {
        const Weights::const_iterator other = serial.find( w.first );
        if( other == serial.end() || other->second != w.second ) local[2]++;
    }
    MPI_Allreduce( local, global, 4, MPI_LONG, MPI_SUM, MPI_COMM_WORLD );
    if( global[0] && global[1] ) return MIXED;
    if( global[0] ) return STOPPED;
    return global[2] || global[3] != (long)serial.size() ? DIFFERENT : SAME;
}

static Weights on_one_rank( const TestMesh& source, const TestMesh& target, const Method& method )
{
    std::stringstream quiet;
    std::streambuf* out = std::cout.rdbuf( quiet.rdbuf() );
    Weights weights;
    const ErrorCode rval = compute( MPI_COMM_SELF, source, target, BLOCKS, method, false, 0, weights );
    std::cout.rdbuf( out );
    CHECK_ERR( rval );
    CHECK( !weights.empty() );
    return weights;
}

void test_layers_that_each_method_needs()
{
    const TestMesh source = cubed_sphere( 10, 0.3 ), target = cubed_sphere( 7, 0. );
    for( const Method& method : methods )
    {
        const Weights serial = on_one_rank( source, target, method );
        for( int p = 0; p < PARTITIONS; p++ )
        {
            for( int gnomonic = 0; gnomonic < 2; gnomonic++ )
                CHECK_EQUAL( ranks > 1 ? STOPPED : SAME,  // nothing is missing on 1 rank
                             run( source, target, (Partition)p, method, gnomonic, method.layers - 1, serial ) );
            CHECK_EQUAL( SAME, run( source, target, (Partition)p, method, true, method.layers, serial ) );
        }
    }
}

// Order 1 needs no layers, and a rank with every source cell has nothing missing.
void test_maps_without_layers()
{
    const TestMesh source = cubed_sphere( 10, 0.3 ), target = cubed_sphere( 7, 0. );
    const Method constant = { "", 1, 0 };
    const Weights serial  = on_one_rank( source, target, constant );
    for( int gnomonic = 0; gnomonic < 2; gnomonic++ )
        CHECK_EQUAL( SAME, run( source, target, SCATTERED, constant, gnomonic, 0, serial ) );
    for( const Method& method : methods )
        CHECK_EQUAL( SAME, run( source, target, BLOCKS, method, false, Intx2MeshOnSphere::FULL_COVERAGE,
                                on_one_rank( source, target, method ) ) );
}

// Near a coast it takes more rings of cells to fit a reconstruction, here on a strip that is one cell wide. With
// too few layers for it every rank stops, and with more the map is the one on 1 rank.
void test_coasts()
{
    TestMesh source = cubed_sphere( 14, 0.3 ), target = cubed_sphere( 12, 0. );
    std::vector< std::vector< int > > cells( source.cells.begin() + 14 * 14, source.cells.end() );
    cells.insert( cells.end(), source.cells.begin() + 7 * 14, source.cells.begin() + 8 * 14 );
    source.cells.swap( cells );
    make_hole( target, -center( source, source.cells.size() - 7 ), 1.98 );  // target cells around the middle of the strip
    int outcomes[2] = { 0, 0 };
    for( int m = 0; m < 3; m++ )
    {
        const Weights serial = on_one_rank( source, target, methods[m] );
        for( int p = 0; p < PARTITIONS; p++ )
            for( int layers = methods[m].layers; layers < 8; layers += 2 )
            {
                const Outcome outcome = run( source, target, (Partition)p, methods[m], false, layers, serial );
                CHECK( SAME == outcome || STOPPED == outcome );
                outcomes[outcome == STOPPED]++;
            }
    }
    CHECK( outcomes[0] > 0 );
    CHECK_EQUAL( ranks > 1, outcomes[1] > 0 );
}

// A part of the source mesh with fewer cells than the reconstruction needs is an error, also on 1 rank.
void test_small_part_of_the_source()
{
    TestMesh source = cubed_sphere( 10, 0.3 ), target = cubed_sphere( 7, 0. );
    const CartVect x = center( source, 44 );
    TestMesh lake    = source;
    make_hole( lake, -x, 1.99 );
    make_hole( source, x, 0.5 );
    source.cells.insert( source.cells.end(), lake.cells.begin(), lake.cells.end() );
    CHECK( lake.cells.size() > 0 && lake.cells.size() < 9 );
    Weights weights;
    CHECK( MB_SUCCESS != compute( MPI_COMM_SELF, source, target, BLOCKS, methods[1], false, 0, weights ) );
    CHECK_EQUAL( STOPPED, run( source, target, BLOCKS, methods[1], false, 2, weights ) );
}

// Cells whose fit is badly conditioned drop to order 1, or are fitted again on a wider patch if asked: here near a hole
// in a cubed sphere, and in a mesh of hexagons. The other weights stay as they are. The partition does not matter
// either, but the wider patch can need more layers. On 5 ranks 3 layers are too few for it with the hexagons.
void test_repair()
{
    const Method plain = { "", 4, 3 }, repair = { "repair", 4, 3 };
    TestMesh sources[] = { cubed_sphere( 14, 0.3 ), hexagons( 16, 0.03 ) };
    make_hole( sources[0], center( sources[0], 100 ), 0.4 );
    const TestMesh targets[] = { cubed_sphere( 12, 0. ), cubed_sphere( 40, 0.3 ) };
    for( int m = 0; m < 2; m++ )
    {
        const TestMesh &source = sources[m], &target = targets[m];
        const Weights before = on_one_rank( source, target, plain ), after = on_one_rank( source, target, repair );

        // Each target cell keeps the sum of its weights, which is the part of it that the source covers
        std::map< int, double > sums;
        std::set< int > changed;
        for( const Weights::value_type& w : before )
        {
            sums[w.first.first] -= w.second;
            const Weights::const_iterator other = after.find( w.first );
            if( other == after.end() || other->second != w.second ) changed.insert( w.first.first );
        }
        for( const Weights::value_type& w : after )
            sums[w.first.first] += w.second;
        for( const std::map< int, double >::value_type& sum : sums )
            CHECK_REAL_EQUAL( 0., sum.second, 1.e-10 );
        CHECK( !changed.empty() );
        CHECK( changed.size() < sums.size() );

        int same = 0;
        for( int p = 0; p < PARTITIONS; p++ )
            for( int layers = 2; layers < 7; layers++ )
            {
                const Outcome outcome = run( source, target, (Partition)p, repair, false, layers, after );
                CHECK( SAME == outcome || ( ranks > 1 && STOPPED == outcome ) );
                same += ( SAME == outcome );
            }
        CHECK( same > 0 );
    }

    // It has no meaning for a map of order 1, or together with another method.
    const TestMesh source = cubed_sphere( 10, 0.3 ), target = cubed_sphere( 7, 0. );
    const Method wrong[] = { { "repair", 1, 0 }, { "invdist;repair", 1, 2 } };
    for( const Method& method : wrong )
        CHECK_EQUAL( STOPPED, run( source, target, BLOCKS, method, false, 5, Weights() ) );
}

int main( int argc, char** argv )
{
    MPI_Init( &argc, &argv );
    MPI_Comm_size( MPI_COMM_WORLD, &ranks );

    int fail = 0;
    fail += RUN_TEST( test_layers_that_each_method_needs );
    fail += RUN_TEST( test_maps_without_layers );
    fail += RUN_TEST( test_coasts );
    fail += RUN_TEST( test_small_part_of_the_source );
    fail += RUN_TEST( test_repair );

    MPI_Finalize();
    return fail;
}
