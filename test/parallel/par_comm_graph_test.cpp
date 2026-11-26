/**
 * ParCommGraph: where the primary entities of a migrated mesh go.
 *
 * - The trivial partition gives every receiver task the same share as before, but a task that is both a
 *   sender and a receiver keeps its own entities first; without common tasks it is the contiguous block
 *   distribution of all the entities, as it always was.
 * - The receiver of each part of a Zoltan partition is chosen with an exact maximum weight assignment;
 *   checked against brute force, and against the case where taking the heaviest pair first is wrong.
 *
 * The partition computations are local, so every rank checks all cases; run on 4 tasks.
 */

#include "moab/ParCommGraph.hpp"
#include "moab_mpi.h"
#include "TestUtil.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <random>
#include <vector>

using namespace moab;

void test_trivial_shared_tasks();
void test_trivial_disjoint_tasks();
void test_trivial_partial_overlap();
void test_assignment_vs_brute_force();
void test_assignment_heaviest_pair_first_is_wrong();
void test_assignment_prefers_identity();

int main( int argc, char* argv[] )
{
    MPI_Init( &argc, &argv );
    int result = 0;
    result += RUN_TEST( test_trivial_shared_tasks );
    result += RUN_TEST( test_trivial_disjoint_tasks );
    result += RUN_TEST( test_trivial_partial_overlap );
    result += RUN_TEST( test_assignment_vs_brute_force );
    result += RUN_TEST( test_assignment_heaviest_pair_first_is_wrong );
    result += RUN_TEST( test_assignment_prefers_identity );
    MPI_Finalize();
    return result;
}

// group of the tasks [first, last] of MPI_COMM_WORLD
static MPI_Group world_range( int first, int last )
{
    MPI_Group world, group;
    MPI_Comm_group( MPI_COMM_WORLD, &world );
    int range[1][3] = { { first, last, 1 } };
    MPI_Group_range_incl( world, 1, range, &group );
    MPI_Group_free( &world );
    return group;
}

// the partition cases use up to 4 tasks of MPI_COMM_WORLD; with fewer (autotools runs every test on NP tasks)
// they are skipped
static bool enough_tasks()
{
    int nproc, rank;
    MPI_Comm_size( MPI_COMM_WORLD, &nproc );
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    if( nproc < 4 && 0 == rank ) std::cout << "  skipped: needs 4 tasks, have " << nproc << "\n";
    return nproc >= 4;
}

// trivial partition of `counts` (one per sender) from tasks [s0, s1] to tasks [r0, r1]; the receivers and
// sizes of each sender, by sender task
static void trivial( int s0,
                     int s1,
                     int r0,
                     int r1,
                     std::vector< int > counts,
                     std::map< int, std::pair< std::vector< int >, std::vector< int > > >& result )
{
    int nproc;
    MPI_Comm_size( MPI_COMM_WORLD, &nproc );
    CHECK( nproc >= std::max( s1, r1 ) + 1 );
    MPI_Group senders = world_range( s0, s1 ), receivers = world_range( r0, r1 );
    ParCommGraph graph( MPI_COMM_WORLD, senders, receivers, 1, 2 );
    CHECK_ERR( graph.compute_trivial_partition( counts ) );
    result.clear();
    for( int s = s0; s <= s1; s++ )
        graph.get_sender_distribution( s, result[s].first, result[s].second );
    MPI_Group_free( &senders );
    MPI_Group_free( &receivers );
}

static void check_distribution( std::map< int, std::pair< std::vector< int >, std::vector< int > > >& result,
                                int sender,
                                const std::vector< int >& receivers,
                                const std::vector< int >& sizes )
{
    CHECK( result[sender].first == receivers );
    CHECK( result[sender].second == sizes );
}

void test_trivial_shared_tasks()
{
    if( !enough_tasks() ) return;
    // same 4 tasks send and receive; 20 entities, 5 per receiver. Each task keeps what its share allows:
    // task 0 keeps 5 of 10, task 1 its 3, task 2 5 of 7; the leftovers (5 from task 0, 2 from task 2) fill
    // tasks 1 and 3 in order
    std::map< int, std::pair< std::vector< int >, std::vector< int > > > r;
    trivial( 0, 3, 0, 3, std::vector< int >{ 10, 3, 7, 0 }, r );
    check_distribution( r, 0, { 0, 1, 3 }, { 5, 2, 3 } );
    check_distribution( r, 1, { 1 }, { 3 } );
    check_distribution( r, 2, { 2, 3 }, { 5, 2 } );
    check_distribution( r, 3, {}, {} );
    // balanced input: nothing moves
    trivial( 0, 3, 0, 3, std::vector< int >{ 4, 4, 4, 4 }, r );
    for( int t = 0; t < 4; t++ )
        check_distribution( r, t, { t }, { 4 } );
}

void test_trivial_disjoint_tasks()
{
    if( !enough_tasks() ) return;
    // tasks 0,1 send to tasks 2,3: contiguous blocks of the 13 entities, 7 then 6, as before
    std::map< int, std::pair< std::vector< int >, std::vector< int > > > r;
    trivial( 0, 1, 2, 3, std::vector< int >{ 10, 3 }, r );
    check_distribution( r, 0, { 2, 3 }, { 7, 3 } );
    check_distribution( r, 1, { 3 }, { 3 } );
}

void test_trivial_partial_overlap()
{
    if( !enough_tasks() ) return;
    // tasks 0..2 send to tasks 1..3, 6 entities each: tasks 1 and 2 keep theirs, task 0 sends to task 3
    // (the block distribution would move every entity: 0->1, 1->2, 2->3)
    std::map< int, std::pair< std::vector< int >, std::vector< int > > > r;
    trivial( 0, 2, 1, 3, std::vector< int >{ 6, 6, 6 }, r );
    check_distribution( r, 0, { 3 }, { 6 } );
    check_distribution( r, 1, { 1 }, { 6 } );
    check_distribution( r, 2, { 2 }, { 6 } );
}

static long long score( const std::vector< std::map< int, long long > >& w, const std::vector< int >& rowToCol )
{
    long long s = 0;
    for( size_t i = 0; i < w.size(); i++ )
    {
        std::map< int, long long >::const_iterator it = w[i].find( rowToCol[i] );
        if( it != w[i].end() ) s += it->second;
    }
    return s;
}

static void check_permutation( const std::vector< int >& rowToCol )
{
    std::vector< int > sorted( rowToCol );
    std::sort( sorted.begin(), sorted.end() );
    for( size_t i = 0; i < sorted.size(); i++ )
        CHECK_EQUAL( (int)i, sorted[i] );
}

void test_assignment_vs_brute_force()
{
    std::mt19937 gen( 12345 );
    for( int trial = 0; trial < 3000; trial++ )
    {
        const int n = 1 + (int)( gen() % 7 );
        std::vector< std::map< int, long long > > w( n );
        const unsigned density = 1 + gen() % 4;  // about density/4 of the pairs are candidates
        for( int i = 0; i < n; i++ )
            for( int j = 0; j < n; j++ )
                if( gen() % 4 < density )
                {
                    const long long v = (long long)( gen() % ( trial % 3 == 0 ? 3 : 100 ) );  // ties, often
                    if( v > 0 ) w[i][j] = v;
                }
        std::vector< int > rowToCol;
        ParCommGraph::max_weight_assignment( w, rowToCol );
        CHECK_EQUAL( (size_t)n, rowToCol.size() );
        check_permutation( rowToCol );
        std::vector< int > perm( n );
        for( int i = 0; i < n; i++ )
            perm[i] = i;
        long long best = -1;
        do
            best = std::max( best, score( w, perm ) );
        while( std::next_permutation( perm.begin(), perm.end() ) );
        CHECK_EQUAL( best, score( w, rowToCol ) );
    }
}

void test_assignment_heaviest_pair_first_is_wrong()
{
    // from a 4 task migration: taking the heaviest pair first (part 1 -> 3, 90) keeps 278 cells, the
    // identity keeps 364, the most possible
    const long long W[4][4] = { { 94, 88, 0, 0 }, { 2, 89, 0, 90 }, { 84, 3, 92, 3 }, { 1, 2, 89, 89 } };
    std::vector< std::map< int, long long > > w( 4 );
    for( int i = 0; i < 4; i++ )
        for( int j = 0; j < 4; j++ )
            if( W[i][j] > 0 ) w[i][j] = W[i][j];
    std::vector< int > rowToCol;
    ParCommGraph::max_weight_assignment( w, rowToCol );
    CHECK_EQUAL( 364LL, score( w, rowToCol ) );
}

void test_assignment_prefers_identity()
{
    // no candidates: the identity (the free columns, in increasing order)
    std::vector< std::map< int, long long > > w( 5 );
    std::vector< int > rowToCol;
    ParCommGraph::max_weight_assignment( w, rowToCol );
    for( int i = 0; i < 5; i++ )
        CHECK_EQUAL( i, rowToCol[i] );
    // one candidate pair: it is taken, the others fill the free columns in order
    w[3][0] = 7;
    ParCommGraph::max_weight_assignment( w, rowToCol );
    CHECK_EQUAL( 0, rowToCol[3] );
    CHECK_EQUAL( 1, rowToCol[0] );
    CHECK_EQUAL( 2, rowToCol[1] );
    CHECK_EQUAL( 3, rowToCol[2] );
    CHECK_EQUAL( 4, rowToCol[4] );
}
