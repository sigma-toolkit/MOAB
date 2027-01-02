/*
 * ReproLimiterTree.cpp -- the tree over the target cells and the limiter on it (QLT).
 * See ReproLimiter.hpp for the method and the reference.
 */

#include "ReproLimiterDetail.hpp"
#include "moab/ErrorHandler.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>

namespace moab
{

using limiter_detail::clampd;
using limiter_detail::kEps;
using limiter_detail::kTagDown;
using limiter_detail::kTagUp;

namespace
{
    // Hilbert index of a cell of the 2^26 x 2^26 grid on one face of the cube (Warren's d-from-xy loop).
    std::uint64_t hilbert( std::uint32_t x, std::uint32_t y )
    {
        constexpr int kBits = 26;
        std::uint64_t d     = 0;
        for( std::uint32_t s = 1u << ( kBits - 1 ); s; s >>= 1 )
        {
            const std::uint32_t rx = ( x & s ) ? 1 : 0, ry = ( y & s ) ? 1 : 0;
            d = 4 * d + ( ( 3 * rx ) ^ ry );
            x &= s - 1;
            y &= s - 1;
            if( !ry )
            {
                if( rx )
                {
                    x = s - 1 - x;
                    y = s - 1 - y;
                }
                std::swap( x, y );
            }
        }
        return d;
    }

    // Position of a direction along the curve: the face of the cube it points through, then the Hilbert index
    // on that face. Two cells in the same grid square (1e-8 rad) get equal keys and are told apart by global id.
    // The curves of the six faces are not joined end to end, which costs a little locality and nothing else.
    std::uint64_t curve_key( const double* p )
    {
        const double a[3] = { std::fabs( p[0] ), std::fabs( p[1] ), std::fabs( p[2] ) };
        int ax            = 0;
        if( a[1] > a[ax] ) ax = 1;
        if( a[2] > a[ax] ) ax = 2;
        if( !( a[ax] > 0.0 ) ) return 0;
        const double u = p[( ax + 1 ) % 3] / a[ax], v = p[( ax + 2 ) % 3] / a[ax];
        const double n        = double( 1u << 26 );
        const std::uint32_t i = (std::uint32_t)std::min( n - 1, std::max( 0.0, 0.5 * ( u + 1.0 ) * n ) );
        const std::uint32_t j = (std::uint32_t)std::min( n - 1, std::max( 0.0, 0.5 * ( v + 1.0 ) * n ) );
        return ( ( std::uint64_t )( 2 * ax + ( p[ax] < 0 ? 1 : 0 ) ) << 52 ) | hilbert( i, j );
    }
}  // namespace

ErrorCode ReproLimiter::SetupCells( const std::vector< int >& gids,
                                    const std::vector< double >& xyz,
                                    const std::vector< double >& areas )
{
    struct Item
    {
        std::uint64_t key;
        int gid, rank, idx;
        bool operator<( const Item& o ) const
        {
            return key != o.key ? key < o.key : gid < o.gid;
        }
    };
    /*
     * 1. Number all cells 0..N-1 along the curve (parallel sample sort).
     * 2. Derive from its own positions which tree nodes this rank sums: those whose first cell it owns.
     *    With compact partitions most children are local.
     * 3. Ask the rank that holds a position in the sorted order who owns it, to find remote parents
     *    and children, and build one message plan per level.
     * Only integers and coordinates are used here. Which rank sums a node has no effect on the result.
     */
    const size_t n = gids.size();
    m_hasCells = m_hasRows = false;
    const bool useXyz      = AnyRank( !xyz.empty() );
    if( AnyRank( areas.size() != n || ( useXyz && xyz.size() != 3 * n ) ) )
        MB_SET_ERR( MB_FAILURE, "ReproLimiter: cell arrays differ in length" );
    m_gid  = gids;
    m_area = areas;

    // --- global numbering along the curve: sample sort, ties by global id ---
    std::vector< Item > items( n );
    for( size_t i = 0; i < n; ++i )
        items[i] = Item{ useXyz ? curve_key( &xyz[3 * i] ) : 0, gids[i], m_rank, (int)i };
    std::sort( items.begin(), items.end() );
    std::vector< std::vector< Item > > out( m_size ), in;
    if( m_size > 1 )
    {
        const int kSamples = 32;
        std::vector< std::vector< Item > > sOut( m_size ), sIn;
        std::vector< Item > mine;
        for( int s = 0; s < kSamples && n; ++s )
            mine.push_back( items[( n * ( 2 * s + 1 ) ) / ( 2 * kSamples )] );
        for( int p = 0; p < m_size; ++p )
            sOut[p] = mine;
        AllToAll( sOut, sIn );
        std::vector< Item > all;
        for( int p = 0; p < m_size; ++p )
            all.insert( all.end(), sIn[p].begin(), sIn[p].end() );
        std::sort( all.begin(), all.end() );
        size_t at = 0;
        for( int p = 0; p < m_size; ++p )
        {
            size_t end = n;
            if( p + 1 < m_size && !all.empty() )
                end = std::lower_bound( items.begin(), items.end(), all[( all.size() * ( p + 1 ) ) / m_size] ) -
                      items.begin();
            end = std::max( end, at );
            out[p].assign( items.begin() + at, items.begin() + end );
            at = end;
        }
    }
    else
        out[0] = items;
    AllToAll( out, in );
    std::vector< Item > chunk;
    for( int p = 0; p < m_size; ++p )
        chunk.insert( chunk.end(), in[p].begin(), in[p].end() );
    std::sort( chunk.begin(), chunk.end() );

    std::vector< long long > start( m_size + 1, 0 );
    {
        std::vector< std::vector< long long > > cOut( m_size, std::vector< long long >( 1, (long long)chunk.size() ) ),
            cIn;
        AllToAll( cOut, cIn );
        for( int p = 0; p < m_size; ++p )
            start[p + 1] = start[p] + cIn[p][0];
    }
    const long long N = start[m_size];

    // duplicate global ids with equal keys are neighbours now; across chunks compare the ends
    bool dup = false;
    for( size_t i = 1; i < chunk.size(); ++i )
        dup = dup || ( chunk[i].key == chunk[i - 1].key && chunk[i].gid == chunk[i - 1].gid );
    if( AnyRank( dup ) ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: a target cell is owned by more than one rank" );

    // --- position of every owned cell ---
    std::vector< long long > pos( n );
    {
        std::vector< std::vector< std::pair< int, long long > > > pOut( m_size ), pIn;
        for( size_t i = 0; i < chunk.size(); ++i )
            pOut[chunk[i].rank].push_back( std::make_pair( chunk[i].idx, start[m_rank] + (long long)i ) );
        AllToAll( pOut, pIn );
        for( int p = 0; p < m_size; ++p )
            for( const auto& q : pIn[p] )
                pos[q.first] = q.second;
    }
    std::vector< int > order( n );
    std::iota( order.begin(), order.end(), 0 );
    std::sort( order.begin(), order.end(), [&]( int a, int b ) { return pos[a] < pos[b]; } );

    // --- nodes. Node k of level l spans positions from k 4^l and belongs to the rank owning the first one ---
    std::vector< long long > width;  // number of nodes per level
    for( long long w = N;; w = ( w + 3 ) / 4 )
    {
        width.push_back( w );
        if( w <= 1 ) break;
    }
    const int L = (int)width.size();
    m_levels.assign( L, Level() );
    std::vector< std::vector< long long > > ids( L );
    for( int l = 0; l < L; ++l )
        for( size_t i = 0; i < n; ++i )
            if( ( pos[order[i]] & ( ( 1ll << ( 2 * l ) ) - 1 ) ) == 0 ) ids[l].push_back( pos[order[i]] >> ( 2 * l ) );

    // owners of parents and children: ask the rank holding that position in the sorted order
    std::map< long long, int > ownerOf;
    {
        std::vector< long long > ask;
        for( int l = 0; l + 1 < L; ++l )
            for( long long k : ids[l] )
                if( k & 3 ) ask.push_back( ( k & ~3ll ) << ( 2 * l ) );
        for( int l = 1; l < L; ++l )
            for( long long k : ids[l] )
                for( int j = 1; j < 4; ++j )
                    if( 4 * k + j < width[l - 1] ) ask.push_back( ( 4 * k + j ) << ( 2 * ( l - 1 ) ) );
        if( N > 0 ) ask.push_back( 0 );
        std::sort( ask.begin(), ask.end() );
        ask.erase( std::unique( ask.begin(), ask.end() ), ask.end() );
        std::vector< std::vector< long long > > qOut( m_size ), qIn;
        for( long long q : ask )
            qOut[std::upper_bound( start.begin(), start.end(), q ) - start.begin() - 1].push_back( q );
        AllToAll( qOut, qIn );
        std::vector< std::vector< int > > aOut( m_size ), aIn;
        for( int p = 0; p < m_size; ++p )
            for( long long q : qIn[p] )
                aOut[p].push_back( chunk[q - start[m_rank]].rank );
        AllToAll( aOut, aIn );
        for( int p = 0; p < m_size; ++p )
            for( size_t i = 0; i < qOut[p].size(); ++i )
                ownerOf[qOut[p][i]] = aIn[p][i];
        m_rootOwner = N > 0 ? ownerOf[0] : 0;
    }

    m_nSlots   = 0;
    m_leafCell = order;
    for( int l = 0; l < L; ++l )
    {
        m_levels[l].begin = m_nSlots;
        m_levels[l].n     = (int)ids[l].size();
        m_nSlots += m_levels[l].n;
    }
    for( int l = 1; l < L; ++l )
    {
        Level& lev         = m_levels[l];
        const Level& below = m_levels[l - 1];
        std::vector< PlanItem > recv, send;
        lev.child.assign( 4 * (size_t)lev.n, -1 );
        for( int i = 0; i < lev.n; ++i )
            for( int j = 0; j < 4; ++j )
            {
                const long long k = 4 * ids[l][i] + j;
                if( k >= width[l - 1] ) break;
                const int owner = j ? ownerOf[k << ( 2 * ( l - 1 ) )] : m_rank;
                int slot        = -1;
                if( owner == m_rank )
                    slot = below.begin +
                           (int)( std::lower_bound( ids[l - 1].begin(), ids[l - 1].end(), k ) - ids[l - 1].begin() );
                else
                {
                    slot = m_nSlots++;
                    recv.push_back( PlanItem{ owner, k, slot } );
                }
                lev.child[4 * (size_t)i + j] = slot;
            }
        for( int i = 0; i < below.n; ++i )
        {
            const long long k = ids[l - 1][i];
            if( !( k & 3 ) ) continue;
            const int owner = ownerOf[( k & ~3ll ) << ( 2 * ( l - 1 ) )];
            if( owner != m_rank ) send.push_back( PlanItem{ owner, k, below.begin + i } );
        }
        Plan& plan = m_levels[l - 1].up;
        GroupByPeer( send, plan.sendRank, plan.sendPtr, plan.sendSlot );
        GroupByPeer( recv, plan.recvRank, plan.recvPtr, plan.recvSlot );
    }
    m_hasCells = true;
    return MB_SUCCESS;
}

ErrorCode ReproLimiter::ApplyTree( const std::vector< double >& loIn,
                                   const std::vector< double >& hiIn,
                                   const std::vector< double >& ref,
                                   std::vector< double >& y,
                                   Report* report,
                                   const std::vector< char >* frozen )
{
    const size_t n = m_gid.size();
    if( !m_hasCells ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: SetupCells was not called" );
    if( loIn.size() != n || hiIn.size() != n || ref.size() != n || y.size() != n || ( frozen && frozen->size() != n ) )
        MB_SET_ERR( MB_FAILURE, "ReproLimiter: field arrays do not match the cells" );
    static_assert( sizeof( Node ) == kNodeDoubles * sizeof( double ), "Node is sent as doubles" );

    // Up: each node sums its children, so the root knows the total mass and room. Down: each node splits
    // the mass it was assigned among its children, as close to what they had as the bounds allow. A node
    // whose children already hold the assigned mass inside their bounds leaves every bit below alone,
    // which is why a correction stays near the violation that caused it.
    Report rep;
    std::vector< Node > node( m_nSlots );
    std::vector< double > want( m_nSlots, 0.0 );  // mass assigned on the way down
    limiter_detail::ShareScratch scratch;
    const int L = (int)m_levels.size();

    // leaves
    for( size_t i = 0; i < n; ++i )
    {
        const int c     = m_leafCell[i];
        const double a  = m_area[c];
        const double lo = std::min( loIn[c], hiIn[c] ), hi = std::max( loIn[c], hiIn[c] );
        Node& q = node[i];
        if( !std::isfinite( y[c] ) || !std::isfinite( lo ) || !std::isfinite( hi ) || !std::isfinite( ref[c] ) ||
            !std::isfinite( a ) )
            q = Node{ 0, 0, 0, 0, 0, 0, 1 };
        else if( !( a > 0.0 ) || ( frozen && ( *frozen )[c] ) )
            q = Node{ 0, 0, 0, 0, 0, 0, 0 };
        else
            q = Node{ lo * a, y[c] * a,
                      hi * a, std::max( std::fabs( y[c] ), std::max( std::fabs( lo ), std::fabs( hi ) ) ) * a,
                      ref[c], a,
                      0 };
    }

    // leaves to root
    for( int l = 1; l < L; ++l )
    {
        Exchange( m_levels[l - 1].up, false, kNodeDoubles, reinterpret_cast< const double* >( node.data() ),
                  reinterpret_cast< double* >( node.data() ), kTagUp + l, rep );
        const Level& lev = m_levels[l];
        for( int i = 0; i < lev.n; ++i )
        {
            Node s{ 0, 0, 0, 0, 0, 0, 0 };
            for( int j = 0; j < 4; ++j )
            {
                const int k = lev.child[4 * (size_t)i + j];
                if( k < 0 ) break;
                const Node& q = node[k];
                s.lo += q.lo;
                s.m += q.m;
                s.hi += q.hi;
                s.mag += q.mag;
                s.ref += q.ref;
                s.area += q.area;
                s.bad += q.bad;
            }
            node[lev.begin + i] = s;
        }
    }

    // root
    if( L && m_levels[L - 1].n )
    {
        const int r      = m_levels[L - 1].begin;
        const Node& q    = node[r];
        const double tol = 8.0 * kEps * q.mag;
        double M         = q.ref;
        // a difference at roundoff is not a defect: do not touch every cell for it
        if( std::fabs( M - q.m ) <= tol ) M = q.m;
        if( M > q.hi && M - q.hi <= tol ) M = q.hi;
        if( M < q.lo && q.lo - M <= tol ) M = q.lo;
        want[r]           = M;
        rep.holdsMass     = true;
        rep.massTarget    = q.ref;
        rep.massBefore    = q.m;
        rep.massShortfall = M > q.hi ? M - q.hi : ( M < q.lo ? M - q.lo : 0.0 );
    }

    // root to leaves
    for( int l = L - 1; l > 0; --l )
    {
        const Level& lev = m_levels[l];
        for( int i = 0; i < lev.n; ++i )
        {
            double m[4], lo[4], hi[4], w[4], x[4];
            int nk = 0;
            for( ; nk < 4; ++nk )
            {
                const int k = lev.child[4 * (size_t)i + nk];
                if( k < 0 ) break;
                m[nk]  = node[k].m;
                lo[nk] = node[k].lo;
                hi[nk] = node[k].hi;
                w[nk]  = node[k].area;
            }
            limiter_detail::share_mass( nk, m, lo, hi, w, want[lev.begin + i], x, scratch );
            for( int j = 0; j < nk; ++j )
                want[lev.child[4 * (size_t)i + j]] = x[j];
        }
        Exchange( m_levels[l - 1].up, true, 1, want.data(), want.data(), kTagDown + l, rep );
    }

    // leaves back to cells
    for( size_t i = 0; i < n; ++i )
    {
        const int c   = m_leafCell[i];
        const Node& q = node[i];
        if( q.bad > 0 )
        {
            rep.skipped++;
            continue;
        }
        const double lo = std::min( loIn[c], hiIn[c] ), hi = std::max( loIn[c], hiIn[c] );
        if( !( m_area[c] > 0.0 ) || ( frozen && ( *frozen )[c] ) )
            y[c] = clampd( y[c], lo, hi );
        else if( want[i] != q.m )
        {
            double v         = want[i] / m_area[c];
            const double tol = 8.0 * kEps * std::max( std::fabs( lo ), std::fabs( hi ) );
            if( ( v > hi && v - hi <= tol ) || ( v < lo && lo - v <= tol ) ) v = clampd( v, lo, hi );
            y[c] = v;
        }
        else if( rep.massShortfall == 0.0 && want[i] >= q.lo && want[i] <= q.hi )
            y[c] = clampd( y[c], lo, hi );  // only the last bit can move: mass in bounds, value one ulp out
    }
    if( report ) *report = rep;
    return MB_SUCCESS;
}

}  // namespace moab
