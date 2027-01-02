/*
 * ReproLimiter.cpp -- see ReproLimiter.hpp for the method and the reference.
 *
 * Every number that can reach the result is produced by a scalar loop over children, pieces or row
 * entries in an order fixed by global ids. Nothing is summed in local index order across cells, and
 * no floating point value goes through an MPI reduction.
 */

#include "moab/Remapping/ReproLimiter.hpp"
#include "moab/Remapping/IntegerReprosum.hpp"
#include "moab/ErrorHandler.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

namespace moab
{

namespace
{
    // Tolerances below are small multiples of kEps times a magnitude. They only decide whether a difference is
    // roundoff, and they are compared with numbers that are themselves the same on every partition.
    constexpr double kInf = std::numeric_limits< double >::infinity();
    constexpr double kEps = std::numeric_limits< double >::epsilon();
    // Message tags. Up and down sweeps add the level to theirs, and a tree of 2^31 cells has 17 levels.
    constexpr int kTagUp = 7410, kTagDown = 7450, kTagHalo = 7490, kTagFlag = 7491;

    // Order of the comparisons matters only for NaN, which no caller passes.
    inline double clampd( double v, double lo, double hi )
    {
        return v < lo ? lo : ( v > hi ? hi : v );
    }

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

    /*
 * One equation, box constraints: find t so that the sum over k of x_k(t) = clamp( c_k + t w_k, l_k, h_k )
 * is M, and return the x_k. The sum is piecewise linear and nondecreasing in t. This is the minimizer of
 * sum (x_k - c_k)^2 / w_k subject to the same constraints. The caller guarantees sum l <= M <= sum h up
 * to roundoff. What roundoff remains goes to the first entry with room for it.
 */
    void solve_box_line( int n,
                         const double* c,
                         const double* w,
                         const double* l,
                         const double* h,
                         double M,
                         double* x,
                         std::vector< double >& t )
    {
        auto total = [&]( double s ) {
            double sum = 0.0;
            for( int k = 0; k < n; ++k )
                sum += clampd( c[k] + s * w[k], l[k], h[k] );
            return sum;
        };
        t.clear();
        for( int k = 0; k < n; ++k )
            if( w[k] > 0.0 )
            {
                if( std::isfinite( l[k] ) ) t.push_back( ( l[k] - c[k] ) / w[k] );
                if( std::isfinite( h[k] ) ) t.push_back( ( h[k] - c[k] ) / w[k] );
            }
        std::sort( t.begin(), t.end() );
        // first breakpoint whose sum reaches M; the solution lies in the segment that ends there
        size_t a = 0, b = t.size();
        while( a < b )
        {
            const size_t m = ( a + b ) / 2;
            if( total( t[m] ) < M )
                a = m + 1;
            else
                b = m;
        }
        double s = 0.0;
        if( t.empty() )
            s = 0.0;
        else
        {
            const double left  = a > 0 ? t[a - 1] : -kInf;
            const double right = a < t.size() ? t[a] : kInf;
            // entries that move inside this segment
            double fixed = 0.0, cc = 0.0, ww = 0.0;
            for( int k = 0; k < n; ++k )
            {
                const double tl = w[k] > 0.0 ? ( l[k] - c[k] ) / w[k] : kInf;
                const double th = w[k] > 0.0 ? ( h[k] - c[k] ) / w[k] : -kInf;
                if( w[k] > 0.0 && tl <= left && th >= right )
                {
                    cc += c[k];
                    ww += w[k];
                }
                else
                    fixed += clampd( c[k] + ( a > 0 ? left : right ) * w[k], l[k], h[k] );
            }
            s = ww > 0.0 ? ( ( M - fixed ) - cc ) / ww : ( a < t.size() ? right : left );
            s = clampd( s, left, right );
        }
        double sum = 0.0;
        for( int k = 0; k < n; ++k )
        {
            x[k] = clampd( c[k] + s * w[k], l[k], h[k] );
            sum += x[k];
        }
        double r = M - sum;
        for( int k = 0; k < n && r != 0.0; ++k )
        {
            const double v = clampd( x[k] + r, l[k], h[k] );
            r -= v - x[k];
            x[k] = v;
        }
    }

    /*
 * Spread mass M over n members with masses m, bounds [lo, hi] (as masses) and areas w.
 * Feasible: closest to m in the area weighted norm. Infeasible: conservation wins and the bounds move.
 * Too much mass: members are filled to hi, then the lowest mean upper bounds rise to a common level.
 * Too little: the mirror image.
 */
    void share_mass( int n,
                     const double* m,
                     const double* lo,
                     const double* hi,
                     const double* w,
                     double M,
                     double* x,
                     std::vector< double >& scratch,
                     std::vector< double >& zero,
                     std::vector< double >& inf )
    {
        double sum = 0.0, L = 0.0, H = 0.0, W = 0.0;
        bool ok = true;
        for( int k = 0; k < n; ++k )
        {
            sum += m[k];
            L += lo[k];
            H += hi[k];
            W += w[k];
            ok = ok && m[k] >= lo[k] && m[k] <= hi[k];
        }
        if( ok && sum == M )
        {
            std::copy( m, m + n, x );  // nothing to do: leave every bit alone
            return;
        }
        if( ( M > H || M < L ) && W > 0.0 )
        {
            zero.assign( n, 0.0 );
            inf.assign( n, M > H ? kInf : -kInf );
            for( int k = 0; k < n; ++k )
                if( !( w[k] > 0.0 ) ) inf[k] = M > H ? hi[k] : lo[k];
            if( M > H )
                solve_box_line( n, zero.data(), w, hi, inf.data(), M, x, scratch );
            else
                solve_box_line( n, zero.data(), w, inf.data(), lo, M, x, scratch );
            return;
        }
        solve_box_line( n, m, w, lo, hi, M, x, scratch );
    }
}  // namespace

// ------------------------------------------------------------------------------------------------
// Communication helpers
// ------------------------------------------------------------------------------------------------

#ifdef MOAB_HAVE_MPI
ReproLimiter::ReproLimiter( MPI_Comm comm ) : m_comm( comm )
{
    MPI_Comm_rank( m_comm, &m_rank );
    MPI_Comm_size( m_comm, &m_size );
}
#else
ReproLimiter::ReproLimiter( int comm ) : m_comm( comm ) {}
#endif

bool ReproLimiter::AnyRank( bool flag ) const
{
    int f = flag ? 1 : 0;
#ifdef MOAB_HAVE_MPI
    if( m_size > 1 )
    {
        int g = 0;
        MPI_Allreduce( &f, &g, 1, MPI_INT, MPI_MAX, m_comm );
        f = g;
    }
#endif
    return f != 0;
}

// Setup only: every rank sends a (possibly empty) list to every rank.
template < typename T >
void ReproLimiter::AllToAll( const std::vector< std::vector< T > >& out, std::vector< std::vector< T > >& in ) const
{
    in.assign( m_size, std::vector< T >() );
    if( m_size == 1 )
    {
        in[0] = out[0];
        return;
    }
#ifdef MOAB_HAVE_MPI
    std::vector< int > ns( m_size ), nr( m_size ), ds( m_size + 1, 0 ), dr( m_size + 1, 0 );
    for( int p = 0; p < m_size; ++p )
        ns[p] = (int)( out[p].size() );
    MPI_Alltoall( ns.data(), 1, MPI_INT, nr.data(), 1, MPI_INT, m_comm );
    for( int p = 0; p < m_size; ++p )
    {
        ds[p + 1] = ds[p] + ns[p];
        dr[p + 1] = dr[p] + nr[p];
    }
    std::vector< T > sb( ds[m_size] ), rb( dr[m_size] );
    for( int p = 0; p < m_size; ++p )
        std::copy( out[p].begin(), out[p].end(), sb.begin() + ds[p] );
    MPI_Datatype type;
    MPI_Type_contiguous( (int)sizeof( T ), MPI_BYTE, &type );
    MPI_Type_commit( &type );
    MPI_Alltoallv( sb.data(), ns.data(), ds.data(), type, rb.data(), nr.data(), dr.data(), type, m_comm );
    MPI_Type_free( &type );
    for( int p = 0; p < m_size; ++p )
        in[p].assign( rb.begin() + dr[p], rb.begin() + dr[p + 1] );
#endif
}

void ReproLimiter::GroupByPeer( std::vector< PlanItem >& items,
                                std::vector< int >& ranks,
                                std::vector< int >& ptr,
                                std::vector< int >& slots )
{
    std::sort( items.begin(), items.end(), []( const PlanItem& a, const PlanItem& b ) {
        return a.peer != b.peer ? a.peer < b.peer : a.key < b.key;
    } );
    ranks.clear();
    slots.clear();
    ptr.assign( 1, 0 );
    for( size_t i = 0; i < items.size(); ++i )
    {
        if( ranks.empty() || ranks.back() != items[i].peer )
        {
            if( !ranks.empty() ) ptr.push_back( (int)i );
            ranks.push_back( items[i].peer );
        }
        slots.push_back( items[i].slot );
    }
    if( !ranks.empty() ) ptr.push_back( (int)items.size() );
}

void ReproLimiter::Exchange( const Plan& plan,
                             bool reverse,
                             int n,
                             const double* from,
                             double* to,
                             int tag,
                             Report& rep ) const
{
#ifdef MOAB_HAVE_MPI
    const std::vector< int >&sr = reverse ? plan.recvRank : plan.sendRank, &sp = reverse ? plan.recvPtr : plan.sendPtr,
                           &ss  = reverse ? plan.recvSlot : plan.sendSlot;
    const std::vector< int >&rr = reverse ? plan.sendRank : plan.recvRank, &rp = reverse ? plan.sendPtr : plan.recvPtr,
                           &rs = reverse ? plan.sendSlot : plan.recvSlot;
    if( sr.empty() && rr.empty() ) return;
    std::vector< double > sb( ss.size() * n ), rb( rs.size() * n );
    std::vector< MPI_Request > req( sr.size() + rr.size() );
    size_t q = 0;
    for( size_t p = 0; p < rr.size(); ++p )
        MPI_Irecv( rb.data() + (size_t)rp[p] * n, ( rp[p + 1] - rp[p] ) * n, MPI_DOUBLE, rr[p], tag, m_comm,
                   &req[q++] );
    for( size_t i = 0; i < ss.size(); ++i )
        std::copy( from + (size_t)ss[i] * n, from + ( (size_t)ss[i] + 1 ) * n, sb.begin() + i * n );
    for( size_t p = 0; p < sr.size(); ++p )
    {
        const int len = ( sp[p + 1] - sp[p] ) * n;
        MPI_Isend( sb.data() + (size_t)sp[p] * n, len, MPI_DOUBLE, sr[p], tag, m_comm, &req[q++] );
        rep.messages++;
        rep.bytes += (long long)len * (long long)sizeof( double );
    }
    MPI_Waitall( (int)q, req.data(), MPI_STATUSES_IGNORE );
    for( size_t i = 0; i < rs.size(); ++i )
        std::copy( rb.begin() + i * n, rb.begin() + ( i + 1 ) * n, to + (size_t)rs[i] * n );
#else
    (void)plan;
    (void)reverse;
    (void)n;
    (void)from;
    (void)to;
    (void)tag;
    (void)rep;
#endif
}

void ReproLimiter::GlobalizeReport( Report& r ) const
{
#ifdef MOAB_HAVE_MPI
    if( m_size == 1 ) return;
    double m[3] = { r.massTarget, r.massBefore, r.massShortfall };
    MPI_Bcast( m, 3, MPI_DOUBLE, m_rootOwner, m_comm );
    r.massTarget    = m[0];
    r.massBefore    = m[1];
    r.massShortfall = m[2];
    long long c[3]  = { r.skipped, r.messages, r.bytes }, g[3];
    MPI_Allreduce( c, g, 3, MPI_LONG_LONG, MPI_SUM, m_comm );
    r.skipped  = g[0];
    r.messages = g[1];
    r.bytes    = g[2];
#else
    (void)r;
#endif
}

// ------------------------------------------------------------------------------------------------
// Tree
// ------------------------------------------------------------------------------------------------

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
    std::vector< double > scratch, zero, inf;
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
            share_mass( nk, m, lo, hi, w, want[lev.begin + i], x, scratch, zero, inf );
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

// ------------------------------------------------------------------------------------------------
// Clip and assured sum with reproducible global sums
// ------------------------------------------------------------------------------------------------

ErrorCode ReproLimiter::ApplyCaas( const std::vector< double >& loIn,
                                   const std::vector< double >& hiIn,
                                   const std::vector< double >& ref,
                                   std::vector< double >& y,
                                   Report* report )
{
    const size_t n = m_gid.size();
    if( !m_hasCells ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: SetupCells was not called" );
    if( loIn.size() != n || hiIn.size() != n || ref.size() != n || y.size() != n )
        MB_SET_ERR( MB_FAILURE, "ReproLimiter: field arrays do not match the cells" );
    // Clip, then spread what the clip and the projection left over in proportion to the room of each cell.
    Report rep;
    // required mass, mass on entry, mass cut by the clip, room to lower, room to raise, magnitude
    std::vector< std::vector< double > > f( 6, std::vector< double >( n, 0.0 ) );
    std::vector< int > mask( n, 0 );
    for( size_t i = 0; i < n; ++i )
    {
        const double a = m_area[i], lo = std::min( loIn[i], hiIn[i] ), hi = std::max( loIn[i], hiIn[i] );
        if( !std::isfinite( y[i] ) || !std::isfinite( lo ) || !std::isfinite( hi ) || !std::isfinite( ref[i] ) ||
            !std::isfinite( a ) )
        {
            mask[i] = -1;
            rep.skipped++;
            continue;
        }
        const double v = y[i];
        y[i]           = clampd( v, lo, hi );
        if( !( a > 0.0 ) ) continue;
        f[0][i] = ref[i];
        f[1][i] = v * a;
        f[2][i] = ( v - y[i] ) * a;
        f[3][i] = ( y[i] - lo ) * a;
        f[4][i] = ( hi - y[i] ) * a;
        f[5][i] = std::max( std::fabs( lo ), std::fabs( hi ) ) * a;
    }
    std::vector< double > g;
#ifdef MOAB_HAVE_MPI
    IntegerReprosum sum( m_comm );
#else
    IntegerReprosum sum;
#endif
    sum.sum_masked_batch( f, mask, g );
    rep.reductions    = 2;
    const double dM   = g[2] + ( g[0] - g[1] );
    const double room = dM > 0.0 ? g[4] : g[3];
    if( dM != 0.0 && room > 0.0 )
        for( size_t i = 0; i < n; ++i )
            if( mask[i] >= 0 && m_area[i] > 0.0 )
            {
                const double lo = std::min( loIn[i], hiIn[i] ), hi = std::max( loIn[i], hiIn[i] );
                const double v = y[i] + ( ( dM > 0.0 ? hi - y[i] : y[i] - lo ) / room ) * dM;
                y[i]           = std::fabs( dM ) <= room ? clampd( v, lo, hi ) : v;
            }
    rep.holdsMass     = ( m_rank == 0 );
    rep.massTarget    = g[0];
    rep.massBefore    = g[1];
    rep.massShortfall = std::fabs( dM ) - room > 8.0 * kEps * g[5] ? ( dM > 0.0 ? dM - room : dM + room ) : 0.0;
    if( report ) *report = rep;
    return MB_SUCCESS;
}

// ------------------------------------------------------------------------------------------------
// Row projection
// ------------------------------------------------------------------------------------------------

ErrorCode ReproLimiter::SetupRows( const std::vector< int >& cell,
                                   const std::vector< int >& srcGid,
                                   const std::vector< double >& area )
{
    if( !m_hasCells ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: call SetupCells first" );
    const size_t np = cell.size();
    bool bad        = srcGid.size() != np || area.size() != np;
    for( size_t i = 0; i < np && !bad; ++i )
        bad = cell[i] < 0 || cell[i] >= (int)m_gid.size();
    if( AnyRank( bad ) ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: bad overlap pieces" );

    // entries: one per (cell, source), pieces of a split polygon merged in an order free of local numbering
    m_pieceOrder.resize( np );
    std::iota( m_pieceOrder.begin(), m_pieceOrder.end(), 0 );
    std::sort( m_pieceOrder.begin(), m_pieceOrder.end(), [&]( int a, int b ) {
        if( cell[a] != cell[b] ) return cell[a] < cell[b];
        if( srcGid[a] != srcGid[b] ) return srcGid[a] < srcGid[b];
        return area[a] != area[b] ? area[a] < area[b] : a < b;
    } );
    m_pieceEntry.assign( np, -1 );
    m_entArea.clear();
    m_entCell.clear();
    std::vector< int > entSrc;
    for( size_t i = 0; i < np; ++i )
    {
        const int q = m_pieceOrder[i];
        if( entSrc.empty() || m_entCell.back() != cell[q] || entSrc.back() != srcGid[q] )
        {
            m_entCell.push_back( cell[q] );
            entSrc.push_back( srcGid[q] );
            m_entArea.push_back( 0.0 );
        }
        m_entArea.back() += area[q];
        m_pieceEntry[q] = (int)entSrc.size() - 1;
    }
    const int ne = (int)entSrc.size();
    m_cellPtr.assign( m_gid.size() + 1, 0 );
    for( int e = 0; e < ne; ++e )
        m_cellPtr[m_entCell[e] + 1]++;
    for( size_t i = 0; i < m_gid.size(); ++i )
        m_cellPtr[i + 1] += m_cellPtr[i];

    // local rows in source id order
    std::vector< int > rows( entSrc );
    std::sort( rows.begin(), rows.end() );
    rows.erase( std::unique( rows.begin(), rows.end() ), rows.end() );
    const int nr = (int)rows.size();
    m_entRow.resize( ne );
    for( int e = 0; e < ne; ++e )
        m_entRow[e] = (int)( std::lower_bound( rows.begin(), rows.end(), entSrc[e] ) - rows.begin() );

    // who else holds pieces of my source cells? ask a directory keyed by source id
    std::vector< std::vector< int > > sharers( nr );
    {
        std::vector< std::vector< int > > dOut( m_size ), dIn;
        for( int r = 0; r < nr; ++r )
            dOut[(unsigned)rows[r] % (unsigned)m_size].push_back( rows[r] );
        AllToAll( dOut, dIn );
        std::map< int, std::vector< int > > who;
        for( int p = 0; p < m_size; ++p )
            for( int g : dIn[p] )
                who[g].push_back( p );
        std::vector< std::vector< std::pair< int, int > > > rOut( m_size ), rIn;
        for( const auto& w : who )
            if( w.second.size() > 1 )
                for( int p : w.second )
                    for( int q : w.second )
                        if( p != q ) rOut[p].push_back( std::make_pair( w.first, q ) );
        AllToAll( rOut, rIn );
        for( int p = 0; p < m_size; ++p )
            for( const auto& g : rIn[p] )
                sharers[std::lower_bound( rows.begin(), rows.end(), g.first ) - rows.begin()].push_back( g.second );
    }

    // ship entry descriptions to the sharers; they get slots after the local entries
    struct Desc
    {
        int src, tgt;
        double area;
    };
    std::vector< std::vector< Desc > > eOut( m_size ), eIn;
    std::vector< PlanItem > send, recv, fsend, frecv;
    auto keyOf = []( int s, int t ) { return ( (long long)s << 32 ) | (long long)(unsigned)t; };
    for( int e = 0; e < ne; ++e )
        for( int p : sharers[m_entRow[e]] )
        {
            const int t = m_gid[m_entCell[e]];
            eOut[p].push_back( Desc{ entSrc[e], t, m_entArea[e] } );
            send.push_back( PlanItem{ p, keyOf( entSrc[e], t ), e } );
        }
    AllToAll( eOut, eIn );
    std::vector< std::pair< int, int > > all;  // (row, target id) of every entry slot
    for( int e = 0; e < ne; ++e )
        all.push_back( std::make_pair( m_entRow[e], m_gid[m_entCell[e]] ) );
    for( int p = 0; p < m_size; ++p )
        for( const Desc& d : eIn[p] )
        {
            const int slot = (int)all.size();
            all.push_back(
                std::make_pair( (int)( std::lower_bound( rows.begin(), rows.end(), d.src ) - rows.begin() ), d.tgt ) );
            m_entArea.push_back( d.area );
            recv.push_back( PlanItem{ p, keyOf( d.src, d.tgt ), slot } );
        }
    GroupByPeer( send, m_rowHalo.sendRank, m_rowHalo.sendPtr, m_rowHalo.sendSlot );
    GroupByPeer( recv, m_rowHalo.recvRank, m_rowHalo.recvPtr, m_rowHalo.recvSlot );
    for( int r = 0; r < nr; ++r )
        for( int p : sharers[r] )
            fsend.push_back( PlanItem{ p, rows[r], r } );
    frecv = fsend;
    GroupByPeer( fsend, m_rowFlag.sendRank, m_rowFlag.sendPtr, m_rowFlag.sendSlot );
    GroupByPeer( frecv, m_rowFlag.recvRank, m_rowFlag.recvPtr, m_flagRow );
    m_rowFlag.recvSlot.resize( m_flagRow.size() );  // received flags land in a buffer, one slot per message entry
    std::iota( m_rowFlag.recvSlot.begin(), m_rowFlag.recvSlot.end(), 0 );

    m_rowEnt.resize( all.size() );
    std::iota( m_rowEnt.begin(), m_rowEnt.end(), 0 );
    std::sort( m_rowEnt.begin(), m_rowEnt.end(), [&]( int a, int b ) { return all[a] < all[b]; } );
    m_rowPtr.assign( nr + 1, 0 );
    for( const auto& a : all )
        m_rowPtr[a.first + 1]++;
    for( int r = 0; r < nr; ++r )
        m_rowPtr[r + 1] += m_rowPtr[r];
    m_hasRows = true;
    return MB_SUCCESS;
}

ErrorCode ReproLimiter::ApplyRows( const std::vector< double >& loIn,
                                   const std::vector< double >& hiIn,
                                   const std::vector< double >& pieceMass,
                                   std::vector< double >& y,
                                   Report* report )
{
    const int n = (int)m_gid.size(), ne = (int)m_entCell.size(), nr = (int)m_rowPtr.size() - 1;
    if( !m_hasRows ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: SetupRows was not called" );
    if( (int)loIn.size() != n || (int)hiIn.size() != n || (int)y.size() != n ||
        pieceMass.size() != m_pieceEntry.size() )
        MB_SET_ERR( MB_FAILURE, "ReproLimiter: field arrays do not match the cells or pieces" );

    // Each pass projects all rows that feed a cell still out of bounds. That puts every entry of those rows
    // inside its bounds, so the cell is inside too and never comes back. The mass it gave up can push a
    // neighbour out, hence the repetition. No row is projected twice, so the loop ends. Which rows are
    // flagged is a global property, so the passes are the same on any partition.
    Report rep;
    // per entry slot: mass, lo and hi as masses
    std::vector< std::array< double, 3 > > ent( m_entArea.size(), std::array< double, 3 >{ { 0, 0, 0 } } );
    for( int i : m_pieceOrder )
        ent[m_pieceEntry[i]][0] += pieceMass[i];
    for( int e = 0; e < ne; ++e )
    {
        const int c = m_entCell[e];
        ent[e][1]   = std::min( loIn[c], hiIn[c] ) * m_entArea[e];
        ent[e][2]   = std::max( loIn[c], hiIn[c] ) * m_entArea[e];
    }
    // a cell is always summed anew over its entries in source id order, never updated by a difference
    auto value = [&]( int c ) {
        double s = 0.0;
        for( int e = m_cellPtr[c]; e < m_cellPtr[c + 1]; ++e )
            s += ent[e][0];
        return s / m_area[c];
    };
    std::vector< char > done( nr, 0 );
    std::vector< double > flag( nr ), flagIn( m_flagRow.size() );

    std::vector< double > m, lo, hi, w, x, scratch, zero, inf;
    std::vector< char > touched( n, 0 );
    bool haveHalo = false;
    for( ;; )
    {
        // rows that feed an out of bounds cell and have not been projected yet
        std::fill( flag.begin(), flag.end(), 0.0 );
        bool any = false;
        for( int c = 0; c < n; ++c )
        {
            const double l = std::min( loIn[c], hiIn[c] ), h = std::max( loIn[c], hiIn[c] );
            const double tol = 8.0 * kEps * std::max( std::fabs( l ), std::fabs( h ) );
            if( !( y[c] > h + tol || y[c] < l - tol ) ) continue;  // also false for NaN
            for( int e = m_cellPtr[c]; e < m_cellPtr[c + 1]; ++e )
                if( !done[m_entRow[e]] ) flag[m_entRow[e]] = 1.0, any = true;
        }
        if( m_size > 1 ) rep.reductions++;
        if( !AnyRank( any ) ) break;
        rep.passes++;
        if( !haveHalo )
        {
            Exchange( m_rowHalo, false, 3, ent.empty() ? nullptr : ent[0].data(), ent.empty() ? nullptr : ent[0].data(),
                      kTagHalo, rep );
            haveHalo = true;
        }
        // a row is active if any rank flagged it; several peers can share one row
        Exchange( m_rowFlag, false, 1, flag.data(), flagIn.data(), kTagFlag, rep );
        for( size_t i = 0; i < flagIn.size(); ++i )
            flag[m_flagRow[i]] = std::max( flag[m_flagRow[i]], flagIn[i] );
        for( int r = 0; r < nr; ++r )
        {
            if( flag[r] == 0.0 || done[r] ) continue;
            done[r]     = 1;
            const int k = m_rowPtr[r + 1] - m_rowPtr[r];
            m.resize( k );
            lo.resize( k );
            hi.resize( k );
            w.resize( k );
            x.resize( k );
            double M = 0.0, L = 0.0, H = 0.0, mag = 0.0;
            bool ok = true;
            for( int j = 0; j < k; ++j )
            {
                const int e = m_rowEnt[m_rowPtr[r] + j];
                m[j]        = ent[e][0];
                lo[j]       = ent[e][1];
                hi[j]       = ent[e][2];
                w[j]        = m_entArea[e];
                M += m[j];
                L += lo[j];
                H += hi[j];
                mag += std::max( std::fabs( m[j] ), std::max( std::fabs( lo[j] ), std::fabs( hi[j] ) ) );
                ok = ok && std::isfinite( m[j] ) && std::isfinite( lo[j] ) && std::isfinite( hi[j] );
            }
            if( !ok ) continue;  // a NaN stays where the projection put it
            // The mass of a row whose bounds all meet can miss them by roundoff. Giving way to that would turn
            // an exact zero into -1e-20, so the mass gives way instead, by no more than the sum's own error.
            if( M > H && M - H <= 8.0 * kEps * mag ) M = H;
            if( M < L && L - M <= 8.0 * kEps * mag ) M = L;
            share_mass( k, m.data(), lo.data(), hi.data(), w.data(), M, x.data(), scratch, zero, inf );
            for( int j = 0; j < k; ++j )
            {
                const int e = m_rowEnt[m_rowPtr[r] + j];
                ent[e][0]   = x[j];
                if( e < ne ) touched[m_entCell[e]] = 1;
            }
        }
        for( int c = 0; c < n; ++c )
            if( touched[c] )
            {
                if( m_area[c] > 0.0 ) y[c] = value( c );
                touched[c] = 0;
            }
    }
    for( int c = 0; c < n; ++c )
    {
        const double l = std::min( loIn[c], hiIn[c] ), h = std::max( loIn[c], hiIn[c] );
        const double tol = 64.0 * kEps * std::max( std::fabs( l ), std::fabs( h ) );
        if( !std::isfinite( y[c] ) )
            rep.skipped++;
        else if( ( y[c] > h && y[c] - h <= tol ) || ( y[c] < l && l - y[c] <= tol ) )
            y[c] = clampd( y[c], l, h );
    }
    if( report ) *report = rep;
    return MB_SUCCESS;
}

}  // namespace moab
