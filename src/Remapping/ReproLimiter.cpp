/*
 * ReproLimiter.cpp -- messages, the mass sharing problem, and CAAS. ReproLimiter.hpp has
 * the method and the reference. ReproLimiterTree.cpp has the tree, ReproLimiterRows.cpp the rows.
 *
 * Every number that can reach the result is produced by a scalar loop over children, pieces or row
 * entries in an order fixed by global ids. Nothing is summed in local index order across cells, and
 * no floating point value goes through an MPI reduction.
 */
#include "ReproLimiterDetail.hpp"
#include "moab/Remapping/IntegerReprosum.hpp"
#include "moab/ErrorHandler.hpp"

#include <algorithm>
#include <cmath>

namespace moab
{

using limiter_detail::clampd;
using limiter_detail::kEps;
using limiter_detail::kInf;

// ------------------------------------------------------------------------------------------------
// The small problem that every tree node and every row solves
// ------------------------------------------------------------------------------------------------

namespace
{
    // One equation, box constraints: find t so that the sum over k of x_k(t) = clamp( c_k + t w_k, l_k, h_k )
    // is M, and return the x_k. The sum is piecewise linear and nondecreasing in t. This is the minimizer of
    // sum (x_k - c_k)^2 / w_k subject to the same constraints. The caller guarantees sum l <= M <= sum h up
    // to roundoff. What roundoff remains goes to the first entry with room for it.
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
}  // namespace

void limiter_detail::share_mass( int n,
                                 const double* m,
                                 const double* lo,
                                 const double* hi,
                                 const double* w,
                                 double M,
                                 double* x,
                                 ShareScratch& s )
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
        s.zero.assign( n, 0.0 );
        s.inf.assign( n, M > H ? kInf : -kInf );
        for( int k = 0; k < n; ++k )
            if( !( w[k] > 0.0 ) ) s.inf[k] = M > H ? hi[k] : lo[k];
        if( M > H )
            solve_box_line( n, s.zero.data(), w, hi, s.inf.data(), M, x, s.breakpoints );
        else
            solve_box_line( n, s.zero.data(), w, s.inf.data(), lo, M, x, s.breakpoints );
        return;
    }
    solve_box_line( n, m, w, lo, hi, M, x, s.breakpoints );
}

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

}  // namespace moab
