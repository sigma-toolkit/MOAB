/*
 * ReproLimiterRows.cpp -- the row projection on overlap pieces.
 * See ReproLimiter.hpp for the method.
 */

#include "ReproLimiterDetail.hpp"
#include "moab/ErrorHandler.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>

namespace moab
{

using limiter_detail::clampd;
using limiter_detail::kEps;
using limiter_detail::kTagFlag;
using limiter_detail::kTagHalo;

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
    m_hasRows       = true;
    m_hasNeighbours = false;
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

    std::vector< double > m, lo, hi, w, x;
    limiter_detail::ShareScratch scratch;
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
            limiter_detail::share_mass( k, m.data(), lo.data(), hi.data(), w.data(), M, x.data(), scratch );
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
