/*
 * ReproLimiterNear.cpp -- CAAS that repairs a clip among neighbouring cells first.
 * See ReproLimiter.hpp for the method.
 */

#include "ReproLimiterDetail.hpp"
#include "moab/ErrorHandler.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace moab
{

using limiter_detail::clampd;
using limiter_detail::kTagHalo;

ErrorCode ReproLimiter::SetupNeighbours( const std::vector< int >& cell, const std::vector< int >& srcGid )
{
    // The rows are all target cells of one source cell, on every rank that holds one of them. That is where
    // the neighbours are, and the halo of the rows brings their values.
    MB_CHK_ERR( SetupRows( cell, srcGid, std::vector< double >( cell.size(), 0.0 ) ) );

    const int n = (int)m_gid.size(), ne = (int)m_entCell.size();
    // global id of every entry, through the halo; a double holds any int exactly
    std::vector< double > gid( m_entArea.size(), 0.0 );
    for( int e = 0; e < ne; ++e )
        gid[e] = m_gid[m_entCell[e]];
    Report unused;
    Exchange( m_rowHalo, false, 1, gid.data(), gid.data(), kTagHalo, unused );

    m_nearPtr.assign( n + 1, 0 );
    m_nearEnt.clear();
    std::vector< std::pair< double, int > > found;  // (global id, entry slot)
    for( int c = 0; c < n; ++c )
    {
        found.clear();
        for( int e = m_cellPtr[c]; e < m_cellPtr[c + 1]; ++e )
            for( int k = m_rowPtr[m_entRow[e]]; k < m_rowPtr[m_entRow[e] + 1]; ++k )
                found.push_back( std::make_pair( gid[m_rowEnt[k]], m_rowEnt[k] ) );
        std::sort( found.begin(), found.end() );
        // a neighbour that shares several source cells counts once; all its entries hold the same value
        for( size_t k = 0; k < found.size(); ++k )
            if( k == 0 || found[k].first != found[k - 1].first ) m_nearEnt.push_back( found[k].second );
        m_nearPtr[c + 1] = (int)m_nearEnt.size();
    }
    m_hasNeighbours = true;
    return MB_SUCCESS;
}

ErrorCode ReproLimiter::ApplyNearCaas( const std::vector< double >& loIn,
                                       const std::vector< double >& hiIn,
                                       const std::vector< double >& ref,
                                       std::vector< double >& y,
                                       Report* report )
{
    const int n = (int)m_gid.size(), ne = (int)m_entCell.size();
    if( !m_hasNeighbours ) MB_SET_ERR( MB_FAILURE, "ReproLimiter: SetupNeighbours was not called" );
    if( (int)loIn.size() != n || (int)hiIn.size() != n || (int)ref.size() != n || (int)y.size() != n )
        MB_SET_ERR( MB_FAILURE, "ReproLimiter: field arrays do not match the cells" );

    // Index 0 is mass to add, index 1 is mass to remove.
    typedef std::array< double, 2 > Pair;
    const Pair none = { { 0.0, 0.0 } };
    Report rep;
    std::vector< Pair > cut( n, none ), room( n, none ), share( n, none );
    std::vector< char > part( n, 0 );
    for( int c = 0; c < n; ++c )
    {
        const double a = m_area[c], lo = std::min( loIn[c], hiIn[c] ), hi = std::max( loIn[c], hiIn[c] );
        part[c] = a > 0.0 && std::isfinite( a ) && std::isfinite( y[c] ) && std::isfinite( lo ) &&
                  std::isfinite( hi ) && std::isfinite( ref[c] );
        if( !part[c] ) continue;
        const double v = clampd( y[c], lo, hi );
        cut[c]         = { { std::max( y[c] - v, 0.0 ) * a, std::max( v - y[c], 0.0 ) * a } };
        room[c]        = { { ( hi - v ) * a, ( v - lo ) * a } };
        y[c]           = v;
    }

    // Values of cells go to all ranks that share one of their source cells. Sums run over the neighbours by
    // global id, so they are the same on any partition.
    std::vector< Pair > ent( m_entArea.size(), none );
    auto gather = [&]( const std::vector< Pair >& value, std::vector< Pair >& sum ) {
        for( int e = 0; e < ne; ++e )
            ent[e] = value[m_entCell[e]];
        double* p = ent.empty() ? nullptr : ent[0].data();
        Exchange( m_rowHalo, false, 2, p, p, kTagHalo, rep );
        for( int c = 0; c < n; ++c )
        {
            sum[c] = none;
            for( int k = m_nearPtr[c]; k < m_nearPtr[c + 1]; ++k )
                for( int s = 0; s < 2; ++s )
                    sum[c][s] += ent[m_nearEnt[k]][s];
        }
    };
    // What the clip cut from cell c is asked of its neighbours in proportion to their room.
    std::vector< Pair > sum( n, none );
    gather( room, sum );
    for( int c = 0; c < n; ++c )
        for( int s = 0; s < 2; ++s )
            share[c][s] = sum[c][s] > 0.0 ? cut[c][s] / sum[c][s] : 0.0;
    gather( share, sum );
    // No cell gives more than its room, so it stays inside its bounds.
    for( int c = 0; c < n; ++c )
    {
        if( !part[c] || ( sum[c][0] == 0.0 && sum[c][1] == 0.0 ) ) continue;
        const double add = room[c][0] * std::min( sum[c][0], 1.0 ), sub = room[c][1] * std::min( sum[c][1], 1.0 );
        y[c] = clampd( y[c] + ( add - sub ) / m_area[c], std::min( loIn[c], hiIn[c] ), std::max( loIn[c], hiIn[c] ) );
    }

    // The rest, and what the projection itself left over, goes to all cells.
    Report global;
    MB_CHK_ERR( ApplyCaas( m_area, loIn, hiIn, ref, y, &global ) );
    global.messages = rep.messages;
    global.bytes    = rep.bytes;
    if( report ) *report = global;
    return MB_SUCCESS;
}

}  // namespace moab
