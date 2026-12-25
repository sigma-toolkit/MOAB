/** \file MimeticTileFronts.cpp
 * Setup of HarmonicTileSolver: assembly and elimination of dense systems, on one rank or spread over all,
 * and access to stored ones (see MimeticTileSolver.hpp).
 */
#include "MimeticTileTree.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>

namespace moab
{
namespace mimetic_tiles
{

    const RimNetwork& HarmonicTileSolver::network( const Name& name, const std::map< Name, RimNetwork >& found ) const
    {
        const std::map< Name, RimNetwork >::const_iterator it = found.find( name );
        if( it != found.end() ) return it->second;
        return ( name.first == BOX_NETWORK ? inner_ : outside_ ).at( name.second );
    }

    // Assemble and eliminate this rank's fronts. Large ones are spread over all ranks, one after the other.
    void HarmonicTileSolver::run_fronts( std::vector< Front >& fronts, Kind result )
    {
        std::vector< Name > wanted;
        std::vector< std::uint64_t > spread;
        std::vector< char > is_spread( fronts.size(), 0 );
        for( size_t i = 0; i < fronts.size(); ++i )
        {
            stats_.largest_system = std::max( stats_.largest_system, fronts[i].size() );
            is_spread[i] = comm_.size > 1 && !fronts[i].networks.empty() && fronts[i].size() > sizes_.spread_nodes;
            if( is_spread[i] )
            {
                spread.push_back( i );
                spread.push_back( static_cast< std::uint64_t >( comm_.rank ) );
            }
            else
                wanted.insert( wanted.end(), fronts[i].networks.begin(), fronts[i].networks.end() );
        }
        {
            std::map< Name, RimNetwork > found;
            fetch_networks( wanted, found, true );
            size_t held = 0;
            for( std::map< Name, RimNetwork >::const_iterator it = found.begin(); it != found.end(); ++it )
                held += it->second.bytes();
            for( size_t i = 0; i < fronts.size(); ++i )
            {
                if( is_spread[i] ) continue;
                const Front& front = fronts[i];
                Network system( front.size() );
                if( front.edges.n ) system = front.edges;
                for( size_t k = 0; k < front.networks.size(); ++k )
                    system.add( network( front.networks[k], found ).network, front.at[k] );
                stats_.setup_bytes = std::max( stats_.setup_bytes, held + system.coupling.size() * sizeof( double ) );
                std::vector< double > inverse;
                eliminate( system, front.inner, inverse );
                store_result( front, result, system, inverse );
            }
        }
        const std::vector< std::uint64_t > all = comm_.gather( spread );
        for( size_t i = 0; i < all.size(); i += 2 )
        {
            const bool here = all[i + 1] == static_cast< std::uint64_t >( comm_.rank );
            run_spread_front( here ? &fronts[all[i]] : NULL, result );
        }
    }

    // Keep the eliminated rows (boxes only) and the reduced network.
    void HarmonicTileSolver::store_result( const Front& front,
                                           Kind result,
                                           Network& network,
                                           const std::vector< double >& inverse )
    {
        const int n        = front.size();
        const size_t split = front.inner ? packed_row( n, front.inner - 1 ) + n : 0;
        if( result == BOX_NETWORK )
        {
            Block& block  = *block_of_.at( front.box );
            block.inverse = inverse;
            block.rows.assign( network.coupling.begin(), network.coupling.begin() + split );
        }
        RimNetwork& reduced = ( result == BOX_NETWORK ? inner_ : outside_ )[front.box];
        reduced.cells.assign( front.cells.begin() + front.inner, front.cells.end() );
        reduced.network = Network( n - front.inner );
        std::copy( network.coupling.begin() + split, network.coupling.end(), reduced.network.coupling.begin() );
        std::copy( network.ground.begin() + front.inner, network.ground.end(), reduced.network.ground.begin() );
    }

    void HarmonicTileSolver::run_spread_front( const Front* mine, Kind result )
    {
        // Everyone needs the box, the sizes, the networks and where their cells sit.
        Packer plan;
        if( mine )
        {
            plan.put( mine->box );
            plan.put( mine->inner );
            plan.put( mine->size() );
            plan.put( static_cast< std::uint64_t >( mine->networks.size() ) );
            for( size_t k = 0; k < mine->networks.size(); ++k )
            {
                plan.put( mine->networks[k].first );
                plan.put( mine->networks[k].second );
                plan.put( mine->at[k] );
            }
        }
        const std::vector< std::uint64_t > words = comm_.gather( plan.words );
        Unpacker u( words );
        Front front;
        int n           = 0;
        std::uint64_t m = 0;
        u.get( front.box );
        u.get( front.inner );
        u.get( n );
        u.get( m );
        front.networks.resize( m );
        front.at.resize( m );
        for( size_t k = 0; k < m; ++k )
        {
            u.get( front.networks[k].first );
            u.get( front.networks[k].second );
            u.get( front.at[k] );
        }

        SpreadRows rows;
        rows.create( n, n, comm_ );
        std::vector< double > ground( n, 0.0 ), inverse;
        assemble_spread( front, rows );
        // Grounds in the order of the networks, each from the one rank that holds it.
        for( size_t k = 0; k < m; ++k )
        {
            std::vector< double > part( front.at[k].size(), 0.0 );
            const int holder = owner( front.networks[k].second );
            if( holder == comm_.rank )
                part = network( front.networks[k], std::map< Name, RimNetwork >() ).network.ground;
            comm_.broadcast( part, holder );
            for( size_t i = 0; i < part.size(); ++i )
                ground[front.at[k][i]] += part[i];
        }
        stats_.setup_bytes = std::max( stats_.setup_bytes, rows.bytes() );
        eliminate_spread( comm_, rows, ground, front.inner, inverse );

        // Split into eliminated rows and reduced network.
        const int rim = n - front.inner;
        if( result == BOX_NETWORK && front.inner )
        {
            SpreadRows& kept = spread_[Name( BOX_ROWS, front.box )];
            kept.create( n, front.inner, comm_ );
            std::copy( rows.values.begin(), rows.values.begin() + kept.values.size(), kept.values.begin() );
        }
        SpreadRows reduced;
        reduced.shift = front.inner;
        reduced.create( rim, rim, comm_ );
        std::copy( rows.values.end() - reduced.values.size(), rows.values.end(), reduced.values.begin() );
        const Name name( result, front.box );
        const bool stays = rim > sizes_.spread_nodes;
        spread_[name]    = SpreadRows();
        std::swap( spread_[name], reduced );
        std::map< Name, std::vector< double > > found;
        if( !stays )
        {
            fetch_spread( std::vector< Name >( mine ? 1 : 0, name ), found );
            spread_.erase( name );
        }
        if( !mine ) return;
        RimNetwork& stored = ( result == BOX_NETWORK ? inner_ : outside_ )[front.box];
        stored.cells.assign( mine->cells.begin() + front.inner, mine->cells.end() );
        stored.spread    = stays;
        stored.network   = Network( stays ? 0 : rim );
        stored.network.n = rim;
        stored.network.ground.assign( ground.begin() + front.inner, ground.end() );
        if( !stays && rim > 1 ) stored.network.coupling.swap( found[name] );
        if( result != BOX_NETWORK ) return;
        Block& block  = *block_of_.at( front.box );
        block.inverse = inverse;
        block.spread  = front.inner > 0;
    }

    // Send every coupling of the front's networks to the rank of its row, and add them up network by network,
    // in the same order as Network::add does on one rank.
    void HarmonicTileSolver::assemble_spread( const Front& front, SpreadRows& rows )
    {
        struct Item
        {
            std::int32_t row, column, network, unused;
            double value;
        };
        std::vector< std::vector< Item > > items( comm_.size );
        const std::map< Name, RimNetwork > none;
        for( size_t k = 0; k < front.networks.size(); ++k )
        {
            const std::vector< int >& at = front.at[k];
            const auto add               = [&]( int i, int j, double value ) {
                if( value == 0.0 ) return;
                const Item item = { std::min( at[i], at[j] ), std::max( at[i], at[j] ),
                                    static_cast< std::int32_t >( k ), 0, value };
                items[SpreadRows::rank_of( item.row, rows.shift, comm_.size )].push_back( item );
            };
            const std::map< Name, SpreadRows >::const_iterator s = spread_.find( front.networks[k] );
            if( s != spread_.end() )
                for( size_t r = 0; r < s->second.rows.size(); ++r )
                    for( int j = s->second.rows[r] + 1; j < s->second.n; ++j )
                        add( s->second.rows[r], j,
                             s->second.values[s->second.starts[r] + ( j - s->second.rows[r] - 1 )] );
            else if( owner( front.networks[k].second ) == comm_.rank )
            {
                const Network& net = network( front.networks[k], none ).network;
                size_t e           = 0;
                for( int i = 0; i < net.n; ++i )
                    for( int j = i + 1; j < net.n; ++j, ++e )
                        add( i, j, net.coupling[e] );
            }
        }
        std::vector< Packer > out( comm_.size );
        for( int p = 0; p < comm_.size; ++p )
        {
            out[p].words.resize( items[p].size() * sizeof( Item ) / 8 );
            if( !items[p].empty() )
                std::memcpy( out[p].words.data(), items[p].data(), items[p].size() * sizeof( Item ) );
            std::vector< Item >().swap( items[p] );
        }
        std::vector< std::uint64_t > in;
        std::vector< size_t > starts;
        comm_.exchange( out, in, &starts );
        stats_.setup_bytes = std::max( stats_.setup_bytes, in.size() * 8 + rows.bytes() );
        std::vector< size_t > local( rows.n, 0 );
        for( size_t r = 0; r < rows.rows.size(); ++r )
            local[rows.rows[r]] = rows.starts[r];
        const size_t w = sizeof( Item ) / 8;
        for( size_t k = 0; k < front.networks.size(); ++k )
            for( int p = 0; p < comm_.size; ++p )
                for( ; starts[p] < ( p + 1 < comm_.size ? starts[p + 1] : in.size() ); starts[p] += w )
                {
                    Item item;
                    std::memcpy( &item, &in[starts[p]], sizeof( Item ) );
                    if( item.network != static_cast< std::int32_t >( k ) ) break;
                    rows.values[local[item.row] + ( item.column - item.row - 1 )] += item.value;
                }
    }

    void HarmonicTileSolver::fetch_networks( std::vector< Name > wanted,
                                             std::map< Name, RimNetwork >& found,
                                             bool with_couplings )
    {
        std::sort( wanted.begin(), wanted.end() );
        wanted.erase( std::unique( wanted.begin(), wanted.end() ), wanted.end() );
        struct Request
        {
            std::int64_t kind;
            Key box;
        };
        std::vector< Request > requests;
        std::vector< int > to, from;
        std::vector< Name > spread;
        for( size_t i = 0; i < wanted.size(); ++i )
        {
            const Request q = { wanted[i].first, wanted[i].second };
            const int rank  = owner( q.box );
            if( rank != comm_.rank )
            {
                requests.push_back( q );
                to.push_back( rank );
            }
            else if( with_couplings && network( wanted[i], found ).spread )
            {
                found[wanted[i]] = network( wanted[i], found );
                spread.push_back( wanted[i] );
            }
        }
        requests = comm_.send( requests, to, &from );
        std::vector< Packer > out( comm_.size );
        const std::map< Name, RimNetwork > none;
        for( size_t i = 0; i < requests.size(); ++i )
        {
            out[from[i]].put( requests[i] );
            network( Name( static_cast< int >( requests[i].kind ), requests[i].box ), none )
                .pack( out[from[i]], with_couplings );
        }
        std::vector< std::uint64_t > in;
        comm_.exchange( out, in );
        Unpacker u( in );
        while( u.more() )
        {
            Request q;
            u.get( q );
            const Name name( static_cast< int >( q.kind ), q.box );
            found[name].unpack( u );
            if( with_couplings && found[name].spread ) spread.push_back( name );
        }
        if( !with_couplings || !comm_.any( !spread.empty() ) ) return;
        std::map< Name, std::vector< double > > values;
        fetch_spread( spread, values );
        for( size_t i = 0; i < spread.size(); ++i )
            found[spread[i]].network.coupling.swap( values[spread[i]] );
    }

    // Collect the rows of spread systems on the ranks that ask for them.
    void HarmonicTileSolver::fetch_spread( const std::vector< Name >& wanted,
                                           std::map< Name, std::vector< double > >& found ) const
    {
        Packer mine;
        for( size_t i = 0; i < wanted.size(); ++i )
        {
            mine.put( wanted[i].first );
            mine.put( wanted[i].second );
            mine.put( comm_.rank );
        }
        const std::vector< std::uint64_t > all = comm_.gather( mine.words );
        std::vector< Packer > out( comm_.size );
        Unpacker q( all );
        while( q.more() )
        {
            Name name;
            int rank = 0;
            q.get( name.first );
            q.get( name.second );
            q.get( rank );
            const SpreadRows& s = spread_.at( name );
            for( size_t r = 0; r < s.rows.size(); ++r )
            {
                const size_t length = static_cast< size_t >( s.n - 1 - s.rows[r] );
                out[rank].put( name.first );
                out[rank].put( name.second );
                out[rank].put( static_cast< std::uint64_t >( packed_row( s.n, s.count - 1 ) + s.n ) );
                out[rank].put( static_cast< std::uint64_t >( packed_row( s.n, s.rows[r] ) + s.rows[r] + 1 ) );
                out[rank].put(
                    std::vector< double >( s.values.begin() + s.starts[r], s.values.begin() + s.starts[r] + length ) );
            }
        }
        std::vector< std::uint64_t > in;
        comm_.exchange( out, in );
        Unpacker u( in );
        while( u.more() )
        {
            Name name;
            std::uint64_t total = 0, at = 0;
            std::vector< double > row;
            u.get( name.first );
            u.get( name.second );
            u.get( total );
            u.get( at );
            u.get( row );
            std::vector< double >& values = found[name];
            if( values.size() != total ) values.resize( total );
            std::copy( row.begin(), row.end(), values.begin() + at );
        }
    }

}  // namespace mimetic_tiles
}  // namespace moab

#endif
