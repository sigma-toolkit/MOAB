/** \file MimeticTileColumns.cpp
 * The columns of HarmonicTileSolver: distribution over the tiles and results (see MimeticTileSolver.hpp).
 */
#include "MimeticTileColumns.hpp"
#include "moab/ErrorHandler.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace moab
{
namespace mimetic_tiles
{

    namespace
    {
        template < typename T >
        void send_by( const RankComm& comm, std::vector< T >& values, const std::vector< int >& to )
        {
            values = comm.send( values, to );
        }

        const size_t WAITING_TILE_BYTES = 32000000;  // room for closed tiles whose columns wait for a box
    }  // namespace

    ErrorCode HarmonicTileSolver::project( const std::vector< MapEntry >& raw,
                                           const std::vector< MapEntry >& divergence,
                                           const ConformingMapOptions& options,
                                           std::vector< MapEntry >& finished,
                                           ConformingMapDiagnostics& diagnostics )
    {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        options_                                          = options;
        finished.clear();
        fewest_entries_ = std::numeric_limits< size_t >::max();
        ColumnData data;
        send_home( raw, divergence, data );
        std::vector< Column > columns;
        make_columns( data, columns );
        for( ;; )
        {
            std::vector< Key > tiles;  // to close now
            for( size_t i = 0; i < columns.size(); ++i )
                if( columns[i].tile && !closed_.count( columns[i].tile ) &&
                    ( tiles.empty() || tiles.back() != columns[i].tile ) )
                    tiles.push_back( columns[i].tile );
            fetch_margins( tiles );
            std::vector< Name > wanted;
            for( size_t i = 0; i < tiles.size(); ++i )
            {
                wanted.push_back( Name( BOX_NETWORK, tiles[i] ) );
                wanted.push_back( Name( OUTSIDE_NETWORK, tiles[i] ) );
                const std::vector< Key >& margin = margin_.at( tiles[i] );
                for( size_t k = 0; k < margin.size(); ++k )
                    wanted.push_back( Name( BOX_NETWORK, margin[k] ) );
            }
            std::map< Name, RimNetwork > found;
            fetch_networks( wanted, found, true );
            size_t held = 0;
            for( std::map< Name, RimNetwork >::const_iterator it = found.begin(); it != found.end(); ++it )
                held += it->second.bytes();
            stats_.setup_bytes = std::max( stats_.setup_bytes, held );

            std::vector< Column > waiting, leaving;
            for( size_t i = 0, j = 0; i < columns.size(); i = j )
            {
                while( j < columns.size() && columns[j].tile == columns[i].tile )
                    ++j;
                run_tile( data, found, std::vector< Column >( columns.begin() + i, columns.begin() + j ), waiting,
                          leaving, finished );
            }
            if( MB_SUCCESS != agree() ) return MB_FAILURE;
            // A column whose tile is too small tries the parent tile on the same rank: ranks stay evenly loaded.
            stats_.moved_columns += static_cast< long >( leaving.size() );
            for( size_t i = 0; i < leaving.size(); ++i )
            {
                leaving[i].tile >>= 1;
                waiting.push_back( leaving[i] );
            }
            if( !comm_.any( !waiting.empty() ) ) break;
            keep_columns( waiting, data );
            columns.swap( waiting );
            fetch_blocks();
        }
        stats_.column_seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
        sum_up( diagnostics );
        return MB_SUCCESS;
    }

    // Look up the cells of every raw entry's edge, then collect each column on the owner of the tile of its
    // first cell.
    void HarmonicTileSolver::send_home( const std::vector< MapEntry >& raw,
                                        const std::vector< MapEntry >& divergence,
                                        ColumnData& data ) const
    {
        std::vector< int > to;
        std::vector< MapEntry > entries;
        for( size_t i = 0; i < raw.size(); ++i )
            if( raw[i].value != 0.0 )
            {
                entries.push_back( raw[i] );
                to.push_back( directory( raw[i].row ) );
            }
        send_by( comm_, entries, to );
        CellPlace none = CellPlace();
        none.gid       = -1;
        none.key       = ~Key( 0 );
        to.clear();
        for( size_t i = 0; i < entries.size(); ++i )
        {
            RawValue v = { entries[i].column, entries[i].row, entries[i].value, none, none };
            const std::unordered_map< long, EdgeCells >::const_iterator it = edges_.find( v.edge );
            if( it != edges_.end() )
            {
                v.a = it->second.cell[0];
                if( it->second.count == 2 ) v.b = it->second.cell[1];
            }
            data.raw.push_back( v );
            to.push_back( directory( v.column ) );
        }
        std::vector< MapEntry >().swap( entries );
        send_by( comm_, data.raw, to );
        to.clear();
        for( size_t i = 0; i < divergence.size(); ++i )
        {
            const DivergenceValue v = { divergence[i].column, divergence[i].value, cells_.at( divergence[i].row ) };
            data.divergence.push_back( v );
            to.push_back( directory( v.column ) );
        }
        send_by( comm_, data.divergence, to );

        std::unordered_map< long, CellPlace > first;
        const auto see = [&]( long column, const CellPlace& cell ) {
            const std::pair< std::unordered_map< long, CellPlace >::iterator, bool > in =
                first.insert( std::make_pair( column, cell ) );
            if( !in.second && cell.key < in.first->second.key ) in.first->second = cell;
        };
        for( size_t i = 0; i < data.raw.size(); ++i )
        {
            see( data.raw[i].column, data.raw[i].a );
            see( data.raw[i].column, data.raw[i].b );
        }
        for( size_t i = 0; i < data.divergence.size(); ++i )
            see( data.divergence[i].column, data.divergence[i].cell );
        const auto home = [&]( long column ) {
            const CellPlace& cell = first.at( column );
            return cell.gid < 0 ? directory( column ) : owner( cell.tile );
        };
        to.clear();
        for( size_t i = 0; i < data.raw.size(); ++i )
            to.push_back( home( data.raw[i].column ) );
        send_by( comm_, data.raw, to );
        to.clear();
        for( size_t i = 0; i < data.divergence.size(); ++i )
            to.push_back( home( data.divergence[i].column ) );
        send_by( comm_, data.divergence, to );
        std::sort( data.raw.begin(), data.raw.end(), []( const RawValue& a, const RawValue& b ) {
            return a.column != b.column ? a.column < b.column : a.edge < b.edge;
        } );
        std::sort( data.divergence.begin(), data.divergence.end(),
                   []( const DivergenceValue& a, const DivergenceValue& b ) {
                       return a.column != b.column ? a.column < b.column : a.cell.gid < b.cell.gid;
                   } );
    }

    void HarmonicTileSolver::make_columns( const ColumnData& data, std::vector< Column >& columns ) const
    {
        const std::vector< RawValue >& g        = data.raw;
        const std::vector< DivergenceValue >& d = data.divergence;
        for( size_t i = 0, j = 0; i < g.size() || j < d.size(); )
        {
            Column c;
            c.id        = j == d.size() || ( i < g.size() && g[i].column <= d[j].column ) ? g[i].column : d[j].column;
            c.key       = ~Key( 0 );
            c.tile      = 0;
            c.raw_begin = i;
            c.div_begin = j;
            const auto see = [&]( const CellPlace& cell ) {
                if( cell.gid < 0 || cell.key >= c.key ) return;
                c.key  = cell.key;
                c.tile = options_.relative_truncation_tolerance > 0.0 ? cell.tile : 1;
            };
            for( ; i < g.size() && g[i].column == c.id; ++i )
            {
                see( g[i].a );
                see( g[i].b );
            }
            for( ; j < d.size() && d[j].column == c.id; ++j )
                see( d[j].cell );
            c.raw_end = i;
            c.div_end = j;
            columns.push_back( c );
        }
        // Without truncation every column needs the whole mesh: the root tile, which every rank can close.
        std::stable_sort( columns.begin(), columns.end(), []( const Column& a, const Column& b ) {
            return a.tile != b.tile ? a.tile < b.tile : a.key < b.key;
        } );
    }

    // The exact system of a tile with its margin.
    const ClosedTile& HarmonicTileSolver::close_tile( Key box, const std::map< Name, RimNetwork >& found )
    {
        std::unique_ptr< ClosedTile >& slot = closed_[box];
        if( slot ) return *slot;
        slot.reset( new ClosedTile );
        ClosedTile& tile          = *slot;
        tile.box                  = box;
        const RimNetwork& outside = network( Name( OUTSIDE_NETWORK, box ), found );
        std::vector< Key > boxes( 1, box );
        if( margin_.count( box ) ) boxes.insert( boxes.end(), margin_.at( box ).begin(), margin_.at( box ).end() );
        std::vector< RimCell > all = outside.cells;
        for( size_t k = 0; k < boxes.size(); ++k )
        {
            const std::vector< RimCell >& rim = network( Name( BOX_NETWORK, boxes[k] ), found ).cells;
            all.insert( all.end(), rim.begin(), rim.end() );
        }
        std::sort( all.begin(), all.end(), rim_less );
        all.erase( std::unique( all.begin(), all.end(), rim_same ), all.end() );
        // The tile's own rim last: that is where the forward solves start.
        std::set< long > own;
        const std::vector< RimCell >& rim = network( Name( BOX_NETWORK, box ), found ).cells;
        for( size_t i = 0; i < rim.size(); ++i )
            own.insert( rim[i].gid );
        std::stable_partition( all.begin(), all.end(), [&]( const RimCell& c ) { return !own.count( c.gid ); } );
        std::unordered_map< long, int > where;
        for( size_t i = 0; i < all.size(); ++i )
            where[all[i].gid] = static_cast< int >( i );

        tile.n        = static_cast< int >( all.size() );
        tile.grounded = outside.network.grounded();
        Network system( tile.n );
        for( size_t k = 0; k < boxes.size(); ++k )
        {
            const RimNetwork& s = network( Name( BOX_NETWORK, boxes[k] ), found );
            Part part;
            part.box      = boxes[k];
            part.grounded = s.network.grounded();
            for( size_t i = 0; i < s.cells.size(); ++i )
                part.at.push_back( where.at( s.cells[i].gid ) );
            system.add( s.network, part.at );
            tile.parts.push_back( part );
        }
        for( size_t i = 0; i < outside.cells.size(); ++i )
        {
            tile.rim_at.push_back( where.at( outside.cells[i].gid ) );
            tile.rim.push_back( outside.cells[i].gid );
        }
        system.add( outside.network, tile.rim_at );
        std::sort( tile.rim.begin(), tile.rim.end() );
        eliminate( system, tile.n, tile.inverse );
        tile.rows.swap( system.coupling );
        ++stats_.tiles;
        stats_.largest_system = std::max( stats_.largest_system, tile.n );
        closed_bytes_ += tile.bytes();
        stats_.tile_bytes = std::max( stats_.tile_bytes, closed_bytes_ );
        return tile;
    }

    const Block* HarmonicTileSolver::find( Key box, std::set< Key >& missing ) const
    {
        const std::unordered_map< Key, Block* >::const_iterator it = block_of_.find( box );
        if( it != block_of_.end() && ( !it->second->spread || !it->second->rows.empty() ) ) return it->second;
        missing.insert( box );
        return NULL;
    }

    // Bring in the boxes that columns wait for.
    void HarmonicTileSolver::fetch_blocks()
    {
        std::vector< Key > boxes;
        std::vector< int > to, from;
        std::vector< Name > spread;
        for( std::set< Key >::const_iterator it = missing_.begin(); it != missing_.end(); ++it )
            if( block_of_.count( *it ) )
                spread.push_back( Name( BOX_ROWS, *it ) );
            else
            {
                boxes.push_back( *it );
                to.push_back( owner( *it ) );
            }
        missing_.clear();
        boxes = comm_.send( boxes, to, &from );
        std::vector< Packer > out( comm_.size );
        for( size_t i = 0; i < boxes.size(); ++i )
        {
            // A small box comes with the boxes inside it: a column that reaches it goes on into some of them.
            std::vector< Key > send( 1, boxes[i] );
            const bool small = block_of_.at( boxes[i] )->count < 2 * static_cast< long >( sizes_.tile_cells );
            for( size_t k = 0; k < send.size(); ++k )
            {
                const std::unordered_map< Key, Block* >::const_iterator it = block_of_.find( send[k] );
                if( it == block_of_.end() || owner( send[k] ) != comm_.rank ) continue;
                it->second->pack( out[from[i]] );
                for( size_t c = 0; small && c < it->second->children.size(); ++c )
                    send.push_back( it->second->children[c].box );
            }
        }
        std::vector< std::uint64_t > in;
        comm_.exchange( out, in );
        Unpacker u( in );
        while( u.more() )
        {
            std::unique_ptr< Block > received( new Block );
            received->unpack( u );
            if( block_of_.count( received->box ) ) continue;
            blocks_.push_back( std::move( received ) );
            Block& block         = *blocks_.back();
            block_of_[block.box] = &block;
            stats_.kept_bytes += block.bytes();
            if( block.spread && block.rows.empty() ) spread.push_back( Name( BOX_ROWS, block.box ) );
        }
        if( !comm_.any( !spread.empty() ) ) return;
        std::map< Name, std::vector< double > > rows;
        fetch_spread( spread, rows );
        for( size_t i = 0; i < spread.size(); ++i )
        {
            Block& block = *block_of_.at( spread[i].second );
            block.rows.swap( rows[spread[i]] );
            stats_.kept_bytes += block.rows.size() * sizeof( double );
        }
    }

    // Are the boxes around the raw support here? Asked before a tile is closed, so that it need not wait.
    bool HarmonicTileSolver::boxes_ready( const ColumnData& data, const Column& column )
    {
        bool ready      = true;
        const int level = level_of( column.tile );
        const auto see  = [&]( const CellPlace& cell ) {
            if( cell.gid < 0 ) return;
            const Block* leaf = find( cell.leaf, missing_ );
            if( !leaf )
            {
                ready = false;
                return;
            }
            const size_t i = std::lower_bound( leaf->own.begin(), leaf->own.end(), cell.gid ) - leaf->own.begin();
            for( int k = leaf->own_start[i]; k < leaf->own_start[i + 1]; ++k )
            {
                const int last = inside( leaf->own_leaves[k], column.tile ) ? level : level + 2;
                for( Key box = leaf->own_leaves[k];; box >>= 1 )
                {
                    if( !find( box, missing_ ) ) ready = false;
                    if( level_of( box ) <= last ) break;
                }
            }
        };
        for( size_t i = column.raw_begin; i < column.raw_end; ++i )
        {
            see( data.raw[i].a );
            see( data.raw[i].b );
        }
        for( size_t i = column.div_begin; i < column.div_end; ++i )
            see( data.divergence[i].cell );
        return ready;
    }

    // All columns of one tile. Those that miss a box wait until it has been fetched and start again. The
    // tile is kept for them if there is room, or closed again later with the same bits.
    void HarmonicTileSolver::run_tile( const ColumnData& data,
                                       const std::map< Name, RimNetwork >& found,
                                       const std::vector< Column >& all,
                                       std::vector< Column >& waiting,
                                       std::vector< Column >& leaving,
                                       std::vector< MapEntry >& finished )
    {
        const Key box          = all[0].tile;
        const ClosedTile* tile = NULL;
        std::vector< Column > columns;
        if( box )
        {
            for( size_t i = 0; i < all.size(); ++i )
                if( boxes_ready( data, all[i] ) )
                    columns.push_back( all[i] );
                else
                    waiting.push_back( all[i] );
            if( columns.empty() ) return;
            tile = &close_tile( box, found );
        }
        else
            columns = all;
        const size_t batch = 64;
        size_t stuck       = 0;
        for( size_t from = 0; from < columns.size(); from += batch )
        {
            const size_t to = std::min( columns.size(), from + batch );
            if( 2 * stuck > from || !error_.empty() )  // most of them miss the same boxes
            {
                waiting.insert( waiting.end(), columns.begin() + from, columns.end() );
                break;
            }
            std::vector< Status > status( to - from, WAITS );
            std::vector< ColumnResult > results( to - from );
            std::vector< std::set< Key > > missing( to - from );
#pragma omp parallel for schedule( dynamic )
            for( long i = 0; i < static_cast< long >( to - from ); ++i )
                status[i] = solve_column( data, tile, columns[from + i], missing[i], results[i] );
            for( size_t i = 0; i < to - from; ++i )
            {
                const Column& column = columns[from + i];
                if( status[i] == DONE )
                    collect( column, results[i], finished );
                else
                    ( status[i] == TOO_SMALL ? leaving : waiting ).push_back( column );
                if( status[i] == WAITS ) ++stuck;
                missing_.insert( missing[i].begin(), missing[i].end() );
            }
        }
        if( tile && ( ( !stuck && columns.size() == all.size() ) || closed_bytes_ > WAITING_TILE_BYTES ) )
        {
            closed_bytes_ -= tile->bytes();
            closed_.erase( box );
        }
    }

    // Drop the data of finished columns and sort the others by tile.
    void HarmonicTileSolver::keep_columns( std::vector< Column >& columns, ColumnData& data )
    {
        std::sort( columns.begin(), columns.end(), []( const Column& a, const Column& b ) {
            return a.tile != b.tile ? a.tile < b.tile : a.key != b.key ? a.key < b.key : a.id < b.id;
        } );
        ColumnData kept;
        for( size_t i = 0; i < columns.size(); ++i )
        {
            Column& c        = columns[i];
            const size_t raw = kept.raw.size(), divergence = kept.divergence.size();
            kept.raw.insert( kept.raw.end(), data.raw.begin() + c.raw_begin, data.raw.begin() + c.raw_end );
            kept.divergence.insert( kept.divergence.end(), data.divergence.begin() + c.div_begin,
                                    data.divergence.begin() + c.div_end );
            c.raw_begin = raw;
            c.raw_end   = kept.raw.size();
            c.div_begin = divergence;
            c.div_end   = kept.divergence.size();
        }
        data.raw.swap( kept.raw );
        data.divergence.swap( kept.divergence );
    }

    // Get the margins of tiles that other ranks own.
    void HarmonicTileSolver::fetch_margins( const std::vector< Key >& tiles )
    {
        std::vector< Key > wanted;
        std::vector< int > to, from;
        for( size_t i = 0; i < tiles.size(); ++i )
            if( !margin_.count( tiles[i] ) )
            {
                wanted.push_back( tiles[i] );
                to.push_back( owner( tiles[i] ) );
            }
        wanted = comm_.send( wanted, to, &from );
        std::vector< Packer > out( comm_.size );
        for( size_t i = 0; i < wanted.size(); ++i )
        {
            out[from[i]].put( wanted[i] );
            out[from[i]].put( margin_.at( wanted[i] ) );
        }
        std::vector< std::uint64_t > in;
        comm_.exchange( out, in );
        Unpacker u( in );
        while( u.more() )
        {
            Key tile = 0;
            u.get( tile );
            u.get( margin_[tile] );
        }
    }

    void HarmonicTileSolver::collect( const Column& column,
                                      const ColumnResult& result,
                                      std::vector< MapEntry >& finished )
    {
        size_t entries = 0;
        for( size_t i = 0; i < result.entries.size(); ++i )
        {
            if( result.entries[i].value == 0.0 ) continue;
            const MapEntry e = { result.entries[i].edge, column.id, result.entries[i].value };
            finished.push_back( e );
            ++entries;
        }
        ++columns_;
        total_entries_ += entries;
        most_entries_          = std::max( most_entries_, entries );
        fewest_entries_        = std::min( fewest_entries_, entries );
        largest_drop_          = std::max( largest_drop_, result.drop );
        largest_reprojection_  = std::max( largest_reprojection_, result.reprojection );
        largest_residual_      = std::max( largest_residual_, result.residual );
        largest_compatibility_ = std::max( largest_compatibility_, result.compatibility );
    }

    // Diagnostics over the columns of all ranks.
    void HarmonicTileSolver::sum_up( ConformingMapDiagnostics& d ) const
    {
        struct Share
        {
            double columns, entries, factor;
            double most[8];  // the largest over the ranks counts
        };
        const Share mine = { static_cast< double >( columns_ ),
                             static_cast< double >( total_entries_ ),
                             static_cast< double >( stats_.factor_entries ),
                             { static_cast< double >( most_entries_ ), -static_cast< double >( fewest_entries_ ),
                               largest_drop_, largest_reprojection_, largest_residual_, largest_compatibility_,
                               stats_.setup_seconds, stats_.column_seconds } };
        Packer p;
        p.put( mine );
        const std::vector< std::uint64_t > words = comm_.gather( p.words );
        Unpacker u( words );
        Share all   = mine;
        all.columns = all.entries = all.factor = 0.0;
        while( u.more() )
        {
            Share s;
            u.get( s );
            all.columns += s.columns;
            all.entries += s.entries;
            all.factor += s.factor;
            for( int i = 0; i < 8; ++i )
                all.most[i] = std::max( all.most[i], s.most[i] );
        }
        d.relative_truncation_tolerance = options_.relative_truncation_tolerance;
        d.max_entries_per_column        = static_cast< size_t >( all.most[0] );
        d.min_entries_per_column        = all.columns > 0.0 ? static_cast< size_t >( -all.most[1] ) : 0;
        d.mean_entries_per_column       = all.columns > 0.0 ? all.entries / all.columns : 0.0;
        d.max_truncation_drop           = all.most[2];
        d.max_reprojection_correction   = all.most[3];
        d.max_conservation_residual     = all.most[4];
        d.max_compatibility_residual    = all.most[5];
        d.factorization_seconds         = all.most[6];
        d.correction_seconds            = all.most[7];
        d.schur_factor_nonzeros         = static_cast< size_t >( all.factor );
        d.schur_components              = stats_.components;
        d.schur_singular_components     = stats_.closed_components;
    }

}  // namespace mimetic_tiles
}  // namespace moab

#endif
