/** \file MimeticTileTree.cpp
 * Setup of HarmonicTileSolver: keys, leaves, and the up and down passes (see MimeticTileSolver.hpp).
 */
#include "MimeticTileTree.hpp"
#include "moab/ErrorHandler.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#include <chrono>
#include <cmath>

namespace moab
{
namespace mimetic_tiles
{

    namespace
    {
        // Cube face (3 bits), then 30 bits of each of the two equal angle coordinates on it, in turn.
        Key key_of_center( const double* x )
        {
            const double size[3] = { std::fabs( x[0] ), std::fabs( x[1] ), std::fabs( x[2] ) };
            // Neighboring faces come after each other: +x, +y, -x, -y, +z, -z.
            int axis = 2;
            if( size[0] >= size[1] && size[0] >= size[2] )
                axis = 0;
            else if( size[1] >= size[2] )
                axis = 1;
            const int face = axis == 2 ? ( x[2] > 0.0 ? 4 : 5 ) : axis + ( x[axis] > 0.0 ? 0 : 2 );
            Key bits[2];
            for( int k = 0; k < 2; ++k )
            {
                const int other       = k == 0 ? ( axis == 0 ? 1 : 0 ) : ( axis == 2 ? 1 : 2 );
                const double fraction = std::atan( x[other] / size[axis] ) * 1.2732395447351628;  // -1 to 1
                const double cell     = std::floor( ( fraction + 1.0 ) * 536870912.0 );
                bits[k]               = static_cast< Key >( std::min( std::max( cell, 0.0 ), 1073741823.0 ) );
            }
            Key key = static_cast< Key >( face );
            for( int bit = 29; bit >= 0; --bit )
                key = ( ( ( key << 1 ) | ( ( bits[0] >> bit ) & 1 ) ) << 1 ) | ( ( bits[1] >> bit ) & 1 );
            return key;
        }

        long uncoupled( const double* from, const double* to )
        {
            for( ; from != to; ++from )
                if( *from != 0.0 ) return 0;
            return 1;
        }

        double seconds_since( const std::chrono::steady_clock::time_point& start )
        {
            return std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
        }
    }  // namespace

    HarmonicTileSolver::HarmonicTileSolver( const RankComm& comm, const TileSizes& sizes )
        : comm_( comm ), sizes_( sizes ), closed_bytes_( 0 ), most_entries_( 0 ), fewest_entries_( 0 ), columns_( 0 ),
          total_entries_( 0 ), largest_drop_( 0.0 ), largest_reprojection_( 0.0 ), largest_residual_( 0.0 ),
          largest_compatibility_( 0.0 )
    {
    }

    int HarmonicTileSolver::owner( Key box ) const
    {
        // The rank whose range of keys holds the middle of the box.
        const int level = level_of( box );
        Key middle      = level < 63 ? ( ( box << 1 ) | 1 ) << ( 62 - level ) : box;
        middle &= ~( Key( 1 ) << 63 );
        return static_cast< int >( std::upper_bound( cuts_.begin(), cuts_.end(), middle ) - cuts_.begin() );
    }

    ErrorCode HarmonicTileSolver::fail( const std::string& message )
    {
#pragma omp critical( moab_mimetic_tile_error )
        if( error_.empty() ) error_ = message;
        return MB_FAILURE;
    }

    ErrorCode HarmonicTileSolver::agree()
    {
        if( !comm_.any( !error_.empty() ) ) return MB_SUCCESS;
        MB_SET_ERR( MB_FAILURE,
                    ( error_.empty() ? std::string( "Another rank failed in the mimetic projection" ) : error_ ) );
    }

    ErrorCode HarmonicTileSolver::build( const std::vector< long >& cell_gids,
                                         const std::vector< double >& centers,
                                         const std::vector< MapEntry >& incidence )
    {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        place_cells( cell_gids, centers );
        if( MB_SUCCESS != meet_edges( incidence ) ) return MB_FAILURE;
        share_keys();
        std::map< Key, LeafCells > leaves;
        find_leaves( leaves );
        go_up( leaves );
        go_down();
        drop_unused_networks();
        for( size_t i = 0; i < blocks_.size(); ++i )
        {
            stats_.kept_bytes += blocks_[i]->bytes();
            stats_.factor_entries += blocks_[i]->rows.size();
        }
        for( int side = 0; side < 2; ++side )
            for( Networks::const_iterator it = ( side ? outside_ : inner_ ).begin();
                 it != ( side ? outside_ : inner_ ).end(); ++it )
            {
                stats_.kept_bytes += it->second.bytes();
                stats_.factor_entries += it->second.network.coupling.size();
            }
        for( std::map< Name, SpreadRows >::const_iterator it = spread_.begin(); it != spread_.end(); ++it )
        {
            stats_.kept_bytes += it->second.bytes();
            stats_.factor_entries += it->second.values.size();
        }
        // A component ends at the node without couplings left. A closed one has no ground there either.
        long ends = 0, closed = 0;
        for( size_t i = 0; i < blocks_.size(); ++i )
        {
            const Block& b = *blocks_[i];
            closed += std::count( b.inverse.begin(), b.inverse.end(), 0.0 );
            for( int k = 0; k < b.inner && !b.spread; ++k )
                ends += uncoupled( b.row( k ) + k + 1, b.row( k ) + b.inner + b.rim );
        }
        for( std::map< Name, SpreadRows >::const_iterator it = spread_.begin(); it != spread_.end(); ++it )
            for( size_t r = 0; r < it->second.rows.size() && it->first.first == BOX_ROWS; ++r )
            {
                const double* row = it->second.values.data() + it->second.starts[r];
                ends += uncoupled( row, row + ( it->second.n - 1 - it->second.rows[r] ) );
            }
        stats_.components        = static_cast< int >( comm_.sum( ends ) );
        stats_.closed_components = static_cast< int >( comm_.sum( closed ) );
        stats_.setup_seconds     = seconds_since( start );
        return MB_SUCCESS;
    }

    // Key, leaf and tile of every cell. The cell counts of the boxes live on hashed ranks, so that no rank
    // sees them all.
    void HarmonicTileSolver::place_cells( const std::vector< long >& cell_gids, const std::vector< double >& centers )
    {
        const size_t n = cell_gids.size();
        std::vector< CellPlace > place( n );
        std::vector< int > leaf_level( n, -1 );
        std::vector< Key > box( n, 1 ), tile( n, 1 );
        for( size_t i = 0; i < n; ++i )
            place[i].key =
                centers.empty() ? static_cast< Key >( cell_gids[i] ) << 31 : key_of_center( &centers[3 * i] );
        struct Count
        {
            Key box;
            long cells;
        };
        for( int level = 0; level < 64; ++level )
        {
            std::map< Key, long > local;
            for( size_t i = 0; i < n; ++i )
                if( leaf_level[i] < 0 ) ++local[box[i] = box_of( place[i].key, level )];
            if( !comm_.any( !local.empty() ) ) break;
            std::vector< Count > counts;
            std::vector< int > to, from;
            for( std::map< Key, long >::const_iterator it = local.begin(); it != local.end(); ++it )
            {
                const Count c = { it->first, it->second };
                counts.push_back( c );
                to.push_back( static_cast< int >( scramble( it->first ) % comm_.size ) );
            }
            counts = comm_.send( counts, to, &from );
            std::unordered_map< Key, long > total;
            for( size_t i = 0; i < counts.size(); ++i )
                total[counts[i].box] += counts[i].cells;
            for( size_t i = 0; i < counts.size(); ++i )
                counts[i].cells = total[counts[i].box];
            counts = comm_.send( counts, from );
            for( size_t i = 0; i < counts.size(); ++i )
                local[counts[i].box] = counts[i].cells;
            for( size_t i = 0; i < n; ++i )
            {
                if( leaf_level[i] >= 0 ) continue;
                const long cells = local[box[i]];
                if( cells >= sizes_.tile_cells ) tile[i] = box[i];
                if( level == 63 || cells <= sizes_.leaf_cells ) leaf_level[i] = level;
            }
        }
        for( size_t i = 0; i < n; ++i )
        {
            place[i].leaf        = box_of( place[i].key, leaf_level[i] );
            place[i].tile        = tile[i];
            place[i].gid         = cell_gids[i];
            place[i].sign        = 0.0;
            cells_[cell_gids[i]] = place[i];
        }
    }

    // The cells of an edge meet on the edge's directory rank.
    ErrorCode HarmonicTileSolver::meet_edges( const std::vector< MapEntry >& incidence )
    {
        struct Side
        {
            CellPlace cell;
            long edge;
        };
        std::vector< Side > sides;
        std::vector< int > to;
        for( size_t i = 0; i < incidence.size(); ++i )
        {
            Side s;
            s.cell      = cells_.at( incidence[i].row );
            s.cell.sign = incidence[i].value;
            s.edge      = incidence[i].column;
            sides.push_back( s );
            to.push_back( directory( s.edge ) );
        }
        sides = comm_.send( sides, to );
        for( size_t i = 0; i < sides.size(); ++i )
        {
            EdgeCells& e = edges_[sides[i].edge];
            if( e.count == 2 )
            {
                fail( "Target edge " + std::to_string( sides[i].edge ) + " has more than two cells" );
                continue;
            }
            e.cell[e.count++] = sides[i].cell;
            if( e.count < 2 ) continue;
            if( e.cell[0].gid == e.cell[1].gid )
                fail( "Target cell " + std::to_string( e.cell[0].gid ) +
                      " is held by more than one rank; remove ghost cells from the target set" );
            if( e.cell[0].sign + e.cell[1].sign != 0.0 )
                fail( "Target edge " + std::to_string( sides[i].edge ) +
                      " is traversed in the same direction by both cells" );
            const CellPlace &a = e.cell[0], &b = e.cell[1];
            if( b.key < a.key || ( b.key == a.key && b.gid < a.gid ) ) std::swap( e.cell[0], e.cell[1] );
        }
        return agree();
    }

    // Cut the keys into one range per rank with about the same number of cells, from a sample. This moves
    // work between ranks, not results.
    void HarmonicTileSolver::share_keys()
    {
        const size_t samples = 32;
        std::vector< Key > keys, mine;
        for( std::unordered_map< long, CellPlace >::const_iterator it = cells_.begin(); it != cells_.end(); ++it )
            keys.push_back( it->second.key );
        std::sort( keys.begin(), keys.end() );
        const size_t n = std::min( samples, keys.size() );
        for( size_t i = 0; i < n; ++i )
            mine.push_back( keys[( 2 * i + 1 ) * keys.size() / ( 2 * n )] );
        std::vector< Key > all = comm_.gather( mine );
        std::sort( all.begin(), all.end() );
        cuts_.clear();
        for( int p = 1; p < comm_.size; ++p )
            cuts_.push_back( all.empty() ? 0 : all[all.size() * p / comm_.size] );
    }

    // Bring each leaf's edges, their cells and its own cells to the leaf's owner. Every cell comes with the
    // leaves of its edges, and with those of the cells up to two steps away: this finds the boxes around a
    // tile, also those that touch it only at a corner.
    void HarmonicTileSolver::find_leaves( std::map< Key, LeafCells >& leaves )
    {
        struct CellEdge
        {
            long cell, edge;
            Key leaf, key, own_leaf;
        };
        struct Near
        {
            long to, edge;
            Key leaf;
        };
        const Key size = static_cast< Key >( comm_.size );
        std::vector< CellEdge > cell_edges;
        std::vector< LeafCells::Edge > leaf_edges;
        std::vector< int > to, edge_to;
        for( std::unordered_map< long, EdgeCells >::const_iterator it = edges_.begin(); it != edges_.end(); ++it )
        {
            const EdgeCells& e = it->second;
            for( int s = 0; s < e.count; ++s )
            {
                const CellEdge c = { e.cell[s].gid, it->first, e.cell[0].leaf, e.cell[s].key, e.cell[s].leaf };
                cell_edges.push_back( c );
                to.push_back( static_cast< int >( scramble( static_cast< Key >( c.cell ) ) % size ) );
            }
            const LeafCells::Edge l = { e.cell[0].leaf, it->first, e.cell[0].gid, e.count == 2 ? e.cell[1].gid : -1,
                                        e.cell[0].sign };
            leaf_edges.push_back( l );
            edge_to.push_back( owner( l.leaf ) );
        }
        cell_edges = comm_.send( cell_edges, to );
        std::map< long, RimCell > cell;
        std::map< long, std::set< Key > > edge_leaves, nearby;
        std::unordered_map< long, Key > own_leaf;
        for( size_t i = 0; i < cell_edges.size(); ++i )
        {
            const CellEdge& c = cell_edges[i];
            cell[c.cell].key  = c.key;
            cell[c.cell].gid  = c.cell;
            own_leaf[c.cell]  = c.own_leaf;
            edge_leaves[c.cell].insert( c.leaf );
            nearby[c.cell].insert( c.own_leaf );
        }
        for( int step = 0; step < 2; ++step )
        {
            std::vector< Near > send;
            to.clear();
            for( size_t i = 0; i < cell_edges.size(); ++i )
            {
                const std::set< Key >& known = nearby[cell_edges[i].cell];
                for( std::set< Key >::const_iterator k = known.begin(); k != known.end(); ++k )
                {
                    const Near m = { cell_edges[i].cell, cell_edges[i].edge, *k };
                    send.push_back( m );
                    to.push_back( directory( m.edge ) );
                }
            }
            std::vector< Near > recv = comm_.send( send, to );
            send.clear();
            to.clear();
            for( size_t i = 0; i < recv.size(); ++i )
            {
                const EdgeCells& e = edges_.at( recv[i].edge );
                if( e.count < 2 ) continue;
                recv[i].to = e.cell[0].gid == recv[i].to ? e.cell[1].gid : e.cell[0].gid;
                send.push_back( recv[i] );
                to.push_back( static_cast< int >( scramble( static_cast< Key >( recv[i].to ) ) % size ) );
            }
            recv = comm_.send( send, to );
            for( size_t i = 0; i < recv.size(); ++i )
                nearby[recv[i].to].insert( recv[i].leaf );
        }

        std::vector< Packer > out( comm_.size );
        for( std::map< long, RimCell >::iterator it = cell.begin(); it != cell.end(); ++it )
        {
            const std::set< Key >&in = edge_leaves[it->first], &near = nearby[it->first];
            it->second.edges.assign( in.begin(), in.end() );
            it->second.nearby.assign( near.begin(), near.end() );
            const Key home = own_leaf[it->first];
            for( int pass = 0; pass < 2; ++pass )  // 0: own cell, 1: cell with an edge in the leaf
                for( size_t k = 0; k < ( pass ? it->second.edges.size() : 1 ); ++k )
                {
                    const Key leaf = pass ? it->second.edges[k] : home;
                    Packer& p      = out[owner( leaf )];
                    p.put( leaf );
                    p.put( pass );
                    p.put( it->second.key );
                    p.put( it->first );
                    p.put( it->second.edges );
                    p.put( it->second.nearby );
                }
        }
        std::vector< std::uint64_t > in;
        comm_.exchange( out, in );
        Unpacker u( in );
        while( u.more() )
        {
            Key leaf = 0;
            int pass = 0;
            RimCell c;
            u.get( leaf );
            u.get( pass );
            u.get( c.key );
            u.get( c.gid );
            u.get( c.edges );
            u.get( c.nearby );
            ( pass ? leaves[leaf].cells : leaves[leaf].own ).push_back( c );
        }
        leaf_edges = comm_.send( leaf_edges, edge_to );
        for( size_t i = 0; i < leaf_edges.size(); ++i )
            leaves[leaf_edges[i].leaf].edges.push_back( leaf_edges[i] );
        for( std::map< Key, LeafCells >::iterator it = leaves.begin(); it != leaves.end(); ++it )
        {
            std::sort( it->second.own.begin(), it->second.own.end(),
                       []( const RimCell& a, const RimCell& b ) { return a.gid < b.gid; } );
            std::sort( it->second.edges.begin(), it->second.edges.end(),
                       []( const LeafCells::Edge& a, const LeafCells::Edge& b ) { return a.gid < b.gid; } );
        }
    }

    // Up pass, from the finest level: eliminate what is inner to each box.
    void HarmonicTileSolver::go_up( std::map< Key, LeafCells >& leaves )
    {
        std::map< Key, std::map< Key, std::pair< long, RimNetwork > > > arrived;  // by parent, then child
        for( int level = 63; level >= 0; --level )
        {
            const Key first = Key( 1 ) << level;
            std::set< Key > here;
            for( std::map< Key, LeafCells >::const_iterator it = leaves.lower_bound( first ); it != leaves.end(); ++it )
            {
                if( level_of( it->first ) != level ) break;
                here.insert( it->first );
            }
            for( std::map< Key, std::map< Key, std::pair< long, RimNetwork > > >::const_iterator it = arrived.begin();
                 it != arrived.end(); ++it )
                here.insert( it->first );
            if( level == 0 && owner( 1 ) == comm_.rank ) here.insert( 1 );
            if( !comm_.any( !here.empty() ) ) continue;

            std::vector< Front > fronts;
            const size_t first_block = blocks_.size();
            for( std::set< Key >::const_iterator it = here.begin(); it != here.end(); ++it )
            {
                fronts.push_back( Front() );
                Front& front = fronts.back();
                front.box    = *it;
                blocks_.push_back( std::unique_ptr< Block >( new Block ) );
                Block& block                                          = *blocks_.back();
                block.box                                             = *it;
                block_of_[*it]                                        = &block;
                const std::map< Key, LeafCells >::const_iterator leaf = leaves.find( *it );
                std::vector< RimNetwork > rims;
                std::map< Key, std::pair< long, RimNetwork > >& children = arrived[*it];
                for( std::map< Key, std::pair< long, RimNetwork > >::iterator c = children.begin(); c != children.end();
                     ++c )
                {
                    Part part;
                    part.box      = c->first;
                    part.grounded = c->second.second.network.grounded();
                    block.children.push_back( part );
                    block.count += c->second.first;
                    rims.push_back( RimNetwork() );
                    std::swap( rims.back(), c->second.second );
                }
                start_block( *it, leaf == leaves.end() ? NULL : &leaf->second, rims, front );
                if( leaf != leaves.end() ) leaves.erase( *it );
            }
            arrived.clear();
            run_fronts( fronts, BOX_NETWORK );

            std::vector< Packer > out( comm_.size );
            if( level > 0 )
                for( size_t i = first_block; i < blocks_.size(); ++i )
                {
                    const Key box = blocks_[i]->box;
                    Packer& p     = out[owner( box >> 1 )];
                    p.put( box );
                    p.put( blocks_[i]->count );
                    inner_.at( box ).pack( p, false );
                }
            std::vector< std::uint64_t > in;
            comm_.exchange( out, in );
            Unpacker u( in );
            while( u.more() )
            {
                Key box = 0;
                u.get( box );
                std::pair< long, RimNetwork >& child = arrived[box >> 1][box];
                u.get( child.first );
                child.second.unpack( u );
            }
        }
    }

    // Sort a box's cells into inner and rim cells and place its children, or a leaf's edges, among them.
    void HarmonicTileSolver::start_block( Key box,
                                          const LeafCells* leaf,
                                          const std::vector< RimNetwork >& child_rims,
                                          Front& front )
    {
        Block& block = *block_of_.at( box );
        std::vector< RimCell > all, rim;
        if( leaf ) all = leaf->cells;
        for( size_t c = 0; c < child_rims.size(); ++c )
            all.insert( all.end(), child_rims[c].cells.begin(), child_rims[c].cells.end() );
        unique_rim( all );
        for( size_t i = 0; i < all.size(); ++i )
        {
            bool inner = true;
            for( size_t k = 0; k < all[i].edges.size(); ++k )
                inner = inner && inside( all[i].edges[k], box );
            ( inner ? front.cells : rim ).push_back( all[i] );
        }
        front.inner = block.inner = static_cast< int >( front.cells.size() );
        block.rim                 = static_cast< int >( rim.size() );
        front.cells.insert( front.cells.end(), rim.begin(), rim.end() );
        for( size_t i = 0; i < front.cells.size(); ++i )
            block.gids.push_back( front.cells[i].gid );

        const std::unordered_map< long, int > where = front.positions();
        for( size_t c = 0; c < child_rims.size(); ++c )
        {
            front.add_network( Name( BOX_NETWORK, block.children[c].box ), child_rims[c].cells, where );
            block.children[c].at = front.at.back();
        }
        if( !leaf ) return;
        front.edges = Network( front.size() );
        for( size_t i = 0; i < leaf->edges.size(); ++i )
        {
            const LeafCells::Edge& e = leaf->edges[i];
            LeafEdge edge;
            edge.gid    = e.gid;
            edge.a      = where.at( e.a );
            edge.b      = e.b < 0 ? -1 : where.at( e.b );
            edge.sign_a = e.sign_a;
            block.edges.push_back( edge );
            if( edge.b < 0 )
                front.edges.ground[edge.a] += 1.0;
            else
                front.edges.add( edge.a, edge.b, 1.0 );
        }
        block.count = static_cast< long >( leaf->own.size() );
        block.own_start.push_back( 0 );
        for( size_t i = 0; i < leaf->own.size(); ++i )
        {
            block.own.push_back( leaf->own[i].gid );
            block.own_leaves.insert( block.own_leaves.end(), leaf->own[i].edges.begin(), leaf->own[i].edges.end() );
            block.own_start.push_back( static_cast< int >( block.own_leaves.size() ) );
        }
    }

}  // namespace mimetic_tiles
}  // namespace moab

#endif
