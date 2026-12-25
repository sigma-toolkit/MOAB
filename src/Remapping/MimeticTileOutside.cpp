/** \file MimeticTileOutside.cpp
 * Setup of HarmonicTileSolver: the down pass, which condenses the rest of the mesh around every tile (see
 * MimeticTileSolver.hpp).
 */
#include "MimeticTileTree.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>

namespace moab
{
namespace mimetic_tiles
{

    namespace
    {
        // Level of the smallest box that holds all edges of a cell.
        int meeting_level( const RimCell& cell )
        {
            Key box = cell.edges[0];
            for( size_t i = 1; i < cell.edges.size(); ++i )
                while( !inside( cell.edges[i], box ) )
                    box >>= 1;
            return level_of( box );
        }

        // The margin of a tile is made of boxes two levels finer.
        int margin_level( int tile_level )
        {
            return tile_level + 2;
        }
    }  // namespace

    std::set< Key > HarmonicTileSolver::margin_of( Key box ) const
    {
        std::set< Key > margin;
        const std::vector< RimCell >& rim = inner_.at( box ).cells;
        const int level                   = margin_level( level_of( box ) );
        for( size_t i = 0; i < rim.size(); ++i )
            for( int kind = 0; kind < 2; ++kind )
            {
                const std::vector< Key >& leaves = kind ? rim[i].nearby : rim[i].edges;
                for( size_t k = 0; k < leaves.size(); ++k )
                    if( !inside( leaves[k], box ) ) margin.insert( ancestor( leaves[k], level ) );
            }
        return margin;
    }

    std::vector< HarmonicTileSolver::BoxInfo > HarmonicTileSolver::describe( const std::vector< Key >& boxes ) const
    {
        struct Question
        {
            Key box;
            long at;
        };
        struct Answer
        {
            long at;
            BoxInfo info;
        };
        std::vector< Question > questions;
        std::vector< int > to, from;
        for( size_t i = 0; i < boxes.size(); ++i )
        {
            const Question q = { boxes[i], static_cast< long >( i ) };
            questions.push_back( q );
            to.push_back( owner( boxes[i] ) );
        }
        questions = comm_.send( questions, to, &from );
        std::vector< Answer > answers( questions.size() );
        for( size_t i = 0; i < questions.size(); ++i )
        {
            const Block& b        = *block_of_.at( questions[i].box );
            answers[i].at         = questions[i].at;
            answers[i].info.count = b.count;
            for( size_t c = 0; c < 2; ++c )
                answers[i].info.child[c] = c < b.children.size() ? b.children[c].box : 0;
        }
        answers = comm_.send( answers, from );
        std::vector< BoxInfo > info( boxes.size() );
        for( size_t i = 0; i < answers.size(); ++i )
            info[answers[i].at] = answers[i].info;
        return info;
    }

    // Down pass, from the whole mesh to the tiles: what the rest of the mesh looks like from each tile's margin.
    void HarmonicTileSolver::go_down()
    {
        std::vector< TileJob > jobs;
        if( block_of_.count( 1 ) )
        {
            TileJob root;
            root.box     = 1;
            root.sibling = 0;
            jobs.push_back( root );
            outside_[1];
            margin_[1];
        }
        for( ;; )
        {
            hand_down( jobs );
            if( !comm_.any( !jobs.empty() ) ) return;
            find_parts( jobs );
            std::vector< Name > wanted;
            for( size_t i = 0; i < jobs.size(); ++i )
            {
                wanted.push_back( Name( OUTSIDE_NETWORK, jobs[i].box >> 1 ) );
                for( size_t k = 0; k < jobs[i].parts.size(); ++k )
                    wanted.push_back( Name( BOX_NETWORK, jobs[i].parts[k] ) );
            }
            std::vector< Front > fronts( jobs.size() );
            {
                std::map< Name, RimNetwork > found;
                fetch_networks( wanted, found, false );
                for( size_t i = 0; i < jobs.size(); ++i )
                {
                    start_outside( jobs[i], found, fronts[i] );
                    margin_[jobs[i].box].assign( jobs[i].margin.begin(), jobs[i].margin.end() );
                }
            }
            run_fronts( fronts, OUTSIDE_NETWORK );
        }
    }

    // Replace finished tiles by their children that are still tiles, on the children's owners.
    void HarmonicTileSolver::hand_down( std::vector< TileJob >& jobs )
    {
        std::vector< Key > children;
        for( size_t i = 0; i < jobs.size(); ++i )
        {
            const std::vector< Part >& c = block_of_.at( jobs[i].box )->children;
            for( size_t k = 0; k < c.size(); ++k )
                children.push_back( c[k].box );
        }
        const std::vector< BoxInfo > info = describe( children );
        std::vector< Packer > out( comm_.size );
        size_t at = 0;
        for( size_t i = 0; i < jobs.size(); ++i )
        {
            const std::vector< Part >& c = block_of_.at( jobs[i].box )->children;
            for( size_t k = 0; k < c.size(); ++k, ++at )
            {
                if( info[at].count < sizes_.tile_cells ) continue;
                Packer& p = out[owner( c[k].box )];
                p.put( c[k].box );
                p.put( c.size() == 2 ? c[1 - k].box : Key( 0 ) );
                p.put( margin_.at( jobs[i].box ) );
            }
        }
        std::vector< std::uint64_t > in;
        comm_.exchange( out, in );
        jobs.clear();
        Unpacker u( in );
        while( u.more() )
        {
            jobs.push_back( TileJob() );
            u.get( jobs.back().box );
            u.get( jobs.back().sibling );
            u.get( jobs.back().parent_margin );
        }
        std::sort( jobs.begin(), jobs.end(), []( const TileJob& a, const TileJob& b ) { return a.box < b.box; } );
    }

    // The sibling and the parent's margin cover everything between tile and parent (with margins). Split a
    // box only if part of it lies in the tile's own margin.
    void HarmonicTileSolver::find_parts( std::vector< TileJob >& jobs )
    {
        std::vector< std::vector< Key > > pending( jobs.size() );
        for( size_t i = 0; i < jobs.size(); ++i )
        {
            jobs[i].margin = margin_of( jobs[i].box );
            pending[i]     = jobs[i].parent_margin;
            if( jobs[i].sibling ) pending[i].push_back( jobs[i].sibling );
        }
        for( ;; )
        {
            std::vector< Key > split;
            std::vector< size_t > job;
            for( size_t i = 0; i < jobs.size(); ++i )
            {
                const std::set< Key >& margin = jobs[i].margin;
                for( size_t k = 0; k < pending[i].size(); ++k )
                {
                    if( margin.count( pending[i][k] ) ) continue;
                    bool mixed = false;
                    for( std::set< Key >::const_iterator m = margin.begin(); m != margin.end() && !mixed; ++m )
                        mixed = inside( *m, pending[i][k] );
                    if( mixed )
                    {
                        split.push_back( pending[i][k] );
                        job.push_back( i );
                    }
                    else
                        jobs[i].parts.push_back( pending[i][k] );
                }
                pending[i].clear();
            }
            if( !comm_.any( !split.empty() ) ) break;
            const std::vector< BoxInfo > info = describe( split );
            for( size_t s = 0; s < split.size(); ++s )
                for( int c = 0; c < 2; ++c )
                    if( info[s].child[c] ) pending[job[s]].push_back( info[s].child[c] );
        }
        for( size_t i = 0; i < jobs.size(); ++i )
            std::sort( jobs[i].parts.begin(), jobs[i].parts.end() );
    }

    // The rim of the tile with margin stays, everything further out is eliminated.
    void HarmonicTileSolver::start_outside( const TileJob& job,
                                            const std::map< Name, RimNetwork >& found,
                                            Front& front ) const
    {
        front.box = job.box;
        std::vector< Name > names( 1, Name( OUTSIDE_NETWORK, job.box >> 1 ) );
        for( size_t k = 0; k < job.parts.size(); ++k )
            names.push_back( Name( BOX_NETWORK, job.parts[k] ) );
        std::vector< RimCell > all, rim;
        for( size_t k = 0; k < names.size(); ++k )
        {
            const std::vector< RimCell >& cells = network( names[k], found ).cells;
            all.insert( all.end(), cells.begin(), cells.end() );
        }
        unique_rim( all );
        const int level = margin_level( level_of( job.box ) );
        for( size_t i = 0; i < all.size(); ++i )
        {
            bool keep = false;
            for( size_t k = 0; k < all[i].edges.size() && !keep; ++k )
                keep = inside( all[i].edges[k], job.box ) || job.margin.count( ancestor( all[i].edges[k], level ) );
            ( keep ? rim : front.cells ).push_back( all[i] );
        }
        // Cells between two small parts first, those between large ones last: much of the front stays zero.
        std::stable_sort( front.cells.begin(), front.cells.end(), []( const RimCell& a, const RimCell& b ) {
            return meeting_level( a ) > meeting_level( b );
        } );
        front.inner = static_cast< int >( front.cells.size() );
        front.cells.insert( front.cells.end(), rim.begin(), rim.end() );
        const std::unordered_map< long, int > where = front.positions();
        for( size_t k = 0; k < names.size(); ++k )
            front.add_network( names[k], network( names[k], found ).cells, where );
    }

    // After the down pass only the networks of tiles and of their margins are still of use.
    void HarmonicTileSolver::drop_unused_networks()
    {
        std::vector< Key > used;
        std::vector< int > to;
        for( std::map< Key, std::vector< Key > >::const_iterator it = margin_.begin(); it != margin_.end(); ++it )
        {
            used.push_back( it->first );
            used.insert( used.end(), it->second.begin(), it->second.end() );
        }
        std::sort( used.begin(), used.end() );
        used.erase( std::unique( used.begin(), used.end() ), used.end() );
        for( size_t i = 0; i < used.size(); ++i )
            to.push_back( owner( used[i] ) );
        used = comm_.send( used, to );
        const std::set< Key > keep( used.begin(), used.end() );
        std::vector< std::uint64_t > dropped;
        for( Networks::iterator it = inner_.begin(); it != inner_.end(); )
        {
            if( keep.count( it->first ) )
            {
                ++it;
                continue;
            }
            if( it->second.spread ) dropped.push_back( it->first );
            it = inner_.erase( it );
        }
        dropped = comm_.gather( dropped );
        for( size_t i = 0; i < dropped.size(); ++i )
            spread_.erase( Name( BOX_NETWORK, dropped[i] ) );
    }

}  // namespace mimetic_tiles
}  // namespace moab

#endif
