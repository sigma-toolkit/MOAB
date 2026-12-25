/** \file MimeticTileTree.hpp
 * Working data of HarmonicTileSolver's setup (internal, see MimeticTileSolver.hpp).
 */
#ifndef MOAB_MIMETIC_TILE_TREE_HPP
#define MOAB_MIMETIC_TILE_TREE_HPP

#include "MimeticTileSolver.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>

// Members are used in the MimeticTile sources, which cppcheck does not see from this header.
// cppcheck-suppress-begin unusedStructMember
namespace moab
{
namespace mimetic_tiles
{
    struct HarmonicTileSolver::LeafCells
    {
        struct Edge
        {
            Key leaf;
            long gid, a, b;
            double sign_a;
        };
        std::vector< RimCell > cells;  // with an edge in the leaf
        std::vector< RimCell > own;    // with their key in the leaf
        std::vector< Edge > edges;
    };

    // A dense system to assemble and eliminate: its cells, the first `inner` of which are eliminated,
    // and the networks it is the sum of.
    struct HarmonicTileSolver::Front
    {
        Key box;
        int inner;
        std::vector< RimCell > cells;
        std::vector< Name > networks;
        std::vector< std::vector< int > > at;
        Network edges;  // the mesh edges of a leaf
        Front() : box( 0 ), inner( 0 ) {}
        int size() const
        {
            return static_cast< int >( cells.size() );
        }
        std::unordered_map< long, int > positions() const
        {
            std::unordered_map< long, int > at_cell;
            for( size_t i = 0; i < cells.size(); ++i )
                at_cell[cells[i].gid] = static_cast< int >( i );
            return at_cell;
        }
        void add_network( const Name& name,
                          const std::vector< RimCell >& rim,
                          const std::unordered_map< long, int >& where )
        {
            networks.push_back( name );
            at.push_back( std::vector< int >() );
            for( size_t i = 0; i < rim.size(); ++i )
                at.back().push_back( where.at( rim[i].gid ) );
        }
    };

    // A tile whose outside network is to be found from its parent's.
    struct HarmonicTileSolver::TileJob
    {
        Key box, sibling;
        std::vector< Key > parent_margin;
        std::set< Key > margin;
        std::vector< Key > parts;  // the boxes between the tile with margin and the parent with margin
    };
    inline void unique_rim( std::vector< RimCell >& cells )
    {
        std::sort( cells.begin(), cells.end(), rim_less );
        cells.erase( std::unique( cells.begin(), cells.end(), rim_same ), cells.end() );
    }
}  // namespace mimetic_tiles
}  // namespace moab
// cppcheck-suppress-end unusedStructMember

#endif
#endif
