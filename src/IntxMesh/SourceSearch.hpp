/*
 * SourceSearch.hpp
 *
 * Private to the intersection code: finds the source cells near each target cell in linear time.
 */
#ifndef MOAB_SOURCE_SEARCH_HPP
#define MOAB_SOURCE_SEARCH_HPP

#include "moab/CartVect.hpp"
#include "moab/Interface.hpp"
#include "moab/Range.hpp"

#include <cstddef>
#include <vector>

namespace moab
{

// A box that holds all of a cell, also where a cell on a sphere bulges out of the box of its corners
struct CellBox
{
    CartVect low, high;
    double angle;  // from the center to the farthest corner, seen from the center of the sphere

    double size() const;
    bool meets( const CellBox& other ) const;
};

/** Table of regular bins, which lists source cells by position.
 *
 * Bins are at least as large as the boxes that they list, so a box is in 8 bins at most. Two boxes that
 * meet have a point in common, and so a bin, which makes the search complete. It uses neither neighbors
 * nor other target cells, so holes and pieces of a partitioned mesh make no difference.
 *
 * Meshes of variable resolution need bins of several sizes, each twice the one before. A source cell is
 * listed at its own size, for the smaller target cells, and at the size of every group of larger target
 * cells. Building takes O( cells ), and a target cell reads O( 1 ) bins of each size, unless the cells
 * are extremely long and thin. */
class CellGrid
{
  public:
    // `use` selects the source cells to list, all if it is empty
    void build( const std::vector< CellBox >& sources,
                const std::vector< char >& use,
                const std::vector< CellBox >& targets );

    // Calls visit( source ) for all listed cells whose box meets `box`, some more than once and others too.
    template < class Visit >
    void near( const CellBox& box, Visit visit ) const;

  private:
    enum List
    {
        SAME_SIZE,  // cells of the size of the bin
        UP_TO_SIZE  // these and all smaller ones
    };
    int level( const CellBox& box ) const;
    template < class Visit >
    void for_bins( const CellBox& box, int l, List list, Visit visit ) const;
    template < class Visit >
    void for_listing_bins( const CellBox& box, Visit visit ) const;

    double smallest    = 0.;                         // size of the bins of level 0
    int smallestTarget = 0;                          // lowest level with a target cell
    std::vector< char > sourceLevels, targetLevels;  // levels that have cells
    std::vector< size_t > start;                     // where the list of each bin starts in `listed`
    std::vector< unsigned > listed;
};

/** Finds all source cells that overlap or touch a target cell, with one of two methods.
 *
 * GRID reads a CellGrid of all source cells for every target cell.
 *
 * FRONT advances over the target cells from neighbor to neighbor, and inside of a target cell over the
 * source cells from neighbor to neighbor. That alone misses parts that are cut off by a hole in the
 * source. The cells near a target cell form groups that are connected by shared corners. A group without
 * a cell at the boundary of the source has no end inside of the target cell, so it covers all of it, and
 * includes a cell at the corner shared with the target cell before. All other groups have a cell at the
 * boundary. So the source cells at the boundary, found with a CellGrid of these cells alone, are the only
 * other starts that are needed. */
class SourceSearch
{
  public:
    enum Method
    {
        FRONT,
        GRID
    };
    ErrorCode build( Interface* mb, const Range& sources, const Range& targets, double tolerance, Method method );

    // Source cells whose box meets that of target cell number `target`, in the order of their handles. FRONT
    // leaves out some that don't touch the target cell. Returns true if the cells are so large that the
    // gnomonic projection of a source cell can fail.
    bool near( size_t target, Range& cells );

  private:
    // Corners of the cells of a mesh, and cells at each corner
    struct Neighbors
    {
        std::vector< size_t > firstCorner, firstCell;
        std::vector< size_t > corners;
        std::vector< unsigned > cells;
        std::vector< size_t > lastRound;  // for each corner

        ErrorCode build( Interface* mb, const Range& elements );
        // Marks the cells that have a corner on an edge that does not belong to exactly two cells.
        void find_boundary( std::vector< char >& atBoundary ) const;
        // Calls visit( neighbor ) for the cells at each corner of `cell`, once for a corner in each round
        template < class Visit >
        void for_neighbors( size_t cell, size_t round, Visit visit );
    };
    void take( unsigned source, size_t target );  // into `found`, if it is new and the boxes meet
    void look_up( const CellGrid& grid, size_t target );
    ErrorCode advance_front( Interface* mb, const Range& sources, const Range& targets );

    Method searchMethod = GRID;
    std::vector< EntityHandle > handles;  // of the source cells; below, a source cell is its position here
    std::vector< CellBox > sourceBoxes, targetBoxes;
    CellGrid grid;                   // of all source cells
    std::vector< size_t > lastSeen;  // last target cell that looked at this source cell
    std::vector< unsigned > found;
    std::vector< size_t > firstFound, endFound;  // result of FRONT for each target cell, in allFound
    std::vector< unsigned > allFound;
};

}  // namespace moab
#endif
