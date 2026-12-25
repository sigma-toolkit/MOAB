/*
 * SourceSearch.hpp
 *
 * Private to the intersection code: finds the source cells near each target cell in linear time.
 */
#ifndef MOAB_SOURCE_SEARCH_HPP
#define MOAB_SOURCE_SEARCH_HPP

#include "moab/Interface.hpp"
#include "moab/Range.hpp"

#include <cstddef>
#include <memory>

namespace moab
{

/** Finds all source cells that overlap or touch a target cell, with one of two methods.
 *
 * GRID reads a table of all source cells for every target cell.
 *
 * FRONT advances over the target cells from neighbor to neighbor, and inside of a target cell over the
 * source cells from neighbor to neighbor. That alone misses parts that are cut off by a hole in the
 * source. The cells near a target cell form groups that are connected by shared corners. A group without
 * a cell at the boundary of the source has no end inside of the target cell, so it covers all of it, and
 * includes a cell at the corner shared with the target cell before. All other groups have a cell at the
 * boundary. So the source cells at the boundary, found with a table of these cells alone, are the only
 * other starts that are needed. */
class SourceSearch
{
  public:
    enum Method
    {
        FRONT,
        GRID
    };
    static ErrorCode create( Interface* mb,
                             const Range& sources,
                             const Range& targets,
                             double tolerance,
                             Method method,
                             std::unique_ptr< SourceSearch >& search );
    virtual ~SourceSearch() = default;

    // Source cells whose box meets that of target cell number `target`, in the order of their handles. FRONT
    // leaves out some that don't touch the target cell. Returns true if the cells are so large that the
    // gnomonic projection of a source cell can fail.
    virtual bool near( size_t target, Range& cells ) = 0;
};

}  // namespace moab
#endif
