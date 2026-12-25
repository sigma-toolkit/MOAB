/** \file MimeticTileColumns.hpp
 * Working data of HarmonicTileSolver's columns (internal, see MimeticTileSolver.hpp).
 */
#ifndef MOAB_MIMETIC_TILE_COLUMNS_HPP
#define MOAB_MIMETIC_TILE_COLUMNS_HPP

#include "MimeticTileSolver.hpp"

#ifdef MOAB_HAVE_EIGEN3

// Members are used in the MimeticTile sources, which cppcheck does not see from this header.
// cppcheck-suppress-begin unusedStructMember
namespace moab
{
namespace mimetic_tiles
{
    // The raw map and divergence entries of this rank's columns, by column, then by row ID.
    struct HarmonicTileSolver::ColumnData
    {
        std::vector< RawValue > raw;
        std::vector< DivergenceValue > divergence;
    };

    // One column: its part of ColumnData, the tile it is solved in, and its first cell's key.
    struct HarmonicTileSolver::Column
    {
        long id;
        Key tile, key;
        size_t raw_begin, raw_end, div_begin, div_end;
    };
}  // namespace mimetic_tiles
}  // namespace moab
// cppcheck-suppress-end unusedStructMember

#endif
#endif
