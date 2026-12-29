/*
 * SourceSearch.cpp
 */
#include "SourceSearch.hpp"
#include "moab/CartVect.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace moab
{
namespace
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

// Both methods of SourceSearch
class BoxSearch : public SourceSearch
{
  public:
    ErrorCode build( Interface* mb, const Range& sources, const Range& targets, double tolerance, Method method );
    bool near( size_t target, Range& cells ) override;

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

double CellBox::size() const
{
    const CartVect d = high - low;
    return std::max( d[0], std::max( d[1], d[2] ) );
}

bool CellBox::meets( const CellBox& other ) const
{
    for( int k = 0; k < 3; k++ )
        if( low[k] > other.high[k] || other.low[k] > high[k] ) return false;
    return true;
}

ErrorCode measure( Interface* mb, const Range& cells, double tolerance, std::vector< CellBox >& boxes )
{
    boxes.reserve( cells.size() );
    std::vector< CartVect > corners;
    for( Range::const_iterator it = cells.begin(); it != cells.end(); ++it )
    {
        const EntityHandle* conn = nullptr;
        int nnodes               = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( *it, conn, nnodes ), "can't get connectivity" );
        corners.resize( nnodes );
        MB_CHK_SET_ERR( mb->get_coords( conn, nnodes, corners[0].array() ), "can't get coordinates" );

        CellBox box = { corners[0], corners[0], 0. };
        CartVect center( 0. );
        for( int j = 0; j < nnodes; j++ )
        {
            center += corners[j];
            for( int k = 0; k < 3; k++ )
            {
                box.low[k]  = std::min( box.low[k], corners[j][k] );
                box.high[k] = std::max( box.high[k], corners[j][k] );
            }
        }
        center /= nnodes;
        // On a sphere of radius R the cell is within the angle r of its center, so that it rises above
        // its flat corners by at most R * ( 1 - cos( r ) ). In a plane the margin is not needed, and
        // the distance to the corners keeps it small.
        const double distance = center.length();
        double bulge = 0., flat = 0., radius = 0.;
        for( int j = 0; j < nnodes; j++ )
        {
            radius = std::max( radius, corners[j].length() );
            flat   = std::max( flat, ( corners[j] - center ).length() );
            if( distance > 0. ) bulge = std::max( bulge, corners[j].length() - center % corners[j] / distance );
        }
        if( radius > 0. ) box.angle = std::acos( 1. - std::min( 1., bulge / radius ) );
        const double margin = std::min( bulge, flat ) + tolerance;
        for( int k = 0; k < 3; k++ )
        {
            box.low[k] -= margin;
            box.high[k] += margin;
        }
        boxes.push_back( box );
    }
    return MB_SUCCESS;
}

int CellGrid::level( const CellBox& box ) const
{
    int l = 0;
    for( double bin = smallest; bin < box.size(); bin *= 2. )
        l++;
    return l;
}

// Calls visit( bin ) for the bins of a level that the box touches. Bins share a table of limited size,
// and those that collide only cost a few more comparisons of boxes.
template < class Visit >
void CellGrid::for_bins( const CellBox& box, int l, List list, Visit visit ) const
{
    const double scale = 1. / std::ldexp( smallest, l );
    long from[3], to[3];
    for( int k = 0; k < 3; k++ )
    {
        from[k] = (long)std::floor( box.low[k] * scale );
        to[k]   = (long)std::floor( box.high[k] * scale );
    }
    for( long i = from[0]; i <= to[0]; i++ )
        for( long j = from[1]; j <= to[1]; j++ )
            for( long k = from[2]; k <= to[2]; k++ )
            {
                std::uint64_t h = (std::uint64_t)i * 0x9E3779B97F4A7C15ull ^ (std::uint64_t)j * 0xC2B2AE3D27D4EB4Full ^
                                  (std::uint64_t)k * 0x165667B19E3779F9ull ^
                                  (std::uint64_t)( 2 * l + list + 1 ) * 0xD6E8FEB86659FD93ull;
                h = ( h ^ ( h >> 32 ) ) * 0xD6E8FEB86659FD93ull;
                visit( (size_t)( h ^ ( h >> 32 ) ) & ( start.size() - 2 ) );
            }
}

// Calls visit( bin ) for every bin that lists this source cell.
template < class Visit >
void CellGrid::for_listing_bins( const CellBox& box, Visit visit ) const
{
    const int own = level( box );
    if( own > smallestTarget ) for_bins( box, own, SAME_SIZE, visit );
    for( size_t l = own; l < targetLevels.size(); l++ )
        if( targetLevels[l] ) for_bins( box, (int)l, UP_TO_SIZE, visit );
}

void CellGrid::build( const std::vector< CellBox >& sources,
                      const std::vector< char >& use,
                      const std::vector< CellBox >& targets )
{
    double largest = 0.;
    smallest       = std::numeric_limits< double >::max();
    size_t number  = 0;
    for( size_t i = 0; i < sources.size(); i++ )
    {
        if( !use.empty() && !use[i] ) continue;
        number++;
        smallest = std::min( smallest, sources[i].size() );
        largest  = std::max( largest, sources[i].size() );
    }
    for( size_t i = 0; i < targets.size(); i++ )
    {
        smallest = std::min( smallest, targets[i].size() );
        largest  = std::max( largest, targets[i].size() );
    }
    // a few degenerate cells must not add many levels
    smallest = largest > 0. ? std::max( smallest, 1.e-6 * largest ) : 1.;

    const CellBox all = { CartVect( 0. ), CartVect( largest ), 0. };
    sourceLevels.assign( level( all ) + 1, 0 );
    targetLevels.assign( level( all ) + 1, 0 );
    smallestTarget = level( all );
    for( size_t i = 0; i < sources.size(); i++ )
        if( use.empty() || use[i] ) sourceLevels[level( sources[i] )] = 1;
    for( size_t i = 0; i < targets.size(); i++ )
    {
        const int l     = level( targets[i] );
        targetLevels[l] = 1;
        smallestTarget  = std::min( smallestTarget, l );
    }

    // count the cells of each bin, then list them
    size_t bins = 2;
    while( bins < 2 * number )
        bins *= 2;
    start.assign( bins + 1, 0 );
    for( size_t i = 0; i < sources.size(); i++ )
        if( use.empty() || use[i] ) for_listing_bins( sources[i], [&]( size_t bin ) { start[bin + 1]++; } );
    for( size_t bin = 0; bin < bins; bin++ )
        start[bin + 1] += start[bin];
    listed.resize( start[bins] );
    std::vector< size_t > next( start.begin(), start.end() - 1 );
    for( size_t i = 0; i < sources.size(); i++ )
        if( use.empty() || use[i] )
            for_listing_bins( sources[i], [&]( size_t bin ) { listed[next[bin]++] = (unsigned)i; } );
}

template < class Visit >
void CellGrid::near( const CellBox& box, Visit visit ) const
{
    auto read = [&]( size_t bin ) {
        for( size_t i = start[bin]; i < start[bin + 1]; i++ )
            visit( listed[i] );
    };
    const int own = level( box );
    for_bins( box, own, UP_TO_SIZE, read );
    for( size_t l = own + 1; l < sourceLevels.size(); l++ )
        if( sourceLevels[l] ) for_bins( box, (int)l, SAME_SIZE, read );
}

ErrorCode BoxSearch::Neighbors::build( Interface* mb, const Range& elements )
{
    EntityHandle lowest = std::numeric_limits< EntityHandle >::max(), highest = 0;
    firstCorner.assign( 1, 0 );
    for( Range::const_iterator it = elements.begin(); it != elements.end(); ++it )
    {
        const EntityHandle* conn = nullptr;
        int nnodes               = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( *it, conn, nnodes ), "can't get connectivity" );
        for( int j = 0; j < nnodes; j++ )
        {
            // padded polygons repeat a corner
            if( conn[j] == conn[( j + 1 ) % nnodes] ) continue;
            lowest  = std::min( lowest, conn[j] );
            highest = std::max( highest, conn[j] );
            corners.push_back( conn[j] );
        }
        firstCorner.push_back( corners.size() );
    }
    for( size_t i = 0; i < corners.size(); i++ )
        corners[i] -= lowest;

    firstCell.assign( corners.empty() ? 1 : highest - lowest + 2, 0 );
    for( size_t i = 0; i < corners.size(); i++ )
        firstCell[corners[i] + 1]++;
    for( size_t v = 0; v + 1 < firstCell.size(); v++ )
        firstCell[v + 1] += firstCell[v];
    lastRound.assign( firstCell.size(), std::numeric_limits< size_t >::max() );
    cells.resize( corners.size() );
    std::vector< size_t > next( firstCell.begin(), firstCell.end() - 1 );
    for( size_t c = 0; c + 1 < firstCorner.size(); c++ )
        for( size_t i = firstCorner[c]; i < firstCorner[c + 1]; i++ )
            cells[next[corners[i]]++] = (unsigned)c;
    return MB_SUCCESS;
}

template < class Visit >
void BoxSearch::Neighbors::for_neighbors( size_t cell, size_t round, Visit visit )
{
    for( size_t i = firstCorner[cell]; i < firstCorner[cell + 1]; i++ )
    {
        if( lastRound[corners[i]] == round ) continue;
        lastRound[corners[i]] = round;
        for( size_t j = firstCell[corners[i]]; j < firstCell[corners[i] + 1]; j++ )
            visit( cells[j] );
    }
}

void BoxSearch::Neighbors::find_boundary( std::vector< char >& atBoundary ) const
{
    const size_t number = firstCorner.size() - 1;
    std::vector< char > onBoundary( firstCell.size(), 0 );
    for( size_t c = 0; c < number; c++ )
        for( size_t i = firstCorner[c]; i < firstCorner[c + 1]; i++ )
        {
            size_t a = corners[i], b = corners[i + 1 < firstCorner[c + 1] ? i + 1 : firstCorner[c]];
            // hundreds of cells can share one of them, at a pole of a latitude longitude mesh
            if( firstCell[a + 1] - firstCell[a] > firstCell[b + 1] - firstCell[b] ) std::swap( a, b );
            int sharing = 0;
            for( size_t j = firstCell[a]; j < firstCell[a + 1]; j++ )
                sharing += std::count( corners.begin() + firstCorner[cells[j]],
                                       corners.begin() + firstCorner[cells[j] + 1], b );
            if( sharing != 2 ) onBoundary[a] = onBoundary[b] = 1;
        }
    atBoundary.assign( number, 0 );
    for( size_t c = 0; c < number; c++ )
        for( size_t i = firstCorner[c]; i < firstCorner[c + 1]; i++ )
            if( onBoundary[corners[i]] ) atBoundary[c] = 1;
}

void BoxSearch::take( unsigned source, size_t target )
{
    if( lastSeen[source] == target ) return;
    lastSeen[source] = target;
    if( sourceBoxes[source].meets( targetBoxes[target] ) ) found.push_back( source );
}

void BoxSearch::look_up( const CellGrid& table, size_t target )
{
    table.near( targetBoxes[target], [&]( unsigned source ) { take( source, target ); } );
}

ErrorCode BoxSearch::advance_front( Interface* mb, const Range& sources, const Range& targets )
{
    Neighbors source, target;
    MB_CHK_ERR( source.build( mb, sources ) );
    MB_CHK_ERR( target.build( mb, targets ) );
    std::vector< char > atBoundary;
    source.find_boundary( atBoundary );
    CellGrid boundary;
    const bool hasBoundary = std::count( atBoundary.begin(), atBoundary.end(), 1 ) > 0;
    if( hasBoundary ) boundary.build( sourceBoxes, atBoundary, targetBoxes );

    firstFound.assign( targetBoxes.size(), 0 );
    endFound.assign( targetBoxes.size(), 0 );
    std::vector< char > reached( targetBoxes.size(), 0 );
    std::vector< size_t > front, before;  // target cells, and the one from which each was reached
    int starts = 0;
    for( size_t first = 0; first < targetBoxes.size(); first++ )
    {
        if( reached[first] ) continue;
        reached[first] = 1;
        front.assign( 1, first );
        before.assign( 1, first );
        for( size_t i = 0; i < front.size(); i++ )
        {
            const size_t t = front[i];
            found.clear();
            if( t == first )
            {
                // Each connected part of the target needs one start. A few of them can look at all source
                // cells. Many parts, as with a scattered partition, need the table.
                const int few = 8;
                if( starts < few )
                    for( size_t s = 0; s < sourceBoxes.size(); s++ )
                        take( (unsigned)s, t );
                else
                {
                    if( starts == few ) grid.build( sourceBoxes, std::vector< char >(), targetBoxes );
                    look_up( grid, t );
                }
                starts++;
            }
            else
            {
                for( size_t j = firstFound[before[i]]; j < endFound[before[i]]; j++ )
                    take( allFound[j], t );
                if( hasBoundary ) look_up( boundary, t );
                for( size_t j = 0; j < found.size(); j++ )
                    source.for_neighbors( found[j], t, [&]( unsigned s ) { take( s, t ); } );
            }
            std::sort( found.begin(), found.end() );
            firstFound[t] = allFound.size();
            allFound.insert( allFound.end(), found.begin(), found.end() );
            endFound[t] = allFound.size();

            target.for_neighbors( t, 0, [&]( unsigned neighbor ) {
                if( reached[neighbor] ) return;
                reached[neighbor] = 1;
                front.push_back( neighbor );
                before.push_back( t );
            } );
        }
    }
    return MB_SUCCESS;
}

ErrorCode BoxSearch::build( Interface* mb,
                               const Range& sources,
                               const Range& targets,
                               double tolerance,
                               Method method )
{
    searchMethod = method;
    handles.assign( sources.begin(), sources.end() );
    MB_CHK_ERR( measure( mb, sources, tolerance, sourceBoxes ) );
    MB_CHK_ERR( measure( mb, targets, tolerance, targetBoxes ) );
    lastSeen.assign( sourceBoxes.size(), targetBoxes.size() );
    if( FRONT == method ) return advance_front( mb, sources, targets );
    grid.build( sourceBoxes, std::vector< char >(), targetBoxes );
    return MB_SUCCESS;
}

bool BoxSearch::near( size_t target, Range& cells )
{
    if( GRID == searchMethod )
    {
        found.clear();
        look_up( grid, target );
        std::sort( found.begin(), found.end() );
    }
    else
        found.assign( allFound.begin() + firstFound[target], allFound.begin() + endFound[target] );

    double angle = 0.;
    for( size_t i = 0; i < found.size(); i++ )
    {
        cells.insert( cells.end(), handles[found[i]] );
        angle = std::max( angle, sourceBoxes[found[i]].angle );
    }
    // The center of the target cell is at most 54.7 degrees from the center of its gnomonic plane, and
    // source corners have to stay below 90 degrees.
    return targetBoxes[target].angle + 2. * angle > 0.61;  // 35 degrees
}

}  // namespace

ErrorCode SourceSearch::create( Interface* mb,
                                const Range& sources,
                                const Range& targets,
                                double tolerance,
                                Method method,
                                std::unique_ptr< SourceSearch >& search )
{
    std::unique_ptr< BoxSearch > created( new BoxSearch );
    MB_CHK_ERR( created->build( mb, sources, targets, tolerance, method ) );
    search = std::move( created );
    return MB_SUCCESS;
}

}  // namespace moab
