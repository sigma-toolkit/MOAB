/** \file MimeticTileSolve.cpp
 * One column of HarmonicTileSolver: solve in its tile, truncation, exact divergence (see MimeticTileSolver.hpp).
 */
#include "MimeticTileColumns.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#include <cmath>
#include <deque>

namespace moab
{
namespace mimetic_tiles
{

    // Everything about one column while it is solved in a tile.
    struct HarmonicTileSolver::ColumnSolve
    {
        // A box on the way down: right-hand side r (boxes with a source only) and potential x of its cells.
        struct Visit
        {
            const Block* block;
            bool in_tile;
            std::vector< double > r, x;
            Visit() : block( NULL ), in_tile( false ) {}
        };
        struct FinestFirst
        {
            bool operator()( Key a, Key b ) const
            {
                const int la = level_of( a ), lb = level_of( b );
                return la != lb ? la > lb : a < b;
            }
        };
        // A cell with a right-hand side: r = A g - b, and b by itself.
        struct Source
        {
            long gid;
            Key leaf;
            double r, b, magnitude, x;
        };
        typedef std::map< Key, Visit, FinestFirst > Active;

        std::vector< Source > sources;
        const RawValue *raw, *raw_end;
        double threshold;  // relative
        Active active;
        std::deque< Visit > others;  // never moves its elements
        std::vector< KeptEntry > entries;
        double largest, largest_at_rim;
        double leftover, magnitude;  // of the right-hand side on closed components, and its size
        bool missing_box;
    };

    namespace
    {
        // Dot product over [from, to) in eight fixed lanes, so that the order of the sum does not depend on
        // the compiler's choices.
        double dot( const double* a, const double* b, int from, int to )
        {
            double lane[8] = { 0, 0, 0, 0, 0, 0, 0, 0 }, rest = 0.0;
            int j = from;
            for( ; j + 8 <= to; j += 8 )
                for( int k = 0; k < 8; ++k )
                    lane[k] += a[j + k] * b[j + k];
            for( ; j < to; ++j )
                rest += a[j] * b[j];
            return ( ( lane[0] + lane[4] ) + ( lane[1] + lane[5] ) ) +
                   ( ( lane[2] + lane[6] ) + ( lane[3] + lane[7] ) ) + rest;
        }

        // Pass right-hand side k on to the cells after it.
        void forward( const double* row, double* r, int k, int n )
        {
            const double value = r[k];
            for( int j = k + 1; j < n; ++j )
                r[j] += row[j] * value;
        }

        // Largest potential difference over a rim (and the ground), < 0 for a box without rim.
        double spread_of( const std::vector< double >& x, const std::vector< int >& at, int grounded )
        {
            if( at.empty() ) return -1.0;
            double low = grounded ? 0.0 : x[at[0]], high = low;
            for( size_t i = 0; i < at.size(); ++i )
            {
                low  = std::min( low, x[at[i]] );
                high = std::max( high, x[at[i]] );
            }
            return high - low;
        }

        // A column belongs to a unit flux through one source edge. If both cells of that edge lie inside one
        // target cell, its divergence is only the round-off left when +1 and -1 cancel, so a sum over a closed
        // component has to be compared with the unit flux and not with the column's own small numbers.
        const double UNIT_FLUX = 1.0;
    }  // namespace

    HarmonicTileSolver::Status HarmonicTileSolver::solve_column( const ColumnData& data,
                                                                 const ClosedTile* tile,
                                                                 const Column& column,
                                                                 std::set< Key >& missing,
                                                                 ColumnResult& result )
    {
        ColumnSolve solve;
        solve.raw            = data.raw.data() + column.raw_begin;
        solve.raw_end        = data.raw.data() + column.raw_end;
        solve.threshold      = options_.relative_truncation_tolerance;
        solve.largest        = 0.0;
        solve.largest_at_rim = 0.0;
        solve.missing_box    = false;
        solve.leftover = solve.magnitude = 0.0;
        double raw_squared               = 0.0;

        // Right-hand side by cell ID. Raw entries on edges without a constrained cell stay as they are.
        std::map< long, ColumnSolve::Source > sources;
        const auto source = [&]( const CellPlace& cell ) -> ColumnSolve::Source& {
            const ColumnSolve::Source empty = { cell.gid, cell.leaf, 0.0, 0.0, 0.0, 0.0 };
            return sources.insert( std::make_pair( cell.gid, empty ) ).first->second;
        };
        for( const RawValue* g = solve.raw; g != solve.raw_end; ++g )
        {
            raw_squared += g->value * g->value;
            for( int side = 0; side < 2; ++side )
            {
                const CellPlace& cell = side ? g->b : g->a;
                if( cell.gid < 0 ) continue;
                source( cell ).r += cell.sign * g->value;
                source( cell ).magnitude += std::fabs( g->value );
            }
            if( g->a.gid >= 0 ) continue;
            const KeptEntry e = { g->edge, g->value, -1, -1, 0.0 };
            solve.entries.push_back( e );
            solve.largest = std::max( solve.largest, std::fabs( g->value ) );
        }
        for( size_t i = column.div_begin; i < column.div_end; ++i )
        {
            ColumnSolve::Source& s = source( data.divergence[i].cell );
            s.r -= data.divergence[i].value;
            s.b += data.divergence[i].value;
            s.magnitude += std::fabs( data.divergence[i].value );
        }
        for( std::map< long, ColumnSolve::Source >::const_iterator it = sources.begin(); it != sources.end(); ++it )
            solve.sources.push_back( it->second );
        if( !solve.sources.empty() )
        {
            const bool fits = solve_in_tile( *tile, solve, missing );
            if( solve.missing_box ) return WAITS;
            if( !fits ) return TOO_SMALL;
            result.compatibility = solve.leftover;
            if( solve.leftover > options_.closed_sphere_tolerance * std::max( solve.magnitude, UNIT_FLUX ) )
            {
                fail( "The divergence of source edge " + std::to_string( column.id ) + " sums to " +
                      std::to_string( solve.leftover ) + " instead of 0 on a closed part of the target mesh" );
                return DONE;
            }
        }

        // ||w||^2 = ||g||^2 - ( r + 2 b )^T x, without visiting the skipped boxes.
        result.norm_squared = raw_squared;
        for( size_t i = 0; i < solve.sources.size(); ++i )
            result.norm_squared -= ( solve.sources[i].r + 2.0 * solve.sources[i].b ) * solve.sources[i].x;

        std::set< long > constrained;  // cells with a stored divergence keep all their edges
        for( size_t i = column.div_begin; i < column.div_end; ++i )
            constrained.insert( data.divergence[i].cell.gid );
        const double cut = solve.threshold * solve.largest;
        for( size_t i = 0; i < solve.entries.size(); ++i )
        {
            const KeptEntry& e = solve.entries[i];
            if( ( e.value != 0.0 && std::fabs( e.value ) >= cut ) || constrained.count( e.a ) ||
                constrained.count( e.b ) )
                result.entries.push_back( e );
        }
        std::sort( result.entries.begin(), result.entries.end(),
                   []( const KeptEntry& a, const KeptEntry& b ) { return a.edge < b.edge; } );
        finish_column( data, column, result );
        return DONE;
    }

    // Up from the leaves of the sources to the tile, exact solve there, then down again. Returns false if the
    // tile is too small for this column. solve.missing_box: a box must be fetched first.
    bool HarmonicTileSolver::solve_in_tile( const ClosedTile& tile, ColumnSolve& solve, std::set< Key >& missing ) const
    {
        typedef ColumnSolve::Visit Visit;
        const int margin = level_of( tile.box ) + 2;
        std::map< Key, const Part* > part_of;
        for( size_t i = 0; i < tile.parts.size(); ++i )
            part_of[tile.parts[i].box] = &tile.parts[i];

        // The leaves with an edge of a source cell are always visited. The first one holds the source.
        std::set< Key > leaves;
        std::vector< Key > leaf_of_source;
        for( size_t i = 0; i < solve.sources.size(); ++i )
        {
            const Block* b = find( solve.sources[i].leaf, missing );
            if( !b )
            {
                solve.missing_box = true;
                continue;
            }
            const size_t c = std::lower_bound( b->own.begin(), b->own.end(), solve.sources[i].gid ) - b->own.begin();
            leaves.insert( b->own_leaves.begin() + b->own_start[c], b->own_leaves.begin() + b->own_start[c + 1] );
            leaf_of_source.push_back( b->own_leaves[b->own_start[c]] );
        }
        if( solve.missing_box ) return false;
        for( std::set< Key >::const_iterator l = leaves.begin(); l != leaves.end(); ++l )
            if( !inside( *l, tile.box ) && !part_of.count( ancestor( *l, margin ) ) ) return false;
        for( std::set< Key >::const_iterator l = leaves.begin(); l != leaves.end(); ++l )
            for( Key box = *l; !solve.active.count( box ); box >>= 1 )
            {
                const Block* b = find( box, missing );
                if( !b )
                    solve.missing_box = true;
                else
                    solve.active[box].r.assign( b->inner + b->rim, 0.0 );
                solve.active[box].block = b;
                if( part_of.count( box ) ) break;
            }
        if( solve.missing_box ) return false;

        std::vector< std::pair< const Visit*, int > > source_at;
        for( size_t i = 0; i < solve.sources.size(); ++i )
        {
            Visit& v    = solve.active.at( leaf_of_source[i] );
            const int k = static_cast< int >(
                std::find( v.block->gids.begin(), v.block->gids.end(), solve.sources[i].gid ) - v.block->gids.begin() );
            v.r[k] += solve.sources[i].r;
            source_at.push_back( std::make_pair( &v, k ) );
        }

        // Where a visited box's rim sits in the system above it.
        const auto part = [&]( Key box ) -> const Part& {
            const std::map< Key, const Part* >::const_iterator it = part_of.find( box );
            if( it != part_of.end() ) return *it->second;
            const std::vector< Part >& children = solve.active.at( box >> 1 ).block->children;
            return children[0].box == box ? children[0] : children[1];
        };
        std::vector< double > r( tile.n, 0.0 ), x( tile.n, 0.0 );
        for( ColumnSolve::Active::iterator it = solve.active.begin(); it != solve.active.end(); ++it )
        {
            Visit& v       = it->second;
            const Block& b = *v.block;
            for( int k = 0; k < b.inner; ++k )
                if( v.r[k] != 0.0 && b.inverse[k] != 0.0 ) forward( b.row( k ), v.r.data(), k, b.inner + b.rim );
            std::vector< double >& above = part_of.count( it->first ) ? r : solve.active.at( it->first >> 1 ).r;
            const Part& p                = part( it->first );
            for( int i = 0; i < b.rim; ++i )
                above[p.at[i]] += v.r[b.inner + i];
        }
        for( int k = 0; k < tile.n; ++k )
            if( r[k] != 0.0 && tile.inverse[k] != 0.0 ) forward( tile.row( k ), r.data(), k, tile.n );
        for( int k = tile.n - 1; k >= 0; --k )
            if( tile.inverse[k] != 0.0 ) x[k] = r[k] * tile.inverse[k] + dot( tile.row( k ), x.data(), k + 1, tile.n );

        // What is left at the zero pivot of a closed component is the sum of its sources. More than round-off
        // there means that the divergence data of the component is inconsistent.
        for( int k = 0; k < tile.n; ++k )
            if( tile.inverse[k] == 0.0 ) solve.leftover = std::max( solve.leftover, std::fabs( r[k] ) );
        for( ColumnSolve::Active::const_iterator it = solve.active.begin(); it != solve.active.end(); ++it )
            for( int k = 0; k < it->second.block->inner; ++k )
                if( it->second.block->inverse[k] == 0.0 )
                    solve.leftover = std::max( solve.leftover, std::fabs( it->second.r[k] ) );
        for( size_t i = 0; i < solve.sources.size(); ++i )
            solve.magnitude += solve.sources[i].magnitude;

        // Down through the boxes with a source.
        std::vector< Visit* > visited;
        const auto load = [&]( Visit& v, const std::vector< double >& above, const Part& p ) {
            v.in_tile = inside( p.box, tile.box );
            v.x.assign( v.block->inner + v.block->rim, 0.0 );
            for( int i = 0; i < v.block->rim; ++i )
                v.x[v.block->inner + i] = above[p.at[i]];
        };
        const auto descend = [&]( Visit& v ) {
            const Block& b = *v.block;
            const int n    = b.inner + b.rim;
            for( int k = b.inner - 1; k >= 0; --k )
            {
                if( b.inverse[k] == 0.0 ) continue;
                v.x[k] = dot( b.row( k ), v.x.data(), k + 1, n );
                if( !v.r.empty() ) v.x[k] += v.r[k] * b.inverse[k];
            }
            double largest = 0.0;
            for( size_t i = 0; i < b.edges.size(); ++i )
            {
                const LeafEdge& e = b.edges[i];
                const RawValue* g =
                    std::lower_bound( solve.raw, solve.raw_end, e.gid,
                                      []( const RawValue& value, long gid ) { return value.edge < gid; } );
                const double drop = e.b < 0 ? v.x[e.a] : v.x[e.a] - v.x[e.b];
                const double w    = ( g != solve.raw_end && g->edge == e.gid ? g->value : 0.0 ) - e.sign_a * drop;
                if( w == 0.0 && v.r.empty() ) continue;
                const KeptEntry entry = { e.gid, w, b.gids[e.a], e.b < 0 ? -1 : b.gids[e.b], e.sign_a };
                solve.entries.push_back( entry );
                largest = std::max( largest, std::fabs( w ) );
            }
            solve.largest = std::max( solve.largest, largest );
            if( v.in_tile || largest <= solve.largest_at_rim ) return;
            for( int i = b.inner; i < n; ++i )
                if( std::binary_search( tile.rim.begin(), tile.rim.end(), b.gids[i] ) )
                {
                    solve.largest_at_rim = largest;
                    return;
                }
        };
        for( ColumnSolve::Active::reverse_iterator it = solve.active.rbegin(); it != solve.active.rend(); ++it )
        {
            load( it->second, part_of.count( it->first ) ? x : solve.active.at( it->first >> 1 ).x, part( it->first ) );
            descend( it->second );
            visited.push_back( &it->second );
        }
        for( size_t i = 0; i < solve.sources.size(); ++i )
            solve.sources[i].x = source_at[i].first->x[source_at[i].second];

        // Every other box that could hold an entry to keep. solve.others must not move, since visited points into it.
        const double safe = 0.5 * ( 1.0 - 1.0e-8 );
        const auto look   = [&]( const std::vector< double >& above, const Part& p ) {
            if( solve.active.count( p.box ) || p.at.empty() ||
                spread_of( above, p.at, p.grounded ) < safe * solve.threshold * solve.largest )
                return;
            const Block* b = find( p.box, missing );
            if( !b )
            {
                solve.missing_box = true;
                return;
            }
            solve.others.push_back( Visit() );
            solve.others.back().block = b;
            load( solve.others.back(), above, p );
            descend( solve.others.back() );
            visited.push_back( &solve.others.back() );
        };
        for( size_t i = 0; i < tile.parts.size(); ++i )
            look( x, tile.parts[i] );
        for( size_t i = 0; i < visited.size(); ++i )
        {
            const Visit& v = *visited[i];
            for( size_t k = 0; k < v.block->children.size(); ++k )
                look( v.x, v.block->children[k] );
        }
        if( solve.missing_box ) return false;
        return tile.rim.empty() || solve.largest_at_rim < 0.5 * solve.threshold * solve.largest;
    }

    // Exact divergence on the kept entries again, and the column's diagnostics.
    bool HarmonicTileSolver::finish_column( const ColumnData& data, const Column& column, ColumnResult& result )
    {
        std::vector< long > cells;
        for( size_t i = 0; i < result.entries.size(); ++i )
        {
            if( result.entries[i].a >= 0 ) cells.push_back( result.entries[i].a );
            if( result.entries[i].b >= 0 ) cells.push_back( result.entries[i].b );
        }
        std::sort( cells.begin(), cells.end() );
        cells.erase( std::unique( cells.begin(), cells.end() ), cells.end() );
        const auto row = [&]( long gid ) {
            return static_cast< int >( std::lower_bound( cells.begin(), cells.end(), gid ) - cells.begin() );
        };
        const Eigen::Index num_cells = static_cast< Eigen::Index >( cells.size() );
        const Eigen::Index num_edges = static_cast< Eigen::Index >( result.entries.size() );
        Eigen::VectorXd b            = Eigen::VectorXd::Zero( num_cells ), w( num_edges );
        double magnitude = 0.0, kept_squared = 0.0;
        for( size_t i = column.div_begin; i < column.div_end; ++i )
        {
            b( row( data.divergence[i].cell.gid ) ) = data.divergence[i].value;
            magnitude += std::fabs( data.divergence[i].value );
        }
        std::vector< Eigen::Triplet< double > > incidence;
        for( Eigen::Index i = 0; i < num_edges; ++i )
        {
            const KeptEntry& e = result.entries[static_cast< size_t >( i )];
            w( i )             = e.value;
            kept_squared += e.value * e.value;
            const int edge = static_cast< int >( i );
            if( e.a >= 0 ) incidence.push_back( Eigen::Triplet< double >( row( e.a ), edge, e.sign_a ) );
            if( e.b >= 0 ) incidence.push_back( Eigen::Triplet< double >( row( e.b ), edge, -e.sign_a ) );
        }
        Eigen::SparseMatrix< double, Eigen::RowMajor > A( num_cells, num_edges );
        A.setFromTriplets( incidence.begin(), incidence.end() );
        if( options_.relative_truncation_tolerance == 0.0 )
        {
            result.residual = num_cells > 0 ? ( A * w - b ).cwiseAbs().maxCoeff() : 0.0;
            return true;
        }
        PatchReprojection patch;
        if( MB_SUCCESS !=
            reproject_patch( A, std::max( magnitude, UNIT_FLUX ), options_.closed_sphere_tolerance, b, w, patch ) )
        {
            fail( "Failed to restore the divergence of the truncated column of source edge " +
                  std::to_string( column.id ) );
            return false;
        }
        for( Eigen::Index i = 0; i < num_edges; ++i )
            result.entries[static_cast< size_t >( i )].value = w( i );
        result.compatibility = std::max( result.compatibility, patch.compatibility );
        result.residual      = std::max( patch.residual, patch.offset );
        if( result.norm_squared > 0.0 )
        {
            result.drop = std::sqrt( std::max( 0.0, result.norm_squared - kept_squared ) / result.norm_squared );
            result.reprojection = patch.correction_norm / std::sqrt( result.norm_squared );
        }
        return true;
    }

}  // namespace mimetic_tiles
}  // namespace moab

#endif
