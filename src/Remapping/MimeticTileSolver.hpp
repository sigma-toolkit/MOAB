/** \file MimeticTileSolver.hpp
 * Exact H(div) projection of the mimetic edge map without a full factor on any rank (internal header).
 *
 * Every source-edge column of the map is w = g - A^T K^+ ( A g - b ), with K = A A^T the graph
 * Laplacian of the target cells (see MimeticEdgeMap.hpp). HarmonicTileSolver evaluates it exactly:
 *
 * - Tree. Every target cell has a key: from its center (cube face, then the bits of two angles in
 *   turn), or from its ID if there are no centers. A box is a key prefix, split until it holds at
 *   most `leaf_cells` cells. A mesh edge belongs to the leaf of its cell with the smaller key.
 * - Up pass. Each box T eliminates the cells that have all their edges in it and keeps S(T), the
 *   dense network its other cells (its rim) see through the box.
 * - Down pass. T+ is a tile T with the boxes two levels finer around it. X(T+) is the network that
 *   the rim of T+ sees through the rest of the mesh. It follows from X of the parent and the S of
 *   the boxes in between.
 * - Columns. S of T, S of its margin and X(T+) together are the exact system for any source in T.
 *   Each column is solved in the tile of its first cell, then followed down into the boxes that
 *   can hold an entry above the truncation threshold.
 *
 * Without a source, the potential of a cell is a weighted mean of its neighbors'. So no edge in a
 * box carries more than the spread of the potential over the box's rim, and boxes where that is
 * below the threshold can be skipped. A column whose entries next to the rim of T+ are not below
 * half the threshold is solved again in the parent tile.
 *
 * All pivots are sums of nonnegative couplings and nothing is subtracted, so the zero pivot of a
 * closed mesh is an exact zero. The order of all operations follows from the mesh alone. Ranks and
 * threads only decide where a box, a row or a column is computed, never how, so the result has the
 * same bits on any number of ranks.
 */
#ifndef MOAB_MIMETIC_TILE_SOLVER_HPP
#define MOAB_MIMETIC_TILE_SOLVER_HPP

#include "moab/Remapping/MimeticEdgeMap.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Members are used in the MimeticTile sources, which cppcheck does not see from this header.
// cppcheck-suppress-begin unusedStructMember
namespace moab
{

/** Outcome of `reproject_patch`. */
struct PatchReprojection
{
    double correction_norm;  ///< ||A_S^T mu||
    double compatibility;    ///< largest divergence sum over a closed component before centering
    double offset;           ///< largest constant subtracted from a closed component
    double residual;         ///< max |A_S w - b|
    PatchReprojection() : correction_norm( 0.0 ), compatibility( 0.0 ), offset( 0.0 ), residual( 0.0 ) {}
};

/** Correct the kept entries `w` of one truncated column so that `A_S w = b` again on the cells of its
 * patch, with the smallest change. `magnitude` is the column's stored sum |b|. */
ErrorCode reproject_patch( const Eigen::SparseMatrix< double, Eigen::RowMajor >& A_S,
                           double magnitude,
                           double closed_sphere_tolerance,
                           Eigen::VectorXd& b,
                           Eigen::VectorXd& w,
                           PatchReprojection& result );

namespace mimetic_tiles
{
    typedef std::uint64_t Key;

    inline int level_of( Key box )
    {
        int level = 0;
        for( int step = 32; step; step /= 2 )
            if( box >> step )
            {
                box >>= step;
                level += step;
            }
        return level;
    }
    /** The box of level `level` that holds a 63 bit cell key: a leading 1, then the key's first bits. */
    inline Key box_of( Key key, int level )
    {
        return ( Key( 1 ) << level ) | ( level ? key >> ( 63 - level ) : 0 );
    }
    inline Key ancestor( Key box, int level )
    {
        const int l = level_of( box );
        return l <= level ? box : box >> ( l - level );
    }
    inline bool inside( Key box, Key outer )
    {
        const int l = level_of( box ), o = level_of( outer );
        return l >= o && ( box >> ( l - o ) ) == outer;
    }
    inline Key scramble( Key x )
    {
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        return x ^ ( x >> 33 );
    }

    // ---------------------------------------------------------------- messages

    /** Bytes to send, padded so that everything stays aligned to eight bytes. */
    class Packer
    {
      public:
        template < typename T >
        void put( const T& value )
        {
            append( &value, sizeof( T ) );
        }
        template < typename T >
        void put( const std::vector< T >& values )
        {
            put( static_cast< std::uint64_t >( values.size() ) );
            append( values.data(), values.size() * sizeof( T ) );
        }
        std::vector< std::uint64_t > words;

      private:
        void append( const void* data, size_t bytes )
        {
            const size_t at = words.size();
            words.resize( at + ( bytes + 7 ) / 8, 0 );
            if( bytes ) std::memcpy( &words[at], data, bytes );
        }
    };

    class Unpacker
    {
      public:
        explicit Unpacker( const std::vector< std::uint64_t >& words ) : words_( words ), at_( 0 ) {}
        bool more() const
        {
            return at_ < words_.size();
        }
        template < typename T >
        void get( T& value )
        {
            take( &value, sizeof( T ) );
        }
        template < typename T >
        void get( std::vector< T >& values )
        {
            std::uint64_t n = 0;
            get( n );
            values.resize( n );
            take( values.data(), n * sizeof( T ) );
        }

      private:
        void take( void* data, size_t bytes )
        {
            if( bytes ) std::memcpy( data, &words_[at_], bytes );
            at_ += ( bytes + 7 ) / 8;
        }
        const std::vector< std::uint64_t >& words_;
        size_t at_;
    };

    /** The collective operations the solver needs. On one rank no MPI function is called. */
    class RankComm
    {
      public:
        explicit RankComm( ParallelComm* pcomm );
        int rank, size;

        /** Send out[p] to rank p; `in` holds what arrived, by rank. `starts` (if given) gets size+1 offsets. */
        void exchange( std::vector< Packer >& out,
                       std::vector< std::uint64_t >& in,
                       std::vector< size_t >* starts = NULL ) const;
        /** Send plain records to the ranks in `to`; they arrive by rank, then in the order sent. */
        template < typename T >
        std::vector< T > send( const std::vector< T >& records,
                               const std::vector< int >& to,
                               std::vector< int >* from = NULL ) const
        {
            static_assert( sizeof( T ) % 8 == 0, "records must be whole eight byte words" );
            const size_t w = sizeof( T ) / 8;
            std::vector< size_t > count( size, 0 );
            for( size_t i = 0; i < to.size(); ++i )
                ++count[to[i]];
            std::vector< Packer > out( size );
            for( int p = 0; p < size; ++p )
                out[p].words.reserve( count[p] * w );
            for( size_t i = 0; i < records.size(); ++i )
                out[to[i]].put( records[i] );
            std::vector< std::uint64_t > in;
            std::vector< size_t > starts;
            exchange( out, in, &starts );
            std::vector< T > result( in.size() / w );
            if( !in.empty() ) std::memcpy( result.data(), in.data(), in.size() * 8 );
            if( from )
            {
                from->clear();
                for( int p = 0; p < size; ++p )
                    from->insert( from->end(), ( starts[p + 1] - starts[p] ) / w, p );
            }
            return result;
        }
        /** Every rank gets the words of all ranks, by rank. */
        std::vector< std::uint64_t > gather( const std::vector< std::uint64_t >& mine ) const;
        void broadcast( std::vector< double >& values, int root ) const;
        long sum( long value ) const;
        /** True on every rank if `value` is true on any. */
        bool any( bool value ) const
        {
            return sum( value ? 1 : 0 ) > 0;
        }

      private:
#ifdef MOAB_HAVE_MPI
        MPI_Comm comm_;
#endif
    };

    // ---------------------------------------------------------------- dense networks

    /** Rows of a packed upper triangle without diagonal: row i of n holds the entries (i,j), j > i. */
    inline size_t packed_row( int n, int i )
    {
        return static_cast< size_t >( i ) * ( 2 * static_cast< size_t >( n ) - i - 1 ) / 2 - i - 1;
    }

    /** Couplings >= 0 between n nodes, and of each node to the ground (an open target edge). */
    struct Network
    {
        int n;
        std::vector< double > coupling, ground;
        explicit Network( int nodes = 0 )
            : n( nodes ), coupling( nodes > 1 ? static_cast< size_t >( nodes ) * ( nodes - 1 ) / 2 : 0, 0.0 ),
              ground( nodes, 0.0 )
        {
        }
        void add( int i, int j, double value )
        {
            if( i > j ) std::swap( i, j );
            coupling[packed_row( n, i ) + j] += value;
        }
        /** Add `other`, whose node k is node at[k] here. */
        void add( const Network& other, const std::vector< int >& at );
        bool grounded() const;
    };

    /** Eliminate the first k nodes. Row i < k then holds coupling / pivot, and inverse[i] the inverse
     * pivot (0 for a closed component's last node). The other rows are the reduced network. */
    void eliminate( Network& network, int k, std::vector< double >& inverse );

    /** The first rows of a packed upper triangle, spread over all ranks in blocks of fixed height. */
    struct SpreadRows
    {
        int n, shift;  ///< nodes; row r sits on rank ( ( r + shift ) / height ) % size
        int count;     ///< rows on all ranks together
        std::vector< int > rows;
        std::vector< size_t > starts;  ///< of each local row's entry (r, r + 1)
        std::vector< double > values;
        SpreadRows() : n( 0 ), shift( 0 ), count( 0 ) {}
        static int height();
        static int rank_of( int row, int shift, int size )
        {
            return ( ( row + shift ) / height() ) % size;
        }
        void create( int nodes, int num_rows, const RankComm& comm );
        size_t bytes() const
        {
            return values.size() * sizeof( double ) + rows.size() * ( sizeof( int ) + sizeof( size_t ) );
        }
    };

    /** `eliminate` for a network whose rows are spread over the ranks: the same operations on every
     * entry, so the same bits. `ground` and `inverse` are the same on all ranks. Collective. */
    void eliminate_spread( const RankComm& comm,
                           SpreadRows& front,
                           std::vector< double >& ground,
                           int k,
                           std::vector< double >& inverse );

    // ---------------------------------------------------------------- the tree

    /** A cell with an edge outside its box: `edges` are the leaves of its edges (sorted), `nearby` those
     * of all cells up to two steps away. */
    struct RimCell
    {
        Key key;
        long gid;
        std::vector< Key > edges, nearby;
    };
    inline bool rim_less( const RimCell& a, const RimCell& b )
    {
        return a.key != b.key ? a.key < b.key : a.gid < b.gid;
    }
    inline bool rim_same( const RimCell& a, const RimCell& b )
    {
        return a.gid == b.gid;
    }

    /** What a set of rim cells sees through some region. If `spread`, the couplings are not in `network`
     * but spread over the ranks (SpreadRows). */
    struct RimNetwork
    {
        std::vector< RimCell > cells;
        Network network;
        int spread;
        RimNetwork() : spread( 0 ) {}
        void pack( Packer& out, bool with_couplings ) const;
        void unpack( Unpacker& in );
        size_t bytes() const;
    };

    /** A box within a larger system: where its rim cells sit in it. */
    struct Part
    {
        Key box;
        int grounded;
        std::vector< int > at;
    };
    struct LeafEdge
    {
        long gid;
        int a, b;  ///< cells; b < 0 for an open edge
        double sign_a;
    };
    /** Elimination of a box's inner cells, enough to follow a solution down into the box. */
    struct Block
    {
        Key box;
        int inner, rim, spread;
        long count;                     ///< target cells in the box
        std::vector< long > gids;       ///< inner cells, then rim cells
        std::vector< LeafEdge > edges;  ///< leaves only
        std::vector< Part > children;
        std::vector< double > rows, inverse;
        std::vector< long > own;        ///< leaves only: the cells with a key in the leaf, by ID
        std::vector< int > own_start;   ///< into own_leaves
        std::vector< Key > own_leaves;  ///< the leaves of each own cell's edges
        Block() : box( 0 ), inner( 0 ), rim( 0 ), spread( 0 ), count( 0 ) {}
        void pack( Packer& out ) const;
        void unpack( Unpacker& in );
        size_t bytes() const;
        const double* row( int i ) const
        {
            return rows.data() + packed_row( inner + rim, i );
        }
    };
    /** The exact system of a tile and its margin: S of its parts and X of the rest, eliminated. */
    struct ClosedTile
    {
        Key box;
        int n, grounded;
        std::vector< long > rim;  ///< IDs of the rim cells of the margin, sorted
        std::vector< int > rim_at;
        std::vector< Part > parts;
        std::vector< double > rows, inverse;
        size_t bytes() const;
        const double* row( int i ) const
        {
            return rows.data() + packed_row( n, i );
        }
    };

    struct CellPlace
    {
        Key key, leaf, tile;
        long gid;
        double sign;
    };
    struct MapEntry
    {
        long row, column;
        double value;
    };
    struct RawValue  ///< a raw map entry, with the constrained cells of its target edge (gid < 0: none)
    {
        long column, edge;
        double value;
        CellPlace a, b;
    };
    struct DivergenceValue
    {
        long column;
        double value;
        CellPlace cell;
    };
    struct KeptEntry
    {
        long edge;
        double value;
        long a, b;  ///< cells of the edge, < 0 if none
        double sign_a;
    };
    struct ColumnResult
    {
        std::vector< KeptEntry > entries;
        double norm_squared;                                 ///< ||w||^2 before truncation
        double drop, reprojection, residual, compatibility;  ///< as in ConformingMapDiagnostics
        ColumnResult() : norm_squared( 0.0 ), drop( 0.0 ), reprojection( 0.0 ), residual( 0.0 ), compatibility( 0.0 ) {}
    };

    /** Sizes that shape the tree. They move results by round-off only. */
    struct TileSizes
    {
        int leaf_cells;    ///< a box with at most this many cells is not split
        int tile_cells;    ///< tiles are the smallest boxes with at least this many cells
        int spread_nodes;  ///< dense systems with more nodes are spread over the ranks (no effect on results)
        TileSizes() : leaf_cells( 64 ), tile_cells( 1000 ), spread_nodes( 1500 ) {}
    };

    struct TileStatistics
    {
        size_t kept_bytes, setup_bytes, tile_bytes;  ///< this rank: between columns, most in one setup step, tiles
        size_t factor_entries;                       ///< this rank's stored couplings
        int components, closed_components;           ///< of the target cells, over all ranks
        int largest_system;
        long moved_columns, tiles;
        double setup_seconds, column_seconds;
        TileStatistics()
            : kept_bytes( 0 ), setup_bytes( 0 ), tile_bytes( 0 ), factor_entries( 0 ), components( 0 ),
              closed_components( 0 ), largest_system( 0 ), moved_columns( 0 ), tiles( 0 ), setup_seconds( 0.0 ),
              column_seconds( 0.0 )
        {
        }
    };

    class HarmonicTileSolver
    {
      public:
        HarmonicTileSolver( const RankComm& comm, const TileSizes& sizes );

        /** Build the tree. Every rank passes its own cells: their IDs, their centers (or none on any
         * rank), and (cell ID, edge ID, sign) for each edge. Collective. */
        ErrorCode build( const std::vector< long >& cell_gids,
                         const std::vector< double >& centers,
                         const std::vector< MapEntry >& incidence );

        /** Correct all columns. `raw` has target edge rows (each on one rank), `divergence` cell rows.
         * `finished` gets this rank's share of the corrected map, by column. Collective. */
        ErrorCode project( const std::vector< MapEntry >& raw,
                           const std::vector< MapEntry >& divergence,
                           const ConformingMapOptions& options,
                           std::vector< MapEntry >& finished,
                           ConformingMapDiagnostics& diagnostics );

        const TileStatistics& statistics() const
        {
            return stats_;
        }

      private:
        struct EdgeCells
        {
            CellPlace cell[2];
            int count;
            EdgeCells() : cell(), count( 0 ) {}
        };
        struct LeafCells;
        struct BoxInfo
        {
            long count;
            Key child[2];
        };
        struct TileJob;
        struct Front;
        struct Column;
        struct ColumnData;
        struct ColumnSolve;
        enum Kind
        {
            BOX_NETWORK,      // S
            OUTSIDE_NETWORK,  // X
            BOX_ROWS          // Block::rows
        };
        enum Status
        {
            WAITS,
            DONE,
            TOO_SMALL
        };
        typedef std::pair< int, Key > Name;
        typedef std::map< Key, RimNetwork > Networks;

        int owner( Key box ) const;
        int directory( long id ) const
        {
            return static_cast< int >( static_cast< Key >( id ) % comm_.size );
        }
        ErrorCode fail( const std::string& message );
        ErrorCode agree();

        // Tree (MimeticTileTree.cpp, MimeticTileOutside.cpp, MimeticTileFronts.cpp)
        void place_cells( const std::vector< long >& cell_gids, const std::vector< double >& centers );
        ErrorCode meet_edges( const std::vector< MapEntry >& incidence );
        void share_keys();
        void find_leaves( std::map< Key, LeafCells >& leaves );
        void go_up( std::map< Key, LeafCells >& leaves );
        void start_block( Key box, const LeafCells* leaf, const std::vector< RimNetwork >& child_rims, Front& front );
        void go_down();
        void hand_down( std::vector< TileJob >& jobs );
        void find_parts( std::vector< TileJob >& jobs );
        void start_outside( const TileJob& job, const std::map< Name, RimNetwork >& found, Front& front ) const;
        void drop_unused_networks();
        std::set< Key > margin_of( Key box ) const;
        std::vector< BoxInfo > describe( const std::vector< Key >& boxes ) const;
        void run_fronts( std::vector< Front >& fronts, Kind result );
        void run_spread_front( const Front* mine, Kind result );
        void store_result( const Front& front, Kind result, Network& network, const std::vector< double >& inverse );
        void assemble_spread( const Front& front, SpreadRows& rows );
        const RimNetwork& network( const Name& name, const std::map< Name, RimNetwork >& found ) const;
        void fetch_networks( std::vector< Name > wanted, std::map< Name, RimNetwork >& found, bool with_couplings );
        void fetch_spread( const std::vector< Name >& wanted, std::map< Name, std::vector< double > >& found ) const;

        // Columns (MimeticTileColumns.cpp, MimeticTileSolve.cpp)
        void send_home( const std::vector< MapEntry >& raw,
                        const std::vector< MapEntry >& divergence,
                        ColumnData& data ) const;
        void make_columns( const ColumnData& data, std::vector< Column >& columns ) const;
        void fetch_blocks();
        const ClosedTile& close_tile( Key tile, const std::map< Name, RimNetwork >& found );
        const Block* find( Key box, std::set< Key >& missing ) const;
        bool boxes_ready( const ColumnData& data, const Column& column );
        void run_tile( const ColumnData& data,
                       const std::map< Name, RimNetwork >& found,
                       const std::vector< Column >& all,
                       std::vector< Column >& waiting,
                       std::vector< Column >& leaving,
                       std::vector< MapEntry >& finished );
        static void keep_columns( std::vector< Column >& columns, ColumnData& data );
        void fetch_margins( const std::vector< Key >& tiles );
        Status solve_column( const ColumnData& data,
                             const ClosedTile* tile,
                             const Column& column,
                             std::set< Key >& missing,
                             ColumnResult& result );
        bool solve_in_tile( const ClosedTile& tile, ColumnSolve& solve, std::set< Key >& missing ) const;
        bool finish_column( const ColumnData& data, const Column& column, ColumnResult& result );
        void collect( const Column& column, const ColumnResult& result, std::vector< MapEntry >& finished );
        void sum_up( ConformingMapDiagnostics& diagnostics ) const;

        const RankComm& comm_;
        const TileSizes sizes_;
        ConformingMapOptions options_;
        std::string error_;
        std::vector< Key > cuts_;  // first key of every rank but the first
        std::unordered_map< long, CellPlace > cells_;
        std::unordered_map< long, EdgeCells > edges_;
        std::vector< std::unique_ptr< Block > > blocks_;
        std::unordered_map< Key, Block* > block_of_;
        Networks inner_, outside_;  // S by box, X by tile
        std::map< Key, std::vector< Key > > margin_;
        std::map< Name, SpreadRows > spread_;
        std::map< Key, std::unique_ptr< ClosedTile > > closed_;
        size_t closed_bytes_;
        std::set< Key > missing_;
        TileStatistics stats_;
        // Column diagnostics of this rank
        size_t most_entries_, fewest_entries_, columns_, total_entries_;
        double largest_drop_, largest_reprojection_, largest_residual_, largest_compatibility_;
    };
}  // namespace mimetic_tiles
}  // namespace moab
// cppcheck-suppress-end unusedStructMember

#endif
#endif
