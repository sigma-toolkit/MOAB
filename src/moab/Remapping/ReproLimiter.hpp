/*
 * ReproLimiter.hpp
 *
 *   Bounds-preserving, conservative limiters for a remapped field whose result is bit-for-bit
 *   the same on any number of MPI ranks and for any partition of the target cells.
 *
 *   Four limiters share one interface. Each takes, for every target cell this rank owns, the
 *   projected value y, its bounds [lo, hi] and the cell area:
 *
 *     ApplyTree  Quasi-local tree-based limiter (QLT). The correction goes to siblings in a tree
 *                over the target cells first, and to wider blocks only if the siblings have no
 *                room. Two sweeps of point-to-point messages, no global reduction.
 *     ApplyRows  Row projection. Works on the overlap pieces: each source cell that feeds an
 *                out-of-bounds target moves its own mass among its own pieces, so every source
 *                cell stays conserved. Needs the value of the projection on every piece.
 *     ApplyCaas  Clip-and-assured-sum with IntegerReprosum reductions.
 *     ApplyNearCaas
 *                The same after a local step. What the clip cut from a cell goes first to the cells
 *                that share a source cell with it, in proportion to their room. ApplyCaas spreads the
 *                rest. One step and no iteration, so the cells near a violation take most of the
 *                correction, and the cells far away take little.
 *
 *   WHY THE BITS DO NOT DEPEND ON THE PARTITION
 *     Tree: cells are numbered 0..N-1 along a Hilbert curve on the cube (ties by global id) and
 *     node k of level l covers positions [k 4^l, (k+1) 4^l). That tree is a function of the mesh
 *     alone. A node's sums are always formed by one rank, over its children in child order, from
 *     fully evaluated child values, whichever ranks those come from.
 *     Rows: every rank holding a piece of a source cell holds the values of the whole row, sorted
 *     by target global id, and evaluates the same projection on the same numbers.
 *     Caas: every global sum goes through IntegerReprosum, which adds integers.
 *     NearCaas: every sum over neighbours runs in the order of their global ids, on the rank that
 *     owns the cell. The global step is ApplyCaas.
 *     All need what every bit-for-bit path in MOAB needs: inputs (y, lo, hi, areas) that are
 *     themselves identical across partitions, and one binary for all ranks.
 *
 *   THE PROBLEM EACH NODE OR ROW SOLVES
 *     Members k = 1..n hold masses m_k, areas w_k and bounds l_k <= h_k (bounds as masses). Find
 *         min sum (x_k - m_k)^2 / w_k   subject to   sum x_k = M,   l_k <= x_k <= h_k.
 *     The solution is x_k = clamp( m_k + t w_k, l_k, h_k ) for one number t, found exactly by
 *     sorting the 2n values of t at which a member meets a bound. In the tree n is at most 4. In
 *     a row n is the number of target cells that one source cell overlaps.
 *
 *   WHEN THE BOUNDS CANNOT HOLD THE MASS
 *     Mass wins. With too much mass every member is filled to its upper bound, then the lowest
 *     upper bounds rise to a common level until the mass fits. With too little, the mirror image.
 *     Report::massShortfall says by how much, and TempestOnlineMap prints a warning. In ApplyRows a
 *     row always holds its own mass when the bounds contain the source value, so nothing is moved
 *     between rows and there is no shortfall to report.
 *
 *   COST PER FIELD
 *     Tree: two message rounds per level, ceil(log4 N) levels, with ranks that share a node only.
 *     Rows: one neighbour exchange, then one flag exchange and one reduction per pass. A pass
 *     projects the rows that feed a cell still out of bounds. Each row is projected at most once,
 *     and two or three passes are usual.
 *     Caas: two reductions.
 *     NearCaas: two neighbour exchanges, then two reductions.
 *
 *   NOT FINITE AND HUGE VALUES
 *     A cell whose value, bounds or area is NaN or infinite is left alone and counted in
 *     Report::skipped. Its mass is not part of any sum. A fill value such as 1e30 is finite and is
 *     NOT caught: it leaves no digits for the other cells in the sums of ApplyCaas and of the upper
 *     tree levels, and most of the field is then wrong, still inside its bounds and with no message.
 *     Mask fill values before limiting. ApplyRows confines the damage to the rows that hold one.
 *
 *   USE
 *     ReproLimiter lim( comm );
 *     lim.SetupCells( gids, xyz, areas );           // once per target mesh, collective
 *     lim.ApplyTree( lo, hi, ref, y, &report );     // once per field, collective
 *     For ApplyRows also call SetupRows once per overlap mesh, for ApplyNearCaas SetupNeighbours once per map.
 *
 *   TESTS
 *     test/parallel/repro_limiter_test.cpp   this class alone, on synthetic data
 *     test/parallel/limiter_remap_test.cpp   through TempestOnlineMap, on spherical meshes
 *
 *   REFERENCE
 *     A. M. Bradley, P. A. Bosler, O. Guba, M. A. Taylor, G. A. Barnett, "Communication-efficient
 *     property preservation in tracer transport", SIAM J. Sci. Comput. 41(3), C161-C193, 2019,
 *     doi:10.1137/18M1165414. The QLT idea, the node problem and the treatment of infeasible
 *     bounds are theirs. Written for MOAB with their COMPOSE library (BSD licence,
 *     https://github.com/E3SM-Project/compose) as a guide to the method; no code was copied.
 */

#ifndef MOAB_REPRO_LIMITER_HPP
#define MOAB_REPRO_LIMITER_HPP

#include "moab/MOABConfig.h"
#include "moab/Types.hpp"

#include <cstdint>
#include <vector>

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

namespace moab
{

/// Bounds-preserving, conservative limiters with partition-independent bits. See the top of this file.
class ReproLimiter
{
  public:
    /// What one apply did. Counts and masses are global only after GlobalizeReport().
    struct Report
    {
        double massTarget    = 0.0;    ///< mass the result must carry
        double massBefore    = 0.0;    ///< mass of y on entry, for ApplyNearCaas after its local step
        double massShortfall = 0.0;    ///< mass the bounds could not hold: > 0 too much, < 0 too little
        long long skipped    = 0;      ///< cells left alone because y, a bound or the area is not finite
        bool holdsMass       = false;  ///< true on the one rank that prints: its masses are the global ones
        int passes           = 0;      ///< ApplyRows: number of projection passes
        long long messages   = 0;      ///< point-to-point messages sent by this rank
        long long bytes      = 0;      ///< point-to-point bytes sent by this rank
        int reductions       = 0;      ///< global reductions this rank took part in
    };

#ifdef MOAB_HAVE_MPI
    /// \param comm  communicator of every later call; it is not duplicated and must outlive this object
    explicit ReproLimiter( MPI_Comm comm );
#else
    explicit ReproLimiter( int comm = 0 );
#endif

    /**
     * Collective. Describe the target cells owned by this rank; a rank may own none.
     * \param gids  global ids, unique over all ranks
     * \param xyz   3 per cell: any point that locates the cell (only its direction is used).
     *              Empty on every rank: cells are ordered by global id alone.
     * \param areas cell areas. Cells with area <= 0 are clipped and carry no mass.
     * \return MB_FAILURE on every rank if the arrays differ in length on any rank, or if two cells
     *         have the same global id and the same position.
     */
    ErrorCode SetupCells( const std::vector< int >& gids,
                          const std::vector< double >& xyz,
                          const std::vector< double >& areas );

    /**
     * Collective, after SetupCells. Describe the overlap pieces of the owned target cells.
     * \param cell    index of the owned target cell
     * \param srcGid  global id of the source cell
     * \param area    area of the piece
     * Several pieces may share one (cell, source) pair. They are merged in the order of their areas.
     * \return MB_FAILURE on every rank if the input is inconsistent on any rank.
     */
    ErrorCode SetupRows( const std::vector< int >& cell,
                         const std::vector< int >& srcGid,
                         const std::vector< double >& area );

    bool HasCells() const
    {
        return m_hasCells;
    }
    bool HasRows() const
    {
        return m_hasRows;
    }

    /**
     * Collective. Limit y to [lo, hi] so that its mass equals the sum of \p ref over all cells.
     * \param lo      lower bound of each cell. If lo > hi the two are swapped.
     * \param hi      upper bound of each cell
     * \param ref     mass each cell contributes to the required total (e.g. area * low-order value)
     * \param y       values on entry, limited values on return. A cell that needs no change keeps its bits.
     * \param report  optional, what was done. Local to this rank until GlobalizeReport().
     * \param frozen  optional. Cells with a nonzero entry are only clipped and give or take no mass.
     * If the bounds cannot hold that mass, conservation wins: bounds are relaxed, lowest upper
     * bounds first (highest lower bounds first when mass is missing), so the result stays
     * inside the range of the bounds themselves whenever the mean value does.
     */
    ErrorCode ApplyTree( const std::vector< double >& lo,
                         const std::vector< double >& hi,
                         const std::vector< double >& ref,
                         std::vector< double >& y,
                         Report* report                    = nullptr,
                         const std::vector< char >* frozen = nullptr );

    /// Collective. As ApplyTree, with one global scaling in place of the tree. Needs no setup, so the cell
    /// areas come with the call. If the bounds cannot hold the mass, every cell overshoots in proportion to
    /// its room.
    ErrorCode ApplyCaas( const std::vector< double >& area,
                         const std::vector< double >& lo,
                         const std::vector< double >& hi,
                         const std::vector< double >& ref,
                         std::vector< double >& y,
                         Report* report = nullptr );

    /**
     * Collective. Row projection. \p pieceMass holds area * (projected value) on each piece given
     * to SetupRows and y the cell values they add up to. Only cells that share a source cell with an
     * out-of-bounds cell can change; the others keep their bits.
     * The bounds of a cell should contain the value of every source cell it overlaps. Then each row
     * can meet them, mass is kept source cell by source cell, and the result is inside its bounds.
     */
    ErrorCode ApplyRows( const std::vector< double >& lo,
                         const std::vector< double >& hi,
                         const std::vector< double >& pieceMass,
                         std::vector< double >& y,
                         Report* report = nullptr );

    /**
     * Collective, after SetupCells. Say which source cells each owned target cell draws from. Two target
     * cells are neighbours if they share one. Replaces what SetupRows stored, so an object serves one of the two.
     * \param cell    index of the owned target cell
     * \param srcGid  global id of a source cell that it draws from
     */
    ErrorCode SetupNeighbours( const std::vector< int >& cell, const std::vector< int >& srcGid );

    bool HasNeighbours() const
    {
        return m_hasNeighbours;
    }

    /// Collective. As ApplyCaas, but what the clip cut from a cell goes to its neighbours first, as far as they
    /// have room. Parameters as for ApplyTree. Needs SetupNeighbours.
    ErrorCode ApplyNearCaas( const std::vector< double >& lo,
                             const std::vector< double >& hi,
                             const std::vector< double >& ref,
                             std::vector< double >& y,
                             Report* report = nullptr );

    /// Collective. Share the root's masses with every rank and sum the counters.
    void GlobalizeReport( Report& report ) const;

  private:
    // These members are used in the ReproLimiter*.cpp files; header-only analysis misses those reads.
    // cppcheck-suppress-begin unusedStructMember

    /// What a tree node passes to its parent: sums over the cells below it.
    struct Node
    {
        double lo;    ///< mass at the lower bounds
        double m;     ///< mass of the values on entry
        double hi;    ///< mass at the upper bounds
        double mag;   ///< sum of magnitudes, sets the roundoff tolerance at the root
        double ref;   ///< required mass
        double area;  ///< area of the cells that take part
        double bad;   ///< number of cells left out because they are not finite
    };
    static constexpr int kNodeDoubles = 7;

    /// Point-to-point plan: slots of a flat array, grouped by peer rank.
    struct Plan
    {
        std::vector< int > sendRank, sendPtr, sendSlot;
        std::vector< int > recvRank, recvPtr, recvSlot;
    };
    /// Move n doubles per slot along the plan (or backwards) between two arrays.
    void Exchange( const Plan& plan, bool reverse, int n, const double* from, double* to, int tag, Report& rep ) const;
    /// Build a plan from (peer, order key, slot) lists; both sides sort by key, so no indices travel.
    struct PlanItem
    {
        int peer;
        long long key;
        int slot;
    };
    static void GroupByPeer( std::vector< PlanItem >& items,
                             std::vector< int >& ranks,
                             std::vector< int >& ptr,
                             std::vector< int >& slots );

    /// Collective, used in setup only: list out[p] goes to rank p, list in[p] came from rank p.
    template < typename T >
    void AllToAll( const std::vector< std::vector< T > >& out, std::vector< std::vector< T > >& in ) const;
    /// Collective. True on every rank if the flag is true on any.
    bool AnyRank( bool flag ) const;

#ifdef MOAB_HAVE_MPI
    MPI_Comm m_comm;
#else
    int m_comm;
#endif
    int m_rank = 0, m_size = 1;

    // --- cells, in the caller's order ---
    bool m_hasCells = false;
    std::vector< int > m_gid;
    std::vector< double > m_area;

    // --- tree ---
    /// One level of the tree as seen by this rank. Nodes sit at slots [begin, begin + n) of the
    /// node array; children owned elsewhere have their own slots, filled by 'up'.
    struct Level
    {
        int begin = 0, n = 0;
        std::vector< int > child;  ///< 4 per node: slot, or -1 (empty at the leaves)
        Plan up;                   ///< this level's nodes -> the owners of their parents
    };
    std::vector< Level > m_levels;
    std::vector< int > m_leafCell;  ///< leaf slot -> local cell
    int m_nSlots    = 0;            ///< length of the node array: own nodes of all levels, then children of other ranks
    int m_rootOwner = 0;            ///< rank that sums the root and knows the global masses

    // --- rows. An entry is one (target cell, source cell) pair; a row is all entries of one source cell ---
    bool m_hasRows = false;
    std::vector< int > m_pieceEntry;        ///< piece -> entry
    std::vector< int > m_pieceOrder;        ///< pieces ordered by (entry, area)
    std::vector< double > m_entArea;        ///< per entry: local entries first, then those of other ranks
    std::vector< int > m_entCell;           ///< local entry -> local cell
    std::vector< int > m_entRow;            ///< local entry -> local row
    std::vector< int > m_cellPtr;           ///< entries of a cell are contiguous, by source global id
    std::vector< int > m_rowPtr, m_rowEnt;  ///< entries of a row, by target global id
    Plan m_rowHalo;                         ///< local entries -> ranks sharing the source cell
    Plan m_rowFlag;                         ///< row flags -> ranks sharing the source cell
    std::vector< int > m_flagRow;           ///< received flag -> local row

    // --- neighbours of a cell, itself included: one entry of each, by target global id ---
    bool m_hasNeighbours = false;
    std::vector< int > m_nearPtr, m_nearEnt;

    // cppcheck-suppress-end unusedStructMember
};

}  // namespace moab

#endif  // MOAB_REPRO_LIMITER_HPP
