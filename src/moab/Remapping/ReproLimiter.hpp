/*
 * ReproLimiter.hpp
 *
 *   Bounds-preserving, conservative limiters for a remapped field whose result is bit-for-bit
 *   the same on any number of MPI ranks and for any partition of the target cells.
 *
 *   Three limiters share one interface. Each takes, for every target cell this rank owns, the
 *   projected value y, its bounds [lo, hi] and the cell area:
 *
 *     ApplyTree  Quasi-local tree-based limiter (QLT). The correction goes to siblings in a tree
 *                over the target cells first, and to wider blocks only if the siblings have no
 *                room. Two sweeps of point-to-point messages, no global reduction.
 *     ApplyRows  Row projection. Works on the overlap pieces: each source cell that feeds an
 *                out-of-bounds target moves its own mass among its own pieces, so every source
 *                cell stays conserved. Needs the value of the projection on every piece.
 *     ApplyCaas  Clip-and-assured-sum with IntegerReprosum reductions, as in the dual-map path.
 *
 *   WHY THE BITS DO NOT DEPEND ON THE PARTITION
 *     Tree: cells are numbered 0..N-1 along a Hilbert curve on the cube (ties by global id) and
 *     node k of level l covers positions [k 4^l, (k+1) 4^l). That tree is a function of the mesh
 *     alone. A node's sums are always formed by one rank, over its children in child order, from
 *     fully evaluated child values, whichever ranks those come from.
 *     Rows: every rank holding a piece of a source cell holds the values of the whole row, sorted
 *     by target global id, and evaluates the same projection on the same numbers.
 *     Both need what every bit-for-bit path in MOAB needs: inputs (y, lo, hi, areas) that are
 *     themselves identical across partitions, and one binary for all ranks.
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

class ReproLimiter
{
  public:
    /// What one apply did. Counts and masses are global only after GlobalizeReport().
    struct Report
    {
        double massTarget    = 0.0;  ///< mass the result must carry
        double massBefore    = 0.0;  ///< mass of y on entry
        double massShortfall = 0.0;  ///< mass the bounds could not hold: > 0 too much, < 0 too little
        long long skipped    = 0;    ///< cells left alone because y, a bound or the area is not finite
        bool holdsMass       = false;  ///< true on the one rank that prints: its masses are the global ones
        int passes           = 0;    ///< ApplyRows: number of projection passes
        long long messages   = 0;    ///< point-to-point messages sent by this rank
        long long bytes      = 0;    ///< point-to-point bytes sent by this rank
        int reductions       = 0;    ///< global reductions this rank took part in
    };

#ifdef MOAB_HAVE_MPI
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
     */
    ErrorCode SetupCells( const std::vector< int >& gids,
                          const std::vector< double >& xyz,
                          const std::vector< double >& areas );

    /**
     * Collective, after SetupCells. Describe the overlap pieces of the owned target cells.
     * \param cell    index of the owned target cell
     * \param srcGid  global id of the source cell
     * \param area    area of the piece
     */
    ErrorCode SetupRows( const std::vector< int >& cell,
                         const std::vector< int >& srcGid,
                         const std::vector< double >& area );

    bool HasCells() const { return m_hasCells; }
    bool HasRows() const { return m_hasRows; }

    /**
     * Collective. Limit y to [lo, hi] so that its mass equals the sum of \p ref over all cells.
     * \param ref  mass each cell contributes to the required total (e.g. area * low-order value)
     * If the bounds cannot hold that mass, conservation wins: bounds are relaxed, lowest upper
     * bounds first (highest lower bounds first when mass is missing), so the result stays
     * inside the range of the bounds themselves whenever the mean value does.
     * Cells with a nonzero entry in \p frozen are only clipped and give or take no mass.
     */
    ErrorCode ApplyTree( const std::vector< double >& lo,
                         const std::vector< double >& hi,
                         const std::vector< double >& ref,
                         std::vector< double >& y,
                         Report* report                     = nullptr,
                         const std::vector< char >* frozen = nullptr );

    /// Collective. As ApplyTree, with one global scaling in place of the tree. If the bounds
    /// cannot hold the mass, every cell overshoots in proportion to its room, as in the dual-map path.
    ErrorCode ApplyCaas( const std::vector< double >& lo,
                         const std::vector< double >& hi,
                         const std::vector< double >& ref,
                         std::vector< double >& y,
                         Report* report = nullptr );

    /**
     * Collective. Row projection. \p pieceMass holds area * (projected value) on each piece given
     * to SetupRows and y the cell values they add up to. Only cells that share a source cell with an
     * out-of-bounds cell can change; the others keep their bits.
     */
    ErrorCode ApplyRows( const std::vector< double >& lo,
                         const std::vector< double >& hi,
                         const std::vector< double >& pieceMass,
                         std::vector< double >& y,
                         Report* report = nullptr );

    /// Collective. Share the root's masses with every rank and sum the counters.
    void GlobalizeReport( Report& report ) const;

  private:
    struct Node
    {
        double lo, m, hi, mag, ref, area, bad;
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

    template < typename T >
    void AllToAll( const std::vector< std::vector< T > >& out, std::vector< std::vector< T > >& in ) const;
    bool AnyRank( bool flag ) const;

#ifdef MOAB_HAVE_MPI
    MPI_Comm m_comm;
#else
    int m_comm;
#endif
    int m_rank = 0, m_size = 1;

    // --- cells ---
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
    int m_nSlots    = 0;
    int m_rootOwner = 0;

    // --- rows ---
    bool m_hasRows = false;
    std::vector< int > m_pieceEntry;  ///< piece -> entry
    std::vector< int > m_pieceOrder;  ///< pieces ordered by (entry, area)
    std::vector< double > m_entArea;  ///< per entry: local entries first, then those of other ranks
    std::vector< int > m_entCell;     ///< local entry -> local cell
    std::vector< int > m_entRow;      ///< local entry -> local row
    std::vector< int > m_cellPtr;     ///< entries of a cell are contiguous, by source global id
    std::vector< int > m_rowPtr, m_rowEnt;  ///< entries of a row, by target global id
    Plan m_rowHalo;                         ///< local entries -> ranks sharing the source cell
    Plan m_rowFlag;                         ///< row flags -> ranks sharing the source cell
    std::vector< int > m_flagRow;           ///< received flag -> local row
};

}  // namespace moab

#endif  // MOAB_REPRO_LIMITER_HPP
