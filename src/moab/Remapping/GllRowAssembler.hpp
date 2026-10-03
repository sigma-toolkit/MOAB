/*
 * GllRowAssembler.hpp
 *
 *   Direct stiffness summation (DSS) of element-local remap operators onto continuous
 *   spectral-element (CGLL) degrees of freedom.
 *
 *   For a CGLL target node n, the remap row is
 *
 *       W(n, c) = sum_{pieces (c_e, e) with e ni n} R_piece(s_e(n), c) / J(n),
 *       J(n)    = sum_{e ni n} J_e(s_e(n))
 *
 *   where every piece term is local to the rank owning target element e: all overlap pieces of
 *   a target element live there. The only cross-rank coupling is the outer sum over the
 *   elements meeting at n, and this class performs exactly that sum.
 *
 *   Bit-for-bit reproducibility comes from summing a fixed multiset of terms in a fixed order
 *   rather than combining per-rank partial sums, whose grouping would change with the number
 *   of ranks. The orders are TempestRemap's own, so that a map computed here on any number of
 *   ranks equals the one GenerateOfflineMap computes in serial on the same overlap:
 *
 *     * nodal sums (GenerateUniqueJacobian): local GLL slot (i*nP + j) outer, element inner,
 *       i.e. ascending (slot, element GLOBAL_ID);
 *     * row entries: the kernels add one term per overlap piece, each already divided by J(n),
 *       walking the overlap in (source element, target element, piece) order, i.e. ascending
 *       (source GLOBAL_ID, target GLOBAL_ID, piece index within that pair).
 *
 *   Serial runs the same code with an empty exchange.
 *
 *   Neighbour terms reach the assembling rank in one of two ways (see the design note
 *   AI/plans/2026-09-21-parallel-se-target-assembly-design.md, section 5.3.1): shipped from the
 *   rank that computed them, or computed locally on a layer of ghost target elements. Both feed
 *   the same add_*() calls, so both must produce the same map.
 */

#ifndef MOAB_GLL_ROW_ASSEMBLER_HPP
#define MOAB_GLL_ROW_ASSEMBLER_HPP

#include "moab/MOABConfig.h"
#include "moab/Types.hpp"
#include "moab/Remapping/SharedDofDirectory.hpp"

#include <map>
#include <vector>

namespace moab
{

class GllRowAssembler
{
  public:
    // These records are consumed in GllRowAssembler.cpp; header-only analysis misses those reads.
    // cppcheck-suppress-begin unusedStructMember
    /// One element's contribution to one DoF.
    struct NodalTerm
    {
        int gdof;  ///< global DoF id (0-based)
        int slot;  ///< local GLL index of the DoF within the element, i*nP + j (primary order key)
        int egid;  ///< GLOBAL_ID of the contributing element (secondary order key)
        double val;
    };

    /// One overlap piece's contribution to one matrix entry of a DoF's row.
    struct RowTerm
    {
        int gdof;     ///< global DoF id of the row (0-based)
        int colgdof;  ///< global DoF id of the column (0-based)
        int cgid;     ///< GLOBAL_ID of the piece's source element (order key 1)
        int egid;     ///< GLOBAL_ID of the piece's target element (order key 2)
        int pidx;     ///< index of the piece among those of the (source, target) pair (order key 3)
        double val;
    };

    // cppcheck-suppress-end unusedStructMember

    GllRowAssembler() = default;

    /// Element-local nodal contribution, e.g. the GLL Jacobian J_e(i,j) at local slot i*nP + j.
    void add_nodal( int gdof, int egid, double val, int slot = 0 )
    {
        m_nodal.push_back( { gdof, slot, egid, val } );
    }

    /**
     * @brief One overlap piece's contribution to matrix entry (gdof, colgdof).
     *
     * @param cgid  GLOBAL_ID of the piece's source element
     * @param egid  GLOBAL_ID of the piece's target element (the element whose row this is)
     * @param pidx  position of the piece among the pieces of that (source, target) pair, in
     *              overlap order; 0 when the pair has a single piece
     * @param val   the term as the kernel would add it to the matrix (already divided by J(n))
     */
    void add_row_piece( int gdof, int colgdof, int cgid, int egid, int pidx, double val )
    {
        m_rows.push_back( { gdof, colgdof, cgid, egid, pidx, val } );
    }

    /// Element-level row term (no piece structure): one term per (row, column, element).
    void add_row( int gdof, int egid, int colgdof, double val )
    {
        m_rows.push_back( { gdof, colgdof, -1, egid, 0, val } );
    }

    void clear()
    {
        m_nodal.clear();
        m_rows.clear();
    }

    /// How the terms of one DoF combine. Sum: DSS in ascending (slot, element GLOBAL_ID)
    /// order. FirstByElement / LastByElement: the first / last term in that order -- a canonical
    /// *choice* among candidates equal up to roundoff, such as the coordinates of a node
    /// computed from each element containing it (TempestRemap keeps the last writer).
    enum class Reduction
    {
        Sum,
        FirstByElement,
        LastByElement
    };

    /**
     * @brief Sum the nodal terms of each DoF over the elements meeting at it.
     *
     * In parallel every sharing rank ends up with the same value for a shared DoF (the terms
     * are replicated to all sharers, not reduced to the owner), because the nodal areas are
     * needed locally by whoever normalises a row.
     *
     * @param dir       directory built over the same global DoF ids
     * @param[out] out  one value per unique DoF of the directory, indexed as dir.unique_gdofs()
     */
#ifdef MOAB_HAVE_MPI
    ErrorCode assemble_nodal( const SharedDofDirectory& dir,
                              ParallelComm* pcomm,
                              std::vector< double >& out,
                              Reduction red = Reduction::Sum ) const;
#else
    ErrorCode assemble_nodal( const SharedDofDirectory& dir,
                              std::vector< double >& out,
                              Reduction red = Reduction::Sum ) const;
#endif

    /// Who receives the assembled row of a shared DoF.
    enum class Delivery
    {
        Owner,      ///< the minimum sharing rank only (offline emission)
        AllSharers  ///< every rank holding the DoF (online apply: each sharer applies its own copy)
    };

    /**
     * @brief Sum the row terms of each DoF over the elements meeting at it.
     *
     * The terms of a shared DoF are shipped to the receiving rank(s) -- the owner alone, or
     * every sharer -- which merge them with their own and sum each entry in ascending
     * (source GLOBAL_ID, target GLOBAL_ID, piece) order. The same multiset summed in the same
     * order gives the same bits, so with Delivery::AllSharers every sharer holds an identical
     * row and no reduction is needed afterwards. Nothing here depends on the discretization:
     * the directory is keyed by DoF id alone, so the same sync serves any DoF type that can be
     * shared between ranks. In serial, or when no DoF is shared, nothing is sent.
     *
     * @param dir           directory built over the same row global DoF ids
     * @param[out] rows     assembled rows, keyed by global DoF id: the owned DoFs for
     *                      Delivery::Owner, every local DoF for Delivery::AllSharers; each row
     *                      is a column-ascending list of (column gdof, value).
     */
#ifdef MOAB_HAVE_MPI
    ErrorCode assemble_rows( const SharedDofDirectory& dir,
                             ParallelComm* pcomm,
                             std::map< int, std::vector< std::pair< int, double > > >& rows,
                             Delivery delivery = Delivery::Owner ) const;
#else
    ErrorCode assemble_rows( const SharedDofDirectory& dir,
                             std::map< int, std::vector< std::pair< int, double > > >& rows,
                             Delivery delivery = Delivery::Owner ) const;
#endif

    size_t num_nodal_terms() const
    {
        return m_nodal.size();
    }
    size_t num_row_terms() const
    {
        return m_rows.size();
    }

  private:
    std::vector< NodalTerm > m_nodal;
    std::vector< RowTerm > m_rows;
};

}  // namespace moab

#endif
