/*
 * GllRowAssembler.hpp
 *
 *   Direct stiffness summation (DSS) of element-local remap operators onto continuous
 *   spectral-element (CGLL) degrees of freedom.
 *
 *   For a CGLL target node n, the remap row is
 *
 *       W(n, c) = [ sum_{e ni n} R_e(s_e(n), c) ] / J(n),   J(n) = sum_{e ni n} J_e(s_e(n))
 *
 *   where every R_e, J_e is local to element e: all overlap pieces of a target element live on
 *   the rank owning it, so the only cross-rank coupling is that outer sum over the elements
 *   meeting at n. This class performs exactly that sum.
 *
 *   Bit-for-bit reproducibility comes from summing a fixed multiset of per-element terms in a
 *   fixed order -- ascending element GLOBAL_ID -- rather than combining per-rank partial sums,
 *   whose grouping would change with the number of ranks. Serial runs the same code with an
 *   empty exchange, so a map computed on one rank and on many is the same map.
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
    /// One element's contribution to one DoF: which element (by GLOBAL_ID, the ordering key)
    /// and the value it carries.
    struct NodalTerm
    {
        int gdof;   ///< global DoF id (0-based)
        int egid;   ///< GLOBAL_ID of the contributing element
        double val;
    };

    /// One element's contribution to one matrix entry of a DoF's row.
    struct RowTerm
    {
        int gdof;    ///< global DoF id of the row (0-based)
        int egid;    ///< GLOBAL_ID of the contributing element
        int colgdof; ///< global DoF id of the column (0-based)
        double val;
    };

    GllRowAssembler() = default;

    /// Element-local nodal contribution, e.g. the GLL Jacobian J_e(s,t) or the geometric area.
    void add_nodal( int gdof, int egid, double val )
    {
        m_nodal.push_back( { gdof, egid, val } );
    }

    /// Element-local row entry (un-normalised numerator R_e(s,t; c)).
    /**
     * @brief Stage one overlap piece's contribution to a matrix entry of element egid.
     *
     * A target element meets several source cells, and pieces of the same element can hit
     * the same (row, column) when the source is continuous. Those must be summed into ONE
     * term per element before assembly, because assemble_*() treats a repeated element id as a
     * ghost copy and drops it. flush_pieces() does that pre-sum, in the order the pieces were
     * staged -- overlap order, which is canonical -- so the pre-sum is decomposition-independent.
     */
    void add_row_piece( int gdof, int egid, int colgdof, double val )
    {
        m_staged.push_back( { gdof, egid, colgdof, val } );
    }

    /// Pre-sum staged pieces per (element, row, column) and add them as row terms.
    void flush_pieces();

    void add_row( int gdof, int egid, int colgdof, double val )
    {
        m_rows.push_back( { gdof, egid, colgdof, val } );
    }

    void clear()
    {
        m_nodal.clear();
        m_rows.clear();
        m_staged.clear();
    }

    /**
     * @brief Sum the nodal terms of each DoF over the elements meeting at it.
     *
     * Terms are summed in ascending (element GLOBAL_ID) order; duplicate contributions from the
     * same element -- which would mean the same element was added twice -- are summed in the
     * order they were added, so callers must add each element once.
     *
     * In parallel every sharing rank ends up with the same value for a shared DoF (the terms are
     * replicated to all sharers, not reduced to the owner), because the nodal areas are needed
     * locally by whoever normalises a row.
     *
     * @param dir       directory built over the same global DoF ids
     * @param[out] out  one value per unique DoF of the directory, indexed as dir.unique_gdofs()
     */
    /// How the per-element terms of one DoF combine. Sum: direct-stiffness summation in
    /// ascending element GLOBAL_ID order. FirstByElement: the term of the smallest element
    /// GLOBAL_ID -- a canonical *choice* among candidates that are equal up to roundoff, such
    /// as the position of a node computed from each element that contains it.
    enum class Reduction
    {
        Sum,
        FirstByElement
    };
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

    /**
     * @brief Sum the row terms of each OWNED DoF over the elements meeting at it.
     *
     * Non-owners ship their element terms to the owner; the owner merges them with its own and
     * sums each column in ascending (column global DoF, element GLOBAL_ID) order.
     *
     * @param dir           directory built over the same row global DoF ids
     * @param[out] rows     assembled rows of the DoFs this rank owns, keyed by global DoF id;
     *                      each row is a column-ascending list of (column gdof, value) with
     *                      duplicate columns already summed. Un-normalised: divide by the
     *                      assembled nodal value.
     */
#ifdef MOAB_HAVE_MPI
    ErrorCode assemble_rows( const SharedDofDirectory& dir,
                             ParallelComm* pcomm,
                             std::map< int, std::vector< std::pair< int, double > > >& rows ) const;
#else
    ErrorCode assemble_rows( const SharedDofDirectory& dir,
                             std::map< int, std::vector< std::pair< int, double > > >& rows ) const;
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
    std::vector< RowTerm > m_staged;
};

}  // namespace moab

#endif  // MOAB_GLL_ROW_ASSEMBLER_HPP
