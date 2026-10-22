/*
 * SharedDofDirectory.hpp
 *
 *   Which ranks hold each global degree of freedom, and which one owns it.
 *
 *   A continuous spectral-element (CGLL) degree of freedom on a partition boundary lives on
 *   every rank that owns one of the elements meeting at that node. Those DoFs are not MOAB
 *   entities -- they are slots of an element tag (GLOBAL_DOFS, np*np values per element) -- so
 *   the usual shared-entity machinery does not see them. This directory answers, for a list of
 *   local global-DoF ids, "who else has this id and who owns it", using only the ids
 *   themselves: every rank sends (gdof, rank) to a directory rank chosen by a trivial range
 *   partition of the global id space, the directory rank groups and replies. The same pattern
 *   the map writer already uses (TupleList + crystal router), and the same cost: O(local DoFs)
 *   messages, no global collective beyond one Allreduce for the id range and the owned count.
 *
 *   Ownership is the minimum sharing rank. It decides only who *emits* a row -- the assembled
 *   value is identical on every sharer by construction (see GllRowAssembler).
 *
 *   Degenerate by design: with one rank, or for discontinuous (DGLL) and finite-volume DoFs,
 *   nothing is shared and every query is local.
 */

#ifndef MOAB_SHARED_DOF_DIRECTORY_HPP
#define MOAB_SHARED_DOF_DIRECTORY_HPP

#include "moab/MOABConfig.h"
#include "moab/Types.hpp"

#include <vector>

#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#endif

namespace moab
{

class SharedDofDirectory
{
  public:
    SharedDofDirectory() = default;

    /**
     * @brief Build the directory for a list of local global DoF ids.
     *
     * @param gdofs  0-based global DoF id of each local DoF slot. Duplicates are expected and
     *               collapsed: a CGLL node shared by several local elements appears once in the
     *               unique id list, and all of its slots map to that entry.
     * @param pcomm  parallel communicator; nullptr (or a serial build) means everything is local.
     */
#ifdef MOAB_HAVE_MPI
    ErrorCode build( const std::vector< int >& gdofs, ParallelComm* pcomm );
#else
    ErrorCode build( const std::vector< int >& gdofs );
#endif

    /// Number of distinct global DoF ids present on this rank.
    size_t num_unique() const
    {
        return m_unique_gdofs.size();
    }

    /// The distinct global DoF ids on this rank, ascending.
    const std::vector< int >& unique_gdofs() const
    {
        return m_unique_gdofs;
    }

    /// Index into the unique id list for local DoF slot i (as passed to build()).
    int unique_index( size_t islot ) const
    {
        return m_slot_to_unique[islot];
    }

    /// Owning rank (minimum sharer) of unique DoF iu.
    int owner( size_t iu ) const
    {
        return m_owner[iu];
    }

    /// True when unique DoF iu is present on more than one rank.
    bool is_shared( size_t iu ) const
    {
        return m_sharer_begin[iu + 1] - m_sharer_begin[iu] > 1;
    }

    /// True when this rank owns unique DoF iu (always true in serial).
    bool is_owned( size_t iu ) const
    {
        return m_owner[iu] == m_rank;
    }

    /// Ranks holding unique DoF iu, ascending, including this rank.
    /// Valid range: [sharers_begin(iu), sharers_begin(iu) + num_sharers(iu)).
    const int* sharers( size_t iu ) const
    {
        return m_sharers.data() + m_sharer_begin[iu];
    }

    int num_sharers( size_t iu ) const
    {
        return m_sharer_begin[iu + 1] - m_sharer_begin[iu];
    }

    /// Number of unique DoFs this rank owns.
    size_t num_owned() const
    {
        return m_num_owned;
    }

    /// Total number of distinct DoFs across all ranks (one Allreduce during build()).
    long global_num_dofs() const
    {
        return m_global_num_dofs;
    }

  private:
    std::vector< int > m_unique_gdofs;    // ascending distinct ids
    std::vector< int > m_slot_to_unique;  // local slot -> index into m_unique_gdofs
    std::vector< int > m_owner;           // per unique id
    std::vector< int > m_sharer_begin;    // CSR offsets into m_sharers, size num_unique()+1
    std::vector< int > m_sharers;         // ascending rank lists, concatenated
    size_t m_num_owned    = 0;
    long m_global_num_dofs = 0;
    int m_rank            = 0;
    int m_size            = 1;
};

}  // namespace moab

#endif  // MOAB_SHARED_DOF_DIRECTORY_HPP
