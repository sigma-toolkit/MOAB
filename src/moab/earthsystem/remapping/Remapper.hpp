/*
 * =====================================================================================
 *
 *       Filename:  Remapper.hpp
 *
 *    Description:  Interface to the a general remapping capability on arbitrary topology
 *                  that performs both mesh intersection between a source and target grid,
 *                  with arbitrary decompositions. The intersections can then be used to
 *                  either evaluate interpolation weights or to perform high-order
 *                  conservative remapping of solutions defined on the source grid.
 *
 *         Author:  Vijay S. Mahadevan (vijaysm), mahadevan@anl.gov
 *
 * =====================================================================================
 */

#ifndef MB_REMAPPER_HPP
#define MB_REMAPPER_HPP

#include <iostream>
#include <string>

#include "moab/Interface.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#endif

namespace moab
{

class Remapper
{
  public:
#ifdef MOAB_HAVE_MPI
    Remapper( moab::Interface* mbInt, moab::ParallelComm* pcomm = NULL ) : m_interface( mbInt ), m_pcomm( pcomm )
#else
    Remapper( moab::Interface* mbInt ) : m_interface( mbInt )
#endif
    {
    }

    virtual ~Remapper()
    {
#ifdef MOAB_HAVE_MPI
        m_pcomm = NULL;
#endif
        m_interface = NULL;
    }

    enum IntersectionContext
    {
        DEFAULT      = -1,  // default context
        SourceMesh   = 0,   // source mesh
        TargetMesh   = 1,   // target mesh
        OverlapMesh  = 2,   // overlap/intersection mesh
        CoveringMesh = 3,   // source mesh covering target mesh
    };

    moab::Interface* get_interface()
    {
        return m_interface;
    }
//#define MOAB_DBG
#ifdef MOAB_HAVE_MPI
    moab::ParallelComm* get_parallel_communicator()
    {
        return m_pcomm;
    }

#endif

#undef MOAB_DBG

    ErrorCode LoadNativeMesh( std::string filename,
                              moab::EntityHandle& meshset,
                              std::vector< int >& metadata,
                              const char* readopts = 0 )
    {
#ifdef MOAB_HAVE_MPI
        std::string opts = "";
        if( readopts )
        {
            if( opts.size() )
                opts = opts + ";" + std::string( readopts );
            else
                opts = std::string( readopts );
        }

        if( !m_pcomm->rank() ) std::cout << "Reading file (" << filename << ") with options = [" << opts << "]\n";
#else
        const std::string opts = std::string( ( readopts ? readopts : "" ) );
        std::cout << "Reading file (" << filename << ") with options = [" << opts << "]\n";
#endif
        MB_CHK_ERR( m_interface->load_file( filename.c_str(), &meshset, opts.c_str() ) );

        // Pick up the structured-grid description, if the file we just read had one. The
        // readers store it on the file set (NCHelperScrip) or on the mesh set they create
        // (mbconvert), never on the root set -- so ask the set this file went into, and then
        // any set it contains. Fetching it from the root set instead, as this used to, found
        // only the tag's default value, which belonged to whichever file created the tag: a
        // SCRIP grid read before an unstructured h5m mesh made the h5m mesh look like a rank-2
        // structured grid, and the resulting map claimed rank 2 for both source and target.
        //
        // metadata is left untouched when the file has no such description, which is how the
        // caller tells an unstructured mesh from a structured one.
        metadata.clear();

        Tag rectilinearTag = nullptr;
        if( MB_SUCCESS != m_interface->tag_get_handle( "ClimateMetadata", rectilinearTag ) ||
            rectilinearTag == nullptr )
            return MB_SUCCESS;  // no SCRIP-style file has been read at all

        int dimSizes[3] = { 0, 0, 0 };
        if( MB_SUCCESS != m_interface->tag_get_data( rectilinearTag, &meshset, 1, dimSizes ) )
        {
            // mbconvert tags a set it creates inside the file set rather than the file set
            // itself, so look one level in before concluding the mesh is unstructured.
            Range taggedSets;
            if( MB_SUCCESS != m_interface->get_entities_by_type_and_tag( meshset, MBENTITYSET, &rectilinearTag,
                                                                         nullptr, 1, taggedSets ) ||
                taggedSets.empty() )
                return MB_SUCCESS;

            EntityHandle tagged = taggedSets.front();
            if( MB_SUCCESS != m_interface->tag_get_data( rectilinearTag, &tagged, 1, dimSizes ) )
                return MB_SUCCESS;
        }

        metadata.push_back( dimSizes[0] );
        metadata.push_back( dimSizes[1] );
        metadata.push_back( dimSizes[2] );

        return MB_SUCCESS;
    }

  protected:
    // member data
    Interface* m_interface;

#ifdef MOAB_HAVE_MPI
    ParallelComm* m_pcomm;
#endif
};

}  // namespace moab

#endif /* MB_REMAPPER_HPP */
