/**
 * MOAB, a Mesh-Oriented datABase, is a software component for creating,
 * storing and accessing finite element mesh data.
 *
 * Copyright 2004 Sandia Corporation.  Under the terms of Contract
 * DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government
 * retains certain rights in this software.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 */

/**
 * \class ReadGmsh
 * \brief Gmsh (http://www.geuz.org/gmsh) file reader
 *
 * See: http://geuz.org/gmsh/doc/texinfo/gmsh.html#MSH-ASCII-file-format
 *
 * \author Jason Kraftcheck
 */

#include "ReadGmsh.hpp"
#include "FileTokenizer.hpp"  // for file tokenizer
#include "Internals.hpp"
#include "moab/Interface.hpp"
#include "moab/ReadUtilIface.hpp"
#include "moab/Range.hpp"
#include "MBTagConventions.hpp"
#include "MBParallelConventions.h"
#include "moab/CN.hpp"
#include "GmshUtil.hpp"
#include "moab/FileOptions.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>

namespace moab
{

ReaderIface* ReadGmsh::factory( Interface* iface )
{
    return new ReadGmsh( iface );
}

ReadGmsh::ReadGmsh( Interface* impl ) : mdbImpl( impl ), globalId( 0 )
{
    mdbImpl->query_interface( readMeshIface );
}

ReadGmsh::~ReadGmsh()
{
    if( readMeshIface )
    {
        mdbImpl->release_interface( readMeshIface );
        readMeshIface = 0;
    }
}

ErrorCode ReadGmsh::read_tag_values( const char* /* file_name */,
                                     const char* /* tag_name */,
                                     const FileOptions& /* opts */,
                                     std::vector< int >& /* tag_values_out */,
                                     const SubsetList* /* subset_list */ )
{
    return MB_NOT_IMPLEMENTED;
}

ErrorCode ReadGmsh::load_file( const char* filename,
                               const EntityHandle*,
                               const FileOptions& opts,
                               const ReaderIface::SubsetList* subset_list,
                               const Tag* file_id_tag )
{
    // MSH 2.x and 4.x (ASCII or binary) go through the block reader. MSH 1
    // keeps the token based reader below. The read option GMSH_LEGACY_READER
    // sends MSH 2 ASCII there as well, to compare the two readers.
    {
        double version = 0;
        int file_type = 0, data_size = 8;
        ErrorCode rv = sniff_header( filename, version, file_type, data_size );
        if( MB_SUCCESS == rv && version >= 3.0 && version < 4.0 )
        {
            MB_SET_ERR( MB_NOT_IMPLEMENTED, filename << ": MSH 3 is not supported; convert it with "
                                                        "'gmsh FILE -format msh41 -save -o NEW.msh'" );
        }
        const bool legacy = ( version < 4.0 && file_type == 0 &&
                              MB_SUCCESS == opts.get_null_option( "GMSH_LEGACY_READER" ) );
        if( MB_SUCCESS == rv && version >= 2.0 && !legacy )
        {
            geomSets.clear();
            globalId = mdbImpl->globalId_tag();
            return load_file_blocks( filename, opts, subset_list, file_id_tag, version, file_type, data_size );
        }
    }

    int num_material_sets        = 0;
    const int* material_set_list = 0;

    if( subset_list )
    {
        // Only a single subset tag is supported, and it must be the material set tag.
        // (Before this check was inverted: any other tag, e.g. PARALLEL_PARTITION from
        // ReadParallel's READ_PART mode, was silently treated as a material id list.)
        if( subset_list->tag_list_length != 1 || !subset_list->tag_list[0].tag_name ||
            strcmp( subset_list->tag_list[0].tag_name, MATERIAL_SET_TAG_NAME ) != 0 || subset_list->num_parts )
        {
            MB_SET_ERR( MB_UNSUPPORTED_OPERATION, "GMsh supports subset read only by material ID" );
        }
        material_set_list = subset_list->tag_list[0].tag_values;
        num_material_sets = subset_list->tag_list[0].num_tag_values;
    }

    geomSets.clear();
    globalId = mdbImpl->globalId_tag();

    // Create set for more convenient check for material set ids
    std::set< int > blocks;
    for( const int* mat_set_end = material_set_list + num_material_sets; material_set_list != mat_set_end;
         ++material_set_list )
        blocks.insert( *material_set_list );

    // Map of ID->handle for nodes
    std::map< long, EntityHandle > node_id_map;
    // Physical group names, stored on material sets at the end
    std::map< std::pair< int, int >, std::string > phys_names;
    int data_size = 8;

    // Open file and hand off pointer to tokenizer
    FILE* file_ptr = fopen( filename, "r" );
    if( !file_ptr )
    {
        MB_SET_ERR( MB_FILE_DOES_NOT_EXIST, filename << ": " << strerror( errno ) );
    }
    FileTokenizer tokens( file_ptr, readMeshIface );

    // Determine file format version
    const char* const start_tokens[] = { "$NOD", "$MeshFormat", 0 };
    int format_version               = tokens.match_token( start_tokens );
    if( !format_version ) return MB_FILE_DOES_NOT_EXIST;

    // If version 2.0, read additional header info
    if( 2 == format_version )
    {
        double version;
        if( !tokens.get_doubles( 1, &version ) ) return MB_FILE_WRITE_ERROR;

        if( version != 2.0 && version != 2.1 && version != 2.2 )
        {
            MB_SET_ERR( MB_FILE_DOES_NOT_EXIST, filename << ": unknown format version: " << version );
        }

        int file_format;
        if( !tokens.get_integers( 1, &file_format ) || !tokens.get_integers( 1, &data_size ) ||
            !tokens.match_token( "$EndMeshFormat" ) )
            return MB_FILE_WRITE_ERROR;
        // If physical entities in the gmsh file -> discard this
        const char* const phys_tokens[] = { "$Nodes", "$PhysicalNames", 0 };
        int hasPhys                     = tokens.match_token( phys_tokens );

        if( hasPhys == 2 )
        {
            long num_phys;
            if( !tokens.get_long_ints( 1, &num_phys ) ) return MB_FILE_WRITE_ERROR;
            for( long loop_phys = 0; loop_phys < num_phys; loop_phys++ )
            {
                long physDim;
                long physGroupNum;
                if( !tokens.get_long_ints( 1, &physDim ) ) return MB_FILE_WRITE_ERROR;
                if( !tokens.get_long_ints( 1, &physGroupNum ) ) return MB_FILE_WRITE_ERROR;
                const char* ptc = tokens.get_string();
                if( !ptc ) return MB_FILE_WRITE_ERROR;
                // the quoted name may contain blanks: gather the rest of the line
                std::string pname = ptc;
                while( !tokens.get_newline( false ) )
                {
                    ptc = tokens.get_string();
                    if( !ptc ) break;
                    pname += std::string( " " ) + ptc;
                }
                if( pname.size() >= 2 && pname[0] == '"' && pname[pname.size() - 1] == '"' )
                    pname = pname.substr( 1, pname.size() - 2 );
                phys_names[std::make_pair( (int)physDim, (int)physGroupNum )] = pname;
            }
            if( !tokens.match_token( "$EndPhysicalNames" ) || !tokens.match_token( "$Nodes" ) )
                return MB_FILE_WRITE_ERROR;
        }
    }

    // Read number of nodes
    long num_nodes;
    if( !tokens.get_long_ints( 1, &num_nodes ) ) return MB_FILE_WRITE_ERROR;

    // Allocate nodes
    std::vector< double* > coord_arrays;
    EntityHandle handle = 0;
    ErrorCode result    = readMeshIface->get_node_coords( 3, num_nodes, MB_START_ID, handle, coord_arrays );
    if( MB_SUCCESS != result ) return result;

    // Read nodes
    double *x = coord_arrays[0], *y = coord_arrays[1], *z = coord_arrays[2];
    for( long i = 0; i < num_nodes; ++i, ++handle )
    {
        long id;
        if( !tokens.get_long_ints( 1, &id ) || !tokens.get_doubles( 1, x++ ) || !tokens.get_doubles( 1, y++ ) ||
            !tokens.get_doubles( 1, z++ ) )
            return MB_FILE_WRITE_ERROR;

        if( !node_id_map.insert( std::pair< long, EntityHandle >( id, handle ) ).second )
        {
            MB_SET_ERR( MB_FILE_WRITE_ERROR, "Duplicate node ID at line " << tokens.line_number() );
        }
    }

    // Create reverse map from handle to id
    std::vector< int > ids( num_nodes );
    std::vector< int >::iterator id_iter = ids.begin();
    std::vector< EntityHandle > handles( num_nodes );
    std::vector< EntityHandle >::iterator h_iter = handles.begin();
    for( std::map< long, EntityHandle >::iterator i = node_id_map.begin(); i != node_id_map.end();
         ++i, ++id_iter, ++h_iter )
    {
        *id_iter = i->first;
        *h_iter  = i->second;
    }
    // Store IDs in tags
    result = mdbImpl->tag_set_data( globalId, &handles[0], num_nodes, &ids[0] );
    if( MB_SUCCESS != result ) return result;
    if( file_id_tag )
    {
        result = set_file_ids( *file_id_tag, &handles[0], num_nodes, &ids[0] );
        if( MB_SUCCESS != result ) return result;
    }
    ids.clear();
    handles.clear();

    // Get tokens signifying end of node data and start of elements
    if( !tokens.match_token( format_version == 1 ? "$ENDNOD" : "$EndNodes" ) ||
        !tokens.match_token( format_version == 1 ? "$ELM" : "$Elements" ) )
        return MB_FILE_WRITE_ERROR;

    // Get element count
    long num_elem;
    if( !tokens.get_long_ints( 1, &num_elem ) ) return MB_FILE_WRITE_ERROR;

    // Lists of data accumulated for elements
    std::vector< EntityHandle > connectivity;
    std::vector< int > mat_set_list, geom_set_list, part_set_list, id_list;
    // Temporary, per-element data
    std::vector< int > int_data( 5 ), tag_data( 2 );
    std::vector< long > tmp_conn;
    int curr_elem_type = -1;
    for( long i = 0; i < num_elem; ++i )
    {
        // Read element description
        // File format 1.0
        if( 1 == format_version )
        {
            if( !tokens.get_integers( 5, &int_data[0] ) ) return MB_FILE_WRITE_ERROR;
            tag_data[0] = int_data[2];
            tag_data[1] = int_data[3];
            // int_data: number, type, physical, elementary, number of nodes
            if( (unsigned)int_data[1] < GmshUtil::numGmshElemType &&
                GmshUtil::gmshElemTypes[int_data[1]].num_nodes != (unsigned)int_data[4] )
            {
                MB_SET_ERR( MB_FILE_WRITE_ERROR,
                            "Invalid node count for element type at line " << tokens.line_number() );
            }
        }
        // File format 2.0
        else
        {
            if( !tokens.get_integers( 3, &int_data[0] ) ) return MB_FILE_WRITE_ERROR;
            tag_data.resize( int_data[2] );
            if( !tokens.get_integers( tag_data.size(), &tag_data[0] ) ) return MB_FILE_WRITE_ERROR;
        }

        // If a list of material sets was specified in the
        // argument list, skip any elements for which the
        // material set is not specified or is not in the
        // passed list. The element's connectivity must still be
        // consumed from the stream, or the parser loses its place.
        if( !blocks.empty() && ( tag_data.empty() || blocks.find( tag_data[0] ) == blocks.end() ) )
        {
            if( (unsigned)int_data[1] >= GmshUtil::numGmshElemType ||
                GmshUtil::gmshElemTypes[int_data[1]].mb_type == MBMAXTYPE )
            {
                MB_SET_ERR( MB_FILE_WRITE_ERROR,
                            "Unsupported element type " << int_data[1] << " at line " << tokens.line_number() );
            }
            std::vector< long > skip_conn( GmshUtil::gmshElemTypes[int_data[1]].num_nodes );
            if( !skip_conn.empty() && !tokens.get_long_ints( skip_conn.size(), &skip_conn[0] ) )
                return MB_FILE_WRITE_ERROR;
            continue;
        }

        // If the next element is not the same type as the last one,
        // create a sequence for the block of elements we've read
        // to this point (all of the same type), and clear accumulated
        // data.
        if( int_data[1] != curr_elem_type )
        {
            if( !id_list.empty() )
            {  // First iteration
                result = create_elements( GmshUtil::gmshElemTypes[curr_elem_type], id_list, mat_set_list, geom_set_list,
                                          part_set_list, connectivity, file_id_tag );
                if( MB_SUCCESS != result ) return result;
            }

            id_list.clear();
            mat_set_list.clear();
            geom_set_list.clear();
            part_set_list.clear();
            connectivity.clear();
            curr_elem_type = int_data[1];
            if( (unsigned)curr_elem_type >= GmshUtil::numGmshElemType ||
                GmshUtil::gmshElemTypes[curr_elem_type].mb_type == MBMAXTYPE )
            {
                MB_SET_ERR( MB_FILE_WRITE_ERROR,
                            "Unsupported element type " << curr_elem_type << " at line " << tokens.line_number() );
            }
            tmp_conn.resize( GmshUtil::gmshElemTypes[curr_elem_type].num_nodes );
        }

        // Store data from element description
        id_list.push_back( int_data[0] );
        if( tag_data.size() > 3 ) part_set_list.push_back( tag_data[3] );  // it must be new format for gmsh, >= 2.5
        // it could have negative partition ids, for ghost elements
        else if( tag_data.size() > 2 )
            part_set_list.push_back( tag_data[2] );  // old format, partition id saved in 3rd tag field
        else
            part_set_list.push_back( 0 );
        geom_set_list.push_back( tag_data.size() > 1 ? tag_data[1] : 0 );
        mat_set_list.push_back( tag_data.size() > 0 ? tag_data[0] : 0 );

        // Get element connectivity
        if( !tokens.get_long_ints( tmp_conn.size(), &tmp_conn[0] ) ) return MB_FILE_WRITE_ERROR;

        // Convert connectivity from IDs to handles
        for( unsigned j = 0; j < tmp_conn.size(); ++j )
        {
            std::map< long, EntityHandle >::iterator k = node_id_map.find( tmp_conn[j] );
            if( k == node_id_map.end() )
            {
                MB_SET_ERR( MB_FILE_WRITE_ERROR, "Invalid node ID at line " << tokens.line_number() );
            }
            connectivity.push_back( k->second );
        }
    }  // for (num_nodes)

    // Create entity sequence for last element(s).
    if( !id_list.empty() )
    {
        result = create_elements( GmshUtil::gmshElemTypes[curr_elem_type], id_list, mat_set_list, geom_set_list,
                                  part_set_list, connectivity, file_id_tag );
        if( MB_SUCCESS != result ) return result;
    }

    // Construct parent-child relations for geometric sets.
    // Note:  At the time this comment was written, the following
    //        function was not implemented.
    result = create_geometric_topology();
    geomSets.clear();
    if( MB_SUCCESS != result ) return result;
    return set_physical_names( phys_names );
}

//! Store file ids in the caller's file id tag, which may hold int or long values
//! (ReadParallel creates an opaque tag of sizeof(long) bytes).
ErrorCode ReadGmsh::set_file_ids( Tag tag, const EntityHandle* handles, size_t n, const int* ids )
{
    int bytes      = 0;
    ErrorCode rval = mdbImpl->tag_get_bytes( tag, bytes );
    if( MB_SUCCESS != rval ) return rval;
    if( bytes == (int)sizeof( int ) ) return mdbImpl->tag_set_data( tag, handles, (int)n, ids );
    if( bytes == (int)sizeof( long ) )
    {
        std::vector< long > lids( ids, ids + n );
        return mdbImpl->tag_set_data( tag, handles, (int)n, &lids[0] );
    }
    MB_SET_ERR( MB_TYPE_OUT_OF_RANGE, "Unsupported file id tag size " << bytes );
}

//! Create an element sequence
ErrorCode ReadGmsh::create_elements( const GmshElemType& type,
                                     const std::vector< int >& elem_ids,
                                     const std::vector< int >& matl_ids,
                                     const std::vector< int >& geom_ids,
                                     const std::vector< int >& prtn_ids,
                                     const std::vector< EntityHandle >& connectivity,
                                     const Tag* file_id_tag,
                                     int geom_dim,
                                     Range* created )
{
    ErrorCode result;

    // Make sure input is consistent
    const unsigned long num_elem = elem_ids.size();
    const int node_per_elem      = type.num_nodes;
    if( matl_ids.size() != num_elem || geom_ids.size() != num_elem || prtn_ids.size() != num_elem ||
        connectivity.size() != num_elem * node_per_elem )
        return MB_FAILURE;

    // Create the element sequence
    // for points, simply gather the connectivities and create the materials
    if( type.mb_type == MBVERTEX )
    {
        Range elements;
        elements.insert< std::vector< EntityHandle > >( connectivity.begin(), connectivity.end() );
        result = create_sets( type.mb_type, elements, matl_ids, 0 );
        if( MB_SUCCESS != result ) return result;
        if( created ) *created = elements;

        return MB_SUCCESS;
    }
    EntityHandle handle = 0;
    EntityHandle* conn_array;
    result =
        readMeshIface->get_element_connect( num_elem, node_per_elem, type.mb_type, MB_START_ID, handle, conn_array );
    if( MB_SUCCESS != result ) return result;

    // Copy passed element connectivity into entity sequence data.
    if( type.node_order )
    {
        for( unsigned long i = 0; i < num_elem; ++i )
            for( int j = 0; j < node_per_elem; ++j )
                conn_array[i * node_per_elem + type.node_order[j]] = connectivity[i * node_per_elem + j];
    }
    else
    {
        memcpy( conn_array, &connectivity[0], connectivity.size() * sizeof( EntityHandle ) );
    }

    // Notify MOAB of the new elements
    result = readMeshIface->update_adjacencies( handle, num_elem, node_per_elem, conn_array );
    if( MB_SUCCESS != result ) return result;

    // Store element IDs
    Range elements( handle, handle + num_elem - 1 );
    result = mdbImpl->tag_set_data( globalId, elements, &elem_ids[0] );
    if( MB_SUCCESS != result ) return result;
    if( file_id_tag )
    {
        std::vector< EntityHandle > ehandles( elements.begin(), elements.end() );
        result = set_file_ids( *file_id_tag, &ehandles[0], num_elem, &elem_ids[0] );
        if( MB_SUCCESS != result ) return result;
    }

    // Add elements to material sets
    result = create_sets( type.mb_type, elements, matl_ids, 0 );
    if( MB_SUCCESS != result ) return result;
    if( created ) *created = elements;
    // Add elements to geometric sets
    result = create_sets( type.mb_type, elements, geom_ids, 1, geom_dim );
    if( MB_SUCCESS != result ) return result;
    // Add elements to parallel partitions
    result = create_sets( type.mb_type, elements, prtn_ids, 2 );
    if( MB_SUCCESS != result ) return result;

    return MB_SUCCESS;
}

//! Add elements to sets as dictated by grouping ID in file.
ErrorCode ReadGmsh::create_sets( EntityType type,
                                 const Range& elements,
                                 const std::vector< int >& set_ids,
                                 int set_type,
                                 int geom_dim )
{
    ErrorCode result;

    // Get a unique list of set IDs
    std::set< int > ids;
    for( std::vector< int >::const_iterator i = set_ids.begin(); i != set_ids.end(); ++i )
        ids.insert( *i );

    // No Sets?
    if( ids.empty() || ( ids.size() == 1 && *ids.begin() == 0 ) ) return MB_SUCCESS;  // no sets (all ids are zero)

    // Get/create tag handles
    int num_tags;
    Tag tag_handles[2];
    int tag_val;
    const void* tag_values[2] = { &tag_val, NULL };

    switch( set_type )
    {
        default:
            return MB_FAILURE;
        case 0:
        case 2: {
            const char* name = set_type ? PARALLEL_PARTITION_TAG_NAME : MATERIAL_SET_TAG_NAME;
            result = mdbImpl->tag_get_handle( name, 1, MB_TYPE_INTEGER, tag_handles[0], MB_TAG_SPARSE | MB_TAG_CREAT );
            if( MB_SUCCESS != result ) return result;
            num_tags = 1;
            break;
        }
        case 1: {
            result = mdbImpl->tag_get_handle( GEOM_DIMENSION_TAG_NAME, 1, MB_TYPE_INTEGER, tag_handles[1],
                                              MB_TAG_SPARSE | MB_TAG_CREAT );
            if( MB_SUCCESS != result ) return result;
            tag_values[1]  = NULL;
            tag_handles[0] = globalId;
            num_tags       = 2;
            break;
        }
    }  // switch

    // For each unique set ID...
    for( std::set< int >::iterator i = ids.begin(); i != ids.end(); ++i )
    {
        // Skip "null" set ID
        if( *i == 0 ) continue;

        // Get all entities with the current set ID
        Range entities, sets;
        std::vector< int >::const_iterator j = set_ids.begin();
        for( Range::iterator k = elements.begin(); k != elements.end(); ++j, ++k )
            if( *i == *j ) entities.insert( *k );

        // Get set by ID
        // Cppcheck warning (false positive): variable tag_val is assigned a value that is never
        // used
        tag_val = *i;
        result  = mdbImpl->get_entities_by_type_and_tag( 0, MBENTITYSET, tag_handles, tag_values, num_tags, sets );
        if( MB_SUCCESS != result && MB_ENTITY_NOT_FOUND != result ) return result;

        // Don't use existing geometry sets (from some other file)
        if( 1 == set_type )  // Geometry
        {
            sets = intersect( sets, geomSets );
            if( geom_dim >= 0 )
            {
                // MSH 4 gives the entity dimension: entities of different dimensions
                // may share a tag and must not be merged into one set.
                Range same_dim;
                for( Range::iterator si = sets.begin(); si != sets.end(); ++si )
                {
                    int d;
                    if( MB_SUCCESS == mdbImpl->tag_get_data( tag_handles[1], &*si, 1, &d ) && d == geom_dim )
                        same_dim.insert( *si );
                }
                sets.swap( same_dim );
            }
        }

        // Get set handle
        EntityHandle set;
        // If no sets with ID, create one
        if( sets.empty() )
        {
            result = mdbImpl->create_meshset( MESHSET_SET, set );
            if( MB_SUCCESS != result ) return result;

            result = mdbImpl->tag_set_data( tag_handles[0], &set, 1, &*i );
            if( MB_SUCCESS != result ) return result;

            if( 1 == set_type )
            {  // Geometry
                int dim = geom_dim >= 0 ? geom_dim : CN::Dimension( type );
                result  = mdbImpl->tag_set_data( tag_handles[1], &set, 1, &dim );
                if( MB_SUCCESS != result ) return result;
                geomSets.insert( set );
            }
        }
        else
        {
            set = *sets.begin();
            if( 1 == set_type )
            {  // Geometry
                int dim = CN::Dimension( type );
                // Get dimension of set
                int dim2;
                result = mdbImpl->tag_get_data( tag_handles[1], &set, 1, &dim2 );
                if( MB_SUCCESS != result ) return result;
                // If we're putting geometry of a higher dimension into the
                // set, increase the dimension of the set.
                if( geom_dim < 0 && dim > dim2 )
                {
                    result = mdbImpl->tag_set_data( tag_handles[1], &set, 1, &dim );
                    if( MB_SUCCESS != result ) return result;
                }
            }
        }

        // Put the mesh entities into the set
        result = mdbImpl->add_entities( set, entities );
        if( MB_SUCCESS != result ) return result;
    }  // for (ids)

    return MB_SUCCESS;
}

//! NOT IMPLEMENTED
//! Reconstruct parent-child relations for geometry sets from
//! mesh connectivity.
ErrorCode ReadGmsh::create_geometric_topology()
{
    if( geomSets.empty() ) return MB_SUCCESS;

    // Not implemented yet
    geomSets.clear();
    return MB_SUCCESS;
}


//======================================================================
// Block based reader for MSH 4.0 (ASCII), 4.1 and 4.2 (ASCII and binary)
// and MSH 2.x binary. Layout follows the Gmsh 5.0.0 reference manual,
// sections 10.1 (MSH 4) and 10.3.1 (MSH 2, legacy).
//======================================================================
namespace
{

// Minimal stream that reads ASCII tokens or raw binary values. It works on the
// stream buffer of a std::ifstream directly: sbumpc/sungetc/sgetn are as cheap
// as getc/ungetc/fread and need no locking.
class GmshStream
{
  public:
    explicit GmshStream( std::streambuf* b ) : sb( b ), binary( false ), swap( false ), sizeBytes( 8 ) {}
    std::streambuf* sb;
    bool binary, swap;
    int sizeBytes;  // bytes of a size_t value in binary MSH 4.1+ (data-size field)

    // next character, or EOF
    int get()
    {
        const int c = sb->sbumpc();
        return c == std::char_traits< char >::eof() ? EOF : c;
    }
    // put back the character that get() just returned (never EOF)
    void unget( int c )
    {
        if( c != EOF ) sb->sungetc();
    }
    // consume one newline if it is next (the line end before binary data)
    void skip_newline()
    {
        const int c = get();
        if( c != '\n' ) unget( c );
    }
    bool raw( void* v, size_t bytes )
    {
        return bytes == 0 || sb->sgetn( static_cast< char* >( v ), (std::streamsize)bytes ) == (std::streamsize)bytes;
    }

    bool skip_ws()
    {
        int c;
        while( ( c = get() ) != EOF )
            if( !isspace( c ) )
            {
                unget( c );
                return true;
            }
        return false;
    }
    bool token( std::string& s )
    {
        s.clear();
        if( !skip_ws() ) return false;
        int c;
        while( ( c = get() ) != EOF && !isspace( c ) )
            s.push_back( (char)c );
        unget( c );
        return !s.empty();
    }
    bool line( std::string& s )
    {
        s.clear();
        if( !skip_ws() ) return false;
        int c;
        while( ( c = get() ) != EOF && c != '\n' )
            s.push_back( (char)c );
        while( !s.empty() && isspace( (unsigned char)s.back() ) )
            s.pop_back();
        return true;
    }
    template < typename T >
    void fix( T* v, size_t n )
    {
        if( !swap ) return;
        for( size_t i = 0; i < n; ++i )
        {
            unsigned char* p = reinterpret_cast< unsigned char* >( v + i );
            std::reverse( p, p + sizeof( T ) );
        }
    }
    bool ints( int* v, size_t n )
    {
        if( binary )
        {
            if( !raw( v, n * sizeof( int ) ) ) return false;
            fix( v, n );
            return true;
        }
        std::string t;
        for( size_t i = 0; i < n; ++i )
        {
            if( !token( t ) ) return false;
            char* e;
            v[i] = (int)strtol( t.c_str(), &e, 10 );
            if( *e ) return false;
        }
        return true;
    }
    // size_t values (MSH 4.1+ binary width given by data-size, usually 8)
    bool sizes( uint64_t* v, size_t n )
    {
        if( binary )
        {
            if( sizeBytes == 8 )
            {
                if( !raw( v, 8 * n ) ) return false;
                fix( v, n );
                return true;
            }
            std::vector< uint32_t > tmp( n );
            if( n && !raw( &tmp[0], 4 * n ) ) return false;
            fix( n ? &tmp[0] : (uint32_t*)0, n );
            for( size_t i = 0; i < n; ++i )
                v[i] = tmp[i];
            return true;
        }
        std::string t;
        for( size_t i = 0; i < n; ++i )
        {
            if( !token( t ) ) return false;
            char* e;
            long long x = strtoll( t.c_str(), &e, 10 );
            if( *e || x < 0 ) return false;
            v[i] = (uint64_t)x;
        }
        return true;
    }
    bool doubles( double* v, size_t n )
    {
        if( binary )
        {
            if( !raw( v, n * sizeof( double ) ) ) return false;
            fix( v, n );
            return true;
        }
        std::string t;
        for( size_t i = 0; i < n; ++i )
        {
            if( !token( t ) ) return false;
            char* e;
            v[i] = strtod( t.c_str(), &e );
            if( *e ) return false;
        }
        return true;
    }
    bool one_int( int& v ) { return ints( &v, 1 ); }
    bool one_size( uint64_t& v ) { return sizes( &v, 1 ); }
    // ASCII integer regardless of mode (section headers of MSH 2 binary)
    bool ascii_long( long& v )
    {
        std::string t;
        if( !token( t ) ) return false;
        char* e;
        v = strtol( t.c_str(), &e, 10 );
        return !*e;
    }
    bool expect_end( const std::string& section )
    {
        std::string t;
        return token( t ) && t == "$End" + section;
    }
    // Skip to the closing tag of an unknown or unused section.
    bool skip_section( const std::string& section )
    {
        const std::string end = "$End" + section;
        std::string l;
        while( true )
        {
            int c = get();
            if( c == EOF ) return false;
            if( c != '$' ) continue;
            l = "$";
            while( ( c = get() ) != EOF && !isspace( c ) && l.size() < end.size() + 2 )
                l.push_back( (char)c );
            if( l == end ) return true;
        }
    }
};

}  // namespace

// Entity record of $Entities / $PartitionedEntities
struct ReadGmsh::MshEntity
{
    std::vector< int > phys;   // physical tags
    int parentDim = -1, parentTag = -1;
    std::vector< int > parts;  // partitions (first one owns the elements)
};

// A run of elements of one Gmsh type
struct ReadGmsh::MshBlock
{
    int type = 0, dim = -1, tag = 0;  // dim/tag: classifying entity (MSH 4)
    std::vector< uint64_t > ids, conn;
    // per element data, filled for MSH 2 (empty for MSH 4, which uses the entity)
    std::vector< int > phys, geom, part;
    std::vector< int > extra_phys;  // all physical tags of the entity (MSH 4)
    int geom_dim = -1;              // dimension of the geometric entity
    std::vector< char > keep;       // subset selection
};

// Section readers of the block based reader and what they collect. One
// member function per kind of section keeps each of them short.
struct ReadGmsh::MshParse
{
    MshParse( std::streambuf* sb, const char* fname, double ver, int data_size )
        : in( sb ), filename( fname ), version( ver ), v4( ver >= 4.0 )
    {
        in.sizeBytes = data_size;
    }

    GmshStream in;
    const char* filename;
    double version;
    bool v4;
    std::map< std::pair< int, int >, MshEntity > ents;  // (dim,tag) -> entity
    std::map< std::pair< int, int >, std::string > phys_names;
    std::vector< uint64_t > node_ids;
    std::vector< double > xyz;
    std::vector< MshBlock > blocks;

    ErrorCode read_section( const std::string& sec );
    ErrorCode read_mesh_format( const std::string& sec );
    ErrorCode read_physical_names( const std::string& sec );
    ErrorCode read_entities( const std::string& sec );
    ErrorCode read_entity( int d, bool partitioned );
    ErrorCode read_nodes4( const std::string& sec );
    ErrorCode read_elements4( const std::string& sec );
    ErrorCode read_nodes2( const std::string& sec );
    ErrorCode read_elements2( const std::string& sec );
    ErrorCode read_elements2_ascii( const std::string& sec );
    ErrorCode skip_other( const std::string& sec );
    void attach_entity_data();
};

ErrorCode ReadGmsh::sniff_header( const char* filename, double& version, int& file_type, int& data_size )
{
    version   = 0;
    file_type = 0;
    data_size = 8;
    std::ifstream f( filename, std::ios::in | std::ios::binary );
    if( !f ) return MB_FILE_DOES_NOT_EXIST;
    std::string head( 255, '\0' );
    f.read( &head[0], (std::streamsize)head.size() );
    head.resize( (size_t)f.gcount() );
    const size_t p = head.find( "$MeshFormat" );
    if( p == std::string::npos ) return MB_SUCCESS;  // MSH 1 ($NOD) or not a Gmsh file: legacy path decides
    std::istringstream hs( head.substr( p + 11 ) );
    if( !( hs >> version >> file_type >> data_size ) ) return MB_FILE_WRITE_ERROR;
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_section( const std::string& sec )
{
    if( sec == "MeshFormat" ) return read_mesh_format( sec );
    if( sec == "PhysicalNames" ) return read_physical_names( sec );
    if( v4 && ( sec == "Entities" || sec == "PartitionedEntities" ) ) return read_entities( sec );
    if( sec == "Nodes" ) return v4 ? read_nodes4( sec ) : read_nodes2( sec );
    if( sec == "Elements" && v4 ) return read_elements4( sec );
    if( sec == "Elements" ) return in.binary ? read_elements2( sec ) : read_elements2_ascii( sec );
    return skip_other( sec );
}

ErrorCode ReadGmsh::MshParse::read_mesh_format( const std::string& sec )
{
    double v;
    if( !in.doubles( &v, 1 ) ) return MB_FILE_WRITE_ERROR;  // ASCII here, binary flag not yet set
    long ft, ds;
    if( !in.ascii_long( ft ) || !in.ascii_long( ds ) ) return MB_FILE_WRITE_ERROR;
    if( ft == 1 )
    {
        in.skip_newline();  // single newline before the binary int
        int one;
        if( !in.raw( &one, sizeof( int ) ) ) return MB_FILE_WRITE_ERROR;
        if( one != 1 )
        {
            unsigned char* p = reinterpret_cast< unsigned char* >( &one );
            std::reverse( p, p + sizeof( int ) );
            if( one != 1 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad endianness marker" );
            in.swap = true;
        }
        in.binary = true;
    }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $MeshFormat" );
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_physical_names( const std::string& sec )
{
    long n;
    if( !in.ascii_long( n ) ) return MB_FILE_WRITE_ERROR;
    for( long i = 0; i < n; ++i )
    {
        std::string l;
        if( !in.line( l ) ) return MB_FILE_WRITE_ERROR;
        int d, t;
        std::istringstream ls( l );
        if( !( ls >> d >> t ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, "bad physical name: " << l );
        // the name is everything between the first and the last double quote
        std::string name;
        const size_t a = l.find( '"' );
        const size_t b = ( a == std::string::npos ) ? a : l.rfind( '"' );
        if( a != std::string::npos && b > a ) name = l.substr( a + 1, b - a - 1 );
        phys_names[std::make_pair( d, t )] = name;
    }
    if( !in.expect_end( sec ) ) return MB_FILE_WRITE_ERROR;
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_entities( const std::string& sec )
{
    const bool pe = ( sec == "PartitionedEntities" );
    if( pe )
    {
        uint64_t npart, nghost;
        if( !in.one_size( npart ) || !in.one_size( nghost ) ) return MB_FILE_WRITE_ERROR;
        for( uint64_t i = 0; i < nghost; ++i )
        {
            int g[2];
            if( !in.ints( g, 2 ) ) return MB_FILE_WRITE_ERROR;
        }
    }
    uint64_t cnt[4];
    if( !in.sizes( cnt, 4 ) ) return MB_FILE_WRITE_ERROR;
    for( int d = 0; d < 4; ++d )
        for( uint64_t i = 0; i < cnt[d]; ++i )
        {
            ErrorCode rval = read_entity( d, pe );
            if( MB_SUCCESS != rval ) return rval;
        }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $" << sec );
    return MB_SUCCESS;
}

// One record of $Entities or $PartitionedEntities, of dimension d
ErrorCode ReadGmsh::MshParse::read_entity( int d, bool partitioned )
{
    int tag;
    if( !in.one_int( tag ) ) return MB_FILE_WRITE_ERROR;
    MshEntity& e = ents[std::make_pair( d, tag )];
    if( partitioned )
    {
        int pdt[2];
        uint64_t np;
        if( !in.ints( pdt, 2 ) || !in.one_size( np ) ) return MB_FILE_WRITE_ERROR;
        e.parentDim = pdt[0];
        e.parentTag = pdt[1];
        e.parts.resize( np );
        if( np && !in.ints( &e.parts[0], np ) ) return MB_FILE_WRITE_ERROR;
    }
    // points: 3 coordinates (4.1+) or a 6 value box (4.0); others: 6 value box
    double box[6];
    if( !in.doubles( box, ( d == 0 && version >= 4.1 ) ? 3 : 6 ) ) return MB_FILE_WRITE_ERROR;
    uint64_t nphys;
    if( !in.one_size( nphys ) ) return MB_FILE_WRITE_ERROR;
    e.phys.resize( nphys );
    if( nphys && !in.ints( &e.phys[0], nphys ) ) return MB_FILE_WRITE_ERROR;
    if( d == 0 ) return MB_SUCCESS;
    // bounding entities, then (MSH 4.2) embedded entities as dim/tag pairs
    uint64_t nb;
    if( !in.one_size( nb ) ) return MB_FILE_WRITE_ERROR;
    std::vector< int > b( nb );
    if( nb && !in.ints( &b[0], nb ) ) return MB_FILE_WRITE_ERROR;
    if( version >= 4.2 - 1e-9 )
    {
        uint64_t nemb;
        if( !in.one_size( nemb ) ) return MB_FILE_WRITE_ERROR;
        std::vector< int > em( 2 * nemb );
        if( nemb && !in.ints( &em[0], 2 * nemb ) ) return MB_FILE_WRITE_ERROR;
    }
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_nodes4( const std::string& sec )
{
    uint64_t hdr[4] = { 0, 0, 0, 0 };
    if( !in.sizes( hdr, version >= 4.1 ? 4 : 2 ) ) return MB_FILE_WRITE_ERROR;
    node_ids.reserve( hdr[1] );
    xyz.reserve( 3 * hdr[1] );
    for( uint64_t b = 0; b < hdr[0]; ++b )
    {
        int h[3];
        uint64_t n;
        if( !in.ints( h, 3 ) || !in.one_size( n ) ) return MB_FILE_WRITE_ERROR;
        const int dim = ( version >= 4.1 ) ? h[0] : h[1];
        if( dim < 0 || dim > 3 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad entity dimension " << dim );
        const int npar = h[2] ? dim : 0;  // parametric coordinates per node (at most 3)
        if( version >= 4.1 )
        {
            size_t off = node_ids.size();
            node_ids.resize( off + n );
            if( n && !in.sizes( &node_ids[off], n ) ) return MB_FILE_WRITE_ERROR;
            std::vector< double > c( ( 3 + npar ) * n );
            if( n && !in.doubles( &c[0], c.size() ) ) return MB_FILE_WRITE_ERROR;
            for( uint64_t i = 0; i < n; ++i )
                xyz.insert( xyz.end(), &c[( 3 + npar ) * i], &c[( 3 + npar ) * i] + 3 );
            continue;
        }
        for( uint64_t i = 0; i < n; ++i )  // 4.0 ASCII: tag x y z [u v w] per node
        {
            uint64_t id;
            double c[6];
            if( !in.one_size( id ) || !in.doubles( c, 3 + npar ) ) return MB_FILE_WRITE_ERROR;
            node_ids.push_back( id );
            xyz.insert( xyz.end(), c, c + 3 );
        }
    }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $Nodes" );
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_elements4( const std::string& sec )
{
    uint64_t hdr[4] = { 0, 0, 0, 0 };
    if( !in.sizes( hdr, version >= 4.1 ? 4 : 2 ) ) return MB_FILE_WRITE_ERROR;
    for( uint64_t b = 0; b < hdr[0]; ++b )
    {
        int h[3];
        uint64_t n;
        if( !in.ints( h, 3 ) || !in.one_size( n ) ) return MB_FILE_WRITE_ERROR;
        MshBlock blk;
        blk.dim  = ( version >= 4.1 ) ? h[0] : h[1];
        blk.tag  = ( version >= 4.1 ) ? h[1] : h[0];
        blk.type = h[2];
        int nn   = gmsh_num_nodes( blk.type );
        if( nn <= 0 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": unknown element type " << blk.type );
        std::vector< uint64_t > rec( ( 1 + nn ) * n );
        if( n && !in.sizes( &rec[0], rec.size() ) ) return MB_FILE_WRITE_ERROR;
        blk.ids.resize( n );
        blk.conn.resize( nn * n );
        for( uint64_t i = 0; i < n; ++i )
        {
            blk.ids[i] = rec[( 1 + nn ) * i];
            std::copy( &rec[( 1 + nn ) * i + 1], &rec[( 1 + nn ) * i + 1] + nn, &blk.conn[nn * i] );
        }
        blocks.push_back( std::move( blk ) );
    }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $Elements" );
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_nodes2( const std::string& sec )  // MSH 2, ASCII or binary
{
    long n;
    if( !in.ascii_long( n ) ) return MB_FILE_WRITE_ERROR;
    if( in.binary ) in.skip_newline();
    node_ids.resize( n );
    xyz.resize( 3 * n );
    for( long i = 0; i < n; ++i )
    {
        if( in.binary )
        {
            int id;
            if( !in.one_int( id ) ) return MB_FILE_WRITE_ERROR;
            node_ids[i] = id;
        }
        else if( !in.one_size( node_ids[i] ) )
            return MB_FILE_WRITE_ERROR;
        if( !in.doubles( &xyz[3 * i], 3 ) ) return MB_FILE_WRITE_ERROR;
    }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $Nodes" );
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_elements2( const std::string& sec )  // MSH 2 binary
{
    long n;
    if( !in.ascii_long( n ) ) return MB_FILE_WRITE_ERROR;
    in.skip_newline();
    long done = 0;
    while( done < n )
    {
        int h[3];  // type, number following, number of tags
        if( !in.ints( h, 3 ) ) return MB_FILE_WRITE_ERROR;
        int nn = gmsh_num_nodes( h[0] );
        if( nn <= 0 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": unknown element type " << h[0] );
        // Gmsh may write one header per element: append to the previous
        // block when the type is the same, so that MOAB gets one sequence.
        if( blocks.empty() || blocks.back().type != h[0] || blocks.back().dim != -1 )
        {
            blocks.push_back( MshBlock() );
            blocks.back().type = h[0];
        }
        MshBlock& blk = blocks.back();
        const int nt  = h[2];
        std::vector< int > rec( 1 + nt + nn );
        for( int i = 0; i < h[1]; ++i )
        {
            if( !in.ints( &rec[0], rec.size() ) ) return MB_FILE_WRITE_ERROR;
            blk.ids.push_back( rec[0] );
            blk.phys.push_back( nt > 0 ? rec[1] : 0 );
            blk.geom.push_back( nt > 1 ? rec[2] : 0 );
            // 2.2: ntags = 2 + 1 + npart: [phys, elem, npart, owner, -ghost...]
            // 2.0/2.1: [phys, elem, partition]
            if( version >= 2.2 - 1e-9 )
                blk.part.push_back( nt > 3 ? rec[4] : 0 );
            else
                blk.part.push_back( nt > 2 ? rec[3] : 0 );
            for( int k = 0; k < nn; ++k )
                blk.conn.push_back( (uint64_t)rec[1 + nt + k] );
        }
        done += h[1];
    }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $Elements" );
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::MshParse::read_elements2_ascii( const std::string& sec )  // MSH 2 ASCII
{
    long n;
    if( !in.ascii_long( n ) ) return MB_FILE_WRITE_ERROR;
    MshBlock* blk = 0;
    std::vector< int > tags;
    for( long i = 0; i < n; ++i )
    {
        int h[3];  // number, type, number of tags
        if( !in.ints( h, 3 ) ) return MB_FILE_WRITE_ERROR;
        const int nn = gmsh_num_nodes( h[1] );
        if( nn <= 0 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": unknown element type " << h[1] );
        tags.resize( h[2] );
        if( h[2] && !in.ints( &tags[0], h[2] ) ) return MB_FILE_WRITE_ERROR;
        if( !blk || blk->type != h[1] )
        {
            blocks.push_back( MshBlock() );
            blk       = &blocks.back();
            blk->type = h[1];
        }
        blk->ids.push_back( h[0] );
        blk->phys.push_back( h[2] > 0 ? tags[0] : 0 );
        blk->geom.push_back( h[2] > 1 ? tags[1] : 0 );
        if( version >= 2.2 - 1e-9 )
            blk->part.push_back( h[2] > 3 ? tags[3] : 0 );  // [phys, elem, npart, owner, -ghost...]
        else
            blk->part.push_back( h[2] > 2 ? tags[2] : 0 );  // [phys, elem, partition]
        const size_t off = blk->conn.size();
        blk->conn.resize( off + nn );
        if( !in.sizes( &blk->conn[off], nn ) ) return MB_FILE_WRITE_ERROR;
    }
    if( !in.expect_end( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": bad $Elements" );
    return MB_SUCCESS;
}

// $Periodic, $GhostElements, $Parametrizations, $Edges, $Faces, $NodeData, ...:
// not used by MOAB yet.
ErrorCode ReadGmsh::MshParse::skip_other( const std::string& sec )
{
    if( sec == "Polytopes" )
        MB_SET_ERR( MB_NOT_IMPLEMENTED, filename << ": polygons/polyhedra ($Polytopes) are not supported" );
    if( !in.skip_section( sec ) ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": unterminated $" << sec );
    return MB_SUCCESS;
}

// Attach per element physical / geometric / partition data for MSH 4, which
// keeps them on the classifying entity.
void ReadGmsh::MshParse::attach_entity_data()
{
    if( !v4 ) return;
    for( MshBlock& b : blocks )
    {
        std::map< std::pair< int, int >, MshEntity >::const_iterator it = ents.find( std::make_pair( b.dim, b.tag ) );
        const MshEntity* e = ( it == ents.end() ) ? 0 : &it->second;
        b.phys.assign( b.ids.size(), ( e && !e->phys.empty() ) ? e->phys[0] : 0 );
        const int gtag = ( e && e->parentDim >= 0 ) ? e->parentTag : b.tag;
        b.geom.assign( b.ids.size(), gtag );
        b.part.assign( b.ids.size(), ( e && !e->parts.empty() ) ? e->parts[0] : 0 );
        // extra physical groups of the entity: recorded for set creation
        b.extra_phys = e ? e->phys : std::vector< int >();
        b.geom_dim   = ( e && e->parentDim >= 0 ) ? e->parentDim : b.dim;
    }
}

// Subset options: MATERIAL_SET and/or PARALLEL_PARTITION values, or a part number
ErrorCode ReadGmsh::parse_subset( const ReaderIface::SubsetList* subset_list,
                                  std::set< int >& want_mat,
                                  bool& by_mat,
                                  std::set< int >& want_part,
                                  bool& by_part,
                                  int& num_parts,
                                  int& part_number )
{
    by_mat = by_part = false;
    num_parts = part_number = 0;
    if( !subset_list ) return MB_SUCCESS;
    for( int i = 0; i < subset_list->tag_list_length; ++i )
    {
        const ReaderIface::IDTag& t = subset_list->tag_list[i];
        std::set< int >* dst        = nullptr;
        if( t.tag_name && !strcmp( t.tag_name, MATERIAL_SET_TAG_NAME ) )
        {
            dst    = &want_mat;
            by_mat = true;
        }
        else if( t.tag_name && !strcmp( t.tag_name, PARALLEL_PARTITION_TAG_NAME ) )
        {
            dst     = &want_part;
            by_part = ( t.num_tag_values > 0 );
        }
        else
            MB_SET_ERR( MB_UNSUPPORTED_OPERATION, "Gmsh subset read supports only MATERIAL_SET and "
                                                  "PARALLEL_PARTITION" );
        dst->insert( t.tag_values, t.tag_values + t.num_tag_values );
    }
    num_parts   = subset_list->num_parts;
    part_number = subset_list->part_number;
    return MB_SUCCESS;
}

ErrorCode ReadGmsh::load_file_blocks( const char* filename,
                                      const FileOptions& opts,
                                      const ReaderIface::SubsetList* subset_list,
                                      const Tag* file_id_tag,
                                      double version,
                                      int file_type,
                                      int data_size )
{
    const bool v4 = version >= 4.0;
    if( v4 && version < 4.1 && file_type == 1 )
        MB_SET_ERR( MB_NOT_IMPLEMENTED, filename << ": binary MSH 4.0 is not supported (Gmsh writes 4.0 in ASCII only)" );
    if( v4 && version > 4.2 + 1e-9 )
        MB_SET_ERR( MB_FILE_DOES_NOT_EXIST, filename << ": unknown MSH format version " << version );
    if( data_size != 8 && data_size != 4 )
        MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": unsupported data size " << data_size );

    std::set< int > want_mat, want_part;
    bool by_mat, by_part;
    int num_parts, part_number;
    ErrorCode rval = parse_subset( subset_list, want_mat, by_mat, want_part, by_part, num_parts, part_number );MB_CHK_ERR( rval );
    // Gmsh partitions are numbered from 1 and PARALLEL_PARTITION sets keep that
    // numbering. PARTITION_BY_RANK passes the rank as the value; with
    // GMSH_PARTITION_BASE=1 the value v then selects Gmsh partition v+1.
    int part_base = 0;
    {
        int b;
        if( MB_SUCCESS == opts.get_int_option( "GMSH_PARTITION_BASE", b ) ) part_base = b;
    }
    bool skip_unsupported = ( MB_SUCCESS == opts.get_null_option( "GMSH_SKIP_UNSUPPORTED" ) );

    std::ifstream file( filename, file_type ? ( std::ios::in | std::ios::binary ) : std::ios::in );
    if( !file ) MB_SET_ERR( MB_FILE_DOES_NOT_EXIST, filename << ": cannot open file" );
    MshParse parse( file.rdbuf(), filename, version, data_size );

    std::string tok;
    while( parse.in.token( tok ) )
    {
        if( tok.size() < 2 || tok[0] != '$' ) MB_SET_ERR( MB_FILE_WRITE_ERROR, filename << ": expected a section, got " << tok );
        if( parse.in.binary ) parse.in.skip_newline();  // the newline that ends the section header line
        rval = parse.read_section( tok.substr( 1 ) );
        if( MB_SUCCESS != rval ) return rval;
    }
    parse.attach_entity_data();

    return commit_blocks( filename, parse.node_ids, parse.xyz, parse.blocks, parse.phys_names, want_mat, by_mat,
                          want_part, by_part, num_parts, part_number, part_base, skip_unsupported, file_id_tag );
}

int ReadGmsh::gmsh_num_nodes( int type )
{
    // node counts of the Gmsh element types MOAB knows, plus common ones it
    // cannot store (so that their blocks can be skipped or reported)
    static const int extra[][2] = { { 92, 64 }, { 93, 125 } };  // from the Gmsh 5.0.0 manual, sec. 10.1
    static const int nn[] = { 0, 2, 3, 4, 4, 8, 6, 5, 3, 6, 9, 10, 27, 18, 14, 1, 8, 20, 15, 13,
                              9, 10, 12, 15, 15, 21, 4, 5, 6, 20, 35, 56 };
    const int n_nn        = (int)( sizeof( nn ) / sizeof( nn[0] ) );
    if( type > 0 && type < n_nn && (unsigned)type < GmshUtil::numGmshElemType ) return nn[type];
    for( unsigned i = 0; i < sizeof( extra ) / sizeof( extra[0] ); ++i )
        if( extra[i][0] == type ) return extra[i][1];
    return -1;
}

ErrorCode ReadGmsh::commit_blocks( const char* filename,
                                   const std::vector< uint64_t >& node_ids,
                                   const std::vector< double >& xyz,
                                   std::vector< MshBlock >& blocks,
                                   const std::map< std::pair< int, int >, std::string >& phys_names,
                                   const std::set< int >& want_mat,
                                   bool by_mat,
                                   const std::set< int >& want_part,
                                   bool by_part,
                                   int num_parts,
                                   int part_number,
                                   int part_base,
                                   bool skip_unsupported,
                                   const Tag* file_id_tag )
{
    ErrorCode rval;
    const size_t nnodes = node_ids.size();

    // ---- node tag -> index (dense vector when the numbering is dense)
    uint64_t mn = UINT64_MAX, mx = 0;
    for( uint64_t t : node_ids )
    {
        mn = std::min( mn, t );
        mx = std::max( mx, t );
    }
    if( nnodes && mx > (uint64_t)INT_MAX )
        MB_SET_ERR( MB_INDEX_OUT_OF_RANGE, filename << ": node tag " << mx << " exceeds the int range of GLOBAL_ID" );
    const bool dense = nnodes && ( mx - mn + 1 ) <= 2 * nnodes;
    std::vector< int64_t > dense_map;
    std::unordered_map< uint64_t, int64_t > sparse_map;
    if( dense )
    {
        dense_map.assign( mx - mn + 1, -1 );
        for( size_t i = 0; i < nnodes; ++i )
        {
            if( dense_map[node_ids[i] - mn] >= 0 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, "Duplicate node tag " << node_ids[i] );
            dense_map[node_ids[i] - mn] = i;
        }
    }
    else
        for( size_t i = 0; i < nnodes; ++i )
            if( !sparse_map.insert( std::make_pair( node_ids[i], (int64_t)i ) ).second )
                MB_SET_ERR( MB_FILE_WRITE_ERROR, "Duplicate node tag " << node_ids[i] );
    auto node_index = [&]( uint64_t t ) -> int64_t {
        if( dense ) return ( t < mn || t > mx ) ? -1 : dense_map[t - mn];
        auto i = sparse_map.find( t );
        return i == sparse_map.end() ? -1 : i->second;
    };

    // ---- element selection
    // Partition p (Gmsh numbering, from 1) is kept when:
    //  - explicit values only: p - part_base is one of them (part_base 0 by default;
    //    GMSH_PARTITION_BASE=1 with PARTITION_BY_RANK makes rank r read partition r+1);
    //  - num_parts only (READ_PART without values): (p-1) % num_parts == part_number;
    //  - both: the sorted values are dealt round robin over the parts.
    std::set< int > eff = want_part;
    if( num_parts > 0 && by_part )
    {
        eff.clear();
        int i = 0;
        for( std::set< int >::const_iterator v = want_part.begin(); v != want_part.end(); ++v, ++i )
            if( i % num_parts == part_number ) eff.insert( *v );
    }
    auto keep_part = [&]( int p ) {
        if( by_part ) return eff.count( p - part_base ) > 0;
        if( num_parts > 0 ) return p > 0 && ( p - 1 ) % num_parts == part_number;
        return true;
    };
    std::vector< char > used( nnodes, ( by_mat || by_part || num_parts ) ? 0 : 1 );
    for( MshBlock& b : blocks )
    {
        b.keep.assign( b.ids.size(), 1 );
        const int nn = gmsh_num_nodes( b.type );
        const bool known =
            (unsigned)b.type < GmshUtil::numGmshElemType && GmshUtil::gmshElemTypes[b.type].mb_type != MBMAXTYPE;
        if( !known )
        {
            if( !skip_unsupported )
                MB_SET_ERR( MB_NOT_IMPLEMENTED, filename << ": Gmsh element type " << b.type << " (" << nn
                                                         << " nodes) has no MOAB equivalent; use option "
                                                            "GMSH_SKIP_UNSUPPORTED to skip it" );
            std::fill( b.keep.begin(), b.keep.end(), 0 );
            continue;
        }
        for( size_t i = 0; i < b.ids.size(); ++i )
        {
            bool k = true;
            if( by_mat )
            {
                k = want_mat.count( b.phys[i] ) > 0;
                for( int p : b.extra_phys )
                    k = k || want_mat.count( p );
            }
            if( k && ( by_part || num_parts ) ) k = keep_part( b.part[i] );
            b.keep[i] = k;
            if( k )
                for( int j = 0; j < nn; ++j )
                {
                    int64_t ix = node_index( b.conn[nn * i + j] );
                    if( ix < 0 ) MB_SET_ERR( MB_FILE_WRITE_ERROR, "Element " << b.ids[i] << " uses unknown node " << b.conn[nn * i + j] );
                    used[ix] = 1;
                }
        }
    }

    // ---- vertices
    std::vector< EntityHandle > vhandle( nnodes, 0 );
    size_t nused = std::count( used.begin(), used.end(), (char)1 );
    if( nused )
    {
        std::vector< double* > arrays;
        EntityHandle start;
        rval = readMeshIface->get_node_coords( 3, (int)nused, MB_START_ID, start, arrays );MB_CHK_ERR( rval );
        std::vector< int > gids( nused );
        std::vector< EntityHandle > hs( nused );
        size_t k = 0;
        for( size_t i = 0; i < nnodes; ++i )
            if( used[i] )
            {
                arrays[0][k] = xyz[3 * i];
                arrays[1][k] = xyz[3 * i + 1];
                arrays[2][k] = xyz[3 * i + 2];
                vhandle[i]   = start + k;
                hs[k]        = start + k;
                gids[k]      = (int)node_ids[i];
                ++k;
            }
        rval = mdbImpl->tag_set_data( globalId, &hs[0], (int)nused, &gids[0] );MB_CHK_ERR( rval );
        if( file_id_tag )
        {
            rval = set_file_ids( *file_id_tag, &hs[0], nused, &gids[0] );MB_CHK_ERR( rval );
        }
    }

    // ---- elements, one MOAB sequence per kept run of a block
    for( MshBlock& b : blocks )
    {
        const int nn = gmsh_num_nodes( b.type );
        std::vector< int > ids, mats, geoms, parts;
        std::vector< EntityHandle > conn;
        for( size_t i = 0; i < b.ids.size(); ++i )
        {
            if( !b.keep[i] ) continue;
            if( b.ids[i] > (uint64_t)INT_MAX )
                MB_SET_ERR( MB_INDEX_OUT_OF_RANGE, filename << ": element tag " << b.ids[i] << " exceeds the int range of GLOBAL_ID" );
            ids.push_back( (int)b.ids[i] );
            mats.push_back( b.phys[i] );
            geoms.push_back( b.geom[i] );
            parts.push_back( b.part[i] );
            for( int j = 0; j < nn; ++j )
                conn.push_back( vhandle[node_index( b.conn[nn * i + j] )] );
        }
        if( ids.empty() ) continue;
        const GmshElemType& et = GmshUtil::gmshElemTypes[b.type];
        Range elems;
        rval = create_elements( et, ids, mats, geoms, parts, conn, file_id_tag, b.geom_dim, &elems );MB_CHK_ERR( rval );
        // extra physical groups of the classifying entity (an entity can be in several)
        for( size_t p = 1; p < b.extra_phys.size(); ++p )
        {
            std::vector< int > m( ids.size(), b.extra_phys[p] );
            rval = create_sets( et.mb_type, elems, m, 0 );MB_CHK_ERR( rval );
        }
    }

    rval = set_physical_names( phys_names );MB_CHK_ERR( rval );

    rval = create_geometric_topology();
    geomSets.clear();
    return rval;
}

ErrorCode ReadGmsh::set_physical_names( const std::map< std::pair< int, int >, std::string >& phys_names )
{
    if( phys_names.empty() ) return MB_SUCCESS;
    Tag mat, name;
    if( MB_SUCCESS != mdbImpl->tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat ) ) return MB_SUCCESS;
    ErrorCode rval = mdbImpl->tag_get_handle( NAME_TAG_NAME, NAME_TAG_SIZE, MB_TYPE_OPAQUE, name,
                                              MB_TAG_SPARSE | MB_TAG_CREAT );MB_CHK_ERR( rval );
    for( std::map< std::pair< int, int >, std::string >::const_iterator pn = phys_names.begin(); pn != phys_names.end();
         ++pn )
    {
        Range sets;
        const void* v[] = { &pn->first.second };
        rval = mdbImpl->get_entities_by_type_and_tag( 0, MBENTITYSET, &mat, v, 1, sets );MB_CHK_ERR( rval );
        // NAME holds NAME_TAG_SIZE bytes: keep at most NAME_TAG_SIZE - 1 characters
        // so that the value stays null terminated
        std::vector< char > buf( NAME_TAG_SIZE, 0 );
        std::copy_n( pn->second.begin(), std::min< size_t >( pn->second.size(), NAME_TAG_SIZE - 1 ), buf.begin() );
        for( Range::iterator s = sets.begin(); s != sets.end(); ++s )
        {
            rval = mdbImpl->tag_set_data( name, &*s, 1, &buf[0] );MB_CHK_ERR( rval );
        }
    }
    return MB_SUCCESS;
}

}  // namespace moab
