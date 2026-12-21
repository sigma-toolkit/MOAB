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

// Block based Gmsh reader: subset options, the driver that runs the section
// readers, and the commit of the parsed blocks to MOAB.

#include "ReadGmshBlocks.hpp"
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
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>

namespace moab
{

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
