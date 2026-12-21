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

// Block based reader for MSH 4.0 (ASCII), 4.1 and 4.2 (ASCII and binary)
// and MSH 2.x binary: the section readers. Layout follows the Gmsh 5.0.0
// reference manual, sections 10.1 (MSH 4) and 10.3.1 (MSH 2, legacy).

#include "ReadGmshBlocks.hpp"
#include "moab/Interface.hpp"
#include "MBTagConventions.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>

namespace moab
{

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

}  // namespace moab
