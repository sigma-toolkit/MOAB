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
 * \file ReadGmshBlocks.hpp
 * \brief Types shared by the files of the block based Gmsh reader
 * (ReadGmshParse.cpp, ReadGmshCommit.cpp). Internal to ReadGmsh.
 */

#ifndef READ_GMSH_BLOCKS_HPP
#define READ_GMSH_BLOCKS_HPP

#include "ReadGmsh.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <streambuf>
#include <string>
#include <utility>
#include <vector>

namespace moab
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

}  // namespace moab

#endif
