/*
 * mesh_digest -- a canonical text form of a mesh file, for gold-standard comparison.
 *
 * Two files that describe the same mesh produce byte-identical digests, whatever order their
 * entities are stored in and whatever handles they were given; any change a user of the file
 * could observe changes the digest. The digest is plain text so that a gold file in the
 * repository shows, in its diff, exactly what a tool now does differently.
 *
 *   mesh_digest [--sections s1,s2,...] [--key coordinates] [--ignore-tags t1,t2,...]
 *               <mesh file> [<output file>]
 *
 *   --key coordinates   key elements by coordinate order even when GLOBAL_IDs are present;
 *                       for comparing a file with one a writer has numbered (Exodus numbers
 *                       every element it writes)
 *   --ignore-tags       leave these tags out of the element section
 *
 * Sections (default: all of them, in this order):
 *   counts    number of vertices and of elements of each type
 *   elements  one line per element of the highest dimension present:
 *               E <key> <type> <nverts> x y z x y z ...    (connectivity order)
 *             followed by one line per tag the element carries:
 *               T <key> <tag name> v v v ...
 *             <key> is the element's GLOBAL_ID when every element has a distinct one, and its
 *             position in coordinate order otherwise; lines are sorted by key.
 *   sets      for each of PARALLEL_PARTITION, MATERIAL_SET, NEUMANN_SET, DIRICHLET_SET:
 *               S <tag name> <value> <n> key key ...        (sets sorted by value)
 *             listing the elements of the highest dimension the set contains, recursively;
 *             then, for lower-dimensional members (the faces of a side set, the nodes of a
 *             node set), one line each, sorted:
 *               SM <tag name> <value> <type> x y z ...     (vertex coordinates, connectivity order)
 *
 * Real values are written with %.17g, which round-trips every double and is portable across
 * C libraries. Tags that hold entity handles, and MOAB-internal tags (names starting "__"),
 * are left out: their values are not properties of the mesh. So is a dense tag's value on an
 * entity that never set it (the tag's default).
 *
 * Exit status: 0 on success, 1 on usage error, 2 if the file cannot be read or written.
 */

#include "moab/Core.hpp"
#include "moab/CN.hpp"
#include "moab/Range.hpp"
#include "MBTagConventions.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace moab;

namespace
{

std::string fmt_real( double v )
{
    char buf[40];
    snprintf( buf, sizeof( buf ), "%.17g", v );
    return buf;
}

struct Elem
{
    EntityHandle h;
    std::vector< double > xyz;  // connectivity order
    long key;
};

// Values of one tag on one entity as text; false when the entity does not carry it or the tag
// holds something that is not a property of the mesh (handles).
bool tag_text( Interface& mb, Tag t, EntityHandle h, std::string& out )
{
    DataType dt;
    if( mb.tag_get_data_type( t, dt ) != MB_SUCCESS ) return false;
    if( dt == MB_TYPE_HANDLE ) return false;
    std::ostringstream os;
    if( dt == MB_TYPE_BIT )
    {
        unsigned char b = 0;
        if( mb.tag_get_data( t, &h, 1, &b ) != MB_SUCCESS ) return false;
        os << (int)b;
        out = os.str();
        return true;
    }
    const void* ptr = nullptr;
    int len         = 0;
    if( mb.tag_get_by_ptr( t, &h, 1, &ptr, &len ) != MB_SUCCESS || !ptr ) return false;
    // A dense tag reports its default on every entity that never set it: not information.
    {
        const void* def = nullptr;
        int deflen      = 0;
        if( mb.tag_get_default_value( t, def, deflen ) == MB_SUCCESS && def && deflen == len )
        {
            int bytes = 0;
            mb.tag_get_bytes( t, bytes );
            const int per = ( dt == MB_TYPE_OPAQUE ) ? 1 : ( dt == MB_TYPE_DOUBLE ? (int)sizeof( double ) : (int)sizeof( int ) );
            if( !memcmp( def, ptr, (size_t)len * per ) ) return false;
        }
    }
    switch( dt )
    {
        case MB_TYPE_INTEGER: {
            const int* v = static_cast< const int* >( ptr );
            for( int i = 0; i < len; ++i )
                os << ( i ? " " : "" ) << v[i];
            break;
        }
        case MB_TYPE_DOUBLE: {
            const double* v = static_cast< const double* >( ptr );
            for( int i = 0; i < len; ++i )
                os << ( i ? " " : "" ) << fmt_real( v[i] );
            break;
        }
        case MB_TYPE_OPAQUE: {
            // opaque tags are usually strings: printable bytes as they are, the rest escaped
            const unsigned char* v = static_cast< const unsigned char* >( ptr );
            os << '"';
            for( int i = 0; i < len && v[i]; ++i )
            {
                if( v[i] >= 32 && v[i] < 127 && v[i] != '"' && v[i] != '\\' )
                    os << (char)v[i];
                else
                {
                    char e[8];
                    snprintf( e, sizeof( e ), "\\x%02x", v[i] );
                    os << e;
                }
            }
            os << '"';
            break;
        }
        default:
            return false;
    }
    out = os.str();
    return true;
}

void usage( const char* argv0, std::ostream& os )
{
    os << "usage: " << argv0
       << " [--sections counts,elements,sets] [--key coordinates] [--ignore-tags t1,t2] <mesh> [<out>]\n";
}

}  // namespace

int main( int argc, char** argv )
{
    std::set< std::string > want = { "counts", "elements", "sets" };
    std::set< std::string > ignoreTags;
    bool forceCoordKey = false;
    std::vector< std::string > pos;
    for( int i = 1; i < argc; ++i )
    {
        if( !strcmp( argv[i], "--sections" ) && i + 1 < argc )
        {
            want.clear();
            std::stringstream ss( argv[++i] );
            std::string s;
            while( std::getline( ss, s, ',' ) )
            {
                if( s != "counts" && s != "elements" && s != "sets" )
                {
                    std::cerr << "mesh_digest: unknown section '" << s << "'\n";
                    return 1;
                }
                want.insert( s );
            }
        }
        else if( !strcmp( argv[i], "--key" ) && i + 1 < argc )
        {
            const std::string k = argv[++i];
            if( k != "coordinates" && k != "auto" )
            {
                std::cerr << "mesh_digest: --key takes 'coordinates' or 'auto'\n";
                return 1;
            }
            forceCoordKey = ( k == "coordinates" );
        }
        else if( !strcmp( argv[i], "--ignore-tags" ) && i + 1 < argc )
        {
            std::stringstream ss( argv[++i] );
            std::string t;
            while( std::getline( ss, t, ',' ) )
                ignoreTags.insert( t );
        }
        else if( !strcmp( argv[i], "-h" ) || !strcmp( argv[i], "--help" ) )
        {
            usage( argv[0], std::cout );
            return 0;
        }
        else
            pos.push_back( argv[i] );
    }
    if( pos.empty() || pos.size() > 2 )
    {
        usage( argv[0], std::cerr );
        return 1;
    }

    Core core;
    Interface& mb = core;
    if( mb.load_file( pos[0].c_str() ) != MB_SUCCESS )
    {
        std::cerr << "mesh_digest: cannot read " << pos[0] << "\n";
        return 2;
    }

    std::ostringstream out;
    out << "# MOAB mesh digest v1\n";

    int maxdim = 0;
    for( int d = 3; d >= 1; --d )
    {
        int n = 0;
        mb.get_number_entities_by_dimension( 0, d, n );
        if( n )
        {
            maxdim = d;
            break;
        }
    }

    // --- counts -------------------------------------------------------------------------
    if( want.count( "counts" ) )
    {
        int nv = 0;
        mb.get_number_entities_by_dimension( 0, 0, nv );
        out << "vertices " << nv << "\n";
        for( EntityType t = MBEDGE; t < MBENTITYSET; ++t )
        {
            int n = 0;
            mb.get_number_entities_by_type( 0, t, n );
            if( n ) out << "elements " << CN::EntityTypeName( t ) << " " << n << "\n";
        }
    }

    // --- elements of the highest dimension, keyed canonically ------------------------------
    Range elems;
    if( maxdim ) mb.get_entities_by_dimension( 0, maxdim, elems );
    std::vector< Elem > E;
    E.reserve( elems.size() );
    for( EntityHandle h : elems )
    {
        Elem e;
        e.h = h;
        std::vector< EntityHandle > conn;
        mb.get_connectivity( &h, 1, conn );
        e.xyz.resize( 3 * conn.size() );
        if( !conn.empty() ) mb.get_coords( conn.data(), conn.size(), e.xyz.data() );
        e.key = -1;
        E.push_back( e );
    }
    // GLOBAL_ID when every element has a distinct one, else position in coordinate order
    Tag gidTag  = mb.globalId_tag();
    bool useGid = !E.empty() && !forceCoordKey;
    {
        std::set< int > seen;
        for( Elem& e : E )
        {
            int g = 0;
            if( mb.tag_get_data( gidTag, &e.h, 1, &g ) != MB_SUCCESS || !seen.insert( g ).second )
            {
                useGid = false;
                break;
            }
            e.key = g;
        }
    }
    if( !useGid )
    {
        std::vector< size_t > idx( E.size() );
        for( size_t i = 0; i < idx.size(); ++i )
            idx[i] = i;
        std::stable_sort( idx.begin(), idx.end(), [&]( size_t a, size_t b ) {
            const EntityType ta = mb.type_from_handle( E[a].h ), tb = mb.type_from_handle( E[b].h );
            if( ta != tb ) return ta < tb;
            return E[a].xyz < E[b].xyz;
        } );
        for( size_t k = 0; k < idx.size(); ++k )
            E[idx[k]].key = (long)k;
    }
    std::sort( E.begin(), E.end(), []( const Elem& a, const Elem& b ) { return a.key < b.key; } );
    std::map< EntityHandle, long > keyOf;
    for( const Elem& e : E )
        keyOf[e.h] = e.key;

    if( want.count( "elements" ) )
    {
        out << "key " << ( useGid ? "GLOBAL_ID" : "coordinates" ) << "\n";
        std::vector< Tag > all;
        mb.tag_get_tags( all );
        std::map< std::string, Tag > etags;  // by name, so the order is canonical
        for( Tag t : all )
        {
            std::string name;
            mb.tag_get_name( t, name );
            if( name.compare( 0, 2, "__" ) == 0 ) continue;
            if( useGid && t == gidTag ) continue;  // it is the key
            if( ignoreTags.count( name ) ) continue;
            etags[name] = t;
        }
        for( const Elem& e : E )
        {
            out << "E " << e.key << " " << CN::EntityTypeName( mb.type_from_handle( e.h ) ) << " "
                << e.xyz.size() / 3;
            for( double v : e.xyz )
                out << " " << fmt_real( v );
            out << "\n";
            for( const auto& nt : etags )
            {
                std::string s;
                if( tag_text( mb, nt.second, e.h, s ) ) out << "T " << e.key << " " << nt.first << " " << s << "\n";
            }
        }
    }

    // --- the conventional sets -------------------------------------------------------------
    if( want.count( "sets" ) )
    {
        for( const char* sname :
             { PARALLEL_PARTITION_TAG_NAME, MATERIAL_SET_TAG_NAME, NEUMANN_SET_TAG_NAME, DIRICHLET_SET_TAG_NAME } )
        {
            Tag st;
            if( mb.tag_get_handle( sname, 1, MB_TYPE_INTEGER, st ) != MB_SUCCESS ) continue;
            Range sets;
            mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &st, nullptr, 1, sets );
            std::vector< std::pair< int, std::vector< long > > > rows;
            std::vector< std::string > lowLines;
            for( EntityHandle s : sets )
            {
                int val = 0;
                mb.tag_get_data( st, &s, 1, &val );
                Range contents;
                if( maxdim ) mb.get_entities_by_dimension( s, maxdim, contents, true );
                std::vector< long > keys;
                for( EntityHandle h : contents )
                {
                    auto it = keyOf.find( h );
                    if( it != keyOf.end() ) keys.push_back( it->second );
                }
                std::sort( keys.begin(), keys.end() );
                rows.emplace_back( val, keys );
                // members of lower dimension, identified by their vertex coordinates
                for( int d = 0; d < maxdim; ++d )
                {
                    Range low;
                    mb.get_entities_by_dimension( s, d, low, true );
                    for( EntityHandle h : low )
                    {
                        std::vector< EntityHandle > conn;
                        if( d == 0 )
                            conn.push_back( h );
                        else
                            mb.get_connectivity( &h, 1, conn );
                        std::vector< double > xyz( 3 * conn.size() );
                        if( !conn.empty() ) mb.get_coords( conn.data(), conn.size(), xyz.data() );
                        std::string line = std::string( "SM " ) + sname + " " + std::to_string( val ) + " " +
                                           CN::EntityTypeName( mb.type_from_handle( h ) );
                        for( double v : xyz )
                            line += " " + fmt_real( v );
                        lowLines.push_back( line );
                    }
                }
            }
            std::sort( rows.begin(), rows.end() );
            for( const auto& r : rows )
            {
                out << "S " << sname << " " << r.first << " " << r.second.size();
                for( long k : r.second )
                    out << " " << k;
                out << "\n";
            }
            std::sort( lowLines.begin(), lowLines.end() );
            for( const std::string& l : lowLines )
                out << l << "\n";
        }
    }

    if( pos.size() == 2 )
    {
        FILE* f = fopen( pos[1].c_str(), "w" );
        if( !f )
        {
            std::cerr << "mesh_digest: cannot write " << pos[1] << "\n";
            return 2;
        }
        fputs( out.str().c_str(), f );
        fclose( f );
    }
    else
        std::cout << out.str();
    return 0;
}
