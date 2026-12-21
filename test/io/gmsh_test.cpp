#include "TestUtil.hpp"
#include "moab/Core.hpp"
#include "moab/Range.hpp"
#include "MBTagConventions.hpp"
#include "MBParallelConventions.h"
#include "moab/FileOptions.hpp"
#include "ReadGmsh.hpp"
#include <cmath>
#include <algorithm>
#include <string>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

using namespace moab;

/* Input test file: gmsh2.msh
 *
 * Example version 2.0 ASCII input file from Gmsh 2.4 manual.
 */
#ifdef MESHDIR
static const char example[]  = STRINGIFY( MESHDIR ) "/io/gmsh2.msh";
static const char example2[] = STRINGIFY( MESHDIR ) "/io/airfoil_exterior.msh";
static const char example3[] = STRINGIFY( MESHDIR ) "/io/t1.msh";
static const char example4[] = STRINGIFY( MESHDIR ) "/io/ghosts.msh";
static const char example5[] = STRINGIFY( MESHDIR ) "/io/gmsh3.msh";
// Written by Gmsh 5.0.0: a unit square (98 nodes, 32 lines, 162 triangles;
// physical groups 10 "domain", 20 "south_east", 21 "north_west") in MSH 4.2
// ASCII, 4.1 binary and 2.2 binary, and a unit cube (347 nodes, 180 boundary
// triangles, 1182 tetrahedra) in 4 Metis partitions, MSH 4.1 binary.
static const char square42[]  = STRINGIFY( MESHDIR ) "/io/gmsh5_square_v42.msh";
static const char square41b[] = STRINGIFY( MESHDIR ) "/io/gmsh5_square_v41_bin.msh";
static const char square22b[] = STRINGIFY( MESHDIR ) "/io/gmsh5_square_v22_bin.msh";
static const char boxpart4[]  = STRINGIFY( MESHDIR ) "/io/gmsh5_box_part4_v41_bin.msh";
#else
static const char example[]  = "gmsh2.msh";
static const char example2[] = "airfoil_exterior.msh";
static const char example3[] = "t1.msh";
static const char example4[] = "ghosts.msh";
static const char example5[] = "gmsh3.msh";
static const char square42[]  = "gmsh5_square_v42.msh";
static const char square41b[] = "gmsh5_square_v41_bin.msh";
static const char square22b[] = "gmsh5_square_v22_bin.msh";
static const char boxpart4[]  = "gmsh5_box_part4_v41_bin.msh";
#endif

void test_read_nodes();
void test_read_quads();
void test_read_material_set();
void test_read_material_on_nodes();
void test_read_geom_set();
void test_read_airfoil();
void test_read_t1();
void test_read_fgh();  // file with ghosts id for partition
void test_read_subset_material_legacy();
void test_read_gmsh5_versions();
void test_read_subset_material();
void test_read_partitioned_msh4();
void test_read_physical_names_msh2();
void test_read_file_id_tag_int();
void test_read_file_id_tag_long();
void test_read_msh1_bad_node_count();
void test_read_legacy_reader_option();
void test_read_subset_unsupported();
void test_read_file_id_tag_bad_size();
void test_read_msh1_unknown_type();
void test_read_subset_skips_unsupported_type();

void read_file( Interface& moab, const char* input_file );

int main()
{
    int result = 0;

    result += RUN_TEST( test_read_nodes );
    result += RUN_TEST( test_read_quads );
    result += RUN_TEST( test_read_material_set );
    result += RUN_TEST( test_read_material_on_nodes );
    result += RUN_TEST( test_read_geom_set );

    result += RUN_TEST( test_read_airfoil );
    result += RUN_TEST( test_read_t1 );
    result += RUN_TEST( test_read_fgh );
    result += RUN_TEST( test_read_subset_material_legacy );
    result += RUN_TEST( test_read_gmsh5_versions );
    result += RUN_TEST( test_read_subset_material );
    result += RUN_TEST( test_read_partitioned_msh4 );
    result += RUN_TEST( test_read_physical_names_msh2 );
    result += RUN_TEST( test_read_file_id_tag_int );
    result += RUN_TEST( test_read_file_id_tag_long );
    result += RUN_TEST( test_read_msh1_bad_node_count );
    result += RUN_TEST( test_read_legacy_reader_option );
    result += RUN_TEST( test_read_subset_unsupported );
    result += RUN_TEST( test_read_file_id_tag_bad_size );
    result += RUN_TEST( test_read_msh1_unknown_type );
    result += RUN_TEST( test_read_subset_skips_unsupported_type );
    return result;
}

void read_file( Interface& moab, const char* input_file )
{
    ErrorCode rval;
    rval = moab.load_file( input_file );CHECK_ERR( rval );
}

void test_read_nodes()
{
    const double eps = 1e-100;
    ErrorCode rval;
    Core moab;
    Interface& mb = moab;
    read_file( moab, example );

    std::vector< EntityHandle > nodes;
    rval = mb.get_entities_by_type( 0, MBVERTEX, nodes );CHECK_ERR( rval );
    CHECK_EQUAL( (size_t)6, nodes.size() );

    Tag id_tag = mb.globalId_tag();

    std::vector< int > ids( nodes.size() );
    rval = mb.tag_get_data( id_tag, &nodes[0], nodes.size(), &ids[0] );CHECK_ERR( rval );

    std::vector< int > sorted_ids( ids );
    std::sort( sorted_ids.begin(), sorted_ids.end() );

    std::vector< double > coords( 3 * nodes.size() );
    rval = mb.get_coords( &nodes[0], nodes.size(), &coords[0] );CHECK_ERR( rval );

    int idx, pos = 0;
    CHECK_EQUAL( pos + 1, sorted_ids[pos] );
    idx = std::find( ids.begin(), ids.end(), pos + 1 ) - ids.begin();
    CHECK_REAL_EQUAL( coords[3 * idx + 0], 0.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 1], 0.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 2], 0.0, eps );

    ++pos;
    CHECK_EQUAL( pos + 1, sorted_ids[pos] );
    idx = std::find( ids.begin(), ids.end(), pos + 1 ) - ids.begin();
    CHECK_REAL_EQUAL( coords[3 * idx + 0], 1.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 1], 0.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 2], 0.0, eps );

    ++pos;
    CHECK_EQUAL( pos + 1, sorted_ids[pos] );
    idx = std::find( ids.begin(), ids.end(), pos + 1 ) - ids.begin();
    CHECK_REAL_EQUAL( coords[3 * idx + 0], 1.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 1], 1.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 2], 0.0, eps );

    ++pos;
    CHECK_EQUAL( pos + 1, sorted_ids[pos] );
    idx = std::find( ids.begin(), ids.end(), pos + 1 ) - ids.begin();
    CHECK_REAL_EQUAL( coords[3 * idx + 0], 0.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 1], 1.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 2], 0.0, eps );

    ++pos;
    CHECK_EQUAL( pos + 1, sorted_ids[pos] );
    idx = std::find( ids.begin(), ids.end(), pos + 1 ) - ids.begin();
    CHECK_REAL_EQUAL( coords[3 * idx + 0], 2.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 1], 0.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 2], 0.0, eps );

    ++pos;
    CHECK_EQUAL( pos + 1, sorted_ids[pos] );
    idx = std::find( ids.begin(), ids.end(), pos + 1 ) - ids.begin();
    CHECK_REAL_EQUAL( coords[3 * idx + 0], 2.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 1], 1.0, eps );
    CHECK_REAL_EQUAL( coords[3 * idx + 2], 0.0, eps );
}

void test_read_quads()
{
    ErrorCode rval;
    Core moab;
    Interface& mb = moab;
    read_file( moab, example );

    std::vector< EntityHandle > quads;
    rval = mb.get_entities_by_type( 0, MBQUAD, quads );CHECK_ERR( rval );
    CHECK_EQUAL( (size_t)2, quads.size() );

    Tag id_tag = mb.globalId_tag();

    std::vector< int > ids( quads.size() );
    rval = mb.tag_get_data( id_tag, &quads[0], quads.size(), &ids[0] );CHECK_ERR( rval );

    if( ids[0] != 1 )
    {
        std::swap( ids[0], ids[1] );
        std::swap( quads[0], quads[1] );
    }

    int vtx_ids[4];
    const EntityHandle* conn;
    int len;

    const int conn1[] = { 1, 2, 3, 4 };
    int pos           = 0;
    CHECK_EQUAL( pos + 1, ids[pos] );
    rval = mb.get_connectivity( quads[pos], conn, len );CHECK_ERR( rval );
    CHECK_EQUAL( 4, len );
    rval = mb.tag_get_data( id_tag, conn, len, vtx_ids );CHECK_ERR( rval );
    CHECK_ARRAYS_EQUAL( conn1, 4, vtx_ids, len );

    const int conn2[] = { 2, 5, 6, 3 };
    ++pos;
    CHECK_EQUAL( pos + 1, ids[pos] );
    rval = mb.get_connectivity( quads[pos], conn, len );CHECK_ERR( rval );
    CHECK_EQUAL( 4, len );
    rval = mb.tag_get_data( id_tag, conn, len, vtx_ids );CHECK_ERR( rval );
    CHECK_ARRAYS_EQUAL( conn2, 4, vtx_ids, len );
}

void test_read_material_set()
{
    ErrorCode rval;
    Core moab;
    Interface& mb = moab;
    read_file( moab, example );

    Tag mat_tag;
    rval = mb.tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat_tag );CHECK_ERR( rval );

    Range sets;
    rval = mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat_tag, 0, 1, sets );CHECK_ERR( rval );
    CHECK_EQUAL( 1, (int)sets.size() );
    EntityHandle set = sets.front();

    int id;
    rval = mb.tag_get_data( mat_tag, &set, 1, &id );CHECK_ERR( rval );
    CHECK_EQUAL( 99, id );

    std::vector< EntityHandle > quads, contents;
    rval = mb.get_entities_by_type( 0, MBQUAD, quads );CHECK_ERR( rval );
    rval = mb.get_entities_by_handle( set, contents );CHECK_ERR( rval );
    std::sort( quads.begin(), quads.end() );
    std::sort( contents.begin(), contents.end() );
    CHECK_EQUAL( quads, contents );
}

void test_read_material_on_nodes()
{
    ErrorCode rval;
    Core moab;
    Interface& mb = moab;
    read_file( moab, example5 );

    Tag mat_tag;
    rval = mb.tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat_tag );CHECK_ERR( rval );

    Range sets;
    rval = mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat_tag, 0, 1, sets );CHECK_ERR( rval );
    CHECK_EQUAL( 2, (int)sets.size() );

    EntityHandle set_101 = sets.front();
    EntityHandle set_102 = sets.back();

    int id;
    rval = mb.tag_get_data( mat_tag, &set_101, 1, &id );CHECK_ERR( rval );
    CHECK_EQUAL( 101, id );

    rval = mb.tag_get_data( mat_tag, &set_102, 1, &id );CHECK_ERR( rval );
    CHECK_EQUAL( 102, id );
}

void test_read_geom_set()
{
    ErrorCode rval;
    Core moab;
    Interface& mb = moab;
    read_file( moab, example );

    Tag dim_tag, id_tag;
    rval = mb.tag_get_handle( GEOM_DIMENSION_TAG_NAME, 1, MB_TYPE_INTEGER, dim_tag );CHECK_ERR( rval );
    id_tag = mb.globalId_tag();

    Range sets;
    rval = mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &dim_tag, 0, 1, sets );CHECK_ERR( rval );
    CHECK_EQUAL( 1, (int)sets.size() );
    EntityHandle set = sets.front();

    int dim;
    rval = mb.tag_get_data( dim_tag, &set, 1, &dim );CHECK_ERR( rval );
    CHECK_EQUAL( 2, dim );

    int id;
    rval = mb.tag_get_data( id_tag, &set, 1, &id );CHECK_ERR( rval );
    CHECK_EQUAL( 3, id );

    std::vector< EntityHandle > quads, contents;
    rval = mb.get_entities_by_type( 0, MBQUAD, quads );CHECK_ERR( rval );
    rval = mb.get_entities_by_handle( set, contents );CHECK_ERR( rval );
    std::sort( quads.begin(), quads.end() );
    std::sort( contents.begin(), contents.end() );
    CHECK_EQUAL( quads, contents );
}

void test_read_airfoil()
{
    Core moab;
    read_file( moab, example2 );
}

void test_read_t1()
{
    Core moab;
    read_file( moab, example3 );
}

void test_read_fgh()
{
    Core moab;
    read_file( moab, example4 );  // it should find 3 partitions
    // read partition sets
    Tag ptag;
    ErrorCode rval = moab.tag_get_handle( "PARALLEL_PARTITION", ptag );CHECK_ERR( rval );
    Range psets;
    rval = moab.get_entities_by_type_and_tag( 0, MBENTITYSET, &ptag, 0, 1, psets );CHECK_ERR( rval );
    CHECK_EQUAL( 3, (int)psets.size() );
    Range ents_first_set;
    rval = moab.get_entities_by_handle( psets[0], ents_first_set );CHECK_ERR( rval );
    CHECK_EQUAL( (int)ents_first_set.size(), 98 );
}

// Subset read by MATERIAL_SET: t1.msh holds 70 lines in physical group 99 and
// 86 triangles in physical group 100. Only the elements of the requested group
// must be read, and the parser must not lose its place on skipped elements.
void test_read_subset_material_legacy()
{
    const int mats[]  = { 99, 100 };
    const int edges[] = { 70, 0 };
    const int tris[]  = { 0, 86 };
    for( int i = 0; i < 2; ++i )
    {
        Core moab;
        Interface& mb  = moab;
        ErrorCode rval = mb.load_file( example3, 0, 0, MATERIAL_SET_TAG_NAME, &mats[i], 1 );CHECK_ERR( rval );
        int n;
        rval = mb.get_number_entities_by_type( 0, MBEDGE, n );CHECK_ERR( rval );
        CHECK_EQUAL( edges[i], n );
        rval = mb.get_number_entities_by_type( 0, MBTRI, n );CHECK_ERR( rval );
        CHECK_EQUAL( tris[i], n );
    }
}
static int count_type( Interface& mb, EntityType t )
{
    int n          = 0;
    ErrorCode rval = mb.get_number_entities_by_type( 0, t, n );CHECK_ERR( rval );
    return n;
}

void test_read_gmsh5_versions()
{
    const char* files[] = { square42, square41b, square22b };
    for( int f = 0; f < 3; ++f )
    {
        Core moab;
        Interface& mb = moab;
        read_file( moab, files[f] );
        CHECK_EQUAL( 98, count_type( mb, MBVERTEX ) );
        CHECK_EQUAL( 32, count_type( mb, MBEDGE ) );
        CHECK_EQUAL( 162, count_type( mb, MBTRI ) );
        Tag mat, name;
        ErrorCode rval = mb.tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat );CHECK_ERR( rval );
        rval = mb.tag_get_handle( NAME_TAG_NAME, NAME_TAG_SIZE, MB_TYPE_OPAQUE, name );CHECK_ERR( rval );
        const int ids[]           = { 10, 20, 21 };
        const char* const names[] = { "domain", "south_east", "north_west" };
        const int sizes[]         = { 162, 16, 16 };
        for( int i = 0; i < 3; ++i )
        {
            Range sets;
            const void* v[] = { &ids[i] };
            rval            = mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat, v, 1, sets );CHECK_ERR( rval );
            CHECK_EQUAL( 1, (int)sets.size() );
            EntityHandle s = sets.front();
            std::vector< char > buf( NAME_TAG_SIZE + 1, 0 );  // one more byte keeps it null terminated
            rval = mb.tag_get_data( name, &s, 1, &buf[0] );CHECK_ERR( rval );
            CHECK_EQUAL( std::string( names[i] ), std::string( &buf[0] ) );
            int n;
            rval = mb.get_number_entities_by_handle( s, n );CHECK_ERR( rval );
            CHECK_EQUAL( sizes[i], n );
        }
    }
}

void test_read_subset_material()
{
    const char* files[] = { square42, square41b, square22b };
    for( int f = 0; f < 3; ++f )
    {
        Core moab;
        Interface& mb  = moab;
        int id         = 10;
        ErrorCode rval = mb.load_file( files[f], 0, 0, MATERIAL_SET_TAG_NAME, &id, 1 );CHECK_ERR( rval );
        CHECK_EQUAL( 162, count_type( mb, MBTRI ) );
        CHECK_EQUAL( 0, count_type( mb, MBEDGE ) );
    }
}

void test_read_partitioned_msh4()
{
    Core moab;
    Interface& mb = moab;
    read_file( moab, boxpart4 );
    CHECK_EQUAL( 1182, count_type( mb, MBTET ) );
    Tag ptag;
    ErrorCode rval = mb.tag_get_handle( PARALLEL_PARTITION_TAG_NAME, ptag );CHECK_ERR( rval );
    Range psets;
    rval = mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &ptag, 0, 1, psets );CHECK_ERR( rval );
    CHECK_EQUAL( 4, (int)psets.size() );
    // one partition only, by subset
    Core moab2;
    Interface& mb2 = moab2;
    int part       = 2;
    rval           = mb2.load_file( boxpart4, 0, 0, PARALLEL_PARTITION_TAG_NAME, &part, 1 );CHECK_ERR( rval );
    CHECK_EQUAL( 290, count_type( mb2, MBTET ) );
}

// t1.msh (MSH 2.2 ASCII) names physical group 100 "My fancy surface label";
// the name, blanks included, must reach the NAME tag of material set 100.
void test_read_physical_names_msh2()
{
    Core moab;
    Interface& mb = moab;
    read_file( moab, example3 );
    Tag mat, name;
    ErrorCode rval = mb.tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat );CHECK_ERR( rval );
    rval = mb.tag_get_handle( NAME_TAG_NAME, NAME_TAG_SIZE, MB_TYPE_OPAQUE, name );CHECK_ERR( rval );
    const int id    = 100;
    const void* v[] = { &id };
    Range sets;
    rval = mb.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat, v, 1, sets );CHECK_ERR( rval );
    CHECK_EQUAL( 1, (int)sets.size() );
    EntityHandle s          = sets.front();
    std::vector< char > buf( NAME_TAG_SIZE + 1, 0 );  // one more byte keeps it null terminated
    rval = mb.tag_get_data( name, &s, 1, &buf[0] );CHECK_ERR( rval );
    CHECK_EQUAL( std::string( "My fancy surface label" ), std::string( &buf[0] ) );
}

// Read t1.msh through ReaderIface with a caller's file id tag of the given value
// type (ReadParallel passes an opaque tag of sizeof(long) bytes) and check that
// every vertex and element gets its Gmsh id, which the reader also stores in
// GLOBAL_ID.
template < typename T >
static void check_file_id_tag( const char* tag_name )
{
    Core moab;
    Interface& mb = moab;
    Tag fid;
    ErrorCode rval = mb.tag_get_handle( tag_name, sizeof( T ), MB_TYPE_OPAQUE, fid, MB_TAG_DENSE | MB_TAG_CREAT );CHECK_ERR( rval );
    ReadGmsh reader( &mb );
    FileOptions opts( "" );
    rval = reader.load_file( example3, 0, opts, 0, &fid );CHECK_ERR( rval );

    Range ents;
    rval = mb.get_entities_by_handle( 0, ents );CHECK_ERR( rval );
    Range sets = ents.subset_by_type( MBENTITYSET );
    ents       = subtract( ents, sets );
    CHECK( !ents.empty() );
    std::vector< int > gids( ents.size() );
    std::vector< T > fids( ents.size() );
    rval = mb.tag_get_data( mb.globalId_tag(), ents, &gids[0] );CHECK_ERR( rval );
    rval = mb.tag_get_data( fid, ents, &fids[0] );CHECK_ERR( rval );
    for( size_t i = 0; i < ents.size(); ++i )
    {
        CHECK( gids[i] > 0 );
        CHECK_EQUAL( (T)gids[i], fids[i] );
    }
}

void test_read_file_id_tag_int()
{
    check_file_id_tag< int >( "GMSH_TEST_FILE_ID_INT" );
}

void test_read_file_id_tag_long()
{
    check_file_id_tag< long >( "GMSH_TEST_FILE_ID_LONG" );
}

// An MSH 1 element whose node count does not match its type must be rejected.
void test_read_msh1_bad_node_count()
{
    const char* fname = "gmsh_test_msh1_bad_count.msh";
    {
        std::ofstream out( fname );
        CHECK( out.good() );
        // three nodes, one triangle (type 2) that claims four nodes
        out << "$NOD\n3\n1 0 0 0\n2 1 0 0\n3 0 1 0\n$ENDNOD\n$ELM\n1\n1 2 1 1 4 1 2 3 3\n$ENDELM\n";
    }
    Core moab;
    ErrorCode rval = moab.load_file( fname );
    std::remove( fname );
    CHECK_EQUAL( MB_FILE_WRITE_ERROR, rval );
}

// MSH 2 ASCII files go through the block reader. The read option
// GMSH_LEGACY_READER sends them through the token based reader instead, and
// both must give the same entities and the same material sets.
void test_read_legacy_reader_option()
{
    const char* files[] = { example, example3, example4 };
    for( int f = 0; f < 3; ++f )
    {
        Core moab_new, moab_old;
        Interface& mb_new = moab_new;
        Interface& mb_old = moab_old;
        ErrorCode rval    = mb_new.load_file( files[f] );CHECK_ERR( rval );
        rval = mb_old.load_file( files[f], 0, "GMSH_LEGACY_READER" );CHECK_ERR( rval );
        for( EntityType t = MBVERTEX; t < MBENTITYSET; ++t )
            CHECK_EQUAL( count_type( mb_old, t ), count_type( mb_new, t ) );
        Tag mat_new, mat_old;
        rval = mb_new.tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat_new );CHECK_ERR( rval );
        rval = mb_old.tag_get_handle( MATERIAL_SET_TAG_NAME, 1, MB_TYPE_INTEGER, mat_old );CHECK_ERR( rval );
        Range sets_new, sets_old;
        rval = mb_new.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat_new, 0, 1, sets_new );CHECK_ERR( rval );
        rval = mb_old.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat_old, 0, 1, sets_old );CHECK_ERR( rval );
        CHECK_EQUAL( sets_old.size(), sets_new.size() );
        for( Range::iterator s = sets_old.begin(); s != sets_old.end(); ++s )
        {
            int id;
            rval = mb_old.tag_get_data( mat_old, &*s, 1, &id );CHECK_ERR( rval );
            const void* v[] = { &id };
            Range match;
            rval = mb_new.get_entities_by_type_and_tag( 0, MBENTITYSET, &mat_new, v, 1, match );CHECK_ERR( rval );
            CHECK_EQUAL( (size_t)1, match.size() );
            int n_old, n_new;
            rval = mb_old.get_number_entities_by_handle( *s, n_old );CHECK_ERR( rval );
            rval = mb_new.get_number_entities_by_handle( match.front(), n_new );CHECK_ERR( rval );
            CHECK_EQUAL( n_old, n_new );
        }
    }
}

static int count_type_legacy( Interface& mb, EntityType t )
{
    int n          = 0;
    ErrorCode rval = mb.get_number_entities_by_type( 0, t, n );CHECK_ERR( rval );
    return n;
}

static void write_text_file( const char* fname, const char* text )
{
    std::ofstream out( fname );
    CHECK( out.good() );
    out << text;
}

// The token reader takes a subset only as one MATERIAL_SET tag without a part
// number: any other subset is refused rather than read as material ids.
void test_read_subset_unsupported()
{
    Core moab;
    ReadGmsh reader( &moab );
    FileOptions opts( "GMSH_LEGACY_READER" );  // the token reader
    int val = 1;
    ReaderIface::IDTag part_tag = { PARALLEL_PARTITION_TAG_NAME, &val, 1 };
    ReaderIface::SubsetList by_part;
    by_part.tag_list        = &part_tag;
    by_part.tag_list_length = 1;
    by_part.num_parts       = 0;
    by_part.part_number     = 0;
    CHECK_EQUAL( MB_UNSUPPORTED_OPERATION, reader.load_file( example3, 0, opts, &by_part ) );

    ReaderIface::IDTag mat_tag = { MATERIAL_SET_TAG_NAME, &val, 1 };
    ReaderIface::SubsetList by_rank;
    by_rank.tag_list        = &mat_tag;
    by_rank.tag_list_length = 1;
    by_rank.num_parts       = 2;
    by_rank.part_number     = 1;
    CHECK_EQUAL( MB_UNSUPPORTED_OPERATION, reader.load_file( example3, 0, opts, &by_rank ) );

    ReaderIface::IDTag two_tags[2] = { { MATERIAL_SET_TAG_NAME, &val, 1 }, { MATERIAL_SET_TAG_NAME, &val, 1 } };
    ReaderIface::SubsetList two;
    two.tag_list        = two_tags;
    two.tag_list_length = 2;
    two.num_parts       = 0;
    two.part_number     = 0;
    CHECK_EQUAL( MB_UNSUPPORTED_OPERATION, reader.load_file( example3, 0, opts, &two ) );

    ReaderIface::IDTag no_name = { 0, &val, 1 };
    ReaderIface::SubsetList unnamed;
    unnamed.tag_list        = &no_name;
    unnamed.tag_list_length = 1;
    unnamed.num_parts       = 0;
    unnamed.part_number     = 0;
    CHECK_EQUAL( MB_UNSUPPORTED_OPERATION, reader.load_file( example3, 0, opts, &unnamed ) );
}

// A file id tag that is neither int nor long sized is refused.
void test_read_file_id_tag_bad_size()
{
    Core moab;
    Interface& mb = moab;
    Tag fid;
    ErrorCode rval = mb.tag_get_handle( "GMSH_TEST_FILE_ID_SHORT", 2, MB_TYPE_OPAQUE, fid, MB_TAG_DENSE | MB_TAG_CREAT );CHECK_ERR( rval );
    ReadGmsh reader( &mb );
    FileOptions opts( "" );
    CHECK_EQUAL( MB_TYPE_OUT_OF_RANGE, reader.load_file( example3, 0, opts, 0, &fid ) );
}

// An MSH 1 element of a type Gmsh does not define is refused.
void test_read_msh1_unknown_type()
{
    const char* fname = "gmsh_test_msh1_unknown_type.msh";
    write_text_file( fname, "$NOD\n3\n1 0 0 0\n2 1 0 0\n3 0 1 0\n$ENDNOD\n$ELM\n1\n1 99 1 1 3 1 2 3\n$ENDELM\n" );
    Core moab;
    ReadGmsh reader( &moab );
    FileOptions opts( "" );
    ErrorCode rval = reader.load_file( fname, 0, opts, 0, 0 );
    std::remove( fname );
    CHECK( MB_SUCCESS != rval );
}

// A material subset read by the token reader (GMSH_LEGACY_READER) still has
// to step over the elements it does not keep. An
// element of a type MOAB cannot store (here an 18 node prism) is refused even
// when it is not in the subset, and a stored type is skipped.
void test_read_subset_skips_unsupported_type()
{
    const char* fname = "gmsh_test_subset_skip.msh";
    const char* text =
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 1 1 0\n$EndNodes\n"
        "$Elements\n2\n1 2 2 1 1 1 2 3\n2 2 2 2 1 2 4 3\n$EndElements\n";
    write_text_file( fname, text );
    Core moab;
    Interface& mb = moab;
    int mat        = 2;
    ErrorCode rval = mb.load_file( fname, 0, "GMSH_LEGACY_READER", MATERIAL_SET_TAG_NAME, &mat, 1 );
    CHECK_ERR( rval );
    CHECK_EQUAL( 1, count_type_legacy( mb, MBTRI ) );

    const char* fname2 = "gmsh_test_subset_skip_prism18.msh";
    std::string text2 =
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n18\n";
    for( int i = 1; i <= 18; ++i )
        text2 += std::to_string( i ) + " " + std::to_string( i ) + " 0 0\n";
    text2 += "$EndNodes\n$Elements\n2\n1 2 2 1 1 1 2 3\n2 13 2 2 1";
    for( int i = 1; i <= 18; ++i )
        text2 += " " + std::to_string( i );
    text2 += "\n$EndElements\n";
    write_text_file( fname2, text2.c_str() );
    FileOptions opts( "GMSH_LEGACY_READER" );
    int keep                    = 1;
    ReaderIface::IDTag mat_tag  = { MATERIAL_SET_TAG_NAME, &keep, 1 };
    ReaderIface::SubsetList sub;
    sub.tag_list        = &mat_tag;
    sub.tag_list_length = 1;
    sub.num_parts       = 0;
    sub.part_number     = 0;
    Core moab2;
    ReadGmsh reader2( &moab2 );
    rval = reader2.load_file( fname2, 0, opts, &sub );
    std::remove( fname );
    std::remove( fname2 );
    CHECK_EQUAL( MB_FILE_WRITE_ERROR, rval );

    // a type number Gmsh does not define, in a material that is not kept
    const char* fname3 = "gmsh_test_subset_skip_type99.msh";
    write_text_file( fname3, "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n3\n1 0 0 0\n2 1 0 0\n3 0 1 0\n$EndNodes\n"
                             "$Elements\n2\n1 2 2 1 1 1 2 3\n2 99 2 2 1 1 2 3\n$EndElements\n" );
    Core moab3;
    ReadGmsh reader3( &moab3 );
    rval = reader3.load_file( fname3, 0, opts, &sub );
    std::remove( fname3 );
    CHECK_EQUAL( MB_FILE_WRITE_ERROR, rval );

    // a file that ends inside the node list of an element that is not kept
    const char* fname4 = "gmsh_test_subset_skip_truncated.msh";
    write_text_file( fname4, "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n3\n1 0 0 0\n2 1 0 0\n3 0 1 0\n$EndNodes\n"
                             "$Elements\n2\n1 2 2 1 1 1 2 3\n2 2 2 2 1 1 2" );
    Core moab4;
    ReadGmsh reader4( &moab4 );
    rval = reader4.load_file( fname4, 0, opts, &sub );
    std::remove( fname4 );
    CHECK_EQUAL( MB_FILE_WRITE_ERROR, rval );
}
