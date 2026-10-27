#include "moab/Core.hpp"
#include "moab/Range.hpp"
#include "moab/MergeMesh.hpp"
#include <iostream>
#include <cmath>
#include <vector>
#include "TestUtil.hpp"

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

#ifndef MOAB_HAVE_HDF5
#error This test requires HDF5 support
#endif

using namespace moab;

std::string meshfile  = TestDir + "unittest/16_unmerged_hex.h5m";
std::string meshfile2 = TestDir + "unittest/merge_with_tag.h5m";
std::string meshfile3 = TestDir + "unittest/triangles.h5m";
std::string outfile   = "mm_out.h5m";

void mergesimple_test();
void merge_with_tag_test();
void merge_all_test();
void merge_order_independent_test();

#ifdef MOAB_HAVE_MPI
int main( int argc, char** argv )
#else
int main()
#endif
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#endif
    int result = 0;

    result += RUN_TEST( mergesimple_test );
    result += RUN_TEST( merge_with_tag_test );
    result += RUN_TEST( merge_all_test );
    result += RUN_TEST( merge_order_independent_test );

#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return result;
}

void mergesimple_test()
{
    ErrorCode rval;
    Core mb;
    Interface* iface = &mb;
    // can be generalized to load user defined input/output file

    rval = iface->load_mesh( meshfile.c_str() );CHECK_ERR( rval );
    int dim = 3;
    moab::Range ents;
    iface->get_entities_by_dimension( 0, dim, ents );

    MergeMesh mm( iface );
    double merge_tol = 1e-3;

    rval = mm.merge_entities( ents, merge_tol );CHECK_ERR( rval );

    // Fixed for now

    rval = iface->write_file( outfile.c_str() );CHECK_ERR( rval );

    return;
}

void merge_with_tag_test()
{
    ErrorCode rval;
    Core mb;
    Interface* iface = &mb;
    // can be generalized to load user defined input/output file

    rval = iface->load_mesh( meshfile2.c_str() );CHECK_ERR( rval );
    int dim = 0;
    moab::Range verts;
    iface->get_entities_by_dimension( 0, dim, verts );
    Tag tag_for_merge;
    rval = iface->tag_get_handle( "IDFTAG", tag_for_merge );CHECK_ERR( rval );

    MergeMesh mm( iface );
    rval = mm.merge_using_integer_tag( verts, tag_for_merge );CHECK_ERR( rval );
    rval = iface->write_file( outfile.c_str() );CHECK_ERR( rval );

    verts.clear();
    iface->get_entities_by_dimension( 0, dim, verts );
    CHECK_EQUAL( 405, (int)verts.size() );

    return;
}

void merge_all_test()
{
    ErrorCode rval;
    Core mb;
    Interface* iface = &mb;

    rval = iface->load_mesh( meshfile3.c_str() );CHECK_ERR( rval );

    MergeMesh mm( iface );
    double merge_tol = 1e-3;
    rval             = mm.merge_all( 0, merge_tol );  // root set
    CHECK_ERR( rval );
    rval = iface->write_file( outfile.c_str() );CHECK_ERR( rval );

    return;
}

// Two quads share an edge, but each stores its own copy of the edge's vertices, and the copies
// differ in the last bits (and in the sign of a zero). Whichever quad is created first owns the
// vertex that survives the merge; its coordinates must not depend on that: they must be the
// componentwise minimum of the copies, with +0.0 rather than -0.0.
static void merge_two_quads( bool left_first, double out[6] )
{
    Core mb;
    Interface* iface = &mb;
    const double eps = 4.e-16;
    // left quad [0,1]x[0,1]; its right edge copies are (1, 0, -0.0) and (1, 1 + eps, 0)
    double left[12] = { 0, 0, 0, 1, 0, -0.0, 1, 1 + eps, 0, 0, 1, 0 };
    // right quad [1,2]x[0,1]; its left edge copies are (1, 0, 0) and (1 + eps, 1, 0)
    double right[12] = { 1, 0, 0, 2, 0, 0, 2, 1, 0, 1 + eps, 1, 0 };
    EntityHandle lv[4], rv[4], q;
    Range quads;
    for( int pass = 0; pass < 2; pass++ )
    {
        bool do_left = ( 0 == pass ) == left_first;
        double* c    = do_left ? left : right;
        EntityHandle* v = do_left ? lv : rv;
        for( int i = 0; i < 4; i++ )
            CHECK_ERR( iface->create_vertex( c + 3 * i, v[i] ) );
        CHECK_ERR( iface->create_element( MBQUAD, v, 4, q ) );
        quads.insert( q );
    }
    MergeMesh mm( iface, false );
    CHECK_ERR( mm.merge_entities( quads, 1.e-6 ) );

    Range verts;
    CHECK_ERR( iface->get_connectivity( quads, verts ) );
    CHECK_EQUAL( (size_t)6, verts.size() );
    // the two merged vertices are the ones with x within 1e-6 of 1
    std::vector< double > c( 3 * verts.size() );
    CHECK_ERR( iface->get_coords( verts, c.data() ) );
    int k = 0;
    for( size_t i = 0; i < verts.size(); i++ )
    {
        if( fabs( c[3 * i] - 1.0 ) > 1.e-6 ) continue;
        int slot = c[3 * i + 1] < 0.5 ? 0 : 1;
        for( int d = 0; d < 3; d++ )
            out[3 * slot + d] = c[3 * i + d];
        k++;
    }
    CHECK_EQUAL( 2, k );
}

void merge_order_independent_test()
{
    double a[6], b[6];
    merge_two_quads( true, a );
    merge_two_quads( false, b );
    for( int d = 0; d < 6; d++ )
        CHECK_REAL_EQUAL( a[d], b[d], 0.0 );
    // componentwise minimum of the copies
    CHECK_REAL_EQUAL( 1.0, a[3], 0.0 );
    CHECK_REAL_EQUAL( 1.0, a[4], 0.0 );
    CHECK( !std::signbit( a[2] ) );
    CHECK( !std::signbit( b[2] ) );
}
