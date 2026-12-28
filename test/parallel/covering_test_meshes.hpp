/*
 * covering_test_meshes.hpp
 *
 * Meshes on the sphere, and ways to spread them over ranks, for the tests of the covering mesh.
 */
#ifndef COVERING_TEST_MESHES_HPP
#define COVERING_TEST_MESHES_HPP

#include "moab/CartVect.hpp"
#include "moab/Core.hpp"
#include "moab/ParallelComm.hpp"
#include "MBTagConventions.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

using namespace moab;

struct TestMesh
{
    std::vector< CartVect > vertices;
    std::vector< std::vector< int > > cells;
};

// n x n cells on each panel of a cube, turned by `angle` around an axis that is not special in any way.
static TestMesh cubed_sphere( int n, double angle )
{
    CartVect axis( 0.36, 0.48, 0.8 );
    std::map< std::vector< long >, int > known;  // corners by position on the cube
    TestMesh mesh;
    for( int panel = 0; panel < 6; panel++ )
        for( int i = 0; i < n * n; i++ )
        {
            std::vector< int > cell;
            for( int corner = 0; corner < 4; corner++ )
            {
                const int a = i % n + ( corner == 1 || corner == 2 ), b = i / n + ( corner > 1 );
                const int d = panel / 2, side = panel % 2 ? n : -n;
                std::vector< long > on( 3 );
                on[d]               = side;
                on[( d + 1 ) % 3]   = side > 0 ? 2 * a - n : n - 2 * a;
                on[( d + 2 ) % 3]   = 2 * b - n;
                const int next      = (int)mesh.vertices.size();
                const auto inserted = known.insert( std::make_pair( on, next ) );
                if( inserted.second )
                {
                    CartVect x;
                    for( int k = 0; k < 3; k++ )
                        x[k] = std::tan( M_PI / 4 * on[k] / n );
                    x.normalize();
                    x = x * std::cos( angle ) + ( axis * x ) * std::sin( angle ) +
                        axis * ( ( axis % x ) * ( 1. - std::cos( angle ) ) );
                    mesh.vertices.push_back( x );
                }
                cell.push_back( inserted.first->second );
            }
            mesh.cells.push_back( cell );
        }
    return mesh;
}

// n x n regular hexagons around the north pole, with a coast on every side. They are `size` apart at the pole.
static TestMesh hexagons( int n, double size )
{
    const int x[] = { 1, 0, -1, -1, 0, 1 }, y[] = { 1, 2, 1, -1, -2, -1 };  // corners, in steps of a lattice
    std::map< std::pair< int, int >, int > known;
    TestMesh mesh;
    for( int i = 0; i < n * n; i++ )
    {
        const int column = 2 * ( i % n ) + ( i / n ) % 2, row = 3 * ( i / n );
        std::vector< int > cell;
        for( int corner = 0; corner < 6; corner++ )
        {
            const std::pair< int, int > on( column + x[corner], row + y[corner] );
            const auto inserted = known.insert( std::make_pair( on, (int)mesh.vertices.size() ) );
            if( inserted.second )
            {
                CartVect v( size * ( on.first - n ) / 2, size * ( on.second - 1.5 * n ) / std::sqrt( 12. ), 1. );
                v.normalize();
                mesh.vertices.push_back( v );
            }
            cell.push_back( inserted.first->second );
        }
        mesh.cells.push_back( cell );
    }
    return mesh;
}

static CartVect center( const TestMesh& mesh, size_t cell )
{
    CartVect x( 0. );
    for( int j : mesh.cells[cell] )
        x += mesh.vertices[j];
    x.normalize();
    return x;
}

// takes out the cells around `x`
static void make_hole( TestMesh& mesh, const CartVect& x, double radius )
{
    std::vector< std::vector< int > > kept;
    for( size_t i = 0; i < mesh.cells.size(); i++ )
        if( ( center( mesh, i ) - x ).length() > radius ) kept.push_back( mesh.cells[i] );
    mesh.cells.swap( kept );
}

enum Partition
{
    BLOCKS,     // of cell numbers
    SCATTERED,  // neighbors on different ranks
    EMPTY,      // slices, and nothing on the last rank
    PARTITIONS
};

static int owner( const TestMesh& mesh, size_t cell, Partition partition, int ranks )
{
    if( BLOCKS == partition ) return (int)( cell * ranks / mesh.cells.size() );
    if( SCATTERED == partition ) return (int)( ( cell * 7919 ) % ranks );
    const CartVect x = center( mesh, cell );
    const double t   = std::atan2( x[1] + 0.3 * x[2], x[0] ) / ( 2 * M_PI ) + 0.5;
    return std::min( std::max( ranks - 2, 0 ), (int)( t * std::max( ranks - 1, 1 ) ) );
}

static ErrorCode create( Core& mb, ParallelComm& pc, const TestMesh& mesh, Partition partition, EntityHandle& set )
{
    std::map< int, EntityHandle > handles;
    Range cells;
    Tag gid = mb.globalId_tag();
    for( size_t i = 0; i < mesh.cells.size(); i++ )
    {
        if( owner( mesh, i, partition, (int)pc.size() ) != (int)pc.rank() ) continue;
        std::vector< EntityHandle > conn;
        for( int j : mesh.cells[i] )
        {
            if( !handles.count( j ) )
            {
                MB_CHK_ERR( mb.create_vertex( mesh.vertices[j].array(), handles[j] ) );
                const int id = j + 1;
                MB_CHK_ERR( mb.tag_set_data( gid, &handles[j], 1, &id ) );
            }
            conn.push_back( handles[j] );
        }
        EntityHandle cell;
        MB_CHK_ERR( mb.create_element( conn.size() == 4 ? MBQUAD : MBPOLYGON, conn.data(), (int)conn.size(), cell ) );
        const int id = (int)i + 1;
        MB_CHK_ERR( mb.tag_set_data( gid, &cell, 1, &id ) );
        cells.insert( cell );
    }
    MB_CHK_ERR( mb.create_meshset( MESHSET_SET, set ) );
    MB_CHK_ERR( mb.add_entities( set, cells ) );
    return pc.resolve_shared_ents( set, cells, 2, 1, nullptr, &gid );
}

#endif
