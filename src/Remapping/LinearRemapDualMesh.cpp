/*
 * Native MOAB kernels for the FV->FV interpolation methods that work on the dual of the source
 * mesh (bilinear, and the Delaunay triangulation of source centroids) without an intersection
 * mesh.
 *
 * Why these exist. TempestRemap's LinearRemapBilinear and LinearRemapTriangulation are global
 * algorithms: the former switches to a different, local-dual code path as soon as its input
 * mesh has a single boundary edge (DoesMeshHaveHoles), and the latter triangulates every
 * source centroid it is given. Handed a rank's coverage mesh -- which always has a boundary --
 * they compute something other than the serial map, and no finite halo changes that. The
 * kernels here compute the *global* answer from local data: they build the piece of the dual
 * (or of the triangulation) that the rank's own targets need, certify that this piece is
 * complete -- every dual face is a closed ring, every triangle's circumcircle lies inside the
 * certified region -- and fail loudly otherwise. The weight arithmetic itself is TempestRemap's,
 * called unchanged, so the serial result is bit-identical to the reference and the parallel
 * result is bit-identical to serial.
 */

#include "Announce.h"
#include "FiniteVolumeTools.h"
#include "GridElements.h"
#include "kdtree.h"
#include "SparseMatrix.h"
#include "DebugOutput.hpp"
#include "moab/Remapping/TempestOnlineMap.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <map>
#include <tuple>
#include <set>
#include <sstream>
#include <fstream>
#include <vector>

namespace
{

/* Dual node of a source face: the vertex-average centroid pushed to the sphere, computed with
 * exactly the operations TempestRemap's Dual() uses so the coordinates are bit-identical. */
Node dual_node_of_face( const Mesh& mesh, const Face& face )
{
    Node node;
    for( size_t j = 0; j < face.edges.size(); j++ )
    {
        node.x += mesh.nodes[face[j]].x;
        node.y += mesh.nodes[face[j]].y;
        node.z += mesh.nodes[face[j]].z;
    }
    node.x /= static_cast< double >( face.edges.size() );
    node.y /= static_cast< double >( face.edges.size() );
    node.z /= static_cast< double >( face.edges.size() );
    double dMag = node.Magnitude();
    node.x /= dMag;
    node.y /= dMag;
    node.z /= dMag;
    return node;
}

/* The dual face around source vertex `iv`: the faces incident to it, ordered angularly starting
 * from the lowest-index one, with the angle arithmetic of TempestRemap's Dual(). `incident` must
 * be in ascending face-index order (it is a std::set<int> in the reference). */
Face dual_face_of_vertex( const Mesh& mesh,
                          const NodeVector& dualNodes,
                          int iv,
                          const std::set< int >& incident )
{
    const int nEdges = static_cast< int >( incident.size() );
    Face face( nEdges );
    Face faceTemp( nEdges );
    int ixNode = 0;
    for( std::set< int >::const_iterator iter = incident.begin(); iter != incident.end(); ++iter )
        faceTemp.SetNode( ixNode++, *iter );

    const Node nodeCentral = mesh.nodes[iv];
    Node node0             = dualNodes[faceTemp[0]] - nodeCentral;
    Node nodeCross         = CrossProduct( dualNodes[faceTemp[0]], nodeCentral );
    double dNode0Mag       = node0.Magnitude();

    std::vector< double > dAngles( nEdges, 0.0 );
    for( int j = 1; j < nEdges; j++ )
    {
        Node nodeDiff       = dualNodes[faceTemp[j]] - nodeCentral;
        double dNodeDiffMag = nodeDiff.Magnitude();
        double dSide        = DotProduct( nodeCross, nodeDiff );
        double dDotNorm     = DotProduct( node0, nodeDiff ) / ( dNode0Mag * dNodeDiffMag );
        if( dDotNorm > 1.0 ) dDotNorm = 1.0;
        dAngles[j] = acos( dDotNorm );
        if( dSide > 0.0 ) dAngles[j] = -dAngles[j] + 2.0 * M_PI;
    }

    double dCurrentAngle = 0.0;
    face.SetNode( 0, faceTemp[0] );
    for( int j = 1; j < nEdges; j++ )
    {
        int ixNextNode    = 1;
        double dNextAngle = 2.0 * M_PI;
        for( int k = 1; k < nEdges; k++ )
        {
            if( ( dAngles[k] > dCurrentAngle ) && ( dAngles[k] < dNextAngle ) )
            {
                ixNextNode = k;
                dNextAngle = dAngles[k];
            }
        }
        face.SetNode( j, faceTemp[ixNextNode] );
        dCurrentAngle = dNextAngle;
    }
    return face;
}

}  // namespace

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::LinearRemapBilinear_MOAB()
{
    Mesh& meshInput        = *m_meshInputCov;
    const Mesh& meshOutput = *m_meshOutput;
    const int nFaces       = static_cast< int >( meshInput.faces.size() );
    const int nVerts       = static_cast< int >( meshInput.nodes.size() );

    if( meshInput.edgemap.size() == 0 ) meshInput.ConstructEdgeMap( false );
    if( meshInput.revnodearray.size() == 0 ) meshInput.ConstructReverseNodeArray();

    SparseMatrix< double >& smatMap = this->GetSparseMatrix();

    // --- 1. Dual nodes: one per coverage source face -----------------------------------------
    NodeVector dualNodes( nFaces );
    for( int i = 0; i < nFaces; i++ )
        dualNodes[i] = dual_node_of_face( meshInput, meshInput.faces[i] );

    // --- 2. Dual faces: one per coverage source vertex, with a completeness certificate --------
    // A vertex's ring is complete when every edge incident to it has a face on both sides. On
    // the coverage boundary that fails, and such a dual face is a truncated polygon: it can be
    // walked through but must never be the answer.
    std::vector< char > ringComplete( nVerts, 1 );
    for( EdgeMap::const_iterator it = meshInput.edgemap.begin(); it != meshInput.edgemap.end(); ++it )
    {
        if( it->second[0] == InvalidFace || it->second[1] == InvalidFace )
        {
            ringComplete[it->first[0]] = 0;
            ringComplete[it->first[1]] = 0;
        }
    }
    std::vector< Face > dualFaces;
    dualFaces.reserve( nVerts );
    for( int iv = 0; iv < nVerts; iv++ )
    {
        const std::set< int >& incident = meshInput.revnodearray[iv];
        if( incident.size() < 3 )
        {
            // A vertex with fewer than three incident faces cannot bound a dual polygon; it is
            // necessarily on the coverage boundary.
            ringComplete[iv] = 0;
            Face f( static_cast< int >( incident.size() ) );
            int k = 0;
            for( std::set< int >::const_iterator s = incident.begin(); s != incident.end(); ++s )
                f.SetNode( k++, *s );
            dualFaces.push_back( f );
            continue;
        }
        dualFaces.push_back( dual_face_of_vertex( meshInput, dualNodes, iv, incident ) );
    }

    // --- 3. A decomposition-independent key per dual face for the containment walk ------------
    // The walk visits dual faces breadth-first from the nearest one and returns the first that
    // contains the point. That is unique except when the point lies exactly on a dual edge, and
    // for that case the visiting order must not depend on the rank: order by source-vertex
    // GLOBAL_ID when the coverage vertices carry unique ids, else by coordinates.
    std::vector< long long > walkKey( nVerts );
    {
        const moab::Range& covVerts = m_remapper->GetMeshVertices( moab::Remapper::CoveringMesh );
        bool haveGids               = ( static_cast< int >( covVerts.size() ) == nVerts );
        std::vector< int > gids;
        if( haveGids )
        {
            gids.assign( nVerts, -1 );
            moab::ErrorCode rval = m_interface->tag_get_data( m_interface->globalId_tag(), covVerts, gids.data() );
            haveGids             = ( rval == moab::MB_SUCCESS );
            if( haveGids )
            {
                std::vector< int > sorted( gids );
                std::sort( sorted.begin(), sorted.end() );
                haveGids = ( sorted.empty() || sorted.front() > 0 ) &&
                           std::adjacent_find( sorted.begin(), sorted.end() ) == sorted.end();
            }
        }
        if( haveGids )
        {
            for( int iv = 0; iv < nVerts; iv++ )
                walkKey[iv] = gids[iv];
        }
        else
        {
            // Rank of the vertex in lexicographic coordinate order: identical on every rank
            // that holds the vertex, since coordinates are exact copies.
            std::vector< int > order( nVerts );
            for( int iv = 0; iv < nVerts; iv++ )
                order[iv] = iv;
            std::sort( order.begin(), order.end(), [&meshInput]( int a, int b ) {
                const Node& p = meshInput.nodes[a];
                const Node& q = meshInput.nodes[b];
                if( p.x != q.x ) return p.x < q.x;
                if( p.y != q.y ) return p.y < q.y;
                return p.z < q.z;
            } );
            for( int r = 0; r < nVerts; r++ )
                walkKey[order[r]] = r;
        }
    }

    // Dual-face adjacency: D(v) and D(w) share a dual edge exactly when (v, w) is a source edge.
    std::vector< std::vector< int > > dualNeighbors( nVerts );
    for( EdgeMap::const_iterator it = meshInput.edgemap.begin(); it != meshInput.edgemap.end(); ++it )
    {
        dualNeighbors[it->first[0]].push_back( it->first[1] );
        dualNeighbors[it->first[1]].push_back( it->first[0] );
    }
    for( int iv = 0; iv < nVerts; iv++ )
        std::sort( dualNeighbors[iv].begin(), dualNeighbors[iv].end(),
                   [&walkKey]( int a, int b ) { return walkKey[a] < walkKey[b]; } );

    // --- 4. Point location: nearest dual-face centroid, as the reference does -----------------
    kdtree* kdDual = kd_create( 3 );
    std::vector< int > kdPayload( nVerts );
    for( int iv = 0; iv < nVerts; iv++ )
    {
        kdPayload[iv]      = iv;
        Node nodeCentroid  = GetFaceCentroid( dualFaces[iv], dualNodes );
        nodeCentroid       = nodeCentroid.Normalized();
        kd_insert3( kdDual, nodeCentroid.x, nodeCentroid.y, nodeCentroid.z, (void*)( &kdPayload[iv] ) );
    }

    auto face_contains = [&]( int iv, const Node& q ) {
        const Face& f = dualFaces[iv];
        NodeVector nodes;
        nodes.reserve( f.edges.size() );
        for( size_t i = 0; i < f.edges.size(); i++ )
            nodes.push_back( dualNodes[f[i]] );
        return DoesFaceContainPoint( nodes, q.x, q.y, q.z );
    };

    // --- 5. Per owned target: locate, walk, weight ---------------------------------------------
    std::vector< char > visited( nVerts, 0 );
    std::vector< int > touched;
    for( size_t ixFirst = 0; ixFirst < meshOutput.faces.size(); ixFirst++ )
    {
        Node nodeQ = GetFaceCentroid( meshOutput.faces[ixFirst], meshOutput.nodes );
        nodeQ      = nodeQ.Normalized();

        kdres* res       = kd_nearest3( kdDual, nodeQ.x, nodeQ.y, nodeQ.z );
        int iNearest     = *(int*)kd_res_item_data( res );
        kd_res_free( res );

        // Breadth-first walk in walkKey order; first containing face wins.
        int iFaceFinal = -1;
        for( int t : touched )
            visited[t] = 0;
        touched.clear();
        std::vector< int > current( 1, iNearest );
        visited[iNearest] = 1;
        touched.push_back( iNearest );
        if( face_contains( iNearest, nodeQ ) ) iFaceFinal = iNearest;
        while( iFaceFinal < 0 && !current.empty() )
        {
            std::vector< int > next;
            for( int ic : current )
            {
                for( int in : dualNeighbors[ic] )
                {
                    if( visited[in] ) continue;
                    visited[in] = 1;
                    touched.push_back( in );
                    if( face_contains( in, nodeQ ) )
                    {
                        iFaceFinal = in;
                        break;
                    }
                    next.push_back( in );
                }
                if( iFaceFinal >= 0 ) break;
            }
            std::sort( next.begin(), next.end(), [&walkKey]( int a, int b ) { return walkKey[a] < walkKey[b]; } );
            current.swap( next );
        }

        if( iFaceFinal < 0 || !ringComplete[iFaceFinal] )
        {
            std::stringstream msg;
            msg << "[LinearRemapBilinear_MOAB] rank " << rank << ": target face " << ixFirst
                << ( iFaceFinal < 0 ? " is contained by no local dual face"
                                    : " is contained by a dual face whose ring is cut by the coverage boundary" )
                << " -- the coverage set is too small for the bilinear stencil; increase --ghost";
            kd_free( kdDual );
            MB_SET_ERR( moab::MB_FAILURE, msg.str() );
        }

        // TempestRemap's weights on this dual face, unchanged.
        Face& faceFinal = dualFaces[iFaceFinal];
        NodeVector nodesCurrentFace;
        nodesCurrentFace.reserve( faceFinal.edges.size() );
        for( size_t i = 0; i < faceFinal.edges.size(); i++ )
            nodesCurrentFace.push_back( dualNodes[faceFinal[i]] );
        std::vector< double > vecContributingFaceWeights;
        std::vector< int > vecContributingFaceI;
        BilinearWeights( nodeQ, nodesCurrentFace, faceFinal, vecContributingFaceWeights, vecContributingFaceI );

        for( size_t i = 0; i < vecContributingFaceI.size(); i++ )
        {
            if( vecContributingFaceWeights[i] < -1e-12 || vecContributingFaceWeights[i] > 1 + 1e-12 )
            {
                std::stringstream msg;
                msg << "[LinearRemapBilinear_MOAB] non-monotone weight " << vecContributingFaceWeights[i]
                    << " for target face " << ixFirst;
                kd_free( kdDual );
                MB_SET_ERR( moab::MB_FAILURE, msg.str() );
            }
            smatMap( static_cast< int >( ixFirst ), vecContributingFaceI[i] ) = vecContributingFaceWeights[i];
        }
    }

    kd_free( kdDual );
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////
//
// Delaunay (linear on the triangulation of source centroids)
//
///////////////////////////////////////////////////////////////////////////////

#include "CoordTransforms.h"
#include "triangle.h"

namespace
{

/* The six-panel decomposition of TempestRemap's LinearRemapTriangulation: four equatorial
 * panels of 90 degrees of longitude between +-45 latitude and two polar caps, each
 * triangulated in the gnomonic plane tangent at its centre. A source centroid takes part in a
 * panel's triangulation when it lies in the panel or in a 30-degree buffer around it; a target
 * is looked up in the panel that contains it, without buffer. Both rules are the reference's. */
struct Panel
{
    double lon0, lon1, lat0, lat1;  // bounds (radians)
    double lonTan, latTan;          // tangent point
};

std::vector< Panel > reference_panels()
{
    std::vector< Panel > p( 6 );
    for( int i = 0; i < 4; i++ )
    {
        p[i].lon0   = 90 * M_PI * i / 180;
        p[i].lon1   = 90 * M_PI * ( i + 1 ) / 180;
        p[i].lat0   = -45 * M_PI / 180;
        p[i].lat1   = 45 * M_PI / 180;
        p[i].latTan = 0;
        p[i].lonTan = ( i + 1 ) * 45 * M_PI / 180 + 45 * i * M_PI / 180;
    }
    p[4].lon0 = 0; p[4].lon1 = 2 * M_PI; p[4].lat0 = 45 * M_PI / 180;  p[4].lat1 = M_PI / 2;
    p[4].latTan = M_PI / 2; p[4].lonTan = 0;
    p[5].lon0 = 0; p[5].lon1 = 2 * M_PI; p[5].lat0 = -M_PI / 2;        p[5].lat1 = -45 * M_PI / 180;
    p[5].latTan = -M_PI / 2; p[5].lonTan = 0;
    return p;
}

bool panel_buffer_contains( int i, const std::vector< Panel >& P, double dLon, double dLat )
{
    const double dBuff = 30 * M_PI / 180;
    if( i <= 3 )
    {
        if( !( P[i].lat0 - dBuff <= dLat && dLat <= P[i].lat1 + dBuff ) ) return false;
        if( i == 0 )
            return ( ( 2 * M_PI - dBuff <= dLon && dLon <= 2 * M_PI ) || ( P[i].lon0 <= dLon && dLon <= P[i].lon1 + dBuff ) );
        if( i == 3 )
            return ( ( 0 <= dLon && dLon <= dBuff ) || ( P[i].lon0 - dBuff <= dLon && dLon <= P[i].lon1 + dBuff ) );
        return ( P[i].lon0 - dBuff <= dLon && dLon <= P[i].lon1 + dBuff );
    }
    if( i == 4 ) return ( P[i].lat0 - dBuff <= dLat && dLat <= P[i].lat1 );
    return ( P[i].lat0 <= dLat && dLat <= P[i].lat1 + dBuff );
}

int panel_of_point( const std::vector< Panel >& P, double dLon, double dLat )
{
    for( int i = 0; i < 6; i++ )
        if( P[i].lat0 <= dLat && dLat <= P[i].lat1 && P[i].lon0 <= dLon && dLon <= P[i].lon1 ) return i;
    return -1;
}

/* Planar circumcircle of a triangle: centre and squared radius. */
void circumcircle( double ax, double ay, double bx, double by, double cx, double cy,
                   double& ux, double& uy, double& r2 )
{
    const double d = 2.0 * ( ax * ( by - cy ) + bx * ( cy - ay ) + cx * ( ay - by ) );
    const double a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    ux = ( a2 * ( by - cy ) + b2 * ( cy - ay ) + c2 * ( ay - by ) ) / d;
    uy = ( a2 * ( cx - bx ) + b2 * ( ax - cx ) + c2 * ( bx - ax ) ) / d;
    r2 = ( ax - ux ) * ( ax - ux ) + ( ay - uy ) * ( ay - uy );
}

/* Squared distance from a point to a segment. */
double dist2_point_segment( double px, double py, double ax, double ay, double bx, double by )
{
    const double vx = bx - ax, vy = by - ay;
    const double L2 = vx * vx + vy * vy;
    double t        = ( L2 > 0 ? ( ( px - ax ) * vx + ( py - ay ) * vy ) / L2 : 0.0 );
    if( t < 0 ) t = 0;
    if( t > 1 ) t = 1;
    const double qx = ax + t * vx - px, qy = ay + t * vy - py;
    return qx * qx + qy * qy;
}

/* In-circle determinant of d against the circle through a, b, c (long double so that "exactly
 * co-circular" is decided with more slack than the points carry). Positive when d is inside for
 * a counter-clockwise (a, b, c). */
long double incircle_det( const double* a, const double* b, const double* c, const double* d )
{
    const long double adx = (long double)a[0] - d[0], ady = (long double)a[1] - d[1];
    const long double bdx = (long double)b[0] - d[0], bdy = (long double)b[1] - d[1];
    const long double cdx = (long double)c[0] - d[0], cdy = (long double)c[1] - d[1];
    const long double ad = adx * adx + ady * ady, bd = bdx * bdx + bdy * bdy, cd = cdx * cdx + cdy * cdy;
    return adx * ( bdy * cd - cdy * bd ) - ady * ( bdx * cd - cdx * bd ) + ad * ( bdx * cdy - cdx * bdy );
}

}  // namespace

moab::ErrorCode moab::TempestOnlineMap::LinearRemapDelaunay_MOAB()
{
    Mesh& meshInput        = *m_meshInputCov;
    const Mesh& meshOutput = *m_meshOutput;
    const int nFaces       = static_cast< int >( meshInput.faces.size() );
    if( meshInput.edgemap.size() == 0 ) meshInput.ConstructEdgeMap( false );

    SparseMatrix< double >& smatMap = this->GetSparseMatrix();
    const std::vector< Panel > P    = reference_panels();

    // GLOBAL_ID of every coverage face: the decomposition-independent key for vertex order and
    // for the co-circular tie-break.
    std::vector< int > faceGID( nFaces, -1 );
    {
        const std::vector< EntityHandle >& covH = m_remapper->GetMeshEntitiesOrdered( moab::Remapper::CoveringMesh );
        if( static_cast< int >( covH.size() ) != nFaces )
            MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapDelaunay_MOAB] coverage entity list does not match the Tempest mesh" );
        if( nFaces )
            MB_CHK_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), covH.data(), nFaces, faceGID.data() ) );
    }

    // Source centroids (normalised) and their lon/lat, exactly as the reference computes them.
    NodeVector centroids( nFaces );
    std::vector< double > cLon( nFaces ), cLat( nFaces );
    for( int j = 0; j < nFaces; j++ )
    {
        Node node    = GetFaceCentroid( meshInput.faces[j], meshInput.nodes );
        node         = node.Normalized();
        centroids[j] = node;
        XYZtoRLL_Rad( node.x, node.y, node.z, cLon[j], cLat[j] );
    }

    // Coverage boundary edges, projected per panel on demand: the certificate measures the
    // distance from a circumcentre to the nearest of them.
    std::vector< std::pair< int, int > > boundaryEdges;
    for( EdgeMap::const_iterator it = meshInput.edgemap.begin(); it != meshInput.edgemap.end(); ++it )
        if( it->second[0] == InvalidFace || it->second[1] == InvalidFace )
            boundaryEdges.push_back( std::make_pair( it->first[0], it->first[1] ) );

    // Per panel: local triangulation of the buffered point set.
    struct PanelTri
    {
        std::vector< int > global;             // panel point -> coverage face index
        std::vector< double > xy;              // gnomonic coordinates, 2 per point
        std::vector< int > tri;                // 3 per triangle, panel-point indices
        std::vector< int > nbr;                // 3 per triangle, neighbour across edge opposite vertex k
        std::vector< double > bxy;             // projected boundary-edge segments, 4 per segment
        kdtree* kd = nullptr;
        std::vector< int > kdPayload;
    };
    std::vector< PanelTri > panels( 6 );
    long nCoCircularFlips = 0;

    for( int i = 0; i < 6; i++ )
    {
        PanelTri& pt = panels[i];
        for( int j = 0; j < nFaces; j++ )
        {
            if( !panel_buffer_contains( i, P, cLon[j], cLat[j] ) ) continue;
            double gx, gy;
            GnomonicProjection( P[i].lonTan, P[i].latTan, cLon[j], cLat[j], gx, gy );
            pt.global.push_back( j );
            pt.xy.push_back( gx );
            pt.xy.push_back( gy );
        }
        const int n = static_cast< int >( pt.global.size() );
        if( n < 3 ) continue;

        struct triangulateio in, out, vorout;
        std::memset( &in, 0, sizeof( in ) );
        std::memset( &out, 0, sizeof( out ) );
        std::memset( &vorout, 0, sizeof( vorout ) );
        in.numberofpoints = n;
        in.pointlist      = (REAL*)malloc( n * 2 * sizeof( REAL ) );
        in.segmentlist    = (int*)malloc( 0 );
        for( int j = 0; j < 2 * n; j++ )
            in.pointlist[j] = pt.xy[j];
        char options[] = "cjzenYQ";  // the reference's switches
        triangulate( options, &in, &out, &vorout );

        pt.tri.assign( out.trianglelist, out.trianglelist + 3 * out.numberoftriangles );
        pt.nbr.assign( out.neighborlist, out.neighborlist + 3 * out.numberoftriangles );
        free( in.pointlist );
        free( in.segmentlist );
        for( void* q : { (void*)out.pointlist, (void*)out.pointattributelist, (void*)out.pointmarkerlist,
                         (void*)out.trianglelist, (void*)out.triangleattributelist, (void*)out.neighborlist,
                         (void*)out.segmentlist, (void*)out.segmentmarkerlist, (void*)out.edgelist,
                         (void*)out.edgemarkerlist, (void*)vorout.pointlist, (void*)vorout.pointattributelist,
                         (void*)vorout.edgelist, (void*)vorout.normlist } )
            if( q ) free( q );

        // Co-circular quads: Triangle resolves them by its internal point order, which depends
        // on the point set. Replace that by a rule on GLOBAL_IDs so every rank agrees: of the
        // two diagonals, keep the one whose endpoints contain the smallest id of the four.
        // Processed in a canonical order and iterated to a fixed point.
        const int nT = static_cast< int >( pt.tri.size() / 3 );
        auto gid_of  = [&]( int panelPt ) { return faceGID[pt.global[panelPt]]; };
        for( int pass = 0; pass < 8; pass++ )
        {
            std::vector< std::pair< long long, std::pair< int, int > > > work;  // (key, (tri, edge k))
            for( int t = 0; t < nT; t++ )
                for( int k = 0; k < 3; k++ )
                {
                    const int u = pt.nbr[3 * t + k];
                    if( u < 0 || u < t ) continue;  // each interior edge once
                    const int a = pt.tri[3 * t + ( k + 1 ) % 3], b = pt.tri[3 * t + ( k + 2 ) % 3];
                    const int c = pt.tri[3 * t + k];
                    int d       = -1;
                    for( int m = 0; m < 3; m++ )
                        if( pt.tri[3 * u + m] != a && pt.tri[3 * u + m] != b ) d = pt.tri[3 * u + m];
                    if( d < 0 ) continue;
                    const double* A = &pt.xy[2 * a];
                    const double* B = &pt.xy[2 * b];
                    const double* C = &pt.xy[2 * c];
                    const double* D = &pt.xy[2 * d];
                    const long double det   = incircle_det( A, B, C, D );
                    const long double scale = ( (long double)( A[0] - D[0] ) * ( A[0] - D[0] ) + (long double)( A[1] - D[1] ) * ( A[1] - D[1] ) );
                    if( const char* dump = getenv( "MBTEMPEST_DUMP_INCIRCLE" ) )
                    {
                        static std::ofstream ofs( dump );
                        ofs << (double)( fabsl( det ) / ( scale * scale ) ) << "\n";
                    }
                    // Measured on ne30 (75580 interior edges): co-circular quads have
                    // |det|/scale^2 in [1e-20, 1e-11], every other quad is above 1e-6. The
                    // threshold sits in the middle of that five-decade gap.
                    if( fabsl( det ) > 1e-9L * scale * scale ) continue;  // not co-circular
                    // Canonical choice: diagonal containing the smallest GID of {a, b, c, d}.
                    const int gmin      = std::min( std::min( gid_of( a ), gid_of( b ) ), std::min( gid_of( c ), gid_of( d ) ) );
                    const bool keepAB   = ( gid_of( a ) == gmin || gid_of( b ) == gmin );
                    if( keepAB ) continue;
                    work.push_back( std::make_pair( ( (long long)gmin << 32 ) | (unsigned)std::min( gid_of( c ), gid_of( d ) ),
                                                    std::make_pair( t, k ) ) );
                }
            if( work.empty() ) break;
            std::sort( work.begin(), work.end() );
            std::vector< char > dirty( nT, 0 );
            long flipped = 0;
            for( auto& w : work )
            {
                const int t = w.second.first, k = w.second.second, u = pt.nbr[3 * t + k];
                if( u < 0 || dirty[t] || dirty[u] ) continue;
                // flip edge (a, b) -> (c, d)
                const int a = pt.tri[3 * t + ( k + 1 ) % 3], b = pt.tri[3 * t + ( k + 2 ) % 3], c = pt.tri[3 * t + k];
                int kd_ = -1;
                for( int m = 0; m < 3; m++ )
                    if( pt.tri[3 * u + m] != a && pt.tri[3 * u + m] != b ) kd_ = m;
                const int d = pt.tri[3 * u + kd_];
                // neighbours across the four outer edges
                const int nb_ac = pt.nbr[3 * t + ( k + 2 ) % 3];  // opposite b in t: edge (c, a)
                const int nb_bc = pt.nbr[3 * t + ( k + 1 ) % 3];  // opposite a in t: edge (b, c)
                int ua = -1, ub = -1;
                for( int m = 0; m < 3; m++ )
                {
                    if( pt.tri[3 * u + m] == a ) ua = m;
                    if( pt.tri[3 * u + m] == b ) ub = m;
                }
                const int nb_bd = pt.nbr[3 * u + ua];  // opposite a in u: edge (b, d)
                const int nb_ad = pt.nbr[3 * u + ub];  // opposite b in u: edge (a, d)
                // new t = (c, a, d) ; new u = (c, d, b)  (orientation preserved)
                pt.tri[3 * t + 0] = c; pt.tri[3 * t + 1] = a; pt.tri[3 * t + 2] = d;
                pt.tri[3 * u + 0] = c; pt.tri[3 * u + 1] = d; pt.tri[3 * u + 2] = b;
                pt.nbr[3 * t + 0] = nb_ad; pt.nbr[3 * t + 1] = u;     pt.nbr[3 * t + 2] = nb_ac;
                pt.nbr[3 * u + 0] = nb_bd; pt.nbr[3 * u + 1] = nb_bc; pt.nbr[3 * u + 2] = t;
                auto repoint = [&]( int nb, int from, int to ) {
                    if( nb < 0 ) return;
                    for( int m = 0; m < 3; m++ )
                        if( pt.nbr[3 * nb + m] == from ) pt.nbr[3 * nb + m] = to;
                };
                repoint( nb_ad, u, t );
                repoint( nb_bc, t, u );
                dirty[t] = dirty[u] = 1;
                flipped++;
            }
            nCoCircularFlips += flipped;
            if( flipped == 0 ) break;
        }

        // Projected coverage-boundary segments for this panel's certificate.
        for( auto& e : boundaryEdges )
        {
            double l0, t0, l1, t1, x0, y0, x1, y1;
            const Node& n0 = meshInput.nodes[e.first];
            const Node& n1 = meshInput.nodes[e.second];
            XYZtoRLL_Rad( n0.x, n0.y, n0.z, l0, t0 );
            XYZtoRLL_Rad( n1.x, n1.y, n1.z, l1, t1 );
            // Only edges on this side of the sphere project sensibly; skip those behind it.
            const Node tan( cos( P[i].latTan ) * cos( P[i].lonTan ), cos( P[i].latTan ) * sin( P[i].lonTan ), sin( P[i].latTan ) );
            if( DotProduct( tan, n0 ) <= 0.05 || DotProduct( tan, n1 ) <= 0.05 ) continue;
            GnomonicProjection( P[i].lonTan, P[i].latTan, l0, t0, x0, y0 );
            GnomonicProjection( P[i].lonTan, P[i].latTan, l1, t1, x1, y1 );
            pt.bxy.push_back( x0 ); pt.bxy.push_back( y0 ); pt.bxy.push_back( x1 ); pt.bxy.push_back( y1 );
        }

        // kd-tree over triangle centroids (planar), as the reference does.
        pt.kd = kd_create( 3 );
        pt.kdPayload.resize( nT );
        for( int t = 0; t < nT; t++ )
        {
            pt.kdPayload[t] = t;
            double cx = 0, cy = 0;
            for( int m = 0; m < 3; m++ )
            {
                cx += pt.xy[2 * pt.tri[3 * t + m]];
                cy += pt.xy[2 * pt.tri[3 * t + m] + 1];
            }
            kd_insert3( pt.kd, cx / 3.0, cy / 3.0, 0.0, (void*)&pt.kdPayload[t] );
        }
    }

    // Containment with the three vertices in GLOBAL_ID order. Triangle emits the vertices of a
    // given triangle in an order that depends on the point set it was handed, and the sign
    // tests below are roundoff-sensitive for a point within an ulp of an edge; evaluating them
    // in a canonical order makes "does this triangle contain the point" the same on every rank.
    auto tri_contains = [&]( const PanelTri& pt, int t, double x, double y ) {
        int v[3] = { pt.tri[3 * t], pt.tri[3 * t + 1], pt.tri[3 * t + 2] };
        std::sort( v, v + 3, [&]( int a, int b ) { return faceGID[pt.global[a]] < faceGID[pt.global[b]]; } );
        const double* A = &pt.xy[2 * v[0]];
        const double* B = &pt.xy[2 * v[1]];
        const double* C = &pt.xy[2 * v[2]];
        const double s1 = ( B[0] - A[0] ) * ( y - A[1] ) - ( B[1] - A[1] ) * ( x - A[0] );
        const double s2 = ( C[0] - B[0] ) * ( y - B[1] ) - ( C[1] - B[1] ) * ( x - B[0] );
        const double s3 = ( A[0] - C[0] ) * ( y - C[1] ) - ( A[1] - C[1] ) * ( x - C[0] );
        return ( s1 >= 0 && s2 >= 0 && s3 >= 0 ) || ( s1 <= 0 && s2 <= 0 && s3 <= 0 );
    };

    // Per owned target.
    for( size_t ixFirst = 0; ixFirst < meshOutput.faces.size(); ixFirst++ )
    {
        Node nodeQ = GetFaceCentroid( meshOutput.faces[ixFirst], meshOutput.nodes );
        nodeQ      = nodeQ.Normalized();
        double dLon, dLat;
        XYZtoRLL_Rad( nodeQ.x, nodeQ.y, nodeQ.z, dLon, dLat );
        const int ip = panel_of_point( P, dLon, dLat );
        if( ip < 0 || panels[ip].kd == nullptr )
            MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapDelaunay_MOAB] target " << ixFirst << " falls in no triangulated panel" );
        PanelTri& pt = panels[ip];
        double gx, gy;
        GnomonicProjection( P[ip].lonTan, P[ip].latTan, dLon, dLat, gx, gy );

        kdres* res = kd_nearest3( pt.kd, gx, gy, 0.0 );
        int tStart = *(int*)kd_res_item_data( res );
        kd_res_free( res );

        // Walk to the containing triangle. Frontier ordered by the sorted GID triple so a point
        // on a shared edge resolves the same way on every rank.
        auto tri_key = [&]( int t ) {
            int g[3] = { faceGID[pt.global[pt.tri[3 * t]]], faceGID[pt.global[pt.tri[3 * t + 1]]], faceGID[pt.global[pt.tri[3 * t + 2]]] };
            std::sort( g, g + 3 );
            return std::make_tuple( g[0], g[1], g[2] );
        };
        int tFinal = -1;
        std::set< int > seen;
        std::vector< int > frontier( 1, tStart );
        seen.insert( tStart );
        if( tri_contains( pt, tStart, gx, gy ) ) tFinal = tStart;
        while( tFinal < 0 && !frontier.empty() )
        {
            std::vector< int > next;
            for( int t : frontier )
            {
                for( int m = 0; m < 3; m++ )
                {
                    const int u = pt.nbr[3 * t + m];
                    if( u < 0 || seen.count( u ) ) continue;
                    seen.insert( u );
                    next.push_back( u );
                }
            }
            std::sort( next.begin(), next.end(), [&]( int a, int b ) { return tri_key( a ) < tri_key( b ); } );
            for( int u : next )
                if( tri_contains( pt, u, gx, gy ) )
                {
                    tFinal = u;
                    break;
                }
            frontier.swap( next );
        }
        if( tFinal < 0 )
            MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapDelaunay_MOAB] rank " << rank << ": target face " << ixFirst
                                              << " is contained by no local triangle -- increase --ghost" );

        // A target on a shared edge is contained by both triangles of the pair; which one the
        // walk reaches first depends on where it started. Take the one with the smaller sorted
        // GLOBAL_ID triple among the containing candidates. A containing neighbour that is
        // missing (coverage boundary) cannot be compared, so that case is an error.
        {
            int best = tFinal;
            for( int m = 0; m < 3; m++ )
            {
                const int u = pt.nbr[3 * tFinal + m];
                if( u >= 0 )
                {
                    if( tri_contains( pt, u, gx, gy ) && tri_key( u ) < tri_key( best ) ) best = u;
                }
                else
                {
                    // Edge opposite vertex m has no neighbour: is the point on it?
                    const int a = pt.tri[3 * tFinal + ( m + 1 ) % 3], b = pt.tri[3 * tFinal + ( m + 2 ) % 3];
                    const double* A = &pt.xy[2 * a];
                    const double* B = &pt.xy[2 * b];
                    const double sgn = ( B[0] - A[0] ) * ( gy - A[1] ) - ( B[1] - A[1] ) * ( gx - A[0] );
                    const double L2  = ( B[0] - A[0] ) * ( B[0] - A[0] ) + ( B[1] - A[1] ) * ( B[1] - A[1] );
                    if( sgn * sgn <= 1e-24 * L2 * L2 )
                        MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapDelaunay_MOAB] rank " << rank << ": target face "
                                                          << ixFirst << " lies on a triangle edge at the coverage boundary; "
                                                             "the other triangle is not local -- increase --ghost" );
                }
            }
            tFinal = best;
        }

        // Certificate: the circumdisc must stay clear of the coverage boundary, so no source
        // centroid absent from this rank could have been inside it.
        {
            const double* A = &pt.xy[2 * pt.tri[3 * tFinal]];
            const double* B = &pt.xy[2 * pt.tri[3 * tFinal + 1]];
            const double* C = &pt.xy[2 * pt.tri[3 * tFinal + 2]];
            double ux, uy, r2;
            circumcircle( A[0], A[1], B[0], B[1], C[0], C[1], ux, uy, r2 );
            for( size_t s = 0; s + 3 < pt.bxy.size(); s += 4 )
            {
                if( dist2_point_segment( ux, uy, pt.bxy[s], pt.bxy[s + 1], pt.bxy[s + 2], pt.bxy[s + 3] ) <= r2 )
                    MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapDelaunay_MOAB] rank " << rank << ": target face " << ixFirst
                                                      << " uses a triangle whose circumcircle reaches the coverage boundary -- "
                                                         "its Delaunay status cannot be certified locally; increase --ghost" );
            }
        }

        // Weights: the reference's spherical sub-areas, with the three vertices in GLOBAL_ID
        // order so the arithmetic is the same on every rank.
        int v[3] = { pt.global[pt.tri[3 * tFinal]], pt.global[pt.tri[3 * tFinal + 1]], pt.global[pt.tri[3 * tFinal + 2]] };
        std::sort( v, v + 3, [&]( int a, int b ) { return faceGID[a] < faceGID[b]; } );
        std::vector< double > vecSubAreas( 3 );
        double dTriangleArea = 0;
        for( int i = 0; i < 3; i++ )
        {
            Face faceCurrent( 3 );
            faceCurrent.SetNode( 0, 0 );
            faceCurrent.SetNode( 1, 1 );
            faceCurrent.SetNode( 2, 2 );
            NodeVector nodesCurrent;
            nodesCurrent.push_back( nodeQ );
            nodesCurrent.push_back( centroids[v[( i + 1 ) % 3]] );
            nodesCurrent.push_back( centroids[v[( i + 2 ) % 3]] );
            vecSubAreas[i] = CalculateFaceArea( faceCurrent, nodesCurrent );
            dTriangleArea += vecSubAreas[i];
        }
        for( int i = 0; i < 3; i++ )
            smatMap( static_cast< int >( ixFirst ), v[i] ) = vecSubAreas[i] / dTriangleArea;
    }

    for( auto& pt : panels )
        if( pt.kd ) kd_free( pt.kd );

    if( nCoCircularFlips && is_root )
        Announce( "[LinearRemapDelaunay_MOAB] %ld co-circular quad(s) resolved by the GLOBAL_ID rule", nCoCircularFlips );
    return moab::MB_SUCCESS;
}
