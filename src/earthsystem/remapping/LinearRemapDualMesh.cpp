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
#include "moab/earthsystem/remapping/TempestOnlineMap.hpp"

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

/* The certified global dual of the coverage mesh.
 *
 * Both dual-mesh kernels (bilinear at target centroids, integrated bilinear at overlap
 * quadrature points) need the same three things: the dual faces, a way to find the one
 * containing a point that does not depend on the decomposition, and a proof that the answer is
 * a complete dual face rather than one truncated by the coverage boundary. That is this class;
 * the kernels differ only in which points they ask about and what they do with the weights.
 */
namespace moab
{

class DualMeshLocator
{
  public:
    ~DualMeshLocator()
    {
        if( m_kd ) kd_free( m_kd );
    }

    /* walkKeyOf: decomposition-independent ordering key per source vertex (GLOBAL_ID when the
     * coverage vertices carry unique ids, else the rank in lexicographic coordinate order). */
    moab::ErrorCode build( Mesh& meshInput, const std::vector< long long >& walkKey )
    {
        m_mesh    = &meshInput;
        m_walkKey = walkKey;
        const int nFaces = static_cast< int >( meshInput.faces.size() );
        const int nVerts = static_cast< int >( meshInput.nodes.size() );
        if( meshInput.edgemap.size() == 0 ) meshInput.ConstructEdgeMap( false );
        if( meshInput.revnodearray.size() == 0 ) meshInput.ConstructReverseNodeArray();

        m_dualNodes.resize( nFaces );
        for( int i = 0; i < nFaces; i++ )
            m_dualNodes[i] = dual_node_of_face( meshInput, meshInput.faces[i] );

        // A dual face is complete when every edge at its vertex has a face on both sides. On
        // the coverage boundary that fails; such a face may be walked through but is never a
        // valid answer.
        m_ringComplete.assign( nVerts, 1 );
        for( EdgeMap::const_iterator it = meshInput.edgemap.begin(); it != meshInput.edgemap.end(); ++it )
        {
            if( it->second[0] == InvalidFace || it->second[1] == InvalidFace )
            {
                m_ringComplete[it->first[0]] = 0;
                m_ringComplete[it->first[1]] = 0;
            }
        }
        m_dualFaces.clear();
        m_dualFaces.reserve( nVerts );
        for( int iv = 0; iv < nVerts; iv++ )
        {
            const std::set< int >& incident = meshInput.revnodearray[iv];
            if( incident.size() < 3 )
            {
                m_ringComplete[iv] = 0;
                Face f( static_cast< int >( incident.size() ) );
                int k = 0;
                for( std::set< int >::const_iterator t = incident.begin(); t != incident.end(); ++t )
                    f.SetNode( k++, *t );
                m_dualFaces.push_back( f );
                continue;
            }
            m_dualFaces.push_back( dual_face_of_vertex( meshInput, m_dualNodes, iv, incident ) );
        }

        // D(v) and D(w) share a dual edge exactly when (v, w) is a source edge.
        m_neighbors.assign( nVerts, std::vector< int >() );
        for( EdgeMap::const_iterator it = meshInput.edgemap.begin(); it != meshInput.edgemap.end(); ++it )
        {
            m_neighbors[it->first[0]].push_back( it->first[1] );
            m_neighbors[it->first[1]].push_back( it->first[0] );
        }
        for( int iv = 0; iv < nVerts; iv++ )
            std::sort( m_neighbors[iv].begin(), m_neighbors[iv].end(),
                       [this]( int a, int b ) { return m_walkKey[a] < m_walkKey[b]; } );

        m_kd = kd_create( 3 );
        m_kdPayload.resize( nVerts );
        for( int iv = 0; iv < nVerts; iv++ )
        {
            m_kdPayload[iv]   = iv;
            Node nodeCentroid = GetFaceCentroid( m_dualFaces[iv], m_dualNodes );
            nodeCentroid      = nodeCentroid.Normalized();
            kd_insert3( m_kd, nodeCentroid.x, nodeCentroid.y, nodeCentroid.z, static_cast< void* >( &m_kdPayload[iv] ) );
        }
        m_visited.assign( nVerts, 0 );
        return moab::MB_SUCCESS;
    }

    /* Index of the complete dual face containing q, or -1 if the walk reached no complete
     * containing face (the caller reports which point could not be served). */
    int locate( const Node& q )
    {
        kdres* res   = kd_nearest3( m_kd, q.x, q.y, q.z );
        const int i0 = *static_cast< int* >( kd_res_item_data( res ) );
        kd_res_free( res );

        for( int t : m_touched )
            m_visited[t] = 0;
        m_touched.clear();

        int found = -1;
        std::vector< int > current( 1, i0 );
        m_visited[i0] = 1;
        m_touched.push_back( i0 );
        if( contains( i0, q ) ) found = i0;
        while( found < 0 && !current.empty() )
        {
            std::vector< int > next;
            for( int ic : current )
            {
                for( int in : m_neighbors[ic] )
                {
                    if( m_visited[in] ) continue;
                    m_visited[in] = 1;
                    m_touched.push_back( in );
                    if( contains( in, q ) )
                    {
                        found = in;
                        break;
                    }
                    next.push_back( in );
                }
                if( found >= 0 ) break;
            }
            std::sort( next.begin(), next.end(), [this]( int a, int b ) { return m_walkKey[a] < m_walkKey[b]; } );
            current.swap( next );
        }
        if( found < 0 ) return -1;
        // A point within roundoff of a dual edge is contained by both faces sharing it, and
        // which one the walk reaches first depends on where it started (the nearest dual
        // centroid, whose tie-breaks depend on insertion order). Among the containing
        // candidates -- the face found and its dual neighbours -- take the smallest walk key,
        // so every rank answers the same. Quadrature points of overlap polygons land on dual
        // edges often enough for this to matter; target centroids essentially never do.
        for( int in : m_neighbors[found] )
            if( m_walkKey[in] < m_walkKey[found] && contains( in, q ) ) found = in;
        if( !m_ringComplete[found] ) return -1;
        return found;
    }

    bool found_but_incomplete() const
    {
        return m_lastIncomplete;
    }

    Face& face( int iv )
    {
        return m_dualFaces[iv];
    }
    const NodeVector& nodes() const
    {
        return m_dualNodes;
    }
    NodeVector face_nodes( int iv ) const
    {
        NodeVector nv;
        nv.reserve( m_dualFaces[iv].edges.size() );
        for( size_t i = 0; i < m_dualFaces[iv].edges.size(); i++ )
            nv.push_back( m_dualNodes[m_dualFaces[iv][i]] );
        return nv;
    }

  private:
    bool contains( int iv, const Node& q ) const
    {
        const Face& f = m_dualFaces[iv];
        NodeVector nv;
        nv.reserve( f.edges.size() );
        for( size_t i = 0; i < f.edges.size(); i++ )
            nv.push_back( m_dualNodes[f[i]] );
        return DoesFaceContainPoint( nv, q.x, q.y, q.z );
    }

    Mesh* m_mesh = nullptr;
    NodeVector m_dualNodes;
    std::vector< Face > m_dualFaces;
    std::vector< char > m_ringComplete;
    std::vector< std::vector< int > > m_neighbors;
    std::vector< long long > m_walkKey;
    kdtree* m_kd = nullptr;
    std::vector< int > m_kdPayload;
    std::vector< char > m_visited;
    std::vector< int > m_touched;
    bool m_lastIncomplete = false;
};

}  // namespace moab

/* Decomposition-independent ordering key per coverage source vertex. */
moab::ErrorCode moab::TempestOnlineMap::BuildDualWalkKeys( std::vector< long long >& walkKey )
{
    const Mesh& meshInput = *m_meshInputCov;
    const int nVerts      = static_cast< int >( meshInput.nodes.size() );
    walkKey.assign( nVerts, 0 );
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
        // Rank in lexicographic coordinate order: identical on every rank holding the vertex,
        // since the coordinates are exact copies.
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
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::LinearRemapBilinear_MOAB()
{
    const Mesh& meshOutput = *m_meshOutput;
    std::vector< long long > walkKey;
    MB_CHK_ERR( this->BuildDualWalkKeys( walkKey ) );
    moab::DualMeshLocator dual;
    MB_CHK_ERR( dual.build( *m_meshInputCov, walkKey ) );
    SparseMatrix< double >& smatMap = this->GetSparseMatrix();

    for( size_t ixFirst = 0; ixFirst < meshOutput.faces.size(); ixFirst++ )
    {
        Node nodeQ = GetFaceCentroid( meshOutput.faces[ixFirst], meshOutput.nodes );
        nodeQ      = nodeQ.Normalized();
        const int iFaceFinal = dual.locate( nodeQ );
        if( iFaceFinal < 0 )
            MB_SET_ERR( moab::MB_FAILURE,
                        "[LinearRemapBilinear_MOAB] rank "
                            << rank << ": target face " << ixFirst
                            << " is contained by no complete local dual face -- the coverage set is too small "
                               "for the bilinear stencil; increase --ghost" );

        NodeVector nodesCurrentFace = dual.face_nodes( iFaceFinal );
        std::vector< double > vecContributingFaceWeights;
        std::vector< int > vecContributingFaceI;
        BilinearWeights( nodeQ, nodesCurrentFace, dual.face( iFaceFinal ), vecContributingFaceWeights,
                         vecContributingFaceI );

        for( size_t i = 0; i < vecContributingFaceI.size(); i++ )
        {
            if( vecContributingFaceWeights[i] < -1e-12 || vecContributingFaceWeights[i] > 1 + 1e-12 )
                MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapBilinear_MOAB] non-monotone weight "
                                                  << vecContributingFaceWeights[i] << " for target face " << ixFirst );
            smatMap( static_cast< int >( ixFirst ), vecContributingFaceI[i] ) = vecContributingFaceWeights[i];
        }
    }
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

/* Integrated bilinear: the same certified dual, evaluated at the quadrature points of every
 * overlap polygon rather than at target centroids, and accumulated into the target row with the
 * reference's weighting. The source-face loop runs in Tempest face order, which is ascending
 * GLOBAL_ID, and every overlap piece of an owned target is local, so the order in which
 * contributions reach a matrix entry is the serial order.
 */
moab::ErrorCode moab::TempestOnlineMap::LinearRemapIntegratedBilinear_MOAB()
{
    const Mesh& meshInput   = *m_meshInputCov;
    const Mesh& meshOutput  = *m_meshOutput;
    const Mesh& meshOverlap = *m_meshOverlap;

    std::vector< long long > walkKey;
    MB_CHK_ERR( this->BuildDualWalkKeys( walkKey ) );
    moab::DualMeshLocator dual;
    MB_CHK_ERR( dual.build( *m_meshInputCov, walkKey ) );

    const int TriQuadRuleOrder = 4;
    TriangularQuadratureRule triquadrule( TriQuadRuleOrder );
    const DataArray2D< double >& dG = triquadrule.GetG();
    const DataArray1D< double >& dW = triquadrule.GetW();
    SparseMatrix< double >& smatMap = this->GetSparseMatrix();

    int ixOverlap = 0;
    for( size_t ixFirst = 0; ixFirst < meshInput.faces.size(); ixFirst++ )
    {
        int ixOverlapBegin = ixOverlap, ixOverlapEnd = ixOverlap;
        for( ; ixOverlapEnd < (int)meshOverlap.faces.size(); ixOverlapEnd++ )
            if( meshOverlap.vecSourceFaceIx[ixOverlapEnd] != (int)ixFirst ) break;
        const int nOverlapFaces = ixOverlapEnd - ixOverlapBegin;
        if( nOverlapFaces == 0 ) continue;

        for( int j = 0; j < nOverlapFaces; j++ )
        {
            const int iTargetFace = meshOverlap.vecTargetFaceIx[ixOverlap + j];
            if( iTargetFace < 0 ) continue;  // ghost piece: the owner accumulates it
            const Face& faceOverlap = meshOverlap.faces[ixOverlap + j];
            const int nSubTriangles = faceOverlap.edges.size() - 2;

            DataArray2D< double > dQuadPtWeight( nSubTriangles, dW.GetRows() );
            DataArray2D< Node > dQuadPtNodes( nSubTriangles, dW.GetRows() );
            double dQuadratureArea = 0.0;
            for( int k = 0; k < nSubTriangles; k++ )
                for( int p = 0; p < (int)dW.GetRows(); p++ )
                {
                    dQuadPtWeight( k, p ) = CalculateSphericalTriangleJacobianBarycentric(
                        meshOverlap.nodes[faceOverlap[0]], meshOverlap.nodes[faceOverlap[k + 1]],
                        meshOverlap.nodes[faceOverlap[k + 2]], dG( p, 0 ), dG( p, 1 ), &( dQuadPtNodes( k, p ) ) );
                    dQuadPtWeight( k, p ) *= dW[p];
                    dQuadratureArea += dQuadPtWeight( k, p );
                }

            for( int k = 0; k < nSubTriangles; k++ )
                for( int p = 0; p < (int)dW.GetRows(); p++ )
                {
                    Node& nodeQ          = dQuadPtNodes( k, p );
                    const int iFaceFinal = dual.locate( nodeQ );
                    if( iFaceFinal < 0 )
                        MB_SET_ERR( moab::MB_FAILURE,
                                    "[LinearRemapIntegratedBilinear_MOAB] rank "
                                        << rank << ": a quadrature point of the overlap of source face " << ixFirst
                                        << " with target face " << iTargetFace
                                        << " is contained by no complete local dual face -- increase --ghost" );

                    NodeVector nodesCurrentFace = dual.face_nodes( iFaceFinal );
                    std::vector< double > vecContributingFaceWeights;
                    std::vector< int > vecContributingFaceI;
                    BilinearWeights( nodeQ, nodesCurrentFace, dual.face( iFaceFinal ), vecContributingFaceWeights,
                                     vecContributingFaceI );

                    for( size_t i = 0; i < vecContributingFaceI.size(); i++ )
                    {
                        if( vecContributingFaceWeights[i] < -1e-12 || vecContributingFaceWeights[i] > 1 + 1e-12 )
                            MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapIntegratedBilinear_MOAB] non-monotone weight "
                                                              << vecContributingFaceWeights[i] );
                        smatMap( iTargetFace, vecContributingFaceI[i] ) +=
                            vecContributingFaceWeights[i] * dQuadPtWeight( k, p ) *
                            meshOverlap.vecFaceArea[ixOverlap + j] / dQuadratureArea /
                            meshOutput.vecFaceArea[iTargetFace];
                    }
                }
        }
        ixOverlap += nOverlapFaces;
    }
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
        in.pointlist      = static_cast< REAL* >( malloc( n * 2 * sizeof( REAL ) ) );
        in.segmentlist    = static_cast< int* >( malloc( 0 ) );
        for( int j = 0; j < 2 * n; j++ )
            in.pointlist[j] = pt.xy[j];
        char options[] = "cjzenYQ";  // the reference's switches
        triangulate( options, &in, &out, &vorout );

        pt.tri.assign( out.trianglelist, out.trianglelist + 3 * out.numberoftriangles );
        pt.nbr.assign( out.neighborlist, out.neighborlist + 3 * out.numberoftriangles );
        free( in.pointlist );
        free( in.segmentlist );
        for( void* q : { static_cast< void* >( out.pointlist ), static_cast< void* >( out.pointattributelist ),
                         static_cast< void* >( out.pointmarkerlist ), static_cast< void* >( out.trianglelist ),
                         static_cast< void* >( out.triangleattributelist ), static_cast< void* >( out.neighborlist ),
                         static_cast< void* >( out.segmentlist ), static_cast< void* >( out.segmentmarkerlist ),
                         static_cast< void* >( out.edgelist ), static_cast< void* >( out.edgemarkerlist ),
                         static_cast< void* >( vorout.pointlist ), static_cast< void* >( vorout.pointattributelist ),
                         static_cast< void* >( vorout.edgelist ), static_cast< void* >( vorout.normlist ) } )
            if( q ) free( q );

        // Co-circular quads: Triangle resolves them by its internal point order, which depends
        // on the point set. Replace that by a rule on GLOBAL_IDs so every rank agrees: of the
        // two diagonals, keep the one whose endpoints contain the smallest id of the four.
        // Processed in a canonical order and iterated to a fixed point.
        const int nT = static_cast< int >( pt.tri.size() / 3 );
        auto gid_of  = [&]( int panelPt ) { return faceGID[pt.global[panelPt]]; };
        // A ring of n co-circular points (the first latitude ring of an RLL source around a
        // pole) converges to the fan from its smallest id only after up to n-3 dependent flips,
        // so the pass count is bounded by the number of interior edges, not by a constant, and
        // stopping short is an error: the diagonals left would be Triangle's, i.e. rank-local.
        const int maxPasses = std::max( 8, 3 * nT );
        bool converged      = false;
        for( int pass = 0; pass < maxPasses && !converged; pass++ )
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
            if( work.empty() )
            {
                converged = true;
                break;
            }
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
            if( flipped == 0 ) converged = true;
        }
        if( !converged )
            MB_SET_ERR( moab::MB_FAILURE, "[LinearRemapDelaunay_MOAB] rank "
                                              << rank << ": the co-circular diagonal rule did not reach a fixed point in "
                                              << maxPasses << " passes on panel " << i
                                              << "; the triangulation would depend on the decomposition" );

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
            kd_insert3( pt.kd, cx / 3.0, cy / 3.0, 0.0, static_cast< void* >( &pt.kdPayload[t] ) );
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
        int tStart = *static_cast< int* >( kd_res_item_data( res ) );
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
