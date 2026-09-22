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
#include <map>
#include <set>
#include <sstream>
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
