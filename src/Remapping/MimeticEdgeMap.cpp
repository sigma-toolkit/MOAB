#include "moab/Remapping/MimeticEdgeMap.hpp"

#include "moab/ErrorHandler.hpp"
#include "moab/Interface.hpp"
#include "moab/IntxMesh/Intx2MeshEdges.hpp"
#include "moab/Range.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <limits>
#include <map>
#include <set>
#include <utility>

#ifdef MOAB_HAVE_EIGEN3
#include <cmath>
#include <complex>
#endif

#ifdef MOAB_HAVE_OPENMP
#include <omp.h>
#endif

#ifdef MOAB_HAVE_MPI
#include "MBParallelConventions.h"
#include "moab/TupleList.hpp"
#endif

namespace moab
{

namespace
{

    bool edge_id_less( const EdgeDof& left, const EdgeDof& right )
    {
        return left.global_id < right.global_id;
    }

    ErrorCode validate_id_tag( Interface* mb, Tag tag, const std::string& tag_name, const char* role )
    {
        DataType type;
        int length = 0;
        MB_CHK_SET_ERR( mb->tag_get_data_type( tag, type ),
                        "Failed to get data type for " << role << " ID tag " << tag_name );
        MB_CHK_SET_ERR( mb->tag_get_length( tag, length ),
                        "Failed to get length for " << role << " ID tag " << tag_name );
        if( type != MB_TYPE_INTEGER || length != 1 )
            MB_CHK_SET_ERR( MB_FAILURE, "Configured "
                                            << role << " ID tag " << tag_name
                                            << " must be a scalar integer tag (type MB_TYPE_INTEGER, length 1)" );
        return MB_SUCCESS;
    }

}  // namespace

ErrorCode EdgeDofTopology::build( Interface* mb,
                                  EntityHandle meshset,
                                  const std::string& edge_id_tag_name,
                                  const std::string& vertex_id_tag_name )
{
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot build edge topology with a null MOAB interface" );

    edges_.clear();
    incidences_.clear();

    Tag edge_id_tag;
    Tag vertex_id_tag;
    MB_CHK_SET_ERR( mb->tag_get_handle( edge_id_tag_name.c_str(), edge_id_tag ),
                    "Failed to get edge ID tag " << edge_id_tag_name );
    MB_CHK_SET_ERR( mb->tag_get_handle( vertex_id_tag_name.c_str(), vertex_id_tag ),
                    "Failed to get vertex ID tag " << vertex_id_tag_name );
    MB_CHK_SET_ERR( validate_id_tag( mb, edge_id_tag, edge_id_tag_name, "edge" ),
                    "Configured edge ID tag " << edge_id_tag_name
                                              << " must be a scalar integer tag (type MB_TYPE_INTEGER, length 1)" );
    MB_CHK_SET_ERR( validate_id_tag( mb, vertex_id_tag, vertex_id_tag_name, "vertex" ),
                    "Configured vertex ID tag " << vertex_id_tag_name
                                                << " must be a scalar integer tag (type MB_TYPE_INTEGER, length 1)" );

    Range mesh_edges;
    Range cells;
    MB_CHK_SET_ERR( mb->get_entities_by_type( meshset, MBEDGE, mesh_edges ),
                    "Failed to get explicit edges from meshset" );
    MB_CHK_SET_ERR( mb->get_entities_by_dimension( meshset, 2, cells ), "Failed to get cells from meshset" );
    if( mesh_edges.empty() ) MB_CHK_SET_ERR( MB_FAILURE, "Mimetic edge topology requires explicit edges" );

    std::set< int > edge_ids;
    std::map< EntityHandle, int > vertex_ids;
    std::map< std::pair< int, int >, size_t > edge_by_endpoint_ids;
    edges_.reserve( mesh_edges.size() );

    for( Range::const_iterator it = mesh_edges.begin(); it != mesh_edges.end(); ++it )
    {
        const EntityHandle edge  = *it;
        const EntityHandle* conn = NULL;
        int conn_size            = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( edge, conn, conn_size ), "Failed to get connectivity for edge " << edge );
        if( conn_size != 2 || conn[0] == conn[1] )
            MB_CHK_SET_ERR( MB_FAILURE, "Edge " << edge << " must connect two distinct vertices" );

        int edge_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( edge_id_tag, &edge, 1, &edge_gid ), "Failed to read ID for edge " << edge );
        if( edge_gid <= 0 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge " << edge << " has a missing or nonpositive ID" );
        if( !edge_ids.insert( edge_gid ).second ) MB_CHK_SET_ERR( MB_FAILURE, "Duplicate edge global ID " << edge_gid );

        int endpoint_gids[2] = { 0, 0 };
        MB_CHK_SET_ERR( mb->tag_get_data( vertex_id_tag, conn, 2, endpoint_gids ),
                        "Failed to read endpoint IDs for edge " << edge_gid );
        for( int endpoint = 0; endpoint < 2; ++endpoint )
        {
            if( endpoint_gids[endpoint] <= 0 )
                MB_CHK_SET_ERR( MB_FAILURE, "Edge " << edge_gid << " has a missing or nonpositive endpoint ID" );
            std::map< EntityHandle, int >::const_iterator known = vertex_ids.find( conn[endpoint] );
            if( known != vertex_ids.end() && known->second != endpoint_gids[endpoint] )
                MB_CHK_SET_ERR( MB_FAILURE, "Inconsistent vertex ID on edge " << edge_gid );
            vertex_ids[conn[endpoint]] = endpoint_gids[endpoint];
        }
        if( endpoint_gids[0] == endpoint_gids[1] )
            MB_CHK_SET_ERR( MB_FAILURE, "Edge " << edge_gid << " has duplicate endpoint IDs" );

        EdgeDof edge_dof;
        edge_dof.edge      = edge;
        edge_dof.global_id = edge_gid;
        if( endpoint_gids[0] < endpoint_gids[1] )
        {
            edge_dof.low_vertex      = conn[0];
            edge_dof.high_vertex     = conn[1];
            edge_dof.low_vertex_gid  = endpoint_gids[0];
            edge_dof.high_vertex_gid = endpoint_gids[1];
        }
        else
        {
            edge_dof.low_vertex      = conn[1];
            edge_dof.high_vertex     = conn[0];
            edge_dof.low_vertex_gid  = endpoint_gids[1];
            edge_dof.high_vertex_gid = endpoint_gids[0];
        }

        const std::pair< int, int > endpoint_key( edge_dof.low_vertex_gid, edge_dof.high_vertex_gid );
        if( edge_by_endpoint_ids.find( endpoint_key ) != edge_by_endpoint_ids.end() )
            MB_CHK_SET_ERR( MB_FAILURE,
                            "Duplicate edge endpoint-ID pair " << endpoint_key.first << "," << endpoint_key.second );
        edge_by_endpoint_ids[endpoint_key] = edges_.size();
        edges_.push_back( edge_dof );
    }

    std::set< int > unique_vertex_ids;
    for( std::map< EntityHandle, int >::const_iterator it = vertex_ids.begin(); it != vertex_ids.end(); ++it )
        if( !unique_vertex_ids.insert( it->second ).second )
            MB_CHK_SET_ERR( MB_FAILURE, "Duplicate vertex global ID " << it->second );

    std::sort( edges_.begin(), edges_.end(), edge_id_less );
    edge_by_endpoint_ids.clear();
    for( size_t i = 0; i < edges_.size(); ++i )
        edge_by_endpoint_ids[std::make_pair( edges_[i].low_vertex_gid, edges_[i].high_vertex_gid )] = i;

    std::map< EntityHandle, std::map< EntityHandle, int > > edge_cell_orientations;
    for( Range::const_iterator cell_it = cells.begin(); cell_it != cells.end(); ++cell_it )
    {
        const EntityHandle cell  = *cell_it;
        const EntityHandle* conn = NULL;
        int conn_size            = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( cell, conn, conn_size ), "Failed to get connectivity for cell " << cell );
        if( conn_size < 3 ) MB_CHK_SET_ERR( MB_FAILURE, "Cell " << cell << " has invalid connectivity" );

        for( int local_edge = 0; local_edge < conn_size; ++local_edge )
        {
            const EntityHandle start                                     = conn[local_edge];
            const EntityHandle end                                       = conn[( local_edge + 1 ) % conn_size];
            const std::map< EntityHandle, int >::const_iterator start_id = vertex_ids.find( start );
            const std::map< EntityHandle, int >::const_iterator end_id   = vertex_ids.find( end );
            if( start_id == vertex_ids.end() || end_id == vertex_ids.end() )
                MB_CHK_SET_ERR( MB_FAILURE,
                                "Cell " << cell << " references a vertex not connected to an explicit edge" );

            const std::pair< int, int > endpoint_key( std::min( start_id->second, end_id->second ),
                                                      std::max( start_id->second, end_id->second ) );
            const std::map< std::pair< int, int >, size_t >::const_iterator edge_it =
                edge_by_endpoint_ids.find( endpoint_key );
            if( edge_it == edge_by_endpoint_ids.end() )
                MB_CHK_SET_ERR( MB_FAILURE, "Cell " << cell << " has no explicit edge for local edge " << local_edge );

            const EdgeDof& edge                              = edges_[edge_it->second];
            const int orientation                            = start_id->second == edge.low_vertex_gid ? 1 : -1;
            std::map< EntityHandle, int >& cell_orientations = edge_cell_orientations[edge.edge];
            if( cell_orientations.find( cell ) != cell_orientations.end() )
                MB_CHK_SET_ERR( MB_FAILURE,
                                "Cell " << cell << " references edge " << edge.global_id << " more than once" );
            cell_orientations[cell] = orientation;

            CellEdgeIncidence incidence;
            incidence.cell           = cell;
            incidence.local_edge     = local_edge;
            incidence.edge           = edge.edge;
            incidence.edge_global_id = edge.global_id;
            incidence.orientation    = orientation;
            incidences_.push_back( incidence );
        }
    }

    for( std::vector< EdgeDof >::const_iterator it = edges_.begin(); it != edges_.end(); ++it )
    {
        const std::map< EntityHandle, int >& cell_orientations = edge_cell_orientations[it->edge];
        const size_t count                                     = cell_orientations.size();
        if( count < 1 || count > 2 )
            MB_CHK_SET_ERR( MB_FAILURE, "Edge " << it->global_id << " has nonmanifold cell incidence count " << count );
        if( count == 2 )
        {
            std::map< EntityHandle, int >::const_iterator incidence = cell_orientations.begin();
            const int first_orientation                             = incidence->second;
            ++incidence;
            if( first_orientation == incidence->second )
                MB_CHK_SET_ERR( MB_FAILURE,
                                "Edge " << it->global_id << " has two cell incidences with the same orientation" );
        }
    }

    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_EIGEN3
namespace
{

const double numerical_tolerance = 1.0e-13;

struct LocalEdge
{
    Eigen::Vector2d a;
    Eigen::Vector2d b;
    Eigen::Vector2d normal;
    double length;
};

struct GaussPoint
{
    double x;
    double weight;
};

const GaussPoint gauss10[10] = {
    { -0.9739065285171717, 0.0666713443086881 }, { -0.8650633666889845, 0.1494513491505806 },
    { -0.6794095682990244, 0.2190863625159820 }, { -0.4333953941292472, 0.2692667193099963 },
    { -0.1488743389816312, 0.2955242247147529 }, { 0.1488743389816312, 0.2955242247147529 },
    { 0.4333953941292472, 0.2692667193099963 },  { 0.6794095682990244, 0.2190863625159820 },
    { 0.8650633666889845, 0.1494513491505806 },  { 0.9739065285171717, 0.0666713443086881 }
};

double signed_area( const std::vector< Eigen::Vector2d >& points )
{
    double twice_area = 0.0;
    for( size_t i = 0; i < points.size(); ++i )
    {
        const Eigen::Vector2d& a = points[i];
        const Eigen::Vector2d& b = points[( i + 1 ) % points.size()];
        twice_area += a.x() * b.y() - b.x() * a.y();
    }
    return 0.5 * twice_area;
}

Eigen::Vector2d polygon_centroid( const std::vector< Eigen::Vector2d >& points )
{
    double twice_area = 0.0;
    Eigen::Vector2d weighted( 0.0, 0.0 );
    for( size_t i = 0; i < points.size(); ++i )
    {
        const Eigen::Vector2d& a = points[i];
        const Eigen::Vector2d& b = points[( i + 1 ) % points.size()];
        const double cross       = a.x() * b.y() - b.x() * a.y();
        twice_area += cross;
        weighted += ( a + b ) * cross;
    }
    return weighted / ( 3.0 * twice_area );
}

void harmonic_basis( int degree,
                     const Eigen::Vector2d& point,
                     double& p,
                     double& q,
                     Eigen::Vector2d& grad_p,
                     Eigen::Vector2d& grad_q )
{
    const std::complex< double > z( point.x(), point.y() );
    const std::complex< double > zk = std::pow( z, degree );
    const std::complex< double > derivative = degree == 1 ? std::complex< double >( 1.0, 0.0 )
                                                          : std::pow( z, degree - 1 );
    p      = zk.real();
    q      = zk.imag();
    grad_p = Eigen::Vector2d( degree * derivative.real(), -degree * derivative.imag() );
    grad_q = Eigen::Vector2d( degree * derivative.imag(), degree * derivative.real() );
}

template < typename Function >
double integrate_edge( const Eigen::Vector2d& a, const Eigen::Vector2d& b, const Function& function )
{
    static const double x[4] = { -0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
                                 0.8611363115940526 };
    static const double w[4] = { 0.3478548451374538, 0.6521451548625461, 0.6521451548625461,
                                 0.3478548451374538 };
    const Eigen::Vector2d midpoint = 0.5 * ( a + b );
    const Eigen::Vector2d half     = 0.5 * ( b - a );
    double sum                     = 0.0;
    for( int i = 0; i < 4; ++i ) sum += w[i] * function( midpoint + x[i] * half );
    return half.norm() * sum;
}

template < typename Function >
double integrate_triangle_duffy( const Eigen::Vector2d& a,
                                 const Eigen::Vector2d& b,
                                 const Eigen::Vector2d& c,
                                 const Function& function )
{
    const Eigen::Vector2d ab = b - a;
    const Eigen::Vector2d bc = c - b;
    const double jacobian    = std::abs( ab.x() * bc.y() - ab.y() * bc.x() );
    double sum               = 0.0;
    for( int i = 0; i < 10; ++i )
    {
        const double u  = 0.5 * ( gauss10[i].x + 1.0 );
        const double wu = 0.5 * gauss10[i].weight;
        for( int j = 0; j < 10; ++j )
        {
            const double v  = 0.5 * ( gauss10[j].x + 1.0 );
            const double wv = 0.5 * gauss10[j].weight;
            sum += wu * wv * u * function( a + u * ab + u * v * bc );
        }
    }
    return jacobian * sum;
}

ErrorCode project_point( const CartVect& point,
                         const CartVect& center,
                         const CartVect& frame_x,
                         const CartVect& frame_y,
                         Eigen::Vector2d& projected )
{
    CartVect unit = point;
    const double norm = unit.length();
    if( norm <= numerical_tolerance ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot project a zero spherical point" );
    unit /= norm;
    const double denominator = unit % center;
    if( denominator <= numerical_tolerance )
        MB_CHK_SET_ERR( MB_FAILURE, "Spherical point lies outside the source-cell gnomonic hemisphere" );
    const CartVect ray = unit / denominator;
    projected          = Eigen::Vector2d( ray % frame_x, ray % frame_y );
    return MB_SUCCESS;
}

Eigen::Matrix2d hodge_metric( const Eigen::Vector2d& xi )
{
    const double q2 = 1.0 + xi.squaredNorm();
    Eigen::Matrix2d metric;
    metric << 1.0 + xi.y() * xi.y(), -xi.x() * xi.y(), -xi.x() * xi.y(), 1.0 + xi.x() * xi.x();
    return metric / std::sqrt( q2 );
}

ErrorCode cell_geometry( Interface* mb,
                         EntityHandle cell,
                         CartVect& center,
                         CartVect& frame_x,
                         CartVect& frame_y,
                         std::vector< Eigen::Vector2d >& chart,
                         Eigen::Vector2d& centroid,
                         std::vector< LocalEdge >& edges )
{
    const EntityHandle* connectivity = NULL;
    int count                        = 0;
    MB_CHK_SET_ERR( mb->get_connectivity( cell, connectivity, count ),
                    "Failed to get connectivity for spherical source cell " << cell );
    if( count < 3 ) MB_CHK_SET_ERR( MB_FAILURE, "Spherical source cell " << cell << " has fewer than three vertices" );
    std::vector< double > coordinates( 3 * count );
    MB_CHK_SET_ERR( mb->get_coords( connectivity, count, &coordinates[0] ),
                    "Failed to get coordinates for spherical source cell " << cell );
    center = CartVect( 0.0 );
    std::vector< CartVect > points( count );
    for( int i = 0; i < count; ++i )
    {
        points[i] = CartVect( &coordinates[3 * i] );
        const double norm = points[i].length();
        if( norm <= numerical_tolerance ) MB_CHK_SET_ERR( MB_FAILURE, "Degenerate spherical source vertex" );
        points[i] /= norm;
        center += points[i];
    }
    if( center.length() <= numerical_tolerance ) MB_CHK_SET_ERR( MB_FAILURE, "Degenerate spherical source-cell center" );
    center.normalize();
    CartVect reference( 0.0, 0.0, 1.0 );
    if( std::abs( center % reference ) > 0.9 ) reference = CartVect( 1.0, 0.0, 0.0 );
    frame_y = center * reference;
    frame_y.normalize();
    frame_x = frame_y * center;
    frame_x.normalize();

    chart.resize( count );
    for( int i = 0; i < count; ++i )
        MB_CHK_SET_ERR( project_point( points[i], center, frame_x, frame_y, chart[i] ),
                        "Failed to project source cell " << cell << " into its gnomonic chart" );
    const double area = signed_area( chart );
    if( area <= numerical_tolerance )
        MB_CHK_SET_ERR( MB_FAILURE, "Spherical source cell " << cell << " is degenerate or not counter-clockwise" );
    centroid = polygon_centroid( chart );
    edges.resize( count );
    for( int i = 0; i < count; ++i )
    {
        const int j       = ( i + 1 ) % count;
        edges[i].a        = chart[i] - centroid;
        edges[i].b        = chart[j] - centroid;
        const Eigen::Vector2d delta = edges[i].b - edges[i].a;
        edges[i].length             = delta.norm();
        if( edges[i].length <= numerical_tolerance ) MB_CHK_SET_ERR( MB_FAILURE, "Degenerate source-cell edge" );
        edges[i].normal = Eigen::Vector2d( delta.y(), -delta.x() ) / edges[i].length;
    }
    return MB_SUCCESS;
}

// Wachspress coordinates of a strictly convex polygon and their gradients, in product
// form: N_i = c_i prod_{m != i-1, i} h_m with h_m the distance to edge m and
// c_i = 4 area(v_{i-1}, v_i, v_{i+1}) / (|e_{i-1}| |e_i|), lambda_i = N_i / sum_j N_j.
// `vertices` are relative to the chart centroid, so h stays well scaled on small cells.
void wachspress_coordinates( const std::vector< Eigen::Vector2d >& vertices,
                             const Eigen::Vector2d& point,
                             std::vector< double >& lambda,
                             std::vector< Eigen::Vector2d >& grad_lambda )
{
    const size_t n = vertices.size();
    std::vector< double > h( n ), length( n );
    std::vector< Eigen::Vector2d > normal( n );
    for( size_t k = 0; k < n; ++k )
    {
        const Eigen::Vector2d edge = vertices[( k + 1 ) % n] - vertices[k];
        length[k]                  = edge.norm();
        normal[k]                  = Eigen::Vector2d( edge.y(), -edge.x() ) / length[k];
        h[k]                       = -( point - vertices[k] ).dot( normal[k] );
    }
    std::vector< double > N( n, 0.0 );
    std::vector< Eigen::Vector2d > dN( n, Eigen::Vector2d::Zero() );
    double S = 0.0;
    Eigen::Vector2d dS( 0.0, 0.0 );
    for( size_t i = 0; i < n; ++i )
    {
        const size_t previous = ( i + n - 1 ) % n;
        const Eigen::Vector2d e0 = vertices[i] - vertices[previous];
        const Eigen::Vector2d e1 = vertices[( i + 1 ) % n] - vertices[i];
        const double weight      = 2.0 * ( e0.x() * e1.y() - e0.y() * e1.x() ) / ( length[previous] * length[i] );
        double product           = weight;
        for( size_t m = 0; m < n; ++m )
            if( m != previous && m != i ) product *= h[m];
        N[i] = product;
        for( size_t m = 0; m < n; ++m )
        {
            if( m == previous || m == i ) continue;
            double rest = weight;
            for( size_t l = 0; l < n; ++l )
                if( l != previous && l != i && l != m ) rest *= h[l];
            dN[i] -= rest * normal[m];
        }
        S += N[i];
        dS += dN[i];
    }
    lambda.resize( n );
    grad_lambda.resize( n );
    for( size_t i = 0; i < n; ++i )
    {
        lambda[i]      = N[i] / S;
        grad_lambda[i] = ( dN[i] - lambda[i] * dS ) / S;
    }
}

// Circulation of lambda_i grad lambda_j - lambda_j grad lambda_i along a -> b for all i < j, in
// that order, by 10 point Gauss quadrature.
std::vector< double > wachspress_circulations( const std::vector< Eigen::Vector2d >& vertices,
                                               const Eigen::Vector2d& a,
                                               const Eigen::Vector2d& b )
{
    const size_t n = vertices.size();
    std::vector< double > lambda;
    std::vector< Eigen::Vector2d > grad;
    const Eigen::Vector2d midpoint = 0.5 * ( a + b );
    const Eigen::Vector2d half     = 0.5 * ( b - a );
    std::vector< std::vector< double > > lambda_at( 10 ), tangential_at( 10 );
    for( int q = 0; q < 10; ++q )
    {
        wachspress_coordinates( vertices, midpoint + gauss10[q].x * half, lambda, grad );
        lambda_at[q] = lambda;
        tangential_at[q].resize( n );
        for( size_t k = 0; k < n; ++k ) tangential_at[q][k] = grad[k].dot( half );
    }
    std::vector< double > circulations;
    for( size_t i = 0; i < n; ++i )
        for( size_t j = i + 1; j < n; ++j )
        {
            double circulation = 0.0;
            for( int q = 0; q < 10; ++q )
                circulation += gauss10[q].weight *
                               ( lambda_at[q][i] * tangential_at[q][j] - lambda_at[q][j] * tangential_at[q][i] );
            circulations.push_back( circulation );
        }
    return circulations;
}

// The same, halving a -> b until the two halves agree with the whole to round-off.
std::vector< double > refined_wachspress_circulations( const std::vector< Eigen::Vector2d >& vertices,
                                                       const Eigen::Vector2d& a,
                                                       const Eigen::Vector2d& b,
                                                       const std::vector< double >& whole,
                                                       int levels )
{
    const Eigen::Vector2d middle = 0.5 * ( a + b );
    std::vector< double > first  = wachspress_circulations( vertices, a, middle );
    std::vector< double > second = wachspress_circulations( vertices, middle, b );
    double change                = 0.0;
    for( size_t k = 0; k < whole.size(); ++k )
        change = std::max( change, std::abs( first[k] + second[k] - whole[k] ) );
    if( change > 1.0e-15 && levels > 1 )
    {
        first  = refined_wachspress_circulations( vertices, a, middle, first, levels - 1 );
        second = refined_wachspress_circulations( vertices, middle, b, second, levels - 1 );
    }
    for( size_t k = 0; k < whole.size(); ++k ) first[k] += second[k];
    return first;
}

// Flux through the chart segment a -> b (relative to the chart centroid) of the
// Wachspress reconstruction, as a row over the cell's local OUTWARD edge fluxes. The
// field is the rotation v = (u_y, -u_x) of the 1-form
//   u = sum_{i<j} c_ij (lambda_i grad lambda_j - lambda_j grad lambda_i) + sum_k d g_k,
// so the flux of v through a segment is the circulation of u along it. c_ij is the
// circulation along the chord v_i -> v_j, closed with constant vorticity (exact for
// linear fields). g_k = s^2 (tau_k(r) - r), with s = lambda_k + lambda_{k+1} and
// r = lambda_{k+1} / s, vanishes on every edge but edge k, where it turns the flux along
// the edge from chart length fraction r into great circle angle fraction tau_k(r). The
// correction is exact (curl free u), so it leaves the divergence and every edge DOF
// unchanged.
Eigen::RowVectorXd wachspress_segment_row( const SphericalP0Reconstruction& reconstruction,
                                           const Eigen::Vector2d& a,
                                           const Eigen::Vector2d& b )
{
    const size_t n = reconstruction.chart_vertices.size();
    std::vector< Eigen::Vector2d > vertices( n );
    for( size_t k = 0; k < n; ++k ) vertices[k] = reconstruction.chart_vertices[k] - reconstruction.chart_centroid;
    const double area = signed_area( vertices );

    Eigen::RowVectorXd row = Eigen::RowVectorXd::Zero( static_cast< Eigen::Index >( n ) );
    std::vector< double > circulations = wachspress_circulations( vertices, a, b );
    if( reconstruction.refine_quadrature )
        circulations = refined_wachspress_circulations( vertices, a, b, circulations, 6 );
    size_t pair = 0;
    for( size_t i = 0; i < n; ++i )
        for( size_t j = i + 1; j < n; ++j )
        {
            const double circulation = circulations[pair++];
            std::vector< Eigen::Vector2d > fan( vertices.begin() + i, vertices.begin() + j + 1 );
            const double fan_area = j - i >= 2 ? signed_area( fan ) : 0.0;
            for( size_t k = 0; k < n; ++k )
                row( static_cast< Eigen::Index >( k ) ) +=
                    circulation * ( ( k >= i && k < j ? 1.0 : 0.0 ) - fan_area / area );
        }

    std::vector< double > lambda;
    std::vector< Eigen::Vector2d > grad;
    const Eigen::Vector2d ends[2] = { a, b };
    for( int end = 0; end < 2; ++end )
    {
        wachspress_coordinates( vertices, ends[end], lambda, grad );
        for( size_t k = 0; k < n; ++k )
        {
            const size_t next = ( k + 1 ) % n;
            const double s    = lambda[k] + lambda[next];
            if( s <= 0.0 ) continue;
            const double r = lambda[next] / s;
            // tau_k(r): great circle angle from v_k to the point at chart fraction r along
            // edge k, over the edge's whole angle, from the 3D rays c + x fx + y fy.
            const Eigen::Vector2d& pk = reconstruction.chart_vertices[k];
            const Eigen::Vector2d& pn = reconstruction.chart_vertices[next];
            const CartVect qk = reconstruction.frame_center + pk.x() * reconstruction.frame_x +
                                pk.y() * reconstruction.frame_y;
            const CartVect qn = reconstruction.frame_center + pn.x() * reconstruction.frame_x +
                                pn.y() * reconstruction.frame_y;
            const double K     = ( qk * qn ).length();
            const double alpha = qk % qk;
            const double beta  = qk % ( qn - qk );
            const double tau   = std::atan2( r * K, alpha + r * beta ) / std::atan2( K, alpha + beta );
            row( static_cast< Eigen::Index >( k ) ) += ( end == 1 ? 1.0 : -1.0 ) * s * s * ( tau - r );
        }
    }
    return row;
}

// Flux of the harmonic reconstruction through the chart segment a -> b.
Eigen::RowVectorXd harmonic_segment_row( const SphericalP0Reconstruction& reconstruction,
                                         const Eigen::Vector2d& a,
                                         const Eigen::Vector2d& b )
{
    const Eigen::Vector2d delta = b - a;
    const Eigen::Vector2d normal( delta.y(), -delta.x() );
    const Eigen::Vector2d unit_normal = normal / delta.norm();
    const int modes = static_cast< int >( reconstruction.coefficients.rows() );
    Eigen::RowVectorXd basis( modes );
    basis( 0 ) = 0.5 * integrate_edge( a, b, [&]( const Eigen::Vector2d& point ) {
        return point.dot( normal / delta.norm() );
    } );
    for( int i = 1; i < modes; ++i )
    {
        const int degree = ( i - 1 ) / 2 + 1;
        const bool use_q = ( i - 1 ) % 2 == 1;
        basis( i ) = integrate_edge( a, b, [&]( const Eigen::Vector2d& point ) {
            double p, q;
            Eigen::Vector2d grad_p, grad_q;
            harmonic_basis( degree, point, p, q, grad_p, grad_q );
            return ( use_q ? grad_q : grad_p ).dot( unit_normal );
        } );
    }
    return basis * reconstruction.coefficients;
}

// Unit sphere point of a chart point (not relative to the centroid), and its inverse for a
// point known to lie in the cell's hemisphere, relative to the chart centroid.
CartVect sphere_point( const SphericalP0Reconstruction& reconstruction, const Eigen::Vector2d& xi )
{
    CartVect point = reconstruction.frame_center + xi.x() * reconstruction.frame_x + xi.y() * reconstruction.frame_y;
    point.normalize();
    return point;
}

Eigen::Vector2d centered_chart_point( const SphericalP0Reconstruction& reconstruction, const CartVect& point )
{
    const double scale = 1.0 / ( point % reconstruction.frame_center );
    return Eigen::Vector2d( scale * ( point % reconstruction.frame_x ), scale * ( point % reconstruction.frame_y ) ) -
           reconstruction.chart_centroid;
}

// Half the difference, neighbour minus own, of the two harmonic fluxes through the piece of
// local edge k from its first vertex to the point p(r) = normalize((1 - r) v_k + r v_{k+1}),
// v the unit vertices. p(r) is the same point from both cells. Adding this to the own flux
// gives the average of the two traces. It vanishes at r = 0, and at r = 1 because both
// cells reproduce the flux of the whole edge.
Eigen::RowVectorXd edge_trace_correction( const SphericalP0Reconstruction& reconstruction, size_t k, double r )
{
    Eigen::RowVectorXd row = Eigen::RowVectorXd::Zero( reconstruction.coefficients.cols() );
    if( !reconstruction.neighbors[k] || r <= 0.0 || r >= 1.0 ) return row;
    const SphericalP0Reconstruction& neighbor = *reconstruction.neighbors[k];
    const size_t next                         = ( k + 1 ) % reconstruction.chart_vertices.size();
    const CartVect start                      = sphere_point( reconstruction, reconstruction.chart_vertices[k] );
    CartVect end = ( 1.0 - r ) * start + r * sphere_point( reconstruction, reconstruction.chart_vertices[next] );
    end.normalize();
    const Eigen::Vector2d own_a = centered_chart_point( reconstruction, start );
    const Eigen::Vector2d own_b = centered_chart_point( reconstruction, end );
    const Eigen::Vector2d nb_a  = centered_chart_point( neighbor, start );
    const Eigen::Vector2d nb_b  = centered_chart_point( neighbor, end );
    if( own_a == own_b || nb_a == nb_b ) return row;
    row                               = -0.5 * harmonic_segment_row( reconstruction, own_a, own_b );
    const Eigen::RowVectorXd opposite = harmonic_segment_row( neighbor, nb_a, nb_b );
    for( Eigen::Index j = 0; j < opposite.size(); ++j )
        row( reconstruction.neighbor_columns[k][static_cast< size_t >( j )] ) += 0.5 * opposite( j );
    return row;
}

// Flux through the chart segment a -> b of the conforming harmonic reconstruction: the
// harmonic field plus the rotated gradient of sum_k s_k^2 E_k(r_k), with E_k the trace
// correction above, s_k = mu_k + mu_{k+1}, r_k = mu_{k+1} / s_k, and mu the Wachspress
// coordinates of the cell with the affine chart weights turned into weights of the unit
// vertices (mu_i ~ lambda_i / (v_i . c)). On edge k the sphere point is p(r_k), s_k = 1, and
// every other term vanishes. The added field is divergence free and has no flux through any
// whole edge, so the cell's divergence and edge DOFs do not change.
Eigen::RowVectorXd conforming_harmonic_segment_row( const SphericalP0Reconstruction& reconstruction,
                                                    const Eigen::Vector2d& a,
                                                    const Eigen::Vector2d& b )
{
    const size_t n = reconstruction.chart_vertices.size();
    std::vector< Eigen::Vector2d > vertices( n );
    for( size_t k = 0; k < n; ++k )
        vertices[k] = reconstruction.chart_vertices[k] - reconstruction.chart_centroid;

    Eigen::RowVectorXd row        = harmonic_segment_row( reconstruction, a, b );
    const Eigen::Vector2d ends[2] = { a, b };
    std::vector< double > mu;
    std::vector< Eigen::Vector2d > unused;
    for( int end = 0; end < 2; ++end )
    {
        wachspress_coordinates( vertices, ends[end], mu, unused );
        double sum = 0.0;
        for( size_t k = 0; k < n; ++k )
        {
            mu[k] *= std::sqrt( 1.0 + reconstruction.chart_vertices[k].squaredNorm() );
            sum += mu[k];
        }
        for( size_t k = 0; k < n; ++k )
        {
            const double s = ( mu[k] + mu[( k + 1 ) % n] ) / sum;
            if( s <= 0.0 ) continue;
            row += ( end == 1 ? 1.0 : -1.0 ) * s * s *
                   edge_trace_correction( reconstruction, k, mu[( k + 1 ) % n] / ( sum * s ) );
        }
    }
    return row;
}

Eigen::RowVectorXd edge_functional( const SphericalP0Reconstruction& reconstruction,
                                    const Eigen::Vector2d& a,
                                    const Eigen::Vector2d& b )
{
    if( reconstruction.basis == MIMETIC_WACHSPRESS_BASIS )
    {
        // Row 0 of `coefficients` is orientation / area with a positive chart area, so its
        // sign is the orientation of each local column relative to the outward normal.
        Eigen::RowVectorXd row = wachspress_segment_row( reconstruction, a, b );
        for( Eigen::Index k = 0; k < row.size(); ++k )
            if( reconstruction.coefficients( 0, k ) < 0.0 ) row( k ) = -row( k );
        return row;
    }
    if( reconstruction.basis == MIMETIC_CONFORMING_HARMONIC_BASIS )
        return conforming_harmonic_segment_row( reconstruction, a, b );
    return harmonic_segment_row( reconstruction, a, b );
}

// Wachspress coordinates need a strictly convex cell: every turn must be a left turn, by
// more than round-off relative to the two edge lengths.
ErrorCode check_strictly_convex( EntityHandle cell, const std::vector< Eigen::Vector2d >& chart )
{
    const size_t n = chart.size();
    for( size_t i = 0; i < n; ++i )
    {
        const Eigen::Vector2d e0 = chart[i] - chart[( i + n - 1 ) % n];
        const Eigen::Vector2d e1 = chart[( i + 1 ) % n] - chart[i];
        if( e0.x() * e1.y() - e0.y() * e1.x() <= 1.0e-10 * e0.norm() * e1.norm() )
            MB_CHK_SET_ERR( MB_FAILURE, "The Wachspress and conforming harmonic bases need strictly convex cells; "
                                        "source cell "
                                            << cell << " is not strictly convex at vertex " << i );
    }
    return MB_SUCCESS;
}

// Turn a harmonic reconstruction into the conforming harmonic one. `neighbors[k]` is the
// harmonic reconstruction of the cell across local edge k, or null where there is none.
ErrorCode attach_neighbor_traces( const std::vector< std::shared_ptr< const SphericalP0Reconstruction > >& neighbors,
                                  SphericalP0Reconstruction& reconstruction )
{
    MB_CHK_ERR( check_strictly_convex( reconstruction.cell, reconstruction.chart_vertices ) );
    reconstruction.basis     = MIMETIC_CONFORMING_HARMONIC_BASIS;
    reconstruction.neighbors = neighbors;
    reconstruction.neighbor_columns.assign( neighbors.size(), std::vector< int >() );
    std::map< int, int > local_columns;
    for( size_t k = 0; k < reconstruction.global_columns.size(); ++k )
        local_columns[reconstruction.global_columns[k]] = static_cast< int >( k );
    for( size_t k = 0; k < neighbors.size(); ++k )
    {
        if( !neighbors[k] ) continue;
        for( size_t j = 0; j < neighbors[k]->global_columns.size(); ++j )
        {
            const int column                                                 = neighbors[k]->global_columns[j];
            const std::pair< std::map< int, int >::iterator, bool > inserted = local_columns.insert(
                std::make_pair( column, static_cast< int >( reconstruction.global_columns.size() ) ) );
            if( inserted.second )
            {
                reconstruction.global_columns.push_back( column );
                reconstruction.source_edge_gids.push_back( neighbors[k]->source_edge_gids[j] );
            }
            reconstruction.neighbor_columns[k].push_back( inserted.first->second );
        }
    }
    const Eigen::Index own = reconstruction.coefficients.cols();
    const Eigen::Index all = static_cast< Eigen::Index >( reconstruction.global_columns.size() );
    reconstruction.coefficients.conservativeResize( Eigen::NoChange, all );
    reconstruction.coefficients.rightCols( all - own ).setZero();
    return MB_SUCCESS;
}

bool point_in_cell( const Eigen::Vector2d& point, const std::vector< Eigen::Vector2d >& polygon, double tolerance )
{
    for( size_t i = 0; i < polygon.size(); ++i )
    {
        const Eigen::Vector2d edge = polygon[( i + 1 ) % polygon.size()] - polygon[i];
        if( Eigen::Vector2d( -edge.y(), edge.x() ).dot( point - polygon[i] ) < -tolerance ) return false;
    }
    return true;
}

}  // namespace

ErrorCode build_spherical_p0_reconstruction( Interface* mb,
                                             EntityHandle source_cell,
                                             const EdgeDofTopology& source_topology,
                                             SphericalP0Reconstruction& reconstruction,
                                             MimeticEdgeBasis basis )
{
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot build spherical reconstruction with a null MOAB interface" );
    if( basis != MIMETIC_HARMONIC_BASIS && basis != MIMETIC_WACHSPRESS_BASIS &&
        basis != MIMETIC_CONFORMING_HARMONIC_BASIS )
        MB_CHK_SET_ERR( MB_FAILURE, "Unknown mimetic reconstruction basis " << static_cast< int >( basis ) );
    if( basis == MIMETIC_CONFORMING_HARMONIC_BASIS )
    {
        MB_CHK_ERR( build_spherical_p0_reconstruction( mb, source_cell, source_topology, reconstruction,
                                                       MIMETIC_HARMONIC_BASIS ) );
        std::vector< std::shared_ptr< const SphericalP0Reconstruction > > neighbors(
            reconstruction.source_edge_gids.size() );
        const std::vector< CellEdgeIncidence >& incidence = source_topology.incidences();
        for( std::vector< CellEdgeIncidence >::const_iterator it = incidence.begin(); it != incidence.end(); ++it )
        {
            if( it->cell == source_cell ) continue;
            for( size_t k = 0; k < neighbors.size(); ++k )
            {
                if( reconstruction.source_edge_gids[k] != it->edge_global_id ) continue;
                std::shared_ptr< SphericalP0Reconstruction > neighbor = std::make_shared< SphericalP0Reconstruction >();
                MB_CHK_ERR( build_spherical_p0_reconstruction( mb, it->cell, source_topology, *neighbor,
                                                               MIMETIC_HARMONIC_BASIS ) );
                neighbors[k] = neighbor;
            }
        }
        return attach_neighbor_traces( neighbors, reconstruction );
    }
    std::vector< LocalEdge > edges;
    MB_CHK_SET_ERR( cell_geometry( mb, source_cell, reconstruction.frame_center, reconstruction.frame_x,
                                   reconstruction.frame_y, reconstruction.chart_vertices,
                                   reconstruction.chart_centroid, edges ),
                    "Failed to build gnomonic geometry for source cell " << source_cell );
    const int edge_count     = static_cast< int >( edges.size() );
    const int harmonic_count = basis == MIMETIC_HARMONIC_BASIS ? 2 * ( edge_count / 2 ) : 0;
    const int system_size    = harmonic_count + edge_count - 1;
    const double area        = signed_area( reconstruction.chart_vertices );

    Eigen::MatrixXd harmonic = Eigen::MatrixXd::Zero( harmonic_count, edge_count );
    if( basis == MIMETIC_WACHSPRESS_BASIS )
        MB_CHK_ERR( check_strictly_convex( source_cell, reconstruction.chart_vertices ) );

    Eigen::MatrixXd gram = Eigen::MatrixXd::Zero( harmonic_count, harmonic_count );
    Eigen::MatrixXd moment = Eigen::MatrixXd::Zero( harmonic_count, edge_count );
    const Eigen::Vector2d origin( 0.0, 0.0 );
    for( int i = 0; i < harmonic_count; ++i )
    {
        const int degree_i = i / 2 + 1;
        const bool use_q_i = i % 2 == 1;
        for( int j = 0; j < harmonic_count; ++j )
        {
            const int degree_j = j / 2 + 1;
            const bool use_q_j = j % 2 == 1;
            for( int edge = 0; edge < edge_count; ++edge )
                gram( i, j ) += integrate_triangle_duffy( origin, edges[edge].a, edges[edge].b,
                    [&]( const Eigen::Vector2d& point ) {
                        double pi, qi, pj, qj;
                        Eigen::Vector2d gpi, gqi, gpj, gqj;
                        harmonic_basis( degree_i, point, pi, qi, gpi, gqi );
                        harmonic_basis( degree_j, point, pj, qj, gpj, gqj );
                        const Eigen::Vector2d gi = use_q_i ? gqi : gpi;
                        const Eigen::Vector2d gj = use_q_j ? gqj : gpj;
                        return gi.dot( hodge_metric( point + reconstruction.chart_centroid ) * gj );
                    } );
        }
        double cell_basis = 0.0, divergence_moment = 0.0;
        for( int edge = 0; edge < edge_count; ++edge )
        {
            cell_basis += integrate_triangle_duffy( origin, edges[edge].a, edges[edge].b,
                [&]( const Eigen::Vector2d& point ) {
                    double p, q; Eigen::Vector2d gp, gq;
                    harmonic_basis( degree_i, point, p, q, gp, gq );
                    return use_q_i ? q : p;
                } );
            divergence_moment += integrate_triangle_duffy( origin, edges[edge].a, edges[edge].b,
                [&]( const Eigen::Vector2d& point ) {
                    double p, q; Eigen::Vector2d gp, gq;
                    harmonic_basis( degree_i, point, p, q, gp, gq );
                    return point.dot( use_q_i ? gq : gp );
                } );
        }
        const double average = cell_basis / area;
        if( i >= 4 ) gram( i, i ) += 10.0 * std::max( gram( i, i ), numerical_tolerance * area );
        for( int edge = 0; edge < edge_count; ++edge )
        {
            const double edge_average = integrate_edge( edges[edge].a, edges[edge].b,
                [&]( const Eigen::Vector2d& point ) {
                    double p, q; Eigen::Vector2d gp, gq;
                    harmonic_basis( degree_i, point, p, q, gp, gq );
                    return use_q_i ? q : p;
                } ) / edges[edge].length;
            moment( i, edge ) = edge_average - average - 0.5 * divergence_moment / area;
        }
    }

    Eigen::MatrixXd constraints = Eigen::MatrixXd::Zero( edge_count - 1, harmonic_count );
    Eigen::MatrixXd flux_rhs    = Eigen::MatrixXd::Zero( edge_count - 1, edge_count );
    for( int edge = 0; edge < edge_count - 1; ++edge )
    {
        for( int i = 0; i < harmonic_count; ++i )
        {
            const int degree = i / 2 + 1;
            const bool use_q = i % 2 == 1;
            constraints( edge, i ) = integrate_edge( edges[edge].a, edges[edge].b,
                [&]( const Eigen::Vector2d& point ) {
                    double p, q; Eigen::Vector2d gp, gq;
                    harmonic_basis( degree, point, p, q, gp, gq );
                    return ( use_q ? gq : gp ).dot( edges[edge].normal );
                } );
        }
        const double radial = integrate_edge( edges[edge].a, edges[edge].b,
            [&]( const Eigen::Vector2d& point ) { return point.dot( edges[edge].normal ); } );
        for( int column = 0; column < edge_count; ++column )
            flux_rhs( edge, column ) = ( edge == column ? 1.0 : 0.0 ) - radial / ( 2.0 * area );
    }

    Eigen::MatrixXd system = Eigen::MatrixXd::Zero( system_size, system_size );
    system.block( 0, 0, harmonic_count, harmonic_count ) = gram;
    system.block( harmonic_count, 0, edge_count - 1, harmonic_count ) = constraints;
    system.block( 0, harmonic_count, harmonic_count, edge_count - 1 ) = constraints.transpose();
    // The Wachspress basis has no harmonic modes: the loops above are empty for it, and
    // there is no system to solve.
    if( harmonic_count > 0 )
    {
        Eigen::FullPivLU< Eigen::MatrixXd > lu( system );
        if( !lu.isInvertible() )
            MB_CHK_SET_ERR( MB_FAILURE, "Ill-conditioned spherical P0 reconstruction for cell " << source_cell );
        Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero( system_size, edge_count );
        rhs.block( 0, 0, harmonic_count, edge_count ) = moment;
        rhs.block( harmonic_count, 0, edge_count - 1, edge_count ) = flux_rhs;
        harmonic = lu.solve( rhs ).block( 0, 0, harmonic_count, edge_count );
    }

    // Local storage: one column per edge of this cell, in local-edge order, plus the global
    // column index of each (EdgeDofTopology::edges() is ordered by global ID, so the lookup
    // is a binary search rather than a linear scan over every source edge).
    reconstruction.cell                = source_cell;
    reconstruction.basis               = basis;
    reconstruction.neighbors.clear();
    reconstruction.neighbor_columns.clear();
    reconstruction.global_column_count = static_cast< int >( source_topology.edges().size() );
    reconstruction.coefficients        = Eigen::MatrixXd::Zero( 1 + harmonic_count, edge_count );
    reconstruction.source_edge_gids.assign( static_cast< size_t >( edge_count ), 0 );
    reconstruction.global_columns.assign( static_cast< size_t >( edge_count ), -1 );
    const std::vector< EdgeDof >& global_edges        = source_topology.edges();
    const std::vector< CellEdgeIncidence >& incidence = source_topology.incidences();
    int found = 0;
    for( std::vector< CellEdgeIncidence >::const_iterator it = incidence.begin(); it != incidence.end(); ++it )
    {
        if( it->cell != source_cell ) continue;
        if( it->local_edge < 0 || it->local_edge >= edge_count )
            MB_CHK_SET_ERR( MB_FAILURE, "Incomplete source-edge incidence for cell " << source_cell );
        std::vector< EdgeDof >::const_iterator pos =
            std::lower_bound( global_edges.begin(), global_edges.end(), it->edge_global_id,
                              []( const EdgeDof& edge, int gid ) { return edge.global_id < gid; } );
        if( pos == global_edges.end() || pos->global_id != it->edge_global_id )
            MB_CHK_SET_ERR( MB_FAILURE, "Incomplete source-edge incidence for cell " << source_cell );
        const size_t column = static_cast< size_t >( it->local_edge );
        if( reconstruction.global_columns[column] >= 0 )
            MB_CHK_SET_ERR( MB_FAILURE, "Duplicate local edge in source-edge incidence for cell " << source_cell );
        reconstruction.global_columns[column]   = static_cast< int >( pos - global_edges.begin() );
        reconstruction.source_edge_gids[column] = it->edge_global_id;
        reconstruction.coefficients( 0, static_cast< Eigen::Index >( column ) ) = it->orientation / area;
        reconstruction.coefficients.block( 1, static_cast< Eigen::Index >( column ), harmonic_count, 1 ) =
            it->orientation * harmonic.col( it->local_edge );
        ++found;
    }
    if( found != edge_count ) MB_CHK_SET_ERR( MB_FAILURE, "Incomplete source-edge incidence for cell " << source_cell );
    return MB_SUCCESS;
}

double spherical_p0_coefficient( const SphericalP0Reconstruction& reconstruction, int row, int global_column )
{
    for( size_t k = 0; k < reconstruction.global_columns.size(); ++k )
        if( reconstruction.global_columns[k] == global_column )
            return reconstruction.coefficients( row, static_cast< Eigen::Index >( k ) );
    return 0.0;
}

ErrorCode reintegrate_spherical_p0_local_fluxes( const SphericalP0Reconstruction& reconstruction,
                                                 const std::vector< double >& local_column_fluxes,
                                                 std::vector< double >& directed_cell_fluxes )
{
    // Layout is fixed by the function name, never inferred from the size: this entry point
    // takes the cell's own columns in source_edge_gids order.
    const size_t local_count = static_cast< size_t >( reconstruction.coefficients.cols() );
    if( local_column_fluxes.size() != local_count )
        MB_CHK_SET_ERR( MB_FAILURE, "Local flux vector size " << local_column_fluxes.size()
                                                               << " does not match the cell's column count "
                                                               << local_count );
    Eigen::VectorXd local_fluxes( static_cast< Eigen::Index >( local_count ) );
    for( size_t k = 0; k < local_count; ++k )
        local_fluxes( static_cast< Eigen::Index >( k ) ) = local_column_fluxes[k];
    directed_cell_fluxes.resize( reconstruction.chart_vertices.size() );
    for( size_t edge = 0; edge < reconstruction.chart_vertices.size(); ++edge )
    {
        const size_t next = ( edge + 1 ) % reconstruction.chart_vertices.size();
        const Eigen::Vector2d a = reconstruction.chart_vertices[edge] - reconstruction.chart_centroid;
        const Eigen::Vector2d b = reconstruction.chart_vertices[next] - reconstruction.chart_centroid;
        const Eigen::RowVectorXd functional = edge_functional( reconstruction, a, b );
        directed_cell_fluxes[edge]          = functional.dot( local_fluxes );
    }
    return MB_SUCCESS;
}

ErrorCode reintegrate_spherical_p0_fluxes( const SphericalP0Reconstruction& reconstruction,
                                           const std::vector< double >& unique_source_fluxes,
                                           std::vector< double >& directed_cell_fluxes )
{
    // Global layout, fixed by the function name: gather this cell's columns and delegate.
    if( unique_source_fluxes.size() != static_cast< size_t >( reconstruction.global_column_count ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Source flux vector size " << unique_source_fluxes.size()
                                                                 << " does not match the global unique-edge count "
                                                                 << reconstruction.global_column_count );
    std::vector< double > local_column_fluxes( reconstruction.global_columns.size() );
    for( size_t k = 0; k < local_column_fluxes.size(); ++k )
        local_column_fluxes[k] = unique_source_fluxes[static_cast< size_t >( reconstruction.global_columns[k] )];
    return reintegrate_spherical_p0_local_fluxes( reconstruction, local_column_fluxes, directed_cell_fluxes );
}

namespace
{
// Segment functional over this cell's LOCAL columns (see spherical_p0_segment_functional
// for the global-column version).
ErrorCode segment_functional_local( const SphericalP0Reconstruction& reconstruction,
                                    const CartVect& segment_start,
                                    const CartVect& segment_end,
                                    Eigen::RowVectorXd& functional )
{
    Eigen::Vector2d a, b;
    MB_CHK_SET_ERR( project_point( segment_start, reconstruction.frame_center, reconstruction.frame_x,
                                   reconstruction.frame_y, a ), "Failed to project spherical segment start" );
    MB_CHK_SET_ERR( project_point( segment_end, reconstruction.frame_center, reconstruction.frame_x,
                                   reconstruction.frame_y, b ), "Failed to project spherical segment end" );
    a -= reconstruction.chart_centroid;
    b -= reconstruction.chart_centroid;
    if( ( b - a ).norm() <= numerical_tolerance ) MB_CHK_SET_ERR( MB_FAILURE, "Degenerate spherical target segment" );
    functional = edge_functional( reconstruction, a, b );
    return MB_SUCCESS;
}

// The same for a segment given by its two vertices.
ErrorCode segment_functional_local( Interface* mb,
                                    const SphericalP0Reconstruction& reconstruction,
                                    EntityHandle segment_start,
                                    EntityHandle segment_end,
                                    Eigen::RowVectorXd& functional )
{
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot build segment functional with a null MOAB interface" );
    const EntityHandle vertices[2] = { segment_start, segment_end };
    double coordinates[6];
    MB_CHK_SET_ERR( mb->get_coords( vertices, 2, coordinates ), "Failed to get spherical segment coordinates" );
    return segment_functional_local( reconstruction, CartVect( coordinates ), CartVect( coordinates + 3 ), functional );
}
}  // namespace

ErrorCode spherical_p0_segment_functional( Interface* mb,
                                           const SphericalP0Reconstruction& reconstruction,
                                           EntityHandle segment_start,
                                           EntityHandle segment_end,
                                           Eigen::RowVectorXd& functional )
{
    Eigen::RowVectorXd local;
    MB_CHK_ERR( segment_functional_local( mb, reconstruction, segment_start, segment_end, local ) );
    functional = Eigen::RowVectorXd::Zero( reconstruction.global_column_count );
    for( Eigen::Index k = 0; k < local.size(); ++k )
        functional( reconstruction.global_columns[static_cast< size_t >( k )] ) = local( k );
    return MB_SUCCESS;
}

ErrorCode overlap_area_in_source_chart( const SphericalP0Reconstruction& source_reconstruction,
                                        const std::vector< CartVect >& polygon_vertices,
                                        double& area )
{
    if( polygon_vertices.size() < 3 )
        MB_CHK_SET_ERR( MB_FAILURE, "Overlap polygon must have at least three vertices" );

    std::vector< Eigen::Vector2d > chart( polygon_vertices.size() );
    for( size_t i = 0; i < polygon_vertices.size(); ++i )
        MB_CHK_SET_ERR( project_point( polygon_vertices[i], source_reconstruction.frame_center,
                                       source_reconstruction.frame_x, source_reconstruction.frame_y, chart[i] ),
                        "Failed to project overlap polygon vertex " << i << " into the source cell's gnomonic chart" );

    double signed_area = 0.0;
    for( size_t i = 0; i < chart.size(); ++i )
    {
        const Eigen::Vector2d& p = chart[i];
        const Eigen::Vector2d& q = chart[( i + 1 ) % chart.size()];
        signed_area += p.x() * q.y() - q.x() * p.y();
    }
    area = 0.5 * std::abs( signed_area );
    return MB_SUCCESS;
}

namespace
{
// Two arcs run along each other if their ends are this close to each other's great circle.
const double along_tolerance = 1.0e-10;

// One stretch of a target edge in an id ordered raw map, from its low vertex side to its high one.
struct OrderedPiece
{
    CartVect start, end;
    int source_cell_gid;
    double position;  // angle from the target edge's low vertex to `start`
};

// The edges on the boundary of the source mesh, in a uniform grid of boxes for searching.
class SourceBoundary
{
  public:
    // `longest` is the angle of the longest edge that will be asked about.
    explicit SourceBoundary( double longest ) : size_( longest ) {}

    void add( int cell_gid, const CartVect& low, const CartVect& high )
    {
        Arc arc;
        arc.cell_gid = cell_gid;
        arc.point[0] = low;
        arc.point[1] = high;
        for( int k = 0; k < 2; ++k )
        {
            arc.unit[k] = arc.point[k];
            arc.unit[k].normalize();
        }
        arcs_.push_back( arc );
        size_ = std::max( size_, angle_robust( arc.unit[0], arc.unit[1] ) );
    }
    void build_grid()
    {
        for( size_t i = 0; i < arcs_.size(); ++i )
        {
            const std::vector< long long > boxes = boxes_of( arcs_[i].unit[0], arcs_[i].unit[1] );
            for( size_t k = 0; k < boxes.size(); ++k ) grid_[boxes[k]].push_back( i );
        }
    }
    // Add the stretches of the target edge low to high that run along a boundary edge. Every end
    // is a vertex of one of the two edges, so any rank that holds both finds the same bits.
    void append_pieces( const CartVect& low, const CartVect& high, std::vector< OrderedPiece >& pieces ) const
    {
        if( arcs_.empty() ) return;
        CartVect a = low, b = high;
        a.normalize();
        b.normalize();
        CartVect normal = a * b;
        normal.normalize();
        const CartVect ahead = normal * a;
        const double length  = angle_robust( a, b );
        std::set< size_t > near;
        const std::vector< long long > boxes = boxes_of( a, b );
        for( size_t k = 0; k < boxes.size(); ++k )
        {
            const std::map< long long, std::vector< size_t > >::const_iterator found = grid_.find( boxes[k] );
            if( found != grid_.end() ) near.insert( found->second.begin(), found->second.end() );
        }
        for( std::set< size_t >::const_iterator it = near.begin(); it != near.end(); ++it )
        {
            const Arc& arc = arcs_[*it];
            double t[2];
            for( int k = 0; k < 2; ++k ) t[k] = std::atan2( arc.unit[k] % ahead, arc.unit[k] % a );
            const int first = t[0] < t[1] ? 0 : 1, last = 1 - first;
            // The boundary edge's end where it is inside the target edge, else the target edge's own.
            const bool start_inside = t[first] > along_tolerance, end_inside = t[last] < length - along_tolerance;
            CartVect arc_normal = arc.unit[0] * arc.unit[1];
            arc_normal.normalize();
            if( std::abs( start_inside ? normal % arc.unit[first] : arc_normal % a ) > along_tolerance ||
                std::abs( end_inside ? normal % arc.unit[last] : arc_normal % b ) > along_tolerance )
                continue;
            const double from = start_inside ? t[first] : 0.0, to = end_inside ? t[last] : length;
            if( to - from <= along_tolerance ) continue;
            OrderedPiece piece;
            piece.start           = start_inside ? arc.point[first] : low;
            piece.end             = end_inside ? arc.point[last] : high;
            piece.source_cell_gid = arc.cell_gid;
            piece.position        = from;
            pieces.push_back( piece );
        }
    }

  private:
    struct Arc
    {
        int cell_gid;
        CartVect point[2], unit[2];
    };
    // Every grid box that the arc from a to b can touch.
    std::vector< long long > boxes_of( const CartVect& a, const CartVect& b ) const
    {
        // An arc leaves the box around its ends by at most 1 - cos( angle / 2 ).
        const double margin = 1.0 - std::cos( 0.5 * angle_robust( a, b ) ) + 1.0e-9;
        long long low[3], high[3];
        for( int d = 0; d < 3; ++d )
        {
            low[d]  = static_cast< long long >( std::floor( ( std::min( a[d], b[d] ) - margin + 2.0 ) / size_ ) );
            high[d] = static_cast< long long >( std::floor( ( std::max( a[d], b[d] ) + margin + 2.0 ) / size_ ) );
        }
        std::vector< long long > boxes;
        for( long long i = low[0]; i <= high[0]; ++i )
            for( long long j = low[1]; j <= high[1]; ++j )
                for( long long k = low[2]; k <= high[2]; ++k )
                    boxes.push_back( ( ( i << 21 ) + j ) * ( 1LL << 21 ) + k );
        return boxes;
    }
    std::vector< Arc > arcs_;
    std::map< long long, std::vector< size_t > > grid_;
    double size_;
};

// Global ID of the source cell that supplies a segment's flux in an id ordered raw map (rule 2
// of assemble_raw_unique_edge_map), 0 if there is none. The tests use only vertex coordinates,
// always in the same order, so every rank that holds the cells makes the same choice.
// `on_boundary` tells that the segment runs along the source mesh boundary (rule 3).
ErrorCode id_ordered_segment_owner( Interface* mb,
                                    const EdgeIntersectionSegment& segment,
                                    const std::map< int, SphericalP0Reconstruction >& reconstructions,
                                    const std::map< int, const EdgeDof* >& source_edges,
                                    const std::map< int, std::vector< int > >& cells_by_edge,
                                    const std::set< int >& boundary_edges,
                                    int& owner,
                                    bool& on_boundary )
{
    owner       = 0;
    on_boundary = false;
    CartVect ends[2];
    const EntityHandle endpoints[2] = { segment.start_vertex, segment.end_vertex };
    MB_CHK_SET_ERR( mb->get_coords( endpoints, 2, ends[0].array() ), "Failed to get target segment coordinates" );
    ends[0].normalize();
    ends[1].normalize();
    CartVect middle = ends[0] + ends[1];
    middle.normalize();

    std::set< int > parents, edges;
    for( size_t i = 0; i < segment.source_parent_gids.size(); ++i )
    {
        const std::map< int, SphericalP0Reconstruction >::const_iterator cell =
            reconstructions.find( segment.source_parent_gids[i] );
        if( cell == reconstructions.end() ) continue;
        parents.insert( cell->first );
        // The cell's own edges come first, before any of its neighbours'.
        const std::vector< int >& gids = cell->second.source_edge_gids;
        edges.insert( gids.begin(), gids.begin() + cell->second.chart_vertices.size() );
    }
    for( std::set< int >::const_iterator it = edges.begin(); it != edges.end(); ++it )
    {
        const EdgeDof& edge             = *source_edges.at( *it );
        const EntityHandle edge_ends[2] = { edge.low_vertex, edge.high_vertex };
        CartVect corner[2];
        MB_CHK_SET_ERR( mb->get_coords( edge_ends, 2, corner[0].array() ), "Failed to get source edge coordinates" );
        corner[0].normalize();
        corner[1].normalize();
        CartVect normal = corner[0] * corner[1];
        normal.normalize();
        CartVect center = corner[0] + corner[1];
        center.normalize();
        if( std::abs( normal % ends[0] ) > along_tolerance || std::abs( normal % ends[1] ) > along_tolerance ||
            middle % center < corner[0] % center - 1.0e-12 )
            continue;  // not along this edge
        const std::vector< int >& cells = cells_by_edge.at( *it );
        on_boundary                     = boundary_edges.count( *it ) > 0;
        if( cells.size() < 2 && !on_boundary )
            MB_CHK_SET_ERR( MB_FAILURE, "An id ordered map needs both cells of source edge global ID "
                                            << *it << ", but one is not in this rank's covering mesh. Build the "
                                            << "covering mesh with nb_ghost_layers >= 1" );
        owner = *std::min_element( cells.begin(), cells.end() );
        return MB_SUCCESS;
    }
    for( std::set< int >::const_iterator it = parents.begin(); it != parents.end(); ++it )
    {
        const SphericalP0Reconstruction& cell = reconstructions.at( *it );
        Eigen::Vector2d point;
        MB_CHK_SET_ERR( project_point( middle, cell.frame_center, cell.frame_x, cell.frame_y, point ),
                        "Failed to project target segment" );
        if( !point_in_cell( point, cell.chart_vertices, 1.0e-9 ) ) continue;
        owner = *it;
        return MB_SUCCESS;
    }
    return MB_SUCCESS;
}
}  // namespace

ErrorCode assemble_raw_unique_edge_map( Interface* mb,
                                        const EdgeDofTopology& source_topology,
                                        const EdgeDofTopology& target_topology,
                                        const std::vector< EdgeIntersectionRecord >& decompositions,
                                        RawUniqueEdgeMap& map,
                                        double tolerance,
                                        MimeticEdgeBasis basis,
                                        bool source_rim_is_boundary,
                                        bool id_ordered,
                                        const std::set< int >* source_boundary_edges )
{
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot assemble raw edge map with a null MOAB interface" );
    std::map< int, EntityHandle > source_cells;
    Tag gid = mb->globalId_tag();
    const std::vector< CellEdgeIncidence >& source_incidence = source_topology.incidences();
    for( std::vector< CellEdgeIncidence >::const_iterator it = source_incidence.begin(); it != source_incidence.end(); ++it )
    {
        int cell_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( gid, &( it->cell ), 1, &cell_gid ), "Failed to read source cell global ID" );
        if( cell_gid <= 0 ) MB_CHK_SET_ERR( MB_FAILURE, "Source cell has a nonpositive global ID" );
        source_cells[cell_gid] = it->cell;
    }
    // The conforming harmonic basis is linked below, once every cell has its harmonic
    // reconstruction, so that each one is built only once.
    const bool link_neighbors = basis == MIMETIC_CONFORMING_HARMONIC_BASIS;
    std::map< int, SphericalP0Reconstruction > reconstructions;
    for( std::map< int, EntityHandle >::const_iterator it = source_cells.begin(); it != source_cells.end(); ++it )
    {
        MB_CHK_SET_ERR( build_spherical_p0_reconstruction( mb, it->second, source_topology, reconstructions[it->first],
                                                           link_neighbors ? MIMETIC_HARMONIC_BASIS : basis ),
                        "Failed to reconstruct source cell global ID " << it->first );
        // Nothing corrects the entries of an id ordered map afterwards.
        reconstructions[it->first].refine_quadrature = id_ordered;
    }
    if( link_neighbors )
    {
        std::map< EntityHandle, std::shared_ptr< const SphericalP0Reconstruction > > harmonic;
        for( std::map< int, SphericalP0Reconstruction >::const_iterator it = reconstructions.begin();
             it != reconstructions.end(); ++it )
            harmonic[it->second.cell] = std::make_shared< const SphericalP0Reconstruction >( it->second );
        std::map< int, std::vector< EntityHandle > > cells_by_edge;
        for( size_t i = 0; i < source_incidence.size(); ++i )
            cells_by_edge[source_incidence[i].edge_global_id].push_back( source_incidence[i].cell );
        for( std::map< int, SphericalP0Reconstruction >::iterator it = reconstructions.begin();
             it != reconstructions.end(); ++it )
        {
            std::vector< std::shared_ptr< const SphericalP0Reconstruction > > neighbors;
            for( size_t k = 0; k < it->second.source_edge_gids.size(); ++k )
            {
                neighbors.push_back( std::shared_ptr< const SphericalP0Reconstruction >() );
                const std::vector< EntityHandle >& cells = cells_by_edge[it->second.source_edge_gids[k]];
                for( size_t c = 0; c < cells.size(); ++c )
                    if( cells[c] != it->second.cell ) neighbors.back() = harmonic[cells[c]];
            }
            MB_CHK_SET_ERR( attach_neighbor_traces( neighbors, it->second ),
                            "Failed to link the neighbours of source cell global ID " << it->first );
        }
    }

    std::map< EntityHandle, size_t > target_rows;
    std::map< EntityHandle, int > target_orientations;
    map.target_edge_gids.clear();
    map.source_edge_gids.clear();
    for( size_t i = 0; i < target_topology.edges().size(); ++i )
    {
        target_rows[target_topology.edges()[i].edge] = i;
        const EntityHandle* connectivity = NULL;
        int count                        = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( target_topology.edges()[i].edge, connectivity, count ),
                        "Failed to get target-edge connectivity" );
        if( count != 2 ) MB_CHK_SET_ERR( MB_FAILURE, "Target edge does not have two endpoints" );
        target_orientations[target_topology.edges()[i].edge] =
            connectivity[0] == target_topology.edges()[i].low_vertex ? 1 : -1;
        map.target_edge_gids.push_back( target_topology.edges()[i].global_id );
    }
    for( size_t i = 0; i < source_topology.edges().size(); ++i )
        map.source_edge_gids.push_back( source_topology.edges()[i].global_id );
    std::map< int, const EdgeDof* > source_edges;         // these two only for an id ordered map
    std::map< int, std::vector< int > > cell_gids_by_edge;
    if( id_ordered )
    {
        for( size_t i = 0; i < source_topology.edges().size(); ++i )
            source_edges[source_topology.edges()[i].global_id] = &source_topology.edges()[i];
        for( std::map< int, SphericalP0Reconstruction >::const_iterator it = reconstructions.begin();
             it != reconstructions.end(); ++it )
            for( size_t k = 0; k < it->second.chart_vertices.size(); ++k )
                cell_gids_by_edge[it->second.source_edge_gids[k]].push_back( it->first );
    }

    // Source edges on the boundary of the whole source mesh.
    std::set< int > boundary_edges;
    if( source_boundary_edges ) boundary_edges = *source_boundary_edges;
    if( source_rim_is_boundary )
    {
        std::map< int, int > cell_count;
        for( size_t i = 0; i < source_incidence.size(); ++i ) ++cell_count[source_incidence[i].edge_global_id];
        for( std::map< int, int >::const_iterator it = cell_count.begin(); it != cell_count.end(); ++it )
            if( it->second == 1 ) boundary_edges.insert( it->first );
    }
    double longest_target_edge = 1.0e-6;  // keeps the search grid's integer coordinates small
    for( size_t i = 0; id_ordered && i < target_topology.edges().size(); ++i )
    {
        const EntityHandle ends[2] = { target_topology.edges()[i].low_vertex, target_topology.edges()[i].high_vertex };
        double xyz[6];
        MB_CHK_SET_ERR( mb->get_coords( ends, 2, xyz ), "Failed to get target edge coordinates" );
        longest_target_edge = std::max( longest_target_edge, angle_robust( CartVect( xyz ), CartVect( xyz + 3 ) ) );
    }
    SourceBoundary source_boundary( longest_target_edge );
    for( std::map< int, std::vector< int > >::const_iterator it = cell_gids_by_edge.begin();
         it != cell_gids_by_edge.end(); ++it )
    {
        if( !boundary_edges.count( it->first ) ) continue;
        if( it->second.size() != 1 )
            MB_CHK_SET_ERR( MB_FAILURE, "Source boundary edge global ID " << it->first << " has more than one cell" );
        const EntityHandle ends[2] = { source_edges[it->first]->low_vertex, source_edges[it->first]->high_vertex };
        double xyz[6];
        MB_CHK_SET_ERR( mb->get_coords( ends, 2, xyz ), "Failed to get source edge coordinates" );
        source_boundary.add( it->second[0], CartVect( xyz ), CartVect( xyz + 3 ) );
    }
    source_boundary.build_grid();

    // The conforming harmonic basis uses the traces of all edge neighbours of a cell.
    const auto check_neighbors = [&boundary_edges]( int cell_gid, const SphericalP0Reconstruction& cell ) {
        for( size_t k = 0; k < cell.neighbors.size(); ++k )
            if( !cell.neighbors[k] && !boundary_edges.count( cell.source_edge_gids[k] ) )
                MB_CHK_SET_ERR( MB_FAILURE, "The conforming harmonic basis needs the neighbour of source cell "
                                                << "global ID " << cell_gid << " across edge global ID " << cell.source_edge_gids[k]
                                                << ", which is not in this rank's covering mesh. Build the covering "
                                                   "mesh with nb_ghost_layers >= 1" );
        return MB_SUCCESS;
    };
    std::map< std::pair< int, int >, double > entries;
    std::set< EntityHandle > covered;
    map.target_edge_fractions.assign( target_topology.edges().size(), 0.0 );
    for( size_t record_index = 0; record_index < decompositions.size(); ++record_index )
    {
        const EdgeIntersectionRecord& record = decompositions[record_index];
        const std::map< EntityHandle, size_t >::const_iterator row_it = target_rows.find( record.target_edge );
        if( row_it == target_rows.end() ) MB_CHK_SET_ERR( MB_FAILURE, "Decomposition references an unknown target edge" );
        if( !covered.insert( record.target_edge ).second )
            MB_CHK_SET_ERR( MB_FAILURE, "Target edge " << record.target_edge << " has more than one decomposition" );
        // An edge of a fully covered cell must itself be fully covered; keep that check strict,
        // since a shortfall there is a geometry defect, not partial coverage.
        if( record.bounds_covered_cell && std::abs( record.recovered_fraction - 1.0 ) > tolerance )
            MB_CHK_SET_ERR( MB_FAILURE, "Incomplete target-edge recovery fraction for edge " << record.target_edge );
        if( record.recovered_fraction < -tolerance || record.recovered_fraction > 1.0 + tolerance )
            MB_CHK_SET_ERR( MB_FAILURE, "Target-edge recovery fraction " << record.recovered_fraction
                                                                         << " is outside [0, 1] for edge "
                                                                         << record.target_edge );
        double recovered_length = 0.0;
        if( id_ordered )
        {
            const EdgeDof& edge             = target_topology.edges()[row_it->second];
            const EntityHandle edge_ends[2] = { edge.low_vertex, edge.high_vertex };
            double ends[6];
            MB_CHK_SET_ERR( mb->get_coords( edge_ends, 2, ends ), "Failed to get target edge coordinates" );
            const CartVect low( ends ), high( ends + 3 );
            std::vector< OrderedPiece > pieces;
            for( size_t k = 0; k < record.segments.size(); ++k )
            {
                OrderedPiece piece;
                bool on_boundary = false;
                MB_CHK_SET_ERR( id_ordered_segment_owner( mb, record.segments[k], reconstructions, source_edges,
                                                          cell_gids_by_edge, boundary_edges, piece.source_cell_gid,
                                                          on_boundary ),
                                "Failed to choose the source cell of a segment of target edge " << edge.global_id );
                if( on_boundary ) continue;  // found from the boundary edge below, on every rank alike
                if( !piece.source_cell_gid )
                    MB_CHK_SET_ERR( MB_FAILURE, "No source parent holds a segment of target edge " << edge.global_id );
                EntityHandle piece_ends[2] = { record.segments[k].start_vertex, record.segments[k].end_vertex };
                if( target_orientations[record.target_edge] < 0 ) std::swap( piece_ends[0], piece_ends[1] );
                double xyz[6];
                MB_CHK_SET_ERR( mb->get_coords( piece_ends, 2, xyz ), "Failed to get segment coordinates" );
                piece.start    = CartVect( xyz );
                piece.end      = CartVect( xyz + 3 );
                piece.position = angle_robust( low, piece.start );
                pieces.push_back( piece );
            }
            source_boundary.append_pieces( low, high, pieces );
            std::sort( pieces.begin(), pieces.end(), []( const OrderedPiece& x, const OrderedPiece& y ) {
                return x.position < y.position;
            } );
            double covered = 0.0;
            for( size_t k = 0; k < pieces.size(); ++k )
            {
                const SphericalP0Reconstruction& cell = reconstructions[pieces[k].source_cell_gid];
                MB_CHK_ERR( check_neighbors( pieces[k].source_cell_gid, cell ) );
                Eigen::RowVectorXd functional;
                MB_CHK_SET_ERR( segment_functional_local( cell, pieces[k].start, pieces[k].end, functional ),
                                "Failed to build segment functional for source cell " << pieces[k].source_cell_gid );
                for( Eigen::Index c = 0; c < functional.size(); ++c )
                    entries[std::make_pair( static_cast< int >( row_it->second ),
                                            cell.global_columns[static_cast< size_t >( c )] )] += functional( c );
                covered += angle_robust( pieces[k].start, pieces[k].end );
            }
            // Boundary edges can add to what this rank's decomposition covers, but nothing may be lost.
            const double length = angle_robust( low, high );
            const double slack  = std::max( tolerance, 10.0 * along_tolerance );
            if( covered < record.recovered_fraction * length - slack || covered > length + slack )
                MB_CHK_SET_ERR( MB_FAILURE, "The pieces of target edge "
                                                << edge.global_id << " cover " << covered << " of its length " << length
                                                << ", but its decomposition covers the fraction "
                                                << record.recovered_fraction );
            const bool whole = std::abs( covered - length ) <= tolerance * std::max( 1.0, length );
            map.target_edge_fractions[row_it->second] = whole ? 1.0 : std::min( 1.0, covered / length );
            continue;
        }
        for( size_t segment_index = 0; segment_index < record.segments.size(); ++segment_index )
        {
            const EdgeIntersectionSegment& segment = record.segments[segment_index];
            if( segment.source_parent_gids.empty() ) MB_CHK_SET_ERR( MB_FAILURE, "Target segment has no source parent" );
            int selected_gid = 0;
            SphericalP0Reconstruction* selected = NULL;
            // Probe the left side of the segment first (the coincident-edge ownership rule);
            // if no candidate owns it, the segment lies on the source domain's rim with source
            // only on the right, so take the flux from the side that exists.
            for( int side = 1; side >= -1 && !selected; side -= 2 )
            for( size_t parent = 0; parent < segment.source_parent_gids.size(); ++parent )
            {
                std::map< int, SphericalP0Reconstruction >::iterator candidate =
                    reconstructions.find( segment.source_parent_gids[parent] );
                if( candidate == reconstructions.end() ) continue;
                double xyz[6];
                const EntityHandle endpoints[2] = { segment.start_vertex, segment.end_vertex };
                MB_CHK_SET_ERR( mb->get_coords( endpoints, 2, xyz ), "Failed to get target segment coordinates" );
                Eigen::Vector2d a, b;
                MB_CHK_SET_ERR( project_point( CartVect( xyz ), candidate->second.frame_center, candidate->second.frame_x,
                                               candidate->second.frame_y, a ), "Failed to project target segment" );
                MB_CHK_SET_ERR( project_point( CartVect( xyz + 3 ), candidate->second.frame_center,
                                               candidate->second.frame_x, candidate->second.frame_y, b ),
                                "Failed to project target segment" );
                const Eigen::Vector2d delta = b - a;
                const double scale = delta.norm();
                const Eigen::Vector2d probe = 0.5 * ( a + b ) +
                    ( side * 1.0e-11 * ( 1.0 + scale ) / scale ) * Eigen::Vector2d( -delta.y(), delta.x() );
                // A strict zero tolerance rejects a probe that floating-point roundoff in the
                // gnomonic projection chain pushes a few numerical_tolerance past a cell's
                // boundary -- observed in practice when source and target meshes have
                // different resolutions, so segments more often probe near a vertex shared by
                // three or more source cells. Use a tolerance comfortably larger than that
                // roundoff but far smaller than any real cell size.
                if( point_in_cell( probe, candidate->second.chart_vertices, 1.0e-9 ) )
                {
                    selected_gid = candidate->first;
                    selected = &( candidate->second );
                    break;
                }
            }
            if( !selected ) MB_CHK_SET_ERR( MB_FAILURE, "No source parent owns either side of target segment" );
            MB_CHK_ERR( check_neighbors( selected_gid, *selected ) );
            Eigen::RowVectorXd functional;
            MB_CHK_SET_ERR( segment_functional_local( mb, *selected, segment.start_vertex, segment.end_vertex,
                                                      functional ),
                            "Failed to build segment functional for source parent " << selected_gid );
            for( Eigen::Index k = 0; k < functional.size(); ++k )
                entries[std::make_pair( static_cast< int >( row_it->second ),
                                        selected->global_columns[static_cast< size_t >( k )] )] +=
                    target_orientations[record.target_edge] * functional( k );
            double xyz[6];
            const EntityHandle endpoints[2] = { segment.start_vertex, segment.end_vertex };
            MB_CHK_SET_ERR( mb->get_coords( endpoints, 2, xyz ), "Failed to get segment coordinates for coverage" );
            // angle_robust (Kahan) rather than acos: acos loses eps/theta on short sub-arcs,
            // which exceeds the absolute tolerance below on non-nested production meshes.
            recovered_length += angle_robust( CartVect( xyz ), CartVect( xyz + 3 ) );
        }
        const EntityHandle* target_conn = NULL;
        int target_count                = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( record.target_edge, target_conn, target_count ),
                        "Failed to get target-edge connectivity for coverage" );
        if( target_count != 2 ) MB_CHK_SET_ERR( MB_FAILURE, "Target edge does not have two endpoints" );
        double xyz[6];
        MB_CHK_SET_ERR( mb->get_coords( target_conn, 2, xyz ), "Failed to get target-edge coordinates for coverage" );
        const double target_length = angle_robust( CartVect( xyz ), CartVect( xyz + 3 ) );
        if( std::abs( recovered_length - record.recovered_fraction * target_length ) >
            tolerance * std::max( 1.0, target_length ) )
            MB_CHK_SET_ERR( MB_FAILURE, "Recovered target-edge segment length does not match its covered fraction" );
        double fraction = std::min( 1.0, std::max( 0.0, record.recovered_fraction ) );
        if( std::abs( fraction - 1.0 ) <= tolerance ) fraction = 1.0;
        map.target_edge_fractions[row_it->second] = fraction;
    }
    if( covered.size() != target_topology.edges().size() ) MB_CHK_SET_ERR( MB_FAILURE, "Not every target edge has a decomposition" );

    std::vector< Eigen::Triplet< double > > triplets;
    for( std::map< std::pair< int, int >, double >::const_iterator it = entries.begin(); it != entries.end(); ++it )
        if( it->second != 0.0 ) triplets.push_back( Eigen::Triplet< double >( it->first.first, it->first.second, it->second ) );
    map.weights.resize( map.target_edge_gids.size(), map.source_edge_gids.size() );
    map.weights.setFromTriplets( triplets.begin(), triplets.end() );
    map.weights.makeCompressed();
    return MB_SUCCESS;
}

ErrorCode assemble_target_incidence_operator( Interface* mb,
                                              const EdgeDofTopology& target_topology,
                                              TargetIncidenceOperator& op )
{
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot assemble target incidence operator with a null MOAB interface" );
    const std::vector< CellEdgeIncidence >& incidence = target_topology.incidences();
    Tag gid = mb->globalId_tag();
    std::map< int, EntityHandle > cells_by_gid;
    for( std::vector< CellEdgeIncidence >::const_iterator it = incidence.begin(); it != incidence.end(); ++it )
    {
        int cell_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( gid, &( it->cell ), 1, &cell_gid ), "Failed to read target cell global ID" );
        if( cell_gid <= 0 ) MB_CHK_SET_ERR( MB_FAILURE, "Target cell has a nonpositive global ID" );
        cells_by_gid[cell_gid] = it->cell;
    }

    op.target_cell_gids.clear();
    std::map< EntityHandle, int > row_by_cell;
    for( std::map< int, EntityHandle >::const_iterator it = cells_by_gid.begin(); it != cells_by_gid.end(); ++it )
    {
        row_by_cell[it->second] = static_cast< int >( op.target_cell_gids.size() );
        op.target_cell_gids.push_back( it->first );
    }
    std::map< int, int > column_by_edge_gid;
    for( size_t i = 0; i < target_topology.edges().size(); ++i )
        column_by_edge_gid[target_topology.edges()[i].global_id] = static_cast< int >( i );

    std::vector< Eigen::Triplet< double > > triplets;
    triplets.reserve( incidence.size() );
    for( std::vector< CellEdgeIncidence >::const_iterator it = incidence.begin(); it != incidence.end(); ++it )
    {
        const std::map< EntityHandle, int >::const_iterator row_it = row_by_cell.find( it->cell );
        const std::map< int, int >::const_iterator col_it           = column_by_edge_gid.find( it->edge_global_id );
        if( row_it == row_by_cell.end() || col_it == column_by_edge_gid.end() )
            MB_CHK_SET_ERR( MB_FAILURE, "Target incidence references an unknown cell or edge" );
        triplets.push_back(
            Eigen::Triplet< double >( row_it->second, col_it->second, static_cast< double >( it->orientation ) ) );
    }
    op.A.resize( static_cast< Eigen::Index >( op.target_cell_gids.size() ),
                static_cast< Eigen::Index >( target_topology.edges().size() ) );
    op.A.setFromTriplets( triplets.begin(), triplets.end() );
    op.A.makeCompressed();
    return MB_SUCCESS;
}

ErrorCode restrict_conforming_constraints_to_cells( const std::set< int >& constrained_cell_gids,
                                                    TargetIncidenceOperator& incidence,
                                                    Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                                    std::vector< int >& divergence_target_cell_gids )
{
    if( divergence_target_cell_gids != incidence.target_cell_gids ||
        divergence_operator.rows() != incidence.A.rows() )
        MB_CHK_SET_ERR( MB_FAILURE, "Incidence and divergence operators do not list the same target cells" );
    std::vector< int > keep_rows;
    for( size_t row = 0; row < incidence.target_cell_gids.size(); ++row )
        if( constrained_cell_gids.count( incidence.target_cell_gids[row] ) ) keep_rows.push_back( static_cast< int >( row ) );
    if( keep_rows.size() != constrained_cell_gids.size() )
        MB_CHK_SET_ERR( MB_FAILURE, "Constrained cell list names " << constrained_cell_gids.size() - keep_rows.size()
                                                                   << " cell(s) absent from the target operators" );

    const auto filter = [&keep_rows]( const Eigen::SparseMatrix< double, Eigen::RowMajor >& in,
                                      Eigen::SparseMatrix< double, Eigen::RowMajor >& out ) {
        std::vector< Eigen::Triplet< double > > triplets;
        for( size_t r = 0; r < keep_rows.size(); ++r )
            for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( in, keep_rows[r] ); it; ++it )
                triplets.push_back( Eigen::Triplet< double >( static_cast< int >( r ), static_cast< int >( it.col() ),
                                                              it.value() ) );
        out.resize( static_cast< Eigen::Index >( keep_rows.size() ), in.cols() );
        out.setFromTriplets( triplets.begin(), triplets.end() );
        out.makeCompressed();
    };
    Eigen::SparseMatrix< double, Eigen::RowMajor > A, D;
    filter( incidence.A, A );
    filter( divergence_operator, D );
    std::vector< int > gids;
    gids.reserve( keep_rows.size() );
    for( size_t r = 0; r < keep_rows.size(); ++r ) gids.push_back( incidence.target_cell_gids[keep_rows[r]] );
    incidence.A.swap( A );
    divergence_operator.swap( D );
    incidence.target_cell_gids  = gids;
    divergence_target_cell_gids = gids;
    return MB_SUCCESS;
}

namespace
{
// Remove from `matrix` every entry whose column is flagged in `drop_columns`.
void drop_sparse_columns( const std::vector< bool >& drop_columns, Eigen::SparseMatrix< double, Eigen::RowMajor >& matrix )
{
    std::vector< Eigen::Triplet< double > > triplets;
    triplets.reserve( static_cast< size_t >( matrix.nonZeros() ) );
    for( Eigen::Index row = 0; row < matrix.outerSize(); ++row )
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( matrix, row ); it; ++it )
            if( !drop_columns[static_cast< size_t >( it.col() )] )
                triplets.push_back(
                    Eigen::Triplet< double >( static_cast< int >( row ), static_cast< int >( it.col() ), it.value() ) );
    Eigen::SparseMatrix< double, Eigen::RowMajor > out( matrix.rows(), matrix.cols() );
    out.setFromTriplets( triplets.begin(), triplets.end() );
    out.makeCompressed();
    matrix.swap( out );
}
}  // namespace

ErrorCode restrict_conforming_constraints_to_coastline(
    const std::vector< bool >& no_flux_source_columns,
    const std::vector< double >& target_edge_fractions,
    RawUniqueEdgeMap& raw_map,
    TargetIncidenceOperator& incidence,
    Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
    std::vector< int >& divergence_target_cell_gids,
    size_t& island_cells )
{
    if( no_flux_source_columns.size() != static_cast< size_t >( raw_map.weights.cols() ) ||
        no_flux_source_columns.size() != static_cast< size_t >( divergence_operator.cols() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "No-flux source column flags do not match the source-edge column count" );
    if( target_edge_fractions.size() != static_cast< size_t >( incidence.A.cols() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Target edge fractions do not match the incidence operator's edge count" );
    if( divergence_target_cell_gids != incidence.target_cell_gids ||
        divergence_operator.rows() != incidence.A.rows() )
        MB_CHK_SET_ERR( MB_FAILURE, "Incidence and divergence operators do not list the same target cells" );

    drop_sparse_columns( no_flux_source_columns, raw_map.weights );
    drop_sparse_columns( no_flux_source_columns, divergence_operator );
    std::vector< bool > uncovered( target_edge_fractions.size() );
    for( size_t e = 0; e < target_edge_fractions.size(); ++e ) uncovered[e] = !( target_edge_fractions[e] > 0.0 );
    drop_sparse_columns( uncovered, incidence.A );

    std::set< int > constrained;
    island_cells = 0;
    for( Eigen::Index row = 0; row < incidence.A.rows(); ++row )
    {
        if( incidence.A.row( row ).nonZeros() > 0 )
            constrained.insert( incidence.target_cell_gids[static_cast< size_t >( row )] );
        else if( divergence_operator.row( row ).nonZeros() > 0 )
            ++island_cells;
    }
    MB_CHK_ERR( restrict_conforming_constraints_to_cells( constrained, incidence, divergence_operator,
                                                          divergence_target_cell_gids ) );
    return MB_SUCCESS;
}

ErrorCode assemble_edge_multiplicity_metric( const EdgeDofTopology& target_topology, Eigen::VectorXd& multiplicity )
{
    multiplicity = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( target_topology.edges().size() ) );
    std::map< int, size_t > column_by_edge_gid;
    for( size_t i = 0; i < target_topology.edges().size(); ++i ) column_by_edge_gid[target_topology.edges()[i].global_id] = i;

    const std::vector< CellEdgeIncidence >& incidence = target_topology.incidences();
    for( std::vector< CellEdgeIncidence >::const_iterator it = incidence.begin(); it != incidence.end(); ++it )
    {
        const std::map< int, size_t >::const_iterator col_it = column_by_edge_gid.find( it->edge_global_id );
        if( col_it == column_by_edge_gid.end() ) MB_CHK_SET_ERR( MB_FAILURE, "Target incidence references an unknown edge" );
        multiplicity( static_cast< Eigen::Index >( col_it->second ) ) += 1.0;
    }
    for( Eigen::Index i = 0; i < multiplicity.size(); ++i )
        if( multiplicity( i ) <= 0.0 ) MB_CHK_SET_ERR( MB_FAILURE, "Target edge has no incident cells" );
    return MB_SUCCESS;
}

ErrorCode assemble_target_divergence_operator( Interface* mb,
                                               const EdgeDofTopology& source_topology,
                                               const EdgeDofTopology& target_topology,
                                               const std::vector< CellOverlapRecord >& overlaps,
                                               Eigen::SparseMatrix< double, Eigen::RowMajor >& D,
                                               std::vector< int >& target_cell_gids,
                                               double full_coverage_tolerance,
                                               size_t* normalized_source_cells,
                                               double* max_area_correction )
{
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot assemble target divergence operator with a null MOAB interface" );
    if( !( full_coverage_tolerance >= 0.0 ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Full-coverage tolerance must be nonnegative" );
    Tag gid = mb->globalId_tag();

    std::map< int, EntityHandle > source_cells;
    const std::vector< CellEdgeIncidence >& source_incidence = source_topology.incidences();
    for( std::vector< CellEdgeIncidence >::const_iterator it = source_incidence.begin(); it != source_incidence.end(); ++it )
    {
        int cell_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( gid, &( it->cell ), 1, &cell_gid ), "Failed to read source cell global ID" );
        if( cell_gid <= 0 ) MB_CHK_SET_ERR( MB_FAILURE, "Source cell has a nonpositive global ID" );
        source_cells[cell_gid] = it->cell;
    }
    std::map< int, SphericalP0Reconstruction > reconstructions;
    for( std::map< int, EntityHandle >::const_iterator it = source_cells.begin(); it != source_cells.end(); ++it )
        MB_CHK_SET_ERR( build_spherical_p0_reconstruction( mb, it->second, source_topology, reconstructions[it->first] ),
                        "Failed to reconstruct source cell global ID " << it->first );

    std::map< int, EntityHandle > target_cells;
    const std::vector< CellEdgeIncidence >& target_incidence = target_topology.incidences();
    for( std::vector< CellEdgeIncidence >::const_iterator it = target_incidence.begin(); it != target_incidence.end(); ++it )
    {
        int cell_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( gid, &( it->cell ), 1, &cell_gid ), "Failed to read target cell global ID" );
        if( cell_gid <= 0 ) MB_CHK_SET_ERR( MB_FAILURE, "Target cell has a nonpositive global ID" );
        target_cells[cell_gid] = it->cell;
    }
    target_cell_gids.clear();
    std::map< EntityHandle, int > row_by_cell;
    for( std::map< int, EntityHandle >::const_iterator it = target_cells.begin(); it != target_cells.end(); ++it )
    {
        row_by_cell[it->second] = static_cast< int >( target_cell_gids.size() );
        target_cell_gids.push_back( it->first );
    }

    // Overlap areas from a real intersection tile a fully covered source cell only to
    // ~1e-12 relative (vertex round-off measured against small cells; at most 4.3e-12 on
    // 16 km SOMA cells), so normalizing by
    // the cell's own chart area would leave each interior edge's column that far from
    // cancelling. A source cell whose overlaps sum to its area within
    // full_coverage_tolerance is normalized by that sum instead, making its overlaps
    // contribute exactly its orientation; a partly covered cell keeps its chart area.
    std::map< int, double > overlap_area_sum;
    for( size_t i = 0; i < overlaps.size(); ++i )
        overlap_area_sum[overlaps[i].source_cell_gid] += overlaps[i].overlap_area;
    std::map< int, double > area_scale;
    size_t normalized = 0;
    double correction = 0.0;
    for( std::map< int, double >::const_iterator it = overlap_area_sum.begin(); it != overlap_area_sum.end(); ++it )
    {
        const std::map< int, SphericalP0Reconstruction >::const_iterator source_it = reconstructions.find( it->first );
        if( source_it == reconstructions.end() )
            MB_CHK_SET_ERR( MB_FAILURE, "Overlap record references an unknown source cell global ID " << it->first );
        const double cell_area = std::fabs( signed_area( source_it->second.chart_vertices ) );
        const bool covered =
            it->second > 0.0 && std::fabs( it->second - cell_area ) <= full_coverage_tolerance * cell_area;
        area_scale[it->first] = covered ? cell_area / it->second : 1.0;
        if( covered )
        {
            ++normalized;
            correction = std::max( correction, std::fabs( it->second - cell_area ) / cell_area );
        }
    }
    if( normalized_source_cells ) *normalized_source_cells = normalized;
    if( max_area_correction ) *max_area_correction = correction;

    std::map< std::pair< int, int >, double > entries;
    for( size_t i = 0; i < overlaps.size(); ++i )
    {
        const CellOverlapRecord& overlap = overlaps[i];
        const std::map< EntityHandle, int >::const_iterator row_it = row_by_cell.find( overlap.target_cell );
        if( row_it == row_by_cell.end() ) MB_CHK_SET_ERR( MB_FAILURE, "Overlap record references an unknown target cell" );
        const std::map< int, SphericalP0Reconstruction >::const_iterator source_it =
            reconstructions.find( overlap.source_cell_gid );
        if( source_it == reconstructions.end() )
            MB_CHK_SET_ERR( MB_FAILURE,
                            "Overlap record references an unknown source cell global ID " << overlap.source_cell_gid );
        if( overlap.overlap_area <= 0.0 ) MB_CHK_SET_ERR( MB_FAILURE, "Overlap record has a nonpositive area" );
        const SphericalP0Reconstruction& reconstruction = source_it->second;
        const double area                               = overlap.overlap_area * area_scale[overlap.source_cell_gid];
        for( Eigen::Index k = 0; k < reconstruction.coefficients.cols(); ++k )
        {
            const double divergence = reconstruction.coefficients( 0, k );
            if( divergence == 0.0 ) continue;
            entries[std::make_pair( row_it->second, reconstruction.global_columns[static_cast< size_t >( k )] )] +=
                area * divergence;
        }
    }

    std::vector< Eigen::Triplet< double > > triplets;
    for( std::map< std::pair< int, int >, double >::const_iterator it = entries.begin(); it != entries.end(); ++it )
        if( it->second != 0.0 ) triplets.push_back( Eigen::Triplet< double >( it->first.first, it->first.second, it->second ) );
    D.resize( static_cast< Eigen::Index >( target_cell_gids.size() ), static_cast< Eigen::Index >( source_topology.edges().size() ) );
    D.setFromTriplets( triplets.begin(), triplets.end() );
    D.makeCompressed();
    return MB_SUCCESS;
}

ErrorCode enforce_closed_sphere_compatibility( Eigen::VectorXd& rhs,
                                               double tolerance,
                                               bool apply_projection,
                                               double& residual )
{
    residual = rhs.sum();
    if( apply_projection )
    {
        if( rhs.size() > 0 ) rhs.array() -= rhs.mean();
        return MB_SUCCESS;
    }
    if( std::abs( residual ) > tolerance )
        MB_CHK_SET_ERR( MB_FAILURE, "Closed-sphere divergence compatibility residual "
                                        << residual << " exceeds tolerance " << tolerance );
    return MB_SUCCESS;
}

ErrorCode project_singular_component_compatibility( Eigen::VectorXd& rhs,
                                                    const GraphLaplacianSolver& schur,
                                                    bool apply_projection,
                                                    double& singular_residual,
                                                    double& max_centering_offset )
{
    singular_residual    = 0.0;
    max_centering_offset = 0.0;
    const std::vector< int >& component_of_cell = schur.component_of_cell();
    if( component_of_cell.size() != static_cast< size_t >( rhs.size() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Divergence right-hand side size " << rhs.size()
                                                                       << " does not match the factorized operator's "
                                                                          "cell count "
                                                                       << component_of_cell.size() );
    const int num_components = schur.num_components();
    if( num_components <= 0 ) return MB_SUCCESS;
    const std::vector< int >& component_is_singular = schur.component_is_singular();

    // Neumaier-compensated accumulation, not a plain loop or Eigen's blocked reduction. On a
    // consistent closed component this sum cancels to round-off by construction, yet it is
    // compared against closed_sphere_tolerance and divided out as the centering offset, so an
    // order-dependent last bit here would flip entries sitting exactly at the truncation
    // threshold and make the map depend on the reduction's vector width.
    std::vector< double > sum( static_cast< size_t >( num_components ), 0.0 );
    std::vector< double > compensation( static_cast< size_t >( num_components ), 0.0 );
    std::vector< size_t > count( static_cast< size_t >( num_components ), 0 );
    for( Eigen::Index i = 0; i < rhs.size(); ++i )
    {
        const size_t comp = static_cast< size_t >( component_of_cell[static_cast< size_t >( i )] );
        const double value = rhs( i );
        const double t     = sum[comp] + value;
        compensation[comp] +=
            std::fabs( sum[comp] ) >= std::fabs( value ) ? ( sum[comp] - t ) + value : ( value - t ) + sum[comp];
        sum[comp] = t;
        ++count[comp];
    }
    for( size_t comp = 0; comp < sum.size(); ++comp )
        sum[comp] += compensation[comp];

    // The inconsistency measure counts only closed components; an open component's nonzero
    // sum is legitimate (its boundary edges are genuine net sources), not a defect.
    std::vector< double > offset( static_cast< size_t >( num_components ), 0.0 );
    for( size_t comp = 0; comp < offset.size(); ++comp )
    {
        if( !component_is_singular[comp] ) continue;
        singular_residual = std::max( singular_residual, std::fabs( sum[comp] ) );
        if( !apply_projection || count[comp] == 0 ) continue;
        offset[comp]         = sum[comp] / static_cast< double >( count[comp] );
        max_centering_offset = std::max( max_centering_offset, std::fabs( offset[comp] ) );
    }
    if( max_centering_offset == 0.0 ) return MB_SUCCESS;
    for( Eigen::Index i = 0; i < rhs.size(); ++i )
        rhs( i ) -= offset[static_cast< size_t >( component_of_cell[static_cast< size_t >( i )] )];
    return MB_SUCCESS;
}

ErrorCode solve_hdiv_conforming_projection( const TargetIncidenceOperator& incidence,
                                            const Eigen::VectorXd& edge_multiplicity,
                                            const Eigen::VectorXd& raw_unique_fluxes,
                                            const Eigen::VectorXd& divergence_rhs,
                                            ConformingProjectionResult& result )
{
    const Eigen::Index num_cells = incidence.A.rows();
    const Eigen::Index num_edges = incidence.A.cols();
    if( static_cast< size_t >( num_cells ) != incidence.target_cell_gids.size() )
        MB_CHK_SET_ERR( MB_FAILURE, "Incidence operator row count does not match its target_cell_gids list" );
    if( edge_multiplicity.size() != num_edges )
        MB_CHK_SET_ERR( MB_FAILURE, "Edge multiplicity size does not match the incidence operator's edge count" );
    if( raw_unique_fluxes.size() != num_edges )
        MB_CHK_SET_ERR( MB_FAILURE, "Raw unique flux vector size does not match the incidence operator's edge count" );
    if( divergence_rhs.size() != num_cells )
        MB_CHK_SET_ERR( MB_FAILURE, "Divergence right-hand side size does not match the incidence operator's cell count" );
    for( Eigen::Index i = 0; i < edge_multiplicity.size(); ++i )
        if( edge_multiplicity( i ) <= 0.0 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge multiplicity must be strictly positive" );

    // edge_multiplicity is validated above but deliberately NOT used to scale this solve.
    // The Mimetic-SphPoly reference this was ported from builds its raw flux by summing
    // two independent, cell-local directed estimates per interior edge, so it needs
    // hinv = 1/multiplicity to average them back into one value. This module's raw map
    // (assemble_raw_unique_edge_map) already resolves that ambiguity itself (see the
    // "Coincident Edge Ownership Rule") and produces exactly one value per unique edge, so
    // there is nothing left to average -- applying hinv here would silently halve an
    // already-single-valued, already-correct raw flux on every closed-sphere interior edge
    // (confirmed empirically: it reduces a divergence-free field's mapped flux to ~50% of
    // its correct value, since the Lagrange term below has nothing to compensate with when
    // the divergence constraint is already ~0). This is an ordinary, unweighted minimum-norm
    // correction: minimize ||x - raw_unique_fluxes||^2 subject to A*x = divergence_rhs.
    //
    // The Schur complement A*A^T is solved sparsely (GraphLaplacianSolver: per-component
    // nullspace deflation + pinning); lambda is returned in the minimum-norm gauge so it
    // equals the former dense completeOrthogonalDecomposition result to round-off.
    GraphLaplacianSolver schur;
    MB_CHK_SET_ERR( schur.factorize( incidence.A ), "Failed to factorize the Schur complement A*A^T" );
    const Eigen::VectorXd schur_rhs = incidence.A * raw_unique_fluxes - divergence_rhs;
    MB_CHK_SET_ERR( schur.solve( schur_rhs, result.lambda, /*min_norm=*/true ),
                    "Failed to solve the Schur complement system" );
    result.unique_edge_fluxes = raw_unique_fluxes - incidence.A.transpose() * result.lambda;

    result.max_divergence_residual = 0.0;
    if( num_cells > 0 )
    {
        const Eigen::VectorXd divergence_after = incidence.A * result.unique_edge_fluxes;
        result.max_divergence_residual         = ( divergence_after - divergence_rhs ).cwiseAbs().maxCoeff();
    }
    return MB_SUCCESS;
}

ErrorCode materialize_hdiv_conforming_map( const RawUniqueEdgeMap& raw_map,
                                           const TargetIncidenceOperator& incidence,
                                           const Eigen::VectorXd& edge_multiplicity,
                                           const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                           const std::vector< int >& divergence_target_cell_gids,
                                           bool apply_closed_sphere_projection,
                                           double closed_sphere_tolerance,
                                           MaterializedConformingMap& materialized )
{
    if( raw_map.weights.rows() != incidence.A.cols() )
        MB_CHK_SET_ERR( MB_FAILURE, "Raw map row count does not match the incidence operator's edge count" );
    if( raw_map.weights.cols() != divergence_operator.cols() )
        MB_CHK_SET_ERR( MB_FAILURE,
                        "Raw map column count does not match the divergence operator's source-edge count" );
    if( divergence_operator.rows() != incidence.A.rows() )
        MB_CHK_SET_ERR( MB_FAILURE, "Divergence operator row count does not match the incidence operator's cell count" );
    if( divergence_target_cell_gids != incidence.target_cell_gids )
        MB_CHK_SET_ERR( MB_FAILURE,
                        "Divergence operator's target cell ordering does not match the incidence operator's" );
    if( edge_multiplicity.size() != incidence.A.cols() )
        MB_CHK_SET_ERR( MB_FAILURE, "Edge multiplicity size does not match the incidence operator's edge count" );
    for( Eigen::Index i = 0; i < edge_multiplicity.size(); ++i )
        if( edge_multiplicity( i ) <= 0.0 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge multiplicity must be strictly positive" );

    ConformingMapOptions options;
    options.apply_closed_sphere_projection = apply_closed_sphere_projection;
    options.closed_sphere_tolerance        = closed_sphere_tolerance;
    options.relative_truncation_tolerance  = 0.0;
    return materialize_hdiv_conforming_map( raw_map, incidence, edge_multiplicity, divergence_operator,
                                            divergence_target_cell_gids, options, materialized );
}

namespace
{
struct ColumnStats
{
    size_t entries;
    double drop, reprojection, residual, compatibility, projection;
};

struct ColumnWorkspace
{
    Eigen::VectorXd g, b, r, lambda, w;
    ColumnWorkspace( Eigen::Index num_cells, Eigen::Index num_edges )
        : g( Eigen::VectorXd::Zero( num_edges ) ), b( Eigen::VectorXd::Zero( num_cells ) ), r( num_cells ),
          lambda( num_cells ), w( num_edges )
    {
    }
};

// Lossless emission (tau == 0): every exact-nonzero entry of w, residual over all cells.
void emit_lossless_column( const Eigen::SparseMatrix< double, Eigen::RowMajor >& A,
                           const Eigen::VectorXd& w,
                           const Eigen::VectorXd& b,
                           int column,
                           std::vector< Eigen::Triplet< double > >& out,
                           ColumnStats& stats )
{
    stats.entries = 0;
    stats.drop = stats.reprojection = 0.0;
    for( Eigen::Index row = 0; row < w.size(); ++row )
    {
        if( w( row ) == 0.0 ) continue;
        out.push_back( Eigen::Triplet< double >( static_cast< int >( row ), column, w( row ) ) );
        ++stats.entries;
    }
    stats.residual = ( A.rows() > 0 ) ? ( A * w - b ).cwiseAbs().maxCoeff() : 0.0;
}

// Per-thread scratch for the truncation + local re-projection of one column. The two
// index arrays are kept at -1 between columns via undo lists (kept_edges/patch_cells), so
// a column costs O(|S|), never O(n).
struct TruncationWorkspace
{
    std::vector< int > edge_local;  // size num_edges, -1 when not in S
    std::vector< int > cell_local;  // size num_cells, -1 when not in C(S)
    std::vector< int > kept_edges, patch_cells;
    std::vector< Eigen::Triplet< double > > local_triplets;
    Eigen::VectorXd w_tilde, rho, mu, correction, b_local;
    TruncationWorkspace( Eigen::Index num_cells, Eigen::Index num_edges )
        : edge_local( static_cast< size_t >( num_edges ), -1 ), cell_local( static_cast< size_t >( num_cells ), -1 )
    {
    }
};

void cleanup_truncation_workspace( TruncationWorkspace& ws )
{
    for( size_t i = 0; i < ws.kept_edges.size(); ++i ) ws.edge_local[static_cast< size_t >( ws.kept_edges[i] )] = -1;
    for( size_t i = 0; i < ws.patch_cells.size(); ++i ) ws.cell_local[static_cast< size_t >( ws.patch_cells[i] )] = -1;
}

// Edge -> its (at most two) incident cells, from the RowMajor incidence operator.
void build_edge_cell_lists( const Eigen::SparseMatrix< double, Eigen::RowMajor >& A,
                            std::vector< int >& edge_cell_a,
                            std::vector< int >& edge_cell_b )
{
    edge_cell_a.assign( static_cast< size_t >( A.cols() ), -1 );
    edge_cell_b.assign( static_cast< size_t >( A.cols() ), -1 );
    for( Eigen::Index c = 0; c < A.rows(); ++c )
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( A, c ); it; ++it )
        {
            const size_t e = static_cast< size_t >( it.col() );
            if( edge_cell_a[e] < 0 )
                edge_cell_a[e] = static_cast< int >( c );
            else
                edge_cell_b[e] = static_cast< int >( c );
        }
}

// Truncate the corrected column w at |w| < tau * max|w| (always keeping every edge of every
// cell with a stored divergence entry), then re-project the kept entries onto the exact
// per-cell divergence constraint with a minimal-change correction solved on the kept patch.
// `b` is the (possibly mean-centered) divergence column; `centering_offset` is the constant
// that mean-centering added to every cell outside the stored support (0 when not applied).
ErrorCode truncate_and_reproject_column( const Eigen::SparseMatrix< double, Eigen::RowMajor >& A,
                                         const std::vector< int >& edge_cell_a,
                                         const std::vector< int >& edge_cell_b,
                                         const Eigen::VectorXd& w,
                                         const Eigen::VectorXd& b,
                                         const Eigen::SparseMatrix< double >& div_col,
                                         Eigen::Index column,
                                         double tau,
                                         double closed_sphere_tolerance,
                                         double centering_offset,
                                         TruncationWorkspace& ws,
                                         std::vector< Eigen::Triplet< double > >& out,
                                         ColumnStats& stats )
{
    const double w_max     = w.size() > 0 ? w.cwiseAbs().maxCoeff() : 0.0;
    const double theta     = tau * w_max;
    const double w_norm_sq = w.squaredNorm();
    ws.kept_edges.clear();
    ws.patch_cells.clear();

    // 1. Keep set S: |w_e| >= theta, plus every edge of every cell with a stored b entry.
    for( Eigen::Index e = 0; e < w.size(); ++e )
        if( w( e ) != 0.0 && std::fabs( w( e ) ) >= theta )
        {
            ws.edge_local[static_cast< size_t >( e )] = 0;
            ws.kept_edges.push_back( static_cast< int >( e ) );
        }
    for( Eigen::SparseMatrix< double >::InnerIterator it( div_col, column ); it; ++it )
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator ae( A, it.row() ); ae; ++ae )
        {
            const size_t e = static_cast< size_t >( ae.col() );
            if( ws.edge_local[e] < 0 )
            {
                ws.edge_local[e] = 0;
                ws.kept_edges.push_back( static_cast< int >( e ) );
            }
        }
    std::sort( ws.kept_edges.begin(), ws.kept_edges.end() );
    for( size_t i = 0; i < ws.kept_edges.size(); ++i )
        ws.edge_local[static_cast< size_t >( ws.kept_edges[i] )] = static_cast< int >( i );

    // 2. Patch cells C(S) and local numbering.
    for( size_t i = 0; i < ws.kept_edges.size(); ++i )
    {
        const size_t e    = static_cast< size_t >( ws.kept_edges[i] );
        const int cells[] = { edge_cell_a[e], edge_cell_b[e] };
        for( int k = 0; k < 2; ++k )
            if( cells[k] >= 0 && ws.cell_local[static_cast< size_t >( cells[k] )] < 0 )
            {
                ws.cell_local[static_cast< size_t >( cells[k] )] = 0;
                ws.patch_cells.push_back( cells[k] );
            }
    }
    std::sort( ws.patch_cells.begin(), ws.patch_cells.end() );
    for( size_t i = 0; i < ws.patch_cells.size(); ++i )
        ws.cell_local[static_cast< size_t >( ws.patch_cells[i] )] = static_cast< int >( i );
    const Eigen::Index nS = static_cast< Eigen::Index >( ws.kept_edges.size() );
    const Eigen::Index nC = static_cast< Eigen::Index >( ws.patch_cells.size() );

    // 3. w~ and the dropped mass.
    ws.w_tilde.resize( nS );
    double kept_sq = 0.0;
    for( Eigen::Index i = 0; i < nS; ++i )
    {
        ws.w_tilde( i ) = w( ws.kept_edges[static_cast< size_t >( i )] );
        kept_sq += ws.w_tilde( i ) * ws.w_tilde( i );
    }
    stats.drop = w_norm_sq > 0.0 ? std::sqrt( std::max( 0.0, w_norm_sq - kept_sq ) / w_norm_sq ) : 0.0;

    // 4. A_S (RowMajor, nC x nS), local b, local nullspace-aware solver.
    ws.local_triplets.clear();
    ws.b_local.resize( nC );
    for( Eigen::Index i = 0; i < nC; ++i )
    {
        const int c     = ws.patch_cells[static_cast< size_t >( i )];
        ws.b_local( i ) = b( c );
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator ae( A, c ); ae; ++ae )
        {
            const int le = ws.edge_local[static_cast< size_t >( ae.col() )];
            if( le >= 0 ) ws.local_triplets.push_back( Eigen::Triplet< double >( static_cast< int >( i ), le, ae.value() ) );
        }
    }
    Eigen::SparseMatrix< double, Eigen::RowMajor > A_S( nC, nS );
    A_S.setFromTriplets( ws.local_triplets.begin(), ws.local_triplets.end() );
    GraphLaplacianSolver local;
    ErrorCode rval = local.factorize( A_S );
    if( MB_SUCCESS != rval )
    {
        cleanup_truncation_workspace( ws );
        MB_CHK_SET_ERR( rval, "Local re-projection factorization failed for source-edge column " << column );
    }

    // Feasibility is checked, not manufactured: every singular (closed) patch component
    // must have sum(b) == 0 relative to the column's stored sum |b|, otherwise deflation
    // would silently lose conservation. (Not relative to the component's own sum |b|: a
    // component split off by truncation may carry only the global centering offset.) A
    // leftover within that tolerance is round-off (overlap areas, or the global centering
    // offset on cells the patch does not reach); it is mean-centered over the component
    // and reported, mirroring project_singular_component_compatibility.
    double patch_offset = 0.0;
    {
        const size_t ncomp                = static_cast< size_t >( local.num_components() );
        const std::vector< int >& comp_of = local.component_of_cell();
        std::vector< double > sum( ncomp, 0.0 ), compensation( ncomp, 0.0 );
        double magnitude = 0.0;
        for( Eigen::SparseMatrix< double >::InnerIterator it( div_col, column ); it; ++it )
            magnitude += std::fabs( it.value() );
        std::vector< size_t > count( ncomp, 0 );
        for( Eigen::Index i = 0; i < nC; ++i )
        {
            const size_t comp  = static_cast< size_t >( comp_of[static_cast< size_t >( i )] );
            const double value = ws.b_local( i );
            const double t     = sum[comp] + value;
            compensation[comp] +=
                std::fabs( sum[comp] ) >= std::fabs( value ) ? ( sum[comp] - t ) + value : ( value - t ) + sum[comp];
            sum[comp] = t;
            ++count[comp];
        }
        std::vector< double > offset( ncomp, 0.0 );
        for( size_t comp = 0; comp < ncomp; ++comp )
        {
            if( !local.component_is_singular()[comp] ) continue;
            const double total = sum[comp] + compensation[comp];
            if( std::fabs( total ) > closed_sphere_tolerance * magnitude )
            {
                cleanup_truncation_workspace( ws );
                MB_CHK_SET_ERR( MB_FAILURE, "Truncated support for source-edge column "
                                                << column << " cannot conserve: patch component " << comp
                                                << " has divergence sum " << total << " (column sum |b| " << magnitude
                                                << ")" );
            }
            if( total == 0.0 ) continue;
            offset[comp]        = total / static_cast< double >( count[comp] );
            patch_offset        = std::max( patch_offset, std::fabs( offset[comp] ) );
            stats.compatibility = std::max( stats.compatibility, std::fabs( total ) );
        }
        if( patch_offset > 0.0 )
            for( Eigen::Index i = 0; i < nC; ++i )
                ws.b_local( i ) -= offset[static_cast< size_t >( comp_of[static_cast< size_t >( i )] )];
    }
    ws.rho = A_S * ws.w_tilde - ws.b_local;
    rval   = local.solve( ws.rho, ws.mu, /*min_norm=*/false );
    if( MB_SUCCESS != rval )
    {
        cleanup_truncation_workspace( ws );
        MB_CHK_SET_ERR( rval, "Local re-projection solve failed for source-edge column " << column );
    }
    ws.correction = A_S.transpose() * ws.mu;
    ws.w_tilde -= ws.correction;
    stats.reprojection = w_norm_sq > 0.0 ? ws.correction.norm() / std::sqrt( w_norm_sq ) : 0.0;

    // 5. Emit; residual over the patch cells, plus the constant offset outside the patch
    //    (cells outside C(S) have no S-edges and a stored b of zero).
    stats.entries = 0;
    for( Eigen::Index i = 0; i < nS; ++i )
        if( ws.w_tilde( i ) != 0.0 )
        {
            out.push_back( Eigen::Triplet< double >( ws.kept_edges[static_cast< size_t >( i )],
                                                      static_cast< int >( column ), ws.w_tilde( i ) ) );
            ++stats.entries;
        }
    stats.residual = nC > 0 ? ( A_S * ws.w_tilde - ws.b_local ).cwiseAbs().maxCoeff() : 0.0;
    stats.residual = std::max( stats.residual, std::fabs( centering_offset ) + patch_offset );

    cleanup_truncation_workspace( ws );
    return MB_SUCCESS;
}
}  // namespace

ErrorCode materialize_hdiv_conforming_map( const RawUniqueEdgeMap& raw_map,
                                           const TargetIncidenceOperator& incidence,
                                           const Eigen::VectorXd& edge_multiplicity,
                                           const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                           const std::vector< int >& divergence_target_cell_gids,
                                           const ConformingMapOptions& options,
                                           MaterializedConformingMap& materialized )
{
    if( raw_map.weights.rows() != incidence.A.cols() )
        MB_CHK_SET_ERR( MB_FAILURE, "Raw map row count does not match the incidence operator's edge count" );
    if( raw_map.weights.cols() != divergence_operator.cols() )
        MB_CHK_SET_ERR( MB_FAILURE,
                        "Raw map column count does not match the divergence operator's source-edge count" );
    if( divergence_operator.rows() != incidence.A.rows() )
        MB_CHK_SET_ERR( MB_FAILURE, "Divergence operator row count does not match the incidence operator's cell count" );
    if( divergence_target_cell_gids != incidence.target_cell_gids )
        MB_CHK_SET_ERR( MB_FAILURE,
                        "Divergence operator's target cell ordering does not match the incidence operator's" );
    if( edge_multiplicity.size() != incidence.A.cols() )
        MB_CHK_SET_ERR( MB_FAILURE, "Edge multiplicity size does not match the incidence operator's edge count" );
    for( Eigen::Index i = 0; i < edge_multiplicity.size(); ++i )
        if( edge_multiplicity( i ) <= 0.0 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge multiplicity must be strictly positive" );
    const double tau = options.relative_truncation_tolerance;
    if( !( tau >= 0.0 ) || tau >= 1.0 )
        MB_CHK_SET_ERR( MB_FAILURE, "relative_truncation_tolerance must satisfy 0 <= tau < 1, got " << tau );

    const std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::now();

    const Eigen::Index num_target_edges = raw_map.weights.rows();
    const Eigen::Index num_source_edges = raw_map.weights.cols();
    const Eigen::Index num_cells        = incidence.A.rows();
    const size_t raw_nonzeros           = static_cast< size_t >( raw_map.weights.nonZeros() );

    if( tau == 0.0 && static_cast< double >( num_target_edges ) * static_cast< double >( num_source_edges ) >
                          static_cast< double >( std::numeric_limits< int >::max() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Lossless (tau = 0) conforming map would hold "
                                        << num_target_edges << " x " << num_source_edges
                                        << " entries (the Schur correction fills every column), beyond the 32-bit "
                                           "index limit; set ConformingMapOptions::relative_truncation_tolerance > 0" );

    // ColMajor copies for O(nnz) column extraction; the RowMajor originals stay untouched.
    const Eigen::SparseMatrix< double > raw_col( raw_map.weights );
    const Eigen::SparseMatrix< double > div_col( divergence_operator );

    // The incidence operator and the Schur complement built from it are invariant across
    // every source-edge column, so A*A^T is factorized exactly once (sparse LDLT with
    // per-component nullspace handling) and only the right-hand side varies per column.
    //
    // edge_multiplicity is validated above but deliberately NOT used to scale this solve;
    // see solve_hdiv_conforming_projection's comment for why (this module's raw map already
    // produces one value per unique edge, so there is nothing left for a 1/multiplicity
    // average to do -- applying it anyway silently halves an already-correct raw flux on
    // every closed-sphere interior edge).
    GraphLaplacianSolver schur;
    MB_CHK_SET_ERR( schur.factorize( incidence.A ), "Failed to factorize the Schur complement A*A^T" );
    const double factorization_seconds = schur.factorization_seconds();

    // Every column below is independent given the shared factorization (only the
    // right-hand side varies), so the loop is split across threads with each thread writing
    // to its own triplet buffer -- no locking, no shared mutable state, and the merged
    // result is bit-for-bit identical to a single thread running the whole loop, since each
    // column's arithmetic is unchanged and only which thread performs it differs. The omp
    // pragmas below are harmless no-ops (ordinary serial loop) when built without OpenMP.
    const int saved_eigen_threads = Eigen::nbThreads();
    Eigen::setNbThreads( 1 );  // avoid oversubscription/nondeterminism from nesting Eigen's
                               // own internal parallelism inside our explicit thread split
#ifdef MOAB_HAVE_OPENMP
    const int num_threads = omp_get_max_threads();
#else
    const int num_threads = 1;
#endif
    std::vector< std::vector< Eigen::Triplet< double > > > thread_triplets( static_cast< size_t >( num_threads ) );
    std::vector< ColumnStats > column_stats( static_cast< size_t >( num_source_edges ) );
    std::vector< int > edge_cell_a, edge_cell_b;
    if( tau > 0.0 ) build_edge_cell_lists( incidence.A, edge_cell_a, edge_cell_b );
    std::atomic< bool > had_error{ false };
    std::atomic< long long > first_bad_column{ -1 };
#pragma omp parallel
    {
#ifdef MOAB_HAVE_OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        std::vector< Eigen::Triplet< double > >& local = thread_triplets[static_cast< size_t >( tid )];
        ColumnWorkspace ws( num_cells, num_target_edges );
        TruncationWorkspace tws( num_cells, num_target_edges );
#pragma omp for schedule( static )
        for( Eigen::Index column = 0; column < num_source_edges; ++column )
        {
            if( had_error ) continue;
            // Scatter g_j and b_j into the dense work vectors (zeroed again at the end).
            for( Eigen::SparseMatrix< double >::InnerIterator it( raw_col, column ); it; ++it )
                ws.g( it.row() ) = it.value();
            for( Eigen::SparseMatrix< double >::InnerIterator it( div_col, column ); it; ++it )
                ws.b( it.row() ) = it.value();

            // Project onto range(A A^T) per component: closed components are mean-centered,
            // open ones are left alone (their block is nonsingular and takes any RHS, and
            // centering them would turn a self-map's identity column into a global
            // correction). centering_offset is the constant that centering added to cells
            // outside the stored support, which the truncation path accounts for.
            double centering_offset  = 0.0;
            double singular_residual = 0.0;
            if( MB_SUCCESS != project_singular_component_compatibility( ws.b, schur,
                                                                        options.apply_closed_sphere_projection,
                                                                        singular_residual, centering_offset ) )
            {
                had_error        = true;
                first_bad_column = column;
                continue;
            }

            ws.r = incidence.A * ws.g - ws.b;
            if( MB_SUCCESS != schur.solve( ws.r, ws.lambda, /*min_norm=*/false ) )
            {
                had_error        = true;
                first_bad_column = column;
                continue;
            }
            ws.w = ws.g - incidence.A.transpose() * ws.lambda;

            ColumnStats& stats  = column_stats[static_cast< size_t >( column )];
            stats.compatibility = singular_residual;
            const double g_norm = ws.g.norm();
            stats.projection    = g_norm > 0.0 ? ( ws.w - ws.g ).norm() / g_norm : 0.0;
            if( tau == 0.0 )
                emit_lossless_column( incidence.A, ws.w, ws.b, static_cast< int >( column ), local, stats );
            else if( MB_SUCCESS != truncate_and_reproject_column( incidence.A, edge_cell_a, edge_cell_b, ws.w, ws.b,
                                                                   div_col, column, tau,
                                                                   options.closed_sphere_tolerance, centering_offset,
                                                                   tws, local, stats ) )
            {
                had_error        = true;
                first_bad_column = column;
                continue;
            }

            // Restore the dense work vectors to zero without an O(n) sweep where possible.
            for( Eigen::SparseMatrix< double >::InnerIterator it( raw_col, column ); it; ++it ) ws.g( it.row() ) = 0.0;
            if( options.apply_closed_sphere_projection )
                ws.b.setZero();  // mean-centering touched every cell
            else
                for( Eigen::SparseMatrix< double >::InnerIterator it( div_col, column ); it; ++it )
                    ws.b( it.row() ) = 0.0;
        }
    }
    Eigen::setNbThreads( saved_eigen_threads );
    if( had_error )
        MB_CHK_SET_ERR( MB_FAILURE, "Failed to correct source-edge column " << first_bad_column.load() );

    size_t total_triplets = 0;
    for( size_t t = 0; t < thread_triplets.size(); ++t ) total_triplets += thread_triplets[t].size();
    if( total_triplets > static_cast< size_t >( std::numeric_limits< int >::max() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Conforming map has " << total_triplets
                                                           << " entries, beyond the 32-bit index limit; raise "
                                                              "ConformingMapOptions::relative_truncation_tolerance" );
    std::vector< Eigen::Triplet< double > > triplets;
    triplets.reserve( total_triplets );
    for( size_t t = 0; t < thread_triplets.size(); ++t )
        triplets.insert( triplets.end(), thread_triplets[t].begin(), thread_triplets[t].end() );

    materialized.matrix.resize( num_target_edges, num_source_edges );
    materialized.matrix.setFromTriplets( triplets.begin(), triplets.end() );
    materialized.matrix.makeCompressed();

    materialized.target_edge_gids   = raw_map.target_edge_gids;
    materialized.source_edge_gids   = raw_map.source_edge_gids;
    materialized.raw_nonzeros       = raw_nonzeros;
    materialized.corrected_nonzeros = static_cast< size_t >( materialized.matrix.nonZeros() );
    materialized.fill_ratio         = raw_nonzeros > 0 ? static_cast< double >( materialized.corrected_nonzeros ) /
                                                              static_cast< double >( raw_nonzeros )
                                                        : 0.0;
    materialized.estimated_bytes =
        static_cast< double >( materialized.corrected_nonzeros ) * ( sizeof( double ) + sizeof( int ) ) +
        static_cast< double >( num_target_edges + 1 ) * sizeof( int );
    materialized.assembly_seconds =
        std::chrono::duration< double >( std::chrono::steady_clock::now() - start_time ).count();

    // Reductions over per-column scalars, done sequentially: deterministic regardless of
    // how the columns were distributed over threads.
    ConformingMapDiagnostics& d     = materialized.diagnostics;
    d.relative_truncation_tolerance = tau;
    d.schur_factor_nonzeros         = schur.factor_nonzeros();
    d.schur_components              = schur.num_components();
    d.schur_singular_components     = schur.num_singular_components();
    d.factorization_seconds         = factorization_seconds;
    d.max_entries_per_column        = 0;
    d.min_entries_per_column        = num_source_edges > 0 ? std::numeric_limits< size_t >::max() : 0;
    d.mean_entries_per_column = d.max_truncation_drop = d.max_reprojection_correction = d.max_conservation_residual =
        d.max_compatibility_residual = d.max_projection_correction = 0.0;
    for( size_t j = 0; j < column_stats.size(); ++j )
    {
        d.max_compatibility_residual = std::max( d.max_compatibility_residual, column_stats[j].compatibility );
        d.max_entries_per_column = std::max( d.max_entries_per_column, column_stats[j].entries );
        d.min_entries_per_column = std::min( d.min_entries_per_column, column_stats[j].entries );
        d.mean_entries_per_column += static_cast< double >( column_stats[j].entries );
        d.max_truncation_drop         = std::max( d.max_truncation_drop, column_stats[j].drop );
        d.max_reprojection_correction = std::max( d.max_reprojection_correction, column_stats[j].reprojection );
        d.max_conservation_residual   = std::max( d.max_conservation_residual, column_stats[j].residual );
        d.max_projection_correction   = std::max( d.max_projection_correction, column_stats[j].projection );
    }
    if( num_source_edges > 0 ) d.mean_entries_per_column /= static_cast< double >( num_source_edges );
    d.correction_seconds = materialized.assembly_seconds - factorization_seconds;

    return MB_SUCCESS;
}

ErrorCode materialize_raw_edge_map( const RawUniqueEdgeMap& raw_map,
                                    const TargetIncidenceOperator& incidence,
                                    const Eigen::SparseMatrix< double, Eigen::RowMajor >& divergence_operator,
                                    const std::vector< int >& divergence_target_cell_gids,
                                    MaterializedConformingMap& materialized,
                                    double residual_tolerance )
{
    if( raw_map.weights.rows() != incidence.A.cols() || raw_map.weights.cols() != divergence_operator.cols() ||
        incidence.A.rows() != divergence_operator.rows() || divergence_target_cell_gids != incidence.target_cell_gids )
        MB_CHK_SET_ERR( MB_FAILURE, "Raw map, incidence operator and divergence operator do not match" );

    materialized                  = MaterializedConformingMap();
    materialized.matrix           = raw_map.weights;
    materialized.target_edge_gids = raw_map.target_edge_gids;
    materialized.source_edge_gids = raw_map.source_edge_gids;
    materialized.raw_nonzeros = materialized.corrected_nonzeros = static_cast< size_t >( raw_map.weights.nonZeros() );
    materialized.fill_ratio      = materialized.raw_nonzeros > 0 ? 1.0 : 0.0;
    materialized.estimated_bytes =
        static_cast< double >( materialized.raw_nonzeros ) * ( sizeof( double ) + sizeof( int ) ) +
        static_cast< double >( raw_map.weights.rows() + 1 ) * sizeof( int );
    materialized.assembly_seconds = 0.0;

    ConformingMapDiagnostics& d = materialized.diagnostics;
    std::vector< size_t > per_column( static_cast< size_t >( raw_map.weights.cols() ), 0 );
    for( Eigen::Index row = 0; row < raw_map.weights.outerSize(); ++row )
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( raw_map.weights, row ); it; ++it )
            ++per_column[static_cast< size_t >( it.col() )];
    if( !per_column.empty() )
    {
        d.max_entries_per_column  = *std::max_element( per_column.begin(), per_column.end() );
        d.min_entries_per_column  = *std::min_element( per_column.begin(), per_column.end() );
        d.mean_entries_per_column = static_cast< double >( materialized.raw_nonzeros ) / per_column.size();
    }

    const Eigen::SparseMatrix< double, Eigen::RowMajor > divergence = incidence.A * raw_map.weights;
    const Eigen::SparseMatrix< double, Eigen::RowMajor > residual   = divergence - divergence_operator;
    int worst_cell                                                  = 0;
    for( Eigen::Index row = 0; row < residual.outerSize(); ++row )
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( residual, row ); it; ++it )
        {
            const double size = std::isfinite( it.value() ) ? std::abs( it.value() )
                                                            : std::numeric_limits< double >::infinity();
            if( size <= d.max_conservation_residual ) continue;
            d.max_conservation_residual = size;
            worst_cell                  = incidence.target_cell_gids[static_cast< size_t >( row )];
        }
    if( d.max_conservation_residual > residual_tolerance )
        MB_CHK_SET_ERR( MB_FAILURE, "The raw map misses the divergence of target cell global ID "
                                        << worst_cell << " by " << d.max_conservation_residual << ", more than "
                                        << residual_tolerance << ", so it cannot be used without the projection" );
    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_MPI
ParallelErrorSync::ParallelErrorSync( ParallelComm* pcomm )
    : comm_( pcomm && pcomm->size() > 1 ? pcomm->comm() : MPI_COMM_NULL ), open_( comm_ != MPI_COMM_NULL ),
      failed_( false )
{
}

ParallelErrorSync::~ParallelErrorSync()
{
    if( open_ ) agree( MB_FAILURE );
}

ErrorCode ParallelErrorSync::agree( ErrorCode local )
{
    if( failed_ ) return MB_FAILURE;  // MB_CHK_SET_ERR evaluates a failing call twice
    if( comm_ == MPI_COMM_NULL ) return local;
    int failed = local != MB_SUCCESS, any = 0;
    MPI_Allreduce( &failed, &any, 1, MPI_INT, MPI_MAX, comm_ );
    if( !any ) return MB_SUCCESS;
    open_   = false;  // every rank now returns an error, so nobody waits for this one again
    failed_ = true;
    return local != MB_SUCCESS ? local : MB_FAILURE;
}

ErrorCode ParallelErrorSync::finish()
{
    const ErrorCode rval = agree( MB_SUCCESS );
    open_                = false;
    return rval;
}

ErrorCode find_source_boundary_edges( Interface* mb,
                                      ParallelComm* pcomm,
                                      EntityHandle source_set,
                                      const EdgeDofTopology& covering_topology,
                                      std::set< int >& boundary_edge_gids,
                                      const std::string& edge_id_tag_name )
{
    boundary_edge_gids.clear();
    if( !mb || !pcomm ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot find source boundary edges with a null argument" );
    ParallelErrorSync sync( pcomm );
    const int size = static_cast< int >( pcomm->size() );

    // Every rank tells the rank edge ID % size which cells of its own part are on which edge, and
    // asks it about the edges with one cell here. A question carries cell ID 0.
    std::set< std::pair< int, int > > entries;
    Tag edge_id;
    MB_CHK_SET_ERR( mb->tag_get_handle( edge_id_tag_name.c_str(), edge_id ), "Failed to get the source edge ID tag" );
    Range cells;
    MB_CHK_SET_ERR( mb->get_entities_by_dimension( source_set, 2, cells ), "Failed to get this rank's source cells" );
    for( Range::const_iterator it = cells.begin(); it != cells.end(); ++it )
    {
        int cell_gid = 0;
        MB_CHK_SET_ERR( mb->tag_get_data( mb->globalId_tag(), &( *it ), 1, &cell_gid ), "Failed to read a cell ID" );
        const EntityHandle* conn = NULL;
        int corners              = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( *it, conn, corners ), "Failed to get a source cell's vertices" );
        for( int k = 0; k < corners; ++k )
        {
            const EntityHandle ends[2] = { conn[k], conn[( k + 1 ) % corners] };
            if( ends[0] == ends[1] ) continue;  // a padded polygon repeats its last vertex
            Range edge;
            MB_CHK_SET_ERR( mb->get_adjacencies( ends, 2, 1, false, edge ), "Failed to get a source cell's edges" );
            if( edge.empty() )
                MB_CHK_SET_ERR( MB_FAILURE,
                                "Source cell global ID " << cell_gid << " has no explicit edge on side " << k );
            int edge_gid = 0;
            MB_CHK_SET_ERR( mb->tag_get_data( edge_id, &edge.front(), 1, &edge_gid ), "Failed to read an edge ID" );
            if( cell_gid <= 0 || edge_gid <= 0 )
                MB_CHK_SET_ERR( MB_FAILURE, "A source cell or edge has a missing or nonpositive global ID" );
            entries.insert( std::make_pair( edge_gid, cell_gid ) );
        }
    }
    std::map< int, int > local_cells;
    const std::vector< CellEdgeIncidence >& incidences = covering_topology.incidences();
    for( size_t i = 0; i < incidences.size(); ++i ) ++local_cells[incidences[i].edge_global_id];
    for( std::map< int, int >::const_iterator it = local_cells.begin(); it != local_cells.end(); ++it )
        if( it->second == 1 ) entries.insert( std::make_pair( it->first, 0 ) );

    TupleList tuples;
    tuples.initialize( 3, 0, 0, 0, static_cast< uint >( entries.size() + 1 ) );
    tuples.enableWriteAccess();
    for( std::set< std::pair< int, int > >::const_iterator it = entries.begin(); it != entries.end(); ++it )
    {
        const uint n          = tuples.get_n();
        tuples.vi_wr[3 * n]     = it->first % size;
        tuples.vi_wr[3 * n + 1] = it->first;
        tuples.vi_wr[3 * n + 2] = it->second;
        tuples.inc_n();
    }
    MB_CHK_SET_ERR( sync.agree( MB_SUCCESS ), "Another rank failed to list the cells on its source edges" );
    ErrorCode rval = pcomm->proc_config().crystal_router()->gs_transfer( 1, tuples, 0 );
    MB_CHK_SET_ERR( rval, "Failed to send the cells on the source edges" );

    std::map< int, std::set< int > > cells_on_edge;
    std::vector< std::pair< int, int > > questions;  // rank, edge ID
    for( uint n = 0; n < tuples.get_n(); ++n )
        if( tuples.vi_rd[3 * n + 2] > 0 )
            cells_on_edge[tuples.vi_rd[3 * n + 1]].insert( tuples.vi_rd[3 * n + 2] );
        else
            questions.push_back( std::make_pair( tuples.vi_rd[3 * n], tuples.vi_rd[3 * n + 1] ) );
    TupleList answers;
    answers.initialize( 3, 0, 0, 0, static_cast< uint >( questions.size() + 1 ) );
    answers.enableWriteAccess();
    for( size_t i = 0; i < questions.size(); ++i )
    {
        answers.vi_wr[3 * i]     = questions[i].first;
        answers.vi_wr[3 * i + 1] = questions[i].second;
        answers.vi_wr[3 * i + 2] = static_cast< int >( cells_on_edge[questions[i].second].size() );
        answers.inc_n();
    }
    MB_CHK_SET_ERR( sync.agree( MB_SUCCESS ), "Another rank failed to count the cells on the source edges" );
    rval = pcomm->proc_config().crystal_router()->gs_transfer( 1, answers, 0 );
    MB_CHK_SET_ERR( rval, "Failed to return the number of cells on the source edges" );
    for( uint n = 0; n < answers.get_n(); ++n )
    {
        const int count = answers.vi_rd[3 * n + 2];
        if( count < 1 || count > 2 )
            MB_CHK_SET_ERR( MB_FAILURE, "Covering edge global ID " << answers.vi_rd[3 * n + 1] << " has " << count
                                                                   << " cells in the source mesh, not 1 or 2" );
        if( count == 1 ) boundary_edge_gids.insert( answers.vi_rd[3 * n + 1] );
    }
    MB_CHK_SET_ERR( sync.finish(), "Another rank failed to find its source boundary edges" );
    return MB_SUCCESS;
}

ErrorCode check_shared_target_rows( ParallelComm* pcomm,
                                    const EdgeDofTopology& target_topology,
                                    const RawUniqueEdgeMap& map )
{
    if( !pcomm ) MB_CHK_SET_ERR( MB_FAILURE, "Cannot check shared rows with a null ParallelComm" );
    ParallelErrorSync sync( pcomm );
    const std::vector< EdgeDof >& edges = target_topology.edges();
    if( map.weights.rows() != static_cast< Eigen::Index >( edges.size() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "Raw map rows and target edges do not match" );
    std::map< int, int > local_cells;
    const std::vector< CellEdgeIncidence >& incidences = target_topology.incidences();
    for( size_t i = 0; i < incidences.size(); ++i ) ++local_cells[incidences[i].edge_global_id];

    TupleList tuples;
    tuples.initialize( 2, 0, 1, 0, static_cast< uint >( edges.size() + 1 ) );
    tuples.enableWriteAccess();
    for( size_t i = 0; i < edges.size(); ++i )
    {
        if( local_cells[edges[i].global_id] != 1 ) continue;
        // FNV 1a hash over the row's source edge IDs and the bits of its weights and fraction.
        unsigned long long hash = 1469598103934665603ULL;
        const auto mix          = [&hash]( const void* data, size_t bytes ) {
            for( size_t b = 0; b < bytes; ++b )
                hash = ( hash ^ static_cast< const unsigned char* >( data )[b] ) * 1099511628211ULL;
        };
        mix( &map.target_edge_fractions[i], sizeof( double ) );
        const Eigen::Index row = static_cast< Eigen::Index >( i );
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( map.weights, row ); it; ++it )
        {
            const double weight = it.value();
            mix( &map.source_edge_gids[static_cast< size_t >( it.col() )], sizeof( int ) );
            mix( &weight, sizeof( double ) );
        }
        const uint n            = tuples.get_n();
        tuples.vi_wr[2 * n]     = edges[i].global_id % static_cast< int >( pcomm->size() );
        tuples.vi_wr[2 * n + 1] = edges[i].global_id;
        tuples.vul_wr[n]        = static_cast< Ulong >( hash );
        tuples.inc_n();
    }
    MB_CHK_SET_ERR( sync.agree( MB_SUCCESS ), "Another rank failed to list its shared rows" );
    const ErrorCode rval = pcomm->proc_config().crystal_router()->gs_transfer( 1, tuples, 0 );
    MB_CHK_SET_ERR( rval, "Failed to send the shared rows' hashes" );
    std::map< int, Ulong > first;
    for( uint n = 0; n < tuples.get_n(); ++n )
        if( first.insert( std::make_pair( tuples.vi_rd[2 * n + 1], tuples.vul_rd[n] ) ).first->second !=
            tuples.vul_rd[n] )
            MB_CHK_SET_ERR( MB_FAILURE, "The ranks that share target edge global ID "
                                            << tuples.vi_rd[2 * n + 1]
                                            << " have different rows for it. Build the covering mesh with "
                                               "nb_ghost_layers >= 1" );
    MB_CHK_SET_ERR( sync.finish(), "Another rank found different rows for a shared target edge" );
    return MB_SUCCESS;
}

ErrorCode validate_shared_edge_global_ids( Interface* mb, ParallelComm* pcomm, const EdgeDofTopology& topology )
{
    if( !mb || !pcomm )
        MB_CHK_SET_ERR( MB_FAILURE, "Cannot validate shared edge IDs with a null interface or ParallelComm" );
    const std::vector< EdgeDof >& edges = topology.edges();

    TupleList send;
    send.initialize( 2, 0, 1, 0, static_cast< uint >( edges.size() ) );
    send.enableWriteAccess();
    for( size_t i = 0; i < edges.size(); ++i )
    {
        int sharing_procs[MAX_SHARING_PROCS];
        EntityHandle sharing_handles[MAX_SHARING_PROCS];
        unsigned char pstat     = 0;
        unsigned int num_shared = 0;
        MB_CHK_SET_ERR( pcomm->get_sharing_data( edges[i].edge, sharing_procs, sharing_handles, pstat, num_shared ),
                        "Failed to get sharing data for edge " << edges[i].global_id );
        for( unsigned int p = 0; p < num_shared; ++p )
        {
            if( sharing_procs[p] == static_cast< int >( pcomm->rank() ) ) continue;
            const uint n          = send.get_n();
            send.vi_wr[2 * n]     = sharing_procs[p];
            send.vi_wr[2 * n + 1] = edges[i].global_id;
            send.vul_wr[n]        = sharing_handles[p];
            send.inc_n();
        }
    }
    MB_CHK_SET_ERR( pcomm->proc_config().crystal_router()->gs_transfer( 1, send, 0 ),
                    "Failed to route shared edge global IDs for validation" );

    std::map< EntityHandle, int > local_gid_by_handle;
    for( size_t i = 0; i < edges.size(); ++i ) local_gid_by_handle[edges[i].edge] = edges[i].global_id;

    for( uint n = 0; n < send.get_n(); ++n )
    {
        const EntityHandle local_edge = send.vul_rd[n];
        const int remote_gid          = send.vi_rd[2 * n + 1];
        const std::map< EntityHandle, int >::const_iterator found = local_gid_by_handle.find( local_edge );
        if( found == local_gid_by_handle.end() )
            MB_CHK_SET_ERR( MB_FAILURE, "Received shared-edge validation for an unrecognized local edge handle" );
        if( found->second != remote_gid )
            MB_CHK_SET_ERR( MB_FAILURE, "Shared edge global ID mismatch: local "
                                            << found->second << " vs remote " << remote_gid );
    }
    return MB_SUCCESS;
}

ErrorCode route_and_deduplicate_edge_map( Interface* mb,
                                          ParallelComm* pcomm,
                                          const EdgeDofTopology& target_topology,
                                          RawUniqueEdgeMap& map,
                                          double tolerance )
{
    if( !mb || !pcomm )
        MB_CHK_SET_ERR( MB_FAILURE, "Cannot route edge map contributions with a null interface or ParallelComm" );
    const std::vector< EdgeDof >& target_edges = target_topology.edges();
    if( target_edges.size() != map.target_edge_gids.size() )
        MB_CHK_SET_ERR( MB_FAILURE, "Target topology does not match the row space of the raw edge map" );

    std::map< int, EntityHandle > edge_by_gid;
    for( size_t i = 0; i < target_edges.size(); ++i ) edge_by_gid[target_edges[i].global_id] = target_edges[i].edge;

    const int my_rank = static_cast< int >( pcomm->rank() );
    std::vector< int > owner( map.target_edge_gids.size(), my_rank );
    for( size_t row = 0; row < map.target_edge_gids.size(); ++row )
    {
        const std::map< int, EntityHandle >::const_iterator found = edge_by_gid.find( map.target_edge_gids[row] );
        if( found == edge_by_gid.end() )
            MB_CHK_SET_ERR( MB_FAILURE, "Raw edge map row references an unknown target edge global ID" );
        MB_CHK_SET_ERR( pcomm->get_owner( found->second, owner[row] ),
                        "Failed to resolve owner for target edge " << map.target_edge_gids[row] );
    }

    TupleList send;
    send.initialize( 3, 0, 0, 1, static_cast< uint >( std::max< Eigen::Index >( map.weights.nonZeros(), 1 ) ) );
    send.enableWriteAccess();
    for( Eigen::Index row = 0; row < map.weights.rows(); ++row )
    {
        if( owner[static_cast< size_t >( row )] == my_rank ) continue;
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( map.weights, row ); it; ++it )
        {
            const uint n          = send.get_n();
            send.vi_wr[3 * n]     = owner[static_cast< size_t >( row )];
            send.vi_wr[3 * n + 1] = map.target_edge_gids[static_cast< size_t >( row )];
            send.vi_wr[3 * n + 2] = map.source_edge_gids[static_cast< size_t >( it.col() )];
            send.vr_wr[n]         = it.value();
            send.inc_n();
        }
    }
    MB_CHK_SET_ERR( pcomm->proc_config().crystal_router()->gs_transfer( 1, send, 0 ),
                    "Failed to route raw edge map contributions to target-edge owners" );

    std::map< int, size_t > row_by_gid;
    for( size_t row = 0; row < map.target_edge_gids.size(); ++row ) row_by_gid[map.target_edge_gids[row]] = row;
    std::map< int, size_t > col_by_gid;
    for( size_t col = 0; col < map.source_edge_gids.size(); ++col ) col_by_gid[map.source_edge_gids[col]] = col;

    for( uint n = 0; n < send.get_n(); ++n )
    {
        const int target_gid = send.vi_rd[3 * n + 1];
        const int source_gid = send.vi_rd[3 * n + 2];
        const double value   = send.vr_rd[n];

        const std::map< int, size_t >::const_iterator row_it = row_by_gid.find( target_gid );
        if( row_it == row_by_gid.end() )
            MB_CHK_SET_ERR( MB_FAILURE,
                            "Received a routed contribution for an unknown target edge " << target_gid );
        if( owner[row_it->second] != my_rank )
            MB_CHK_SET_ERR( MB_FAILURE,
                            "Received a routed contribution for target edge " << target_gid << " that this rank does not own" );
        const std::map< int, size_t >::const_iterator col_it = col_by_gid.find( source_gid );
        if( col_it == col_by_gid.end() )
            MB_CHK_SET_ERR( MB_FAILURE,
                            "Received a routed contribution for an unknown source edge " << source_gid );

        const double local_value = map.weights.coeff( static_cast< Eigen::Index >( row_it->second ),
                                                       static_cast< Eigen::Index >( col_it->second ) );
        if( std::abs( local_value - value ) > tolerance )
            MB_CHK_SET_ERR( MB_FAILURE, "Routed edge map contribution disagrees with the owner's own computation "
                                            << "for target edge " << target_gid << ", source edge " << source_gid
                                            << ": " << local_value << " vs " << value );
    }

    std::vector< Eigen::Triplet< double > > kept_triplets;
    std::vector< int > kept_target_gids;
    for( Eigen::Index row = 0; row < map.weights.rows(); ++row )
    {
        if( owner[static_cast< size_t >( row )] != my_rank ) continue;
        const Eigen::Index new_row = static_cast< Eigen::Index >( kept_target_gids.size() );
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( map.weights, row ); it; ++it )
            kept_triplets.push_back( Eigen::Triplet< double >( new_row, it.col(), it.value() ) );
        kept_target_gids.push_back( map.target_edge_gids[static_cast< size_t >( row )] );
    }
    map.target_edge_gids.swap( kept_target_gids );
    map.weights.resize( static_cast< Eigen::Index >( map.target_edge_gids.size() ),
                        static_cast< Eigen::Index >( map.source_edge_gids.size() ) );
    map.weights.setFromTriplets( kept_triplets.begin(), kept_triplets.end() );
    map.weights.makeCompressed();
    return MB_SUCCESS;
}
#endif
#endif

}  // namespace moab
