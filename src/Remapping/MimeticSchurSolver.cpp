/** \file MimeticSchurSolver.cpp
 * GraphLaplacianSolver: factorize-once sparse solver for K = A A^T with per-component
 * nullspace detection, deflation and pinning (see MimeticEdgeMap.hpp).
 */
#include "moab/Remapping/MimeticEdgeMap.hpp"
#include "moab/ErrorHandler.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <vector>

namespace moab
{

GraphLaplacianSolver::GraphLaplacianSolver()
    : size_( 0 ), factor_nonzeros_( 0 ), num_components_( 0 ), num_singular_components_( 0 ),
      factorization_seconds_( 0.0 ), K_inf_norm_( 0.0 ), factorized_( false )
{
}

namespace
{
int find_root( std::vector< int >& parent, int i )
{
    while( parent[i] != i )
    {
        parent[i] = parent[parent[i]];
        i         = parent[i];
    }
    return i;
}
}  // namespace

ErrorCode GraphLaplacianSolver::factorize( const Eigen::SparseMatrix< double, Eigen::RowMajor >& A )
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    factorized_                                       = false;
    const Eigen::Index n                              = A.rows();
    const Eigen::Index m                              = A.cols();
    if( n > static_cast< Eigen::Index >( std::numeric_limits< int >::max() ) )
        MB_CHK_SET_ERR( MB_FAILURE, "GraphLaplacianSolver: more cells than a 32-bit index supports" );
    size_ = n;

    // Incident cells per edge (at most two), and union-find over cells joined by an edge.
    std::vector< int > edge_cell_a( static_cast< size_t >( m ), -1 ), edge_cell_b( static_cast< size_t >( m ), -1 );
    std::vector< int > parent( static_cast< size_t >( n ) );
    for( Eigen::Index c = 0; c < n; ++c ) parent[static_cast< size_t >( c )] = static_cast< int >( c );
    for( Eigen::Index c = 0; c < n; ++c )
        for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( A, c ); it; ++it )
        {
            if( it.value() != 1.0 && it.value() != -1.0 )
                MB_CHK_SET_ERR( MB_FAILURE, "GraphLaplacianSolver: incidence entry at cell "
                                                << c << ", edge " << it.col() << " is not +-1" );
            const size_t e = static_cast< size_t >( it.col() );
            if( edge_cell_a[e] < 0 )
                edge_cell_a[e] = static_cast< int >( c );
            else if( edge_cell_b[e] < 0 )
            {
                edge_cell_b[e] = static_cast< int >( c );
                const int ra = find_root( parent, edge_cell_a[e] ), rb = find_root( parent, edge_cell_b[e] );
                if( ra != rb ) parent[static_cast< size_t >( std::max( ra, rb ) )] = std::min( ra, rb );
            }
            else
                MB_CHK_SET_ERR( MB_FAILURE,
                                "GraphLaplacianSolver: edge " << it.col() << " is incident to more than two cells" );
        }

    // Component ids in order of first appearance (deterministic).
    component_of_cell_.assign( static_cast< size_t >( n ), -1 );
    std::vector< int > root_to_component( static_cast< size_t >( n ), -1 );
    num_components_ = 0;
    for( Eigen::Index c = 0; c < n; ++c )
    {
        const size_t root = static_cast< size_t >( find_root( parent, static_cast< int >( c ) ) );
        if( root_to_component[root] < 0 ) root_to_component[root] = num_components_++;
        component_of_cell_[static_cast< size_t >( c )] = root_to_component[root];
    }
    component_size_.assign( static_cast< size_t >( num_components_ ), 0 );
    for( Eigen::Index c = 0; c < n; ++c )
        ++component_size_[static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] )];

    // v = A^T 1 classifies every component exactly (integer entries).
    const Eigen::VectorXd v = A.transpose() * Eigen::VectorXd::Ones( n );
    component_is_singular_.assign( static_cast< size_t >( num_components_ ), 1 );
    for( Eigen::Index e = 0; e < m; ++e )
    {
        const double ve = std::fabs( v( e ) );
        if( ve == 2.0 )
            MB_CHK_SET_ERR( MB_FAILURE, "GraphLaplacianSolver: edge "
                                            << e << " is traversed in the same direction by both of its cells "
                                               "(inconsistent cell orientation)" );
        if( ve == 1.0 )
        {
            const int c = edge_cell_a[static_cast< size_t >( e )];
            if( c >= 0 ) component_is_singular_[static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] )] = 0;
        }
        else if( ve != 0.0 )
            MB_CHK_SET_ERR( MB_FAILURE, "GraphLaplacianSolver: unexpected A^T 1 value " << v( e ) << " at edge " << e );
    }
    pinned_cell_.assign( static_cast< size_t >( num_components_ ), -1 );
    num_singular_components_ = 0;
    for( Eigen::Index c = 0; c < n; ++c )
    {
        const size_t comp = static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] );
        if( component_is_singular_[comp] && pinned_cell_[comp] < 0 ) pinned_cell_[comp] = static_cast< int >( c );
    }
    for( int comp = 0; comp < num_components_; ++comp )
        num_singular_components_ += component_is_singular_[static_cast< size_t >( comp )];

    // K = A A^T (ColMajor), its inf-norm, then the pinned copy for factorization.
    {
        Eigen::SparseMatrix< double > product = A * A.transpose();
        K_                                    = product.pruned();
    }
    K_inf_norm_ = 0.0;
    {
        Eigen::VectorXd row_abs_sum = Eigen::VectorXd::Zero( n );
        for( int k = 0; k < K_.outerSize(); ++k )
            for( Eigen::SparseMatrix< double >::InnerIterator it( K_, k ); it; ++it )
                row_abs_sum( it.row() ) += std::fabs( it.value() );
        if( n > 0 ) K_inf_norm_ = row_abs_sum.maxCoeff();
    }
    Eigen::SparseMatrix< double > Kp = K_;
    std::vector< char > is_pinned( static_cast< size_t >( n ), 0 );
    for( int comp = 0; comp < num_components_; ++comp )
        if( pinned_cell_[static_cast< size_t >( comp )] >= 0 )
            is_pinned[static_cast< size_t >( pinned_cell_[static_cast< size_t >( comp )] )] = 1;
    for( int k = 0; k < Kp.outerSize(); ++k )
        for( Eigen::SparseMatrix< double >::InnerIterator it( Kp, k ); it; ++it )
            if( is_pinned[static_cast< size_t >( it.row() )] || is_pinned[static_cast< size_t >( it.col() )] )
                it.valueRef() = ( it.row() == it.col() ) ? 1.0 : 0.0;
    Kp.prune( 0.0 );

    ldlt_.compute( Kp );
    if( ldlt_.info() != Eigen::Success )
        MB_CHK_SET_ERR( MB_FAILURE,
                        "GraphLaplacianSolver: sparse LDLT factorization failed (info=" << ldlt_.info() << ")" );
    factor_nonzeros_       = static_cast< size_t >( ldlt_.matrixL().nestedExpression().nonZeros() );
    factorization_seconds_ = std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
    factorized_            = true;
    return MB_SUCCESS;
}

ErrorCode GraphLaplacianSolver::solve( const Eigen::VectorXd& r, Eigen::VectorXd& x, bool min_norm ) const
{
    if( !factorized_ ) MB_CHK_SET_ERR( MB_FAILURE, "GraphLaplacianSolver::solve called before factorize" );
    if( r.size() != size_ )
        MB_CHK_SET_ERR( MB_FAILURE, "GraphLaplacianSolver: right-hand side size " << r.size() << " != " << size_ );
    if( size_ == 0 )
    {
        x.resize( 0 );
        return MB_SUCCESS;
    }

    // Deflate on singular components, zero the pinned rows.
    Eigen::VectorXd rd = r;
    std::vector< double > comp_sum( static_cast< size_t >( num_components_ ), 0.0 );
    for( Eigen::Index c = 0; c < size_; ++c )
        comp_sum[static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] )] += r( c );
    for( Eigen::Index c = 0; c < size_; ++c )
    {
        const size_t comp = static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] );
        if( component_is_singular_[comp] ) rd( c ) -= comp_sum[comp] / component_size_[comp];
    }
    Eigen::VectorXd rp = rd;
    for( int comp = 0; comp < num_components_; ++comp )
        if( pinned_cell_[static_cast< size_t >( comp )] >= 0 ) rp( pinned_cell_[static_cast< size_t >( comp )] ) = 0.0;

    x = ldlt_.solve( rp );

    // Backward-error residual guard against the UNPINNED K and the deflated RHS.
    const double residual = ( K_ * x - rd ).cwiseAbs().maxCoeff();
    const double scale    = K_inf_norm_ * x.cwiseAbs().maxCoeff() + rd.cwiseAbs().maxCoeff();
    if( residual > 1.0e-10 * scale )
        MB_CHK_SET_ERR( MB_FAILURE,
                        "GraphLaplacianSolver: solve residual " << residual << " exceeds 1e-10 * " << scale );

    if( min_norm )
    {
        std::fill( comp_sum.begin(), comp_sum.end(), 0.0 );
        for( Eigen::Index c = 0; c < size_; ++c )
            comp_sum[static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] )] += x( c );
        for( Eigen::Index c = 0; c < size_; ++c )
        {
            const size_t comp = static_cast< size_t >( component_of_cell_[static_cast< size_t >( c )] );
            if( component_is_singular_[comp] ) x( c ) -= comp_sum[comp] / component_size_[comp];
        }
    }
    return MB_SUCCESS;
}

}  // namespace moab
#endif  // MOAB_HAVE_EIGEN3
