/*
 * =====================================================================================
 *
 *       Filename:  ApplyWeights.cpp
 *
 *    Description:  Kernels to apply the sparse-matrix onto a dense vector using various
 *                  optimized implementation algorithms. Internally, we store the maps
 *                  using Eigen3 datastructures, but for bit-for-bit reproducibility,
 *                  we also have some alternatives to experiment.
 *
 *       Revision:  none
 *
 * =====================================================================================
 */

#include "moab/Remapping/TempestOnlineMap.hpp"

#include <algorithm>
#include <climits>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// ** Kahan Summation Algorithm for improved numerical accuracy **
struct KahanSum
{
    double sum        = 0.0;
    double correction = 0.0;

    void add( double value )
    {
        double y   = value - correction;  // Correct the input
        double t   = sum + y;             // Perform the sum
        correction = ( t - sum ) - y;     // Update correction
        sum        = t;                   // Store the new sum
    }

    double result() const
    {
        return sum;
    }
};

///////////////////////////////////////////////////////////////////////////////


// Pairwise summation helper function
inline double pairwiseSum( const std::set< double >& sorted )
{
    if( sorted.empty() ) return 0.0;
    if( sorted.size() == 1 ) return *sorted.begin();

    // Accumulate pairwise to minimize rounding error
    double sum = 0.0;
    for( double val : sorted )
        sum += val;
    return sum;
}

// Pairwise summation helper function
inline double pairwiseKahanSum( const std::set< double >& sorted )
{
    if( sorted.empty() ) return 0.0;
    if( sorted.size() == 1 ) return *sorted.begin();

    // Accumulate pairwise to minimize rounding error
    // Apply pairwise summation with Kahan correction
    KahanSum kahan;
    for( double val : sorted )
        kahan.add( val );
    return kahan.result();
}

// Sparse matrix-vector multiplication using pairwise summation
inline void deterministicSparseMatVecMul( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                          const typename moab::TempestOnlineMap::WeightColVector& x,
                                          typename moab::TempestOnlineMap::WeightRowVector& result )
{
    constexpr bool useKahanSum    = false;
    constexpr bool usePairwiseSum = false;

    result.setZero();  // Ensure no uninitialized memory issues

    // Iterate row-wise to enforce a fixed summation order
    for( int row = 0; row < A.outerSize(); ++row )
    {
        std::set< double > accumulators;
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            // accumulators contains the sorted values of the product: A(row, col) * x(col)
            accumulators.insert( it.value() * x( it.col() ) );
        }
        if( usePairwiseSum ) result( row ) = pairwiseSum( accumulators );
        if( useKahanSum ) result( row ) = pairwiseKahanSum( accumulators );

        if( !usePairwiseSum && !useKahanSum )
        {
            double sum = 0.0;
            for( double val : accumulators )
                sum += val;
            result( row ) = sum;
        }
    }
}

//
// Perform a deterministic sparse matrix-vector multiplication
inline void deterministicSparseMatVecMulKahan( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                               const typename moab::TempestOnlineMap::WeightColVector& x,
                                               typename moab::TempestOnlineMap::WeightRowVector& result )
{
    result.setZero();  // Ensure no uninitialized memory issues

    // Iterate row-wise to enforce a fixed summation order
    for( int row = 0; row < A.outerSize(); ++row )
    {
        KahanSum kahan;
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            double product = it.value() * x( it.col() );  // Compute product
            kahan.add( product );
        }

        result( row ) = kahan.result();
    }
}

// Perform a deterministic sparse matrix-vector multiplication
inline void deterministicSparseMatVecMulClean( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                               const typename moab::TempestOnlineMap::WeightColVector& x,
                                               typename moab::TempestOnlineMap::WeightRowVector& result )
{
    result.setZero();  // Ensure no uninitialized memory issues

    // Iterate row-wise to enforce a fixed summation order
    for( int row = 0; row < A.outerSize(); ++row )
    {
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            const double product = it.value() * x( it.col() );  // Compute product
            result( it.row() ) += product;
        }
    }
}

inline void deterministicSparseMatVecMulNative( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                                const typename moab::TempestOnlineMap::WeightColVector& x,
                                                typename moab::TempestOnlineMap::WeightRowVector& result )
{
    result = A * x;  // Perform the matrix-vector multiplication using Eigen3
}

// Deterministic sparse matrix-vector multiplication with A^T * x using pairwise summation
inline void deterministicSparseMatTransposeVecMul( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                                   const typename moab::TempestOnlineMap::WeightRowVector& x,
                                                   typename moab::TempestOnlineMap::WeightColVector& result )
{
    result.setZero();  // Ensure no uninitialized memory issues

    // Temporary storage for pairwise summation
    std::vector< std::set< double > > accumulators( A.cols() );

    // Iterate over A row-wise, but accumulate into result as if computing A^T * x
    for( int row = 0; row < A.outerSize(); ++row )
    {
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            accumulators[it.col()].insert( it.value() * x( row ) );
        }
    }

    // Compute final sum using pairwise summation for each entry
    for( int col = 0; col < A.cols(); ++col )
    {
        // result( col ) = pairwiseSum( accumulators[col] );
        result( col ) = pairwiseKahanSum( accumulators[col] );
    }
}

// Perform a deterministic sparse matrix-vector multiplication
inline void deterministicSparseMatTransposeVecMulClean( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                                        const typename moab::TempestOnlineMap::WeightRowVector& x,
                                                        typename moab::TempestOnlineMap::WeightColVector& result )
{
    result.setZero();  // Ensure no uninitialized memory issues

    // Iterate over A row-wise, but accumulate into result as if computing A^T * x
    for( int row = 0; row < A.outerSize(); ++row )
    {
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            const double product = it.value() * x( row );  // Compute product
            result( it.col() ) += product;                 // Accumulate contributions to the corresponding row in A^T
        }
    }
}

// Perform a deterministic sparse matrix-vector multiplication
inline void deterministicSparseMatTransposeVecMulNative( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                                         const typename moab::TempestOnlineMap::WeightRowVector& x,
                                                         typename moab::TempestOnlineMap::WeightColVector& result )
{
    result = A.adjoint() * x;  // Perform the adjoint.matrix-vector multiplication using Eigen3
}
///////////////////////////////////////////////////////////////////////////////

// Row-by-row product of a CSR plan, whose entries are already in the order they must be summed,
// with nc right-hand sides stored row-major (X is ncols x nc, Y is nrows x nc). Each column is
// summed in exactly the same order, with the same operations, as a single right-hand side, so
// column c of a multi-column apply is bitwise equal to applying the map to that column alone.
// The single-vector apply below goes through this kernel too (nc = 1), so both paths share code.
static void deterministicSparseMatMultiVecMulSorted( const std::vector< int >& rowPtr,
                                                     const std::vector< int >& col,
                                                     const std::vector< double >& val,
                                                     const double* X,
                                                     double* Y,
                                                     const int nc )
{
    const int nrows = (int)rowPtr.size() - 1;
    for( int r = 0; r < nrows; ++r )
    {
        double* y = Y + (size_t)r * nc;
        for( int c = 0; c < nc; ++c )
            y[c] = 0.0;
        for( int k = rowPtr[r]; k < rowPtr[r + 1]; ++k )
        {
            const double a = val[k];
            const double* x = X + (size_t)col[k] * nc;
            for( int c = 0; c < nc; ++c )
            {
                const double p = a * x[c];  // rounded product, then the sum: no fused multiply-add
                y[c] += p;
            }
        }
    }
}

// Row-by-row product from a CSR plan whose entries are already in the order they must be summed.
inline void deterministicSparseMatVecMulSorted( const std::vector< int >& rowPtr,
                                                const std::vector< int >& col,
                                                const std::vector< double >& val,
                                                const typename moab::TempestOnlineMap::WeightColVector& x,
                                                typename moab::TempestOnlineMap::WeightRowVector& result )
{
    deterministicSparseMatMultiVecMulSorted( rowPtr, col, val, x.data(), result.data(), 1 );
}

// A^T * X for nc right-hand sides stored row-major, accumulating in the same order as
// deterministicSparseMatTransposeVecMulClean (rows of A in storage order) for every column.
static void deterministicSparseMatTransposeMultiVecMulClean( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                                             const double* X,
                                                             double* Y,
                                                             const int ncolsA,
                                                             const int nc )
{
    std::fill( Y, Y + (size_t)ncolsA * nc, 0.0 );
    for( int row = 0; row < A.outerSize(); ++row )
    {
        const double* x = X + (size_t)row * nc;
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            const double v = it.value();
            double* y      = Y + (size_t)it.col() * nc;
            for( int c = 0; c < nc; ++c )
            {
                const double p = v * x[c];  // rounded product, then the sum: no fused multiply-add
                y[c] += p;
            }
        }
    }
}

///////////////////////////////////////////////////////////////////////////////

void moab::TempestOnlineMap::BuildApplyPlan()
{
    // One entry list per row, ordered by the GLOBAL id of the column (col_gdofmap), not by the
    // local column index. Local column numbering follows the coverage: it differs between
    // decompositions, and columns appended by the cross-rank row assembly sit at the end. Two
    // ranks holding the same row (or one rank and a serial run) sum the same terms in the same
    // order and get the same bits. Entries whose column has no global id (there are none for a
    // well-formed map) sort after the others, by local index.
    const int nrows = (int)m_weightMatrix.rows();
    m_applyRowPtr.assign( nrows + 1, 0 );
    m_applyCol.clear();
    m_applyVal.clear();
    m_applyCol.reserve( m_weightMatrix.nonZeros() );
    m_applyVal.reserve( m_weightMatrix.nonZeros() );
    std::vector< std::tuple< long, int, double > > row;  // (sort key, local col, value)
    for( int r = 0; r < nrows; ++r )
    {
        row.clear();
        for( WeightMatrix::InnerIterator it( m_weightMatrix, r ); it; ++it )
        {
            const int c    = (int)it.col();
            const long key = ( c < (int)col_gdofmap.size() && col_gdofmap[c] != UINT_MAX )
                                 ? (long)col_gdofmap[c]
                                 : (long)UINT_MAX + 1L + c;
            row.emplace_back( key, c, it.value() );
        }
        std::sort( row.begin(), row.end() );
        for( const auto& e : row )
        {
            m_applyCol.push_back( std::get< 1 >( e ) );
            m_applyVal.push_back( std::get< 2 >( e ) );
        }
        m_applyRowPtr[r + 1] = (int)m_applyCol.size();
    }
    m_applyPlanStale = false;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::ApplyWeights( std::vector< double >& srcVals,
                                                      std::vector< double >& tgtVals,
                                                      bool transpose )
{
    // Reset the source and target data first
    m_rowVector.setZero();
    m_colVector.setZero();

#ifdef VERBOSE
    std::stringstream sstr;
    static int callId = 0;
    callId++;
    sstr << "projection_id_" << callId << "_s_" << size << "_rk_" << rank << ".txt";
    std::ofstream output_file( sstr.str() );
#endif
    // Perform the actual projection of weights: application of weight matrix onto the source
    // solution vector

    if( transpose )
    {
        // Permute the source data first
        for( unsigned i = 0; i < srcVals.size(); ++i )
        {
            if( row_dtoc_dofmap[i] >= 0 )
                m_rowVector( row_dtoc_dofmap[i] ) = srcVals[i];  // permute and set the row (source) vector properly
        }

        // A row assembled across ranks is held by every sharer of its node; count it once, on
        // the owner, or the adjoint would add its contribution once per sharer.
        if( !m_rowOwned.empty() )
            for( size_t i = 0; i < m_rowOwned.size() && (int)i < m_rowVector.size(); ++i )
                if( !m_rowOwned[i] ) m_rowVector( i ) = 0.0;

        // Now apply the adjoint operator: m_colVector = m_weightMatrix.adjoint() * m_rowVector;
        // shares the multi-column kernel (nc = 1) so single and multi-component applies match bitwise
        deterministicSparseMatTransposeMultiVecMulClean( m_weightMatrix, m_rowVector.data(), m_colVector.data(),
                                                         (int)m_colVector.size(), 1 );
        // deterministicSparseMatTransposeVecMul( m_weightMatrix, m_rowVector, m_colVector );
        // deterministicSparseMatTransposeVecMulNative( m_weightMatrix, m_rowVector, m_colVector );

        // Permute the resulting target data back
        for( unsigned i = 0; i < tgtVals.size(); ++i )
        {
            if( col_dtoc_dofmap[i] >= 0 )
                tgtVals[i] = m_colVector( col_dtoc_dofmap[i] );  // permute and set the row (source) vector properly
        }
    }
    else
    {
#ifdef VERBOSE
        output_file << "ColVector: " << m_colVector.size() << ", SrcVals: " << srcVals.size()
                    << ", Sizes: " << m_nTotDofs_SrcCov << ", " << col_dtoc_dofmap.size() << "\n";
#endif
        for( unsigned i = 0; i < srcVals.size(); ++i )
        {
            if( col_dtoc_dofmap[i] >= 0 )
                m_colVector( col_dtoc_dofmap[i] ) = srcVals[i];  // permute and set the row (source) vector properly
#ifdef VERBOSE
            output_file << i << " " << col_gdofmap[col_dtoc_dofmap[i]] + 1 << "  " << srcVals[i] << "\n";
#endif
        }

        // Now apply the operator: m_rowVector = m_weightMatrix * m_colVector, every row summed in
        // ascending global column id (see BuildApplyPlan), so the result does not depend on how
        // the columns are numbered locally.
        if( m_applyPlanStale ) this->BuildApplyPlan();
        deterministicSparseMatVecMulSorted( m_applyRowPtr, m_applyCol, m_applyVal, m_colVector, m_rowVector );
        // deterministicSparseMatVecMulClean( m_weightMatrix, m_colVector, m_rowVector );
        // deterministicSparseMatVecMul( m_weightMatrix, m_colVector, m_rowVector );
        // deterministicSparseMatVecMulNative( m_weightMatrix, m_colVector, m_rowVector );
        // deterministicSparseMatVecMulKahan( m_weightMatrix, m_colVector, m_rowVector );

        // BfB diagnostics: the vectors this apply saw, keyed by global DoF id so files from
        // different rank counts can be compared -- "C <source gdof> <value>" for every column
        // with a value, "R <target gdof> <owned> <result>" for every row. One file per rank.
        if( const char* dumpfile = getenv( "MBTEMPEST_DUMP_APPLY" ) )
        {
            static int applyId = 0;
            std::ofstream ofs( std::string( dumpfile ) + "." + std::to_string( applyId++ ) + "." +
                               std::to_string( rank ) );
            ofs.precision( 17 );
            for( int c = 0; c < m_colVector.size(); ++c )
                if( (size_t)c < col_gdofmap.size() && col_gdofmap[c] != UINT_MAX )
                    ofs << "C " << col_gdofmap[c] << " " << m_colVector( c ) << "\n";
            for( int r = 0; r < m_rowVector.size(); ++r )
                if( (size_t)r < row_gdofmap.size() && row_gdofmap[r] != UINT_MAX )
                    ofs << "R " << row_gdofmap[r] << " " << ( this->IsRowEmitted( r ) ? 1 : 0 ) << " "
                        << m_rowVector( r ) << "\n";
        }

        // Permute the resulting target data back
#ifdef VERBOSE
        output_file << "RowVector: " << m_rowVector.size() << ", TgtVals:" << tgtVals.size()
                    << ", Sizes: " << m_nTotDofs_Dest << ", " << row_gdofmap.size() << "\n";
#endif
        for( unsigned i = 0; i < tgtVals.size(); ++i )
        {
            if( row_dtoc_dofmap[i] >= 0 )
            {
                tgtVals[i] = m_rowVector( row_dtoc_dofmap[i] );  // permute and set the row (source) vector properly
#ifdef VERBOSE
                output_file << i << " " << row_gdofmap[row_dtoc_dofmap[i]] + 1 << "  " << tgtVals[i] << "\n";
#endif
            }
        }
    }

    // if( caasType != CAAS_NONE )
    // {
    //     constexpr int nmax_caas_iterations = 5;
    //     double mismatch                    = 1.0;
    //     int caasIteration                  = 0;
    //     while( mismatch > 1e-15 &&
    //            caasIteration++ < nmax_caas_iterations )  // iterate until convergence or a maximum of 5 iterations
    //     {
    //         std::pair< double, double > mDefect = this->ApplyCAASLimiting( srcVals, tgtVals, caasType );
    //         if( m_remapper->verbose )
    //             printf( "Rank %d: -- Iteration: %d, Net original mass defect: %3.4e, mass defect post-CAAS: %3.4e\n",
    //                     m_remapper->rank, caasIteration, mDefect.first, mDefect.second );
    //         mismatch = mDefect.second;
    //     }
    // }

#ifdef VERBOSE
    output_file.flush();  // required here
    output_file.close();
#endif

    // All done with matvec application
    return moab::MB_SUCCESS;
}


///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::ApplyWeightsMulti( const std::vector< moab::Tag >& srcTags,
                                                           const std::vector< moab::Tag >& tgtTags,
                                                           bool transpose,
                                                           double default_projection )
{
    if( srcTags.size() != tgtTags.size() ) MB_SET_ERR( MB_FAILURE, "source and target tag lists differ in size" );
    if( srcTags.empty() ) return moab::MB_SUCCESS;

    // Entities whose tag values are read and written, in the order the dof maps expect; the same
    // choices as the single-tag ApplyWeights( Tag, Tag, ... ).
    std::vector< moab::EntityHandle > sents, tents;
    int nDofsS = 1, nDofsT = 1;  // values per entity of a single component
    if( m_remapper->point_cloud_source )
    {
        moab::Range& r = m_remapper->GetMeshVertices( moab::Remapper::CoveringMesh );
        sents.assign( r.begin(), r.end() );
    }
    else
    {
        sents  = m_remapper->GetMeshEntitiesOrdered( moab::Remapper::CoveringMesh );
        nDofsS = this->GetSourceNDofsPerElement() * this->GetSourceNDofsPerElement();
    }
    if( m_remapper->point_cloud_target )
    {
        moab::Range& r = m_remapper->GetMeshVertices( moab::Remapper::TargetMesh );
        tents.assign( r.begin(), r.end() );
    }
    else
    {
        tents  = m_remapper->GetMeshEntitiesOrdered( moab::Remapper::TargetMesh );
        nDofsT = this->GetDestinationNDofsPerElement() * this->GetDestinationNDofsPerElement();
    }
    MB_CHK_ERR( CheckEmptyApplyContext( sents.size(), tents.size(), "ApplyWeightsMulti" ) );

    // Components per tag, and where each tag's columns start in the block.
    const size_t ntags = srcTags.size();
    std::vector< int > ncomp( ntags ), offset( ntags + 1, 0 );
    for( size_t t = 0; t < ntags; ++t )
    {
        int ls = 0, lt = 0;
        MB_CHK_ERR( m_interface->tag_get_length( srcTags[t], ls ) );
        MB_CHK_ERR( m_interface->tag_get_length( tgtTags[t], lt ) );
        if( ls % nDofsS != 0 || lt % nDofsT != 0 || ls / nDofsS != lt / nDofsT )
            MB_SET_ERR( MB_INVALID_SIZE, "source/target tag lengths (" << ls << ", " << lt
                                                                       << ") do not match the map's dofs per entity" );
        ncomp[t] = ls / nDofsS;
        // Several components of a field on a high-order (np > 1) side would need a layout
        // convention for the element's dofs; not supported yet.
        if( ncomp[t] > 1 && ( nDofsS > 1 || nDofsT > 1 ) )
            MB_SET_ERR( MB_NOT_IMPLEMENTED, "multi-component tags are only supported on FV and point-cloud meshes" );
        offset[t + 1] = offset[t] + ncomp[t];
    }
    const int nc = offset[ntags];

    const size_t nSrcVals = sents.size() * nDofsS;  // values per component, in tag order
    const size_t nTgtVals = tents.size() * nDofsT;

    // In the plain apply, values go source -> columns and rows -> target; transposed, the reverse.
    const std::vector< int >& inMap  = transpose ? row_dtoc_dofmap : col_dtoc_dofmap;
    const std::vector< int >& outMap = transpose ? col_dtoc_dofmap : row_dtoc_dofmap;
    const size_t nIn                 = transpose ? (size_t)m_rowVector.size() : (size_t)m_colVector.size();
    const size_t nOut                = transpose ? (size_t)m_colVector.size() : (size_t)m_rowVector.size();

    // Gather all tags into one row-major block X (nIn x nc): one row per matrix dof, the
    // components of all fields side by side. Entries no source value maps to stay zero, as in
    // the single-vector apply.
    std::vector< double > X( nIn * nc, 0.0 ), buf;
    for( size_t t = 0; t < ntags; ++t )
    {
        const int nct = ncomp[t];
        buf.resize( nSrcVals * nct );
        if( !sents.empty() ) MB_CHK_ERR( m_interface->tag_get_data( srcTags[t], sents.data(), sents.size(), buf.data() ) );
        for( size_t i = 0; i < nSrcVals && i < inMap.size(); ++i )
        {
            const int r = inMap[i];
            if( r < 0 ) continue;
            double* x = &X[(size_t)r * nc + offset[t]];
            for( int c = 0; c < nct; ++c )
                x[c] = buf[i * nct + c];
        }
    }
    if( transpose && !m_rowOwned.empty() )
        for( size_t r = 0; r < m_rowOwned.size() && r < nIn; ++r )
            if( !m_rowOwned[r] ) std::fill( &X[r * nc], &X[r * nc] + nc, 0.0 );

    // One pass over the matrix for every field and component of this call.
    std::vector< double > Y( nOut * nc, 0.0 );
    if( transpose )
        deterministicSparseMatTransposeMultiVecMulClean( m_weightMatrix, X.data(), Y.data(), (int)nOut, nc );
    else
    {
        if( m_applyPlanStale ) this->BuildApplyPlan();
        deterministicSparseMatMultiVecMulSorted( m_applyRowPtr, m_applyCol, m_applyVal, X.data(), Y.data(), nc );
    }

    // Scatter back, one tag at a time; values no matrix dof maps to get default_projection.
    for( size_t t = 0; t < ntags; ++t )
    {
        const int nct = ncomp[t];
        buf.assign( nTgtVals * nct, default_projection );
        for( size_t i = 0; i < nTgtVals && i < outMap.size(); ++i )
        {
            const int r = outMap[i];
            if( r < 0 ) continue;
            const double* y = &Y[(size_t)r * nc + offset[t]];
            for( int c = 0; c < nct; ++c )
                buf[i * nct + c] = y[c];
        }
        if( !tents.empty() ) MB_CHK_ERR( m_interface->tag_set_data( tgtTags[t], tents.data(), tents.size(), buf.data() ) );
    }
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::ApplyPerComponent(
    moab::Tag srcSolutionTag,
    moab::Tag tgtSolutionTag,
    const std::function< moab::ErrorCode( moab::Tag, moab::Tag ) >& apply )
{
    std::vector< moab::EntityHandle > sents, tents;
    int nDofsS = 1, nDofsT = 1;
    if( m_remapper->point_cloud_source )
    {
        moab::Range& r = m_remapper->GetMeshVertices( moab::Remapper::CoveringMesh );
        sents.assign( r.begin(), r.end() );
    }
    else
    {
        sents  = m_remapper->GetMeshEntitiesOrdered( moab::Remapper::CoveringMesh );
        nDofsS = this->GetSourceNDofsPerElement() * this->GetSourceNDofsPerElement();
    }
    if( m_remapper->point_cloud_target )
    {
        moab::Range& r = m_remapper->GetMeshVertices( moab::Remapper::TargetMesh );
        tents.assign( r.begin(), r.end() );
    }
    else
    {
        tents  = m_remapper->GetMeshEntitiesOrdered( moab::Remapper::TargetMesh );
        nDofsT = this->GetDestinationNDofsPerElement() * this->GetDestinationNDofsPerElement();
    }

    int ls = 0, lt = 0;
    MB_CHK_ERR( m_interface->tag_get_length( srcSolutionTag, ls ) );
    MB_CHK_ERR( m_interface->tag_get_length( tgtSolutionTag, lt ) );
    if( ls == nDofsS && lt == nDofsT ) return apply( srcSolutionTag, tgtSolutionTag );  // one component
    if( ls % nDofsS != 0 || lt % nDofsT != 0 || ls / nDofsS != lt / nDofsT )
        MB_SET_ERR( MB_INVALID_SIZE, "source/target tag lengths (" << ls << ", " << lt
                                                                   << ") do not match the map's dofs per entity" );
    if( nDofsS > 1 || nDofsT > 1 )
        MB_SET_ERR( MB_NOT_IMPLEMENTED, "multi-component tags are only supported on FV and point-cloud meshes" );
    const int ncomp = ls;

    // Scalar staging tags, shared by all maps on this process (applies run one at a time).
    const double zero = 0.0;
    moab::Tag stS, stT, stN = nullptr;
    MB_CHK_ERR( m_interface->tag_get_handle( "__tempestmap_component_src", 1, MB_TYPE_DOUBLE, stS,
                                             MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( m_interface->tag_get_handle( "__tempestmap_component_tgt", 1, MB_TYPE_DOUBLE, stT,
                                             MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );

    // Normalization weights with one value per member travel with their member.
    const moab::Tag savedNorm = m_normTag;
    std::vector< double > normAll;
    if( savedNorm != nullptr )
    {
        int ln = 0;
        MB_CHK_ERR( m_interface->tag_get_length( savedNorm, ln ) );
        if( ln == ncomp )
        {
            MB_CHK_ERR( m_interface->tag_get_handle( "__tempestmap_component_norm", 1, MB_TYPE_DOUBLE, stN,
                                                     MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
            normAll.resize( sents.size() * ncomp );
            if( !sents.empty() )
                MB_CHK_ERR( m_interface->tag_get_data( savedNorm, sents.data(), sents.size(), normAll.data() ) );
        }
        else if( ln != 1 )
            MB_SET_ERR( MB_INVALID_SIZE, "norm8wt has " << ln << " components; the field has " << ncomp );
    }

    std::vector< double > srcAll( sents.size() * ncomp ), tgtAll( tents.size() * ncomp ), col;
    if( !sents.empty() ) MB_CHK_ERR( m_interface->tag_get_data( srcSolutionTag, sents.data(), sents.size(), srcAll.data() ) );

    moab::ErrorCode rval = MB_SUCCESS;
    for( int c = 0; c < ncomp && MB_SUCCESS == rval; ++c )
    {
        col.resize( sents.size() );
        for( size_t e = 0; e < sents.size(); ++e )
            col[e] = srcAll[e * ncomp + c];
        if( !sents.empty() ) MB_CHK_ERR( m_interface->tag_set_data( stS, sents.data(), sents.size(), col.data() ) );
        if( stN != nullptr )
        {
            for( size_t e = 0; e < sents.size(); ++e )
                col[e] = normAll[e * ncomp + c];
            if( !sents.empty() ) MB_CHK_ERR( m_interface->tag_set_data( stN, sents.data(), sents.size(), col.data() ) );
            m_normTag = stN;
        }

        rval      = apply( stS, stT );
        m_normTag = savedNorm;
        if( MB_SUCCESS != rval ) break;

        col.resize( tents.size() );
        if( !tents.empty() ) MB_CHK_ERR( m_interface->tag_get_data( stT, tents.data(), tents.size(), col.data() ) );
        for( size_t e = 0; e < tents.size(); ++e )
            tgtAll[e * ncomp + c] = col[e];
    }
    MB_CHK_SET_ERR( rval, "per-component apply failed" );
    if( !tents.empty() ) MB_CHK_ERR( m_interface->tag_set_data( tgtSolutionTag, tents.data(), tents.size(), tgtAll.data() ) );
    return moab::MB_SUCCESS;
}
