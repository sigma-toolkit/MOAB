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
#include <cassert>
#include <climits>
#include <cstdlib>
#include <fstream>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace
{
// Rows of the CSR matrix are independent, so threading over rows never changes the per-row
// accumulation order (bit-for-bit safe with any schedule). Threads only pay off above a work
// threshold: in the 2026-10 spike a 173k-nnz map gained 2.6x at 4 threads while a 23k-nnz map
// got slower. `work` is nnz times the number of fields handled in the pass.
inline bool spmvUseThreads( long work )
{
#ifdef _OPENMP
    static const long minWork = []() {
        const char* env = std::getenv( "MOAB_SPMV_OMP_MIN_WORK" );
        return env ? std::atol( env ) : 100000L;
    }();
    return work >= minWork;
#else
    (void)work;
    return false;
#endif
}
}  // namespace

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

// Perform a deterministic sparse matrix-vector multiplication (reference kernel).
// Row-wise CSR traversal; within a row, nonzeros are visited in ascending column order and
// accumulated left to right: product in one statement, add in a second.
inline void deterministicSparseMatVecMulClean( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                               const typename moab::TempestOnlineMap::WeightColVector& x,
                                               typename moab::TempestOnlineMap::WeightRowVector& result )
{
    result.setZero();  // Ensure no uninitialized memory issues

    const int nrows     = A.outerSize();
    const bool threaded = spmvUseThreads( static_cast< long >( A.nonZeros() ) );
    (void)threaded;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( threaded )
#endif
    for( int row = 0; row < nrows; ++row )
    {
        for( typename moab::TempestOnlineMap::WeightMatrix::InnerIterator it( A, row ); it; ++it )
        {
            const double product = it.value() * x( it.col() );  // Compute product
            result( it.row() ) += product;
        }
    }
}

// Sparse matrix times dense block, one register block of NB fields per pass over the matrix.
//   X is field-interleaved (cols x nf): X[col*nf + f]  -> the nf values of a column are contiguous
//   Y is field-major     (nf x rows):   Y[f*rows + row] -> each field's result is contiguous
// For every field the operations on a row are exactly those of deterministicSparseMatVecMulClean:
// acc starts at 0.0, then for each nonzero in ascending column order p = a * x (one statement)
// and acc += p (a second statement). Blocking only picks which independent accumulator receives
// the add; it never reorders a field's sequence.
template < int NB >
static inline void spmmRowsBlock( const typename moab::TempestOnlineMap::WeightMatrix::StorageIndex* outer,
                                  const typename moab::TempestOnlineMap::WeightMatrix::StorageIndex* inner,
                                  const double* vals,
                                  const double* __restrict__ X,
                                  double* __restrict__ Y,
                                  const int nf,
                                  const int f0,
                                  const int nrows,
                                  const bool threaded )
{
    typedef typename moab::TempestOnlineMap::WeightMatrix::StorageIndex Index;
    (void)threaded;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( threaded )
#endif
    for( int row = 0; row < nrows; ++row )
    {
        double acc[NB];
        for( int j = 0; j < NB; ++j )
            acc[j] = 0.0;
        for( Index k = outer[row]; k < outer[row + 1]; ++k )
        {
            const double a   = vals[k];
            const double* xk = X + static_cast< size_t >( inner[k] ) * nf + f0;
            for( int j = 0; j < NB; ++j )
            {
                const double p = a * xk[j];
                acc[j] += p;
            }
        }
        for( int j = 0; j < NB; ++j )
            Y[static_cast< size_t >( f0 + j ) * nrows + row] = acc[j];
    }
}

// Deterministic sparse matrix times dense block: fields in blocks of 8, then 4, 2, 1.
inline void deterministicSparseMatDenseMul( const typename moab::TempestOnlineMap::WeightMatrix& A,
                                            const double* X,
                                            double* Y,
                                            const int nf )
{
    assert( A.isCompressed() );
    typedef typename moab::TempestOnlineMap::WeightMatrix::StorageIndex Index;
    const int nrows    = A.outerSize();
    const long nnz     = static_cast< long >( A.nonZeros() );
    const Index* outer = A.outerIndexPtr();
    const Index* inner = A.innerIndexPtr();
    const double* vals = A.valuePtr();
    int f0             = 0;
    for( ; f0 + 8 <= nf; f0 += 8 )
        spmmRowsBlock< 8 >( outer, inner, vals, X, Y, nf, f0, nrows, spmvUseThreads( nnz * 8 ) );
    for( ; f0 + 4 <= nf; f0 += 4 )
        spmmRowsBlock< 4 >( outer, inner, vals, X, Y, nf, f0, nrows, spmvUseThreads( nnz * 4 ) );
    for( ; f0 + 2 <= nf; f0 += 2 )
        spmmRowsBlock< 2 >( outer, inner, vals, X, Y, nf, f0, nrows, spmvUseThreads( nnz * 2 ) );
    for( ; f0 < nf; f0 += 1 )
        spmmRowsBlock< 1 >( outer, inner, vals, X, Y, nf, f0, nrows, spmvUseThreads( nnz ) );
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

// Row-by-row product from a CSR plan whose entries are already in the order they must be summed.
inline void deterministicSparseMatVecMulSorted( const std::vector< int >& rowPtr,
                                                const std::vector< int >& col,
                                                const std::vector< double >& val,
                                                const typename moab::TempestOnlineMap::WeightColVector& x,
                                                typename moab::TempestOnlineMap::WeightRowVector& result )
{
    const int nrows = (int)rowPtr.size() - 1;
    for( int r = 0; r < nrows; ++r )
    {
        double sum = 0.0;
        for( int k = rowPtr[r]; k < rowPtr[r + 1]; ++k ) sum += val[k] * x( col[k] );
        result( r ) = sum;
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
        deterministicSparseMatTransposeVecMulClean( m_weightMatrix, m_rowVector, m_colVector );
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

moab::ErrorCode moab::TempestOnlineMap::ApplyWeights( const std::vector< moab::Tag >& srcSolutionTags,
                                                      const std::vector< moab::Tag >& tgtSolutionTags,
                                                      double default_projection )
{
    const int nf = static_cast< int >( srcSolutionTags.size() );
    if( nf == 0 ) return moab::MB_SUCCESS;
    if( tgtSolutionTags.size() != srcSolutionTags.size() )
        MB_SET_ERR( moab::MB_FAILURE, "Source and target tag lists must have the same length" );

    // Entity ranges and per-field value counts: same rules as ApplyWeights(Tag, Tag, ...)
    moab::Range sents, tents;
    size_t nsrc = 0, ntgt = 0;
    if( m_remapper->point_cloud_source )
    {
        sents = m_remapper->GetMeshVertices( moab::Remapper::CoveringMesh );
        nsrc  = sents.size();
    }
    else
    {
        sents = m_remapper->GetMeshEntities( moab::Remapper::CoveringMesh );
        nsrc  = sents.size() * this->GetSourceNDofsPerElement() * this->GetSourceNDofsPerElement();
    }
    if( m_remapper->point_cloud_target )
    {
        tents = m_remapper->GetMeshVertices( moab::Remapper::TargetMesh );
        ntgt  = tents.size();
    }
    else
    {
        tents = m_remapper->GetMeshEntities( moab::Remapper::TargetMesh );
        ntgt  = tents.size() * this->GetDestinationNDofsPerElement() * this->GetDestinationNDofsPerElement();
    }

    const size_t ncols = static_cast< size_t >( m_weightMatrix.cols() );
    const size_t nrows = static_cast< size_t >( m_weightMatrix.rows() );
    constexpr int NB   = 8;  // fields gathered per pass; matches the largest kernel block

    // Scratch blocks are members so repeated calls do not reallocate.
    m_spmmX.assign( ncols * nf, 0.0 );  // unmapped columns stay 0.0, as m_colVector.setZero() does
    m_spmmY.resize( nrows * nf );
    m_spmmScratch.resize( static_cast< size_t >( NB ) * std::max( nsrc, ntgt ) );

    // Gather: read up to NB tags, then one pass writes their values contiguously into X
    for( int f0 = 0; f0 < nf; f0 += NB )
    {
        const int nb = std::min( NB, nf - f0 );
        for( int j = 0; j < nb; ++j )
        {
            MB_CHK_SET_ERR( m_interface->tag_get_data( srcSolutionTags[f0 + j], sents, &m_spmmScratch[j * nsrc] ),
                            "Getting local tag data failed" );
        }
        for( size_t i = 0; i < nsrc; ++i )
        {
            const int c = col_dtoc_dofmap[i];
            if( c < 0 ) continue;
            double* xi = &m_spmmX[static_cast< size_t >( c ) * nf + f0];
            for( int j = 0; j < nb; ++j )
                xi[j] = m_spmmScratch[j * nsrc + i];
        }
    }

    deterministicSparseMatDenseMul( m_weightMatrix, m_spmmX.data(), m_spmmY.data(), nf );

    // Scatter: each field's result is contiguous in Y; unmapped target entries keep default_projection
    for( int f = 0; f < nf; ++f )
    {
        std::fill( m_spmmScratch.begin(), m_spmmScratch.begin() + ntgt, default_projection );
        const double* Yf = m_spmmY.data() + static_cast< size_t >( f ) * nrows;
        for( size_t i = 0; i < ntgt; ++i )
        {
            const int r = row_dtoc_dofmap[i];
            if( r >= 0 ) m_spmmScratch[i] = Yf[r];
        }
        MB_CHK_SET_ERR( m_interface->tag_set_data( tgtSolutionTags[f], tents, &m_spmmScratch[0] ),
                        "Setting target tag data failed" );
    }
    return moab::MB_SUCCESS;
}
