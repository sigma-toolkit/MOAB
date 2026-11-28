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
#include "moab/Remapping/ApplyTimers.hpp"

#include <algorithm>
#include <cassert>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <set>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace
{
// Rows of the CSR matrix are independent, so threading over rows never changes the per-row
// accumulation order (bit-for-bit safe with any schedule). Threads only pay off above a size
// threshold: a 173k-nnz map gained 1.7-2.6x at 4 threads while a 23k-nnz map got slower in
// both the per-field and the field-blocked kernels. `nnz` is the nonzeros traversed per pass.
typedef moab::TempestOnlineMap::WeightMatrix::StorageIndex SpmvIndex;

inline bool spmvUseThreads( long nnz )
{
#ifdef _OPENMP
    static const long minWork = []() {
        const char* env = std::getenv( "MOAB_SPMV_OMP_MIN_NNZ" );
        return env ? std::atol( env ) : 100000L;
    }();
    return nnz >= minWork;
#else
    (void)nnz;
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

// Sparse matrix times dense block: one register block of NB fields per pass over the matrix.
//   X is block-interleaved: fill block b holds nb <= 8 fields at X[b*8*ncols + col*nb + j], so a pass
//     reads one contiguous line per column whatever the total field count; Xb points at the pass's
//     first field inside its fill block and xstride is that block's nb
//   Y is row-interleaved (rows x NB): Y[row*NB + j] -> the NB results of a row are one contiguous line
// For every field the operations on a row are exactly those of deterministicSparseMatVecMulSorted
// (the per-field forward apply): acc starts at 0.0, then for each entry in plan order (ascending
// global column id, see BuildApplyPlan) acc += a * x, written as that same single expression so
// the compiler makes the same FMA-contraction choice in both kernels. Blocking only picks which
// independent accumulator receives the add; it never reorders a field's sequence.
template < int NB >
static inline void spmmRowsBlock( const SpmvIndex* outer,
                                  const SpmvIndex* inner,
                                  const double* vals,
                                  const double* __restrict__ Xb,
                                  const int xstride,
                                  double* __restrict__ Y,
                                  const int nrows,
                                  const bool threaded )
{
    (void)threaded;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( threaded )
#endif
    for( int row = 0; row < nrows; ++row )
    {
        double acc[NB];
        for( int j = 0; j < NB; ++j )
            acc[j] = 0.0;
        for( SpmvIndex k = outer[row]; k < outer[row + 1]; ++k )
        {
            const double a   = vals[k];
            const double* xk = Xb + static_cast< size_t >( inner[k] ) * xstride;
            for( int j = 0; j < NB; ++j )
                acc[j] += a * xk[j];
        }
        double* yr = Y + static_cast< size_t >( row ) * NB;
        for( int j = 0; j < NB; ++j )
            yr[j] = acc[j];
    }
}

// One pass of NB fields: kernel, then scatter each row's NB results to the NB target tags.
// Unmapped target entities (row < 0) receive default_projection. Targets is
// TempestOnlineMap::ApplyEntities (deduced, as that type is private to the class).
template < int NB, class Targets >
static moab::ErrorCode spmmApplyBlock( moab::Interface* mb,
                                       const SpmvIndex* outer,
                                       const SpmvIndex* inner,
                                       const double* vals,
                                       const int nrows,
                                       const double* Xb,
                                       const int xstride,
                                       double* Y,
                                       const int f0,
                                       const bool threaded,
                                       const bool threadedScatter,
                                       const int* rmap,
                                       const Targets& tents,
                                       const std::vector< moab::Tag >& tgtTags,
                                       const double default_projection,
                                       double* scratch )
{
    spmmRowsBlock< NB >( outer, inner, vals, Xb, xstride, Y, nrows, threaded );
    const size_t ntgt = tents.nValues;
    (void)threadedScatter;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( threadedScatter )
#endif
    for( size_t i = 0; i < ntgt; ++i )
    {
        const int r = rmap[i];
        if( r < 0 )
        {
            for( int j = 0; j < NB; ++j )
                scratch[j * ntgt + i] = default_projection;
            continue;
        }
        const double* yr = Y + static_cast< size_t >( r ) * NB;
        for( int j = 0; j < NB; ++j )
            scratch[j * ntgt + i] = yr[j];
    }
    for( int j = 0; j < NB; ++j )
        MB_CHK_SET_ERR( tents.set( mb, tgtTags[f0 + j], scratch + j * ntgt ), "Setting target tag data failed" );
    return moab::MB_SUCCESS;
}

namespace
{
// MOAB_SPMV_REORDER: unset = automatic (reorder when the natural row order gathers X incoherently
// and a pass's X footprint is too large to stay cache resident), 0 = never, anything else = always.
int spmvReorderPolicy()
{
    const char* e = std::getenv( "MOAB_SPMV_REORDER" );
    if( !e || !*e ) return -1;
    return std::atoi( e ) != 0 ? 1 : 0;
}

// Share of nonzeros whose column lies within `window` columns of the largest column seen so far
// when the rows are walked in order: near 1 when the gathers stay inside a small live set of X,
// near 0 when the row order is unrelated to the column order.
double spmvGatherLocality( const SpmvIndex* outer, const SpmvIndex* inner, const int nrows, const long nnz )
{
    const long window = 4096;  // columns; x 64 B per column with 8 interleaved fields = 256 KB live window
    long near = 0, frontier = -1;
    for( int r = 0; r < nrows; ++r )
        for( SpmvIndex k = outer[r]; k < outer[r + 1]; ++k )
        {
            const long c = inner[k];
            if( c > frontier ) frontier = c;
            if( frontier - c <= window ) ++near;
        }
    return nnz > 0 ? static_cast< double >( near ) / static_cast< double >( nnz ) : 1.0;
}

// Row order: rows stable-sorted by their first (smallest) column, empty rows last. Column relabel:
// first touch in that row order. Rows are independent and keep their stored order, so the
// reordering changes no arithmetic sequence.
void spmvComputeReordering( const SpmvIndex* outer,
                            const SpmvIndex* inner,
                            const int nrows,
                            const int ncols,
                            std::vector< int >& rowOrder,
                            std::vector< int >& colRelabel )
{
    rowOrder.resize( nrows );
    std::vector< long > key( nrows );
    for( int r = 0; r < nrows; ++r )
    {
        rowOrder[r] = r;
        key[r] = ( outer[r] < outer[r + 1] ) ? static_cast< long >( inner[outer[r]] ) : std::numeric_limits< long >::max();
    }
    std::stable_sort( rowOrder.begin(), rowOrder.end(), [&key]( int a, int b ) { return key[a] < key[b]; } );
    colRelabel.assign( ncols, -1 );
    int next = 0;
    for( int p = 0; p < nrows; ++p )
    {
        const int r = rowOrder[p];
        for( SpmvIndex k = outer[r]; k < outer[r + 1]; ++k )
        {
            int& nc = colRelabel[inner[k]];
            if( nc < 0 ) nc = next++;
        }
    }
    for( int c = 0; c < ncols; ++c )
        if( colRelabel[c] < 0 ) colRelabel[c] = next++;
}
}  // namespace

// Builds, once per forward-apply plan, the view the batched application reads. The source is
// the plan of the per-field apply (BuildApplyPlan: every row in ascending global column id). With
// an incoherent natural row order (or MOAB_SPMV_REORDER set), that view is a copy of the plan in
// the remapper's shared dof reordering, so every map between the same source and target applies
// in one numbering. Each row's entry order is kept: the accumulation sequence of every
// (row, field) is identical to the per-field kernel's, only the row and column labels move.
moab::ErrorCode moab::TempestOnlineMap::PrepareBatchedApply()
{
    if( m_applyPlanStale ) this->BuildApplyPlan();
    ReorderedWeights& R = m_reordered;
    if( R.planGen == m_applyPlanGen ) return moab::MB_SUCCESS;
    R         = ReorderedWeights();
    R.planGen = m_applyPlanGen;

    static_assert( sizeof( SpmvIndex ) == sizeof( int ), "apply plan indices are int" );
    const long nnz         = static_cast< long >( m_applyVal.size() );
    const int nrows        = static_cast< int >( m_applyRowPtr.size() ) - 1;
    const int ncols        = static_cast< int >( m_weightMatrix.cols() );
    const SpmvIndex* outer = m_applyRowPtr.data();
    const SpmvIndex* inner = m_applyCol.data();
    const double* vals     = m_applyVal.data();

    // A pass gathers one 64-byte line per column; below this footprint the gathers mostly hit in
    // cache whatever their order, and the reordered fill/scatter would only add random traffic.
    const long footprint    = static_cast< long >( ncols ) * 64L;
    const long minFootprint = 32L << 20;
    const int policy        = spmvReorderPolicy();
    double locality         = -1.0;
    bool reorder            = ( policy == 1 );
    if( policy < 0 && nnz > 0 && footprint > minFootprint )
    {
        locality = spmvGatherLocality( outer, inner, nrows, nnz );
        reorder  = locality < 0.9;
    }
    if( std::getenv( "MOAB_SPMV_VERBOSE" ) )
        std::printf( "[TempestOnlineMap] batched apply: %d rows, %d cols, %ld nnz, X pass footprint %ld MB, gather "
                     "locality %.3f -> %s\n",
                     nrows, ncols, nnz, footprint >> 20, locality, reorder ? "reordered" : "natural order" );
    if( !reorder ) return moab::MB_SUCCESS;

    TempestRemapper::DofReordering local;
    TempestRemapper::DofReordering& shared = m_remapper ? m_remapper->sharedDofReordering : local;
    if( static_cast< int >( shared.rowOrder.size() ) != nrows || static_cast< int >( shared.colRelabel.size() ) != ncols )
        spmvComputeReordering( outer, inner, nrows, ncols, shared.rowOrder, shared.colRelabel );

    R.outer.assign( nrows + 1, 0 );
    R.inner.resize( nnz );
    R.vals.resize( nnz );
    for( int p = 0; p < nrows; ++p )
    {
        const int r    = shared.rowOrder[p];
        R.outer[p + 1] = R.outer[p] + ( outer[r + 1] - outer[r] );
    }
    for( int p = 0; p < nrows; ++p )
    {
        const int r = shared.rowOrder[p];
        SpmvIndex d = R.outer[p];
        for( SpmvIndex k = outer[r]; k < outer[r + 1]; ++k, ++d )
        {
            R.inner[d] = shared.colRelabel[inner[k]];
            R.vals[d]  = vals[k];
        }
    }
    std::vector< int > rowPos( nrows );
    for( int p = 0; p < nrows; ++p )
        rowPos[shared.rowOrder[p]] = p;
    R.colmap.resize( col_dtoc_dofmap.size() );
    for( size_t i = 0; i < col_dtoc_dofmap.size(); ++i )
        R.colmap[i] = col_dtoc_dofmap[i] < 0 ? -1 : shared.colRelabel[col_dtoc_dofmap[i]];
    R.rowmap.resize( row_dtoc_dofmap.size() );
    for( size_t i = 0; i < row_dtoc_dofmap.size(); ++i )
        R.rowmap[i] = row_dtoc_dofmap[i] < 0 ? -1 : rowPos[row_dtoc_dofmap[i]];
    R.permuted = true;
    return moab::MB_SUCCESS;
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
    // Rows are independent: threading over them keeps every row's summation order (BfB).
    const int nrows     = (int)rowPtr.size() - 1;
    const bool threaded = spmvUseThreads( static_cast< long >( val.size() ) );
    (void)threaded;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( threaded )
#endif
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
    ++m_applyPlanGen;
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

// Forward application to several vectors at once (sparse matrix times dense block), as the
// dual-map CAAS apply needs for its high- and low-order projections of every field. For every field
// the result is bit-for-bit that of ApplyWeights( src[f], tgt[f], false ): the same scatter into the
// matrix columns (a later duplicate overwrites an earlier one), the same per-row summation order and
// expression (see spmmRowsBlock), and target entries with no matrix row are left as they are.
// m_rowVector / m_colVector are not used (they are scratch of the per-field path, read by nothing
// after an apply). With OpenMP, the block fill, the gather (when no two source entries share a
// column, so the overwrite order cannot matter) and the scatter (one target entry per i) are
// threaded besides the kernel.
moab::ErrorCode moab::TempestOnlineMap::ApplyWeightsBatched( const std::vector< std::vector< double > >& src,
                                                             std::vector< std::vector< double > >& tgt )
{
    const int nf = static_cast< int >( src.size() );
    if( nf == 0 ) return moab::MB_SUCCESS;
    if( (int)tgt.size() != nf ) MB_SET_ERR( moab::MB_FAILURE, "Source and target vector lists differ in length" );
    // the per-apply diagnostic dump (MBTEMPEST_DUMP_APPLY) is written by the per-field path
    if( std::getenv( "MBTEMPEST_DUMP_APPLY" ) )
    {
        for( int f = 0; f < nf; ++f )
            MB_CHK_ERR( this->ApplyWeights( const_cast< std::vector< double >& >( src[f] ), tgt[f], false ) );
        return moab::MB_SUCCESS;
    }
    const size_t nsrc = src[0].size(), ntgt = tgt[0].size();
    for( int f = 1; f < nf; ++f )
        if( src[f].size() != nsrc || tgt[f].size() != ntgt )
            MB_SET_ERR( moab::MB_FAILURE, "All fields must have the same source and target sizes" );

    const size_t ncols = static_cast< size_t >( m_weightMatrix.cols() );
    const size_t nrows = static_cast< size_t >( m_weightMatrix.rows() );
    constexpr int NB   = 8;
    MB_CHK_ERR( PrepareBatchedApply() );  // builds the forward plan if needed
    const bool permuted    = m_reordered.permuted;
    const int* cmap        = permuted ? m_reordered.colmap.data() : col_dtoc_dofmap.data();
    const int* rmap        = permuted ? m_reordered.rowmap.data() : row_dtoc_dofmap.data();
    const SpmvIndex* outer = permuted ? m_reordered.outer.data() : m_applyRowPtr.data();
    const SpmvIndex* inner = permuted ? m_reordered.inner.data() : m_applyCol.data();
    const double* vals     = permuted ? m_reordered.vals.data() : m_applyVal.data();
    const bool threaded    = spmvUseThreads( static_cast< long >( m_applyVal.size() ) );

    namespace at = moab::apply_timers;
    at::PhaseClock dclk;
    dclk.next( at::D_SPMM_GATHER );
    // gather: fill block f0/NB holds nb fields per column, X[f0*ncols + c*nb + j]; in increasing i,
    // like the per-field scatter, so a later duplicate column wins
    // (member scratch, as in the tag form: unmapped columns are 0.0, every Y row is written)
    std::vector< double >& X = m_spmmX;
    std::vector< double >& Y = m_spmmY;
    const bool thrMaps       = threaded || spmvUseThreads( static_cast< long >( nsrc ) * nf );
    (void)thrMaps;
    X.resize( ncols * nf );
    {
        double* xd     = X.data();
        const long nxd = static_cast< long >( X.size() );
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( thrMaps )
#endif
        for( long k = 0; k < nxd; ++k )
            xd[k] = 0.0;
    }
    Y.resize( nrows * NB );
    // the gather runs in parallel only if no column receives two source entries
    bool injective = false;
#ifdef _OPENMP
    if( thrMaps )
    {
        std::vector< char > seen( ncols, 0 );
        injective = true;
        for( size_t i = 0; injective && i < nsrc; ++i )
        {
            const int c = cmap[i];
            if( c < 0 ) continue;
            if( seen[c] ) injective = false;
            seen[c] = 1;
        }
    }
#endif
    (void)injective;
    for( int f0 = 0; f0 < nf; f0 += NB )
    {
        const int nb = std::min( NB, nf - f0 );
        double* xb   = X.data() + static_cast< size_t >( f0 ) * ncols;
        const double* sp[NB];
        for( int j = 0; j < nb; ++j )
            sp[j] = src[f0 + j].data();
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( injective )
#endif
        for( size_t i = 0; i < nsrc; ++i )
        {
            const int c = cmap[i];
            if( c < 0 ) continue;
            double* xi = xb + static_cast< size_t >( c ) * nb;
            for( int j = 0; j < nb; ++j )
                xi[j] = sp[j][i];
        }
    }
    const int nr = static_cast< int >( nrows );
    int f0       = 0;
    auto blocks  = [&]( auto width ) {
        constexpr int B = decltype( width )::value;
        for( ; f0 + B <= nf; f0 += B )
        {
            const int fb      = ( f0 / NB ) * NB;
            const int xstride = std::min( NB, nf - fb );
            const double* Xb  = X.data() + static_cast< size_t >( fb ) * ncols + ( f0 - fb );
            dclk.next( at::D_SPMM_KERNEL );
            spmmRowsBlock< B >( outer, inner, vals, Xb, xstride, Y.data(), nr, threaded );
            dclk.next( at::D_SPMM_SCATTER );
            double* tp[B];
            for( int j = 0; j < B; ++j )
                tp[j] = tgt[f0 + j].data();
            const double* Yd = Y.data();
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( thrMaps )
#endif
            for( size_t i = 0; i < ntgt; ++i )
            {
                const int r = rmap[i];
                if( r < 0 ) continue;  // no matrix row: left as it is, as in the per-field path
                const double* yr = Yd + static_cast< size_t >( r ) * B;
                for( int j = 0; j < B; ++j )
                    tp[j][i] = yr[j];
            }
        }
    };
    blocks( std::integral_constant< int, 8 >() );
    blocks( std::integral_constant< int, 4 >() );
    blocks( std::integral_constant< int, 2 >() );
    blocks( std::integral_constant< int, 1 >() );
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

    // The same entities, in the same order, as ApplyWeights(Tag, Tag, ...) (views, nothing copied)
    const ApplyEntities sents = GetApplyEntities( moab::Remapper::CoveringMesh );
    const ApplyEntities tents = GetApplyEntities( moab::Remapper::TargetMesh );
    MB_CHK_ERR( CheckEmptyApplyContext( sents.nEntities, tents.nEntities, "ApplyWeights(batched)" ) );
    // Nothing to write on this rank (and, per the check above, no local weights): skip the source
    // reads and the gather. Safe to leave early: the batched apply has no collective steps.
    if( !tents.nEntities ) return moab::MB_SUCCESS;
    const size_t nsrc = sents.nValues, ntgt = tents.nValues;

    const size_t ncols = static_cast< size_t >( m_weightMatrix.cols() );
    const size_t nrows = static_cast< size_t >( m_weightMatrix.rows() );
    constexpr int NB   = 8;  // fields gathered per pass; matches the largest kernel block

    MB_CHK_ERR( PrepareBatchedApply() );
    const bool permuted    = m_reordered.permuted;
    const int* cmap        = permuted ? m_reordered.colmap.data() : col_dtoc_dofmap.data();
    const int* rmap        = permuted ? m_reordered.rowmap.data() : row_dtoc_dofmap.data();
    const SpmvIndex* outer = permuted ? m_reordered.outer.data() : m_applyRowPtr.data();
    const SpmvIndex* inner = permuted ? m_reordered.inner.data() : m_applyCol.data();
    const double* vals     = permuted ? m_reordered.vals.data() : m_applyVal.data();
    const bool threaded    = spmvUseThreads( static_cast< long >( m_applyVal.size() ) );
    const bool threadedMaps = permuted && threaded;  // reordered fill and scatter are random access

    // Scratch blocks are members so repeated calls do not reallocate.
    m_spmmX.assign( ncols * nf, 0.0 );  // unmapped columns stay 0.0, as m_colVector.setZero() does
    m_spmmY.resize( nrows * NB );
    m_spmmScratch.resize( static_cast< size_t >( NB ) * std::max( nsrc, ntgt ) );

    // Gather: read up to NB tags, then one pass writes their values contiguously into X; fill
    // block f0/NB occupies X[f0*ncols ...) with nb values per column
    for( int f0 = 0; f0 < nf; f0 += NB )
    {
        const int nb = std::min( NB, nf - f0 );
        double* xb   = m_spmmX.data() + static_cast< size_t >( f0 ) * ncols;
        for( int j = 0; j < nb; ++j )
            MB_CHK_SET_ERR( sents.get( m_interface, srcSolutionTags[f0 + j], &m_spmmScratch[j * nsrc] ),
                            "Getting local tag data failed" );
        (void)threadedMaps;
#ifdef _OPENMP
#pragma omp parallel for schedule( static ) if( threadedMaps )
#endif
        for( size_t i = 0; i < nsrc; ++i )
        {
            const int c = cmap[i];
            if( c < 0 ) continue;
            double* xi = xb + static_cast< size_t >( c ) * nb;
            for( int j = 0; j < nb; ++j )
                xi[j] = m_spmmScratch[j * nsrc + i];
        }
    }

    // Apply and scatter in blocks of 8, then 4, 2, 1 fields. A kernel block starting at f0 lives in
    // fill block f0/NB: its first field is at offset (f0 - fb) inside that block's nb-wide column records.
    const int nr = static_cast< int >( nrows );
    double* Y    = m_spmmY.data();
    double* S    = m_spmmScratch.data();
    auto xblock  = [&]( int f0, const double*& Xb, int& xstride ) {
        const int fb = ( f0 / NB ) * NB;
        xstride      = std::min( NB, nf - fb );
        Xb           = m_spmmX.data() + static_cast< size_t >( fb ) * ncols + ( f0 - fb );
    };
    int f0      = 0;
    auto blocks = [&]( auto width ) -> moab::ErrorCode {
        constexpr int B = decltype( width )::value;
        for( ; f0 + B <= nf; f0 += B )
        {
            const double* Xb = nullptr;
            int xstride      = 0;
            xblock( f0, Xb, xstride );
            MB_CHK_ERR( spmmApplyBlock< B >( m_interface, outer, inner, vals, nr, Xb, xstride, Y, f0, threaded,
                                             threadedMaps, rmap, tents, tgtSolutionTags, default_projection, S ) );
        }
        return moab::MB_SUCCESS;
    };
    MB_CHK_ERR( blocks( std::integral_constant< int, 8 >() ) );
    MB_CHK_ERR( blocks( std::integral_constant< int, 4 >() ) );
    MB_CHK_ERR( blocks( std::integral_constant< int, 2 >() ) );
    MB_CHK_ERR( blocks( std::integral_constant< int, 1 >() ) );
    return moab::MB_SUCCESS;
}
