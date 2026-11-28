/*
 * IntegerReprosum.hpp
 *
 *   Bit-reproducible global sum via Worley's integer-vector algorithm.
 *
 *   This is a C++ port of E3SM's `shr_reprosum_int` (Fortran) found in
 *   share/util/shr_reprosum_mod.F90. Each FP summand is represented as an
 *   integer vector keyed by exponent levels; the integer vector is then
 *   reduced via MPI_Allreduce on int64_t (genuinely commutative and
 *   associative), and the result is converted back to floating point with
 *   a deterministic reconstruction. The final sum is bit-identical
 *   regardless of:
 *     - MPI rank count
 *     - local iteration order on each rank
 *     - mesh decomposition
 *
 *   For BFB matching with MCT-coupler runs, set `reprosum_use_ddpdd=.false.`
 *   in `user_nl_cpl` so MCT also uses the integer-vector path (its default).
 *
 *   References:
 *     P. Worley, "Reproducibility and Performance of MPI-Reduce in MPAS-O,"
 *     Oak Ridge National Laboratory.
 *     E3SM share/util/shr_reprosum_mod.F90 :: shr_reprosum_int
 *
 *   Author: ported for MOAB CAAS dual-map BFB work.
 */

#ifndef MOAB_INTEGER_REPROSUM_HPP
#define MOAB_INTEGER_REPROSUM_HPP

#include "moab/MOABConfig.h"

#include <vector>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <climits>
#include <cstdlib>

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#endif

namespace moab
{

/**
 * Reproducible global summation using the integer-vector algorithm
 * (Worley). One instance per MPI communicator; the sum() / sum_masked()
 * entry points can be called repeatedly on different value vectors.
 */
class IntegerReprosum
{
  public:
#ifdef MOAB_HAVE_MPI
    explicit IntegerReprosum( MPI_Comm comm );
#else
    /// Serial constructor; the comm parameter is unused.
    explicit IntegerReprosum( int comm = 0 );
#endif

    ~IntegerReprosum() = default;

    /**
     * Compute the global sum of every entry in `vals` across all ranks
     * on the constructor's MPI communicator. Bit-identical regardless of
     * how `vals` is partitioned across ranks or iterated locally.
     */
    double sum( const std::vector< double >& vals ) const;

    /**
     * Compute the global sum of `vals[i]` only where `mask[i] >= 0`.
     * Useful for excluding halo / not-owned entries when summing per-rank
     * partial vectors. `mask` must be the same length as `vals`.
     */
    double sum_masked( const std::vector< double >& vals,
                       const std::vector< int >& mask ) const;

    /**
     * Convenience batch entry: compute one global sum per input vector,
     * sharing the metadata (gmax/gmin exponent) reduction across all
     * fields in the batch. Equivalent to calling sum_masked() N times
     * but with one fewer MPI_Allreduce per field for the metadata.
     * All input vectors must have the same length and use the same mask.
     */
    void sum_masked_batch( const std::vector< std::vector< double > >& fields,
                           const std::vector< int >& mask,
                           std::vector< double >& gsums ) const;

    /**
     * Generated batch: the same sums as sum_masked_batch over ngroups * gsize vectors of length
     * n, where vector g * gsize + k holds at index i the k-th value gen( g, i, out ) writes to
     * out[0 .. gsize) (gsize <= kMaxGroup). Nothing is stored: the values are produced when they
     * are needed, twice per owned index (exponent pass, then encoding pass), so gen must give the
     * same values every time for the same (g, i). Groups are independent; with OpenMP they are
     * spread over the threads and gen runs concurrently for different g.
     */
    template < typename Gen >
    void sum_masked_generated( size_t ngroups,
                               size_t gsize,
                               size_t n,
                               const std::vector< int >& mask,
                               Gen gen,
                               std::vector< double >& gsums ) const;

    static constexpr size_t kMaxGroup = 8;

  private:
#ifdef MOAB_HAVE_MPI
    MPI_Comm m_comm;
#endif

    // === implementation helpers ===

    struct Metadata
    {
        int gmax_exp;       ///< global max exponent of any non-zero summand
        int gmin_exp;       ///< global min exponent of any non-zero summand
        int max_nsummands;  ///< MPI_MAX of local count of non-zero summands
        int arr_max_shift;  ///< per-level integer shift; chosen so the level
                            ///< sum cannot overflow int64
        int max_levels;     ///< number of integer-vector levels for this field
        int extra_levels;   ///< padding levels at the high end to absorb
                            ///< overflow during cross-rank summation
    };

    /// Reduce per-field local exponent extrema and the local count of
    /// non-zero summands across the comm and derive arr_max_shift,
    /// max_levels, extra_levels.
    Metadata compute_metadata( const std::vector< double >& vals,
                               const std::vector< int >* mask ) const;

    /// Encode local summands into the integer-vector representation.
    /// `iv` is sized `max_levels + extra_levels`, indexed so that
    /// iv[idx] corresponds to algorithmic level `idx - (extra_levels - 1)`.
    void encode_local( const std::vector< double >& vals,
                       const std::vector< int >* mask,
                       const Metadata& md,
                       std::vector< int64_t >& iv ) const;

    /// The exponent std::frexp returns, from the IEEE-754 bits for normal numbers.
    static inline int frexp_exp( double x )
    {
        uint64_t b;
        std::memcpy( &b, &x, sizeof b );
        const int B = static_cast< int >( ( b >> 52 ) & 0x7ff );
        if( B != 0 && B != 0x7ff ) return B - 1022;
        int e;
        std::frexp( x, &e );
        return e;
    }

    /// Integer-vector encoding of the summands of one sum, one value at a time (see
    /// encode_local). add() may be called in any order; finish() writes the vector.
    struct Encoder
    {
        int max_levels = 0, extra_levels = 0, arr_max_shift = 0, gmax_exp = 0, span = -1;
        bool active    = false;
        size_t nlev    = 0;
        std::vector< int > placeLevel, placeShift;
        std::vector< int64_t > part4;  // four partial vectors, summand i into part i mod 4
        double pow2[64];
        void init( const Metadata& md );
        void place( int d, int& ilevel, int& arr_shift ) const;
        inline void add( double x, size_t i );
        void finish( int64_t* iv ) const;  // nlev entries
    };

    /// Batch steps shared by sum_masked_batch and sum_masked_generated: reduce the per-sum
    /// [count, max_exp, -min_exp] triples and derive each sum's metadata; reduce the concatenated
    /// integer vectors and decode each sum.
    void batch_metadata( const std::vector< int >& local_arr, std::vector< Metadata >& mds ) const;
    void batch_finish( std::vector< int64_t >& big_iv,
                       const std::vector< Metadata >& mds,
                       const std::vector< size_t >& offsets,
                       std::vector< double >& gsums,
                       bool threaded ) const;
    static bool batch_threaded( size_t nsums, size_t nvalues );

    /// MPI_Allreduce(MPI_SUM, MPI_INT64_T) on the integer vector.
    void reduce_global( std::vector< int64_t >& iv ) const;

    /// Reconstruct double from the global integer vector. Faithful port
    /// of the decode section of shr_reprosum_int (preprocess for non-
    /// overlap and same-sign, truncate at FP-representable boundary,
    /// sum the resulting r8 components smallest-to-largest).
    double decode_global( const std::vector< int64_t >& iv,
                          const Metadata& md ) const;

    // === constants ===
    static constexpr int kI8Digits = 63;  ///< mantissa bits in int64 (sign excluded)
    static constexpr int kR8Digits = 53;  ///< mantissa bits in double
    static constexpr int kRadix    = 2;
};

// One summand (see encode_local for the algorithm; the integer form of Fortran's
// scale / truncate / subtract loop, the same digits)
inline void IntegerReprosum::Encoder::add( double x, size_t i )
{
    if( !active || x == 0.0 ) return;
    int64_t* acc = part4.data() + ( i & 3 ) * nlev;
    uint64_t bits;
    std::memcpy( &bits, &x, sizeof bits );
    const int biased  = static_cast< int >( ( bits >> 52 ) & 0x7ff );
    const bool normal = biased != 0 && biased != 0x7ff;
    int arr_exp;
    double arr_frac = 0.0;
    if( normal )
        arr_exp = biased - 1022;
    else
        arr_frac = std::frexp( x, &arr_exp );
    if( arr_exp > gmax_exp ) return;  // above the global bound: caller bug, skipped
    const int d = gmax_exp - arr_exp;
    int ilevel, arr_shift;
    if( d <= span )
    {
        ilevel    = placeLevel[d];
        arr_shift = placeShift[d];
    }
    else
        place( d, ilevel, arr_shift );
    if( ilevel > max_levels ) return;  // smaller than smallest representable
    const int off = extra_levels - 1;  // iv index of level l is l + off
    if( normal )
    {
        const int64_t sgn = ( bits >> 63 ) ? -1 : 1;
        const uint64_t M  = ( bits & ( ( UINT64_C( 1 ) << 52 ) - 1 ) ) | ( UINT64_C( 1 ) << 52 );
        int r             = 53 - arr_shift;
        uint64_t part     = r > 0 ? ( M >> r ) : ( M << -r );
        uint64_t low      = r > 0 ? ( M & ( ( UINT64_C( 1 ) << r ) - 1 ) ) : 0;
        acc[ilevel + off] += sgn * static_cast< int64_t >( part );
        while( low != 0 && ilevel < max_levels )
        {
            ++ilevel;
            r -= arr_max_shift;
            part = r > 0 ? ( low >> r ) : ( low << -r );
            low  = r > 0 ? ( low & ( ( UINT64_C( 1 ) << r ) - 1 ) ) : 0;
            acc[ilevel + off] += sgn * static_cast< int64_t >( part );
        }
        return;
    }
    // subnormal (and non-finite) summands: the floating-point reference form
    double remainder = arr_frac * pow2[arr_shift];
    int64_t i_part   = static_cast< int64_t >( remainder );
    acc[ilevel + off] += i_part;
    remainder -= static_cast< double >( i_part );
    while( remainder != 0.0 && ilevel < max_levels )
    {
        ++ilevel;
        remainder = remainder * pow2[arr_max_shift];
        i_part    = static_cast< int64_t >( remainder );
        acc[ilevel + off] += i_part;
        remainder -= static_cast< double >( i_part );
    }
}

template < typename Gen >
void IntegerReprosum::sum_masked_generated( size_t ngroups,
                                            size_t gsize,
                                            size_t n,
                                            const std::vector< int >& mask,
                                            Gen gen,
                                            std::vector< double >& gsums ) const
{
    const size_t N = ngroups * gsize;
    gsums.assign( N, 0.0 );
    if( N == 0 ) return;
    if( gsize > kMaxGroup ) std::abort();
    const int* mk         = mask.empty() ? nullptr : mask.data();
    const bool threaded   = batch_threaded( N, n );
    (void)threaded;

    // exponent pass: [count, max_exp, -min_exp] of every sum, as sum_masked_batch's phase 1
    std::vector< int > local_arr( 3 * N, 0 );
#ifdef _OPENMP
#pragma omp parallel for schedule( dynamic ) if( threaded )
#endif
    for( long gl = 0; gl < (long)ngroups; ++gl )
    {
        const size_t g = (size_t)gl;
        double out[kMaxGroup];
        int cnt = 0, mx[kMaxGroup], mn[kMaxGroup];
        for( size_t k = 0; k < gsize; ++k )
        {
            mx[k] = INT_MIN;
            mn[k] = INT_MAX;
        }
        for( size_t i = 0; i < n; ++i )
        {
            if( mk && mk[i] < 0 ) continue;
            ++cnt;
            gen( g, i, out );
            for( size_t k = 0; k < gsize; ++k )
            {
                if( out[k] == 0.0 ) continue;
                const int e = frexp_exp( out[k] );
                if( e > mx[k] ) mx[k] = e;
                if( e < mn[k] ) mn[k] = e;
            }
        }
        for( size_t k = 0; k < gsize; ++k )
        {
            const size_t f       = g * gsize + k;
            local_arr[3 * f + 0] = cnt;
            local_arr[3 * f + 1] = mx[k];
            local_arr[3 * f + 2] = -mn[k];
        }
    }
    std::vector< Metadata > mds;
    batch_metadata( local_arr, mds );
    std::vector< size_t > offsets( N + 1, 0 );
    for( size_t f = 0; f < N; ++f )
        offsets[f + 1] = offsets[f] + static_cast< size_t >( mds[f].max_levels + mds[f].extra_levels );
    std::vector< int64_t > big_iv( offsets[N], 0 );

    // encoding pass: the same values again, each into its own sum's integer vector
#ifdef _OPENMP
#pragma omp parallel for schedule( dynamic ) if( threaded )
#endif
    for( long gl = 0; gl < (long)ngroups; ++gl )
    {
        const size_t g = (size_t)gl;
        Encoder enc[kMaxGroup];
        bool any = false;
        for( size_t k = 0; k < gsize; ++k )
        {
            enc[k].init( mds[g * gsize + k] );
            any = any || enc[k].active;
        }
        if( !any ) continue;
        double out[kMaxGroup];
        for( size_t i = 0; i < n; ++i )
        {
            if( mk && mk[i] < 0 ) continue;
            gen( g, i, out );
            for( size_t k = 0; k < gsize; ++k )
                enc[k].add( out[k], i );
        }
        for( size_t k = 0; k < gsize; ++k )
            if( enc[k].active ) enc[k].finish( big_iv.data() + offsets[g * gsize + k] );
    }
    batch_finish( big_iv, mds, offsets, gsums, threaded );
}

}  // namespace moab

#endif  // MOAB_INTEGER_REPROSUM_HPP
