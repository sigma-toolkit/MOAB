/*
 * ReproLimiterDetail.hpp -- shared by the source files of moab::ReproLimiter, not installed.
 */

#ifndef MOAB_REPRO_LIMITER_DETAIL_HPP
#define MOAB_REPRO_LIMITER_DETAIL_HPP

#include "moab/Remapping/ReproLimiter.hpp"

#include <algorithm>
#include <limits>
#include <vector>

namespace moab
{

namespace limiter_detail
{
    // Tolerances below are small multiples of kEps times a magnitude. They only decide whether a difference is
    // roundoff, and they are compared with numbers that are themselves the same on every partition.
    constexpr double kInf = std::numeric_limits< double >::infinity();
    constexpr double kEps = std::numeric_limits< double >::epsilon();
    // Message tags. Up and down sweeps add the level to theirs, and a tree of 2^31 cells has 17 levels.
    constexpr int kTagUp = 7410, kTagDown = 7450, kTagHalo = 7490, kTagFlag = 7491;

    // Order of the comparisons matters only for NaN, which no caller passes.
    inline double clampd( double v, double lo, double hi )
    {
        return v < lo ? lo : ( v > hi ? hi : v );
    }

    /// Work arrays of share_mass, kept by the caller so that they are allocated once per sweep.
    struct ShareScratch
    {
        // used in the ReproLimiter*.cpp files; header-only analysis misses those reads
        // cppcheck-suppress unusedStructMember
        std::vector< double > breakpoints, zero, inf;
    };

    // Spread mass M over n members with masses m, bounds [lo, hi] (as masses) and areas w.
    // Feasible: closest to m in the area weighted norm. Infeasible: conservation wins and the bounds move.
    // Too much mass: members are filled to hi, then the lowest mean upper bounds rise to a common level.
    // Too little: the mirror image.
    void share_mass( int n,
                     const double* m,
                     const double* lo,
                     const double* hi,
                     const double* w,
                     double M,
                     double* x,
                     ShareScratch& s );

}  // namespace limiter_detail

// Setup only: every rank sends a (possibly empty) list to every rank.
template < typename T >
void ReproLimiter::AllToAll( const std::vector< std::vector< T > >& out, std::vector< std::vector< T > >& in ) const
{
    in.assign( m_size, std::vector< T >() );
    if( m_size == 1 )
    {
        in[0] = out[0];
        return;
    }
#ifdef MOAB_HAVE_MPI
    std::vector< int > ns( m_size ), nr( m_size ), ds( m_size + 1, 0 ), dr( m_size + 1, 0 );
    for( int p = 0; p < m_size; ++p )
        ns[p] = (int)( out[p].size() );
    MPI_Alltoall( ns.data(), 1, MPI_INT, nr.data(), 1, MPI_INT, m_comm );
    for( int p = 0; p < m_size; ++p )
    {
        ds[p + 1] = ds[p] + ns[p];
        dr[p + 1] = dr[p] + nr[p];
    }
    std::vector< T > sb( ds[m_size] ), rb( dr[m_size] );
    for( int p = 0; p < m_size; ++p )
        std::copy( out[p].begin(), out[p].end(), sb.begin() + ds[p] );
    MPI_Datatype type;
    MPI_Type_contiguous( (int)sizeof( T ), MPI_BYTE, &type );
    MPI_Type_commit( &type );
    MPI_Alltoallv( sb.data(), ns.data(), ds.data(), type, rb.data(), nr.data(), dr.data(), type, m_comm );
    MPI_Type_free( &type );
    for( int p = 0; p < m_size; ++p )
        in[p].assign( rb.begin() + dr[p], rb.begin() + dr[p + 1] );
#endif
}

}  // namespace moab

#endif  // MOAB_REPRO_LIMITER_DETAIL_HPP
