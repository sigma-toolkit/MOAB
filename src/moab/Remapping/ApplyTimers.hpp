/*
 * ApplyTimers.hpp
 *
 * Opt-in sub-phase timers for weight application and the coupler data exchange, to attribute the
 * cost of iMOAB_ApplyScalarProjectionWeights (SpMV vs. CAAS limiter vs. collectives) and of
 * iMOAB_FreeSenderBuffers (waiting for sends vs. freeing buffers) inside MOAB.
 *
 * Enabled by setting MOAB_APPLY_TIMERS in the environment (any value) on every rank; otherwise each
 * timer point costs one predictable branch. Times accumulate per process and are reduced over ranks
 * (min / avg / max of the per-rank totals) and printed by rank 0 in iMOAB_Finalize.
 *
 * A PhaseClock charges the time between two consecutive next() calls to the phase named in the
 * first one, so a sequence of phases is timed with one call at each boundary. Time spent in a
 * collective includes waiting for the slowest rank to arrive: imbalance upstream shows up there.
 */
#ifndef MOAB_APPLY_TIMERS_HPP
#define MOAB_APPLY_TIMERS_HPP

#include <chrono>
#include <cstdlib>

namespace moab
{
namespace apply_timers
{

    enum Phase
    {
        APPLY_PLAIN = 0,       // iMOAB_ApplyScalarProjectionWeights without CAAS (whole call)
        APPLY_CAAS,            // iMOAB_ApplyScalarProjectionWeights with dual-map CAAS (whole call)
        CAAS_TAG_IO,           // source/target tag reads and writes inside the dual-map apply
        CAAS_HI_SPMV,          // high-order SpMV
        CAAS_LO_SPMV,          // low-order SpMVs (field and normalization)
        CAAS_BOUNDS,           // per-row bounds from the stencil (local)
        CAAS_COLLECTIVES,      // MPI reductions inside the limiter (includes waiting for other ranks)
        CAAS_LIMITER,          // remaining local limiter work (clip, capacities, redistribution)
        CAAS_ROWBOUNDS_DIAG,   // iMOAB diagnostic per-row bounds tags written after the CAAS apply
        FREE_WAIT,             // iMOAB_FreeSenderBuffers: waiting for outstanding sends
        FREE_DEALLOC,          // iMOAB_FreeSenderBuffers: releasing buffers and requests
        // Details, timed by their own clocks inside the phases above (they overlap those phases)
        D_TAG_MOAB,            // tag I/O: MOAB calls (tag_get_data / tag_set_data / tag_iterate)
        D_TAG_REORDER,         // tag I/O: copy between the apply order and the tag storage order
        D_SPMM_GATHER,         // batched SpMM: source values into the column-major block
        D_SPMM_KERNEL,         // batched SpMM: sparse times dense block
        D_SPMM_SCATTER,        // batched SpMM: products into the target values
        D_LIM_SETUP,           // limiter: sizing and initializing the work arrays
        D_LIM_TAGS,            // limiter: norm8wt and aream reads, target areas
        D_LIM_MASK,            // limiter: y_lo == 0 masking and local global bounds
        D_LIM_CLIP,            // limiter: bound scaling, clip, per-row CAAS quantities
        D_LIM_REDIST,          // limiter: redistribution and final clip
        NUM_PHASES
    };

    inline const char* name( int p )
    {
        static const char* names[NUM_PHASES] = { "apply (no CAAS), whole call",
                                                 "apply with dual-map CAAS, whole call",
                                                 "  CAAS: tag get/set",
                                                 "  CAAS: high-order SpMV",
                                                 "  CAAS: low-order SpMVs",
                                                 "  CAAS: row bounds (local)",
                                                 "  CAAS: collectives (incl. wait)",
                                                 "  CAAS: limiter (local)",
                                                 "  CAAS: diagnostic bounds tags (iMOAB)",
                                                 "free sender buffers: wait",
                                                 "free sender buffers: dealloc",
                                                 "  detail: tag I/O, MOAB calls",
                                                 "  detail: tag I/O, reorder copy",
                                                 "  detail: SpMM gather",
                                                 "  detail: SpMM kernel",
                                                 "  detail: SpMM scatter",
                                                 "  detail: limiter, array setup",
                                                 "  detail: limiter, norm8wt/aream",
                                                 "  detail: limiter, mask + bounds",
                                                 "  detail: limiter, clip + sums in",
                                                 "  detail: limiter, redistribute" };
        return names[p];
    }

    struct Stat
    {
        double seconds = 0.0;
        long calls     = 0;
    };

    inline Stat* stats()
    {
        static Stat s[NUM_PHASES];
        return s;
    }

    inline bool enabled()
    {
        static const bool on = ( std::getenv( "MOAB_APPLY_TIMERS" ) != nullptr );
        return on;
    }

    inline double now()
    {
        return std::chrono::duration< double >( std::chrono::steady_clock::now().time_since_epoch() ).count();
    }

    // Times one phase for the lifetime of the object
    class Scope
    {
      public:
        explicit Scope( Phase p ) : phase( p ), on( enabled() ), t0( on ? now() : 0.0 ) {}
        ~Scope()
        {
            if( on )
            {
                stats()[phase].seconds += now() - t0;
                stats()[phase].calls++;
            }
        }

      private:
        Phase phase;
        bool on;
        double t0;
    };

    // Times a sequence of phases: next(p) closes the running phase and opens p
    class PhaseClock
    {
      public:
        PhaseClock() : on( enabled() ) {}
        ~PhaseClock()
        {
            stop();
        }
        void next( Phase p )
        {
            if( !on ) return;
            const double t = now();
            if( running ) stats()[current].seconds += t - t0;
            if( !running || current != p ) stats()[p].calls++;
            current = p;
            t0      = t;
            running = true;
        }
        void stop()
        {
            if( on && running ) stats()[current].seconds += now() - t0;
            running = false;
        }

      private:
        bool on;
        bool running  = false;
        Phase current = APPLY_PLAIN;
        double t0     = 0.0;
    };

}  // namespace apply_timers
}  // namespace moab

#endif  // MOAB_APPLY_TIMERS_HPP
