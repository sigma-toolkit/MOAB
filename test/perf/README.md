# SpMV / SpMM weight-application performance tests

Scripts for timing `iMOAB_ApplyScalarProjectionWeights` on one MPI task across OpenMP thread
counts and field counts, and for checking that every path is bit-for-bit identical to the
per-field SpMV loop. They drive `imoab_spmv_bench` (built with the tests when TempestRemap and
Eigen are enabled; not a ctest).

## Build

An OpenMP build is needed for thread counts above 1:

    cmake -S <moab src> -B <build> -DENABLE_MPI=ON -DENABLE_TEMPESTREMAP=ON -DENABLE_OPENMP=ON \
          -DEIGEN3_DIR=... -DTEMPESTREMAP_DIR=... <netcdf/hdf5 options>
    make -C <build> -j imoab_spmv_bench imoab_spmv_bfb

(autotools: `--enable-openmp`). On Apple clang add the libomp hints described in the
top-level build notes; on LCF machines the vendor compilers find OpenMP without help.

## Inputs

Two meshes (`.h5m`) and, for production-size cases, a precomputed map in classic or cdf5
NetCDF (NetCDF-4 maps: `nccopy -k cdf5 in.nc out.nc`). Without `-w` the bench computes the map
online, which is fine for per-rank-sized cases but slow for whole-globe ones. A conservative map
can be produced in parallel with mbtempest, e.g.

    mpiexec -n 8 mbtempest -t 5 -w -l atm.p8.h5m -l ocn.p8.h5m -m fv -o 1 -m fv -o 1 \
            -g GLOBAL_ID -g GLOBAL_ID -f map_atm_to_ocn.nc

## Run a sweep

    test/perf/spmv_sweep.sh -b <build>/bin/imoab_spmv_bench -t atm.h5m -m ocn.h5m -w map.nc \
        -L "<one-task launcher>" -T "1 2 4 8 12" -F "1 2 4 8 16 32 64" -n 6 -l <label> -o <label>.csv

`-L` is whatever launches one task with all its cores (see `-h` for Perlmutter, Frontier,
Polaris and Aurora examples). Each run prints one line; the CSV gets `per_field` and `batched`
rows with min/avg/max call times, the `[BFB]` verdict and the reorder decision. `-r 0` forces
the natural row order and `-r 1` forces the reordering, to A/B the two on one map.

## Plot and tabulate

    python3 test/perf/spmv_plot.py <label1>.csv <label2>.csv -o <prefix>

prints a markdown table per label (batched ms/call for threads x nfields, with the speedup over
the single-thread per-field loop) and writes `<prefix>_time.png` and `<prefix>_perfield.png`.

## Bit-for-bit across rank counts

`imoab_spmv_bfb` writes per-kernel digests sorted by global id. Compare runs with different
rank/thread counts only with maps loaded from disk, since online map generation drifts at the
1e-15 level between rank counts:

    mpiexec -n 1 <build>/bin/imoab_spmv_bfb --write_maps maps --digest_prefix ref
    OMP_NUM_THREADS=4 mpiexec -n 2 <build>/bin/imoab_spmv_bfb -l maps_lo.nc -h maps_hi.nc \
        --digest_prefix p2t4 --apply_iterations 50
    cmp ref_hi_1.txt p2t4_hi_2.txt   # likewise lo, dual, batch0, batch11

`--apply_iterations` adds a `[TIME]` line for the 12-field apply. `MOAB_SPMV_REORDER=1` forces
the reordered kernel; `MOAB_SPMV_BATCHED=0` forces the per-field loop; `MOAB_SPMV_VERBOSE=1`
prints each map's reorder decision.
