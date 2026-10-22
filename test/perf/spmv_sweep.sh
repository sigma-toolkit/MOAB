#!/usr/bin/env bash
# Sweep OpenMP thread counts x field counts for imoab_spmv_bench on one MPI task and collect a CSV.
#
#   spmv_sweep.sh -b <imoab_spmv_bench> -t <atm mesh> -m <ocn mesh> [-w <map file>] [options]
#
#   -b  path to the imoab_spmv_bench binary (OpenMP-enabled build for thread counts > 1)
#   -t  source (atmosphere) mesh .h5m      -m  target (ocean) mesh .h5m
#   -w  precomputed map file (.nc, classic/cdf5); omitted => the bench computes the map online
#   -L  launcher for ONE task; default "mpiexec -n 1". Examples:
#         Perlmutter   -L "srun -n 1 -c 128 --cpu-bind=cores"
#         Frontier     -L "srun -n 1 -c 56 --cpu-bind=cores"
#         Polaris      -L "mpiexec -n 1 --ppn 1 --depth 32 --cpu-bind depth"
#         Aurora       -L "mpiexec -n 1 --ppn 1 --depth 52 --cpu-bind depth"
#   -T  thread counts            (default "1 2 4 8 12")
#   -F  field counts             (default "1 2 4 8 16 32 64")
#   -n  timed apply calls per run (default 6; the CSV keeps min/avg/max)
#   -r  MOAB_SPMV_REORDER: auto (unset), 0 or 1   (default auto)
#   -l  label for the CSV rows   (default: map file basename or "online")
#   -o  CSV output path          (default spmv_sweep_<label>.csv, appended to)
#   -s  pass --se to the bench (spectral-element source with GLOBAL_DOFS)
#
# Every run prints one summary line; the CSV gets two rows per run (per_field and batched):
#   label,map,threads,nfields,iterations,reorder,path,min_us,avg_us,max_us,bfb,locality,decision
# Plot and tabulate with: spmv_plot.py <csv...> -o <prefix>
set -u
BENCH=""; ATM=""; OCN=""; MAP=""; LAUNCH="mpiexec -n 1"
THREADS="1 2 4 8 12"; NFIELDS="1 2 4 8 16 32 64"; ITERS=6; REORDER="auto"; LABEL=""; OUT=""; SE=""
while getopts "b:t:m:w:L:T:F:n:r:l:o:sh" opt; do
  case $opt in
    b) BENCH=$OPTARG;; t) ATM=$OPTARG;; m) OCN=$OPTARG;; w) MAP=$OPTARG;; L) LAUNCH=$OPTARG;;
    T) THREADS=$OPTARG;; F) NFIELDS=$OPTARG;; n) ITERS=$OPTARG;; r) REORDER=$OPTARG;; l) LABEL=$OPTARG;;
    o) OUT=$OPTARG;; s) SE="--se";; h) sed -n '2,30p' "$0"; exit 0;;
    *) echo "bad option; see -h" >&2; exit 2;;
  esac
done
[ -x "$BENCH" ] || { echo "bench binary not found/executable: '$BENCH'" >&2; exit 2; }
[ -f "$ATM" ] && [ -f "$OCN" ] || { echo "mesh file missing: '$ATM' / '$OCN'" >&2; exit 2; }
[ -z "$MAP" ] || [ -f "$MAP" ] || { echo "map file missing: '$MAP'" >&2; exit 2; }
[ -n "$LABEL" ] || { if [ -n "$MAP" ]; then LABEL=$(basename "$MAP" .nc); else LABEL=online; fi; }
[ -n "$OUT" ] || OUT="spmv_sweep_${LABEL}.csv"
MAPOPT=""; [ -n "$MAP" ] && MAPOPT="--map_file $MAP"
case "$REORDER" in auto) unset MOAB_SPMV_REORDER;; *) export MOAB_SPMV_REORDER=$REORDER;; esac
export MOAB_SPMV_VERBOSE=1
export OMP_PROC_BIND=${OMP_PROC_BIND:-spread} OMP_PLACES=${OMP_PLACES:-cores}

[ -s "$OUT" ] || echo "label,map,threads,nfields,iterations,reorder,path,min_us,avg_us,max_us,bfb,locality,decision" > "$OUT"
echo "# sweep: label=$LABEL threads=[$THREADS] nfields=[$NFIELDS] iters=$ITERS reorder=$REORDER launcher='$LAUNCH' -> $OUT"
for T in $THREADS; do
  for NF in $NFIELDS; do
    OMP_NUM_THREADS=$T $LAUNCH "$BENCH" -t "$ATM" -m "$OCN" $MAPOPT $SE --nfields "$NF" --iterations "$ITERS" 2>&1 \
    | awk -v L="$LABEL" -v M="${MAP:-online}" -v T="$T" -v NF_="$NF" -v IT="$ITERS" -v R="$REORDER" -v OUT="$OUT" '
      function num(s) { sub(/^[a-z]+=/, "", s); return s + 0 }
      /\[BENCH\] per_field/ { pmin = num($6); pavg = num($7); pmax = num($8) }
      /\[BENCH\] batched/   { bmin = num($6); bavg = num($7); bmax = num($8) }
      /\[BFB\]/             { bfb = $6 }
      /batched apply:/      { loc = $0; sub(/.*gather locality /, "", loc); dec = loc; sub(/ ->.*/, "", loc); sub(/.*-> /, "", dec) }
      /rror|ERROR|Abort/    { err = err " | " $0 }
      END {
        if( bmin == "" ) { printf "%-24s thr=%-2d nf=%-3d FAILED%s\n", L, T, NF_, err; exit 1 }
        printf "%s,%s,%d,%d,%d,%s,per_field,%.1f,%.1f,%.1f,%s,%s,%s\n", L, M, T, NF_, IT, R, pmin, pavg, pmax, bfb, loc, dec >> OUT
        printf "%s,%s,%d,%d,%d,%s,batched,%.1f,%.1f,%.1f,%s,%s,%s\n",   L, M, T, NF_, IT, R, bmin, bavg, bmax, bfb, loc, dec >> OUT
        printf "%-24s thr=%-2d nf=%-3d per_field min %9.1f us | batched min %9.1f us (%7.1f us/field) | speedup %5.2fx %s %s\n",
               L, T, NF_, pmin, bmin, bmin / NF_, pmin / bmin, bfb, dec
      }'
  done
done
