#!/usr/bin/env bash
#
# run_build_matrix.sh -- full (compile + install + functional check) tests of
# install-moab.sh across TPL configurations.
#
# Usage:
#   run_build_matrix.sh [--list] [--workdir=DIR] [--src-dir=MOAB_SRC] [--jobs=N] CONFIG...
#
# Each CONFIG is built in $WORKDIR/<CONFIG>/ with its own prefix and build
# tree (TPL tarballs are shared through $WORKDIR/tpl-archives). After a
# successful install the runner checks that MOAB recorded exactly the
# expected feature set in MOABConfig.h, compiles + runs a downstream program
# against the installed moab.make (catches missing TPL link deps of static
# builds), and exercises the TPLs through MOAB's tools:
#   TempestRemap+Eigen3 -> mbtempest generates a cubed-sphere mesh
#   NetCDF              -> mbconvert to ExodusII and back
#   METIS / Zoltan      -> mbpart with each partitioner
#   parallel HDF5       -> 2-rank parallel read + write of the partitioned mesh
# Results go to $WORKDIR/results.tsv and a summary table on stdout.
# A config fails if any downstream consumer (moab.make, pkg-config, the three
# CMake styles) fails to build or run; STRICT_CONSUMERS=no reports those only.
#
# Without --src-dir, configs build MOAB from a clone of $MATRIX_MOAB_BRANCH
# (default master) prepared once in $WORKDIR/moab-src with autoreconf already
# run -- except configs that test the script's own git-clone path. The
# install-moab.sh under test is always the one next to this directory.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT="$(dirname "$HERE")/install-moab.sh"
WORKDIR="${WORKDIR:-$PWD/matrix}"
SRC_DIR=""
JOBS="${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"

# --------------------------------------------------------------------------
# Configuration table
#   name | description | install-moab.sh args | expected MOAB features
# Features: MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN
#           TEMPESTREMAP EIGEN3 (anything not listed must be absent)
# Placeholders: @ROOTS_FROM:<cfg>@ expands to env-var root assignments
# (handled specially below); @SYS@ marks the distro-package config.
# --------------------------------------------------------------------------
config_table() {
cat <<'EOF'
C01|autotools, parallel, standalone defaults (HDF5, METIS, Eigen3)|--build-system=autotools|MPI HDF5 HDF5_PARALLEL METIS EIGEN3
C02|cmake, parallel, defaults + --with-e3sm-tpls (PnetCDF without NetCDF-C, with TempestRemap)|--build-system=cmake --with-e3sm-tpls|MPI HDF5 HDF5_PARALLEL PNETCDF METIS ZOLTAN TEMPESTREMAP EIGEN3
C03|autotools, parallel, --download-all|--build-system=autotools --download-all|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C04|cmake, parallel, --download-all|--build-system=cmake --download-all|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C05|autotools, serial, defaults + NetCDF on demand|--build-system=autotools --serial-build --download-netcdf|HDF5 NETCDF METIS EIGEN3
C06|cmake, serial, --download-all|--build-system=cmake --serial-build --download-all|HDF5 NETCDF METIS TEMPESTREMAP EIGEN3
C07|autotools, parallel, no TPLs (--without-default-tpls)|--build-system=autotools --without-default-tpls|MPI
C08|cmake, serial, no TPLs|--build-system=cmake --serial-build --without-default-tpls|
C09|autotools, every TPL from *_ROOT env vars (TPLs of C04)|--build-system=autotools @ROOTS_FROM:C04@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C09c|cmake, every TPL from --<tpl>-root flags (TPLs of C04)|--build-system=cmake @ROOTFLAGS_FROM:C04@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C10|autotools, distro HDF5/NetCDF/PnetCDF/METIS/ParMETIS/Eigen via *_ROOT, Zoltan+TempestRemap built|--build-system=autotools --with-e3sm-tpls @SYS@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C10c|cmake, same distro roots as C10|--build-system=cmake --with-e3sm-tpls @SYS@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C11|autotools, MPICH, shared-only, --download-all|--build-system=autotools --no-static --download-all @MPICH@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C12|cmake, shared+static, standalone defaults|--build-system=cmake --shared|MPI HDF5 HDF5_PARALLEL METIS EIGEN3
C13|autotools, GCC 14 toolchain, --download-all|--build-system=autotools --download-all @GCC14@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C14|cmake (CMake 4.x), defaults + ParMETIS on demand (METIS from its build)|--build-system=cmake --download-parmetis @CMAKE4@|MPI HDF5 HDF5_PARALLEL METIS PARMETIS EIGEN3
C15|resume/incremental sequence on top of C01 (rebuild cascades HDF5 -> NetCDF)|@RESUME:C01@|MPI HDF5 HDF5_PARALLEL NETCDF METIS EIGEN3
C16|script-managed git clone of MOAB master, no TPLs|--build-system=autotools --without-default-tpls @CLONE@|MPI
C17|autotools, clang/clang++ via MPI wrappers, --download-all|--build-system=autotools --download-all @CLANG@|MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3
C18|autotools, serial, distro serial HDF5/NetCDF via env + METIS env|--build-system=autotools --serial-build @SYSSERIAL@|HDF5 NETCDF METIS EIGEN3
C19|autotools, parallel, defaults + --with-e3sm-tpls (PnetCDF without NetCDF-C, with TempestRemap)|--build-system=autotools --with-e3sm-tpls|MPI HDF5 HDF5_PARALLEL PNETCDF METIS ZOLTAN TEMPESTREMAP EIGEN3
EOF
}

log()  { printf '[matrix] %s\n' "$*" >&2; }

for a in "$@"; do
    case "$a" in
        --list) config_table | awk -F'|' '{printf "%-5s %s\n", $1, $2}'; exit 0 ;;
    esac
done
CONFIGS=()
for a in "$@"; do
    case "$a" in
        --workdir=*) WORKDIR="${a#*=}" ;;
        --src-dir=*) SRC_DIR="${a#*=}" ;;
        --jobs=*)    JOBS="${a#*=}" ;;
        --check-prefix=*) CHECK_PREFIX="${a#*=}" ;;
        --expect=*)  EXPECT="${a#*=}" ;;
        --mpiexec=*) MPIEXEC="${a#*=}" ;;
        --list)      ;;
        -*)          echo "unknown option $a" >&2; exit 2 ;;
        *)           CONFIGS+=( "$a" ) ;;
    esac
done
[[ ${#CONFIGS[@]} -gt 0 || -n "${CHECK_PREFIX:-}" ]] || { echo "usage: $0 [--workdir=DIR] [--src-dir=DIR] CONFIG... (--list to see configs)" >&2; exit 2; }
mkdir -p "$WORKDIR"; WORKDIR="$(cd "$WORKDIR" && pwd)"
ARCHIVES="$WORKDIR/tpl-archives"; mkdir -p "$ARCHIVES"
RESULTS="$WORKDIR/results.tsv"
[[ -f "$RESULTS" ]] || printf 'config\tresult\tminutes\tdetail\n' > "$RESULTS"

# OpenMPI refuses to run as root without these; harmless otherwise.
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
export OMPI_MCA_rmaps_base_oversubscribe=1 PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe

prepare_src() {
    [[ -n "$SRC_DIR" ]] && return 0
    # MOAB itself is built from $MATRIX_MOAB_BRANCH (default master -- what
    # install-moab.sh clones for users), prepared once and shared by configs.
    SRC_DIR="$WORKDIR/moab-src"
    if [[ ! -x "$SRC_DIR/configure" ]]; then
        log "preparing MOAB ${MATRIX_MOAB_BRANCH:-master} source at $SRC_DIR (autoreconf once, shared by all configs)"
        rm -rf "$SRC_DIR"
        git clone -q --depth 1 -b "${MATRIX_MOAB_BRANCH:-master}" "${MATRIX_MOAB_REPO:-https://bitbucket.org/fathomteam/moab.git}" "$SRC_DIR" \
            || { log "git clone of MOAB failed"; exit 2; }
        (cd "$SRC_DIR" && autoreconf -fi >"$WORKDIR/autoreconf.log" 2>&1) || { log "autoreconf failed (see $WORKDIR/autoreconf.log)"; exit 2; }
    fi
}

cfg_field() { config_table | awk -F'|' -v c="$1" -v f="$2" '$1==c {print $f}'; }

# --------------------------------------------------------------------------
# Expected-feature and functional checks
# --------------------------------------------------------------------------
ALL_FEATURES="MPI HDF5 HDF5_PARALLEL NETCDF PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP EIGEN3"
check_features() {
    local prefix="$1" expect=" $2 " hdr f bad=""
    hdr="$prefix/include/moab/MOABConfig.h"
    [[ -f "$hdr" ]] || { echo "no $hdr"; return 1; }
    for f in $ALL_FEATURES; do
        local have=no
        # autotools writes "1", CMake writes "ON"
        grep -qE "^#define MOAB_HAVE_${f}([[:space:]]+(1|ON|on|TRUE|true))?[[:space:]]*\$" "$hdr" && have=yes
        if [[ "$expect" == *" $f "* ]]; then
            [[ "$have" == yes ]] || bad="$bad missing:$f"
        else
            [[ "$have" == no ]] || bad="$bad unexpected:$f"
        fi
    done
    [[ -z "$bad" ]] || { echo "feature mismatch:$bad"; return 1; }
}

write_downstream_src() {
cat > "$1/downstream.cpp" <<'EOF'
// Downstream consumer of an installed MOAB: build a small hex mesh, write it,
// read it back. Under MPI with parallel HDF5 and a partitioned input file,
// also do a parallel read + parallel write.
#include "moab/Core.hpp"
#include "moab/MOABConfig.h"
#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#include "moab/ParallelComm.hpp"
#endif
#include <cstdio>
#include <cstring>
#include <string>
using namespace moab;
#define CHK(x, m) do { if (MB_SUCCESS != (x)) { std::fprintf(stderr, "FAILED: %s\n", m); return 1; } } while (0)
int main(int argc, char** argv) {
    int rank = 0;
#ifdef MOAB_HAVE_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
    std::string ext = argc > 1 ? argv[1] : "vtk";
    if (argc > 2) {  // parallel read of a partitioned file, parallel write
#ifdef MOAB_HAVE_MPI
        Core mb;
        ParallelComm pc(&mb, MPI_COMM_WORLD);
        CHK(mb.load_file(argv[2], 0, "PARALLEL=READ_PART;PARTITION=PARALLEL_PARTITION;PARALLEL_RESOLVE_SHARED_ENTS"), "parallel read");
        CHK(mb.write_file("par_out.h5m", 0, "PARALLEL=WRITE_PART"), "parallel write");
        if (rank == 0) std::printf("DOWNSTREAM_PARALLEL_OK\n");
        MPI_Finalize();
        return 0;
#else
        return 1;
#endif
    }
    if (rank == 0) {
        Core mb;
        double c[24] = {0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1, 1,0,1, 1,1,1, 0,1,1};
        Range verts;
        CHK(mb.create_vertices(c, 8, verts), "create_vertices");
        EntityHandle conn[8]; int i = 0;
        for (Range::iterator it = verts.begin(); it != verts.end(); ++it) conn[i++] = *it;
        EntityHandle hex;
        CHK(mb.create_element(MBHEX, conn, 8, hex), "create_element");
        std::string fn = "downstream." + ext;
        CHK(mb.write_file(fn.c_str()), "write_file");
        Core mb2;
        CHK(mb2.load_file(fn.c_str()), "load_file");
        int n = 0;
        CHK(mb2.get_number_entities_by_type(0, MBHEX, n), "count");
        if (n != 1) { std::fprintf(stderr, "FAILED: expected 1 hex, got %d\n", n); return 1; }
        std::printf("DOWNSTREAM_OK %s\n", fn.c_str());
    }
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return 0;
}
EOF
cat > "$1/Makefile" <<'EOF'
include $(MOAB_MAKE)
downstream: downstream.cpp
	$(MOAB_CXX) $(MOAB_CXXFLAGS) $(MOAB_CPPFLAGS) $(MOAB_INCLUDES) -o $@ $< $(MOAB_LIBS_LINK)
EOF
}

functional_checks() {
    local prefix="$1" feats=" $2 " dir="$3" mpiexec="$4"
    local bin="$prefix/bin" ext=vtk
    [[ "$feats" == *" HDF5 "* ]] && ext=h5m
    mkdir -p "$dir"; write_downstream_src "$dir"
    ( cd "$dir" && make -s MOAB_MAKE="$prefix/lib/moab.make" downstream ) > "$dir/downstream-build.log" 2>&1 \
        || { echo "downstream compile/link failed: $(tail -5 "$dir/downstream-build.log" | tr '\n' ' ')"; return 1; }
    local runner=()
    [[ "$feats" == *" MPI "* ]] && runner=( "$mpiexec" -n 1 )
    ( cd "$dir" && ${runner[@]+"${runner[@]}"} ./downstream "$ext" ) > "$dir/downstream-run.log" 2>&1 \
        && grep -q DOWNSTREAM_OK "$dir/downstream-run.log" \
        || { echo "downstream run failed: $(tail -5 "$dir/downstream-run.log" | tr '\n' ' ')"; return 1; }
    local done_list="downstream($ext)"
    # An installed tool starts without LD_LIBRARY_PATH: it finds libMOAB (when
    # shared) and the shared TPLs through its run path.
    ( cd "$dir" && env -u LD_LIBRARY_PATH ${runner[@]+"${runner[@]}"} "$bin/mbsize" -h ) > "$dir/mbsize.log" 2>&1 \
        || { echo "installed mbsize does not start: $(grep -m1 -E 'error while loading|not found' "$dir/mbsize.log")"; return 1; }
    done_list="$done_list tool-runpath"
    # Every way a downstream project can consume the install: moab.make,
    # pkg-config, and CMake (MOAB::MOAB, MOAB, MOAB_* variables).
    local ds; ds="$(WORK="$dir/consumers" bash "$HERE/downstream/check_downstream.sh" "$prefix" "$mpiexec" 2>&1)"
    local ds_sum; ds_sum="$(grep -E '^  (ok|FAIL) ' <<<"$ds" | awk '{n=$2; sub(/:$/, "", n); print n"="$1}' | tr '\n' ' ')"
    done_list="$done_list consumers[${ds_sum% }]"
    if [[ "${STRICT_CONSUMERS:-yes}" == yes ]] && ! grep -q "^DOWNSTREAM: \([0-9]*\)/\1 passed" <<<"$ds"; then
        echo "downstream consumers incomplete: $ds_sum"; return 1
    fi
    if [[ "$feats" == *" TEMPESTREMAP "* ]]; then
        ( cd "$dir" && "$bin/mbtempest" -t 0 -r 6 -f "cs.$ext" ) > "$dir/mbtempest.log" 2>&1 && [[ -s "$dir/cs.$ext" ]] \
            || { echo "mbtempest failed: $(tail -5 "$dir/mbtempest.log" | tr '\n' ' ')"; return 1; }
        done_list="$done_list mbtempest"
        if [[ "$feats" == *" NETCDF "* ]]; then
            ( cd "$dir" && "$bin/mbconvert" "cs.$ext" cs.exo && "$bin/mbconvert" cs.exo "cs_rt.$ext" ) > "$dir/exodus.log" 2>&1 \
                || { echo "ExodusII (NetCDF) round trip failed: $(tail -5 "$dir/exodus.log" | tr '\n' ' ')"; return 1; }
            done_list="$done_list exodus-roundtrip"
        fi
        if [[ "$feats" == *" METIS "* ]]; then
            ( cd "$dir" && ${runner[@]+"${runner[@]}"} "$bin/mbpart" 2 -m ML_KWAY "cs.$ext" "part_metis.$ext" ) > "$dir/mbpart-metis.log" 2>&1 \
                || { echo "mbpart (METIS) failed: $(tail -5 "$dir/mbpart-metis.log" | tr '\n' ' ')"; return 1; }
            done_list="$done_list mbpart-metis"
        fi
        if [[ "$feats" == *" ZOLTAN "* ]]; then
            ( cd "$dir" && ${runner[@]+"${runner[@]}"} "$bin/mbpart" 2 -z RCB "cs.$ext" "part_zoltan.$ext" ) > "$dir/mbpart-zoltan.log" 2>&1 \
                || { echo "mbpart (Zoltan) failed: $(tail -5 "$dir/mbpart-zoltan.log" | tr '\n' ' ')"; return 1; }
            done_list="$done_list mbpart-zoltan"
        fi
        if [[ "$feats" == *" HDF5_PARALLEL "* ]]; then
            local pf=""
            [[ -s "$dir/part_zoltan.h5m" ]] && pf=part_zoltan.h5m
            [[ -s "$dir/part_metis.h5m" ]] && pf=part_metis.h5m
            if [[ -n "$pf" ]]; then
                ( cd "$dir" && "$mpiexec" -n 2 ./downstream h5m "$pf" ) > "$dir/parallel-io.log" 2>&1 \
                    && grep -q DOWNSTREAM_PARALLEL_OK "$dir/parallel-io.log" \
                    || { echo "2-rank parallel HDF5 read/write failed: $(tail -8 "$dir/parallel-io.log" | tr '\n' ' ')"; return 1; }
                done_list="$done_list parallel-hdf5-io(np=2)"
            fi
        fi
    fi
    echo "$done_list"
}

# --------------------------------------------------------------------------
# Special-config environment
# --------------------------------------------------------------------------
sys_roots_env() {
    # Ubuntu/Debian distro packages: libhdf5-openmpi-dev libnetcdf-mpi-dev
    # libpnetcdf-dev libmetis-dev libparmetis-dev libeigen3-dev
    local a=/usr/lib/x86_64-linux-gnu
    printf '%s\n' "HDF5_ROOT=$a/hdf5/openmpi" "NETCDF_ROOT=$a/netcdf/mpi" \
        "PNETCDF_ROOT=/usr" "METIS_ROOT=/usr" "PARMETIS_ROOT=/usr" "EIGEN_ROOT=/usr/include/eigen3"
}

run_install() {   # run_install <logfile> <args...>   (env given by caller)
    local logf="$1"; shift
    bash "$SCRIPT" "$@" >>"$logf" 2>&1
}

run_config() {
    local c="$1" desc args expect t0 t1 result detail=""
    desc="$(cfg_field "$c" 2)"; args="$(cfg_field "$c" 3)"; expect="$(cfg_field "$c" 4)"
    [[ -n "$desc" ]] || { log "unknown config $c"; printf '%s\tUNKNOWN\t0\t\n' "$c" >> "$RESULTS"; return 1; }
    local cdir="$WORKDIR/$c"
    # Resumable across interruptions (container restarts): a config with a
    # recorded result is skipped (RERUN=yes forces it); an interrupted one is
    # re-run in place, so install-moab.sh resumes its finished TPLs instead
    # of starting over. Results are still only recorded for complete runs.
    if [[ "${RERUN:-no}" != "yes" ]] && awk -F'\t' -v c="$c" '$1==c {f=1} END {exit !f}' "$RESULTS"; then
        log "=== $c: already has a result in $RESULTS (RERUN=yes to repeat)"; return 0
    fi
    if [[ "${RERUN:-no}" == "yes" || ! -d "$cdir" || "$args" == *@RESUME:* ]]; then
        rm -rf "$cdir"
    else
        # TPL installs are reused (install-moab.sh checks their markers and
        # fingerprints), but MOAB's half-built tree is not: a hard kill can
        # leave a truncated object or archive that make considers current.
        log "=== $c: resuming interrupted run in $cdir (MOAB rebuilt from scratch)"
        rm -rf "$cdir/build/moab"
    fi
    mkdir -p "$cdir"
    local logf="$cdir/install.log" prefix="$cdir/prefix"
    local -a envs=() extra=()
    local mpiexec="mpiexec" src_args=( "--src-dir=$SRC_DIR" "--build-dir=$cdir/build" )
    log "=== $c: $desc"
    t0=$(date +%s)

    local w
    for w in $args; do
        case "$w" in
            @ROOTS_FROM:*@|@ROOTFLAGS_FROM:*@)
                local from="${w#*FROM:}"; from="${from%@}"
                local tp="$WORKDIR/$from/prefix/tpls"
                [[ -f "$tp/hdf5/include/hdf5.h" ]] || { detail="needs $from's TPLs at $tp (run $from first)"; break; }
                if [[ "$w" == @ROOTS_FROM* ]]; then
                    envs+=( "EIGEN_ROOT=$tp/eigen3" "HDF5_ROOT=$tp/hdf5" "NETCDF_ROOT=$tp/netcdf" "PNETCDF_ROOT=$tp/pnetcdf"
                            "METIS_ROOT=$tp/parmetis" "PARMETIS_ROOT=$tp/parmetis" "ZOLTAN_ROOT=$tp/zoltan" "TEMPESTREMAP_ROOT=$tp/tempestremap" )
                else
                    extra+=( "--eigen-root=$tp/eigen3" "--hdf5-root=$tp/hdf5" "--netcdf-root=$tp/netcdf" "--pnetcdf-root=$tp/pnetcdf"
                             "--metis-root=$tp/parmetis" "--parmetis-root=$tp/parmetis" "--zoltan-root=$tp/zoltan" "--tempestremap-root=$tp/tempestremap" )
                fi
                ;;
            @SYS@)
                while IFS= read -r e; do envs+=( "$e" ); done < <(sys_roots_env) ;;
            @SYSSERIAL@)
                envs+=( "HDF5_ROOT=/usr/lib/x86_64-linux-gnu/hdf5/serial" "NETCDF_ROOT=/usr" "METIS_ROOT=/usr" ) ;;
            @MPICH@)
                extra+=( "--cc=mpicc.mpich" "--cxx=mpicxx.mpich" "--fc=mpif90.mpich" "--f77=mpif77.mpich" )
                mpiexec="mpiexec.mpich" ;;
            @GCC14@)
                envs+=( "OMPI_CC=gcc-14" "OMPI_CXX=g++-14" "OMPI_FC=gfortran-14" ) ;;
            @CLANG@)
                envs+=( "OMPI_CC=clang" "OMPI_CXX=clang++" ) ;;
            @CMAKE4@)
                local c4; c4="$(command -v cmake4 || true)"
                [[ -n "$c4" ]] || c4="$WORKDIR/cmake4/bin/cmake"
                [[ -x "$c4" ]] || { detail="CMake 4 not found (pip install --target=$WORKDIR/cmake4 'cmake>=4')"; break; }
                envs+=( "PATH=$(dirname "$c4"):$PATH" ) ;;
            @CLONE@)
                src_args=( "--build-dir=$cdir/build" "--moab-branch=master" ) ;;
            @RESUME:*@)
                ;;
            *) extra+=( "$w" ) ;;
        esac
    done

    if [[ -n "$detail" ]]; then
        result=SKIP
    elif [[ "$args" == *@RESUME:* ]]; then
        # Incremental sequence in one build tree:
        #   1. default build (Eigen3, HDF5, METIS);
        #   2. identical re-run must skip every TPL and MOAB configure;
        #   3. add --download-netcdf: NetCDF built, nothing else rebuilt, MOAB reconfigured;
        #   4. rebuild cascade: changing --extra-hdf5 rebuilds HDF5 *and* NetCDF
        #      (built against it), not Eigen3/METIS.
        local base=( "${src_args[@]}" "--prefix=$prefix" "--tpl-archives-dir=$ARCHIVES" "--jobs=$JOBS" )
        result=PASS
        run_install "$logf.1" "${base[@]}" || { result=FAIL; detail="step1 initial build failed"; }
        if [[ $result == PASS ]]; then
            run_install "$logf.2" "${base[@]}" || { result=FAIL; detail="step2 re-run failed"; }
            [[ $result == PASS ]] && { [[ $(grep -c "already installed" "$logf.2") -eq 3 ]] && grep -q "already configured" "$logf.2"; } \
                || { [[ $result == PASS ]] && result=FAIL && detail="step2 did not skip all 3 TPLs + MOAB configure"; }
        fi
        if [[ $result == PASS ]]; then
            run_install "$logf.3" "${base[@]}" --download-netcdf || { result=FAIL; detail="step3 (+netcdf) failed"; }
            [[ $result == PASS ]] && { grep -q "netcdf: installed at" "$logf.3" && [[ $(grep -c "already installed" "$logf.3") -eq 3 ]] && ! grep -q "already configured" "$logf.3"; } \
                || { [[ $result == PASS ]] && result=FAIL && detail="step3 expected only NetCDF built + MOAB reconfigured"; }
        fi
        if [[ $result == PASS ]]; then
            run_install "$logf.4" "${base[@]}" --download-netcdf "--extra-hdf5=--enable-deprecated-symbols" || { result=FAIL; detail="step4 (hdf5 extras) failed"; }
            [[ $result == PASS ]] && { grep -q "hdf5: configuration changed" "$logf.4" && grep -q "hdf5: installed at" "$logf.4" \
                && grep -q "netcdf: configuration changed" "$logf.4" && grep -q "netcdf: installed at" "$logf.4" \
                && [[ $(grep -c "already installed" "$logf.4") -eq 2 ]]; } \
                || { [[ $result == PASS ]] && result=FAIL && detail="step4 expected HDF5 and NetCDF rebuilt, Eigen3/METIS kept"; }
        fi
        cat "$logf".[1-4] > "$logf" 2>/dev/null
    else
        if env ${envs[@]+"${envs[@]}"} bash "$SCRIPT" "${src_args[@]}" "--prefix=$prefix" \
                "--tpl-archives-dir=$ARCHIVES" "--jobs=$JOBS" ${extra[@]+"${extra[@]}"} >"$logf" 2>&1; then
            result=PASS
        else
            result=FAIL; detail="install-moab.sh failed: $(grep -E 'ERROR|WARNING' "$logf" | tail -3 | tr '\n' ' ')"
        fi
        # configs fed pre-installed roots must not have built any of them
        if [[ $result == PASS && "$args" == *FROM:* ]] && grep -q "installed at .*/$c/prefix/tpls" "$logf"; then
            result=FAIL; detail="a TPL was built although every root was supplied"
        fi
    fi

    if [[ $result == PASS ]]; then
        local msg
        if msg="$(check_features "$prefix" "$expect")"; then
            if msg="$(env ${envs[@]+"${envs[@]}"} bash -c "HERE='$HERE'; $(declare -f functional_checks write_downstream_src); functional_checks '$prefix' '$expect' '$cdir/check' '$mpiexec'")"; then
                detail="features ok; $msg"
            else
                result=FAIL; detail="$msg"
            fi
        else
            result=FAIL; detail="$msg"
        fi
    fi
    t1=$(date +%s)
    local mins; mins=$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.1f", (b-a)/60}')
    printf '%s\t%s\t%s\t%s\n' "$c" "$result" "$mins" "$detail" >> "$RESULTS"
    # Reclaim disk (a MOAB build tree with every TPL is several GB); logs,
    # config.log and the installs are kept. KEEP_BUILD=yes keeps everything.
    if [[ "${KEEP_BUILD:-no}" != "yes" ]]; then
        [[ -f "$cdir/build/moab/config.log" ]] && cp "$cdir/build/moab/config.log" "$cdir/moab-config.log"
        rm -rf "$cdir/build/moab" "$cdir/build/tpl-work"
    fi
    log "=== $c: $result ($mins min) $detail"
    [[ $result != FAIL ]]
}

# --check-prefix=PREFIX --expect="FEATURES" [--mpiexec=BIN]: only run the
# feature + functional checks against an existing install.
if [[ -n "${CHECK_PREFIX:-}" ]]; then
    msg="$(check_features "$CHECK_PREFIX" "$EXPECT")" || { echo "FAIL: $msg"; exit 1; }
    msg="$(functional_checks "$CHECK_PREFIX" "$EXPECT" "$WORKDIR/check" "${MPIEXEC:-mpiexec}")" || { echo "FAIL: $msg"; exit 1; }
    echo "PASS: features ok; $msg"; exit 0
fi
prepare_src
rc=0
for c in "${CONFIGS[@]}"; do
    run_config "$c" || rc=1
done
echo
column -t -s $'\t' "$RESULTS" 2>/dev/null || cat "$RESULTS"
exit $rc
