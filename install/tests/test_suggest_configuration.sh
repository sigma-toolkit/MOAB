#!/usr/bin/env bash
#
# Tests for suggest_configuration.sh: exit codes, sections, option
# validation, environment handling and the host checks. Needs no build;
# the compile checks use whatever compilers/MPI wrappers this host has
# (cases that need them are skipped when there is no mpicc).
#
# Usage: install/tests/test_suggest_configuration.sh
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$(dirname "$HERE")")"
SUGGEST="$REPO/suggest_configuration.sh"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
pass=0; fail=0

# Isolate from the caller's TPL environment variables.
for stem in EIGEN EIGEN3 HDF5 NETCDF NETCDF_C PNETCDF METIS PARMETIS ZOLTAN TEMPESTREMAP; do
    unset "${stem}_PATH" "${stem}_DIR" "${stem}_ROOT"
done
unset NETCDFROOT MPI_ROOT BUILD_SYSTEM CC CXX FC F77 E3SM_ROOT

# t NAME EXPECTED_RC [MUST_CONTAIN|!MUST_NOT_CONTAIN ...] -- CMD...
t() {
    local name="$1" want="$2"; shift 2
    local pats=()
    while [[ "$1" != "--" ]]; do pats+=( "$1" ); shift; done; shift
    local out rc
    out="$("$@" 2>&1)"; rc=$?
    local ok=yes why="" p
    [[ "$rc" == "$want" ]] || { ok=no; why="rc=$rc (want $want)"; }
    for p in ${pats[@]+"${pats[@]}"}; do
        if [[ "$p" == !* ]]; then
            grep -qF -- "${p#!}" <<<"$out" && { ok=no; why="$why; unexpected '${p#!}'"; }
        else
            grep -qF -- "$p" <<<"$out" || { ok=no; why="$why; missing '$p'"; }
        fi
    done
    if [[ "$ok" == yes ]]; then
        pass=$((pass + 1)); printf 'ok   %s\n' "$name"
    else
        fail=$((fail + 1)); printf 'FAIL %s: %s\n' "$name" "$why"; printf '%s\n' "$out" | tail -15 | sed 's/^/     | /'
    fi
}
S=( bash "$SUGGEST" --no-compile-check )

# fake install trees
mkdir -p "$TMP/hdf5/include" "$TMP/hdf5/lib/cmake/hdf5" "$TMP/metis/include" "$TMP/metis/lib"
touch "$TMP/hdf5/include/hdf5.h" "$TMP/metis/include/metis.h"
printf '\tParallel HDF5: yes\n\tExtra libraries: -lz -ldl -lm\n' > "$TMP/hdf5/lib/libhdf5.settings"

t "help" 0 "--section=LIST" "--check-downloads" "<TPL>_PATH > <TPL>_DIR" -- bash "$SUGGEST" --help
t "default: every section + verdict" 0 "== Host and build summary ==" "== Third-party libraries ==" \
  "== Checks ==" "install-moab.sh" "/configure" "cmake -S" "spack install moab@master" "== Verdict ==" -- "${S[@]}"
t "unknown install-moab option is rejected" 2 "unknown option: --bogus" -- "${S[@]}" --bogus
t "unknown TPL is rejected" 2 "unknown TPL 'foo'" -- "${S[@]}" --download-foo
t "unknown section is rejected" 2 "unknown section 'bogus'" -- "${S[@]}" --section=bogus
t "dependency conflict is an error" 2 "requires Eigen3" -- "${S[@]}" --download-tempestremap --without-eigen3
t "--brief prints just the cmake command (the default build system)" 0 "cmake -S" "-DENABLE_MPI=ON" "!/configure " "!== Checks ==" -- bash "$SUGGEST" --brief
t "--brief --autotools prints the configure command" 0 "/configure" "--with-mpi" "!cmake -S" -- bash "$SUGGEST" --brief --autotools
t "build system defaults to cmake" 0 "build system       cmake" -- "${S[@]}" --section=summary
t "--autotools choice shown" 0 "build system       autotools" -- "${S[@]}" --autotools --section=summary
t "--section limits output" 0 "== Third-party libraries ==" "!== Checks ==" "!spack install" -- "${S[@]}" --section=tpls
t "build-system choice shown" 0 "build system       cmake" -- "${S[@]}" --cmake --section=summary
t "nonexistent root is an error" 2 "NOT READY" "does not exist" -- "${S[@]}" --hdf5-root=/nonexistent/hdf5
t "*_DIR at a CMake config dir -> prefix, made explicit in the install command" 0 \
  "--hdf5-root=$TMP/hdf5" "using its prefix $TMP/hdf5" -- env HDF5_DIR="$TMP/hdf5/lib/cmake/hdf5" "${S[@]}" --section=install,tpls
t "*_PATH beats *_DIR beats *_ROOT" 0 "--metis-root=$TMP/metis" \
  -- env METIS_ROOT=/nonexistent/r METIS_DIR=/nonexistent/d METIS_PATH="$TMP/metis" "${S[@]}" --section=install
t "--strict turns warnings into exit 1" 1 "warning(s)" \
  -- env METIS_ROOT=/nonexistent/r METIS_PATH="$TMP/metis" "${S[@]}" --strict --section=tpls
t "serial: no MPI, Spack ~mpi" 0 "serial (no MPI)" "moab@master ~mpi" "!--with-mpi" -- "${S[@]}" --serial-build
t "CMake+PnetCDF leaves NetCDF out of the cmake command" 0 "-DENABLE_PNETCDF=ON" "-DENABLE_NETCDF=OFF" -- "${S[@]}" --section=cmake --with-e3sm-tpls
t "standalone defaults: HDF5, METIS, Eigen3 only" 0 "default (standalone profile)" "!E3SM TPL" "!pnetcdf      build" \
  -- "${S[@]}" --section=tpls
t "known machine: module hint + E3SM command" 0 "machine            perlmutter" "modules to load" \
  "--profile=e3sm --machine=perlmutter" -- "${S[@]}" --machine=perlmutter:gnu --skip-mpi-validation
t "Spack spec uses real moab variants" 0 "+tempest" "+pnetcdf" "!+tempestremap" "!+parallel-netcdf" \
  -- "${S[@]}" --download-all --section=spack

if command -v mpicc >/dev/null 2>&1; then
    t "compile checks pass with this host's MPI wrappers" 0 "[ok  ] MPI compile+link with cc" \
      "[ok  ] MPI compile+link with fc" -- bash "$SUGGEST" --section=checks
    t "a broken compiler fails the compile check" 2 "[FAIL] MPI compile+link with cc" "NOT READY" \
      -- bash "$SUGGEST" --section=checks --cc=/bin/false
else
    printf 'skip compile checks (no mpicc on PATH)\n'
fi

printf '\n%d passed, %d failed\n' "$pass" "$fail"
(( fail == 0 ))
