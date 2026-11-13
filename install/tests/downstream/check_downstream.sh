#!/usr/bin/env bash
#
# check_downstream.sh PREFIX [MPIEXEC]
#
# Builds and runs the downstream consumer (consumer.cpp) against the MOAB
# installed at PREFIX in every supported way, whichever build system
# installed it:
#   make        Makefile including PREFIX/lib/moab.make
#   pkgconfig   pkg-config --cflags/--libs MOAB
#   cmake-target     find_package(MOAB) + MOAB::MOAB
#   cmake-plain      find_package(MOAB) + MOAB
#   cmake-variables  find_package(MOAB) + MOAB_INCLUDE_DIRS/_DEFINITIONS/_LIBRARIES
# Prints one line per style and "DOWNSTREAM: N/M passed"; exit 0 iff all passed.
# Set WORK=dir to keep the build trees (default: a temp dir, removed).
set -uo pipefail
PREFIX="$(cd "${1:?usage: check_downstream.sh PREFIX [MPIEXEC]}" && pwd)"
MPIEXEC="${2:-mpiexec}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${WORK:-}"
if [[ -z "$WORK" ]]; then WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT; fi
mkdir -p "$WORK"

libdir=""
for d in "$PREFIX/lib" "$PREFIX/lib64"; do [[ -f "$d/moab.make" ]] && { libdir="$d"; break; }; done
[[ -n "$libdir" ]] || { echo "no moab.make under $PREFIX/lib or lib64"; exit 2; }
cfgdir="$(dirname "$(find "$PREFIX" -name MOABConfig.cmake -path '*cmake/MOAB/*' | head -1)")"
mkvar() { make -s -f - print MOAB_MAKE="$libdir/moab.make" V="$1" <<'EOF'
include $(MOAB_MAKE)
print: ; @echo $($(V))
EOF
}
CXX_="$(mkvar MOAB_CXX)"; CC_="$(mkvar MOAB_CC)"; MPI_="$(mkvar MOAB_MPI_ENABLED)"
runner=(); [[ "$MPI_" == yes || "$MPI_" == ON ]] && runner=( "$MPIEXEC" -n 1 )
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

pass=0; total=0; summary=""
# moab.make and MOABConfig.cmake consumers must find a shared libMOAB on their
# own (rpath); pkg-config's --libs carries no rpath, so that one alone runs
# with LD_LIBRARY_PATH, as a pkg-config user would.
try() {   # try NAME DIR BUILD-CMD...
    local name="$1" dir="$2"; shift 2
    local ldp="${LD_LIBRARY_PATH:-}"
    [[ "$name" == pkgconfig ]] && ldp="$libdir${ldp:+:$ldp}"
    total=$((total + 1))
    mkdir -p "$dir"; cp "$HERE/consumer.cpp" "$HERE/Makefile" "$HERE/CMakeLists.txt" "$dir/"
    if ! ( cd "$dir" && "$@" ) >"$dir/build.log" 2>&1; then
        summary="$summary  FAIL $name (build): $(grep -m3 -iE 'error|undefined|not found|cannot find' "$dir/build.log" | tr '\n' ' ' | cut -c1-400)\n"
        return
    fi
    local exe; exe="$(find "$dir" -maxdepth 2 -type f -perm -u+x -name 'consumer*' | head -1)"
    if ( cd "$dir" && LD_LIBRARY_PATH="$ldp" ${runner[@]+"${runner[@]}"} "$exe" ) >"$dir/run.log" 2>&1 \
       && grep -q CONSUMER_OK "$dir/run.log"; then
        pass=$((pass + 1)); summary="$summary  ok   $name: $(grep -o 'CONSUMER_OK.*' "$dir/run.log")\n"
    else
        summary="$summary  FAIL $name (run): $(tail -3 "$dir/run.log" | tr '\n' ' ' | cut -c1-300)\n"
    fi
}

try make "$WORK/make" make consumer MOAB_MAKE="$libdir/moab.make"
if [[ -f "$libdir/pkgconfig/MOAB.pc" ]]; then
    try pkgconfig "$WORK/pkgconfig" env PKG_CONFIG_PATH="$libdir/pkgconfig" make consumer-pc MOAB_MAKE="$libdir/moab.make"
else
    total=$((total + 1)); summary="$summary  FAIL pkgconfig: no $libdir/pkgconfig/MOAB.pc\n"
fi
for style in target plain variables; do
    if [[ -z "$cfgdir" || ! -f "$cfgdir/MOABConfig.cmake" ]]; then
        total=$((total + 1)); summary="$summary  FAIL cmake-$style: no MOABConfig.cmake under $PREFIX\n"; continue
    fi
    try "cmake-$style" "$WORK/cmake-$style" bash -c "cmake -S . -B build -DMOAB_DIR='$cfgdir' -DCONSUME=$style \
        -DCMAKE_CXX_COMPILER='$CXX_' -DCMAKE_C_COMPILER='$CC_' && cmake --build build"
done
printf "%b" "$summary"
echo "DOWNSTREAM: $pass/$total passed"
(( pass == total ))
