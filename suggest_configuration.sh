#!/usr/bin/env bash
#
# suggest_configuration.sh -- inspect this host and suggest how to configure,
# build and install MOAB (and its third-party libraries) here.
#
# Nothing is built or installed and the environment is not modified. The
# suggestion comes from install/install-moab.sh itself (its machine
# database, compiler resolution and TPL resolution), so it is exactly what
# that script would do with the same options -- and every option is
# validated by the same parser. On top of that, this script checks the
# host: required tools and versions, that the resolved compilers (MPI
# wrappers) can actually compile and link, disk space, and optionally that
# the TPL sources it would download are reachable.
#
# Usage: ./suggest_configuration.sh [suggest options] [install-moab.sh options]
# Run with --help for details.

set -uo pipefail

SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INSTALLER="$SELF_DIR/install/install-moab.sh"
MOAB_CMAKE_MIN="3.20"     # cmake_minimum_required in MOAB's CMakeLists.txt

SECTIONS="summary,tpls,checks,install,autotools,cmake,spack,e3sm"
BRIEF=no
STRICT=no
CHECK_DOWNLOADS=no
COMPILE_CHECK=yes
PASS=()            # options forwarded to install-moab.sh
USER_SRC_DIR=no
USER_BS=""

usage() {
    cat <<EOF
Usage: $(basename "$0") [suggest options] [install-moab.sh options]

Inspects this host and prints a detailed, validated suggestion for building
MOAB here: the detected machine and toolchain, what happens to every
third-party library (TPL), the checks that passed or failed, and ready-to-run
commands -- install/install-moab.sh (recommended), the equivalent MOAB
CMake and (deprecated) autotools configure commands, a Spack spec, and the E3SM-profile
command when the machine is known to E3SM. Nothing is built or installed.

Suggest options:
  --section=LIST      Comma-separated subset of:
                        summary   machine, profile, compilers, build options
                        tpls      every TPL: pre-installed root / built / off
                        checks    tools, versions, compile tests, disk space
                        install   the install/install-moab.sh command line
                        autotools MOAB configure command (TPL roots filled in;
                                  autotools is deprecated)
                        cmake     MOAB cmake command (TPL roots filled in)
                        spack     equivalent Spack spec
                        e3sm      --profile=e3sm command (known E3SM machines)
                      Default: all of them.
  --brief             Print only the MOAB cmake command (or, with --autotools,
                      the configure command) -- the legacy behavior of this script.
  --strict            Exit with status 1 if any check produced a warning.
  --check-downloads   Also check that every TPL source that would be
                      downloaded (tarball or git repository) is reachable.
  --no-compile-check  Skip compiling/linking test programs with the resolved
                      compilers (MPI wrappers).
  -h, --help          This help.

Every other option is passed to install/install-moab.sh, e.g.
  --machine=NAME[:COMPILER]  --compiler=NAME  --profile=standalone|e3sm
  --build-system=cmake|autotools (or --cmake / --autotools; default cmake)
  --serial-build  --shared  --prefix=PATH  --mpi-root=PATH
  --<tpl>-root=PATH  --download-<tpl>  --without-<tpl>  --download-all
  --without-e3sm-tpls
TPL roots are also read from the environment as <TPL>_PATH > <TPL>_DIR >
<TPL>_ROOT (HDF5_PATH, NETCDF_DIR, PNETCDF_ROOT, ...). See
install/install-moab.sh --help for the full list.

Exit status: 0 = suggestion is ready; 1 = warnings with --strict;
2 = an error (invalid option, unusable TPL root, missing compiler, ...).

Examples:
  ./suggest_configuration.sh                         # auto-detect everything
  ./suggest_configuration.sh --machine=perlmutter:gnu --download-all
  HDF5_DIR=/opt/hdf5 ./suggest_configuration.sh --cmake --section=cmake,checks
  ./suggest_configuration.sh --brief --machine=bebop  # just the cmake command
EOF
}

for a in "$@"; do
    case "$a" in
        -h|--help)          usage; exit 0 ;;
        --section=*)        SECTIONS="${a#*=}" ;;
        --brief)            BRIEF=yes ;;
        --strict)           STRICT=yes ;;
        --check-downloads)  CHECK_DOWNLOADS=yes ;;
        --no-compile-check) COMPILE_CHECK=no ;;
        *)
            case "$a" in
                --src-dir=*|--src-dir) USER_SRC_DIR=yes ;;
                --build-system=*)      USER_BS="${a#*=}" ;;
                --cmake)               USER_BS=cmake ;;
                --autotools)           USER_BS=autotools ;;
            esac
            PASS+=( "$a" ) ;;
    esac
done
for s in ${SECTIONS//,/ }; do
    case "$s" in
        summary|tpls|checks|install|autotools|cmake|spack|e3sm) ;;
        *) echo "suggest_configuration.sh: unknown section '$s' (see --help)" >&2; exit 2 ;;
    esac
done

[[ -x "$INSTALLER" || -f "$INSTALLER" ]] || { echo "suggest_configuration.sh: $INSTALLER not found" >&2; exit 2; }
# Suggest commands for this checkout unless told otherwise.
if [[ "$USER_SRC_DIR" == "no" && -f "$SELF_DIR/CMakeLists.txt" ]]; then
    PASS=( "--src-dir=$SELF_DIR" ${PASS[@]+"${PASS[@]}"} )
fi

run_installer() { bash "$INSTALLER" "$@"; }

# --------------------------------------------------------------------------
# Brief (legacy) mode
# --------------------------------------------------------------------------
if [[ "$BRIEF" == "yes" ]]; then
    run_installer --print ${PASS[@]+"${PASS[@]}"}
    exit $?
fi

# --------------------------------------------------------------------------
# Resolve the plan (this also validates every option)
# --------------------------------------------------------------------------
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
if ! run_installer --print-plan ${PASS[@]+"${PASS[@]}"} >"$TMP/plan" 2>"$TMP/plan.err"; then
    echo "ERROR: install-moab.sh rejected this configuration:" >&2
    grep -E "ERROR|unknown option" "$TMP/plan.err" | sed 's/^\[install-moab\] //; s/^/  /' >&2
    grep -qE "ERROR|unknown option" "$TMP/plan.err" || sed 's/^/  /' "$TMP/plan.err" >&2
    exit 2
fi
plan() { awk -F'\t' -v k="$1" '$1==k {sub(/^[^\t]*\t/, ""); print; exit}' "$TMP/plan"; }

WARNINGS=()   # human-readable problems found by any check
ERRORS=()
warn_add() { WARNINGS+=( "$*" ); }
err_add()  { ERRORS+=( "$*" ); }
# install-moab.sh's own warnings (unusable roots in preview, overridden env vars, ...)
while IFS= read -r l; do
    warn_add "${l#*WARNING: }"
done < <(grep "WARNING:" "$TMP/plan.err" | grep -v "WARNING:   ")

BS="$(plan build_system)"; OTHER_BS=cmake; [[ "$BS" == cmake ]] && OTHER_BS=autotools
SERIAL="$(plan serial)"

on_section() { [[ ",$SECTIONS," == *",$1,"* ]]; }
hdr() { printf '\n== %s ==\n' "$*"; }
kv()  { printf '  %-18s %s\n' "$1" "$2"; }

# --------------------------------------------------------------------------
# Checks (run before printing so the summary can report them)
# --------------------------------------------------------------------------
CHECK_LINES=()
ck() { CHECK_LINES+=( "$(printf '  [%-4s] %s' "$1" "$2")" ); }   # status text

needs_build() { awk -F'\t' '$1=="tpl" && $3=="build"' "$TMP/plan" | grep -q .; }
# TPL rows with a non-whitespace separator (bash's read would collapse the
# empty fields of tab-separated rows).
US=$'\x1f'
tpl_rows() { awk -F'\t' -v OFS="$US" '$1=="tpl" {$1=$1; print}' "$TMP/plan"; }
tpl_mode()    { awk -F'\t' -v t="$1" '$1=="tpl" && $2==t {print $3}' "$TMP/plan"; }

ver_ge() {   # ver_ge A B: A >= B (dotted numeric)
    [[ "$(printf '%s\n%s\n' "$2" "$1" | sort -V | head -1)" == "$2" ]]
}

# 1. both build systems resolve (a TPL choice can be valid for one only)
for b in autotools cmake; do
    if run_installer --print "--build-system=$b" ${PASS[@]+"${PASS[@]}"} >"$TMP/print.$b" 2>"$TMP/print.$b.err"; then
        ck ok "MOAB $b configuration resolves"
    else
        msg="$(grep ERROR "$TMP/print.$b.err" | head -1 | sed 's/.*ERROR: //')"
        if [[ "$b" == "$BS" ]]; then err_add "$b: $msg"; ck FAIL "MOAB $b configuration: $msg"
        else ck note "MOAB $b would not work with these options: $msg"; fi
    fi
done

# 2. tools
have() { command -v "$1" >/dev/null 2>&1; }
if [[ "$BS" == cmake ]] || [[ "$(tpl_mode metis)" == build || "$(tpl_mode parmetis)" == build ]]; then
    if have cmake; then
        cv="$(cmake --version 2>/dev/null | awk 'NR==1{print $3}')"
        if [[ "$BS" == cmake ]] && ! ver_ge "$cv" "$MOAB_CMAKE_MIN"; then
            err_add "cmake $cv is older than MOAB's minimum $MOAB_CMAKE_MIN"; ck FAIL "cmake $cv (MOAB needs >= $MOAB_CMAKE_MIN)"
        else
            ck ok "cmake $cv"
        fi
    else
        err_add "cmake not found (needed for --build-system=cmake / METIS / ParMETIS builds)"; ck FAIL "cmake not found"
    fi
elif have cmake; then
    ck ok "cmake $(cmake --version | awk 'NR==1{print $3}') (optional here; used for Eigen's CMake config)"
fi
src="$(plan src_dir)"
need_autoreconf=no
[[ "$BS" == autotools && ! -x "$src/configure" ]] && need_autoreconf=yes
[[ "$(tpl_mode tempestremap)" == build ]] && need_autoreconf=yes   # git checkout has no configure
if [[ "$need_autoreconf" == yes ]]; then
    for t in autoreconf autoconf automake libtoolize m4; do
        if have "$t"; then ck ok "$t $("$t" --version 2>/dev/null | awk 'NR==1{print $NF}')"
        else err_add "$t not found (needed to bootstrap configure scripts)"; ck FAIL "$t not found"; fi
    done
fi
for t in make tar; do
    have "$t" && ck ok "$t" || { err_add "$t not found"; ck FAIL "$t not found"; }
done
if needs_build; then
    if have curl || have wget; then ck ok "downloader: $(have curl && echo curl || echo wget)"
    else err_add "neither curl nor wget found (needed to download TPLs)"; ck FAIL "no curl/wget"; fi
    [[ "$(tpl_mode tempestremap)" == build ]] && { have git && ck ok "git (TempestRemap source)" || { err_add "git not found (TempestRemap is cloned)"; ck FAIL "git not found"; }; }
fi
if [[ "$(plan src_managed)" == yes ]]; then
    have git && ck ok "git (MOAB source clone)" || { err_add "git not found (MOAB is cloned); pass --src-dir"; ck FAIL "git not found"; }
fi
if [[ "$(plan profile)" == e3sm ]]; then
    if have python3; then ck ok "python3 $(python3 -c 'import platform;print(platform.python_version())')"
    else err_add "python3 not found (needed by --profile=e3sm)"; ck FAIL "python3 not found"; fi
fi

# 3. compilers
for v in cc cxx fc f77; do
    c="$(plan "$v")"
    if [[ -x "$c" ]]; then
        ck ok "$(printf '%-3s' "$v") $c ($("$c" --version 2>/dev/null | head -1 | cut -c1-60))"
    else
        err_add "$v compiler '$c' is not executable"; ck FAIL "$v compiler '$c' not found"
    fi
done
if [[ "$SERIAL" != yes ]]; then
    cc="$(plan cc)"
    flavor="unknown"
    if "$cc" -showme:version >/dev/null 2>&1; then flavor="Open MPI ($("$cc" -showme:version 2>&1 | grep -oE '[0-9]+\.[0-9]+(\.[0-9]+)?' | head -1))"
    elif "$cc" -show 2>/dev/null | grep -qi mpich; then flavor="MPICH"
    elif [[ "$(plan cray)" == yes ]]; then flavor="Cray MPICH (PrgEnv wrappers)"
    elif "$cc" -show >/dev/null 2>&1; then flavor="MPICH-derived"; fi
    ck info "MPI flavor: $flavor"
fi
if [[ "$COMPILE_CHECK" == yes ]]; then
    d="$TMP/cc"; mkdir -p "$d"
    if [[ "$SERIAL" == yes ]]; then
        printf 'int main(void){return 0;}\n' > "$d/t.c"
        printf 'int main(){return 0;}\n' > "$d/t.cpp"
        printf '      program t\n      end\n' > "$d/t.f"
    else
        printf '#include <mpi.h>\nint main(int c,char**v){MPI_Init(&c,&v);MPI_Finalize();return 0;}\n' > "$d/t.c"
        printf '#include <mpi.h>\nint main(int c,char**v){MPI_Init(&c,&v);MPI_Finalize();return 0;}\n' > "$d/t.cpp"
        printf "      program t\n      include 'mpif.h'\n      integer ierr\n      call MPI_Init(ierr)\n      call MPI_Finalize(ierr)\n      end\n" > "$d/t.f"
    fi
    what="compile+link"; [[ "$SERIAL" != yes ]] && what="MPI compile+link"
    for pair in "cc:t.c" "cxx:t.cpp" "fc:t.f"; do
        v="${pair%%:*}"; f="${pair#*:}"; c="$(plan "$v")"
        [[ -x "$c" ]] || continue
        if ( cd "$d" && "$c" -o "t_$v" "$f" ) >"$d/$v.log" 2>&1; then
            ck ok "$what with $v"
        else
            err_add "$what test failed for $v=$c: $(head -2 "$d/$v.log" | tr '\n' ' ')"
            ck FAIL "$what with $v ($c)"
        fi
    done
fi

# 4. TPL roots supplied by the user: install-moab.sh validated them; restate
while IFS="$US" read -r _ t mode root srcd ver url; do
    [[ "$mode" == path ]] || continue
    if [[ -d "$root" ]]; then ck ok "$t root $root ($srcd)"
    else err_add "$t root $root ($srcd) does not exist"; ck FAIL "$t root $root does not exist"; fi
done < <(tpl_rows)

# 5. disk space (rough needs, GB: MOAB build+install, plus each TPL built)
need=4
while IFS="$US" read -r _ t mode _; do
    [[ "$mode" == build ]] || continue
    case "$t" in hdf5) need=$((need+2)) ;; netcdf|pnetcdf|tempestremap|zoltan) need=$((need+1)) ;; esac
done < <(tpl_rows)
bdir="$(plan build_dir)"; probe="$bdir"
while [[ ! -d "$probe" && "$probe" != "/" ]]; do probe="$(dirname "$probe")"; done
avail="$(df -Pk "$probe" 2>/dev/null | awk 'NR==2{printf "%d", $4/1048576}')"
if [[ -n "$avail" ]]; then
    if (( avail < need )); then warn_add "only ${avail} GB free under $probe; this build needs about ${need} GB"; ck warn "disk: ${avail} GB free under $probe (need ~${need} GB)"
    else ck ok "disk: ${avail} GB free under $probe (need ~${need} GB)"; fi
fi

# 6. downloads
if [[ "$CHECK_DOWNLOADS" == yes ]]; then
    while IFS="$US" read -r _ t mode _ _ _ url; do
        [[ "$mode" == build && -n "$url" ]] || continue
        if [[ "$url" == *.git ]]; then
            git ls-remote --heads "$url" >/dev/null 2>&1 && ck ok "reachable: $t ($url)" \
                || { warn_add "$t source not reachable: $url"; ck warn "NOT reachable: $t ($url)"; }
        elif have curl; then
            curl -sfIL --connect-timeout 15 -o /dev/null "$url" && ck ok "reachable: $t ($url)" \
                || { warn_add "$t source not reachable: $url"; ck warn "NOT reachable: $t ($url)"; }
        fi
    done < <(tpl_rows)
fi

# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
quote_args() { local a out=""; for a in "$@"; do out="$out $(printf '%q' "$a")"; done; printf '%s' "${out# }"; }

if on_section summary; then
    hdr "Host and build summary"
    m="$(plan machine)"
    if [[ -n "$m" ]]; then
        kv "machine" "$m (compiler family: $(plan compiler_family); last validated: $(plan last_validated))"
        [[ -n "$(plan e3sm_name)" ]] && kv "E3SM machine" "$(plan e3sm_name)"
        [[ -n "$(plan module_hint)" ]] && kv "modules to load" "$(plan module_hint)"
        [[ -n "$(plan machine_notes)" ]] && kv "notes" "$(plan machine_notes)"
    else
        kv "machine" "not in install-moab.sh's database (generic Linux/macOS path; see --machine / install-moab.sh --list-machines)"
    fi
    kv "profile" "$(plan profile)"
    kv "Cray PrgEnv" "$(plan cray)"
    kv "build system" "$BS   (choose with --autotools / --cmake)"
    mr="$(plan mpi_root)"; kv "mode" "$([[ "$SERIAL" == yes ]] && echo "serial (no MPI)" || echo "parallel (MPI)")${mr:+; MPI_ROOT=$mr}"
    kv "compilers" "CC=$(plan cc) CXX=$(plan cxx) FC=$(plan fc)"
    kv "libraries" "shared=$(plan shared) static=$(plan static) debug=$(plan debug) optimize=$(plan optimize)"
    kv "MOAB source" "$(plan src_dir)$([[ "$(plan src_managed)" == yes ]] && echo " (cloned from $(plan moab_repo) @ $(plan moab_branch))")"
    kv "install prefix" "$(plan prefix)"
    kv "TPL prefix" "$(plan tpl_prefix)"
fi

if on_section tpls; then
    hdr "Third-party libraries"
    printf '  %-13s %-9s %-8s %s\n' "TPL" "action" "version" "where / why"
    while IFS="$US" read -r _ t mode root srcd ver url; do
        case "$mode" in
            path)    act="use";    where="$root  [$srcd]" ;;
            build)   act="build";  where="-> $root  [$srcd]" ;;
            bundled) act="bundled"; where="installed by the ParMETIS build in $root" ;;
            off)     act="off";    where="[$srcd]"; ver="" ;;
        esac
        [[ "$mode" == path ]] && ver=""
        printf '  %-13s %-9s %-8s %s\n' "$t" "$act" "$ver" "$where"
    done < <(tpl_rows)
    printf '  Change with --<tpl>-root=PATH, --download-<tpl>, --without-<tpl>, --download-all,\n'
    printf '  or <TPL>_PATH / <TPL>_DIR / <TPL>_ROOT in the environment (that order of precedence).\n'
fi

if on_section checks; then
    hdr "Checks"
    printf '%s\n' "${CHECK_LINES[@]}"
fi

if on_section install; then
    hdr "Recommended: build MOAB and its TPLs with install/install-moab.sh"
    args=()
    for a in ${PASS[@]+"${PASS[@]}"}; do
        [[ "$a" == "--src-dir=$SELF_DIR" ]] && continue
        args+=( "$a" )
    done
    # make environment-derived TPL roots explicit so the command is reproducible
    while IFS="$US" read -r _ t mode root srcd _; do
        [[ "$mode" == path && "$srcd" == \$* ]] && args+=( "--$t-root=$root" )
    done < <(tpl_rows)
    [[ -n "$(plan module_hint)" && "$(plan profile)" != e3sm ]] && printf '  # load your modules first, e.g.:\n  %s\n' "$(plan module_hint)"
    printf '  %s %s\n' "./install/install-moab.sh" "$(quote_args ${args[@]+"${args[@]}"})"
    printf '  # preview first with --dry-run --verbose; add --check to run the tests\n'
fi

if on_section autotools; then
    hdr "MOAB with autotools (TPLs already installed at the roots shown)"
    if [[ -s "$TMP/print.autotools" ]]; then
        [[ -x "$src/configure" ]] || printf '  (cd %q && autoreconf -fi)\n' "$src"
        printf '  mkdir -p build && cd build\n'
        sed 's/^  //; s/^/  /' "$TMP/print.autotools"
        printf '  make -j && make install\n'
    else
        printf '  not available with these options (see Checks)\n'
    fi
fi

if on_section cmake; then
    hdr "MOAB with CMake (TPLs already installed at the roots shown)"
    if [[ -s "$TMP/print.cmake" ]]; then
        cat "$TMP/print.cmake"
        printf '  cmake --build %q -j && cmake --install %q\n' "$(plan build_dir)/moab" "$(plan build_dir)/moab"
    else
        printf '  not available with these options (see Checks)\n'
    fi
fi

if on_section spack; then
    hdr "Alternative: Spack"
    if run_installer --print-spack-spec ${PASS[@]+"${PASS[@]}"} >"$TMP/spack" 2>/dev/null; then
        spec="$(grep -v '^#' "$TMP/spack" | tr -d '\\\n' | tr -s ' ' | sed 's/^ //; s/ $//')"
        printf '  spack install %s\n' "$spec"
        printf '  # versions are left to Spack; pin them (e.g. ^hdf5@1.14.3) for reproducibility\n'
    else
        printf '  (could not derive a Spack spec)\n'
    fi
fi

if on_section e3sm; then
    e="$(plan e3sm_name)"
    if [[ -n "$e" && "$(plan profile)" != e3sm ]]; then
        hdr "E3SM machine: environment straight from E3SM's config_machines.xml"
        printf '  ./install/install-moab.sh --profile=e3sm --machine=%s --compiler=%s --yes\n' "$(plan machine)" "$(plan compiler_family)"
        printf '  # add --e3sm-root=PATH to use a local E3SM checkout; --dry-run to preview\n'
    fi
fi

# --------------------------------------------------------------------------
# Verdict
# --------------------------------------------------------------------------
hdr "Verdict"
if (( ${#ERRORS[@]} )); then
    printf '  NOT READY: %d error(s)\n' "${#ERRORS[@]}"
    printf '    - %s\n' "${ERRORS[@]}"
fi
if (( ${#WARNINGS[@]} )); then
    printf '  %d warning(s):\n' "${#WARNINGS[@]}"
    printf '    - %s\n' "${WARNINGS[@]}"
fi
(( ${#ERRORS[@]} == 0 && ${#WARNINGS[@]} == 0 )) && printf '  ready: all checks passed\n'
(( ${#ERRORS[@]} == 0 && ${#WARNINGS[@]} > 0 )) && printf '  usable, but review the warnings above\n'
(( ${#ERRORS[@]} )) && exit 2
[[ "$STRICT" == yes ]] && (( ${#WARNINGS[@]} )) && exit 1
exit 0
