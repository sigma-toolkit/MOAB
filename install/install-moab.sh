#!/usr/bin/env bash
#
# install-moab.sh
#
# Robust orchestrator that builds MOAB. Default profile is 'standalone'
# (trusts the user's loaded environment); pass --profile=e3sm to source
# modules + env vars from an E3SM checkout's config_machines.xml.
# The orchestrator
# owns the full configure/build/install lifecycle for the three TPLs that
# E3SM-MOAB needs (eigen3, zoltan, tempestremap) and hands the resulting
# install paths to MOAB. MOAB itself is therefore built generically against
# pre-built TPLs, with no dependency on its --download-* macros.
#
# This decoupling means:
#   * MOAB can be driven via either autotools (--build-system=autotools,
#     default) or CMake (--build-system=cmake) using exactly the same TPL
#     stack
#   * each TPL has its own download/configure/build/install retry loop with
#     targeted remediations (network, GCC>=10 -fcommon, missing autoreconf,
#     NetCDF/HDF5 hint vars, C++14, LAPACK)
#   * a transient failure in one TPL never poisons MOAB's configure
#
# Required environment from the E3SM env (or pass via flags):
#   MPI_ROOT, HDF5_ROOT, NETCDF_C_PATH, PNETCDF_PATH
#
# Run with --help for full usage.

set -euo pipefail

# Distinguish env-set hints from explicit-flag bindings.
#   _ENV_HAS_*  -- variable came in from the user's environment (just a hint)
#   _FLAG_HAS_* -- user explicitly passed --cc/--cxx/--fc/--f77 on the CLI
# Env hints are overridden by MPI wrappers from MPI_ROOT or PATH; only the
# flag form is treated as a hard, MPI-wrapper-overriding override.
_ENV_HAS_CC=${CC+yes}
_ENV_HAS_CXX=${CXX+yes}
_ENV_HAS_FC=${FC+yes}
_ENV_HAS_F77=${F77+yes}
_FLAG_HAS_CC=no
_FLAG_HAS_CXX=no
_FLAG_HAS_FC=no
_FLAG_HAS_F77=no
_USER_SET_MOAB_SRC=${MOAB_SRC_DIR+yes}
_USER_SET_BUILD_DIR=${BUILD_DIR+yes}

#-----------------------------------------------------------------------------
# Defaults (override via env or CLI)
#-----------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PREFIX_PATH="${PREFIX_PATH:-$HOME/install/MOAB}"
TPL_PREFIX="${TPL_PREFIX:-$PREFIX_PATH/tpls}"
JOBS="${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"

# MOAB source management. The script clones MOAB if absent and fast-forwards
# to the latest $MOAB_BRANCH HEAD on every run, so a re-invocation also picks
# up upstream changes. To opt out (use a private dev checkout), pass
# --src-dir=PATH (no git operations are performed against that path).
MOAB_REPO_URL="${MOAB_REPO_URL:-https://bitbucket.org/fathomteam/moab.git}"
MOAB_BRANCH="${MOAB_BRANCH:-master}"
NO_SOURCE_UPDATE="${NO_SOURCE_UPDATE:-no}"

BUILD_SYSTEM="${BUILD_SYSTEM:-autotools}"   # autotools | cmake
ENABLE_DEBUG="${ENABLE_DEBUG:-yes}"
ENABLE_OPTIMIZE="${ENABLE_OPTIMIZE:-yes}"
ENABLE_SHARED="${ENABLE_SHARED:-no}"
ENABLE_STATIC="${ENABLE_STATIC:-yes}"
RUN_CHECK="${RUN_CHECK:-no}"
CLEAN_BUILD="${CLEAN_BUILD:-no}"
CLEAN_TPLS="${CLEAN_TPLS:-no}"
DRY_RUN="${DRY_RUN:-no}"
PRINT_MODE="${PRINT_MODE:-no}"
PRINT_SPACK_SPEC="${PRINT_SPACK_SPEC:-no}"
VERBOSE="${VERBOSE:-no}"
RECONFIGURE="${RECONFIGURE:-no}"
SKIP_MPI_VALIDATION="${SKIP_MPI_VALIDATION:-no}"

# Serial build: MPI, PNetCDF, and Zoltan (all MPI-based) are skipped
# entirely. HDF5/NetCDF-4, if given, are validated as SERIAL builds instead
# of parallel ones -- a parallel HDF5/NetCDF-C generally needs an MPI
# compiler to link and won't work with a plain, non-MPI compiler.
SERIAL_BUILD="${SERIAL_BUILD:-no}"

# Skip an individual TPL build if it is already installed at $TPL_PREFIX/<tpl>
# (set to "no" to always rebuild)
REUSE_TPLS="${REUSE_TPLS:-yes}"

# Robustness knobs
DOWNLOAD_RETRIES="${DOWNLOAD_RETRIES:-5}"
DOWNLOAD_RETRY_DELAY="${DOWNLOAD_RETRY_DELAY:-10}"
TPL_MAX_ATTEMPTS="${TPL_MAX_ATTEMPTS:-3}"
# TAIL_LOGS default: empty here; resolved below (after VERBOSE arg parse) to
# match VERBOSE -- yes when --verbose, no otherwise. Explicit env override
# wins.
TAIL_LOGS="${TAIL_LOGS:-}"
TPL_MIRROR="${TPL_MIRROR:-https://web.cels.anl.gov/projects/sigma/downloads/TPL}"

# Compiler wrappers
CC_BIN="${CC:-mpicc}"
CXX_BIN="${CXX:-mpicxx}"
FC_BIN="${FC:-mpif90}"
F77_BIN="${F77:-mpif77}"

EXTRA_MOAB_ARGS="${EXTRA_MOAB_ARGS:-}"
EXTRA_ZOLTAN_ARGS="${EXTRA_ZOLTAN_ARGS:-}"
EXTRA_TEMPESTREMAP_ARGS="${EXTRA_TEMPESTREMAP_ARGS:-}"

# BLAS/LAPACK root + extra compiler flags for TempestRemap. Some systems'
# compiler wrappers supply BLAS/LAPACK implicitly; others need it pointed at
# explicitly because TempestRemap's configure can't find it on its own.
BLASLAPACK_ROOT="${BLASLAPACK_ROOT:-}"
TEMPESTREMAP_CPPFLAGS="${TEMPESTREMAP_CPPFLAGS:-}"
TEMPESTREMAP_CXXFLAGS="${TEMPESTREMAP_CXXFLAGS:-}"

# Machine selection (resolved later, in apply_machine_defaults)
MACHINE_NAME="${MACHINE_NAME:-auto}"
COMPILER_FAMILY="${COMPILER_FAMILY:-}"

# Profile + E3SM checkout
# Default: standalone -- trust whatever env the user has loaded; no CIME
# machinery, no E3SM_ROOT requirement. Most MOAB downstream users want this.
# E3SM users opt in explicitly via --profile=e3sm.
PROFILE="${PROFILE:-standalone}"     # standalone | e3sm
E3SM_ROOT="${E3SM_ROOT:-}"           # --profile=e3sm: optional if the query_machine_env tier self-bootstraps
ASSUME_YES="${ASSUME_YES:-no}"       # Bypass the e3sm-profile env confirmation prompt

# --profile=e3sm env resolution: prefer vijaysm/e3sm-machine-env's
# query_machine_env (calls CIME's actual EnvMachSpecific resolver -- the same
# class `case.setup` uses -- for byte-identical output), lazily fetched into
# a cache dir on first use and refreshed on each run so upstream fixes land
# automatically. Falls back to the bundled scripts/e3sm_env.py when python3
# is too old, git/network is unavailable, or the fetch fails.
SKIP_QUERY_MACHINE_ENV="${SKIP_QUERY_MACHINE_ENV:-no}"
QUERY_MACHINE_ENV_REPO="${QUERY_MACHINE_ENV_REPO:-https://github.com/vijaysm/e3sm-machine-env}"
QUERY_MACHINE_ENV_BRANCH="${QUERY_MACHINE_ENV_BRANCH:-main}"

# TPL versions (must match MOAB's expected sources for consistency with E3SM)
EIGEN3_VERSION="3.4.0"
ZOLTAN_VERSION="3.9.1"
TEMPESTREMAP_VERSION="2.2.x"

#-----------------------------------------------------------------------------
# Machine database
#-----------------------------------------------------------------------------
# Per-machine entries are pure metadata (no hardcoded TPL paths) so the script
# stays maintainable across path migrations and avoids leaking site-specific
# layouts. Push 2 will use the metadata to drive E3SM CIME-based environment
# resolution (--profile=e3sm); for now (Push 1), the metadata is informational
# only -- the script reports the detected machine in the orchestration banner
# and prints a module-load hint, but does not auto-load anything.
#
# Adding a new machine: define machine_<name>_match() and machine_<name>_meta(),
# then append <name> to MACHINE_REGISTRY. Mark new entries with
# last_validated=TBD until you have personally confirmed a successful build.
#
# meta() sets these globals:
#   MACHINE_META_E3SM_NAME         -- name in E3SM's config_machines.xml (may differ)
#   MACHINE_META_DEFAULT_COMPILER  -- compiler family used if --compiler is unset
#   MACHINE_META_SUPPORTED_COMPILERS -- comma-separated list (informational)
#   MACHINE_META_STANDALONE_HINT   -- module-load string printed for standalone users
#   MACHINE_META_LAST_VALIDATED    -- YYYY-MM-DD or TBD
#   MACHINE_META_NOTES             -- optional free-form (Cray PrgEnv quirks, etc.)

MACHINE_REGISTRY="bebop improv crux gce perlmutter pmgpu"

# Default-detection hostname helpers
_hn() { printf '%s' "${HOSTNAME:-$(hostname 2>/dev/null || true)}"; }

#---------- Bebop (LCRC, ANL) ----------
machine_bebop_match() {
    [[ "${LMOD_SYSTEM_NAME:-}" == "bebop" ]] && return 0
    [[ "$(_hn)" == bebop* ]]
}
machine_bebop_meta() {
    MACHINE_META_E3SM_NAME="bebop"          # matches MACH= in cime_config/machines/config_machines.xml
    MACHINE_META_DEFAULT_COMPILER="gnu"
    MACHINE_META_SUPPORTED_COMPILERS="gnu,intel"
    MACHINE_META_STANDALONE_HINT="module load gcc/13.2.0 openmpi/4.1.8 hdf5/1.12.3 netcdf-c parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="2026-05-08"
    MACHINE_META_NOTES="config_machines.xml does NOT export HDF5_ROOT; pass --hdf5-root=PATH or load a hdf5 module that sets it. BLAS/LAPACK come from \$LAPACK_ROOT/\$BLAS_ROOT in the e3sm profile."
}

#---------- Improv (LCRC, ANL) ----------
machine_improv_match() {
    [[ "${LMOD_SYSTEM_NAME:-}" == "improv" ]] && return 0
    [[ "$(_hn)" == improv* ]]
}
machine_improv_meta() {
    MACHINE_META_E3SM_NAME="improv"         # TODO verify
    MACHINE_META_DEFAULT_COMPILER="gnu"
    MACHINE_META_SUPPORTED_COMPILERS="gnu,intel,aocc"
    MACHINE_META_STANDALONE_HINT="module load gcc/12.3.0 openmpi hdf5 netcdf-c parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="TBD"
    MACHINE_META_NOTES="Newer LCRC cluster (replaces Bebop). Validate before promoting last_validated."
}

#---------- Crux (ALCF, ANL) ----------
machine_crux_match() {
    [[ "${LMOD_SYSTEM_NAME:-}" == "crux" ]] && return 0
    [[ "$(_hn)" == crux* ]]
}
machine_crux_meta() {
    MACHINE_META_E3SM_NAME="crux"           # TODO verify
    MACHINE_META_DEFAULT_COMPILER="gnu"
    MACHINE_META_SUPPORTED_COMPILERS="gnu,cray,nvhpc"
    MACHINE_META_STANDALONE_HINT="module load PrgEnv-gnu cray-hdf5-parallel cray-netcdf-hdf5parallel cray-parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="TBD"
    MACHINE_META_NOTES="Cray PrgEnv. Compiler wrappers are cc/CC/ftn (auto-detected); --mpi-root not needed."
}

#---------- ANL/GCE (Linux Ubuntu) ----------
machine_gce_match() {
    [[ "${LMOD_SYSTEM_NAME:-}" == "gce" ]] && return 0
    case "$(_hn)" in
        gce*|*.gce.anl.gov|gce-*) return 0 ;;
    esac
    return 1
}
machine_gce_meta() {
    MACHINE_META_E3SM_NAME="anlgce-ub22"      # ANL/GCE Ubuntu 22 entry in config_machines.xml
    MACHINE_META_DEFAULT_COMPILER="gnu"
    MACHINE_META_SUPPORTED_COMPILERS="gnu,intel"
    MACHINE_META_STANDALONE_HINT="module load gcc mpich hdf5 netcdf-c parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="2026-05-08"
    MACHINE_META_NOTES="ANL Climate dev cluster. Spack-managed modules; ensure HDF5/NetCDF/PNetCDF are loaded before invoking."
}

#---------- Perlmutter CPU partition (NERSC) ----------
# `--machine=perlmutter` is an alias for the CPU partition (the common default).
# For GPU nodes use `--machine=pm-gpu` explicitly -- auto-detection cannot
# distinguish CPU vs GPU login nodes, since both share the perlmutter NERSC_HOST.
machine_perlmutter_match() {
    [[ "${NERSC_HOST:-}" == "perlmutter" ]] && return 0
    [[ "${LMOD_SYSTEM_NAME:-}" == "perlmutter" ]] && return 0
    [[ "$(_hn)" == nid* || "$(_hn)" == login* ]] && [[ -d /opt/cray/pe ]] && return 0
    return 1
}
machine_perlmutter_meta() {
    MACHINE_META_E3SM_NAME="pm-cpu"
    MACHINE_META_DEFAULT_COMPILER="gnu"
    MACHINE_META_SUPPORTED_COMPILERS="gnu,intel,nvidia,aocc"
    MACHINE_META_STANDALONE_HINT="module load PrgEnv-gnu cray-hdf5-parallel cray-netcdf-hdf5parallel cray-parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="2026-05-08"
    MACHINE_META_NOTES="Cray PrgEnv (CPU partition). Compiler wrappers cc/CC/ftn auto-detected. For GPU builds use --machine=pmgpu."
}

#---------- Perlmutter GPU partition (NERSC) ----------
# Same login nodes as pm-cpu; the user must opt in to the GPU build by name.
# Auto-detection deliberately does NOT match -- 'auto' resolves to perlmutter
# (CPU). To build for GPU, pass --machine=pmgpu.
# Registry name uses 'pmgpu' (no dash) because bash function names can't
# reliably contain '-'. The e3sm_name field still maps to "pm-gpu" for CIME.
machine_pmgpu_match() {
    return 1   # explicit-only
}
machine_pmgpu_meta() {
    MACHINE_META_E3SM_NAME="pm-gpu"
    MACHINE_META_DEFAULT_COMPILER="nvidia"
    MACHINE_META_SUPPORTED_COMPILERS="gnu,nvidia"
    MACHINE_META_STANDALONE_HINT="module load PrgEnv-nvidia cudatoolkit cray-hdf5-parallel cray-netcdf-hdf5parallel cray-parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="TBD"
    MACHINE_META_NOTES="Perlmutter GPU partition. Default compiler is nvidia. Sibling of perlmutter; no auto-detection -- pass --machine=pmgpu explicitly."
}

# Reset the meta globals before invoking a machine_<name>_meta() function
reset_machine_meta() {
    MACHINE_META_E3SM_NAME=""
    MACHINE_META_DEFAULT_COMPILER=""
    MACHINE_META_SUPPORTED_COMPILERS=""
    MACHINE_META_STANDALONE_HINT=""
    MACHINE_META_LAST_VALIDATED=""
    MACHINE_META_NOTES=""
}

# Returns the name of the first registered machine whose match() returns 0,
# or empty if none match.
detect_machine() {
    local m
    for m in $MACHINE_REGISTRY; do
        if "machine_${m}_match" 2>/dev/null; then
            printf '%s' "$m"
            return 0
        fi
    done
    printf ''
}

# Validates that $1 is a registered machine name. Returns 0 if so.
is_known_machine() {
    local m="$1" r
    for r in $MACHINE_REGISTRY; do
        [[ "$r" == "$m" ]] && return 0
    done
    return 1
}

#-----------------------------------------------------------------------------
# CIME machine auto-discovery (E3SM config_machines.xml lookup)
#-----------------------------------------------------------------------------
# When --profile=e3sm and --e3sm-root is set, allow any machine from
# config_machines.xml even if it's not in the curated MACHINE_REGISTRY.
# E3SM's XML maintains 40+ machines; we don't try to mirror them all.
# The curated DB is the convenience path (auto-detect, hand-tuned notes,
# validated dates); CIME-discovered entries are best-effort.

_cime_xml_path() {
    printf '%s' "${E3SM_ROOT:-}/cime_config/machines/config_machines.xml"
}

# Returns 0 if $1 is defined as <machine MACH="$1"> in config_machines.xml.
_e3sm_machine_exists() {
    local name="$1" xml
    xml="$(_cime_xml_path)"
    [[ -f "$xml" ]] || return 1
    grep -q "MACH=\"$name\"" "$xml"
}

# Prints the <COMPILERS> CSV for $1 from config_machines.xml. Empty if not found.
_e3sm_machine_compilers() {
    local name="$1" xml
    xml="$(_cime_xml_path)"
    [[ -f "$xml" ]] || { printf ''; return 0; }
    awk -v m="$name" '
        $0 ~ "<machine MACH=\""m"\">" { in_m = 1 }
        in_m && /<COMPILERS>/ {
            sub(/.*<COMPILERS>/, ""); sub(/<\/COMPILERS>.*/, "")
            print; exit
        }
        in_m && /<\/machine>/ { in_m = 0 }
    ' "$xml"
}

# Lists every MACH= entry in config_machines.xml (one per line, no sort).
_e3sm_machine_list() {
    local xml
    xml="$(_cime_xml_path)"
    [[ -f "$xml" ]] || { printf ''; return 0; }
    grep -oE 'MACH="[^"]+"' "$xml" | sed 's/MACH="//; s/"$//'
}

# Synthesize MACHINE_META_* globals for a CIME-discovered machine. The
# curated DB's match()/meta() functions don't exist for these, so we
# populate the meta directly from config_machines.xml. Fields we leave
# empty (notes, standalone_hint) are intentional -- the curated DB is
# where hand-curated guidance lives; CIME entries are pass-through.
synthesize_cime_machine_meta() {
    local name="$1" cime_compilers
    reset_machine_meta
    MACHINE_META_E3SM_NAME="$name"
    cime_compilers="$(_e3sm_machine_compilers "$name")"
    cime_compilers="${cime_compilers:-gnu}"   # safe fallback if XML is malformed
    MACHINE_META_DEFAULT_COMPILER="${cime_compilers%%,*}"
    MACHINE_META_SUPPORTED_COMPILERS="$cime_compilers"
    MACHINE_META_STANDALONE_HINT=""
    MACHINE_META_LAST_VALIDATED="auto-discovered"
    MACHINE_META_NOTES="Synthesized from config_machines.xml. Not in install-moab.sh's curated list -- if you'll use this machine regularly, consider adding a hand-tuned entry per install/CONTRIBUTING-MACHINES.md."
}

#-----------------------------------------------------------------------------
# Pretty output
#-----------------------------------------------------------------------------
COLOR_RED=$'\033[0;31m'
COLOR_GREEN=$'\033[0;32m'
COLOR_YELLOW=$'\033[0;33m'
COLOR_BLUE=$'\033[0;34m'
COLOR_RESET=$'\033[0m'
[[ -t 1 ]] || { COLOR_RED=""; COLOR_GREEN=""; COLOR_YELLOW=""; COLOR_BLUE=""; COLOR_RESET=""; }

# All progress output goes to stderr so functions can return values via stdout
# (e.g. fetch_tpl_archive prints the archive path; capturing with $(...) must
# not pick up log lines).
# Output functions. Two visibility tiers:
#   * Always visible (key updates):  section(), ok(), warn(), die()
#   * Verbose-only:                  log()
# The default is quiet; users get phase milestones + success/warning/error lines.
# Pass --verbose (or set VERBOSE=yes) for the full banner-and-progress firehose.
log()    { [[ "${VERBOSE:-no}" == "yes" ]] && printf '%s[install-moab]%s %s\n' "$COLOR_BLUE" "$COLOR_RESET" "$*" >&2; return 0; }
ok()     { printf '%s[install-moab]%s %s%s%s\n' "$COLOR_BLUE" "$COLOR_RESET" "$COLOR_GREEN" "$*" "$COLOR_RESET" >&2; }
warn()   { printf '%s[install-moab]%s %sWARNING:%s %s\n' "$COLOR_BLUE" "$COLOR_RESET" "$COLOR_YELLOW" "$COLOR_RESET" "$*" >&2; }
die()    { printf '%s[install-moab]%s %sERROR:%s %s\n' "$COLOR_BLUE" "$COLOR_RESET" "$COLOR_RED" "$COLOR_RESET" "$1" >&2; exit "${2:-1}"; }
# section: always visible, but compact in quiet mode (single line) and full
# equals-bracket banner in verbose. Either form is the user-visible signal
# that a new phase is starting.
section(){
    if [[ "${VERBOSE:-no}" == "yes" ]]; then
        printf '\n%s========== %s ==========%s\n\n' "$COLOR_BLUE" "$*" "$COLOR_RESET" >&2
    else
        printf '%s[install-moab]%s %s>>%s %s\n' "$COLOR_BLUE" "$COLOR_RESET" "$COLOR_BLUE" "$COLOR_RESET" "$*" >&2
    fi
}

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Builds MOAB and its TPL stack (eigen3, zoltan, tempestremap) for E3SM.
Each TPL is built standalone and then handed to MOAB as a pre-built
dependency, so MOAB can be driven via either autotools or CMake.

Required environment variables (or flags), unless --serial-build is given:
  PNETCDF_PATH      Parallel-NetCDF root         (--with-pnetcdf)

Optional (paired) environment variables (or flags):
  HDF5_ROOT         HDF5 install root (--with-hdf5 / --hdf5-root). In the
                    default (parallel) mode, must be a parallel build --
                    checked via \$HDF5_ROOT/lib/libhdf5.settings ("Parallel
                    HDF5: yes"). Under --serial-build, must be a SERIAL build
                    instead (the check is inverted).
  NETCDF_C_PATH     NetCDF-C install root (--with-netcdf / --netcdf-root).
                    Aliases NETCDF_PATH/NETCDF_DIR/NETCDF_ROOT/NETCDFROOT are
                    used as a fallback if NETCDF_C_PATH itself isn't set.
                    Requires HDF5_ROOT to also be set. Checked via
                    \`nc-config --all\` for NetCDF-4 support, and -- unless
                    --serial-build is given -- for parallel I/O support too
                    (inverted under --serial-build: must be serial), plus
                    cross-checked against HDF5_ROOT via \`nc-config --libs\`.
  If neither is set, MOAB builds without HDF5/NetCDF-4 support and
  TempestRemap builds library-only (no I/O tools) -- still linkable from MOAB.

  --serial-build    Build MOAB without MPI. PNETCDF_PATH and MPI_ROOT (if
                    set) are ignored with a warning, Zoltan (MPI-based) is
                    skipped entirely, and HDF5_ROOT/NETCDF_C_PATH (if given)
                    must be SERIAL builds rather than parallel ones.
                    TempestRemap and Eigen3 are still built as usual.

Optional but recommended:
  MPI_ROOT          MPI installation root. If set, compiler wrappers are taken
                    from \$MPI_ROOT/bin/mpicc etc., and --with-mpi=\$MPI_ROOT is
                    passed to MOAB. If unset (e.g. Cray PrgEnv where wrappers
                    are cc/CC/ftn), the script falls back to PATH lookup of
                    mpicc/mpicxx/mpif90/mpif77 with sensible alternates
                    (mpic++, mpifort, mpiifort, ftn).
                    User-set CC/CXX/FC/F77 (env or --cc etc.) always win.

Common options:
  --prefix=PATH         MOAB install prefix          [PREFIX_PATH=$PREFIX_PATH]
  --tpl-prefix=PATH     TPL install root             [TPL_PREFIX=\$PREFIX_PATH/tpls]
  --build-dir=PATH      Build/work dir               [BUILD_DIR=\$PWD/moab-build]
  --src-dir=PATH        Use this MOAB checkout (NO git operations performed).
                        If omitted, the script clones into \$BUILD_DIR/moab-src
                        and updates it on every run.
  --moab-repo=URL       MOAB git remote              [MOAB_REPO_URL=$MOAB_REPO_URL]
  --moab-branch=NAME    MOAB branch                  [MOAB_BRANCH=$MOAB_BRANCH]
  --no-source-update    Skip git fetch+reset on the script-managed clone
  --jobs=N              Parallel make jobs           [JOBS=$JOBS]
  --build-system=BS     autotools | cmake            [BUILD_SYSTEM=$BUILD_SYSTEM]
  --mpi-root=PATH       MPI root
  --hdf5-root=PATH      HDF5 root (optional; must be a parallel build)
  --netcdf-root=PATH    NetCDF-C root (optional; requires --hdf5-root too)
  --pnetcdf-root=PATH   Parallel-NetCDF root (required unless --serial-build)
  --serial-build        Build without MPI: PNetCDF/MPI_ROOT ignored (warned),
                        Zoltan skipped, HDF5/NetCDF-C (if given) must be
                        serial builds instead of parallel ones.
  --cc=BIN              C compiler                   [CC=$CC_BIN]
  --cxx=BIN             C++ compiler                 [CXX=$CXX_BIN]
  --fc=BIN              Fortran compiler             [FC=$FC_BIN]
  --f77=BIN             F77 compiler                 [F77=$F77_BIN]
  --shared              Build shared libraries
  --no-static           Disable static (implies --shared)
  --no-debug            Disable debug symbols
  --no-optimize         Disable compiler optimization
  --check               Run "make check" after build
  --clean               Wipe BUILD_DIR before configuring (full restart)
  --clean-tpls          Wipe TPL_PREFIX before TPL builds
  --no-reuse-tpls       Always rebuild TPLs even if already installed
  --reconfigure         Force MOAB re-configure even if already configured
  --skip-mpi-validation Skip the MPI compile/link sanity test (only if you
                        cannot compile on this host)
  --no-tail             Suppress live tail of TPL build logs (off by default
                        unless --verbose; pass TAIL_LOGS=yes to override).
  --verbose, -v         Show full informational output: orchestration banner,
                        per-file verification details, per-line TPL build
                        log tail. Default mode is quiet -- only phase
                        milestones, success markers, warnings, and errors.
  --dry-run             Print all commands, do nothing
  --print               Print only the resolved MOAB configure/cmake command
                        (copy-pasteable, no banner). Implies --dry-run.
  --print-spack-spec    Print a Spack spec equivalent to the resolved config
                        (compiler family, MPI, TPL versions). User must run
                        spack themselves: spack install \$(install-moab.sh
                        --print-spack-spec [...]). Implies --dry-run.
  --profile=NAME        standalone (default) | e3sm. With standalone, the
                        script trusts whatever environment you have already
                        loaded (typical for MOAB downstream users). With e3sm,
                        the script sources modules + env vars from
                        \$E3SM_ROOT/cime_config/machines/config_machines.xml
                        for the resolved (machine, compiler) pair.
  --e3sm-root=PATH      Path to E3SM checkout (or set \$E3SM_ROOT). Optional
                        for --profile=e3sm when the query_machine_env tier is
                        usable (it self-bootstraps E3SM's config_machines.xml
                        and CIME from GitHub); required when falling back to
                        the bundled scripts/e3sm_env.py, which has no fetch
                        capability. When given, must contain
                        cime_config/machines/config_machines.xml.
  --skip-query-machine-env
                        Under --profile=e3sm, skip the lazily-fetched
                        vijaysm/e3sm-machine-env query_machine_env tool and
                        go straight to the bundled scripts/e3sm_env.py
                        (useful offline, or where runtime git fetches of
                        third-party repos aren't allowed). Requires
                        --e3sm-root/\$E3SM_ROOT to be set.
  --yes, -y             Skip the e3sm-profile env confirmation prompt. Required
                        when stdin is not a tty (CI, piped input). Equivalent
                        to ASSUME_YES=yes.
  --machine=NAME        Use the named machine entry from the database. NAME=auto
                        (default) auto-detects via hostname/NERSC_HOST/
                        LMOD_SYSTEM_NAME. Pass --list-machines to see all entries.
                        Shortcut: --machine=NAME:COMPILER (e.g. perlmutter:intel)
                        is equivalent to --machine=NAME --compiler=COMPILER.
  --compiler=NAME       Compiler family on the chosen machine (gnu, intel, cray,
                        nvidia, aocc, ...). Defaults to the machine entry's
                        default_compiler. Informational in Push 1.
  --list-machines       Print the registered machine entries with last-validated
                        dates, mark the auto-detected one, and exit.
  --self-check          Validate machine DB integrity (function presence,
                        required META fields, date format, default-compiler
                        membership in supported list). If --e3sm-root is set,
                        also cross-check that each entry's E3SM_NAME exists in
                        config_machines.xml. Exit 0 on pass, 2 on any problem.
                        Suitable for CI.
  --extra=ARGS          Extra args appended to MOAB invocation
  --extra-zoltan=ARGS   Extra args appended to Zoltan's configure (verbatim)
  --extra-tempestremap=ARGS
                        Extra args appended to TempestRemap's configure (verbatim).
                        Use this for site-specific BLAS/LAPACK selection, e.g.
                          --extra-tempestremap="--with-blas=-L/opt/mkl/lib -lmkl_rt \
                                                --with-lapack=-L/opt/mkl/lib"
                        or pass LIBS=/LDFLAGS=/CPPFLAGS= overrides directly.
                        Changing this between runs auto-triggers a rebuild of that
                        TPL even if the install marker exists.
  --blaslapack-root=PATH BLAS/LAPACK install root for TempestRemap. Tries
                        PATH, PATH/lib, PATH/lib64, PATH/lib/intel64,
                        PATH/lib/intel64_lin for libblas.a/liblapack.a (or
                        MKL / Cray-libsci equivalents), static-then-shared.
                        Use when the compiler doesn't supply BLAS/LAPACK
                        automatically and TempestRemap's configure can't find
                        it. Ignored if --extra-tempestremap already sets
                        --with-blas/--with-lapack. Changing this between runs
                        auto-triggers a rebuild of TempestRemap.
  --cppflags=ARGS       Extra CPPFLAGS appended to TempestRemap's configure
                        (e.g. -I paths for a nonstandard BLAS/LAPACK header
                        location). Changing this auto-triggers a rebuild.
  --cxxflags=ARGS       Extra CXXFLAGS appended to TempestRemap's configure.
                        Changing this auto-triggers a rebuild.

Resume behavior (default; opt out with --clean / --no-reuse-tpls / --reconfigure):
  * TPLs whose install marker exists are skipped
  * MOAB is not re-configured if its build dir is already configured AND the
    fingerprint of the configure args matches the last successful run
  * make / cmake --build / make install run incrementally on every invocation,
    so a transient compiler error is fixed by editing the source and re-running

Robustness knobs (env vars):
  DOWNLOAD_RETRIES=$DOWNLOAD_RETRIES         Tarball download attempts
  DOWNLOAD_RETRY_DELAY=$DOWNLOAD_RETRY_DELAY  Backoff seconds per retry
  TPL_MAX_ATTEMPTS=$TPL_MAX_ATTEMPTS              Per-TPL configure retry budget
  TPL_MIRROR=URL                              Override default TPL mirror
  EXTRA_MOAB_ARGS="..."                       Extra args appended to MOAB invocation
  EXTRA_ZOLTAN_ARGS="..."                     Extra args appended to Zoltan configure
  EXTRA_TEMPESTREMAP_ARGS="..."               Extra args appended to TempestRemap configure
  BLASLAPACK_ROOT=PATH                        Same as --blaslapack-root
  TEMPESTREMAP_CPPFLAGS="..."                 Same as --cppflags
  TEMPESTREMAP_CXXFLAGS="..."                 Same as --cxxflags

  -h, --help            Show this help
EOF
}

#-----------------------------------------------------------------------------
# Argument parsing
#-----------------------------------------------------------------------------
# Normalize space-separated `--flag value` to `--flag=value` for known
# value-taking flags so users can write either form. The case-statement
# parser below only handles the `=` form, so this rewrite makes both
# work without duplicating cases. Boolean flags (--dry-run, --shared,
# --list-machines, etc.) are not in the list and pass through unchanged.
_VALUE_FLAGS_RE='^(--prefix|--tpl-prefix|--build-dir|--src-dir|--moab-repo|--moab-branch|--jobs|--build-system|--mpi-root|--hdf5-root|--netcdf-root|--pnetcdf-root|--cc|--cxx|--fc|--f77|--extra|--extra-zoltan|--extra-tempestremap|--blaslapack-root|--cppflags|--cxxflags|--machine|--compiler|--profile|--e3sm-root)$'
_NORMALIZED_ARGS=()
while [[ $# -gt 0 ]]; do
    if [[ "$1" =~ $_VALUE_FLAGS_RE ]]; then
        if [[ $# -lt 2 ]]; then
            die "flag $1 requires a value (use $1=VALUE or $1 VALUE)" 1
        fi
        _NORMALIZED_ARGS+=("$1=$2")
        shift 2
    else
        _NORMALIZED_ARGS+=("$1")
        shift
    fi
done
set -- ${_NORMALIZED_ARGS[@]+"${_NORMALIZED_ARGS[@]}"}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --prefix=*)        PREFIX_PATH="${1#*=}" ;;
        --tpl-prefix=*)    TPL_PREFIX="${1#*=}" ;;
        --build-dir=*)     BUILD_DIR="${1#*=}";  _USER_SET_BUILD_DIR=yes ;;
        --src-dir=*)       MOAB_SRC_DIR="${1#*=}"; _USER_SET_MOAB_SRC=yes ;;
        --moab-repo=*)     MOAB_REPO_URL="${1#*=}" ;;
        --moab-branch=*)   MOAB_BRANCH="${1#*=}" ;;
        --no-source-update) NO_SOURCE_UPDATE=yes ;;
        --jobs=*)          JOBS="${1#*=}" ;;
        --build-system=*)  BUILD_SYSTEM="${1#*=}" ;;
        --mpi-root=*)      MPI_ROOT="${1#*=}" ;;
        --hdf5-root=*)     HDF5_ROOT="${1#*=}" ;;
        --netcdf-root=*)   NETCDF_C_PATH="${1#*=}" ;;
        --pnetcdf-root=*)  PNETCDF_PATH="${1#*=}" ;;
        --cc=*)            CC_BIN="${1#*=}";  _FLAG_HAS_CC=yes ;;
        --cxx=*)           CXX_BIN="${1#*=}"; _FLAG_HAS_CXX=yes ;;
        --fc=*)            FC_BIN="${1#*=}";  _FLAG_HAS_FC=yes ;;
        --f77=*)           F77_BIN="${1#*=}"; _FLAG_HAS_F77=yes ;;
        --shared)          ENABLE_SHARED=yes ;;
        --no-static)       ENABLE_STATIC=no; ENABLE_SHARED=yes ;;
        --no-debug)        ENABLE_DEBUG=no ;;
        --no-optimize)     ENABLE_OPTIMIZE=no ;;
        --check)           RUN_CHECK=yes ;;
        --clean)           CLEAN_BUILD=yes ;;
        --clean-tpls)      CLEAN_TPLS=yes ;;
        --no-reuse-tpls)   REUSE_TPLS=no ;;
        --reconfigure)     RECONFIGURE=yes ;;
        --skip-mpi-validation) SKIP_MPI_VALIDATION=yes ;;
        --skip-query-machine-env) SKIP_QUERY_MACHINE_ENV=yes ;;
        --serial-build)    SERIAL_BUILD=yes ;;
        --no-tail)         TAIL_LOGS=no ;;
        --verbose|-v)      VERBOSE=yes ;;
        --dry-run)         DRY_RUN=yes ;;
        --print)           PRINT_MODE=yes; DRY_RUN=yes ;;
        --print-spack-spec) PRINT_SPACK_SPEC=yes; DRY_RUN=yes ;;
        --extra=*)               EXTRA_MOAB_ARGS="${1#*=}" ;;
        --extra-zoltan=*)        EXTRA_ZOLTAN_ARGS="${1#*=}" ;;
        --extra-tempestremap=*)  EXTRA_TEMPESTREMAP_ARGS="${1#*=}" ;;
        --blaslapack-root=*)     BLASLAPACK_ROOT="${1#*=}" ;;
        --cppflags=*)            TEMPESTREMAP_CPPFLAGS="${1#*=}" ;;
        --cxxflags=*)            TEMPESTREMAP_CXXFLAGS="${1#*=}" ;;
        --machine=*)
            # Support --machine=NAME:COMPILER as a shortcut for
            # --machine=NAME --compiler=COMPILER. An explicit --compiler=
            # appearing later still wins via this loop's last-flag-wins
            # parsing.
            _arg="${1#*=}"
            if [[ "$_arg" == *:* ]]; then
                MACHINE_NAME="${_arg%%:*}"
                COMPILER_FAMILY="${_arg#*:}"
            else
                MACHINE_NAME="$_arg"
            fi
            ;;
        --compiler=*)            COMPILER_FAMILY="${1#*=}" ;;
        --list-machines)         _LIST_MACHINES=yes ;;
        --self-check)            _SELF_CHECK=yes ;;
        --profile=*)             PROFILE="${1#*=}" ;;
        --e3sm-root=*)           E3SM_ROOT="${1#*=}" ;;
        --yes|-y|--no-confirm)   ASSUME_YES=yes ;;
        -h|--help)         usage; exit 0 ;;
        *) die "unknown option: $1 (use --help)" 1 ;;
    esac
    shift
done

# Resolve TAIL_LOGS now that --verbose has been parsed.
# RULE: --verbose is the single source of truth for output verbosity.
#   * VERBOSE=no  -> TAIL_LOGS forced to no    (env-set TAIL_LOGS=yes is IGNORED;
#                                                quiet means quiet, period)
#   * VERBOSE=yes -> TAIL_LOGS defaults to yes (env-set TAIL_LOGS=no still wins
#                                                so power users can disable just
#                                                the tail while keeping the rest
#                                                of the verbose banner)
if [[ "$VERBOSE" == "yes" ]]; then
    [[ -z "$TAIL_LOGS" ]] && TAIL_LOGS=yes
else
    TAIL_LOGS=no
fi

#-----------------------------------------------------------------------------
# --list-machines: print the registry and exit (does not require any env)
#-----------------------------------------------------------------------------
list_machines() {
    printf 'Registered machines:\n\n'
    printf '  %-12s %-14s %-7s %-25s %s\n' "NAME" "E3SM_NAME" "DEFAULT" "SUPPORTED" "LAST-VALIDATED"
    printf '  %-12s %-14s %-7s %-25s %s\n' "----" "---------" "-------" "---------" "--------------"
    local m detected
    detected="$(detect_machine)"
    for m in $MACHINE_REGISTRY; do
        reset_machine_meta
        "machine_${m}_meta"
        local mark=" "
        [[ -n "$detected" && "$detected" == "$m" ]] && mark="*"
        printf ' %s%-12s %-14s %-7s %-25s %s\n' "$mark" "$m" \
            "${MACHINE_META_E3SM_NAME:--}" \
            "$MACHINE_META_DEFAULT_COMPILER" \
            "$MACHINE_META_SUPPORTED_COMPILERS" \
            "$MACHINE_META_LAST_VALIDATED"
    done
    printf '\n'
    [[ -n "$detected" ]] && printf '  * = auto-detected on this host (--machine=auto resolves to this)\n\n'

    # When --e3sm-root is set, also show every CIME-known machine. Skip the
    # ones already covered by curated entries (matched by E3SM_NAME).
    if [[ -n "${E3SM_ROOT:-}" && -f "$(_cime_xml_path)" ]]; then
        printf '\nE3SM CIME-known machines (use any via --machine=NAME --profile=e3sm):\n'
        printf '  %-22s %s\n' "NAME" "COMPILERS"
        printf '  %-22s %s\n' "----" "---------"
        local cime_m curated_e3sm_names="" rname
        for rname in $MACHINE_REGISTRY; do
            reset_machine_meta; "machine_${rname}_meta"
            [[ -n "$MACHINE_META_E3SM_NAME" ]] && curated_e3sm_names="$curated_e3sm_names $MACHINE_META_E3SM_NAME"
        done
        for cime_m in $(_e3sm_machine_list | sort); do
            # Skip CIME entries that are already covered by a curated entry
            [[ " $curated_e3sm_names " == *" $cime_m "* ]] && continue
            local cmps; cmps="$(_e3sm_machine_compilers "$cime_m")"
            printf '  %-22s %s\n' "$cime_m" "$cmps"
        done
        printf '\n'
    else
        printf '\nTip: pass --e3sm-root=PATH along with --list-machines to also see\n'
        printf '     the full list of E3SM machines (--profile=e3sm allows any of them).\n\n'
    fi

    printf 'Pick a machine + compiler:  --machine=NAME --compiler=NAME\n'
    printf 'Or the shortcut form:       --machine=NAME:COMPILER     (e.g. --machine=perlmutter:intel)\n'
    printf 'Inspect the resolved env:   --machine=NAME --dry-run\n'
}
if [[ "${_LIST_MACHINES:-no}" == "yes" ]]; then
    list_machines
    exit 0
fi

#-----------------------------------------------------------------------------
# --self-check: validate machine DB integrity (CI-friendly)
#-----------------------------------------------------------------------------
# Verifies, for every entry in MACHINE_REGISTRY:
#   * machine_<name>_match  function exists and is callable
#   * machine_<name>_meta   function exists and populates required fields
#   * MACHINE_META_DEFAULT_COMPILER is non-empty
#   * MACHINE_META_DEFAULT_COMPILER appears in MACHINE_META_SUPPORTED_COMPILERS
#   * MACHINE_META_LAST_VALIDATED is YYYY-MM-DD or "TBD"
#   * If --e3sm-root is set: MACHINE_META_E3SM_NAME (when non-empty) appears
#     as a MACH= attribute in config_machines.xml
#
# Exits 0 with summary if all entries pass; exits 2 if anything failed.
self_check() {
    local fails=0 entries=0 m
    local cm_xml=""
    if [[ -n "$E3SM_ROOT" && -f "$E3SM_ROOT/cime_config/machines/config_machines.xml" ]]; then
        cm_xml="$E3SM_ROOT/cime_config/machines/config_machines.xml"
    fi

    log "Self-check: validating $(echo $MACHINE_REGISTRY | wc -w | tr -d ' ') machine entries..."
    [[ -n "$cm_xml" ]] && log "  CIME cross-check enabled (via $cm_xml)"

    for m in $MACHINE_REGISTRY; do
        entries=$((entries + 1))
        local prefix="  [$m]"

        # 1. functions exist
        if ! declare -f "machine_${m}_match" >/dev/null; then
            warn "$prefix missing function: machine_${m}_match()"
            fails=$((fails + 1))
            continue
        fi
        if ! declare -f "machine_${m}_meta" >/dev/null; then
            warn "$prefix missing function: machine_${m}_meta()"
            fails=$((fails + 1))
            continue
        fi

        # 2. meta() populates fields
        reset_machine_meta
        "machine_${m}_meta"

        if [[ -z "$MACHINE_META_DEFAULT_COMPILER" ]]; then
            warn "$prefix MACHINE_META_DEFAULT_COMPILER is empty"
            fails=$((fails + 1))
        fi
        if [[ -z "$MACHINE_META_LAST_VALIDATED" ]]; then
            warn "$prefix MACHINE_META_LAST_VALIDATED is empty"
            fails=$((fails + 1))
        elif [[ "$MACHINE_META_LAST_VALIDATED" != "TBD" \
             && ! "$MACHINE_META_LAST_VALIDATED" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]]; then
            warn "$prefix MACHINE_META_LAST_VALIDATED='$MACHINE_META_LAST_VALIDATED' is not 'TBD' or YYYY-MM-DD"
            fails=$((fails + 1))
        fi

        # 3. default compiler ⊂ supported compilers
        if [[ -n "$MACHINE_META_SUPPORTED_COMPILERS" \
           && -n "$MACHINE_META_DEFAULT_COMPILER" \
           && ",$MACHINE_META_SUPPORTED_COMPILERS," != *",$MACHINE_META_DEFAULT_COMPILER,"* ]]; then
            warn "$prefix default compiler '$MACHINE_META_DEFAULT_COMPILER' not in supported '$MACHINE_META_SUPPORTED_COMPILERS'"
            fails=$((fails + 1))
        fi

        # 4. CIME cross-check
        if [[ -n "$cm_xml" && -n "$MACHINE_META_E3SM_NAME" ]]; then
            if ! grep -q "MACH=\"$MACHINE_META_E3SM_NAME\"" "$cm_xml"; then
                warn "$prefix e3sm_name='$MACHINE_META_E3SM_NAME' not found in $cm_xml"
                fails=$((fails + 1))
            fi
        fi
    done

    if (( fails > 0 )); then
        warn "Self-check: $fails problem(s) across $entries entries"
        return 1
    fi
    ok "Self-check: $entries entries OK"
    return 0
}
if [[ "${_SELF_CHECK:-no}" == "yes" ]]; then
    if self_check; then exit 0; else exit 2; fi
fi

#-----------------------------------------------------------------------------
# Resolve --machine and --compiler
#-----------------------------------------------------------------------------
# Resolution order:
#   --machine=NAME       -> exact lookup, error if unknown
#   --machine=auto       -> detect_machine (matches first registered match() that returns 0)
#   <unset>              -> same as auto
# After resolution, the chosen machine's meta() is invoked, populating
# MACHINE_META_* globals. --compiler=NAME, if not passed, defaults to
# MACHINE_META_DEFAULT_COMPILER. The compiler family is informational in
# Push 1; Push 2 will use it to drive E3SM CIME env resolution.
apply_machine_defaults() {
    local requested="${MACHINE_NAME:-auto}"
    local resolved=""

    if [[ "$requested" == "auto" || -z "$requested" ]]; then
        resolved="$(detect_machine)"
        if [[ -z "$resolved" ]]; then
            # No registered match -- the orchestration banner will say so.
            MACHINE_NAME=""
            return 0
        fi
        MACHINE_NAME="$resolved"
    else
        MACHINE_NAME="$requested"
    fi

    # Resolve metadata. Three paths:
    #   1. Curated entry in MACHINE_REGISTRY -- use the hand-tuned meta()
    #   2. Not curated, but exists in CIME XML and --profile=e3sm with
    #      --e3sm-root set -- synthesize a minimal entry on the fly
    #   3. Neither -- error with a hint about --list-machines and CIME
    if is_known_machine "$MACHINE_NAME"; then
        reset_machine_meta
        "machine_${MACHINE_NAME}_meta"
    elif [[ "$PROFILE" == "e3sm" && -n "${E3SM_ROOT:-}" ]] && _e3sm_machine_exists "$MACHINE_NAME"; then
        log "Machine '$MACHINE_NAME' not in install-moab.sh's curated registry,"
        log "  but found in $(_cime_xml_path) -- using as-is."
        synthesize_cime_machine_meta "$MACHINE_NAME"
    elif [[ "$PROFILE" == "e3sm" && -z "${E3SM_ROOT:-}" ]]; then
        log "Machine '$MACHINE_NAME' not in install-moab.sh's curated registry."
        log "  No --e3sm-root given to check locally -- passing it through to"
        log "  query_machine_env, which self-bootstraps E3SM's"
        log "  config_machines.xml and will validate it (or fail clearly if"
        log "  the name is wrong)."
        synthesize_cime_machine_meta "$MACHINE_NAME"
    else
        local hint="try --list-machines"
        if [[ -n "${E3SM_ROOT:-}" ]]; then
            hint="$hint --e3sm-root=$E3SM_ROOT  (shows all CIME-known machines)"
        else
            hint="$hint, or pass --e3sm-root=PATH to allow any machine from E3SM's config_machines.xml"
        fi
        die "unknown machine: $MACHINE_NAME ($hint)" 1
    fi

    if [[ -z "$COMPILER_FAMILY" ]]; then
        COMPILER_FAMILY="$MACHINE_META_DEFAULT_COMPILER"
    fi

    # Validate compiler against supported list (warning only; user may know better)
    local supported="$MACHINE_META_SUPPORTED_COMPILERS"
    if [[ -n "$supported" && ",$supported," != *",$COMPILER_FAMILY,"* ]]; then
        warn "compiler '$COMPILER_FAMILY' not in $MACHINE_NAME's supported list ($supported); proceeding anyway"
    fi
}
apply_machine_defaults

#-----------------------------------------------------------------------------
# Profile resolution + E3SM environment loading
#-----------------------------------------------------------------------------
# --profile=e3sm        (default) Source modules + env vars from
#                       $E3SM_ROOT/cime_config/machines/config_machines.xml
#                       for the resolved machine + compiler. Requires that
#                       --e3sm-root or $E3SM_ROOT be set, and that
#                       MACHINE_META_E3SM_NAME is non-empty for the chosen
#                       machine entry.
# --profile=standalone  Trust whatever environment the user already has
#                       loaded. No CIME interaction. Same behavior as Push 1
#                       and prior, suitable for MOAB downstream users who
#                       don't have an E3SM checkout.
case "$PROFILE" in
    e3sm|standalone) ;;
    *) die "--profile must be one of: e3sm, standalone (got: $PROFILE)" 1 ;;
esac

# Adapter: some E3SM machines export aliases that install-moab.sh doesn't
# look for directly. Normalize so the rest of the script just sees the names
# it expects.
adapt_e3sm_env_to_install_moab_vars() {
    # NETCDF_C_PATH: bebop/improv/pm-cpu use NETCDF_C_PATH; anlgce-ub22 + crux
    # use NETCDF_PATH. If only the latter is set, alias it.
    if [[ -z "${NETCDF_C_PATH:-}" && -n "${NETCDF_PATH:-}" ]]; then
        export NETCDF_C_PATH="$NETCDF_PATH"
    fi
    # HDF5_ROOT: Cray PrgEnv sets CRAY_HDF5_PARALLEL_PREFIX via cray-hdf5-parallel.
    # MOAB / install-moab.sh wants HDF5_ROOT.
    if [[ -z "${HDF5_ROOT:-}" && -n "${CRAY_HDF5_PARALLEL_PREFIX:-}" ]]; then
        export HDF5_ROOT="$CRAY_HDF5_PARALLEL_PREFIX"
    fi
    # Cray libsci: cray-libsci provides BLAS+LAPACK on Perlmutter / Crux / etc.
    # Module sets CRAY_LIBSCI_PREFIX_DIR; the libraries live at
    # $CRAY_LIBSCI_PREFIX_DIR/lib/libsci_<compiler>_<thread>.{a,so}.
    # Only adopt as a fallback when CIME hasn't set BLAS_ROOT/LAPACK_ROOT
    # (e.g. for pm-cpu/pm-gpu/crux which don't export them in
    # config_machines.xml). _resolve_blas_lapack_spec already knows the
    # libsci_gnu_82_mp / libsci_gnu_82 / libsci_intel_mp library names.
    if [[ -z "${BLAS_ROOT:-}" && -n "${CRAY_LIBSCI_PREFIX_DIR:-}" ]]; then
        export BLAS_ROOT="$CRAY_LIBSCI_PREFIX_DIR"
    fi
    if [[ -z "${LAPACK_ROOT:-}" && -n "${CRAY_LIBSCI_PREFIX_DIR:-}" ]]; then
        export LAPACK_ROOT="$CRAY_LIBSCI_PREFIX_DIR"
    fi
    # HDF5_ROOT sibling-derivation: bebop and improv configs do not export
    # HDF5_ROOT but DO export NETCDF_C_PATH like
    #     /lcrc/group/e3sm/soft/<machine>/netcdf-c/<ver>/<compiler>/<mpi>
    # The corresponding hdf5 install lives at the sibling
    #     /lcrc/group/e3sm/soft/<machine>/hdf5/<ver>/<compiler>/<mpi>
    # Sniff for it -- conservative: only adopt if the sibling exists AND has
    # include/hdf5.h (i.e. it's a real HDF5 install, not a coincidental dir).
    if [[ -z "${HDF5_ROOT:-}" && -n "${NETCDF_C_PATH:-}" ]]; then
        local derived
        derived="$(_derive_hdf5_root_from_netcdf "$NETCDF_C_PATH")"
        if [[ -n "$derived" ]]; then
            export HDF5_ROOT="$derived"
            log "Derived HDF5_ROOT from NETCDF_C_PATH sibling: $HDF5_ROOT"
        fi
    fi
}

# Given a NETCDF_C_PATH that follows the .../netcdf-c/<ver>/<rest> convention,
# look for a sibling .../hdf5/<*>/<rest> with include/hdf5.h. Prints the path
# on success, empty on failure. Conservative: tries exact-version-suffix match
# first (rare to align), then any-version match for the same compiler+mpi tail.
_derive_hdf5_root_from_netcdf() {
    local nc="$1"
    [[ "$nc" == */netcdf-c/* ]] || return 0
    # Split into parent (.../soft/<machine>) and tail (compiler/mpi or whatever
    # follows the netcdf version segment).
    local parent="${nc%/netcdf-c/*}"            # .../soft/<machine>
    local nc_tail="${nc#*/netcdf-c/}"           # <ver>/<compiler>/<mpi>
    local nc_after_ver="${nc_tail#*/}"          # <compiler>/<mpi>  (drop <ver>)
    [[ "$nc_after_ver" != "$nc_tail" ]] || return 0   # malformed: no <ver> segment

    local hdf5_parent="$parent/hdf5"
    [[ -d "$hdf5_parent" ]] || return 0

    # Iterate hdf5 versions present and pick the first one whose tail matches
    # the netcdf compiler/mpi suffix.
    local ver d
    for ver in "$hdf5_parent"/*; do
        [[ -d "$ver" ]] || continue
        d="$ver/$nc_after_ver"
        if [[ -f "$d/include/hdf5.h" ]]; then
            printf '%s' "$d"
            return 0
        fi
    done
    return 0
}

# Lazily fetch (and refresh) vijaysm/e3sm-machine-env's query_machine_env
# CLI -- a more robust E3SM env resolver than our bundled scripts/e3sm_env.py:
# it calls CIME's actual EnvMachSpecific resolver (the same class `case.setup`
# uses) instead of hand-walking config_machines.xml, so its output is
# byte-identical to what a real E3SM case would produce. Requires Python
# >= 3.9. On each invocation the cached checkout is fast-forwarded to origin
# so upstream fixes/machine additions land automatically without us vendoring
# a copy. On success, prints the absolute path to the `query_machine_env`
# entry script and returns 0. Returns 1 (nothing on stdout) if the tool isn't
# usable here -- caller falls back to scripts/e3sm_env.py.
resolve_query_machine_env_tool() {
    if [[ "$SKIP_QUERY_MACHINE_ENV" == "yes" ]]; then
        warn "query_machine_env: skipped (--skip-query-machine-env); using bundled e3sm_env.py"
        return 1
    fi
    command -v git >/dev/null 2>&1 || { warn "query_machine_env: git not found; falling back to bundled e3sm_env.py"; return 1; }
    command -v python3 >/dev/null 2>&1 || { warn "query_machine_env: python3 not found; falling back to bundled e3sm_env.py"; return 1; }
    if ! python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' 2>/dev/null; then
        warn "query_machine_env requires Python >= 3.9 ($(python3 --version 2>&1) found); falling back to bundled e3sm_env.py"
        return 1
    fi

    local dir="${QUERY_MACHINE_ENV_DIR:-$TPL_PREFIX/.query-machine-env}"
    local entry="$dir/query_machine_env"

    if [[ -d "$dir/.git" ]]; then
        log "query_machine_env: refreshing cached checkout at $dir (lazy pull so upstream fixes land automatically)"
        if ! ( cd "$dir" \
                 && git fetch --quiet --depth 1 origin "$QUERY_MACHINE_ENV_BRANCH" \
                 && git reset --quiet --hard FETCH_HEAD ); then
            warn "query_machine_env: refresh failed (offline?); using existing cached checkout"
        fi
    else
        log "query_machine_env: cloning $QUERY_MACHINE_ENV_REPO (branch: $QUERY_MACHINE_ENV_BRANCH) -> $dir"
        rm -rf "$dir"
        mkdir -p "$(dirname "$dir")"
        if ! git clone --quiet --depth 1 --branch "$QUERY_MACHINE_ENV_BRANCH" --single-branch \
                "$QUERY_MACHINE_ENV_REPO" "$dir" >&2; then
            warn "query_machine_env: clone failed; falling back to bundled e3sm_env.py"
            rm -rf "$dir"
            return 1
        fi
    fi

    [[ -f "$entry" ]] || { warn "query_machine_env: $entry missing after fetch; falling back to bundled e3sm_env.py"; return 1; }
    printf '%s' "$entry"
}

apply_e3sm_profile() {
    [[ "$PROFILE" == "e3sm" ]] || return 0

    # E3SM checkout is optional: the preferred query_machine_env tier can
    # self-bootstrap config_machines.xml + CIME from GitHub when --e3sm-root
    # isn't given. The bundled scripts/e3sm_env.py fallback has no fetch
    # capability, though -- it still needs a real checkout, enforced below
    # once we know which tier actually resolved.
    if [[ -n "$E3SM_ROOT" && ! -f "$E3SM_ROOT/cime_config/machines/config_machines.xml" ]]; then
        die "--e3sm-root=$E3SM_ROOT is not an E3SM checkout (no cime_config/machines/config_machines.xml found)" 2
    fi

    # Need a machine entry with a non-empty E3SM_NAME mapping
    if [[ -z "${MACHINE_NAME:-}" ]]; then
        die "--profile=e3sm requires a known machine; pass --machine=NAME (see --list-machines) or run on a registered host" 2
    fi
    if [[ -z "${MACHINE_META_E3SM_NAME:-}" ]]; then
        die "machine '$MACHINE_NAME' has no E3SM config_machines.xml mapping (MACHINE_META_E3SM_NAME is empty); use --profile=standalone or extend the entry" 2
    fi

    # Prefer the lazily-fetched query_machine_env tool; fall back to the
    # bundled scripts/e3sm_env.py when it's unavailable or unusable.
    local helper helper_kind
    if helper="$(resolve_query_machine_env_tool)" && [[ -n "$helper" ]]; then
        helper_kind="query_machine_env"
    else
        if [[ -z "$E3SM_ROOT" ]]; then
            die "--profile=e3sm with no --e3sm-root=PATH/\$E3SM_ROOT requires the query_machine_env tier (it self-bootstraps E3SM's config); that tier is unavailable here (see warnings above -- needs git, python3 >= 3.9, and network, and must not be disabled via --skip-query-machine-env). Either pass --e3sm-root=PATH pointing at an E3SM checkout, or make the query_machine_env tier usable." 2
        fi
        helper="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts/e3sm_env.py"
        [[ -f "$helper" ]] || die "e3sm_env.py not found at $helper" 2
        helper_kind="e3sm_env.py"
    fi

    log "Loading E3SM env: $MACHINE_META_E3SM_NAME / $COMPILER_FAMILY (via $helper_kind: $helper)"

    # Generate to a temp file. Always run the helper (validates it works for
    # this machine + compiler), but only source the result for non-dry-run
    # invocations. Dry-run shouldn't pollute the calling shell's env, and
    # sourcing module loads on a host without the target's Lmod would fail.
    local -a helper_args=(--machine="$MACHINE_META_E3SM_NAME" --compiler="$COMPILER_FAMILY")
    [[ -n "$E3SM_ROOT" ]] && helper_args+=(--e3sm-root="$E3SM_ROOT")
    [[ "$helper_kind" == "query_machine_env" ]] && helper_args+=(--format=sh)

    local tmp_env
    tmp_env="$(mktemp -t e3sm_env.XXXXXX.sh)"
    if ! python3 "$helper" "${helper_args[@]}" \
            > "$tmp_env" 2> >(while IFS= read -r line; do warn "$helper_kind: $line"; done); then
        warn "$helper_kind exited non-zero; see $tmp_env for partial output"
        die "failed to derive E3SM environment for $MACHINE_META_E3SM_NAME / $COMPILER_FAMILY" 2
    fi

    log "Sourcing E3SM env snippet: $tmp_env"
    # The script runs in its own subshell, so sourcing here doesn't pollute the
    # user's parent shell. Sourcing under --dry-run is safe and necessary --
    # otherwise HDF5_ROOT / NETCDF_C_PATH / PNETCDF_PATH stay unset and the
    # downstream require_var validation fails before we can preview anything.
    #
    # Source under `set +e` so individual `module load` failures don't abort
    # the entire source: the subsequent `export VAR=...` lines still run, and
    # the user often gets a usable env even if some modules are missing.
    # Capture stderr so we can surface the actual error pattern back to the
    # user as a diagnostic (instead of just an opaque mid-script abort).
    # The downstream `require_var HDF5_ROOT/NETCDF_C_PATH/PNETCDF_PATH` checks
    # are the actual safety net for "did we get what we need?"
    local tmp_stderr
    tmp_stderr="$(mktemp -t e3sm_source_err.XXXXXX)"
    set +e
    # shellcheck disable=SC1090
    { source "$tmp_env"; } 2> "$tmp_stderr"
    set -e

    # Scan stderr for known error patterns. Surface them prominently but
    # don't abort -- the user's env may still be usable depending on what
    # CIME exports vs what the failed modules would have provided.
    if [[ -s "$tmp_stderr" ]]; then
        local err_count
        err_count=$(grep -cE "module: command not found|Lmod has detected|Unable to locate|ERROR:" "$tmp_stderr" 2>/dev/null || true)
        # Trim whitespace
        err_count="${err_count//[[:space:]]/}"
        if [[ -n "$err_count" && "$err_count" != "0" ]]; then
            warn "Sourcing E3SM env: $err_count error(s) detected; relevant lines:"
            grep -E "module: command not found|Lmod has detected|Unable to locate|ERROR:" "$tmp_stderr" \
                | head -10 | sed 's/^/    /' >&2
            warn "  Snippet:    $tmp_env"
            warn "  Full stderr: $tmp_stderr"
            warn ""
            warn "  Common causes:"
            warn "    * 'module: command not found' -- you're on a host without Lmod"
            warn "      loaded; e3sm profile is meant for the target machine."
            warn "      Use --profile=standalone for previewing on a dev box."
            warn "    * 'Unable to locate a modulefile' -- E3SM master may have"
            warn "      bumped a module version since your checkout. Try:"
            if [[ -n "$E3SM_ROOT" ]]; then
                warn "        cd $E3SM_ROOT && git log -5 -- cime_config/machines/config_machines.xml"
            else
                warn "        (no --e3sm-root given; re-run with --e3sm-root=PATH to inspect history)"
            fi
            warn "    * 'Lmod has detected the following error' -- inspect $tmp_env"
            warn "      and try the failing module load by hand."
            warn ""
            warn "  Continuing with whatever env vars did get exported."
            warn "  Downstream HDF5_ROOT/NETCDF_C_PATH/PNETCDF_PATH validation"
            warn "  will hard-error if required vars are missing."
            warn ""
        fi
    fi

    adapt_e3sm_env_to_install_moab_vars

    log "E3SM env applied. Resolved roots:"
    log "  HDF5_ROOT     = ${HDF5_ROOT:-(unset; pass --hdf5-root=PATH)}"
    log "  NETCDF_C_PATH = ${NETCDF_C_PATH:-(unset; pass --netcdf-root=PATH)}"
    log "  PNETCDF_PATH  = ${PNETCDF_PATH:-(unset; pass --pnetcdf-root=PATH)}"
    [[ -n "${BLAS_ROOT:-}"   ]] && log "  BLAS_ROOT     = $BLAS_ROOT"
    [[ -n "${LAPACK_ROOT:-}" ]] && log "  LAPACK_ROOT   = $LAPACK_ROOT"

    # Auto-populate --extra* with BLAS/LAPACK if user didn't set them and
    # the e3sm env exposed them. Lets the e3sm profile DTRT out of the box.
    if [[ -n "${BLAS_ROOT:-}" && -n "${LAPACK_ROOT:-}" ]]; then
        local blas_spec lapack_spec
        # `|| true` insulates against bash's set -e tripping on
        # var="$(cmd)" when cmd returns non-zero. _resolve_blas_lapack_spec
        # is supposed to always return 0, but belt+braces here means a
        # future bug in the resolver can't silently kill the whole script.
        blas_spec="$(_resolve_blas_lapack_spec "$BLAS_ROOT" blas '-lgfortran')" || true
        lapack_spec="$(_resolve_blas_lapack_spec "$LAPACK_ROOT" lapack '-lm')" || true
        if [[ -z "$blas_spec" || -z "$lapack_spec" ]]; then
            warn "BLAS_ROOT=$BLAS_ROOT / LAPACK_ROOT=$LAPACK_ROOT did not resolve to a known library layout"
            warn "(probed: \$ROOT/, \$ROOT/lib/, \$ROOT/lib64/, \$ROOT/lib/intel64/ for libblas.a/liblapack.a/libmkl_*.a)"
            warn "Pass --extra and --extra-tempestremap manually, or extend _resolve_blas_lapack_spec"
        else
            local autodetect_extras="--with-blas=\"$blas_spec\" --with-lapack=\"$lapack_spec\""
            if [[ -z "$EXTRA_TEMPESTREMAP_ARGS" ]]; then
                EXTRA_TEMPESTREMAP_ARGS="$autodetect_extras"
                log "Auto-set --extra-tempestremap from BLAS_ROOT/LAPACK_ROOT"
            fi
            if [[ -z "$EXTRA_MOAB_ARGS" ]]; then
                EXTRA_MOAB_ARGS="$autodetect_extras"
                log "Auto-set --extra (MOAB) from BLAS_ROOT/LAPACK_ROOT"
            fi
        fi
    fi

    confirm_e3sm_env
}

# Resolve a BLAS/LAPACK library spec from a root path. Probes common layouts:
#   $ROOT/                   (Bebop pattern: libs directly in root, e.g.
#                             /lcrc/group/e3sm/soft/bebop/netlib-lapack/.../libblas.a)
#   $ROOT/lib/               (standard Unix prefix)
#   $ROOT/lib64/             (RHEL-style 64-bit)
#   $ROOT/lib/intel64/       (Intel MKL: $MKLROOT/lib/intel64/libmkl_intel_lp64.a)
#   $ROOT/lib/intel64_lin/   (older MKL variant)
#
# Args:
#   $1 = root path (e.g. $BLAS_ROOT, $LAPACK_ROOT, $MKLROOT)
#   $2 = library base name family: "blas" -> tries libblas.a then libmkl_intel_lp64.a;
#                                   "lapack" -> tries liblapack.a then libmkl_lapack95_lp64.a
#   $3 = trailing runtime libs to append (e.g. "-lgfortran" for blas, "-lm" for lapack)
#
# Prints (stdout): a single LIBS-style argument string suitable for AX_BLAS /
# AX_LAPACK's --with-blas=/--with-lapack=. Empty stdout if nothing found.
_resolve_blas_lapack_spec() {
    local root="$1" family="$2" runtime="$3"
    local sub d candidate libname

    # Build the (libname-list, libname-family) probe order. The list is
    # priority-ordered: vendor-specific names first (mkl, essl), then Cray
    # libsci (probed across compiler variants, threaded preferred), then the
    # generic netlib names. For MKL and Cray libsci we emit a multi-archive
    # link line because daxpy_/dgemm_ aren't in a single archive.
    #
    # Cray libsci compiler variants: libsci_<compiler>[_mp][_mpi].a where
    # <compiler> covers gnu_<ver>, intel, cray, aocc, nvidia. The _mp suffix
    # is OpenMP-threaded; we prefer it when present (Cray's recommended
    # default). The plain (non-_mp) form is the fallback.
    local primary_names
    case "$family" in
        blas)
            primary_names=(
                "blas" "openblas"
                "mkl_intel_lp64"
                "sci_intel_mp" "sci_intel"
                "sci_gnu_82_mp" "sci_gnu_82"
                "sci_gnu_92_mp" "sci_gnu_92"
                "sci_gnu_72_mp" "sci_gnu_72"
                "sci_gnu_61_mp" "sci_gnu_61"
                "sci_cray_mp" "sci_cray"
                "sci_aocc_mp" "sci_aocc"
                "sci_nvidia_mp" "sci_nvidia"
                "essl"
            )
            ;;
        lapack)
            primary_names=(
                "lapack" "openblas"
                "mkl_lapack95_lp64"
                "sci_intel_mp" "sci_intel"
                "sci_gnu_82_mp" "sci_gnu_82"
                "sci_gnu_92_mp" "sci_gnu_92"
                "sci_gnu_72_mp" "sci_gnu_72"
                "sci_gnu_61_mp" "sci_gnu_61"
                "sci_cray_mp" "sci_cray"
                "sci_aocc_mp" "sci_aocc"
                "sci_nvidia_mp" "sci_nvidia"
            )
            ;;
        *) printf ''; return 0 ;;
    esac

    # Static archive preferred (better for portability + avoids LD_LIBRARY_PATH gotchas)
    for sub in "" "/lib" "/lib64" "/lib/intel64" "/lib/intel64_lin"; do
        d="${root}${sub}"
        [[ -d "$d" ]] || continue
        for libname in "${primary_names[@]}"; do
            candidate="$d/lib${libname}.a"
            if [[ -f "$candidate" ]]; then
                # MKL family needs a multi-lib spec
                if [[ "$libname" == "mkl_intel_lp64" || "$libname" == "mkl_lapack95_lp64" ]]; then
                    printf '%s/libmkl_intel_lp64.a %s/libmkl_sequential.a %s/libmkl_core.a -lpthread -lm -ldl' "$d" "$d" "$d"
                else
                    printf '%s %s' "$candidate" "$runtime"
                fi
                return 0
            fi
        done
    done

    # Fall back to shared (.so / .dylib) with -L/-l form
    for sub in "" "/lib" "/lib64" "/lib/intel64" "/lib/intel64_lin"; do
        d="${root}${sub}"
        [[ -d "$d" ]] || continue
        for libname in "${primary_names[@]}"; do
            if [[ -f "$d/lib${libname}.so" || -f "$d/lib${libname}.dylib" ]]; then
                printf -- '-L%s -l%s %s' "$d" "$libname" "$runtime"
                return 0
            fi
        done
    done

    # No match. Empty stdout signals "couldn't resolve" -- caller handles it.
    # Crucially, return 0 (not 1): bash with `set -e` aborts the parent script
    # on `var="$(func_returning_nonzero)"`, which silently kills the entire
    # invocation before the caller's "no spec resolved" warning can fire.
    printf ''
    return 0
}

# Show the resolved E3SM env and ask the user to confirm it's correct before
# proceeding. Bypass with --yes / -y / ASSUME_YES=yes. Refuse to proceed
# silently when stdin isn't a tty.
confirm_e3sm_env() {
    if [[ "$ASSUME_YES" == "yes" ]]; then
        log "Skipping confirmation prompt (--yes / ASSUME_YES=yes)"
        return 0
    fi
    if [[ ! -t 0 ]]; then
        die "stdin is not a tty -- pass --yes (or set ASSUME_YES=yes) to skip the e3sm env confirmation prompt in non-interactive mode" 1
    fi

    # Print to stderr (matches the rest of the banner) so prompt isn't lost in pipes.
    printf '\n' >&2
    printf '%s[install-moab]%s Does this E3SM environment look correct? [y/N] ' \
        "$COLOR_BLUE" "$COLOR_RESET" >&2

    local reply=""
    IFS= read -r reply || true
    case "$reply" in
        y|Y|yes|YES) log "Confirmed -- continuing" ;;
        *)
            log "Aborted at user request. To re-run with a different machine/compiler:"
            log "  install-moab.sh --machine=NAME --compiler=NAME --profile=e3sm --e3sm-root=$E3SM_ROOT [...]"
            log "Or pass --profile=standalone to skip env loading entirely."
            exit 0
            ;;
    esac
}
apply_e3sm_profile

# Normalize common NetCDF-C root env var aliases to NETCDF_C_PATH (this
# script's canonical name). Many module systems / sites export NETCDF_PATH,
# NETCDF_DIR, NETCDF_ROOT, or NETCDFROOT instead -- not just the e3sm
# profile's config_machines.xml quirk (that's handled separately, above, via
# adapt_e3sm_env_to_install_moab_vars). An explicit --netcdf-root flag or an
# already-set NETCDF_C_PATH always wins; this only fills in when both are empty.
if [[ -z "${NETCDF_C_PATH:-}" ]]; then
    for _nc_alias in NETCDF_PATH NETCDF_DIR NETCDF_ROOT NETCDFROOT; do
        if [[ -n "${!_nc_alias:-}" ]]; then
            NETCDF_C_PATH="${!_nc_alias}"
            log "NETCDF_C_PATH not set; using \$$_nc_alias=$NETCDF_C_PATH"
            break
        fi
    done
    unset _nc_alias
fi

# Recompute TPL_PREFIX default if --prefix changed and TPL_PREFIX wasn't set
if [[ "$TPL_PREFIX" == "$HOME/install/MOAB/tpls" && "$PREFIX_PATH" != "$HOME/install/MOAB" ]]; then
    TPL_PREFIX="$PREFIX_PATH/tpls"
fi

# Resolve BUILD_DIR / MOAB_SRC_DIR defaults now that arg parsing is complete.
# Two scenarios:
#   1. User passed --src-dir (private dev checkout): BUILD_DIR defaults to
#      $MOAB_SRC_DIR/build-e3sm so artifacts live next to the source.
#   2. Otherwise (script-managed source): BUILD_DIR defaults to $PWD/moab-build
#      and MOAB_SRC_DIR defaults to $BUILD_DIR/moab-src.
if [[ "${_USER_SET_BUILD_DIR:-no}" != "yes" ]]; then
    if [[ "${_USER_SET_MOAB_SRC:-no}" == "yes" ]]; then
        BUILD_DIR="$MOAB_SRC_DIR/build-e3sm"
    else
        BUILD_DIR="$PWD/moab-build"
    fi
fi
if [[ "${_USER_SET_MOAB_SRC:-no}" != "yes" ]]; then
    MOAB_SRC_DIR="$BUILD_DIR/moab-src"
fi

case "$BUILD_SYSTEM" in
    autotools|cmake) ;;
    *) die "--build-system must be autotools or cmake (got: $BUILD_SYSTEM)" 1 ;;
esac

#-----------------------------------------------------------------------------
# Validation
#-----------------------------------------------------------------------------
# Up-front tooling checks. The MOAB source tree itself is validated later,
# after prepare_moab_source has had a chance to clone it.
if [[ "$BUILD_SYSTEM" == "cmake" ]]; then
    command -v cmake >/dev/null 2>&1 || die "cmake not found on PATH (required by --build-system=cmake)" 2
fi

require_var() {
    local name="$1"
    local val="${!name:-}"
    [[ -n "$val" ]] || die "required env var $name is not set (load the E3SM env first or pass via flag)" 2
    [[ -d "$val" ]] || warn "$name=$val does not point to an existing directory"
}
PNETCDF_PATH="${PNETCDF_PATH:-}"
if [[ "$SERIAL_BUILD" == "yes" ]]; then
    if [[ -n "$PNETCDF_PATH" ]]; then
        warn "--serial-build given; ignoring PNETCDF_PATH=$PNETCDF_PATH (PNetCDF requires MPI)"
        PNETCDF_PATH=""
    fi
    if [[ -n "${MPI_ROOT:-}" ]]; then
        warn "--serial-build given; ignoring MPI_ROOT=$MPI_ROOT (building without MPI)"
        unset MPI_ROOT
    fi
    # eigen3 + tempestremap only; zoltan is MPI-based and skipped entirely.
    TPL_LIST=( eigen3 tempestremap )
else
    require_var PNETCDF_PATH
    TPL_LIST=( eigen3 zoltan tempestremap )
fi

# HDF5 / NetCDF-4 are OPTIONAL. In the default (parallel) mode, MOAB only
# strictly needs MPI + PNetCDF; TempestRemap builds library-only (no I/O
# tools) when NetCDF-4 isn't available, and is still linkable from MOAB.
#
#   * --hdf5-root, if given, must be a parallel HDF5 build (or, under
#     --serial-build, a SERIAL HDF5 build -- see validate_hdf5_dependency).
#   * --netcdf-root, if given, requires --hdf5-root too (otherwise the
#     "same HDF5" cross-check below has nothing to compare against), must be
#     NetCDF-4 enabled, and must support parallel I/O (parallel HDF5 and/or
#     PnetCDF).
#
# Returns via stdout empty, or prints nothing; status: 0 = confirmed parallel,
# 1 = confirmed serial, 2 = couldn't determine (no settings file found).
_hdf5_parallel_status() {
    local root="$1" f
    for f in "$root/lib/libhdf5.settings" "$root/share/libhdf5.settings" "$root/share/hdf5.settings"; do
        [[ -f "$f" ]] || continue
        if grep -qE '^[[:space:]]*Parallel HDF5:[[:space:]]*yes' "$f"; then
            return 0
        else
            return 1
        fi
    done
    return 2
}

validate_hdf5_dependency() {
    local root="$1" status=0
    [[ -d "$root" ]] || warn "HDF5_ROOT=$root does not point to an existing directory"
    _hdf5_parallel_status "$root" || status=$?
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        case $status in
            0) die "HDF5_ROOT=$root is a parallel HDF5 build (Parallel HDF5: yes in libhdf5.settings), but --serial-build was given; a parallel HDF5 install generally needs an MPI compiler to link -- point --hdf5-root at a serial HDF5 install instead" 2 ;;
            1) log "HDF5_ROOT=$root: confirmed serial (libhdf5.settings)" ;;
            2) warn "HDF5_ROOT=$root: could not find libhdf5.settings to confirm serial support; proceeding on trust" ;;
        esac
    else
        case $status in
            0) log "HDF5_ROOT=$root: confirmed parallel (libhdf5.settings)" ;;
            1) die "HDF5_ROOT=$root is a serial HDF5 build (Parallel HDF5: no in libhdf5.settings); a parallel HDF5 install is required when --hdf5-root is specified (pass --serial-build for a serial build instead)" 2 ;;
            2) warn "HDF5_ROOT=$root: could not find libhdf5.settings to confirm parallel support; proceeding on trust" ;;
        esac
    fi
}

# Checks NetCDF-4 + parallel I/O support and cross-checks against HDF5_ROOT.
# nc-config may not be present (not every install ships bin/nc-config, and
# PATH may not have it either) -- in that case we fall back to a filesystem
# heuristic (netcdf_par.h is only installed by netCDF-C when built with
# parallel I/O support) and warn instead of hard-failing, since we can't be
# certain either way.
validate_netcdf4_dependency() {
    local root="$1" hdf5_root="$2"
    [[ -d "$root" ]] || warn "NETCDF_C_PATH=$root does not point to an existing directory"

    local nc_config=""
    if [[ -x "$root/bin/nc-config" ]]; then
        nc_config="$root/bin/nc-config"
    elif command -v nc-config >/dev/null 2>&1; then
        # Only trust a PATH-found nc-config if it reports the same install
        # prefix as NETCDF_C_PATH -- otherwise it's probably a different
        # NetCDF-C install and would validate the wrong thing.
        local path_nc_config path_nc_prefix real_prefix="" real_root=""
        path_nc_config="$(command -v nc-config)"
        path_nc_prefix="$("$path_nc_config" --prefix 2>/dev/null || true)"
        [[ -n "$path_nc_prefix" ]] && real_prefix="$(cd "$path_nc_prefix" 2>/dev/null && pwd -P || true)"
        real_root="$(cd "$root" 2>/dev/null && pwd -P || true)"
        if [[ -n "$real_prefix" && -n "$real_root" && "$real_prefix" == "$real_root" ]]; then
            nc_config="$path_nc_config"
        fi
    fi

    if [[ -z "$nc_config" ]]; then
        warn "nc-config not found at $root/bin/nc-config or on PATH for NETCDF_C_PATH=$root"
        warn "  cannot automatically verify NetCDF-4 / parallel-I/O support or that it matches HDF5_ROOT=$hdf5_root"
        if [[ -f "$root/include/netcdf_par.h" ]]; then
            log "  found $root/include/netcdf_par.h -- heuristic suggests parallel I/O support is present"
        else
            warn "  $root/include/netcdf_par.h not found either -- cannot confirm parallel I/O support"
            warn "  proceeding on trust; verify NETCDF_C_PATH manually if parallel I/O misbehaves"
        fi
        return 0
    fi

    local all; all="$("$nc_config" --all 2>/dev/null)"
    grep -qE -- '--has-nc4[[:space:]]*->[[:space:]]*yes' <<<"$all" \
        || die "NETCDF_C_PATH=$root was not built with NetCDF-4/HDF5 support (nc-config --has-nc4 != yes)" 2
    local has_parallel=no
    grep -qE -- '--has-parallel[[:space:]]*->[[:space:]]*yes' <<<"$all" && has_parallel=yes
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        [[ "$has_parallel" == "no" ]] \
            || die "NETCDF_C_PATH=$root supports parallel I/O (nc-config --has-parallel == yes), but --serial-build was given; a parallel NetCDF-C install generally needs an MPI compiler to link -- point --netcdf-root at a serial NetCDF-C install instead" 2
        ok "NETCDF_C_PATH=$root: confirmed NetCDF-4 support (serial build, as expected under --serial-build)"
    else
        [[ "$has_parallel" == "yes" ]] \
            || die "NETCDF_C_PATH=$root does not support parallel I/O (nc-config --has-parallel != yes); rebuild netcdf-c against parallel HDF5 and/or PnetCDF (or pass --serial-build for a serial build)" 2
        ok "NETCDF_C_PATH=$root: confirmed NetCDF-4 + parallel I/O support (nc-config)"
    fi

    local libs hdf5_real
    libs="$("$nc_config" --libs 2>/dev/null)"
    hdf5_real="$(cd "$hdf5_root" 2>/dev/null && pwd -P || printf '%s' "$hdf5_root")"
    if grep -qF -- "-L$hdf5_real/lib" <<<"$libs" || grep -qF -- "-L$hdf5_root/lib" <<<"$libs"; then
        log "NETCDF_C_PATH=$root: confirmed linked against HDF5 at $hdf5_root"
    else
        warn "could not confirm NETCDF_C_PATH=$root is linked against HDF5_ROOT=$hdf5_root (nc-config --libs: $libs)"
        warn "  this can be a false positive for rpath-only/static builds; verify manually if parallel I/O misbehaves"
    fi
}

if [[ -n "${NETCDF_C_PATH:-}" && -z "${HDF5_ROOT:-}" ]]; then
    die "--netcdf-root=$NETCDF_C_PATH was given without --hdf5-root; NetCDF-4 requires a matching HDF5 install -- pass --hdf5-root=PATH too" 2
fi
[[ -n "${HDF5_ROOT:-}" ]] && validate_hdf5_dependency "$HDF5_ROOT"
[[ -n "${NETCDF_C_PATH:-}" ]] && validate_netcdf4_dependency "$NETCDF_C_PATH" "$HDF5_ROOT"

# MPI_ROOT is OPTIONAL. On Cray PrgEnv (and similar) the wrappers are cc/CC/ftn
# with no meaningful root. If MPI_ROOT is set, we use it to resolve the wrapper
# binaries. If not, we rely on the user's PATH and explicit --cc/--cxx/--fc/--f77.
#
# Empty value (e.g. user invoked `--mpi-root=$MPI_ROOT` where $MPI_ROOT was
# unset in their shell) is treated as "not set" rather than "MPI is at /".
if [[ -n "${MPI_ROOT+x}" ]] && [[ -z "$MPI_ROOT" ]]; then
    warn "MPI_ROOT is set but empty (did you forget to load the MPI module before invoking the script?). Treating as unset."
    unset MPI_ROOT
fi
if [[ -n "${MPI_ROOT:-}" ]]; then
    [[ -d "$MPI_ROOT" ]] || warn "MPI_ROOT=$MPI_ROOT does not point to an existing directory"
fi

# Resolve a single compiler. Priority (first match wins):
#   1. --cc/--cxx/--fc/--f77 flag     (binding)
#   2. $MPI_ROOT/bin/<wrapper>          (binding when MPI_ROOT is set)
#   3. $MPI_ROOT/bin/<alternate>
#   4. PATH lookup of <wrapper>         (preferred over env-set non-MPI value)
#   5. PATH lookup of <alternate>
#   6. env-set CC/CXX/FC/F77            (last-resort hint; may fail validation)
#   7. die
#
# Why env CC is demoted: on Spack-managed systems, `module load gcc-12` sets
# CC=/path/to/gcc, which is NOT an MPI wrapper. Users still expect the script
# to pick up mpicc when MPI is available. Treating env CC as a hard override
# silently bypassed MPI auto-detection. See incident: GCE login node 2026-05.
resolve_compiler() {
    local var="$1" flag_set="$2" env_set="$3" default="$4"; shift 4
    local alternates=( "$@" )
    local val found a

    # 1. Explicit --flag wins absolutely
    if [[ "$flag_set" == "yes" ]]; then
        val="${!var}"
        if [[ "$val" == /* ]]; then
            [[ -x "$val" ]] || die "user-specified $var=$val not executable" 2
        elif command -v "$val" >/dev/null 2>&1; then
            printf -v "$var" '%s' "$(command -v "$val")"
        else
            die "user-specified $var=$val not found on PATH" 2
        fi
        return 0
    fi

    # 2-3. MPI_ROOT-based lookup
    if [[ -n "${MPI_ROOT:-}" ]]; then
        if [[ -x "$MPI_ROOT/bin/$default" ]]; then
            printf -v "$var" '%s' "$MPI_ROOT/bin/$default"
            return 0
        fi
        for a in "${alternates[@]}"; do
            if [[ -x "$MPI_ROOT/bin/$a" ]]; then
                printf -v "$var" '%s' "$MPI_ROOT/bin/$a"
                return 0
            fi
        done
    fi

    # 4-5. PATH lookup of MPI wrapper names (overrides env-set non-MPI value)
    if command -v "$default" >/dev/null 2>&1; then
        found="$(command -v "$default")"
        if [[ "$env_set" == "yes" ]] && [[ "${!var}" != "$found" ]]; then
            log "$var: using $found from PATH (overriding env $var=${!var}; MPI wrapper takes precedence)"
        fi
        printf -v "$var" '%s' "$found"
        return 0
    fi
    for a in "${alternates[@]}"; do
        if command -v "$a" >/dev/null 2>&1; then
            found="$(command -v "$a")"
            if [[ "$env_set" == "yes" ]] && [[ "${!var}" != "$found" ]]; then
                log "$var: using $found from PATH (overriding env $var=${!var})"
            fi
            printf -v "$var" '%s' "$found"
            return 0
        fi
    done

    # 6. Last resort: env-set value (warn -- it almost certainly isn't MPI)
    if [[ "$env_set" == "yes" ]]; then
        val="${!var}"
        warn "$var: no MPI wrapper found via MPI_ROOT or PATH; falling back to env $var=$val (likely will fail MPI validation)"
        if [[ "$val" == /* ]]; then
            [[ -x "$val" ]] || die "env $var=$val not executable" 2
        elif command -v "$val" >/dev/null 2>&1; then
            printf -v "$var" '%s' "$(command -v "$val")"
        else
            die "env $var=$val not found on PATH" 2
        fi
        return 0
    fi

    die "could not resolve $var (tried: $default ${alternates[*]:-}; MPI_ROOT=${MPI_ROOT:-unset}; load MPI module or pass --cc/--cxx/--fc/--f77)" 2
}

# Detect Cray PrgEnv. Any of these signals is sufficient:
#   * PE_ENV         -- set by `module load PrgEnv-*` (GNU/CRAY/INTEL/AOCC/...)
#   * CRAYPE_VERSION -- set whenever craype is loaded
#   * /opt/cray      -- present on every Cray-based system
detect_cray_env() {
    [[ -n "${PE_ENV:-}" ]] || [[ -n "${CRAYPE_VERSION:-}" ]] || [[ -d /opt/cray ]]
}

# Pick the search order. On Cray (without a user-supplied --mpi-root) the
# canonical MPI wrappers are cc/CC/ftn, not mpicc/mpicxx/mpif90 -- prefer them.
if detect_cray_env && [[ -z "${MPI_ROOT:-}" ]]; then
    log "Cray PrgEnv detected (PE_ENV=${PE_ENV:-unset} CRAYPE_VERSION=${CRAYPE_VERSION:-unset}); preferring cc/CC/ftn wrappers"
    resolve_compiler CC_BIN  "${_FLAG_HAS_CC:-no}"  "${_ENV_HAS_CC:-no}"  cc   mpicc
    resolve_compiler CXX_BIN "${_FLAG_HAS_CXX:-no}" "${_ENV_HAS_CXX:-no}" CC   mpicxx mpic++ mpiCC
    resolve_compiler FC_BIN  "${_FLAG_HAS_FC:-no}"  "${_ENV_HAS_FC:-no}"  ftn  mpif90 mpifort mpiifort
    if ! resolve_compiler F77_BIN "${_FLAG_HAS_F77:-no}" "${_ENV_HAS_F77:-no}" ftn mpif77 mpifort mpiifort 2>/dev/null; then
        warn "F77 wrapper not found; reusing FC=$FC_BIN as F77"
        F77_BIN="$FC_BIN"
    fi
else
    resolve_compiler CC_BIN  "${_FLAG_HAS_CC:-no}"  "${_ENV_HAS_CC:-no}"  mpicc   cc
    resolve_compiler CXX_BIN "${_FLAG_HAS_CXX:-no}" "${_ENV_HAS_CXX:-no}" mpicxx  mpic++ mpiCC CC
    resolve_compiler FC_BIN  "${_FLAG_HAS_FC:-no}"  "${_ENV_HAS_FC:-no}"  mpif90  mpifort mpiifort ftn
    if ! resolve_compiler F77_BIN "${_FLAG_HAS_F77:-no}" "${_ENV_HAS_F77:-no}" mpif77 mpifort mpiifort ftn 2>/dev/null; then
        warn "F77 wrapper not found; reusing FC=$FC_BIN as F77"
        F77_BIN="$FC_BIN"
    fi
fi

DOWNLOADER=""
if   command -v curl >/dev/null 2>&1; then DOWNLOADER=curl
elif command -v wget >/dev/null 2>&1; then DOWNLOADER=wget
fi

#-----------------------------------------------------------------------------
# MPI wrapper validation (compile + link a tiny MPI program)
#
# This catches misnamed wrappers, broken modules, missing mpi.h or mpif.h,
# and PrgEnv mismatches BEFORE we spend hours building TPLs that would fail
# the same way deep inside their own configure.
#-----------------------------------------------------------------------------
validate_mpi_wrapper() {
    local lang="$1" compiler="$2"
    local tmpdir; tmpdir="$(mktemp -d)"
    local rc=0 src bin

    case "$lang" in
        c)
            src="$tmpdir/test.c"; bin="$tmpdir/test_c"
            cat > "$src" <<'__SRC__'
#include <mpi.h>
#include <stdio.h>
int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int r; MPI_Comm_rank(MPI_COMM_WORLD, &r);
    MPI_Finalize();
    return 0;
}
__SRC__
            ;;
        cxx)
            src="$tmpdir/test.cpp"; bin="$tmpdir/test_cxx"
            cat > "$src" <<'__SRC__'
#include <mpi.h>
#include <iostream>
int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int r; MPI_Comm_rank(MPI_COMM_WORLD, &r);
    MPI_Finalize();
    return 0;
}
__SRC__
            ;;
        fortran)
            # Fixed-form to satisfy both F77 and modern Fortran compilers.
            src="$tmpdir/test.f"; bin="$tmpdir/test_f"
            cat > "$src" <<'__SRC__'
      program t
      implicit none
      include 'mpif.h'
      integer ierr, rank
      call MPI_Init(ierr)
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
      call MPI_Finalize(ierr)
      end
__SRC__
            ;;
        *) rm -rf "$tmpdir"; return 1 ;;
    esac

    "$compiler" -o "$bin" "$src" >"$tmpdir/log" 2>&1 || rc=$?
    if (( rc != 0 )) || [[ ! -x "$bin" ]]; then
        warn "MPI $lang validation FAILED: $compiler"
        warn "  command: $compiler -o $bin $src"
        warn "  output:"
        sed 's/^/    /' "$tmpdir/log" >&2 || true
        rm -rf "$tmpdir"
        return 1
    fi
    rm -rf "$tmpdir"
    return 0
}

validate_all_mpi_wrappers() {
    section "MPI wrapper validation"
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        log "skipping MPI validation (--serial-build: compilers are not expected to be MPI wrappers)"
        return 0
    fi
    if [[ "$SKIP_MPI_VALIDATION" == "yes" ]]; then
        warn "skipping MPI validation (SKIP_MPI_VALIDATION=yes)"
        return 0
    fi
    local fail=0
    log "  C   : $CC_BIN"
    validate_mpi_wrapper c       "$CC_BIN"  && log "  C   wrapper OK" || fail=1
    log "  C++ : $CXX_BIN"
    validate_mpi_wrapper cxx     "$CXX_BIN" && log "  C++ wrapper OK" || fail=1
    log "  FC  : $FC_BIN"
    if validate_mpi_wrapper fortran "$FC_BIN"; then
        log "  FC  wrapper OK"
    else
        warn "  FC  wrapper failed -- MOAB/TempestRemap will likely fail to link MPI Fortran"
        fail=1
    fi
    if [[ "$F77_BIN" != "$FC_BIN" ]]; then
        log "  F77 : $F77_BIN"
        if validate_mpi_wrapper fortran "$F77_BIN"; then
            log "  F77 wrapper OK"
        else
            warn "  F77 wrapper failed -- you can pass --f77=$FC_BIN as a workaround"
            fail=1
        fi
    fi
    (( fail == 0 )) || die "MPI wrapper validation failed (use --skip-mpi-validation to bypass at your own risk)" 2
}

#-----------------------------------------------------------------------------
# MOAB source management
#
# Default behavior (script-managed source):
#   * If $MOAB_SRC_DIR/.git is absent -> shallow clone $MOAB_REPO_URL@$MOAB_BRANCH
#   * If present -> git fetch + git reset --hard origin/$MOAB_BRANCH (forced FF)
#   * For autotools, run autoreconf -fi if $MOAB_SRC_DIR/configure is missing
#
# User-managed source (--src-dir explicitly set):
#   * No git operations. The directory must already exist with a usable tree.
#
# Opt-out for script-managed (--no-source-update):
#   * Skip git fetch/reset; require directory to already exist.
#-----------------------------------------------------------------------------
prepare_moab_source() {
    section "MOAB source ($MOAB_SRC_DIR)"

    if [[ "${_USER_SET_MOAB_SRC:-no}" == "yes" ]]; then
        log "User-managed source dir (--src-dir) -- no git operations"
        [[ -d "$MOAB_SRC_DIR" ]] || die "user-specified --src-dir not found: $MOAB_SRC_DIR" 1
    elif [[ "$NO_SOURCE_UPDATE" == "yes" ]]; then
        log "--no-source-update: leaving $MOAB_SRC_DIR untouched"
        [[ -d "$MOAB_SRC_DIR" ]] || die "MOAB source dir does not exist and --no-source-update was set: $MOAB_SRC_DIR" 1
    else
        command -v git >/dev/null 2>&1 || die "git is required for source management (or pass --src-dir to use an existing checkout)" 2
        if [[ -d "$MOAB_SRC_DIR/.git" ]]; then
            log "Updating MOAB clone to latest origin/$MOAB_BRANCH (shallow fetch --depth 1)"
            # Shallow fetch + detach onto FETCH_HEAD rather than fetching
            # tags / resetting a local branch ref: this is a build-only
            # source tree (not a dev checkout), so there's no local branch
            # state worth preserving, and --tags doesn't play well with
            # --depth on every git version.
            ( cd "$MOAB_SRC_DIR" \
                && git fetch --quiet --depth 1 --no-tags origin "$MOAB_BRANCH" \
                && git checkout --quiet --detach FETCH_HEAD ) \
                || die "git update failed in $MOAB_SRC_DIR" 3
        elif [[ -d "$MOAB_SRC_DIR" ]] && [[ -n "$(ls -A "$MOAB_SRC_DIR" 2>/dev/null)" ]]; then
            die "$MOAB_SRC_DIR exists but is not a git clone; refusing to nuke it (use --src-dir to point at an existing tree, or remove this directory)" 1
        else
            log "Cloning MOAB from $MOAB_REPO_URL ($MOAB_BRANCH) into $MOAB_SRC_DIR (--depth 1)"
            mkdir -p "$(dirname "$MOAB_SRC_DIR")"
            rm -rf "$MOAB_SRC_DIR"   # may exist as empty dir
            git clone --quiet --depth 1 --branch "$MOAB_BRANCH" --single-branch \
                "$MOAB_REPO_URL" "$MOAB_SRC_DIR" \
                || die "git clone failed: $MOAB_REPO_URL" 3
        fi
    fi

    # Post-clone tree validation
    case "$BUILD_SYSTEM" in
        autotools)
            if [[ ! -x "$MOAB_SRC_DIR/configure" ]]; then
                command -v autoreconf >/dev/null 2>&1 \
                    || die "configure missing and autoreconf not on PATH (install autotools)" 2
                log "Bootstrapping with autoreconf -fi"
                ( cd "$MOAB_SRC_DIR" && autoreconf -fi >/dev/null 2>&1 ) \
                    || die "autoreconf -fi failed" 3
            fi
            [[ -x "$MOAB_SRC_DIR/configure" ]] \
                || die "configure script still missing after autoreconf" 3
            ;;
        cmake)
            [[ -f "$MOAB_SRC_DIR/CMakeLists.txt" ]] \
                || die "CMakeLists.txt missing at $MOAB_SRC_DIR" 2
            ;;
    esac

    if [[ -d "$MOAB_SRC_DIR/.git" ]]; then
        local short="$(cd "$MOAB_SRC_DIR" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
        local subj="$(cd "$MOAB_SRC_DIR" && git log -1 --pretty=%s 2>/dev/null || echo '(no log)')"
        ok "MOAB source ready: HEAD=$short  ($subj)"
    else
        ok "MOAB source ready: $MOAB_SRC_DIR (non-git checkout)"
    fi
}

# Helper: short HEAD hash of MOAB src (or "no-git" if not a git checkout).
moab_src_hash() {
    if [[ -d "$MOAB_SRC_DIR/.git" ]]; then
        ( cd "$MOAB_SRC_DIR" && git rev-parse HEAD 2>/dev/null ) || printf 'unknown'
    else
        printf 'no-git'
    fi
}

#-----------------------------------------------------------------------------
# Layout
#-----------------------------------------------------------------------------
ARCHIVES_DIR="$BUILD_DIR/tpl-archives"
TPL_WORK_DIR="$BUILD_DIR/tpl-work"
TPL_LOG_DIR="$BUILD_DIR/tpl-logs"
MOAB_BUILD_DIR="$BUILD_DIR/moab"

#-----------------------------------------------------------------------------
# TPL metadata (Bash 3.2-compatible)
#-----------------------------------------------------------------------------
# Source-fetch metadata. Tempestremap is git-clone-first (shallow), with
# the GitHub branch tarball as a non-git fallback. Zoltan and Eigen3 are
# tarball-only.
tpl_url() {
    case "$1" in
        eigen3)       printf '%s/eigen-3_4_0.tar.gz' "$TPL_MIRROR" ;;
        zoltan)       printf '%s/zoltan-3_9_1.tar.gz' "$TPL_MIRROR" ;;
        tempestremap) printf 'https://github.com/E3SM-Project/tempestremap/archive/refs/heads/master.tar.gz' ;;
    esac
}
tpl_fallback_url() {
    case "$1" in
        eigen3)       printf 'https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz' ;;
        zoltan)       printf 'https://github.com/sandialabs/Zoltan/archive/refs/tags/v3.901.tar.gz' ;;
        tempestremap) printf '' ;;   # only the GitHub source is allowed
    esac
}
tpl_git_repo() {
    case "$1" in
        tempestremap) printf 'https://github.com/E3SM-Project/tempestremap.git' ;;
        *)            printf '' ;;
    esac
}
tpl_git_branch() {
    case "$1" in
        tempestremap) printf 'master' ;;
        *)            printf '' ;;
    esac
}
tpl_install_dir()  { printf '%s/%s' "$TPL_PREFIX" "$1"; }
tpl_src_dir()      { printf '%s/%s/src' "$TPL_WORK_DIR" "$1"; }
tpl_build_dir()    { printf '%s/%s/build' "$TPL_WORK_DIR" "$1"; }
tpl_log()          { printf '%s/%s_%s.log' "$TPL_LOG_DIR" "$2" "$1"; }   # tpl, phase

# A TPL is "already installed" if the marker file below exists.
tpl_install_marker() {
    case "$1" in
        eigen3)       printf '%s/include/eigen3/Eigen/Dense' "$(tpl_install_dir eigen3)" ;;
        zoltan)       printf '%s/include/zoltan.h' "$(tpl_install_dir zoltan)" ;;
        tempestremap) printf '%s/include/TempestRemapAPI.h' "$(tpl_install_dir tempestremap)" ;;
    esac
}

#-----------------------------------------------------------------------------
# Download with retry + mirror fallback
#-----------------------------------------------------------------------------
download_one() {
    local url="$1" out="$2"
    # Honor VERBOSE: in quiet mode (default), suppress curl's progress meter
    # but keep --show-error so HTTP failures still produce a diagnostic.
    # In verbose mode show the meter so users can watch slow downloads.
    local curl_quiet wget_quiet
    if [[ "${VERBOSE:-no}" == "yes" ]]; then
        curl_quiet=""        # default progress meter on
        wget_quiet=""        # default progress dots on
    else
        curl_quiet="-s -S"   # silent + show-error
        wget_quiet="-q"
    fi
    if [[ "$DOWNLOADER" == "curl" ]]; then
        curl $curl_quiet -fL --connect-timeout 30 -o "$out.part" "$url" && mv "$out.part" "$out"
    else
        wget $wget_quiet -O "$out.part" "$url" && mv "$out.part" "$out"
    fi
}

fetch_tpl_archive() {
    local name="$1"
    local url="$(tpl_url "$name")"
    local fallback="$(tpl_fallback_url "$name")"
    local archive="$ARCHIVES_DIR/$(basename "$url")"

    if [[ -s "$archive" ]] && tar -tzf "$archive" >/dev/null 2>&1; then
        log "$name: archive cached and valid ($archive)"
        printf '%s' "$archive"; return 0
    fi
    rm -f "$archive" "$archive.part"

    [[ -n "$DOWNLOADER" ]] || { warn "no downloader (curl/wget) on PATH"; return 1; }

    local attempt=1 src_url="$url"
    while (( attempt <= DOWNLOAD_RETRIES )); do
        log "$name: download attempt $attempt/$DOWNLOAD_RETRIES from $src_url"
        if download_one "$src_url" "$archive" \
           && tar -tzf "$archive" >/dev/null 2>&1; then
            ok "$name: archive downloaded ($archive)"
            printf '%s' "$archive"; return 0
        fi
        rm -f "$archive" "$archive.part"
        # Switch to fallback halfway through, only if a fallback exists
        if (( attempt == DOWNLOAD_RETRIES / 2 )) \
           && [[ -n "$fallback" && "$src_url" != "$fallback" ]]; then
            warn "$name: switching to fallback URL ($fallback)"
            src_url="$fallback"
            archive="$ARCHIVES_DIR/$(basename "$src_url")"
        fi
        sleep "$DOWNLOAD_RETRY_DELAY"
        (( attempt++ ))
    done
    return 1
}

extract_tpl_archive() {
    local name="$1" archive="$2"
    local srcdir="$(tpl_src_dir "$name")"
    if [[ -d "$srcdir" ]]; then
        log "$name: removing stale/partial src dir before re-extraction"
        rm -rf "$srcdir"
    fi
    mkdir -p "$srcdir"
    log "$name: extracting $archive into $srcdir"
    tar -xzf "$archive" -C "$srcdir" --strip-components=1
}

# Shallow git clone with retries. Returns 0 on success.
clone_tpl_repo() {
    local name="$1"
    local repo="$(tpl_git_repo "$name")"
    local branch="$(tpl_git_branch "$name")"
    local srcdir="$(tpl_src_dir "$name")"
    [[ -n "$repo" && -n "$branch" ]] || return 1
    command -v git >/dev/null 2>&1 || return 1

    [[ -d "$srcdir" ]] && rm -rf "$srcdir"
    mkdir -p "$(dirname "$srcdir")"

    local attempt=1
    while (( attempt <= DOWNLOAD_RETRIES )); do
        log "$name: shallow clone attempt $attempt/$DOWNLOAD_RETRIES from $repo (branch: $branch)"
        if git clone --depth 1 --branch "$branch" --single-branch "$repo" "$srcdir" >&2; then
            ok "$name: cloned ($srcdir)"
            return 0
        fi
        rm -rf "$srcdir"
        sleep "$DOWNLOAD_RETRY_DELAY"
        (( attempt++ ))
    done
    return 1
}

# Single entry point. Guarantees that on return-0:
#   * $(tpl_src_dir <name>) contains an unpacked source tree
#   * $(tpl_src_dir <name>)/.install-moab.source_ok exists
prepare_tpl_source() {
    local name="$1"
    local srcdir="$(tpl_src_dir "$name")"
    local marker="$srcdir/.install-moab.source_ok"

    if [[ -f "$marker" ]]; then
        log "$name: source already prepared ($srcdir)"
        return 0
    fi

    # Git-clone path (currently only tempestremap). Falls back to tarball
    # if git is unavailable or the clone fails outright.
    if [[ -n "$(tpl_git_repo "$name")" ]]; then
        if clone_tpl_repo "$name"; then
            : > "$marker"
            return 0
        fi
        warn "$name: git clone path failed; trying tarball download"
    fi

    # Tarball path
    local archive
    archive="$(fetch_tpl_archive "$name")" || return 1
    extract_tpl_archive "$name" "$archive" || return 1
    : > "$marker"
    return 0
}

#-----------------------------------------------------------------------------
# Live tail of per-TPL logs
#-----------------------------------------------------------------------------
TAIL_PIDS=()
stop_tails() {
    [[ ${#TAIL_PIDS[@]} -eq 0 ]] && return 0
    local pid
    for pid in "${TAIL_PIDS[@]}"; do kill "$pid" >/dev/null 2>&1 || true; done
    TAIL_PIDS=()
}
trap 'stop_tails' EXIT INT TERM

start_tail() {
    [[ "$TAIL_LOGS" == "yes" ]] || return 0
    local f="$1" tag="$2"
    touch "$f"
    ( tail -n 0 -F "$f" 2>/dev/null \
        | awk -v tag="$tag" '{ printf "  [%s] %s\n", tag, $0; fflush() }' ) &
    TAIL_PIDS+=( $! )
}

#-----------------------------------------------------------------------------
# Failure classification + remediation (per-TPL scoped)
#-----------------------------------------------------------------------------
# Each remediation is recorded as additive flags. We rebuild the TPL's
# configure command from these on each retry.
TPL_EXTRA_CFLAGS=""
TPL_EXTRA_CXXFLAGS=""
TPL_EXTRA_LDFLAGS=""

reset_tpl_remediations() {
    TPL_EXTRA_CFLAGS=""
    TPL_EXTRA_CXXFLAGS=""
    TPL_EXTRA_LDFLAGS=""
}

classify_log() {
    local log="$1"
    [[ -f "$log" ]] || return 0
    if grep -qE 'fatal: unable to access|Could not resolve host|Connection (timed out|refused)|Network is unreachable|wget: unable to resolve' "$log"; then
        printf 'network'; return 0
    fi
    if grep -qE 'multiple definition of|undefined reference to.*Zoltan_|relocation R_X86_64.*against `[A-Za-z_].*'\'' can not be used' "$log"; then
        printf 'fcommon'; return 0
    fi
    if grep -qE 'configure: No such file or directory|aclocal.*not found|cannot find install-sh' "$log"; then
        printf 'autoreconf'; return 0
    fi
    if grep -qE 'netcdf\.h.*No such file|cannot find -lnetcdf|Cannot find NetCDF' "$log"; then
        printf 'netcdfroot'; return 0
    fi
    if grep -qE 'requires (C\+\+1[14])|error: .*[Cc]\+\+1[14]|range-based .for. loops are not allowed' "$log"; then
        printf 'cxx14'; return 0
    fi
    if grep -qE 'cannot find -llapack|undefined reference to .dsyev_|undefined reference to .dgemm_' "$log"; then
        printf 'lapack'; return 0
    fi
    if grep -qE 'Permission denied|Read-only file system|No space left on device' "$log"; then
        printf 'fatal_filesystem'; return 0
    fi
    printf ''
}

# Apply a remediation in the current TPL's scope. Returns 1 if not actionable.
apply_remediation() {
    local tpl="$1" tag="$2"
    case "$tag" in
        network)
            warn "$tpl: network failure detected; will refresh archive"
            rm -f "$ARCHIVES_DIR/$(basename "$(tpl_url "$tpl")")"
            ;;
        fcommon)
            warn "$tpl: applying CFLAGS=-fcommon (GCC>=10 multiple-definition fix)"
            TPL_EXTRA_CFLAGS="$TPL_EXTRA_CFLAGS -fcommon"
            ;;
        autoreconf)
            warn "$tpl: re-bootstrapping with autoreconf -fi"
            local sd="$(tpl_src_dir "$tpl")"
            ( cd "$sd" && autoreconf -fi >/dev/null 2>&1 ) \
                || { warn "$tpl: autoreconf -fi failed"; return 1; }
            ;;
        netcdfroot)
            warn "$tpl: exporting NETCDFROOT/NETCDF_DIR/NETCDF_PATH"
            export NETCDFROOT="$NETCDF_C_PATH"
            export NETCDF_DIR="$NETCDF_C_PATH"
            export NETCDF_PATH="$NETCDF_C_PATH"
            ;;
        cxx14)
            warn "$tpl: forcing -std=c++14"
            TPL_EXTRA_CXXFLAGS="$TPL_EXTRA_CXXFLAGS -std=c++14"
            ;;
        lapack)
            warn "$tpl: appending -llapack -lblas to LDFLAGS"
            TPL_EXTRA_LDFLAGS="$TPL_EXTRA_LDFLAGS -llapack -lblas"
            ;;
        fatal_filesystem)
            warn "$tpl: filesystem error -- not auto-recoverable"
            return 1
            ;;
        *) return 1 ;;
    esac
    return 0
}

# Run a phase command, capturing to the per-TPL log, and tail it live.
run_phase() {
    local tpl="$1" phase="$2"; shift 2
    local logf="$(tpl_log "$tpl" "$phase")"
    : > "$logf"
    start_tail "$logf" "${tpl}-${phase}"
    log "$tpl: $phase ..."
    set +e
    ( "$@" ) >>"$logf" 2>&1
    local rc=$?
    set -e
    stop_tails
    return $rc
}

#-----------------------------------------------------------------------------
# Per-TPL recipes
#-----------------------------------------------------------------------------
# Each recipe is invoked inside build_tpl_with_retries(), which:
#   1. fetches the archive (with retry)
#   2. extracts it
#   3. calls <recipe>_configure / <recipe>_build / <recipe>_install
#   4. on failure, classifies the log and retries up to TPL_MAX_ATTEMPTS

#---------- Eigen3 (header-only) ----------
eigen3_configure() { :; }   # no-op
eigen3_build()     { :; }   # no-op
eigen3_install() {
    local prefix="$(tpl_install_dir eigen3)"
    local srcdir="$(tpl_src_dir eigen3)"
    mkdir -p "$prefix/include/eigen3"
    cp -R "$srcdir/Eigen"  "$prefix/include/eigen3/" \
        || { warn "eigen3: failed copying Eigen/ headers"; return 1; }
    [[ -d "$srcdir/unsupported" ]] && cp -R "$srcdir/unsupported" "$prefix/include/eigen3/" || true
    [[ -f "$srcdir/signature_of_eigen3_matrix_library" ]] \
        && cp "$srcdir/signature_of_eigen3_matrix_library" "$prefix/include/eigen3/" || true
    return 0
}

#---------- Zoltan (autotools) ----------
zoltan_configure() {
    local prefix="$(tpl_install_dir zoltan)"
    local srcdir="$(tpl_src_dir zoltan)"
    local build="$(tpl_build_dir zoltan)"
    mkdir -p "$build"

    # Some Zoltan tarballs ship without configure (git snapshot) -- bootstrap
    if [[ ! -f "$srcdir/configure" ]]; then
        log "zoltan: configure missing; running autoreconf -fi"
        ( cd "$srcdir" && autoreconf -fi >>"$(tpl_log zoltan config)" 2>&1 ) \
            || return 1
    fi

    local cflags="$TPL_EXTRA_CFLAGS"
    local cxxflags="$TPL_EXTRA_CXXFLAGS"
    local ldflags="$TPL_EXTRA_LDFLAGS"
    # User-supplied extras (--extra-zoltan / EXTRA_ZOLTAN_ARGS).
    # `eval` re-parses the string so embedded shell quoting is honored, e.g.
    #     --extra-zoltan='LIBS="-L/path -lopenblas -lgfortran"'
    # produces a single argv entry LIBS=-L/path -lopenblas -lgfortran.
    local extra_user=()
    [[ -n "$EXTRA_ZOLTAN_ARGS" ]] && eval "extra_user=( $EXTRA_ZOLTAN_ARGS )"
    ( cd "$build" && \
        "$srcdir/configure" \
            --prefix="$prefix" \
            --libdir="$prefix/lib" \
            --with-pic=1 \
            --enable-mpi \
            --enable-shared="$ENABLE_SHARED" \
            --enable-static="$ENABLE_STATIC" \
            CC="$CC_BIN" CXX="$CXX_BIN" FC="$FC_BIN" F77="$F77_BIN" \
            ${cflags:+CFLAGS="$cflags"} \
            ${cxxflags:+CXXFLAGS="$cxxflags"} \
            ${ldflags:+LDFLAGS="$ldflags"} \
            ${extra_user[@]+"${extra_user[@]}"} )
}

zoltan_build() {
    local build="$(tpl_build_dir zoltan)"
    make -C "$build" -j"$JOBS"
}

zoltan_install() {
    local build="$(tpl_build_dir zoltan)"
    make -C "$build" install
}

#---------- TempestRemap (autotools) ----------
tempestremap_configure() {
    local prefix="$(tpl_install_dir tempestremap)"
    local srcdir="$(tpl_src_dir tempestremap)"
    local build="$(tpl_build_dir tempestremap)"
    mkdir -p "$build"

    if [[ ! -f "$srcdir/configure" ]]; then
        log "tempestremap: configure missing; running autoreconf -fi"
        ( cd "$srcdir" && autoreconf -fi >>"$(tpl_log tempestremap config)" 2>&1 ) \
            || return 1
    fi

    local cflags="$TPL_EXTRA_CFLAGS"
    local cxxflags="$TPL_EXTRA_CXXFLAGS${TEMPESTREMAP_CXXFLAGS:+ $TEMPESTREMAP_CXXFLAGS}"
    local cppflags="$TEMPESTREMAP_CPPFLAGS"
    local ldflags="$TPL_EXTRA_LDFLAGS"
    # User-supplied extras (--extra-tempestremap / EXTRA_TEMPESTREMAP_ARGS).
    # `eval` re-parses the string so embedded shell quoting is honored. Use this
    # for AX_BLAS / AX_LAPACK selection (the values must each be a single argv
    # entry containing the LIBS-style spec):
    #     --extra-tempestremap='--with-blas="/path/libblas.a -lgfortran" \
    #                           --with-lapack="/path/liblapack.a -lm"'
    local extra_user=()
    [[ -n "$EXTRA_TEMPESTREMAP_ARGS" ]] && eval "extra_user=( $EXTRA_TEMPESTREMAP_ARGS )"

    # NetCDF/HDF5 are optional (see require_var section above): when unset,
    # TempestRemap builds library-only (no I/O tools), still linkable from MOAB.
    # configure.ac defaults enable_netcdf=yes and hard-errors via ACX_NETCDF
    # if it isn't explicitly disabled -- omitting --with-netcdf= is NOT enough
    # to get library-only mode, since configure still probes default system
    # paths and dies if it finds a header it can't link against.
    local netcdf_args=()
    if [[ -n "${NETCDF_C_PATH:-}" ]]; then
        netcdf_args=( "--with-netcdf=$NETCDF_C_PATH" "--with-hdf5=$HDF5_ROOT" )
    else
        netcdf_args=( "--disable-netcdf" )
    fi

    # BLAS/LAPACK: auto-resolve from --blaslapack-root via the same probing
    # helper the e3sm profile uses (_resolve_blas_lapack_spec, defined above),
    # unless the user already pinned --with-blas/--with-lapack explicitly via
    # --extra-tempestremap.
    local blaslapack_args=()
    if [[ -n "$BLASLAPACK_ROOT" ]] \
       && [[ "$EXTRA_TEMPESTREMAP_ARGS" != *--with-blas=* ]] \
       && [[ "$EXTRA_TEMPESTREMAP_ARGS" != *--with-lapack=* ]]; then
        local blas_spec lapack_spec
        blas_spec="$(_resolve_blas_lapack_spec "$BLASLAPACK_ROOT" blas '-lgfortran')" || true
        lapack_spec="$(_resolve_blas_lapack_spec "$BLASLAPACK_ROOT" lapack '-lm')" || true
        if [[ -n "$blas_spec" && -n "$lapack_spec" ]]; then
            blaslapack_args=( "--with-blas=$blas_spec" "--with-lapack=$lapack_spec" )
            log "tempestremap: resolved BLAS/LAPACK from --blaslapack-root=$BLASLAPACK_ROOT"
        else
            warn "tempestremap: --blaslapack-root=$BLASLAPACK_ROOT did not resolve to a known library layout"
            warn "(probed: \$ROOT/, \$ROOT/lib/, \$ROOT/lib64/, \$ROOT/lib/intel64/ for libblas.a/liblapack.a/libmkl_*.a)"
            warn "pass --extra-tempestremap='--with-blas=... --with-lapack=...' or --cppflags/--cxxflags manually"
        fi
    fi

    ( cd "$build" && \
        "$srcdir/configure" \
            --prefix="$prefix" \
            --libdir="$prefix/lib" \
            --with-pic=1 \
            --enable-shared="$ENABLE_SHARED" \
            --enable-static="$ENABLE_STATIC" \
            ${netcdf_args[@]+"${netcdf_args[@]}"} \
            ${blaslapack_args[@]+"${blaslapack_args[@]}"} \
            CC="$CC_BIN" CXX="$CXX_BIN" FC="$FC_BIN" F77="$F77_BIN" \
            ${cflags:+CFLAGS="$cflags"} \
            ${cxxflags:+CXXFLAGS="$cxxflags"} \
            ${cppflags:+CPPFLAGS="$cppflags"} \
            ${ldflags:+LDFLAGS="$ldflags"} \
            ${extra_user[@]+"${extra_user[@]}"} )
}

tempestremap_build() {
    local build="$(tpl_build_dir tempestremap)"
    make -C "$build" -j"$JOBS"
}

tempestremap_install() {
    local build="$(tpl_build_dir tempestremap)"
    make -C "$build" install
}

#-----------------------------------------------------------------------------
# Per-TPL user extras (configure args supplied via --extra-<tpl>)
#-----------------------------------------------------------------------------
# Returns the literal extras string for $1; empty for TPLs that don't accept any.
tpl_extra_args() {
    case "$1" in
        zoltan)       printf '%s' "$EXTRA_ZOLTAN_ARGS" ;;
        # Fold --blaslapack-root / --cppflags / --cxxflags into the same
        # change-detection fingerprint as --extra-tempestremap, so changing
        # any of them between runs also triggers a rebuild.
        tempestremap) printf '%s|%s|%s|%s' "$EXTRA_TEMPESTREMAP_ARGS" "$BLASLAPACK_ROOT" "$TEMPESTREMAP_CPPFLAGS" "$TEMPESTREMAP_CXXFLAGS" ;;
        *)            printf '' ;;
    esac
}

# Path to the per-TPL extras stamp. Lives inside the install prefix so it
# disappears with --clean-tpls and survives a bare `rm <install-marker>`.
tpl_extras_stamp() {
    printf '%s/.install-moab.extra_args' "$(tpl_install_dir "$1")"
}

#-----------------------------------------------------------------------------
# Build-with-retry driver
#-----------------------------------------------------------------------------
build_tpl_with_retries() {
    local tpl="$1"
    section "TPL: $tpl"

    if [[ "$REUSE_TPLS" == "yes" && -e "$(tpl_install_marker "$tpl")" ]]; then
        # If the user passed --extra-<tpl> and it differs from the args used to
        # produce the existing install, force a rebuild (otherwise we'd silently
        # reuse a stale install configured with the wrong BLAS/LAPACK args).
        local want_extras have_extras=""
        want_extras="$(tpl_extra_args "$tpl")"
        [[ -f "$(tpl_extras_stamp "$tpl")" ]] && have_extras="$(cat "$(tpl_extras_stamp "$tpl")")"
        if [[ "$want_extras" != "$have_extras" ]]; then
            warn "$tpl: --extra-$tpl changed since last install (have='$have_extras' want='$want_extras'); rebuilding"
        else
            ok "$tpl: already installed at $(tpl_install_dir "$tpl") (skipping; --no-reuse-tpls to force)"
            return 0
        fi
    fi

    reset_tpl_remediations

    local attempt=1
    while (( attempt <= TPL_MAX_ATTEMPTS )); do
        log "$tpl: attempt $attempt/$TPL_MAX_ATTEMPTS"

        prepare_tpl_source "$tpl" \
            || { warn "$tpl: source preparation failed"; (( attempt++ )); continue; }

        # Wipe build dir on retry to start clean
        if (( attempt > 1 )); then
            rm -rf "$(tpl_build_dir "$tpl")"
        fi

        local rc=0
        run_phase "$tpl" config  "${tpl}_configure" || rc=$?
        if (( rc == 0 )); then run_phase "$tpl" build   "${tpl}_build"   || rc=$?; fi
        if (( rc == 0 )); then run_phase "$tpl" install "${tpl}_install" || rc=$?; fi

        if (( rc == 0 )) && [[ -e "$(tpl_install_marker "$tpl")" ]]; then
            # Record the user-supplied extras so a future run can detect a change.
            mkdir -p "$(tpl_install_dir "$tpl")"
            printf '%s' "$(tpl_extra_args "$tpl")" > "$(tpl_extras_stamp "$tpl")"
            ok "$tpl: installed at $(tpl_install_dir "$tpl")"
            return 0
        fi

        warn "$tpl: attempt $attempt failed (rc=$rc)"
        # Inspect each phase log for known patterns
        local diag="" phase
        for phase in config build install; do
            diag="$(classify_log "$(tpl_log "$tpl" "$phase")")"
            [[ -n "$diag" ]] && { log "$tpl ($phase): pattern=$diag"; break; }
        done
        if [[ -z "$diag" ]]; then
            warn "$tpl: no known remediation pattern; aborting retries"
            return 1
        fi
        apply_remediation "$tpl" "$diag" || {
            warn "$tpl: remediation '$diag' not actionable; aborting"
            return 1
        }
        (( attempt++ ))
    done

    warn "$tpl: exhausted $TPL_MAX_ATTEMPTS attempts"
    return 1
}

#-----------------------------------------------------------------------------
# MOAB invocation (autotools or cmake)
#-----------------------------------------------------------------------------
toggle() {
    local flag="$1" val="$2"
    [[ "$val" == "yes" ]] && printf -- "--enable-%s" "$flag" || printf -- "--disable-%s" "$flag"
}

moab_autotools_args() {
    local args=()
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        args+=( "--without-mpi" )
    else
        local with_mpi="--with-mpi"
        [[ -n "${MPI_ROOT:-}" ]] && with_mpi="--with-mpi=$MPI_ROOT"
        args+=( "$with_mpi" )
    fi
    args+=( "CC=$CC_BIN" "CXX=$CXX_BIN" "FC=$FC_BIN" "F77=$F77_BIN" )
    # HDF5/NetCDF are optional (see require_var section); explicit
    # --without-* when unset rather than relying on MOAB's own autodetection.
    if [[ -n "${HDF5_ROOT:-}" ]]; then
        args+=( "--with-hdf5=$HDF5_ROOT" )
    else
        args+=( "--without-hdf5" )
    fi
    if [[ -n "${NETCDF_C_PATH:-}" ]]; then
        args+=( "--with-netcdf=$NETCDF_C_PATH" )
    else
        args+=( "--without-netcdf" )
    fi
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        args+=( "--without-pnetcdf" "--without-zoltan" )
    else
        args+=( "--with-pnetcdf=$PNETCDF_PATH" "--with-zoltan=$(tpl_install_dir zoltan)" )
    fi
    args+=(
        "--with-eigen3=$(tpl_install_dir eigen3)/include/eigen3"
        "--with-tempestremap=$(tpl_install_dir tempestremap)"
        "$(toggle optimize "$ENABLE_OPTIMIZE")"
        "$(toggle debug    "$ENABLE_DEBUG")"
        "$(toggle shared   "$ENABLE_SHARED")"
        "$(toggle static   "$ENABLE_STATIC")"
        "--prefix=$PREFIX_PATH"
    )
    if [[ -n "$EXTRA_MOAB_ARGS" ]]; then
        # eval honors embedded shell quoting, e.g. --extra='--with-blas="path -lgfortran"'
        local extra=()
        eval "extra=( $EXTRA_MOAB_ARGS )"
        args+=( ${extra[@]+"${extra[@]}"} )
    fi
    printf '%s\n' "${args[@]}"
}

moab_cmake_args() {
    local btype="Release"
    [[ "$ENABLE_DEBUG" == "yes" && "$ENABLE_OPTIMIZE" == "yes" ]] && btype="RelWithDebInfo"
    [[ "$ENABLE_DEBUG" == "yes" && "$ENABLE_OPTIMIZE" == "no"  ]] && btype="Debug"
    [[ "$ENABLE_DEBUG" == "no"  && "$ENABLE_OPTIMIZE" == "yes" ]] && btype="Release"
    local shared="OFF"; [[ "$ENABLE_SHARED" == "yes" ]] && shared="ON"
    local args=(
        "-DCMAKE_BUILD_TYPE=$btype"
        "-DCMAKE_INSTALL_PREFIX=$PREFIX_PATH"
        "-DBUILD_SHARED_LIBS=$shared"
        "-DCMAKE_C_COMPILER=$CC_BIN"
        "-DCMAKE_CXX_COMPILER=$CXX_BIN"
        "-DCMAKE_Fortran_COMPILER=$FC_BIN"
    )
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        args+=( "-DENABLE_MPI=OFF" "-DENABLE_PNETCDF=OFF" )
    else
        args+=( "-DENABLE_MPI=ON" )
        [[ -n "${MPI_ROOT:-}" ]] && args+=( "-DMPI_HOME=$MPI_ROOT" )
        args+=( "-DENABLE_PNETCDF=ON" "-DPNETCDF_DIR=$PNETCDF_PATH" )
    fi
    # HDF5/NetCDF are optional (see require_var section).
    if [[ -n "${HDF5_ROOT:-}" ]]; then
        args+=( "-DENABLE_HDF5=ON" "-DHDF5_ROOT=$HDF5_ROOT" )
    else
        args+=( "-DENABLE_HDF5=OFF" )
    fi
    if [[ -n "${NETCDF_C_PATH:-}" ]]; then
        args+=( "-DENABLE_NETCDF=ON" "-DNETCDF_DIR=$NETCDF_C_PATH" )
    else
        args+=( "-DENABLE_NETCDF=OFF" )
    fi
    args+=(
        "-DENABLE_EIGEN3=ON"
        "-DEIGEN3_DIR=$(tpl_install_dir eigen3)/include/eigen3"
        "-DEIGEN3_INCLUDE_DIR=$(tpl_install_dir eigen3)/include/eigen3"
        "-DENABLE_TEMPESTREMAP=ON"
        "-DTEMPESTREMAP_DIR=$(tpl_install_dir tempestremap)"
    )
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        args+=( "-DENABLE_ZOLTAN=OFF" )
    else
        args+=( "-DENABLE_ZOLTAN=ON" "-DZOLTAN_DIR=$(tpl_install_dir zoltan)" )
    fi
    if [[ -n "$EXTRA_MOAB_ARGS" ]]; then
        local extra=()
        eval "extra=( $EXTRA_MOAB_ARGS )"
        args+=( ${extra[@]+"${extra[@]}"} )
    fi
    printf '%s\n' "${args[@]}"
}

print_moab_command() {
    case "$BUILD_SYSTEM" in
        autotools)
            printf '  %s/configure' "$MOAB_SRC_DIR"
            while IFS= read -r a; do printf ' \\\n      %q' "$a"; done < <(moab_autotools_args)
            ;;
        cmake)
            printf '  cmake -S %q -B %q' "$MOAB_SRC_DIR" "$MOAB_BUILD_DIR"
            while IFS= read -r a; do printf ' \\\n      %q' "$a"; done < <(moab_cmake_args)
            ;;
    esac
    printf '\n'
}

# Emit a Spack spec string equivalent to the resolved (machine, compiler, MPI,
# TPL) configuration. Doesn't invoke spack; the user is expected to feed the
# output to `spack install` themselves. Versions are best-effort: we know our
# pinned TPL versions exactly (EIGEN3_VERSION, ZOLTAN_VERSION,
# TEMPESTREMAP_VERSION); the rest (compiler, MPI, hdf5, netcdf, pnetcdf) are
# emitted *without* version specifiers so spack will pick the user's
# preferred version. Add @VERSION constraints by hand if you need to pin.
#
# Compiler family mapping (E3SM CIME -> Spack):
#   gnu     -> gcc
#   intel   -> intel    (Intel classic; use 'oneapi' for Intel OneAPI / icx)
#   nvidia  -> nvhpc    (Nvidia HPC SDK)
#   nvhpc   -> nvhpc
#   aocc    -> aocc
#   cray    -> cce      (Cray CCE)
print_spack_spec() {
    local spack_compiler="$COMPILER_FAMILY"
    case "$COMPILER_FAMILY" in
        gnu)     spack_compiler="gcc" ;;
        nvidia)  spack_compiler="nvhpc" ;;
        cray)    spack_compiler="cce" ;;
        # intel, oneapi, aocc, nvhpc -- pass through unchanged
    esac

    # MPI lib hint: derive from CC_BIN basename if available
    local mpi_lib="mpich"   # safe default
    case "$(basename "$CC_BIN" 2>/dev/null)" in
        mpicc|cc)
            # Canonical wrapper -- guess from MPILIBS in the machine entry
            if [[ "$MACHINE_NAME" == perlmutter || "$MACHINE_NAME" == pmgpu || "$MACHINE_NAME" == crux ]]; then
                mpi_lib="cray-mpich"
            elif [[ "$MACHINE_NAME" == bebop || "$MACHINE_NAME" == improv ]]; then
                mpi_lib="openmpi"
            fi
            ;;
    esac

    # HDF5/NetCDF are optional -- only claim the variant/dependency when
    # actually enabled, so the emitted spec matches what's really being built.
    # MPI/PNetCDF/Zoltan are skipped entirely under --serial-build.
    local hdf5_mpi_variant="+mpi" deps=()
    local variants="+tempestremap +eigen"
    deps+=( "^tempest-remap@master" "^eigen" )
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        hdf5_mpi_variant="~mpi"
    else
        variants="+mpi $variants"
        deps=( "^${mpi_lib}" "${deps[@]}" )
        variants="$variants +parallel-netcdf +zoltan"
        deps+=( "^parallel-netcdf" "^zoltan" )
    fi
    [[ -n "${HDF5_ROOT:-}" ]] && { variants="$variants +hdf5"; deps+=( "^hdf5${hdf5_mpi_variant}" ); }
    [[ -n "${NETCDF_C_PATH:-}" ]] && { variants="$variants +netcdf"; deps+=( "^netcdf-c${hdf5_mpi_variant}" ); }

    cat <<EOF
# Spack spec for MOAB matching this $PROFILE-profile / --machine=$MACHINE_NAME / --compiler=$COMPILER_FAMILY config.
#
# Usage:
#     spack install \$(install-moab.sh --print-spack-spec [...same flags...])
#
# Versions for compiler/MPI/HDF5/NetCDF/PNetCDF are deliberately unspecified
# so spack picks your site's preferred (or whatever is concretized first).
# Pin them by hand when reproducibility matters, e.g.:
#     spec += " ^hdf5@1.12.3 ^openmpi@4.1.8"
#
EOF
    printf 'moab @master %s \\\n    %%%s \\\n' "$variants" "$spack_compiler"
    local i last=$(( ${#deps[@]} - 1 ))
    for i in "${!deps[@]}"; do
        if (( i == last )); then
            printf '    %s\n' "${deps[$i]}"
        else
            printf '    %s \\\n' "${deps[$i]}"
        fi
    done
    local zoltan_line=""
    [[ "$SERIAL_BUILD" != "yes" ]] && zoltan_line="#   zoltan       ${ZOLTAN_VERSION}
"
    cat <<EOF
#
# install-moab.sh's pinned TPL versions (for reference; spack package
# versioning may differ -- e.g. spack zoltan@3.901 == upstream v3.9.1):
#   eigen3       ${EIGEN3_VERSION}
${zoltan_line}#   tempestremap ${TEMPESTREMAP_VERSION} (master / develop)
EOF
}

# Hash the planned configure args so we can detect when the user changed flags
# between runs and force a re-configure even with --reconfigure not set.
moab_args_fingerprint() {
    local payload
    case "$BUILD_SYSTEM" in
        autotools) payload="autotools|src=$(moab_src_hash)|$(moab_autotools_args)" ;;
        cmake)     payload="cmake|src=$(moab_src_hash)|$(moab_cmake_args)" ;;
    esac
    if   command -v sha256sum >/dev/null 2>&1; then
        printf '%s' "$payload" | sha256sum | awk '{print $1}'
    elif command -v shasum     >/dev/null 2>&1; then
        printf '%s' "$payload" | shasum -a 256 | awk '{print $1}'
    else
        printf '%s' "$payload" | cksum | awk '{print $1"-"$2}'
    fi
}

moab_already_configured() {
    case "$BUILD_SYSTEM" in
        autotools)
            [[ -f "$MOAB_BUILD_DIR/Makefile" && -f "$MOAB_BUILD_DIR/config.status" ]] || return 1
            ;;
        cmake)
            [[ -f "$MOAB_BUILD_DIR/CMakeCache.txt" ]] || return 1
            ;;
    esac
    local fp_file="$MOAB_BUILD_DIR/.install-moab.config_fingerprint"
    [[ -f "$fp_file" ]] || return 1
    [[ "$(cat "$fp_file" 2>/dev/null)" == "$(moab_args_fingerprint)" ]]
}

run_moab_configure() {
    section "MOAB configure ($BUILD_SYSTEM)"
    mkdir -p "$MOAB_BUILD_DIR"
    if [[ "$RECONFIGURE" != "yes" ]] && moab_already_configured; then
        ok "MOAB: already configured at $MOAB_BUILD_DIR (fingerprint match) -- skipping"
        log "    (use --reconfigure to force, or --clean to wipe BUILD_DIR)"
        return 0
    fi
    if [[ -f "$MOAB_BUILD_DIR/Makefile" || -f "$MOAB_BUILD_DIR/CMakeCache.txt" ]]; then
        # Reconfiguring in place is unsafe here: make's timestamp-based
        # dependency tracking can't tell that a flag affecting compiled-object
        # format changed (e.g. --enable-shared/--enable-debug/a different
        # compiler), so it silently reuses objects built under the old
        # flags. Seen in practice: libtool's .lo wrapper for a handful of
        # files kept "pic_object=none" from an earlier non-shared configure,
        # so libMOAB.dylib linked without those translation units while
        # libMOAB.a had them -- producing undefined-symbol link failures in
        # anything linked against the shared lib. Wipe and start clean
        # instead of trying to patch up stale build state.
        log "    Build args changed since last configure -- wiping stale build dir: $MOAB_BUILD_DIR"
        rm -rf "$MOAB_BUILD_DIR"
        mkdir -p "$MOAB_BUILD_DIR"
    fi
    print_moab_command
    case "$BUILD_SYSTEM" in
        autotools)
            local args=()
            while IFS= read -r a; do args+=( "$a" ); done < <(moab_autotools_args)
            ( cd "$MOAB_BUILD_DIR" && "$MOAB_SRC_DIR/configure" "${args[@]}" ) \
                || { tail -n 60 "$MOAB_BUILD_DIR/config.log" >&2 || true; return 1; }
            ;;
        cmake)
            local args=()
            while IFS= read -r a; do args+=( "$a" ); done < <(moab_cmake_args)
            cmake -S "$MOAB_SRC_DIR" -B "$MOAB_BUILD_DIR" "${args[@]}" || return 1
            ;;
    esac
    moab_args_fingerprint > "$MOAB_BUILD_DIR/.install-moab.config_fingerprint"
}

run_moab_build_install() {
    section "MOAB build (-j$JOBS) and install"
    case "$BUILD_SYSTEM" in
        autotools)
            ( cd "$MOAB_BUILD_DIR" && make -j"$JOBS" ) || return 1
            [[ "$RUN_CHECK" == "yes" ]] && ( cd "$MOAB_BUILD_DIR" && make -j"$JOBS" check ) || true
            ( cd "$MOAB_BUILD_DIR" && make install )
            ;;
        cmake)
            cmake --build "$MOAB_BUILD_DIR" --parallel "$JOBS" || return 1
            if [[ "$RUN_CHECK" == "yes" ]]; then
                ( cd "$MOAB_BUILD_DIR" && ctest --output-on-failure -j"$JOBS" ) || true
            fi
            cmake --install "$MOAB_BUILD_DIR"
            ;;
    esac
}

#-----------------------------------------------------------------------------
# Verification
#-----------------------------------------------------------------------------
verify_install() {
    section "Verification"
    local ok_all=yes
    # Per-file checks are verbose-only (use log); the aggregate "verification
    # PASSED" / WARN summary below stays visible in quiet mode.
    must_exist() { if [[ -e "$1" ]]; then log "  found: $1"; else warn "  missing: $1"; ok_all=no; fi; }
    any_exist()  {
        local f
        for f in "$@"; do [[ -e "$f" ]] && { log "  found: $f"; return 0; }; done
        warn "  missing all of: $*"; ok_all=no
    }
    log "TPLs:"
    must_exist "$(tpl_install_dir eigen3)/include/eigen3/Eigen/Dense"
    if [[ "$SERIAL_BUILD" != "yes" ]]; then
        must_exist "$(tpl_install_dir zoltan)/include/zoltan.h"
        any_exist  "$(tpl_install_dir zoltan)/lib/libzoltan.a" \
                   "$(tpl_install_dir zoltan)/lib/libzoltan.so" \
                   "$(tpl_install_dir zoltan)/lib/libzoltan.dylib"
    fi
    must_exist "$(tpl_install_dir tempestremap)/include/TempestRemapAPI.h"
    any_exist  "$(tpl_install_dir tempestremap)/lib/libTempestRemap.a" \
               "$(tpl_install_dir tempestremap)/lib/libTempestRemap.so" \
               "$(tpl_install_dir tempestremap)/lib/libTempestRemap.dylib"
    log "MOAB:"
    must_exist "$PREFIX_PATH/include/moab/Core.hpp"
    any_exist  "$PREFIX_PATH/lib/libMOAB.a" \
               "$PREFIX_PATH/lib/libMOAB.so" \
               "$PREFIX_PATH/lib/libMOAB.dylib"
    [[ "$ok_all" == "yes" ]] && ok "verification PASSED" \
                             || warn "verification flagged missing artifacts"
}

#-----------------------------------------------------------------------------
# Report and dispatch
#-----------------------------------------------------------------------------
section "MOAB orchestration"
log "Profile         : $PROFILE${E3SM_ROOT:+ (E3SM_ROOT=$E3SM_ROOT)}"
if [[ -n "${MACHINE_NAME:-}" ]]; then
    log "Machine         : $MACHINE_NAME (compiler family: $COMPILER_FAMILY; last-validated: $MACHINE_META_LAST_VALIDATED${MACHINE_META_E3SM_NAME:+; e3sm_name=$MACHINE_META_E3SM_NAME})"
    [[ -n "$MACHINE_META_STANDALONE_HINT" ]] && log "Module hint     : $MACHINE_META_STANDALONE_HINT"
    [[ -n "$MACHINE_META_NOTES" ]] && log "Machine notes   : $MACHINE_META_NOTES"
else
    log "Machine         : (none detected; pass --machine=NAME or --list-machines to see options)"
fi
if [[ "${_USER_SET_MOAB_SRC:-no}" == "yes" ]]; then
    log "MOAB source dir : $MOAB_SRC_DIR (user-managed; no git ops)"
else
    log "MOAB source dir : $MOAB_SRC_DIR (script-managed: $MOAB_REPO_URL @ $MOAB_BRANCH)"
fi
log "Build dir       : $BUILD_DIR"
log "MOAB install    : $PREFIX_PATH"
log "TPL install     : $TPL_PREFIX"
log "Build system    : $BUILD_SYSTEM"
log "Parallel jobs   : $JOBS"
log "Compilers       : CC=$CC_BIN CXX=$CXX_BIN FC=$FC_BIN F77=$F77_BIN"
if [[ "$SERIAL_BUILD" == "yes" ]]; then
    log "Build mode      : serial (--serial-build; MPI/PNetCDF/Zoltan skipped)"
else
    log "Build mode      : parallel (MPI + PNetCDF required; Zoltan built)"
    log "MPI_ROOT        : ${MPI_ROOT:-(unset; using PATH-based MPI wrappers)}"
    log "PNETCDF_PATH    : $PNETCDF_PATH"
fi
log "HDF5_ROOT       : ${HDF5_ROOT:-(not set; building without HDF5)}"
log "NETCDF_C_PATH   : ${NETCDF_C_PATH:-(not set; building without NetCDF-4)}"
[[ -n "${BLASLAPACK_ROOT:-}" ]] && log "BLASLAPACK_ROOT : $BLASLAPACK_ROOT"
log "TPL mirror      : $TPL_MIRROR"
log "Downloader      : ${DOWNLOADER:-none-found}"
log "Reuse TPLs      : $REUSE_TPLS"
log "Tail TPL logs   : $TAIL_LOGS"
log "Per-TPL retries : $TPL_MAX_ATTEMPTS  (download retries: $DOWNLOAD_RETRIES)"

report_state() {
    section "Resume state"
    local tpl
    for tpl in "${TPL_LIST[@]}"; do
        if [[ -e "$(tpl_install_marker "$tpl")" ]]; then
            local want_extras have_extras=""
            want_extras="$(tpl_extra_args "$tpl")"
            [[ -f "$(tpl_extras_stamp "$tpl")" ]] && have_extras="$(cat "$(tpl_extras_stamp "$tpl")")"
            if [[ "$want_extras" != "$have_extras" ]]; then
                log "  $tpl: installed but --extra-$tpl changed (have='$have_extras' want='$want_extras') -- WILL REBUILD"
            else
                log "  $tpl: installed at $(tpl_install_dir "$tpl") -- WILL SKIP"
            fi
        else
            log "  $tpl: not installed -- WILL BUILD"
        fi
    done
    if moab_already_configured; then
        if [[ "$RECONFIGURE" == "yes" ]]; then
            log "  moab: configured (fingerprint match) -- WILL RECONFIGURE (--reconfigure)"
        else
            log "  moab: configured (fingerprint match) -- WILL SKIP CONFIGURE, resume make/install"
        fi
    elif [[ -f "$MOAB_BUILD_DIR/CMakeCache.txt" || -f "$MOAB_BUILD_DIR/Makefile" ]]; then
        log "  moab: configured but args differ (or fingerprint missing) -- WILL RECONFIGURE"
    else
        log "  moab: not configured -- WILL CONFIGURE"
    fi
}

if [[ "$PRINT_MODE" == "yes" ]]; then
    # Quiet copy-pasteable mode (absorbs the legacy suggest_configuration.sh
    # use case). Skip resume state, per-TPL recipes, and the orchestration
    # banner -- emit only the resolved configure / cmake command on stdout.
    print_moab_command
    exit 0
fi

if [[ "$PRINT_SPACK_SPEC" == "yes" ]]; then
    print_spack_spec
    exit 0
fi

if [[ "$DRY_RUN" == "yes" ]]; then
    mkdir -p "$BUILD_DIR" "$TPL_PREFIX" "$MOAB_BUILD_DIR" 2>/dev/null || true
    report_state
    log ""
    log "Per-TPL recipes (would run, in order):"
    for tpl in "${TPL_LIST[@]}"; do
        if [[ -n "$(tpl_git_repo "$tpl")" ]]; then
            src_desc="git --depth 1 $(tpl_git_repo "$tpl")@$(tpl_git_branch "$tpl")"
        else
            src_desc="$(tpl_url "$tpl")"
        fi
        log "  $tpl: $src_desc -> $(tpl_install_dir "$tpl")"
    done
    unset src_desc
    log ""
    log "MOAB invocation ($BUILD_SYSTEM):"
    print_moab_command
    exit 0
fi

if [[ "$CLEAN_BUILD" == "yes" && -d "$BUILD_DIR" ]]; then
    log "Removing existing build dir: $BUILD_DIR"
    rm -rf "$BUILD_DIR"
fi
if [[ "$CLEAN_TPLS" == "yes" && -d "$TPL_PREFIX" ]]; then
    log "Removing existing TPL prefix: $TPL_PREFIX"
    rm -rf "$TPL_PREFIX"
fi
mkdir -p "$BUILD_DIR" "$ARCHIVES_DIR" "$TPL_WORK_DIR" "$TPL_LOG_DIR" "$TPL_PREFIX" "$MOAB_BUILD_DIR"

validate_all_mpi_wrappers
prepare_moab_source

report_state

# Build TPLs in order
for tpl in "${TPL_LIST[@]}"; do
    build_tpl_with_retries "$tpl" \
        || die "$tpl build failed; logs at $TPL_LOG_DIR/{config,build,install}_${tpl}.log" 3
done

# Then MOAB
run_moab_configure       || die "MOAB configure failed; see $MOAB_BUILD_DIR/config.log (autotools) or CMake output above" 3
run_moab_build_install   || die "MOAB build/install failed" 3

verify_install

section "Done"
ok "MOAB installed at: $PREFIX_PATH"
ok "TPLs installed under: $TPL_PREFIX"
log "Add the following to your environment for downstream use:"
log "  export MOAB_ROOT=$PREFIX_PATH"
log "  export PATH=\$MOAB_ROOT/bin:\$PATH"
log "  export PKG_CONFIG_PATH=\$MOAB_ROOT/lib/pkgconfig:\${PKG_CONFIG_PATH:-}"
[[ "$SERIAL_BUILD" != "yes" ]] && log "  export ZOLTAN_DIR=$(tpl_install_dir zoltan)"
log "  export TEMPESTREMAP_DIR=$(tpl_install_dir tempestremap)"
log "  export EIGEN3_DIR=$(tpl_install_dir eigen3)/include/eigen3"
