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
#   * MOAB can be driven via either CMake (--build-system=cmake, default) or
#     autotools (--build-system=autotools, deprecated in MOAB 5.7.0) using
#     exactly the same TPL stack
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
MOAB_REPO_URL="${MOAB_REPO_URL:-https://github.com/sigma-toolkit/MOAB.git}"
MOAB_BRANCH="${MOAB_BRANCH:-main}"
NO_SOURCE_UPDATE="${NO_SOURCE_UPDATE:-no}"

BUILD_SYSTEM="${BUILD_SYSTEM:-cmake}"       # cmake | autotools (autotools is deprecated)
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
PRINT_PLAN="${PRINT_PLAN:-no}"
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
E3SM_XML="${E3SM_XML:-}"             # --e3sm-xml=PATH|URL: config_machines.xml directly (file, or URL to fetch+cache)
# Set when --machine=auto (or an explicit generic entry) resolved to a CIME
# machine that carries no <modules> block (mac, linux-generic, ...): there is
# no CIME env to load, so the e3sm tier is skipped and the build falls back
# to probing this host for reusable local TPLs + building the rest on demand.
E3SM_LOCAL_FALLBACK="${E3SM_LOCAL_FALLBACK:-no}"
CIME_XML_FILE=""                     # resolved config_machines.xml (see _ensure_cime_xml)
ASSUME_YES="${ASSUME_YES:-no}"       # Bypass the e3sm-profile env confirmation prompt

# --profile=e3sm env resolution: prefer vijaysm/e3sm-machine-env's
# query_machine_env (calls CIME's actual EnvMachSpecific resolver -- the same
# class `case.setup` uses -- for byte-identical output), lazily fetched into
# a cache dir on first use and refreshed on each run so upstream fixes land
# automatically. Falls back to the bundled scripts/e3sm_env.py when python3
# is too old, git/network is unavailable, or the fetch fails.
SKIP_QUERY_MACHINE_ENV="${SKIP_QUERY_MACHINE_ENV:-no}"
# Opt-in: the third-party query_machine_env tool tracks upstream CIME and has
# broken against it; the default is the bundled e3sm_env.py on a fetched/local
# config_machines.xml (no user-side tool install).
USE_QUERY_MACHINE_ENV="${USE_QUERY_MACHINE_ENV:-no}"
QUERY_MACHINE_ENV_REPO="${QUERY_MACHINE_ENV_REPO:-https://github.com/vijaysm/e3sm-machine-env}"
QUERY_MACHINE_ENV_BRANCH="${QUERY_MACHINE_ENV_BRANCH:-main}"

# TPL versions (must match MOAB's expected sources for consistency with E3SM)
EIGEN3_VERSION="3.4.0"
ZOLTAN_VERSION="3.9.1"
TEMPESTREMAP_VERSION="2.2.x"
HDF5_VERSION="1.14.3"
NETCDF_VERSION="4.9.2"
PNETCDF_VERSION="1.12.3"
METIS_VERSION="5.1.0"
PARMETIS_VERSION="4.0.3"

#-----------------------------------------------------------------------------
# TPL catalog
#-----------------------------------------------------------------------------
# Every TPL the script knows about, in dependency (= build) order. Each one is
# resolved (see resolve_all_tpls) to exactly one of three modes:
#   path  -- use a pre-installed copy at a user-supplied root (flag or env var)
#   build -- download + build it under $TPL_PREFIX/<tpl> ("on demand")
#   off   -- MOAB is configured without it
ALL_TPLS="eigen3 hdf5 pnetcdf netcdf metis parmetis zoltan tempestremap"
# TPLs built on demand when nothing else is said about them depend on the
# profile: a standalone build gets HDF5 (MOAB's native I/O), METIS and Eigen3;
# --profile=e3sm gets the E3SM stack (Eigen3, PnetCDF, Zoltan, TempestRemap;
# HDF5/NetCDF normally come from the machine's modules there). Everything
# else is opt-in. --with-e3sm-tpls / --without-e3sm-tpls add / remove the
# E3SM stack from those defaults; --without-default-tpls builds none.
# pnetcdf, parmetis and zoltan are MPI-only (always off under --serial-build).
STANDALONE_DEFAULT_TPLS="eigen3 hdf5 metis"
E3SM_TPLS="eigen3 pnetcdf zoltan tempestremap"
WITH_E3SM_TPLS="${WITH_E3SM_TPLS:-}"          # yes | no | "" (profile decides)
WITH_DEFAULT_TPLS="${WITH_DEFAULT_TPLS:-yes}"
DOWNLOAD_ALL="${DOWNLOAD_ALL:-no}"
# Shared download cache (pre-seed it to build offline; safe to share between
# concurrent invocations). Defaults to $BUILD_DIR/tpl-archives.
TPL_ARCHIVES_DIR="${TPL_ARCHIVES_DIR:-}"
EXTRA_HDF5_ARGS="${EXTRA_HDF5_ARGS:-}"
EXTRA_NETCDF_ARGS="${EXTRA_NETCDF_ARGS:-}"
EXTRA_PNETCDF_ARGS="${EXTRA_PNETCDF_ARGS:-}"
EXTRA_METIS_ARGS="${EXTRA_METIS_ARGS:-}"
EXTRA_PARMETIS_ARGS="${EXTRA_PARMETIS_ARGS:-}"

# Environment variable stems for each TPL's root. Each stem is looked up as
# <STEM>_PATH, <STEM>_DIR and <STEM>_ROOT; the first non-empty one wins, in
# that order of precedence (*_PATH overrides *_DIR overrides *_ROOT). Besides
# a path, each accepts the keywords download|build (build on demand) and
# no|none|off (disable). A *_DIR that points at a CMake package-config dir
# (e.g. <prefix>/lib/cmake/hdf5) is mapped back to its install prefix.
tpl_env_stems() {
    case "$1" in
        eigen3)       printf '%s' "EIGEN EIGEN3" ;;
        hdf5)         printf '%s' "HDF5" ;;
        netcdf)       printf '%s' "NETCDF NETCDF_C" ;;     # NETCDF_C_PATH is CIME's name
        pnetcdf)      printf '%s' "PNETCDF" ;;
        metis)        printf '%s' "METIS" ;;
        parmetis)     printf '%s' "PARMETIS" ;;
        zoltan)       printf '%s' "ZOLTAN" ;;
        tempestremap) printf '%s' "TEMPESTREMAP" ;;
    esac
}
# All env names for a TPL, highest precedence first.
tpl_env_names() {
    local suf stem out=""
    for suf in PATH DIR ROOT; do
        for stem in $(tpl_env_stems "$1"); do out="$out ${stem}_${suf}"; done
    done
    [[ "$1" == "netcdf" ]] && out="$out NETCDFROOT"   # legacy spelling, lowest precedence
    printf '%s' "${out# }"
}
# The canonical (documented) name, e.g. HDF5_ROOT.
tpl_env_canonical() { printf '%s_ROOT' "$(tpl_env_stems "$1" | awk '{print $1}')"; }
# TPLs that require MPI (forced off under --serial-build)
# Script-managed install location of a TPL built on demand.
tpl_install_dir()  { printf '%s/%s' "$TPL_PREFIX" "$1"; }
tpl_needs_mpi() {
    case "$1" in pnetcdf|parmetis|zoltan) return 0 ;; esac
    return 1
}
tpl_version() {
    case "$1" in
        eigen3) printf '%s' "$EIGEN3_VERSION" ;;   hdf5)     printf '%s' "$HDF5_VERSION" ;;
        netcdf) printf '%s' "$NETCDF_VERSION" ;;   pnetcdf)  printf '%s' "$PNETCDF_VERSION" ;;
        metis)  printf '%s' "$METIS_VERSION" ;;    parmetis) printf '%s' "$PARMETIS_VERSION" ;;
        zoltan) printf '%s' "$ZOLTAN_VERSION" ;;   tempestremap) printf '%s' "$TEMPESTREMAP_VERSION" ;;
    esac
}
tpl_display_name() {
    case "$1" in
        eigen3) printf 'Eigen3' ;; hdf5) printf 'HDF5' ;; netcdf) printf 'NetCDF-C' ;;
        pnetcdf) printf 'PnetCDF' ;; metis) printf 'METIS' ;; parmetis) printf 'ParMETIS' ;;
        zoltan) printf 'Zoltan' ;; tempestremap) printf 'TempestRemap' ;;
    esac
}
# Canonicalize a requested value: prints path|download|no|yes|"" (unset).
_normalize_tpl_request() {
    local v="$1"
    case "$v" in
        "")                                         printf '' ;;
        download|DOWNLOAD|build|BUILD|Download)     printf 'download' ;;
        no|NO|No|none|NONE|off|OFF|disable|false)   printf 'no' ;;
        yes|YES|Yes|on|ON|enable|true)              printf 'yes' ;;
        auto|AUTO|Auto)                             printf '' ;;
        *)                                          printf '%s' "$v" ;;
    esac
}
for _t in $ALL_TPLS; do printf -v "TPLREQ_$_t" '%s' ""; done; unset _t
# Map user-facing TPL spellings to canonical catalog names.
_canonical_tpl_name() {
    case "$1" in
        eigen|eigen3)                       printf 'eigen3' ;;
        hdf5)                               printf 'hdf5' ;;
        netcdf|netcdf-c|netcdf_c)           printf 'netcdf' ;;
        pnetcdf|parallel-netcdf|pnetcdf-c)  printf 'pnetcdf' ;;
        metis)                              printf 'metis' ;;
        parmetis)                           printf 'parmetis' ;;
        zoltan)                             printf 'zoltan' ;;
        tempestremap|tempest|tempest-remap) printf 'tempestremap' ;;
        *)                                  printf '' ;;
    esac
}
# _set_tpl_request <tpl-spelling> <value> <original-flag>
_set_tpl_request() {
    local t; t="$(_canonical_tpl_name "$1")"
    [[ -n "$t" ]] || die "unknown option: $3 (unknown TPL '$1'; known: $ALL_TPLS)" 1
    local v="$2"
    if [[ -z "$v" ]]; then
        # e.g. --hdf5-root=$HDF5_ROOT with HDF5_ROOT unset in the caller's shell
        warn "$3: empty value ignored (pass a path, 'download', or 'no')"
        return 0
    fi
    # Relative paths are resolved against the invocation directory so they
    # stay valid after the script cd's into build directories.
    case "$v" in
        download|DOWNLOAD|build|BUILD|Download|no|NO|No|none|NONE|off|OFF|disable|false|yes|YES|Yes|on|ON|enable|true|auto|AUTO|Auto|/*) ;;
        "~")   v="$HOME" ;;
        "~/"*) v="$HOME/${v#\~/}" ;;
        *)     v="$PWD/$v" ;;
    esac
    printf -v "TPLREQ_$t" '%s' "$(_normalize_tpl_request "$v")"
}

#-----------------------------------------------------------------------------
# Machine database
#-----------------------------------------------------------------------------
# Per-machine entries are pure metadata (no hardcoded TPL paths) so the script
# stays maintainable across path migrations and avoids leaking site-specific
# layouts. Under --profile=e3sm the machine name and compiler drive E3SM's
# CIME-based environment resolution; under --profile=standalone the metadata
# is informational only -- the script reports the detected machine in the
# orchestration banner and prints a module-load hint, but loads nothing.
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

# Effective TPL prefix before the TPL_PREFIX recompute below (which runs
# after machine resolution): if --prefix changed but --tpl-prefix didn't,
# TPL_PREFIX still holds the $HOME/install/MOAB default -- mirror it here.
_effective_tpl_prefix() {
    if [[ "$TPL_PREFIX" == "$HOME/install/MOAB/tpls" && "$PREFIX_PATH" != "$HOME/install/MOAB" ]]; then
        printf '%s/tpls' "$PREFIX_PATH"
    else
        printf '%s' "$TPL_PREFIX"
    fi
}

# Where a fetched config_machines.xml is cached.
_cime_xml_cache_path() {
    printf '%s/.e3sm-cache/config_machines.xml' "$(_effective_tpl_prefix)"
}

# The config_machines.xml to consult, in order: an already-resolved file
# (_ensure_cime_xml), --e3sm-xml/$E3SM_XML as a file, $E3SM_ROOT's copy,
# the fetched cache. Falls back to the $E3SM_ROOT path (which may not
# exist) so error messages name the expected location.
_cime_xml_path() {
    if [[ -n "${CIME_XML_FILE:-}" ]]; then
        printf '%s' "$CIME_XML_FILE"
    elif [[ -n "${E3SM_XML:-}" && -f "$E3SM_XML" ]]; then
        printf '%s' "$E3SM_XML"
    elif [[ -n "${E3SM_ROOT:-}" && -f "${E3SM_ROOT}/cime_config/machines/config_machines.xml" ]]; then
        printf '%s' "${E3SM_ROOT}/cime_config/machines/config_machines.xml"
    elif [[ -f "$(_cime_xml_cache_path)" ]]; then
        printf '%s' "$(_cime_xml_cache_path)"
    else
        printf '%s' "${E3SM_ROOT:-}/cime_config/machines/config_machines.xml"
    fi
}

# Fetch a config_machines.xml URL into the cache. Returns 0 on success
# (and sets CIME_XML_FILE), 1 otherwise -- callers treat failure as
# "no XML available" and fall back to generic/OS detection, never fatal.
_fetch_cime_xml() {
    local url="$1" dest lc; dest="$(_cime_xml_cache_path)"
    mkdir -p "$(dirname "$dest")" 2>/dev/null || return 1
    lc="$(mktemp -t cime_xml.XXXXXX 2>/dev/null || printf '%s/.tmp.$$' "$dest")"
    if command -v curl >/dev/null 2>&1; then
        curl -fsSL --connect-timeout 10 --max-time 60 -o "$lc" "$url" 2>/dev/null || { rm -f "$lc"; return 1; }
    elif command -v wget >/dev/null 2>&1; then
        wget -q -T 30 -O "$lc" "$url" 2>/dev/null || { rm -f "$lc"; return 1; }
    else
        rm -f "$lc"; return 1
    fi
    if ! grep -q '<machine MACH=' "$lc" 2>/dev/null; then rm -f "$lc"; return 1; fi
    mv "$lc" "$dest" 2>/dev/null || return 1
    CIME_XML_FILE="$dest"
    return 0
}

# Resolve CIME_XML_FILE from, in order: $E3SM_ROOT's copy, --e3sm-xml as a
# file or URL, the fetched cache, or a fresh fetch of E3SM's
# config_machines.xml from GitHub. Only the matching/generic fallbacks in
# apply_machine_defaults call this -- a curated machine never needs the
# XML at this stage. Fetching is skipped when MOAB_NO_E3SM_XML_FETCH=yes
# or --skip-query-machine-env is given (offline), and any failure is
# non-fatal. Must run in the main shell (not $(...)) so CIME_XML_FILE sticks.
E3SM_CONFIG_MACHINES_URL="${E3SM_CONFIG_MACHINES_URL:-https://raw.githubusercontent.com/E3SM-Project/E3SM/master/cime_config/machines/config_machines.xml}"
_ensure_cime_xml() {
    [[ -n "${CIME_XML_FILE:-}" && -f "$CIME_XML_FILE" ]] && return 0
    if [[ -n "${E3SM_ROOT:-}" && -f "${E3SM_ROOT}/cime_config/machines/config_machines.xml" ]]; then
        CIME_XML_FILE="${E3SM_ROOT}/cime_config/machines/config_machines.xml"; return 0
    fi
    if [[ -n "${E3SM_XML:-}" ]]; then
        case "$E3SM_XML" in
            *://*) _fetch_cime_xml "$E3SM_XML" && return 0 ;;
            *) [[ -f "$E3SM_XML" ]] && { CIME_XML_FILE="$E3SM_XML"; return 0; } ;;
        esac
    fi
    if [[ -f "$(_cime_xml_cache_path)" ]]; then
        CIME_XML_FILE="$(_cime_xml_cache_path)"; return 0
    fi
    if [[ "$PROFILE" == "e3sm" && "${MOAB_NO_E3SM_XML_FETCH:-no}" != "yes" \
       && "${SKIP_QUERY_MACHINE_ENV:-no}" != "yes" ]]; then
        log "No local config_machines.xml found; fetching E3SM's from GitHub -> $(_cime_xml_cache_path)"
        _fetch_cime_xml "$E3SM_CONFIG_MACHINES_URL" && return 0
        warn "could not fetch config_machines.xml (offline?); continuing without it (generic/OS machine detection + local TPL probing)"
    fi
    # Always 0: callers run this in the main flow under `set -e` and check
    # availability via `[[ -f "$(_cime_xml_path)" ]]` instead.
    return 0
}

# Identify this host in config_machines.xml and print the MACH name:
#   1. $MACH (if set and present in the XML)
#   2. hostname (full or short) == MACH, case-insensitive
#   3. a machine's <NODENAME_REGEX>, with CIME's rules: "$ENV{VAR}:value"
#      matches when $VAR == value; otherwise a regex matched at the start
#      of the full or short hostname
#   4. OS fallback: the unique <OS>$this_os</OS> entry (Darwin -> mac),
#      or linux-generic on Linux
# If no XML is available, step 4's hardcoded equivalents apply
# (Darwin -> mac, Linux -> linux-generic; both are real CIME entries --
# see install/E3SM-MACHINES.md). Prints nothing if nothing matches.
_detect_machine_from_cime_xml() {
    local xml host short osname
    xml="$(_cime_xml_path)"
    host="$(_hn)"; short="${host%%.*}"
    osname="$(uname -s 2>/dev/null || true)"
    if [[ -n "${MACH:-}" && -f "$xml" ]] && _e3sm_machine_exists "$MACH"; then
        printf '%s' "$MACH"; return 0
    fi
    if [[ -f "$xml" ]] && command -v python3 >/dev/null 2>&1; then
        local found
        found="$(python3 - "$xml" "$host" "$short" "$osname" 2>/dev/null <<'PYEOF'
import os, re, sys
import xml.etree.ElementTree as ET
xml_path, host, short, osname = sys.argv[1:5]
try:
    root = ET.parse(xml_path).getroot()
except Exception:
    sys.exit(0)
machines = [m for m in root.iter("machine") if m.get("MACH")]
for m in machines:
    if m.get("MACH").lower() in (host.lower(), short.lower()):
        print(m.get("MACH")); sys.exit(0)
# Same rules as CIME's Machines._probe_machine_name_one_guess_v2 (CIME/XML/
# machines.py): "$ENV{VAR}:value" matches when $VAR equals value (unset VAR:
# no match); anything else is a regex matched (re.match) against the host.
env_ref = re.compile(r"\$ENV\{([^}]*)\}")
subjects = [host, short]
for m in machines:
    pat = (m.findtext("NODENAME_REGEX") or "").strip()
    if not pat:
        continue
    if pat.startswith("$ENV"):
        unresolved = [v for v in env_ref.findall(pat) if v not in os.environ]
        if unresolved:
            continue
        val = env_ref.sub(lambda e: os.environ[e.group(1)], pat)
        if val.count(":") == 1:
            got, want = val.split(":")
            if got == want:
                print(m.get("MACH")); sys.exit(0)
        continue
    try:
        if any(re.match(pat, s) for s in subjects):
            print(m.get("MACH")); sys.exit(0)
    except re.error:
        continue
if osname == "Linux":
    for m in machines:
        if m.get("MACH") == "linux-generic":
            print(m.get("MACH")); sys.exit(0)
os_matches = [m.get("MACH") for m in machines
              if (m.findtext("OS") or "").strip() == osname]
if len(os_matches) == 1:
    print(os_matches[0])
PYEOF
)"
        if [[ -n "$found" ]]; then printf '%s' "$found"; return 0; fi
    fi
    case "$osname" in
        Darwin) printf 'mac' ;;
        Linux)  printf 'linux-generic' ;;
    esac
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

# Synthesize meta for a generic/OS-matched machine (mac, linux-generic)
# when no config_machines.xml is available to read it from. Both entries
# declare a single 'gnu' compiler in E3SM.
synthesize_generic_machine_meta() {
    local name="$1"
    reset_machine_meta
    MACHINE_META_E3SM_NAME="$name"
    MACHINE_META_DEFAULT_COMPILER="gnu"
    MACHINE_META_SUPPORTED_COMPILERS="gnu"
    MACHINE_META_LAST_VALIDATED="auto-discovered"
    MACHINE_META_NOTES="Generic CIME entry '$name' (no <modules> block in config_machines.xml): the e3sm profile has no modules/env to load here, so install-moab.sh falls back to reusing this host's local TPLs (PATH tools, Homebrew, /opt, /usr/local) and building the rest on demand."
}

# True if $1's config_machines.xml entry carries no <modules> block at
# all (mac, linux-generic, WSL2-style entries): the e3sm env tier would
# load nothing, so the local-TPL fallback applies. Without a readable
# XML, the known module-less generic names count as generic.
_e3sm_machine_is_generic() {
    local name="$1" xml
    case "$name" in
        mac|linux-generic|WSL2) return 0 ;;
    esac
    xml="$(_cime_xml_path)"
    [[ -f "$xml" ]] || return 1
    command -v python3 >/dev/null 2>&1 || return 1
    python3 - "$xml" "$name" >/dev/null 2>&1 <<'PYEOF'
import sys
import xml.etree.ElementTree as ET
try:
    root = ET.parse(sys.argv[1]).getroot()
except Exception:
    sys.exit(1)
for m in root.iter("machine"):
    if m.get("MACH") == sys.argv[2]:
        sys.exit(0 if not m.findall("./module_system/modules") else 1)
sys.exit(1)
PYEOF
}

# Print (always-visible warnings) why the plain e3sm-env path is being
# skipped and what explicit command to run instead. $1 = matched machine
# name (may be empty), $2 = one-line reason.
_suggest_e3sm_fallback_config() {
    local matched="$1" reason="$2" host osname suggested xmlsrc=""
    host="$(_hn)"; osname="$(uname -s 2>/dev/null || true)"
    suggested="${matched:-}"
    if [[ -z "$suggested" ]]; then
        case "$osname" in
            Darwin) suggested="mac" ;;
            Linux)  suggested="linux-generic" ;;
            *)      suggested="NAME" ;;
        esac
    fi
    if [[ -f "$(_cime_xml_path)" ]]; then xmlsrc="$(_cime_xml_path)"; else xmlsrc="(no local/fetched config_machines.xml)"; fi
    warn "--profile=e3sm: $reason"
    warn "  host: $host ($(uname -s 2>/dev/null || echo '?')/$(uname -m 2>/dev/null || echo '?')); E3SM config_machines.xml: $xmlsrc"
    if [[ -n "$matched" ]]; then
        warn "  matched E3SM entry '$matched' (compiler: ${COMPILER_FAMILY:-$MACHINE_META_DEFAULT_COMPILER}), which has no <modules> block -- there is no CIME environment to load on this host"
    else
        warn "  no curated or config_machines.xml entry matched this host"
    fi
    warn "  falling back to a standalone-equivalent build: probing this host for reusable local TPLs (nc-config/h5cc/mpicc on PATH, Homebrew, /opt, /usr/local) and building the rest on demand"
    warn "  suggested explicit configuration:"
    warn "    install-moab.sh --profile=e3sm --machine=$suggested:${COMPILER_FAMILY:-gnu} --yes [options]   # $suggested: no CIME modules; local-TPL fallback as below"
    warn "    install-moab.sh --profile=standalone [options]                                  # trust your loaded environment, no E3SM machinery"
    warn "  pin any TPL the probe should not reuse with --<tpl>-root=PATH (e.g. --hdf5-root=${HDF5_ROOT:-PATH}); see --list-machines for all entries"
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

Builds MOAB and (on demand) its third-party libraries (TPLs). Each TPL is
either taken from a pre-installed root you point at, built from source under
\$TPL_PREFIX/<tpl>, or left out -- and then handed to MOAB explicitly, so MOAB
can be driven via either CMake or autotools against exactly the same stack.

MOAB build system (both drive the same TPL stack):
  --build-system=cmake|autotools, or --cmake / --autotools   [default: cmake]
                (autotools is deprecated and will be removed after MOAB 5.7)

Third-party libraries:
  TPL           env var stem(s)      built by default with profile
                                     standalone       e3sm
  ------------  -------------------  ---------------  ---------------
  eigen3        EIGEN, EIGEN3        yes              yes
  hdf5          HDF5                 yes              no (from modules)
  netcdf        NETCDF, NETCDF_C     no               no (from modules)
  pnetcdf       PNETCDF              no               yes  (MPI only)
  metis         METIS                yes              no
  parmetis      PARMETIS             no               no   (MPI only)
  zoltan        ZOLTAN               no               yes  (MPI only)
  tempestremap  TEMPESTREMAP         no               yes
  "yes" means: built on demand unless a root is given or it is disabled;
  "no" means: left out unless a root is given or it is requested.
  Each stem is read as <STEM>_PATH, <STEM>_DIR, <STEM>_ROOT: *_PATH overrides
  *_DIR overrides *_ROOT (e.g. HDF5_PATH > HDF5_DIR > HDF5_ROOT; NETCDFROOT
  is also accepted, last). A *_DIR pointing at a CMake config dir such as
  <prefix>/lib/cmake/hdf5 is mapped back to <prefix>.

  Per-TPL flags (<tpl> as above; also eigen, netcdf-c, parallel-netcdf):
    --<tpl>-root=PATH         use the pre-installed copy at PATH
    --with-<tpl>=PATH         same
    --download-<tpl>          build it on demand (also: --with-<tpl>=download,
                              or <TPL>_ROOT=download in the environment)
    --without-<tpl>           leave it out (also: --with-<tpl>=no, <TPL>_ROOT=no)
    --with-<tpl>              enable: use the env-var root if set, else build
    --download-all            build every TPL that has no root given and is
                              not disabled (MPI-only TPLs are skipped under
                              --serial-build)
    --with-e3sm-tpls          also build the E3SM stack (eigen3, pnetcdf,
                              zoltan, tempestremap) by default (standalone)
    --without-e3sm-tpls       don't build the E3SM stack by default
    --without-default-tpls    build no TPL by default (bare MOAB, plus any
                              roots / --download-* given explicitly)
  Precedence: command-line flag > your environment > --profile=e3sm values
  > default. A root that equals the script's own \$TPL_PREFIX/<tpl> stays
  script-managed (rebuilt when its configuration changes).

  Dependencies are resolved automatically:
    * tempestremap needs eigen3 (built if not given; error if disabled)
    * netcdf needs hdf5: a NetCDF build also builds HDF5 unless a root is given;
      a pre-installed NetCDF needs HDF5_ROOT, or one derivable from nc-config
    * parmetis needs metis: a ParMETIS build installs its bundled METIS
    * zoltan is built against ParMETIS when ParMETIS is enabled
    * tempestremap is built with NetCDF/HDF5 I/O when NetCDF is enabled
  Pre-installed roots are validated (headers present; HDF5/NetCDF-C must be
  parallel builds -- or serial ones under --serial-build -- as reported by
  libhdf5.settings / nc-config or netcdf_meta.h). Script-built TPLs carry a fingerprint
  (version, compilers, serial/parallel, shared/static, --extra-<tpl>, and the
  TPLs they link against); any change triggers a clean rebuild of that TPL,
  everything that depends on it, and MOAB.

  On-demand versions: Eigen3 $EIGEN3_VERSION, HDF5 $HDF5_VERSION, NetCDF-C $NETCDF_VERSION,
  PnetCDF $PNETCDF_VERSION, METIS $METIS_VERSION, ParMETIS $PARMETIS_VERSION, Zoltan $ZOLTAN_VERSION,
  TempestRemap master. Building METIS/ParMETIS needs cmake on PATH.

  --serial-build    Build MOAB without MPI, with plain (non-MPI) compilers.
                    MPI_ROOT is ignored, PnetCDF/ParMETIS/Zoltan are skipped
                    (with a warning if requested), and HDF5/NetCDF-C (given or
                    built) are serial builds.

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
  --autotools, --cmake  Shortcuts for --build-system=autotools|cmake
  --mpi-root=PATH       MPI root
  --<tpl>-root=PATH, --with-<tpl>=..., --download-<tpl>, --without-<tpl>,
  --download-all, --with-e3sm-tpls, --without-e3sm-tpls, --without-default-tpls
                        TPL selection (see "Third-party libraries" above)
  --tpl-archives-dir=PATH
                        Download cache for TPL tarballs [\$BUILD_DIR/tpl-archives].
                        Pre-seed it to build offline; safe to share between
                        concurrent runs. (env: TPL_ARCHIVES_DIR)
  --serial-build        Build without MPI (see above)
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
  --print-plan          Print the resolved plan (machine, compilers, every
                        TPL's mode/root/source) as tab-separated lines, for
                        tools such as suggest_configuration.sh. Implies --dry-run.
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
  --use-query-machine-env
                        Under --profile=e3sm, opt in to the lazily-fetched
                        vijaysm/e3sm-machine-env query_machine_env tool
                        (falls back to the default path if it fails). The
                        default is the bundled scripts/e3sm_env.py reading
                        E3SM's config_machines.xml, fetched from GitHub
                        (raw.githubusercontent.com) unless --e3sm-root or
                        --e3sm-xml supplies a local copy.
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
                        LMOD_SYSTEM_NAME; failing a curated match it looks
                        the host up in E3SM's config_machines.xml (MACH,
                        <NODENAME_REGEX>, then the generic <OS> entry:
                        mac on Darwin, linux-generic on Linux). A matched
                        entry with no <modules> block (mac, linux-generic)
                        has no CIME modules to load: the script prints a
                        suggested explicit configuration, applies the
                        entry's <environment_variables> (if any), and
                        probes this host for the remaining TPLs (PATH
                        config tools, Homebrew, /opt, /usr/local) plus
                        on-demand builds. Pass --list-machines to see all
                        entries. Shortcut: --machine=NAME:COMPILER (e.g.
                        perlmutter:intel) is equivalent to --machine=NAME
                        --compiler=COMPILER.
  --e3sm-xml=PATH|URL   config_machines.xml directly (with --profile=e3sm):
                        a local file, or a URL to fetch once and cache
                        under \$TPL_PREFIX/.e3sm-cache. Used when no
                        --e3sm-root checkout is available; otherwise the
                        XML is taken from \$E3SM_ROOT, then the cache, then
                        fetched from the E3SM GitHub repo (e3sm profile
                        only; set MOAB_NO_E3SM_XML_FETCH=yes to disable).
  --compiler=NAME       Compiler family on the chosen machine (gnu, intel, cray,
                        nvidia, aocc, ...). Defaults to the machine entry's
                        default_compiler. Used by --profile=e3sm; informational otherwise.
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
  --extra-hdf5=ARGS, --extra-netcdf=ARGS, --extra-pnetcdf=ARGS
                        Extra args appended to that TPL's configure (verbatim)
  --extra-metis=ARGS, --extra-parmetis=ARGS
                        Extra args appended to that TPL's cmake command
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
  * TPLs whose install marker exists AND whose fingerprint matches are skipped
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
  EXTRA_{HDF5,NETCDF,PNETCDF,METIS,PARMETIS}_ARGS="..."  Same as --extra-<tpl>
  TPL_ARCHIVES_DIR=PATH                       Same as --tpl-archives-dir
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
_VALUE_FLAGS_RE='^(--prefix|--tpl-prefix|--build-dir|--src-dir|--moab-repo|--moab-branch|--jobs|--build-system|--mpi-root|--hdf5-root|--netcdf-root|--pnetcdf-root|--eigen-root|--eigen3-root|--zoltan-root|--tempestremap-root|--metis-root|--parmetis-root|--tpl-archives-dir|--cc|--cxx|--fc|--f77|--extra|--extra-zoltan|--extra-tempestremap|--extra-hdf5|--extra-netcdf|--extra-pnetcdf|--extra-metis|--extra-parmetis|--blaslapack-root|--cppflags|--cxxflags|--machine|--compiler|--profile|--e3sm-root|--e3sm-xml)$'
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
        --autotools)       BUILD_SYSTEM=autotools ;;
        --cmake)           BUILD_SYSTEM=cmake ;;
        --mpi-root=*)      MPI_ROOT="${1#*=}" ;;
        # Per-TPL selection. Last flag for a given TPL wins.
        #   --<tpl>-root=PATH          use a pre-installed copy
        #   --with-<tpl>=PATH|download|no
        #   --with-<tpl>               enable (use env root if any, else build)
        #   --download-<tpl>           build on demand under $TPL_PREFIX
        #   --without-<tpl>            disable
        # <tpl> accepts eigen/eigen3, netcdf/netcdf-c, pnetcdf/parallel-netcdf.
        --hdf5-root=*|--netcdf-root=*|--pnetcdf-root=*|--eigen-root=*|--eigen3-root=*|--zoltan-root=*|--tempestremap-root=*|--metis-root=*|--parmetis-root=*)
            _t="${1%%-root=*}"; _t="${_t#--}"
            _set_tpl_request "$_t" "${1#*=}" "$1" ;;
        # (before the generic --with-<tpl> / --without-<tpl> patterns)
        --with-e3sm-tpls)  WITH_E3SM_TPLS=yes ;;
        --without-default-tpls|--no-default-tpls) WITH_DEFAULT_TPLS=no ;;
        --with-*=*)
            _t="${1%%=*}"; _t="${_t#--with-}"
            _set_tpl_request "$_t" "${1#*=}" "$1" ;;
        --with-*)
            _set_tpl_request "${1#--with-}" yes "$1" ;;
        --without-e3sm-tpls|--no-e3sm-tpls) WITH_E3SM_TPLS=no ;;
        --download-all)    DOWNLOAD_ALL=yes ;;
        --download-*)
            _set_tpl_request "${1#--download-}" download "$1" ;;
        --without-*)
            _set_tpl_request "${1#--without-}" no "$1" ;;
        --tpl-archives-dir=*) TPL_ARCHIVES_DIR="${1#*=}" ;;
        --extra-hdf5=*)      EXTRA_HDF5_ARGS="${1#*=}" ;;
        --extra-netcdf=*)    EXTRA_NETCDF_ARGS="${1#*=}" ;;
        --extra-pnetcdf=*)   EXTRA_PNETCDF_ARGS="${1#*=}" ;;
        --extra-metis=*)     EXTRA_METIS_ARGS="${1#*=}" ;;
        --extra-parmetis=*)  EXTRA_PARMETIS_ARGS="${1#*=}" ;;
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
        --use-query-machine-env)  USE_QUERY_MACHINE_ENV=yes ;;
        --serial-build)    SERIAL_BUILD=yes ;;
        --no-tail)         TAIL_LOGS=no ;;
        --verbose|-v)      VERBOSE=yes ;;
        --dry-run)         DRY_RUN=yes ;;
        --print)           PRINT_MODE=yes; DRY_RUN=yes ;;
        --print-spack-spec) PRINT_SPACK_SPEC=yes; DRY_RUN=yes ;;
        --print-plan)      PRINT_PLAN=yes; DRY_RUN=yes ;;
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
        --e3sm-xml=*)            E3SM_XML="${1#*=}" ;;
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
    if [[ -z "$detected" ]]; then
        # No curated match: --machine=auto falls through to config_machines.xml
        # (local copy only here -- listing machines never fetches).
        local auto_cime; auto_cime="$(_detect_machine_from_cime_xml)"
        if [[ -n "$auto_cime" ]]; then
            printf '  --machine=auto on this host matches no curated entry; it resolves via config_machines.xml to %s\n' "$auto_cime"
            if _e3sm_machine_is_generic "$auto_cime"; then
                printf '    (%s has no <modules> block: --profile=e3sm falls back to local TPL probing + on-demand builds)\n' "$auto_cime"
            fi
            printf '\n'
        fi
    fi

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
#   --machine=auto       -> detect_machine (matches first registered match() that returns 0);
#                           failing that, matched against E3SM's
#                           config_machines.xml (MACH, <NODENAME_REGEX>, then
#                           the generic <OS> entry -- mac on Darwin,
#                           linux-generic on Linux)
#   <unset>              -> same as auto
# After resolution, the chosen machine's meta() is invoked, populating
# MACHINE_META_* globals. --compiler=NAME, if not passed, defaults to
# MACHINE_META_DEFAULT_COMPILER. The compiler family drives E3SM CIME env
# resolution under --profile=e3sm and is informational otherwise.
#
# A resolved CIME entry with no <modules> block (mac, linux-generic, ...)
# has no environment for the e3sm tier to load: instead of dying, the
# script prints a suggested explicit configuration and sets
# E3SM_LOCAL_FALLBACK=yes (local-TPL probing + on-demand builds).
# --machine=auto only: host detection cannot tell CPU from GPU partitions
# that share login nodes (pm-cpu / pm-gpu, muller-*, alvarez-*). If the user
# asked for a *gpu compiler (gnugpu, intelgpu, nvidiagpu, ...) and the
# detected CIME machine (curated or found in config_machines.xml) is a "-cpu"
# one, switch to its "-gpu" sibling when E3SM's config_machines.xml has it.
_auto_route_gpu_sibling() {
    [[ "$PROFILE" == "e3sm" && "${COMPILER_FAMILY:-}" == *gpu \
       && "${MACHINE_META_E3SM_NAME:-}" == *-cpu ]] || return 0
    local gpu_sibling="${MACHINE_META_E3SM_NAME%-cpu}-gpu"
    _ensure_cime_xml
    if _e3sm_machine_exists "$gpu_sibling"; then
        log "--machine=auto resolved to $MACHINE_META_E3SM_NAME but --compiler=$COMPILER_FAMILY is a GPU compiler; using $gpu_sibling"
        MACHINE_NAME="$gpu_sibling"
        synthesize_cime_machine_meta "$MACHINE_NAME"
    fi
}

apply_machine_defaults() {
    local requested="${MACHINE_NAME:-auto}"
    local resolved=""

    if [[ "$requested" == "auto" || -z "$requested" ]]; then
        resolved="$(detect_machine)"
        if [[ -z "$resolved" ]]; then
            # No curated match. Look the host up in config_machines.xml
            # ($E3SM_ROOT's copy, --e3sm-xml, the fetch cache, or a fresh
            # fetch for the e3sm profile); the generic OS entry
            # (mac/linux-generic) always matches when nothing else does.
            [[ "$PROFILE" == "e3sm" ]] && _ensure_cime_xml
            resolved="$(_detect_machine_from_cime_xml)"
            if [[ -z "$resolved" ]]; then
                # Nothing matched at all (exotic OS/host). Standalone
                # carries on machine-less as before; e3sm falls back to
                # local-TPL probing with a suggested configuration
                # instead of dying.
                MACHINE_NAME=""
                if [[ "$PROFILE" == "e3sm" ]]; then
                    E3SM_LOCAL_FALLBACK=yes
                    _suggest_e3sm_fallback_config "" "--machine=auto matched no curated machine and no config_machines.xml entry"
                fi
                return 0
            fi
            MACHINE_NAME="$resolved"
            if _e3sm_machine_exists "$MACHINE_NAME"; then
                log "Machine '$MACHINE_NAME' not in install-moab.sh's curated registry,"
                log "  but auto-detected in $(_cime_xml_path) -- using as-is."
                synthesize_cime_machine_meta "$MACHINE_NAME"
            else
                synthesize_generic_machine_meta "$MACHINE_NAME"
            fi
            _auto_route_gpu_sibling
            if [[ "$PROFILE" == "e3sm" ]] && _e3sm_machine_is_generic "$MACHINE_NAME"; then
                E3SM_LOCAL_FALLBACK=yes
                _suggest_e3sm_fallback_config "$MACHINE_NAME" "--machine=auto matched no curated machine"
            fi
            # Fall through to compiler defaulting/validation below.
        else
            MACHINE_NAME="$resolved"
            reset_machine_meta
            "machine_${MACHINE_NAME}_meta"
            _auto_route_gpu_sibling
        fi
    else
        MACHINE_NAME="$requested"

        # Resolve metadata. Three paths:
        #   1. Curated entry in MACHINE_REGISTRY -- use the hand-tuned meta()
        #   2. Not curated, but exists in the resolved CIME XML
        #      ($E3SM_ROOT / --e3sm-xml / fetched cache) -- synthesize
        #   3. Neither -- error with a hint about --list-machines and CIME
        #      (path 2's validation is what makes an explicit typo fail
        #      cleanly; without any XML at all, an e3sm name is passed
        #      through to query_machine_env, which validates it itself)
        if is_known_machine "$MACHINE_NAME"; then
            reset_machine_meta
            "machine_${MACHINE_NAME}_meta"
        elif [[ "$PROFILE" == "e3sm" ]]; then
            _ensure_cime_xml
            if _e3sm_machine_exists "$MACHINE_NAME"; then
                log "Machine '$MACHINE_NAME' not in install-moab.sh's curated registry,"
                log "  but found in $(_cime_xml_path) -- using as-is."
                synthesize_cime_machine_meta "$MACHINE_NAME"
            elif [[ -f "$(_cime_xml_path)" ]]; then
                local hint="try --list-machines"
                if [[ -n "${E3SM_ROOT:-}" ]]; then
                    hint="$hint --e3sm-root=$E3SM_ROOT  (shows all CIME-known machines)"
                else
                    hint="$hint, or pass --e3sm-xml=PATH|URL / --e3sm-root=PATH to allow any machine from E3SM's config_machines.xml"
                fi
                die "unknown machine: $MACHINE_NAME ($hint)" 1
            else
                log "Machine '$MACHINE_NAME' not in install-moab.sh's curated registry."
                log "  No config_machines.xml available to check locally -- passing"
                log "  it through to query_machine_env, which self-bootstraps E3SM's"
                log "  config_machines.xml and will validate it (or fail clearly if"
                log "  the name is wrong)."
                synthesize_cime_machine_meta "$MACHINE_NAME"
            fi
        else
            local hint="try --list-machines"
            if [[ -n "${E3SM_ROOT:-}" ]]; then
                hint="$hint --e3sm-root=$E3SM_ROOT  (shows all CIME-known machines)"
            else
                hint="$hint, or pass --e3sm-root=PATH to allow any machine from E3SM's config_machines.xml"
            fi
            die "unknown machine: $MACHINE_NAME ($hint)" 1
        fi

        if [[ "$PROFILE" == "e3sm" ]] && _e3sm_machine_is_generic "$MACHINE_NAME"; then
            E3SM_LOCAL_FALLBACK=yes
            _suggest_e3sm_fallback_config "$MACHINE_NAME" "--machine=$MACHINE_NAME is a generic CIME entry"
        fi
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
# --profile=standalone  (default) Trust whatever environment the user already
#                       has loaded. No CIME interaction; suitable for MOAB
#                       downstream users who don't have an E3SM checkout.
# --profile=e3sm        Source modules + env vars from
#                       $E3SM_ROOT/cime_config/machines/config_machines.xml
#                       for the resolved machine + compiler. Requires that
#                       --e3sm-root or $E3SM_ROOT be set, and that
#                       MACHINE_META_E3SM_NAME is non-empty for the chosen
#                       machine entry.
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
    # Likewise cray-netcdf-hdf5parallel / cray-parallel-netcdf.
    if [[ -z "${NETCDF_C_PATH:-}" && -n "${CRAY_NETCDF_HDF5PARALLEL_PREFIX:-}" ]]; then
        export NETCDF_C_PATH="$CRAY_NETCDF_HDF5PARALLEL_PREFIX"
    fi
    if [[ -z "${PNETCDF_PATH:-}" && -n "${CRAY_PARALLEL_NETCDF_PREFIX:-}" ]]; then
        export PNETCDF_PATH="$CRAY_PARALLEL_NETCDF_PREFIX"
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
    if [[ "$USE_QUERY_MACHINE_ENV" != "yes" ]]; then
        return 1   # default: bundled e3sm_env.py on config_machines.xml
    fi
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

    # Generic/unmatched machine (--machine=auto on a non-curated host, or
    # an explicit module-less CIME entry like mac/linux-generic): there is
    # no CIME environment to load. The suggestion was already printed in
    # apply_machine_defaults; probe_local_tpls + resolve_all_tpls take it
    # from here (standalone-equivalent: reuse local TPLs, build the rest).
    if [[ "$E3SM_LOCAL_FALLBACK" == "yes" ]]; then
        # A module-less entry can still export <environment_variables>
        # (compilers, TPL roots; e.g. ghci, eddi). Apply those from the
        # bundled resolver when the entry is in the XML we have; local
        # probing then only fills the roots that are still unset.
        local fb_helper fb_env
        fb_helper="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts/e3sm_env.py"
        if [[ -n "${MACHINE_META_E3SM_NAME:-}" && -f "$(_cime_xml_path)" && -f "$fb_helper" ]] \
           && command -v python3 >/dev/null 2>&1 \
           && _e3sm_machine_exists "$MACHINE_META_E3SM_NAME"; then
            fb_env="$(mktemp -t e3sm_env.XXXXXX.sh)"
            if python3 "$fb_helper" --machine="$MACHINE_META_E3SM_NAME" \
                    --compiler="${COMPILER_FAMILY:-$MACHINE_META_DEFAULT_COMPILER}" \
                    --e3sm-xml="$(_cime_xml_path)" > "$fb_env" 2>/dev/null; then
                if grep -q '^export ' "$fb_env"; then
                    log "e3sm profile: applying <environment_variables> of module-less entry $MACHINE_META_E3SM_NAME ($fb_env)"
                    set +e
                    # shellcheck disable=SC1090
                    source "$fb_env" 2>/dev/null
                    set -e
                    adapt_e3sm_env_to_install_moab_vars
                fi
            else
                warn "e3sm profile: could not read <environment_variables> for $MACHINE_META_E3SM_NAME from $(_cime_xml_path); continuing without them"
            fi
        fi
        log "e3sm profile: no CIME modules to load (generic/unmatched machine); local TPL probing + on-demand builds fill the remaining TPL roots"
        return 0
    fi

    # Need a machine entry with a non-empty E3SM_NAME mapping
    if [[ -z "${MACHINE_NAME:-}" ]]; then
        _suggest_e3sm_fallback_config "" "--profile=e3sm needs a machine this script can identify"
        die "--profile=e3sm requires a known machine; see --list-machines, pass --e3sm-root=PATH/--e3sm-xml=PATH|URL, or use --profile=standalone (suggested configuration above)" 2
    fi
    if [[ -z "${MACHINE_META_E3SM_NAME:-}" ]]; then
        die "machine '$MACHINE_NAME' has no E3SM config_machines.xml mapping (MACHINE_META_E3SM_NAME is empty); use --profile=standalone or extend the entry" 2
    fi

    # Default: bundled scripts/e3sm_env.py on config_machines.xml (from
    # --e3sm-root, --e3sm-xml, the cache, or fetched from E3SM's GitHub).
    # --use-query-machine-env opts in to the lazily-fetched query_machine_env
    # tool, which falls back to the bundled helper if it fails.
    _ensure_cime_xml
    local helper helper_kind
    if helper="$(resolve_query_machine_env_tool)" && [[ -n "$helper" ]]; then
        helper_kind="query_machine_env"
    else
        if [[ -z "$E3SM_ROOT" && ! -f "$(_cime_xml_path)" ]]; then
            die "--profile=e3sm needs E3SM's config_machines.xml and could not obtain one (offline, or MOAB_NO_E3SM_XML_FETCH=yes / --skip-query-machine-env set). Pass --e3sm-xml=PATH|URL or --e3sm-root=PATH." 2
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
    # Bundled helper with no checkout: parse the (fetched/cached) XML directly.
    if [[ "$helper_kind" == "e3sm_env.py" && -z "$E3SM_ROOT" ]]; then
        helper_args+=(--e3sm-xml="$(_cime_xml_path)")
    fi

    local tmp_env
    tmp_env="$(mktemp -t e3sm_env.XXXXXX.sh)"
    if ! python3 "$helper" "${helper_args[@]}" \
            > "$tmp_env" 2> >(while IFS= read -r line; do warn "$helper_kind: $line"; done); then
        warn "$helper_kind exited non-zero; see $tmp_env for partial output"
        # The lazily-fetched tool tracks upstream CIME and can break when the
        # two drift apart; the bundled helper only needs an E3SM checkout.
        local bundled; bundled="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts/e3sm_env.py"
        local bundled_src=""
        if [[ -n "$E3SM_ROOT" ]]; then bundled_src="--e3sm-root=$E3SM_ROOT"
        elif [[ -f "$(_cime_xml_path)" ]]; then bundled_src="--e3sm-xml=$(_cime_xml_path)"; fi
        if [[ "$helper_kind" == "query_machine_env" && -n "$bundled_src" && -f "$bundled" ]]; then
            warn "falling back to the bundled scripts/e3sm_env.py (uses ${bundled_src})"
            helper="$bundled"; helper_kind="e3sm_env.py"
            helper_args=(--machine="$MACHINE_META_E3SM_NAME" --compiler="$COMPILER_FAMILY" "$bundled_src")
            python3 "$helper" "${helper_args[@]}" \
                > "$tmp_env" 2> >(while IFS= read -r line; do warn "$helper_kind: $line"; done) \
                || die "failed to derive E3SM environment for $MACHINE_META_E3SM_NAME / $COMPILER_FAMILY (both query_machine_env and e3sm_env.py failed)" 2
        else
            [[ -z "$E3SM_ROOT" ]] && warn "pass --e3sm-root=PATH (an E3SM checkout) to let the script fall back to its bundled scripts/e3sm_env.py"
            die "failed to derive E3SM environment for $MACHINE_META_E3SM_NAME / $COMPILER_FAMILY" 2
        fi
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
            warn "  Continuing with whatever env vars did get exported. TPL roots"
            warn "  the profile failed to provide are built on demand (or pass"
            warn "  --<tpl>-root=PATH); user-supplied roots are still validated."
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
            # --with-blas/--with-lapack are autotools configure options; CMake
            # aborts on them ("Unknown argument --with-lapack=..."), so only
            # pass them to MOAB when it is built with autotools.
            if [[ -z "$EXTRA_MOAB_ARGS" && "$BUILD_SYSTEM" == "autotools" ]]; then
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

# Recompute TPL_PREFIX default if --prefix changed and TPL_PREFIX wasn't set.
# (Done before the e3sm profile, whose query_machine_env cache lives under it.)
if [[ "$TPL_PREFIX" == "$HOME/install/MOAB/tpls" && "$PREFIX_PATH" != "$HOME/install/MOAB" ]]; then
    TPL_PREFIX="$PREFIX_PATH/tpls"
fi

# Snapshot the user's own TPL root env vars before the e3sm profile sources
# CIME's env, so an explicit user setting is not silently clobbered by the
# profile (precedence: CLI flag > user env > e3sm profile > default).
for _t in $ALL_TPLS; do
    for _n in $(tpl_env_names "$_t"); do
        printf -v "_USERENV_$_n" '%s' "${!_n:-}"
    done
done
apply_e3sm_profile
if [[ "$PROFILE" == "e3sm" ]]; then
    for _t in $ALL_TPLS; do
        for _n in $(tpl_env_names "$_t"); do
            _u="_USERENV_$_n"
            if [[ -n "${!_u}" && "${!_n:-}" != "${!_u}" ]]; then
                warn "keeping your $_n=${!_u} (E3SM profile wanted '${!_n:-}'); unset it to use the profile's value"
                printf -v "$_n" '%s' "${!_u}"
            fi
        done
    done
    unset _u
fi
unset _t _n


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
# Make every location absolute: configure scripts reject relative --prefix
# values, and the script cd's into build directories.
_abspath() {
    case "$1" in
        /*)    printf '%s' "$1" ;;
        "~")   printf '%s' "$HOME" ;;
        "~/"*) printf '%s/%s' "$HOME" "${1#\~/}" ;;
        *)     printf '%s/%s' "$PWD" "$1" ;;
    esac
}
PREFIX_PATH="$(_abspath "$PREFIX_PATH")"
TPL_PREFIX="$(_abspath "$TPL_PREFIX")"
BUILD_DIR="$(_abspath "$BUILD_DIR")"
MOAB_SRC_DIR="$(_abspath "$MOAB_SRC_DIR")"
[[ -n "$TPL_ARCHIVES_DIR" ]] && TPL_ARCHIVES_DIR="$(_abspath "$TPL_ARCHIVES_DIR")"
[[ -n "${MPI_ROOT:-}" ]] && MPI_ROOT="$(_abspath "$MPI_ROOT")"
[[ -n "$BLASLAPACK_ROOT" ]] && BLASLAPACK_ROOT="$(_abspath "$BLASLAPACK_ROOT")"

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
    command -v cmake >/dev/null 2>&1 \
        || die "cmake not found on PATH; CMake is the default build system (install CMake >= 3.20 or load a cmake module; --build-system=autotools still works but is deprecated)" 2
else
    warn "the autotools build of MOAB is deprecated and will be removed after MOAB 5.7; prefer the default --build-system=cmake"
fi

if [[ "$SERIAL_BUILD" == "yes" && -n "${MPI_ROOT:-}" ]]; then
    warn "--serial-build given; ignoring MPI_ROOT=$MPI_ROOT (building without MPI)"
    unset MPI_ROOT
fi

# HDF5 / NetCDF-4 are OPTIONAL (off unless a root is given or a download is
# requested). TempestRemap builds library-only (no I/O tools) when NetCDF-4
# isn't available, and is still linkable from MOAB.
#
#   * a user-supplied HDF5 root must be a parallel HDF5 build (or, under
#     --serial-build, a SERIAL HDF5 build -- see validate_hdf5_dependency).
#   * a user-supplied NetCDF-C root requires an HDF5 root too (given, or
#     derived from nc-config), must be NetCDF-4 enabled, and must support
#     parallel I/O (parallel HDF5 and/or PnetCDF) unless --serial-build.
#
# Returns via stdout empty, or prints nothing; status: 0 = confirmed parallel,
# 1 = confirmed serial, 2 = couldn't determine (no settings file found).
_hdf5_parallel_status() {
    local root="$1" f
    for f in "$root/lib/libhdf5.settings" "$root/share/libhdf5.settings" "$root/share/hdf5.settings"; do
        [[ -f "$f" ]] || continue
        # Autotools writes "yes"/"no"; a CMake-built HDF5 (1.14.x) writes "ON"/"OFF".
        if grep -qiE '^[[:space:]]*Parallel HDF5:[[:space:]]*(yes|on|true)([[:space:]]|$)' "$f"; then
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
        # No nc-config (e.g. Debian/Ubuntu's libnetcdf-mpi-dev ships none):
        # netcdf_meta.h records the same build facts as compile-time macros.
        local meta="$root/include/netcdf_meta.h"
        if [[ -f "$meta" ]]; then
            local nc4 par
            nc4="$(sed -n 's/^#define[[:space:]]*NC_HAS_NC4[[:space:]][[:space:]]*\([0-9]\).*/\1/p' "$meta" | head -1)"
            par="$(sed -n 's/^#define[[:space:]]*NC_HAS_PARALLEL[[:space:]][[:space:]]*\([0-9]\).*/\1/p' "$meta" | head -1)"
            [[ "$nc4" == "1" ]] \
                || die "NETCDF_C_PATH=$root was not built with NetCDF-4/HDF5 support (NC_HAS_NC4 != 1 in netcdf_meta.h)" 2
            if [[ "$SERIAL_BUILD" == "yes" ]]; then
                [[ "$par" != "1" ]] \
                    || die "NETCDF_C_PATH=$root supports parallel I/O (NC_HAS_PARALLEL=1 in netcdf_meta.h), but --serial-build was given; point --netcdf-root at a serial NetCDF-C install instead" 2
                ok "NETCDF_C_PATH=$root: confirmed NetCDF-4 support (serial; netcdf_meta.h)"
            else
                [[ "$par" == "1" ]] \
                    || die "NETCDF_C_PATH=$root does not support parallel I/O (NC_HAS_PARALLEL != 1 in netcdf_meta.h); rebuild netcdf-c against parallel HDF5 and/or PnetCDF (or pass --serial-build)" 2
                ok "NETCDF_C_PATH=$root: confirmed NetCDF-4 + parallel I/O support (netcdf_meta.h)"
            fi
            log "  (no nc-config, so it could not be cross-checked against HDF5_ROOT=$hdf5_root)"
            return 0
        fi
        warn "neither nc-config nor include/netcdf_meta.h found for NETCDF_C_PATH=$root"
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

#-----------------------------------------------------------------------------
# TPL resolution: decide, for every TPL in $ALL_TPLS, whether to use a
# pre-installed copy (path), build it on demand (build), or leave it out (off).
#-----------------------------------------------------------------------------
# Per-TPL results (dynamic globals, Bash 3.2-compatible):
#   TPLMODE_<tpl>  off | path | build | bundled (metis provided by parmetis build)
#   TPLROOT_<tpl>  install root (user path, or $TPL_PREFIX/<tpl> when built)
#   TPLSRC_<tpl>   human-readable provenance (flag / $ENVVAR / default / dependency)
tpl_mode() { local v="TPLMODE_$1"; printf '%s' "${!v:-off}"; }
tpl_root() { local v="TPLROOT_$1"; printf '%s' "${!v:-}"; }
tpl_src()  { local v="TPLSRC_$1";  printf '%s' "${!v:-}"; }
tpl_on()   { [[ "$(tpl_mode "$1")" != "off" ]]; }
_set_tpl() { printf -v "TPLMODE_$1" '%s' "$2"; printf -v "TPLROOT_$1" '%s' "$3"; printf -v "TPLSRC_$1" '%s' "$4"; }

# Eigen3 is header-only and roots come in three layouts; print the directory
# that contains Eigen/ (what MOAB's --with-eigen3 / EIGEN3_INCLUDE_DIR want).
eigen3_include_dir() {
    local r; r="$(tpl_root eigen3)"
    if   [[ -f "$r/include/eigen3/Eigen/Dense" ]]; then printf '%s/include/eigen3' "$r"
    elif [[ -f "$r/Eigen/Dense" ]];                then printf '%s' "$r"
    elif [[ -f "$r/include/Eigen/Dense" ]];        then printf '%s/include' "$r"
    else printf '%s/include/eigen3' "$r"   # layout of our own build
    fi
}

# Directory holding Eigen3Config.cmake for the selected Eigen (MOAB's CMake
# build on main uses find_package(Eigen3 CONFIG)). Empty if none found.
eigen3_cmake_dir() {
    local r inc d
    r="$(tpl_root eigen3)"; inc="$(eigen3_include_dir)"
    for d in "$r/share/eigen3/cmake" "$r/lib/cmake/eigen3" "$r/lib64/cmake/eigen3" "$r/share/cmake/eigen3" \
             "${inc%/include/eigen3}/share/eigen3/cmake" "${inc%/eigen3}/../share/eigen3/cmake" \
             "${inc%/include}/share/eigen3/cmake" "${inc%/include}/lib/cmake/eigen3"; do
        [[ -f "$d/Eigen3Config.cmake" ]] && { (cd "$d" && pwd -P); return 0; }
    done
    # A root we will build ourselves gets Eigen's CMake install (see recipe)
    if [[ "$(tpl_mode eigen3)" == "build" ]] && command -v cmake >/dev/null 2>&1; then
        printf '%s/share/eigen3/cmake' "$r"
    fi
    return 0
}

# Header that must exist under a usable root (relative paths; any one wins).
tpl_root_headers() {
    case "$1" in
        eigen3)       printf '%s\n' include/eigen3/Eigen/Dense Eigen/Dense include/Eigen/Dense ;;
        hdf5)         printf '%s\n' include/hdf5.h ;;
        netcdf)       printf '%s\n' include/netcdf.h ;;
        pnetcdf)      printf '%s\n' include/pnetcdf.h ;;
        metis)        printf '%s\n' include/metis.h ;;
        parmetis)     printf '%s\n' include/parmetis.h ;;
        zoltan)       printf '%s\n' include/zoltan.h include/trilinos/zoltan.h ;;
        tempestremap) printf '%s\n' include/TempestRemapAPI.h ;;
    esac
}
tpl_root_looks_valid() {
    local t="$1" r="$2" h
    while IFS= read -r h; do
        [[ -e "$r/$h" ]] && return 0
    done < <(tpl_root_headers "$t")
    return 1
}

# Look up a TPL's root in the environment. Sets _TPL_ENV_VAL / _TPL_ENV_SRC
# (globals; not a $(...) helper so it can warn and set two values at once).
_lookup_tpl_env() {
    local t="$1" n v
    _TPL_ENV_VAL=""; _TPL_ENV_SRC=""
    for n in $(tpl_env_names "$t"); do
        v="${!n:-}"
        [[ -n "$v" ]] || continue
        if [[ -z "$_TPL_ENV_VAL" ]]; then
            _TPL_ENV_VAL="$v"; _TPL_ENV_SRC="\$$n"
        elif [[ "$v" != "$_TPL_ENV_VAL" ]]; then
            warn "$(tpl_display_name "$t"): $_TPL_ENV_SRC=$_TPL_ENV_VAL overrides \$$n=$v (precedence: *_PATH > *_DIR > *_ROOT)"
        fi
    done
}

# Try to find the HDF5 a user-supplied NetCDF-C was built against, from
# nc-config's flags. Prints the root, or nothing.
_derive_hdf5_root_from_nc_config() {
    local nc="$1" ncc="" flags tok d
    [[ -x "$nc/bin/nc-config" ]] && ncc="$nc/bin/nc-config"
    [[ -n "$ncc" ]] || return 0
    flags="$("$ncc" --cflags 2>/dev/null || true) $("$ncc" --libs 2>/dev/null || true) $("$ncc" --static 2>/dev/null || true)"
    for tok in $flags; do
        case "$tok" in
            -I*) d="${tok#-I}"; d="${d%/}"; [[ -f "$d/hdf5.h" ]] && { printf '%s' "${d%/include}"; return 0; } ;;
            -L*) d="${tok#-L}"; d="${d%/}"; [[ -f "${d%/*}/include/hdf5.h" ]] && { printf '%s' "${d%/*}"; return 0; } ;;
        esac
    done
    return 0
}

_tpl_is_explicit() {
    case "$(tpl_src "$1")" in flag*|\$*) return 0 ;; esac
    return 1
}

# The TPLs built on demand by default for this profile and these flags.
default_tpl_set() {
    [[ "$WITH_DEFAULT_TPLS" == "yes" ]] || return 0
    local base t out=""
    if [[ "$PROFILE" == "e3sm" ]]; then base="$E3SM_TPLS"; else base="$STANDALONE_DEFAULT_TPLS"; fi
    for t in $ALL_TPLS; do
        local in_base=no in_e3sm=no
        [[ " $base " == *" $t "* ]] && in_base=yes
        [[ " $E3SM_TPLS " == *" $t "* ]] && in_e3sm=yes
        case "$WITH_E3SM_TPLS" in
            yes) [[ $in_base == yes || $in_e3sm == yes ]] && out="$out $t" ;;
            no)  [[ $in_base == yes && $in_e3sm == no ]] && out="$out $t" ;;
            *)   [[ $in_base == yes ]] && out="$out $t" ;;
        esac
    done
    printf '%s' "${out# }"
}
default_tpl_label() {
    if [[ "$WITH_E3SM_TPLS" == "yes" && " $E3SM_TPLS " == *" $1 "* && "$PROFILE" != "e3sm" \
          && " $STANDALONE_DEFAULT_TPLS " != *" $1 "* ]]; then
        printf 'default (--with-e3sm-tpls)'
    else
        printf 'default (%s profile)' "$PROFILE"
    fi
}

#-----------------------------------------------------------------------------
# Local TPL probing (e3sm generic/unmatched-machine fallback only)
#-----------------------------------------------------------------------------
# When the e3sm profile has no CIME environment to give us (generic
# mac/linux-generic entry, or an unmatched auto host), look for reusable
# TPL installs already on this host instead of building everything:
#   1. config tools on PATH (nc-config, h5cc/h5dump, pnetcdf-config,
#      pkg-config for Eigen3; mpicc for MPI_ROOT)
#   2. well-known prefixes (/opt/<tpl>, /usr/local, Homebrew's
#      /opt/homebrew/opt/<pkg> and /usr/local/opt/<pkg>)
# A candidate must look like a real install (tpl_root_looks_valid) and,
# for HDF5/NetCDF-C, pass the same parallel-vs-serial pre-checks the
# validators in resolve_all_tpls enforce -- a probe that fails them is
# skipped with a warning, never fatal, and the TPL falls back to its
# default (build on demand or off). Explicit flags and user env vars
# always win: probing only fills TPLs with no request and no env root,
# by exporting the canonical <TPL>_ROOT before resolve_all_tpls runs.
probe_local_tpls() {
    local t cand root src toolname tool pkg
    local found_any=no
    for t in $ALL_TPLS; do
        local reqv="TPLREQ_$t"
        [[ -n "${!reqv:-}" ]] && continue
        local n skip=no
        for n in $(tpl_env_names "$t"); do
            [[ -n "${!n:-}" ]] && { skip=yes; break; }
        done
        [[ "$skip" == "yes" ]] && continue

        root=""; src=""
        # 1. PATH config tools.
        case "$t" in
            netcdf)
                if tool="$(command -v nc-config 2>/dev/null)" && [[ -x "$tool" ]]; then
                    cand="$("$tool" --prefix 2>/dev/null || true)"
                    if [[ -n "$cand" ]] && tpl_root_looks_valid "$t" "$cand"; then
                        root="$cand"; src="nc-config on PATH"
                    fi
                fi
                ;;
            hdf5)
                for toolname in h5cc h5dump; do
                    tool="$(command -v "$toolname" 2>/dev/null)" || continue
                    cand="$(dirname "$(dirname "$tool")")"
                    if tpl_root_looks_valid "$t" "$cand"; then
                        root="$cand"; src="$toolname on PATH"; break
                    fi
                done
                ;;
            pnetcdf)
                if tool="$(command -v pnetcdf-config 2>/dev/null)" && [[ -x "$tool" ]]; then
                    cand="$("$tool" --prefix 2>/dev/null || true)"
                    if [[ -n "$cand" ]] && tpl_root_looks_valid "$t" "$cand"; then
                        root="$cand"; src="pnetcdf-config on PATH"
                    fi
                fi
                ;;
            eigen3)
                if command -v pkg-config >/dev/null 2>&1; then
                    local incs tok
                    incs="$(pkg-config --cflags eigen3 2>/dev/null || true)"
                    for tok in $incs; do
                        case "$tok" in
                            -I*/include/eigen3)
                                cand="${tok#-I}"; cand="${cand%/include/eigen3}"
                                if tpl_root_looks_valid "$t" "$cand"; then
                                    root="$cand"; src="pkg-config eigen3"; break
                                fi
                                ;;
                        esac
                    done
                fi
                ;;
        esac

        # 2. Well-known prefixes (Homebrew opt dirs included).
        if [[ -z "$root" ]]; then
            case "$t" in
                netcdf)       pkg="netcdf-c" ;;
                pnetcdf)      pkg="parallel-netcdf" ;;
                eigen3)       pkg="eigen" ;;
                *)            pkg="$t" ;;
            esac
            local cands="/opt/$t /usr/local /opt/homebrew/opt/$pkg /usr/local/opt/$pkg /opt/$pkg"
            [[ "$t" == "eigen3" ]] && cands="/opt/eigen3 /opt/homebrew/opt/eigen /usr/local/opt/eigen /usr/local"
            for cand in $cands; do
                if tpl_root_looks_valid "$t" "$cand"; then
                    root="$cand"; src="well-known prefix"; break
                fi
            done
        fi
        [[ -z "$root" ]] && continue

        # 3. Parallel/serial pre-checks (same facts resolve_all_tpls'
        #    validators die on -- skip the probe instead of dying).
        if [[ "$t" == "hdf5" ]]; then
            local st=0; _hdf5_parallel_status "$root" || st=$?
            if [[ "$SERIAL_BUILD" == "yes" && $st -eq 0 ]] || [[ "$SERIAL_BUILD" != "yes" && $st -eq 1 ]]; then
                warn "local TPL probe: not reusing HDF5 at $root ($src): $([[ "$SERIAL_BUILD" == "yes" ]] && echo parallel || echo serial) build does not match this build; pass --hdf5-root=PATH to force it"
                continue
            fi
        fi
        if [[ "$t" == "netcdf" ]]; then
            # Same checks resolve_all_tpls applies (NetCDF-4 support, and
            # parallel I/O matching --serial-build), run in a subshell so a
            # failing candidate is skipped instead of ending the install.
            if ! ( validate_netcdf4_dependency "$root" "${HDF5_ROOT:-}" ) >/dev/null 2>&1; then
                warn "local TPL probe: not reusing NetCDF-C at $root ($src): it fails the NetCDF-4 / $([[ "$SERIAL_BUILD" == "yes" ]] && echo serial || echo parallel)-I/O checks for this build; pass --netcdf-root=PATH to force it"
                continue
            fi
            # The validator proceeds on trust when it finds no build facts at
            # all; a probe should not, so keep requiring some parallel evidence.
            if [[ "$SERIAL_BUILD" != "yes" && ! -x "$root/bin/nc-config" \
                  && ! -f "$root/include/netcdf_meta.h" && ! -f "$root/include/netcdf_par.h" ]]; then
                warn "local TPL probe: not reusing NetCDF-C at $root ($src): no nc-config, netcdf_meta.h or netcdf_par.h to confirm parallel I/O; pass --netcdf-root=PATH to force it"
                continue
            fi
        fi

        local canon; canon="$(tpl_env_canonical "$t")"
        printf -v "$canon" '%s' "$root"
        ok "local TPL probe: reusing $(tpl_display_name "$t") at $root ($src) -- $canon=$root"
        found_any=yes
    done

    # MPI_ROOT from mpicc on PATH (the compiler resolver finds the
    # wrappers anyway; MPI_ROOT additionally feeds MOAB's MPI_HOME).
    if [[ "$SERIAL_BUILD" != "yes" && -z "${MPI_ROOT:-}" ]]; then
        local mpic cand
        mpic="$(command -v mpicc 2>/dev/null || true)"
        if [[ -n "$mpic" ]]; then
            cand="$(dirname "$(dirname "$mpic")")"
            if [[ -f "$cand/include/mpi.h" ]]; then
                MPI_ROOT="$cand"
                ok "local TPL probe: reusing MPI at $MPI_ROOT (mpicc on PATH) -- MPI_ROOT=$MPI_ROOT"
                found_any=yes
            fi
        fi
    fi

    [[ "$found_any" == "yes" ]] \
        && ok "local TPL probe: reusable installs exported above; anything not probed is built on demand or left off per the e3sm defaults (pin with --<tpl>-root=PATH)" \
        || warn "local TPL probe: no reusable local TPL installs found on this host; TPLs will be built on demand per the e3sm defaults (or pass --<tpl>-root=PATH / <TPL_ROOT> env vars)"
    return 0
}

resolve_all_tpls() {
    local t req src managed real_req real_managed
    for t in $ALL_TPLS; do
        local rv="TPLREQ_$t"
        req="${!rv:-}"; src="flag"
        if [[ -z "$req" || "$req" == "yes" ]]; then
            _lookup_tpl_env "$t"
            local envreq; envreq="$(_normalize_tpl_request "$_TPL_ENV_VAL")"
            if [[ "$req" == "yes" ]]; then
                # bare --with-<tpl>: honor a path from the environment, else build
                case "$envreq" in
                    ""|yes|no|download) req=download ;;
                    *) req="$envreq"; src="flag+$_TPL_ENV_SRC" ;;
                esac
            elif [[ -n "$envreq" ]]; then
                req="$envreq"; src="$_TPL_ENV_SRC"
                [[ "$req" == "yes" ]] && req=download
            fi
        fi
        if [[ -z "$req" ]]; then
            if [[ "$DOWNLOAD_ALL" == "yes" ]]; then
                req=download; src="--download-all"
            elif [[ " $(default_tpl_set) " == *" $t "* ]]; then
                req=download; src="$(default_tpl_label "$t")"
            else
                req=no; src="default"
            fi
        fi
        if [[ "$SERIAL_BUILD" == "yes" ]] && tpl_needs_mpi "$t" && [[ "$req" != "no" ]]; then
            case "$src" in
                default*|--download-all) ;;
                *) warn "--serial-build given; ignoring $(tpl_display_name "$t") request ($src=$req): it requires MPI" ;;
            esac
            req=no; src="serial build"
        fi
        case "$req" in
            no)       _set_tpl "$t" off "" "$src" ;;
            download) _set_tpl "$t" build "$(tpl_install_dir "$t")" "$src" ;;
            *)
                req="${req%/}"
                # A *_DIR in CMake convention points at the package-config dir
                # (<prefix>/lib/cmake/hdf5, <prefix>/share/eigen3/cmake); users
                # also hand over <prefix>/lib or <prefix>/include. If the path
                # isn't itself a usable root, walk up (at most 4 levels) to one.
                if [[ -d "$req" ]] && ! tpl_root_looks_valid "$t" "$req"; then
                    local up="$req" lvl
                    for lvl in 1 2 3 4; do
                        up="$(dirname "$up")"
                        [[ "$up" == "/" ]] && break
                        if tpl_root_looks_valid "$t" "$up"; then
                            warn "$(tpl_display_name "$t"): $req ($src) is not an install root; using its prefix $up"
                            req="$up"; break
                        fi
                    done
                fi
                # A root that IS our managed install dir (e.g. the user exported
                # the ZOLTAN_ROOT we printed last time) stays script-managed, so
                # it keeps being rebuilt when its configuration changes.
                managed="$(tpl_install_dir "$t")"
                real_req="$(cd "$req" 2>/dev/null && pwd -P || printf '%s' "${req%/}")"
                real_managed="$(cd "$managed" 2>/dev/null && pwd -P || printf '%s' "$managed")"
                if [[ "$real_req" == "$real_managed" ]]; then
                    _set_tpl "$t" build "$managed" "$src (script-managed dir)"
                else
                    _set_tpl "$t" path "${req%/}" "$src"
                fi
                ;;
        esac
    done

    if [[ "$PROFILE" == "e3sm" ]]; then
        for t in pnetcdf netcdf hdf5; do
            if [[ "$(tpl_mode "$t")" == "build" && "$(tpl_src "$t")" == default* ]]; then
                warn "E3SM profile did not provide a $(tpl_display_name "$t") root (none of $(tpl_env_names "$t" | tr ' ' '/') set); building $(tpl_display_name "$t") $(tpl_version "$t") instead -- pass --$t-root=PATH to use the machine's install"
            fi
        done
    fi

    # ---- dependency propagation ----
    # TempestRemap needs Eigen3 (MOAB only enables its TempestRemap interface
    # alongside Eigen3).
    if tpl_on tempestremap && ! tpl_on eigen3; then
        _tpl_is_explicit eigen3 \
            && die "TempestRemap is enabled but Eigen3 was disabled ($(tpl_src eigen3)); MOAB's TempestRemap support requires Eigen3 -- drop --without-eigen3 or also pass --without-tempestremap" 2
        _set_tpl eigen3 build "$(tpl_install_dir eigen3)" "required by TempestRemap"
    fi
    # NetCDF-4 needs HDF5 -- the HDF5 it was built with. An HDF5 that is only
    # on by default (or --download-all) yields to a user-supplied NetCDF:
    # building a second HDF5 next to the one that NetCDF links would mix them.
    local h5_soft=no
    [[ "$(tpl_mode hdf5)" == "build" ]] && ! _tpl_is_explicit hdf5 && h5_soft=yes
    if tpl_on netcdf && { ! tpl_on hdf5 || [[ "$(tpl_mode netcdf)" == "path" && "$h5_soft" == "yes" ]]; }; then
        [[ "$(tpl_mode hdf5)" == "off" ]] && _tpl_is_explicit hdf5 \
            && die "NetCDF-C is enabled ($(tpl_src netcdf)) but HDF5 was disabled ($(tpl_src hdf5)); NetCDF-4 requires HDF5" 2
        if [[ "$(tpl_mode netcdf)" == "build" ]]; then
            _set_tpl hdf5 build "$(tpl_install_dir hdf5)" "required by NetCDF-C build"
        else
            local derived; derived="$(_derive_hdf5_root_from_nc_config "$(tpl_root netcdf)")"
            if [[ -n "$derived" ]]; then
                _set_tpl hdf5 path "$derived" "derived from NetCDF-C's nc-config"
                log "HDF5 root derived from $(tpl_root netcdf)/bin/nc-config: $derived"
            elif [[ "$DRY_RUN" == "yes" && ! -d "$(tpl_root netcdf)" ]]; then
                # Previewing another machine's config (paths exist only there).
                warn "NetCDF-C root $(tpl_root netcdf) does not exist here, so its HDF5 can't be derived; a real run needs --hdf5-root=PATH (or HDF5_ROOT) unless its nc-config names it"
            else
                die "NetCDF-C root $(tpl_root netcdf) was given ($(tpl_src netcdf)) without an HDF5 root, and none could be derived from its nc-config; NetCDF-4 requires the matching HDF5 install -- pass --hdf5-root=PATH (or HDF5_ROOT=PATH) too" 2
            fi
        fi
    fi
    # ParMETIS needs METIS. A ParMETIS build ships (and installs) the METIS it
    # was built with, so reuse that rather than mixing two METIS builds.
    if tpl_on parmetis; then
        if [[ "$(tpl_mode metis)" == "off" ]] && _tpl_is_explicit metis; then
            die "ParMETIS is enabled ($(tpl_src parmetis)) but METIS was disabled ($(tpl_src metis)); ParMETIS requires METIS" 2
        fi
        if [[ "$(tpl_mode parmetis)" == "build" ]]; then
            case "$(tpl_mode metis)" in
                off|build) _set_tpl metis bundled "$(tpl_root parmetis)" "bundled with ParMETIS build" ;;
                path) warn "ParMETIS is built from source with its bundled METIS, but METIS root $(tpl_root metis) was also given; MOAB will see both (keep them the same version and IDXTYPEWIDTH)" ;;
            esac
        elif [[ "$(tpl_mode metis)" == "off" ]] \
             || { [[ "$(tpl_mode metis)" == "build" ]] && ! _tpl_is_explicit metis; }; then
            # a pre-installed ParMETIS: prefer the METIS it ships with over a
            # METIS that is only built by default
            if tpl_root_looks_valid metis "$(tpl_root parmetis)"; then
                _set_tpl metis path "$(tpl_root parmetis)" "found in ParMETIS root"
            elif [[ "$(tpl_mode metis)" == "build" ]]; then
                warn "ParMETIS root $(tpl_root parmetis) has no include/metis.h; using the METIS $METIS_VERSION built by default (pass --metis-root=PATH to use the METIS your ParMETIS was built with)"
            else
                _set_tpl metis build "$(tpl_install_dir metis)" "required by ParMETIS"
                warn "ParMETIS root $(tpl_root parmetis) has no include/metis.h; building METIS $METIS_VERSION (pass --metis-root=PATH to use the METIS your ParMETIS was built with)"
            fi
        fi
    fi

    # ---- validate user-supplied roots ----
    for t in $ALL_TPLS; do
        [[ "$(tpl_mode "$t")" == "path" ]] || continue
        local r; r="$(tpl_root "$t")"
        if [[ ! -d "$r" ]]; then
            [[ "$DRY_RUN" == "yes" ]] && { warn "$(tpl_display_name "$t") root $r ($(tpl_src "$t")) does not exist"; continue; }
            die "$(tpl_display_name "$t") root $r ($(tpl_src "$t")) does not exist; fix the path, or use --download-$t to build it, or --without-$t" 2
        fi
        if ! tpl_root_looks_valid "$t" "$r"; then
            [[ "$DRY_RUN" == "yes" ]] && { warn "$(tpl_display_name "$t") root $r ($(tpl_src "$t")) has none of: $(tpl_root_headers "$t" | tr '\n' ' ')"; continue; }
            die "$(tpl_display_name "$t") root $r ($(tpl_src "$t")) does not look like a $(tpl_display_name "$t") install (none of: $(tpl_root_headers "$t" | tr '\n' ' ')); fix the path, or use --download-$t to build it, or --without-$t" 2
        fi
    done
    [[ "$(tpl_mode hdf5)" == "path" ]] && validate_hdf5_dependency "$(tpl_root hdf5)"
    if [[ "$(tpl_mode netcdf)" == "path" ]]; then
        validate_netcdf4_dependency "$(tpl_root netcdf)" "$(tpl_root hdf5)"
    fi

    # ---- export legacy/canonical names used by the rest of the script ----
    # Keyword values (download/no/...) must not leak into child configure /
    # cmake processes, which would read them as paths.
    for t in $ALL_TPLS; do
        local n
        for n in $(tpl_env_names "$t"); do
            case "$(_normalize_tpl_request "${!n:-}")" in
                download|no|yes) unset "$n" ;;
            esac
        done
    done
    HDF5_ROOT="$(tpl_root hdf5)"
    NETCDF_C_PATH="$(tpl_root netcdf)"
    PNETCDF_PATH="$(tpl_root pnetcdf)"

    TPL_LIST=()
    for t in $ALL_TPLS; do
        [[ "$(tpl_mode "$t")" == "build" ]] && TPL_LIST+=( "$t" )
    done
    if tpl_on metis || tpl_on parmetis; then
        if [[ "$(tpl_mode metis)" == "build" || "$(tpl_mode parmetis)" == "build" ]]; then
            command -v cmake >/dev/null 2>&1 \
                || die "building METIS/ParMETIS requires cmake on PATH (or supply --metis-root/--parmetis-root)" 2
        fi
    fi
    return 0
}
# Use the Zoltan inside Trilinos whenever Trilinos_ROOT (or TRILINOS_ROOT) is
# set, so MOAB and Albany/MALI link one Zoltan. Explicit choices still win.
adopt_trilinos_zoltan() {
    local tri="${Trilinos_ROOT:-${TRILINOS_ROOT:-}}"
    [[ -n "$tri" ]] || return 0
    [[ "$SERIAL_BUILD" == "yes" ]] && return 0
    [[ -z "${TPLREQ_zoltan:-}" ]] || return 0
    [[ -z "${ZOLTAN_PATH:-}${ZOLTAN_DIR:-}${ZOLTAN_ROOT:-}" ]] || return 0
    # Only when this Trilinos actually ships Zoltan (header and library);
    # otherwise download, configure, build and install Zoltan instead.
    local lib=no d
    for d in lib lib64; do
        compgen -G "$tri/$d/lib*zoltan.*" >/dev/null && lib=yes
    done
    if ! tpl_root_looks_valid zoltan "$tri" || [[ "$lib" != yes ]]; then
        warn "Trilinos_ROOT=$tri has no Zoltan (zoltan.h plus libzoltan or libtrilinos_zoltan); downloading and building Zoltan instead"
        TPLREQ_zoltan=download
        return 0
    fi
    export ZOLTAN_ROOT="$tri"
    ok "Zoltan: using the Zoltan inside Trilinos_ROOT=$tri (pass --download-zoltan to build one instead)"
}
adopt_trilinos_zoltan

# e3sm generic/unmatched-machine fallback: fill unset TPL roots from this
# host (PATH tools / well-known prefixes) before resolution. Standalone
# builds are deliberately not probed -- they trust the user's env as-is.
if [[ "$PROFILE" == "e3sm" && "$E3SM_LOCAL_FALLBACK" == "yes" ]]; then
    probe_local_tpls
fi
resolve_all_tpls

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
# Serial build: plain (non-MPI) compilers. Priority: --cc flag > env CC >
# PATH lookup. (MPI wrappers would still work for a --without-mpi build, but
# they drag MPI into TPL builds -- e.g. HDF5 would detect it -- so avoid them.)
resolve_serial_compiler() {
    local var="$1" flag_set="$2" env_set="$3"; shift 3
    local val c
    if [[ "$flag_set" == "yes" || "$env_set" == "yes" ]]; then
        val="${!var}"
        if [[ "$val" == /* ]]; then
            [[ -x "$val" ]] || die "$var=$val not executable" 2
        elif command -v "$val" >/dev/null 2>&1; then
            printf -v "$var" '%s' "$(command -v "$val")"
        else
            die "$var=$val not found on PATH" 2
        fi
        return 0
    fi
    for c in "$@"; do
        if command -v "$c" >/dev/null 2>&1; then
            printf -v "$var" '%s' "$(command -v "$c")"
            return 0
        fi
    done
    return 1
}

if [[ "$SERIAL_BUILD" == "yes" ]]; then
    resolve_serial_compiler CC_BIN  "${_FLAG_HAS_CC:-no}"  "${_ENV_HAS_CC:-no}"  cc gcc clang icx \
        || die "could not find a C compiler (tried cc gcc clang icx); pass --cc=BIN" 2
    resolve_serial_compiler CXX_BIN "${_FLAG_HAS_CXX:-no}" "${_ENV_HAS_CXX:-no}" c++ g++ clang++ icpx CC \
        || die "could not find a C++ compiler (tried c++ g++ clang++ icpx CC); pass --cxx=BIN" 2
    resolve_serial_compiler FC_BIN  "${_FLAG_HAS_FC:-no}"  "${_ENV_HAS_FC:-no}"  gfortran ftn ifx ifort flang nvfortran f95 \
        || die "could not find a Fortran compiler (tried gfortran ftn ifx ifort flang nvfortran f95); pass --fc=BIN" 2
    if ! resolve_serial_compiler F77_BIN "${_FLAG_HAS_F77:-no}" "${_ENV_HAS_F77:-no}" "$FC_BIN"; then
        F77_BIN="$FC_BIN"
    fi
elif detect_cray_env && [[ -z "${MPI_ROOT:-}" ]]; then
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
#   * If present -> re-point origin at $MOAB_REPO_URL, shallow-fetch
#     $MOAB_BRANCH, and detach onto it (forced FF)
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
            log "Updating MOAB clone to latest $MOAB_REPO_URL @ $MOAB_BRANCH (shallow fetch --depth 1)"
            # Re-point origin at the requested repo: clones made before the
            # Bitbucket -> GitHub move (or with another --moab-repo) would
            # otherwise keep fetching from their old remote.
            local _cur_url
            _cur_url="$(git -C "$MOAB_SRC_DIR" remote get-url origin 2>/dev/null || true)"
            if [[ "$_cur_url" != "$MOAB_REPO_URL" ]]; then
                log "  origin was ${_cur_url:-<unset>}; re-pointing to $MOAB_REPO_URL"
                git -C "$MOAB_SRC_DIR" remote set-url origin "$MOAB_REPO_URL" 2>/dev/null \
                    || git -C "$MOAB_SRC_DIR" remote add origin "$MOAB_REPO_URL" \
                    || die "could not set origin to $MOAB_REPO_URL in $MOAB_SRC_DIR" 3
            fi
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
            # The source tree states the CMake it needs; check it before configuring.
            local need have
            need="$(grep -iE '^[[:space:]]*cmake_minimum_required' "$MOAB_SRC_DIR/CMakeLists.txt" \
                    | head -1 | grep -oE '[0-9]+(\.[0-9]+)+' | head -1)"
            have="$(cmake --version 2>/dev/null | awk 'NR==1{print $3}')"
            if [[ -n "$need" && -n "$have" ]] \
               && [[ "$(printf '%s\n%s\n' "$need" "$have" | sort -V | head -1)" != "$need" ]]; then
                die "cmake $have is older than the $need this MOAB source requires (load a newer cmake module, or pass --build-system=autotools, which is deprecated)" 2
            fi
            ;;
    esac

    if [[ -e "$MOAB_SRC_DIR/.git" ]]; then
        local short="$(cd "$MOAB_SRC_DIR" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
        local subj="$(cd "$MOAB_SRC_DIR" && git log -1 --pretty=%s 2>/dev/null || echo '(no log)')"
        ok "MOAB source ready: HEAD=$short  ($subj)"
    else
        ok "MOAB source ready: $MOAB_SRC_DIR (non-git checkout)"
    fi
}

# Helper: short HEAD hash of MOAB src (or "no-git" if not a git checkout).
moab_src_hash() {
    if [[ -e "$MOAB_SRC_DIR/.git" ]]; then
        ( cd "$MOAB_SRC_DIR" && git rev-parse HEAD 2>/dev/null ) || printf 'unknown'
    else
        printf 'no-git'
    fi
}

#-----------------------------------------------------------------------------
# Layout
#-----------------------------------------------------------------------------
ARCHIVES_DIR="${TPL_ARCHIVES_DIR:-$BUILD_DIR/tpl-archives}"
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
        hdf5)         printf '%s/hdf5-1_14_3.tar.gz' "$TPL_MIRROR" ;;
        netcdf)       printf '%s/netcdf-c-4_9_2.tar.gz' "$TPL_MIRROR" ;;
        pnetcdf)      printf '%s/pnetcdf-1_12_3.tar.gz' "$TPL_MIRROR" ;;
        metis)        printf '%s/metis-5_1_0.tar.gz' "$TPL_MIRROR" ;;
        parmetis)     printf '%s/parmetis-4_0_3.tar.gz' "$TPL_MIRROR" ;;
        tempestremap) printf 'https://github.com/E3SM-Project/tempestremap/archive/refs/heads/master.tar.gz' ;;
    esac
}
tpl_fallback_url() {
    case "$1" in
        eigen3)       printf 'https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz' ;;
        zoltan)       printf 'https://github.com/sandialabs/Zoltan/archive/refs/tags/v3.901.tar.gz' ;;
        hdf5)         printf 'https://support.hdfgroup.org/ftp/HDF5/releases/hdf5-1.14/hdf5-1.14.3/src/hdf5-1.14.3.tar.gz' ;;
        netcdf)       printf 'https://downloads.unidata.ucar.edu/netcdf-c/4.9.2/netcdf-c-4.9.2.tar.gz' ;;
        pnetcdf)      printf 'https://parallel-netcdf.github.io/Release/pnetcdf-1.12.3.tar.gz' ;;
        metis)        printf '' ;;   # upstream (glaros.dtc.umn.edu) is gone; mirror only
        parmetis)     printf '' ;;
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
tpl_src_dir()      { printf '%s/%s/src' "$TPL_WORK_DIR" "$1"; }
tpl_build_dir()    { printf '%s/%s/build' "$TPL_WORK_DIR" "$1"; }
tpl_log()          { printf '%s/%s_%s.log' "$TPL_LOG_DIR" "$2" "$1"; }   # tpl, phase

# A TPL is "already installed" if the marker file below exists.
tpl_install_marker() {
    case "$1" in
        eigen3)       printf '%s/include/eigen3/Eigen/Dense' "$(tpl_install_dir eigen3)" ;;
        zoltan)       printf '%s/include/zoltan.h' "$(tpl_install_dir zoltan)" ;;
        tempestremap) printf '%s/include/TempestRemapAPI.h' "$(tpl_install_dir tempestremap)" ;;
        hdf5)         printf '%s/include/hdf5.h' "$(tpl_install_dir hdf5)" ;;
        netcdf)       printf '%s/include/netcdf.h' "$(tpl_install_dir netcdf)" ;;
        pnetcdf)      printf '%s/include/pnetcdf.h' "$(tpl_install_dir pnetcdf)" ;;
        metis)        printf '%s/include/metis.h' "$(tpl_install_dir metis)" ;;
        # parmetis.h AND the bundled metis.h: both are installed by the recipe
        parmetis)     printf '%s/include/parmetis.h' "$(tpl_install_dir parmetis)" ;;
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
    # Per-process .part name + atomic mv: concurrent invocations sharing one
    # archive cache (--tpl-archives-dir) never see each other's partial files.
    local part="$out.part.$$" rc=0
    if [[ "$DOWNLOADER" == "curl" ]]; then
        curl $curl_quiet -fL --connect-timeout 30 -o "$part" "$url" && mv -f "$part" "$out" || rc=$?
    else
        wget $wget_quiet -O "$part" "$url" && mv -f "$part" "$out" || rc=$?
    fi
    rm -f "$part"
    return $rc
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
    rm -f "$archive"

    [[ -n "$DOWNLOADER" ]] || { warn "no downloader (curl/wget) on PATH"; return 1; }

    local attempt=1 src_url="$url"
    while (( attempt <= DOWNLOAD_RETRIES )); do
        log "$name: download attempt $attempt/$DOWNLOAD_RETRIES from $src_url"
        if download_one "$src_url" "$archive" \
           && tar -tzf "$archive" >/dev/null 2>&1; then
            ok "$name: archive downloaded ($archive)"
            printf '%s' "$archive"; return 0
        fi
        rm -f "$archive"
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
    log "$name: extracting $archive into $srcdir"
    # Don't assume the archive's layout: some tarballs have a "./" leading
    # component (e.g. ./hdf5-1.14.3/...), which defeats --strip-components=1.
    # Extract into a scratch dir and hoist the single top-level directory.
    local tmp="$srcdir.extract.$$"
    rm -rf "$tmp"; mkdir -p "$tmp"
    tar -xzf "$archive" -C "$tmp" || { rm -rf "$tmp"; return 1; }
    local entries=() e
    for e in "$tmp"/* "$tmp"/.[!.]*; do [[ -e "$e" ]] && entries+=( "$e" ); done
    if [[ ${#entries[@]} -eq 1 && -d "${entries[0]}" ]]; then
        mkdir -p "$(dirname "$srcdir")"
        mv "${entries[0]}" "$srcdir"
        rm -rf "$tmp"
    else
        mv "$tmp" "$srcdir"
    fi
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
# With cmake available, use Eigen's own CMake install: besides the headers it
# installs share/eigen3/cmake/Eigen3Config.cmake, which MOAB's CMake build
# (find_package(Eigen3 CONFIG)) requires. Without cmake, copy the headers --
# enough for MOAB's autotools build.
eigen3_configure() {
    command -v cmake >/dev/null 2>&1 || return 0
    cmake -S "$(tpl_src_dir eigen3)" -B "$(tpl_build_dir eigen3)" \
        -DCMAKE_INSTALL_PREFIX="$(tpl_install_dir eigen3)" \
        -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_EXPORT_NO_PACKAGE_REGISTRY=ON \
        -DBUILD_TESTING=OFF -DEIGEN_BUILD_DOC=OFF -DEIGEN_BUILD_PKGCONFIG=ON
}
eigen3_build() { :; }   # header-only
eigen3_install() {
    local prefix="$(tpl_install_dir eigen3)"
    local srcdir="$(tpl_src_dir eigen3)"
    if [[ -f "$(tpl_build_dir eigen3)/CMakeCache.txt" ]]; then
        cmake --build "$(tpl_build_dir eigen3)" --target install && return 0
        warn "eigen3: CMake install failed; falling back to copying headers"
    fi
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

    # Zoltan 3.9.1's configure ignores --with-pic/--enable-shared and only
    # builds a static libzoltan.a; compile it position-independent so it can
    # be linked into a shared libMOAB.
    local cflags="-O2 -fPIC $TPL_EXTRA_CFLAGS"
    local cxxflags="-O2 -fPIC $TPL_EXTRA_CXXFLAGS"
    local ldflags="$TPL_EXTRA_LDFLAGS"
    # User-supplied extras (--extra-zoltan / EXTRA_ZOLTAN_ARGS).
    # `eval` re-parses the string so embedded shell quoting is honored, e.g.
    #     --extra-zoltan='LIBS="-L/path -lopenblas -lgfortran"'
    # produces a single argv entry LIBS=-L/path -lopenblas -lgfortran.
    local extra_user=()
    [[ -n "$EXTRA_ZOLTAN_ARGS" ]] && eval "extra_user=( $EXTRA_ZOLTAN_ARGS )"
    # When ParMETIS is part of this build, let Zoltan use it too (as MOAB's
    # own --download-zoltan does).
    local pm_args=()
    if tpl_on parmetis; then
        local pm="$(tpl_root parmetis)" me="$(tpl_root metis)"
        pm_args=( "--with-parmetis"
                  "--with-parmetis-incdir=$pm/include" "--with-parmetis-libdir=$(_tpl_libdir "$pm" parmetis)"
                  "--with-metis-incdir=$me/include"    "--with-metis-libdir=$(_tpl_libdir "$me" metis)" )
    fi
    ( cd "$build" && \
        "$srcdir/configure" \
            --prefix="$prefix" \
            --libdir="$prefix/lib" \
            --enable-mpi \
            ${pm_args[@]+"${pm_args[@]}"} \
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

#---------- shared helpers for the on-demand TPL recipes ----------
# lib vs lib64 for an install root (first one holding any lib<name>.*).
_tpl_libdir() {
    local root="$1" name="$2" d
    for d in "$root/lib" "$root/lib64"; do
        if compgen -G "$d/lib${name}.*" >/dev/null 2>&1; then printf '%s' "$d"; return 0; fi
    done
    printf '%s/lib' "$root"
}
# -Wl,-rpath for shared builds, so configure-time test programs and the
# installed tools find the TPL's shared libs without LD_LIBRARY_PATH.
_rpath_flag() {
    [[ "$ENABLE_SHARED" == "yes" ]] || return 0
    case "$(uname -s 2>/dev/null)" in
        *) printf -- '-Wl,-rpath,%s' "$1" ;;
    esac
}
# -L + rpath flags for every enabled TPL whose libraries live outside the
# default linker/loader search path (e.g. distro HDF5 under
# /usr/lib/<triplet>/hdf5/openmpi, or our own shared builds), so link steps
# that only see -lfoo (TempestRemap's tools, MOAB's executables) and the
# installed programs at run time both find them.
_is_system_libdir() {
    case "$1" in /usr/lib|/usr/lib64|/lib|/lib64|/usr/lib/*-linux-gnu|/lib/*-linux-gnu|/usr/local/lib) return 0 ;; esac
    return 1
}
tpl_link_flags() {   # tpl_link_flags <tpl>...
    local t d lib out=""
    for t in "$@"; do
        tpl_on "$t" || continue
        case "$t" in eigen3) continue ;; tempestremap) lib=TempestRemap ;; *) lib="$t" ;; esac
        d="$(_tpl_libdir "$(tpl_root "$t")" "$lib")"
        [[ -d "$d" ]] || [[ "$(tpl_mode "$t")" == "build" ]] || continue
        _is_system_libdir "$d" && continue
        out="$out -L$d"
        if [[ "$(tpl_mode "$t")" == "build" && "$ENABLE_SHARED" == "yes" ]] \
           || compgen -G "$d/lib${lib}.so*" >/dev/null 2>&1 || compgen -G "$d/lib${lib}.dylib" >/dev/null 2>&1; then
            out="$out -Wl,-rpath,$d"
        fi
    done
    printf '%s' "${out# }"
}

# "Extra libraries" HDF5 was linked with (-lz -ldl -lm ...), from its
# libhdf5.settings; needed to link a static libhdf5.a.
_hdf5_extra_libs() {
    local root="$1" f
    for f in "$root/lib/libhdf5.settings" "$root/lib64/libhdf5.settings" "$root/share/libhdf5.settings"; do
        [[ -f "$f" ]] || continue
        local raw tok out=""
        raw="$(sed -n 's/^[[:space:]]*Extra libraries:[[:space:]]*//p' "$f" | head -1)"
        # An autotools-built HDF5 writes linker flags ("-lz -ldl -lm"); a CMake-built one (1.14.x)
        # writes a ';'-separated list of bare names ("m;dl"). Hand autotools linker flags either way.
        raw="${raw//;/ }"
        for tok in $raw; do
            case "$tok" in
                -*|*/*|*.a|*.so|*.so.*|*.dylib) out="$out $tok" ;;
                *)                              out="$out -l$tok" ;;
            esac
        done
        printf '%s\n' "${out# }"
        return 0
    done
}
# Parse a user --extra-<tpl> string into the named array (honors quoting).
_eval_extra() {
    local __arr="$1" __str="$2"
    [[ -n "$__str" ]] || { eval "$__arr=()"; return 0; }
    eval "$__arr=( $__str )"
}
# CMake args common to the METIS/ParMETIS recipes. CMAKE_POLICY_VERSION_MINIMUM
# keeps their 'cmake_minimum_required(VERSION 2.8)' working under CMake >= 4.
_metis_family_cmake_args() {
    local shared=0; [[ "$ENABLE_STATIC" == "no" ]] && shared=1
    printf '%s\n' \
        "-DCMAKE_BUILD_TYPE=Release" \
        "-DCMAKE_C_COMPILER=$CC_BIN" \
        "-DCMAKE_POSITION_INDEPENDENT_CODE=ON" \
        "-DCMAKE_POLICY_VERSION_MINIMUM=3.5" \
        "-DCMAKE_EXPORT_NO_PACKAGE_REGISTRY=ON" \
        "-DSHARED=$shared"
    [[ -n "$TPL_EXTRA_CFLAGS" ]] && printf '%s\n' "-DCMAKE_C_FLAGS=$TPL_EXTRA_CFLAGS"
    return 0
}

#---------- HDF5 (autotools) ----------
hdf5_configure() {
    local prefix="$(tpl_install_dir hdf5)" srcdir="$(tpl_src_dir hdf5)" build="$(tpl_build_dir hdf5)"
    mkdir -p "$build"
    local par=() extra_user=()
    [[ "$SERIAL_BUILD" != "yes" ]] && par=( --enable-parallel )
    _eval_extra extra_user "$EXTRA_HDF5_ARGS"
    local cflags="$TPL_EXTRA_CFLAGS" ldflags="$TPL_EXTRA_LDFLAGS"
    ( cd "$build" && \
        "$srcdir/configure" \
            --prefix="$prefix" \
            --libdir="$prefix/lib" \
            --with-pic=1 \
            --enable-hl \
            --disable-fortran \
            --disable-cxx \
            --disable-tests \
            --enable-build-mode=production \
            --with-szlib=no \
            --enable-shared="$ENABLE_SHARED" \
            --enable-static="$ENABLE_STATIC" \
            ${par[@]+"${par[@]}"} \
            CC="$CC_BIN" \
            ${cflags:+CFLAGS="$cflags"} \
            ${ldflags:+LDFLAGS="$ldflags"} \
            ${extra_user[@]+"${extra_user[@]}"} )
}
hdf5_build()   { make -C "$(tpl_build_dir hdf5)" -j"$JOBS"; }
hdf5_install() { make -C "$(tpl_build_dir hdf5)" install; }

#---------- NetCDF-C (autotools; NetCDF-4 on top of HDF5) ----------
netcdf_configure() {
    local prefix="$(tpl_install_dir netcdf)" srcdir="$(tpl_src_dir netcdf)" build="$(tpl_build_dir netcdf)"
    mkdir -p "$build"
    local h5="$(tpl_root hdf5)" h5lib
    h5lib="$(_tpl_libdir "$h5" hdf5)"
    local extra_user=()
    _eval_extra extra_user "$EXTRA_NETCDF_ARGS"
    local cppflags="-I$h5/include"
    local ldflags="-L$h5lib $(_rpath_flag "$h5lib") $TPL_EXTRA_LDFLAGS"
    # Spelled out so a static-only libhdf5.a links in configure's tests too.
    local libs="-lhdf5_hl -lhdf5 $(_hdf5_extra_libs "$h5")"
    local cflags="$TPL_EXTRA_CFLAGS"
    # Everything that would pull in libcurl/libxml2/libzip or install plugins
    # outside the prefix is disabled: MOAB only needs the NetCDF-3/4 C API.
    ( cd "$build" && \
        "$srcdir/configure" \
            --prefix="$prefix" \
            --libdir="$prefix/lib" \
            --with-pic=1 \
            --enable-netcdf-4 \
            --disable-dap \
            --disable-byterange \
            --disable-nczarr \
            --disable-libxml2 \
            --disable-plugins \
            --disable-filter-testing \
            --disable-testsets \
            --disable-doxygen \
            --enable-shared="$ENABLE_SHARED" \
            --enable-static="$ENABLE_STATIC" \
            CC="$CC_BIN" \
            CPPFLAGS="$cppflags" \
            LDFLAGS="$ldflags" \
            LIBS="$libs" \
            ${cflags:+CFLAGS="$cflags"} \
            ${extra_user[@]+"${extra_user[@]}"} )
}
netcdf_build()   { make -C "$(tpl_build_dir netcdf)" -j"$JOBS"; }
netcdf_install() { make -C "$(tpl_build_dir netcdf)" install; }

#---------- PnetCDF (autotools; C library only) ----------
pnetcdf_configure() {
    local prefix="$(tpl_install_dir pnetcdf)" srcdir="$(tpl_src_dir pnetcdf)" build="$(tpl_build_dir pnetcdf)"
    mkdir -p "$build"
    local extra_user=()
    _eval_extra extra_user "$EXTRA_PNETCDF_ARGS"
    local cflags="$TPL_EXTRA_CFLAGS" ldflags="$TPL_EXTRA_LDFLAGS"
    # PnetCDF reads MPICC/MPICXX (it ignores CC). Fortran/C++ bindings are not
    # used by MOAB; leaving them out avoids Fortran-MPI wrapper pitfalls.
    ( cd "$build" && \
        "$srcdir/configure" \
            --prefix="$prefix" \
            --libdir="$prefix/lib" \
            --with-pic \
            --disable-fortran \
            --disable-cxx \
            --enable-shared="$ENABLE_SHARED" \
            --enable-static="$ENABLE_STATIC" \
            MPICC="$CC_BIN" MPICXX="$CXX_BIN" \
            ${cflags:+CFLAGS="$cflags"} \
            ${ldflags:+LDFLAGS="$ldflags"} \
            ${extra_user[@]+"${extra_user[@]}"} )
}
pnetcdf_build()   { make -C "$(tpl_build_dir pnetcdf)" -j"$JOBS"; }
pnetcdf_install() { make -C "$(tpl_build_dir pnetcdf)" install; }

#---------- METIS (CMake) ----------
metis_configure() {
    local prefix="$(tpl_install_dir metis)" srcdir="$(tpl_src_dir metis)" build="$(tpl_build_dir metis)"
    local args=() a extra_user=()
    while IFS= read -r a; do args+=( "$a" ); done < <(_metis_family_cmake_args)
    _eval_extra extra_user "$EXTRA_METIS_ARGS"
    cmake -S "$srcdir" -B "$build" \
        -DCMAKE_INSTALL_PREFIX="$prefix" \
        -DGKLIB_PATH="$srcdir/GKlib" \
        "${args[@]}" ${extra_user[@]+"${extra_user[@]}"}
}
metis_build()   { cmake --build "$(tpl_build_dir metis)" -- -j"$JOBS"; }
metis_install() { cmake --build "$(tpl_build_dir metis)" --target install; }

#---------- ParMETIS (CMake; also installs its bundled METIS) ----------
parmetis_configure() {
    local prefix="$(tpl_install_dir parmetis)" srcdir="$(tpl_src_dir parmetis)" build="$(tpl_build_dir parmetis)"
    local args=() a extra_user=()
    while IFS= read -r a; do args+=( "$a" ); done < <(_metis_family_cmake_args)
    _eval_extra extra_user "$EXTRA_PARMETIS_ARGS"
    # 1. the METIS that ships inside the ParMETIS tarball, into the same prefix
    cmake -S "$srcdir/metis" -B "$build/metis" \
        -DCMAKE_INSTALL_PREFIX="$prefix" \
        -DGKLIB_PATH="$srcdir/metis/GKlib" \
        "${args[@]}" || return 1
    # 2. ParMETIS itself (CC is the MPI wrapper; its CMake doesn't FindMPI).
    #    It symlinks ./metis in the cwd, so run from the build dir.
    mkdir -p "$build/parmetis"
    ( cd "$build/parmetis" && cmake -S "$srcdir" -B . \
        -DCMAKE_INSTALL_PREFIX="$prefix" \
        -DCMAKE_CXX_COMPILER="$CXX_BIN" \
        -DGKLIB_PATH="$srcdir/metis/GKlib" \
        -DMETIS_PATH="$srcdir/metis" \
        "${args[@]}" ${extra_user[@]+"${extra_user[@]}"} )
}
parmetis_build() {
    cmake --build "$(tpl_build_dir parmetis)/metis" -- -j"$JOBS" \
        && cmake --build "$(tpl_build_dir parmetis)/parmetis" -- -j"$JOBS"
}
parmetis_install() {
    cmake --build "$(tpl_build_dir parmetis)/metis" --target install \
        && cmake --build "$(tpl_build_dir parmetis)/parmetis" --target install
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
    if tpl_on netcdf; then
        netcdf_args=( "--with-netcdf=$(tpl_root netcdf)" "--with-hdf5=$(tpl_root hdf5)" )
        # TempestRemap's tool executables link -lnetcdf -lhdf5 without HDF5's
        # -L (seen with distro HDF5 in a non-default lib dir), and need the
        # shared libs at run time.
        ldflags="$ldflags $(tpl_link_flags netcdf hdf5)"
        ldflags="${ldflags# }"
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
        hdf5)         printf '%s' "$EXTRA_HDF5_ARGS" ;;
        netcdf)       printf '%s' "$EXTRA_NETCDF_ARGS" ;;
        pnetcdf)      printf '%s' "$EXTRA_PNETCDF_ARGS" ;;
        metis)        printf '%s' "$EXTRA_METIS_ARGS" ;;
        parmetis)     printf '%s' "$EXTRA_PARMETIS_ARGS" ;;
        # Fold --blaslapack-root / --cppflags / --cxxflags into the same
        # change-detection fingerprint as --extra-tempestremap, so changing
        # any of them between runs also triggers a rebuild.
        tempestremap) printf '%s|%s|%s|%s' "$EXTRA_TEMPESTREMAP_ARGS" "$BLASLAPACK_ROOT" "$TEMPESTREMAP_CPPFLAGS" "$TEMPESTREMAP_CXXFLAGS" ;;
        *)            printf '' ;;
    esac
}

# Bumped whenever a recipe changes how a TPL is built, so existing installs
# made by an older install-moab.sh get rebuilt.
tpl_recipe_rev() {
    case "$1" in
        eigen3) printf '3' ;;        # CMake install (Eigen3Config.cmake), no package registry
        zoltan) printf '2' ;;        # -fPIC
        tempestremap) printf '2' ;;  # -L/rpath for NetCDF/HDF5
        hdf5) printf '2' ;;          # --with-szlib=no
        *) printf '1' ;;
    esac
}

# TPLs whose install a given TPL's build depends on.
tpl_build_deps() {
    case "$1" in
        netcdf)       printf '%s' "hdf5" ;;
        zoltan)       tpl_on parmetis && printf '%s' "parmetis metis" ;;
        tempestremap) tpl_on netcdf && printf '%s' "netcdf hdf5" ;;
    esac
    return 0
}

_hash_stdin() {
    if   command -v sha256sum >/dev/null 2>&1; then sha256sum | awk '{print $1}'
    elif command -v shasum    >/dev/null 2>&1; then shasum -a 256 | awk '{print $1}'
    else cksum | awk '{print $1"-"$2}'
    fi
}

# Everything that affects the bits of a script-built TPL: version, compilers,
# serial/parallel, shared/static, user extras, and (recursively) the
# identity of the TPLs it links against. A change triggers a clean rebuild.
tpl_fingerprint() {
    local t="$1" d
    {
        printf 'tpl=%s v=%s recipe=%s\n' "$t" "$(tpl_version "$t")" "$(tpl_recipe_rev "$t")"
        printf 'cc=%s cxx=%s fc=%s f77=%s\n' "$CC_BIN" "$CXX_BIN" "$FC_BIN" "$F77_BIN"
        printf 'serial=%s shared=%s static=%s\n' "$SERIAL_BUILD" "$ENABLE_SHARED" "$ENABLE_STATIC"
        printf 'extra=%s\n' "$(tpl_extra_args "$t")"
        for d in $(tpl_build_deps "$t"); do
            if [[ "$(tpl_mode "$d")" == "build" ]]; then
                printf 'dep %s=build:%s\n' "$d" "$(tpl_fingerprint "$d")"
            else
                printf 'dep %s=%s:%s\n' "$d" "$(tpl_mode "$d")" "$(tpl_root "$d")"
            fi
        done
    } | _hash_stdin
}

# Path to the per-TPL fingerprint stamp. Lives inside the install prefix so
# it disappears with --clean-tpls and survives a bare `rm <install-marker>`.
tpl_extras_stamp() {
    printf '%s/.install-moab.fingerprint' "$(tpl_install_dir "$1")"
}

#-----------------------------------------------------------------------------
# Build-with-retry driver
#-----------------------------------------------------------------------------
build_tpl_with_retries() {
    local tpl="$1"
    section "TPL: $tpl"

    local want_fp; want_fp="$(tpl_fingerprint "$tpl")"
    if [[ -e "$(tpl_install_marker "$tpl")" ]]; then
        # If anything that shapes the build (compilers, serial/parallel,
        # shared/static, --extra-<tpl>, the TPLs it links against) differs
        # from what produced the existing install, rebuild it from scratch --
        # otherwise we'd silently reuse a stale install (e.g. a parallel HDF5
        # under --serial-build, or wrong BLAS/LAPACK args).
        local have_fp=""
        [[ -f "$(tpl_extras_stamp "$tpl")" ]] && have_fp="$(cat "$(tpl_extras_stamp "$tpl")")"
        if [[ "$REUSE_TPLS" == "yes" && "$want_fp" == "$have_fp" ]]; then
            ok "$tpl: already installed at $(tpl_install_dir "$tpl") (skipping; --no-reuse-tpls to force)"
            return 0
        fi
        if [[ "$REUSE_TPLS" == "yes" ]]; then
            warn "$tpl: configuration changed since it was installed (fingerprint ${have_fp:0:12}${have_fp:+...}${have_fp:-none} -> ${want_fp:0:12}...); rebuilding"
        fi
        # Script-managed dir: wipe so stale files from the old configuration
        # (headers, a lib flavor no longer built) can't linger.
        rm -rf "$(tpl_install_dir "$tpl")"
    fi

    reset_tpl_remediations

    local attempt=1
    while (( attempt <= TPL_MAX_ATTEMPTS )); do
        log "$tpl: attempt $attempt/$TPL_MAX_ATTEMPTS"

        prepare_tpl_source "$tpl" \
            || { warn "$tpl: source preparation failed"; (( attempt++ )); continue; }

        # Every attempt starts from a clean build dir: a leftover tree from an
        # interrupted earlier run (or a previous attempt) can poison configure.
        rm -rf "$(tpl_build_dir "$tpl")"

        local rc=0
        run_phase "$tpl" config  "${tpl}_configure" || rc=$?
        if (( rc == 0 )); then run_phase "$tpl" build   "${tpl}_build"   || rc=$?; fi
        if (( rc == 0 )); then run_phase "$tpl" install "${tpl}_install" || rc=$?; fi

        if (( rc == 0 )) && [[ -e "$(tpl_install_marker "$tpl")" ]]; then
            # Record the build fingerprint so a future run can detect a change.
            mkdir -p "$(tpl_install_dir "$tpl")"
            printf '%s' "$want_fp" > "$(tpl_extras_stamp "$tpl")"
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
        # Deliberately no --without-mpi: MOAB's config/compiler.m4 matches
        # "xno" with its catch-all "*)" first, so --without-mpi ENABLES MPI
        # (and configure then dies on a missing mpi.h). MPI is off by default.
        :
    else
        local with_mpi="--with-mpi"
        [[ -n "${MPI_ROOT:-}" ]] && with_mpi="--with-mpi=$MPI_ROOT"
        args+=( "$with_mpi" )
    fi
    args+=( "CC=$CC_BIN" "CXX=$CXX_BIN" "FC=$FC_BIN" "F77=$F77_BIN" )
    # Every TPL is passed explicitly (--with-X=ROOT or --without-X) rather
    # than relying on MOAB's own autodetection.
    local t opt
    for t in hdf5 netcdf pnetcdf metis parmetis zoltan tempestremap; do
        opt="$t"
        if tpl_on "$t"; then
            args+=( "--with-$opt=$(tpl_root "$t")" )
        else
            args+=( "--without-$opt" )
        fi
    done
    if tpl_on eigen3; then
        args+=( "--with-eigen3=$(eigen3_include_dir)" )
    else
        args+=( "--without-eigen3" )
    fi
    local lf; lf="$(tpl_link_flags hdf5 netcdf pnetcdf metis parmetis zoltan tempestremap)"
    [[ -n "$lf" ]] && args+=( "LDFLAGS=$lf" )
    # MOAB's configure links a static-only libhdf5.a without the libraries
    # HDF5 itself needs (e.g. -lsz when built with szip/libaec); add them.
    if tpl_on hdf5 && [[ "$(tpl_mode hdf5)" == "path" ]]; then
        local h5r h5l h5x
        h5r="$(tpl_root hdf5)"; h5l="$(_tpl_libdir "$h5r" hdf5)"
        if [[ -f "$h5l/libhdf5.a" ]] && ! compgen -G "$h5l/libhdf5.so*" >/dev/null && ! compgen -G "$h5l/libhdf5.*dylib" >/dev/null; then
            h5x="$(_hdf5_extra_libs "$h5r")"; h5x="${h5x%% }"
            [[ -n "$h5x" ]] && args+=( "LIBS=$h5x" )
        fi
    fi
    args+=(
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
    # Installed executables/libs keep finding shared TPLs outside the default
    # loader path (our shared builds, distro libs in per-flavor dirs).
    args+=( "-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON" )
    # MOAB's CMake builds every test executable by default (~10 GB of build
    # tree with all TPLs); only build them when --check will run them.
    if [[ "$RUN_CHECK" == "yes" ]]; then args+=( "-DENABLE_TESTING=ON" ); else args+=( "-DENABLE_TESTING=OFF" ); fi
    if [[ "$SERIAL_BUILD" == "yes" ]]; then
        args+=( "-DENABLE_MPI=OFF" )
    else
        args+=( "-DENABLE_MPI=ON" )
        [[ -n "${MPI_ROOT:-}" ]] && args+=( "-DMPI_HOME=$MPI_ROOT" )
    fi
    if tpl_on hdf5; then
        args+=( "-DENABLE_HDF5=ON" "-DHDF5_ROOT=$(tpl_root hdf5)" )
    else
        args+=( "-DENABLE_HDF5=OFF" )
    fi
    if tpl_on netcdf; then
        args+=( "-DENABLE_NETCDF=ON" "-DNETCDF_DIR=$(tpl_root netcdf)" )
    else
        args+=( "-DENABLE_NETCDF=OFF" )
    fi
    if tpl_on pnetcdf; then
        args+=( "-DENABLE_PNETCDF=ON" "-DPNETCDF_DIR=$(tpl_root pnetcdf)" )
    else
        args+=( "-DENABLE_PNETCDF=OFF" )
    fi
    if tpl_on metis; then
        args+=( "-DENABLE_METIS=ON" "-DMETIS_DIR=$(tpl_root metis)" )
    else
        args+=( "-DENABLE_METIS=OFF" )
    fi
    if tpl_on parmetis; then
        args+=( "-DENABLE_PARMETIS=ON" "-DPARMETIS_DIR=$(tpl_root parmetis)" )
    else
        args+=( "-DENABLE_PARMETIS=OFF" )
    fi
    # Older MOAB spells the option ENABLE_EIGEN3 and takes the headers from
    # EIGEN3_DIR; MOAB main spells it ENABLE_EIGEN and finds Eigen through
    # Eigen3Config.cmake (Eigen3_DIR), with EIGEN3_INCLUDE_DIR as the fallback
    # for a headers-only Eigen. Pass only what this source defines.
    local eopt=ENABLE_EIGEN
    grep -Eq '^[[:space:]]*option[[:space:]]*\([[:space:]]*ENABLE_EIGEN3[[:space:]]' "$MOAB_SRC_DIR/CMakeLists.txt" 2>/dev/null \
        && eopt=ENABLE_EIGEN3
    if tpl_on eigen3; then
        args+=( "-D$eopt=ON" )
        if [[ "$eopt" == ENABLE_EIGEN3 ]]; then
            args+=( "-DEIGEN3_DIR=$(eigen3_include_dir)" )
        else
            local ecd; ecd="$(eigen3_cmake_dir)"
            if [[ -n "$ecd" ]]; then args+=( "-DEigen3_DIR=$ecd" )
            else args+=( "-DEIGEN3_INCLUDE_DIR=$(eigen3_include_dir)" ); fi
        fi
    else
        args+=( "-D$eopt=OFF" )
    fi
    if tpl_on tempestremap; then
        args+=( "-DENABLE_TEMPESTREMAP=ON" "-DTEMPESTREMAP_DIR=$(tpl_root tempestremap)" )
    else
        args+=( "-DENABLE_TEMPESTREMAP=OFF" )
    fi
    if tpl_on zoltan; then
        args+=( "-DENABLE_ZOLTAN=ON" "-DZOLTAN_DIR=$(tpl_root zoltan)" )
    else
        args+=( "-DENABLE_ZOLTAN=OFF" )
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
# MPI implementation behind the resolved wrappers, as a Spack package name.
detect_mpi_provider() {
    if detect_cray_env && [[ -z "${MPI_ROOT:-}" ]]; then printf 'cray-mpich'; return 0; fi
    if "$CC_BIN" -showme:version >/dev/null 2>&1; then printf 'openmpi'; return 0; fi
    local show; show="$("$CC_BIN" -show 2>/dev/null || true)"
    case "$show" in
        *mpich*|*MPICH*) printf 'mpich'; return 0 ;;
        *intel*|*impi*)  printf 'intel-oneapi-mpi'; return 0 ;;
        *mvapich*)       printf 'mvapich2'; return 0 ;;
    esac
    case "${MPI_ROOT:-}$CC_BIN" in
        *openmpi*) printf 'openmpi' ;; *mvapich*) printf 'mvapich2' ;;
        *mpich*)   printf 'mpich' ;;   *)         printf 'mpi' ;;   # virtual: let Spack choose
    esac
}

# Emit a Spack spec equivalent to the resolved configuration, using the
# variants of Spack's builtin "moab" package (mpi, hdf5, netcdf, pnetcdf,
# zoltan, eigen, metis, parmetis, tempest, shared, debug). Doesn't run Spack.
# TPL versions are left to Spack's concretizer (its moab@5.5:/master pins
# tempestremap@2.2); pin them by hand if you need reproducibility.
#
# Compiler family mapping (E3SM CIME -> Spack): gnu -> gcc, nvidia -> nvhpc,
# cray -> cce; intel, oneapi, aocc, nvhpc pass through.
_spack_onoff() { if tpl_on "$1"; then printf '+%s' "$2"; else printf '~%s' "$2"; fi; }
print_spack_spec() {
    local spack_compiler="$COMPILER_FAMILY"
    case "$COMPILER_FAMILY" in
        gnu)     spack_compiler="gcc" ;;
        nvidia)  spack_compiler="nvhpc" ;;
        cray)    spack_compiler="cce" ;;
    esac
    local v=() deps=() notes=()
    if [[ "$SERIAL_BUILD" == "yes" ]]; then v+=( "~mpi" ); else v+=( "+mpi" ); fi
    v+=( "$(_spack_onoff hdf5 hdf5)" "$(_spack_onoff netcdf netcdf)" )
    [[ "$SERIAL_BUILD" != "yes" ]] && v+=( "$(_spack_onoff pnetcdf pnetcdf)" )
    v+=( "$(_spack_onoff zoltan zoltan)" "$(_spack_onoff eigen3 eigen)" "$(_spack_onoff metis metis)" )
    [[ "$SERIAL_BUILD" != "yes" ]] && v+=( "$(_spack_onoff parmetis parmetis)" )
    if tpl_on tempestremap; then
        if tpl_on hdf5 && tpl_on netcdf; then
            v+=( "+tempest" )
        else
            notes+=( "TempestRemap left out: Spack's moab allows +tempest only together with +hdf5 +netcdf" )
        fi
    fi
    [[ "$ENABLE_SHARED" == "yes" ]] && v+=( "+shared" )
    [[ "$ENABLE_DEBUG" == "yes" ]] && v+=( "+debug" )
    if [[ "$SERIAL_BUILD" != "yes" ]]; then
        local mpi; mpi="$(detect_mpi_provider)"
        [[ "$mpi" != "mpi" ]] && deps+=( "^$mpi" )
        tpl_on hdf5 && deps+=( "^hdf5+mpi" )
    else
        tpl_on hdf5 && deps+=( "^hdf5~mpi" )
    fi

    printf '# Spack spec for MOAB matching this %s-profile%s%s configuration.\n' \
        "$PROFILE" "${MACHINE_NAME:+ / --machine=$MACHINE_NAME}" "${COMPILER_FAMILY:+ / --compiler=$COMPILER_FAMILY}"
    printf '# Variants are those of Spack'"'"'s builtin "moab" package.\n#\n# Usage:\n'
    printf '#     spack install $(install-moab.sh --print-spack-spec [...same flags...] | grep -v "^#")\n#\n'
    printf '# TPL versions are left to Spack'"'"'s concretizer; pin them when reproducibility\n'
    printf '# matters, e.g. ^hdf5@1.14.3 ^netcdf-c@4.9.2 ^parallel-netcdf@1.12.3.\n'
    local n
    for n in ${notes[@]+"${notes[@]}"}; do printf '# NOTE: %s\n' "$n"; done
    local lines=( "moab@master ${v[*]}" )
    [[ -n "$spack_compiler" ]] && lines+=( "%$spack_compiler" )
    lines+=( ${deps[@]+"${deps[@]}"} )
    printf '%s' "${lines[0]}"
    local k
    for (( k = 1; k < ${#lines[@]}; k++ )); do printf ' \\\n    %s' "${lines[$k]}"; done
    printf '\n'
    return 0
}

# Hash the planned configure args so we can detect when the user changed flags
# between runs and force a re-configure even with --reconfigure not set.
moab_args_fingerprint() {
    local payload t
    case "$BUILD_SYSTEM" in
        autotools) payload="autotools|src=$(moab_src_hash)|$(moab_autotools_args)" ;;
        cmake)     payload="cmake|src=$(moab_src_hash)|$(moab_cmake_args)" ;;
    esac
    # A rebuilt TPL (same path, different bits) must also force MOAB to
    # reconfigure + rebuild from scratch.
    for t in $ALL_TPLS; do
        [[ "$(tpl_mode "$t")" == "build" ]] && payload="$payload|$t=$(tpl_fingerprint "$t")"
    done
    printf '%s' "$payload" | _hash_stdin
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
            ( cd "$MOAB_BUILD_DIR" && make install ) || return 1
            add_moab_make_rpath "$PREFIX_PATH/lib/moab.make"
            ;;
        cmake)
            cmake --build "$MOAB_BUILD_DIR" --parallel "$JOBS" || return 1
            if [[ "$RUN_CHECK" == "yes" ]]; then
                ( cd "$MOAB_BUILD_DIR" && ctest --output-on-failure -j"$JOBS" ) || true
            fi
            cmake --install "$MOAB_BUILD_DIR" || return 1
            fixup_cmake_moab_make "$PREFIX_PATH/lib/moab.make"
            add_moab_make_rpath "$PREFIX_PATH/lib/moab.make"
            ;;
    esac
}
# A Makefile linking with $(MOAB_LIBS_LINK) against a shared libMOAB needs a
# run-time path to it (a CMake consumer gets one from CMake). MOAB versions
# whose moab.make sets MOAB_RPATH do this themselves; for older ones, append it.
add_moab_make_rpath() {
    local f="$1"
    [[ "$ENABLE_SHARED" == yes && -f "$f" ]] || return 0
    grep -q '^MOAB_RPATH' "$f" && return 0
    grep -q 'added by install-moab.sh: rpath' "$f" && return 0
    {
        echo ''
        echo '# added by install-moab.sh: rpath to the shared libMOAB'
        echo 'MOAB_LIBS_LINK += -Wl,-rpath,$(MOAB_LIBDIR)'
        echo 'DAGMC_LIBS_LINK += -Wl,-rpath,$(MOAB_LIBDIR)'
    } >> "$f"
    log "added an rpath for the shared libMOAB to $f"
}
# MOAB's CMake build writes lib/moab.make from moab.make.cmake, and the
# installed copy is broken in three ways: CMake list variables are pasted
# verbatim, so library lists are ';'-separated (the shell then runs each
# library as a command when a Makefile uses $(MOAB_LIBS_LINK)); disabled
# TPLs leave bare "-I" flags; and it still points MOAB_INCLUDES/MOAB_LIBDIR
# at the source and build trees (the install-time override it mentions never
# happens). Repair the installed copy so downstream Makefiles work.
fixup_cmake_moab_make() {
    local f="$1" libdir
    [[ -f "$f" ]] || return 0
    libdir="$(dirname "$f")"
    awk -v src="-I$MOAB_SRC_DIR/src" -v bdir="$MOAB_BUILD_DIR" \
        -v blib="$MOAB_BUILD_DIR/lib" -v inc="-I$PREFIX_PATH/include" -v lib="$libdir" '
        function repl(str, from, to,    k, out) {
            out = ""
            while ((k = index(str, from)) > 0) { out = out substr(str, 1, k - 1) to; str = substr(str, k + length(from)) }
            return out str
        }
        /^[A-Z_]+[ \t]*\+?=/ { invar = 1 }
        invar {
            gsub(/;/, " ")
            while (gsub(/-I[ \t]+-/, "-")) {}
            gsub(/-I[ \t]*$/, "")
            gsub(/-I[ \t]+\\$/, "\\")
            $0 = repl($0, blib, lib)
            $0 = repl($0, src, inc)
            # drop every remaining token that points into the build tree
            n = split($0, tok, /[ \t]+/); line = ""
            for (k = 1; k <= n; k++) {
                if (tok[k] == "") continue
                if (index(tok[k], bdir) == 1 || index(tok[k], "-I" bdir) == 1 || index(tok[k], "-L" bdir) == 1) continue
                line = line (line == "" ? "" : " ") tok[k]
            }
            lead = ($0 ~ /^[ \t]/) ? "                " : ""
            $0 = lead line
        }
        { print; invar = ($0 ~ /\\$/) ? invar : 0 }
    ' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
    log "repaired CMake-generated $f (';'-separated lists, empty -I flags, build-tree paths)"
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
    local t r lib
    for t in $ALL_TPLS; do
        tpl_on "$t" || continue
        r="$(tpl_root "$t")"
        any_exist $(tpl_root_headers "$t" | sed "s|^|$r/|")
        case "$t" in
            eigen3) continue ;;
            hdf5) lib=hdf5 ;; netcdf) lib=netcdf ;; pnetcdf) lib=pnetcdf ;;
            metis) lib=metis ;; parmetis) lib=parmetis ;; zoltan) lib=zoltan ;;
            tempestremap) lib=TempestRemap ;;
        esac
        # lib/, lib64/, or a multiarch dir (a root of /usr has its libs in
        # /usr/lib/x86_64-linux-gnu); first match of each pattern, if any
        any_exist $(compgen -G "$r/lib/lib$lib.*" | head -1) $(compgen -G "$r/lib64/lib$lib.*" | head -1) \
                  $(compgen -G "$r/lib/*-linux-gnu/lib$lib.*" | head -1) "$r/lib/lib$lib.a"
    done
    log "MOAB:"
    must_exist "$PREFIX_PATH/include/moab/Core.hpp"
    any_exist  "$PREFIX_PATH/lib/libMOAB.a" \
               "$PREFIX_PATH/lib/libMOAB.so" \
               "$PREFIX_PATH/lib/libMOAB.dylib" \
               "$PREFIX_PATH/lib64/libMOAB.a" \
               "$PREFIX_PATH/lib64/libMOAB.so"
    if [[ "$ok_all" == "yes" ]]; then
        ok "verification PASSED"
    else
        die "verification flagged missing artifacts (see warnings above)" 3
    fi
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
    log "Build mode      : serial (--serial-build; MPI, PnetCDF, ParMETIS, Zoltan skipped)"
else
    log "Build mode      : parallel"
    log "MPI_ROOT        : ${MPI_ROOT:-(unset; using PATH-based MPI wrappers)}"
fi
log "Default TPLs    : $(default_tpl_set) ($PROFILE profile)${DOWNLOAD_ALL:+; --download-all: $DOWNLOAD_ALL}"
for _t in $ALL_TPLS; do
    case "$(tpl_mode "$_t")" in
        off)     log "$(printf '%-16s' "$(tpl_display_name "$_t")"): off [$(tpl_src "$_t")]" ;;
        path)    log "$(printf '%-16s' "$(tpl_display_name "$_t")"): $(tpl_root "$_t") [$(tpl_src "$_t")]" ;;
        build)   log "$(printf '%-16s' "$(tpl_display_name "$_t")"): build $(tpl_version "$_t") -> $(tpl_root "$_t") [$(tpl_src "$_t")]" ;;
        bundled) log "$(printf '%-16s' "$(tpl_display_name "$_t")"): from ParMETIS build -> $(tpl_root "$_t")" ;;
    esac
done; unset _t
[[ -n "${BLASLAPACK_ROOT:-}" ]] && log "BLASLAPACK_ROOT : $BLASLAPACK_ROOT"
log "TPL mirror      : $TPL_MIRROR"
log "Downloader      : ${DOWNLOADER:-none-found}"
log "Reuse TPLs      : $REUSE_TPLS"
log "Tail TPL logs   : $TAIL_LOGS"
log "Per-TPL retries : $TPL_MAX_ATTEMPTS  (download retries: $DOWNLOAD_RETRIES)"

report_state() {
    section "Resume state"
    local tpl
    for tpl in $ALL_TPLS; do
        local line
        case "$(tpl_mode "$tpl")" in
            off)     line="disabled [$(tpl_src "$tpl")]" ;;
            path)    line="pre-installed at $(tpl_root "$tpl") [$(tpl_src "$tpl")]" ;;
            bundled) line="provided by the ParMETIS build at $(tpl_root "$tpl")" ;;
            build)
                if [[ -e "$(tpl_install_marker "$tpl")" ]]; then
                    local have_fp=""
                    [[ -f "$(tpl_extras_stamp "$tpl")" ]] && have_fp="$(cat "$(tpl_extras_stamp "$tpl")")"
                    if [[ "$REUSE_TPLS" != "yes" ]]; then
                        line="installed, --no-reuse-tpls -- WILL REBUILD [$(tpl_src "$tpl")]"
                    elif [[ "$(tpl_fingerprint "$tpl")" != "$have_fp" ]]; then
                        line="installed but configuration changed -- WILL REBUILD [$(tpl_src "$tpl")]"
                    else
                        line="installed at $(tpl_install_dir "$tpl") -- WILL SKIP [$(tpl_src "$tpl")]"
                    fi
                else
                    line="not installed -- WILL BUILD $(tpl_display_name "$tpl") $(tpl_version "$tpl") [$(tpl_src "$tpl")]"
                fi
                ;;
        esac
        log "  $(printf '%-13s' "$tpl"): $line"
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

# Machine-readable resolved plan (used by suggest_configuration.sh): one
# "key<TAB>value" line per setting, and one
# "tpl<TAB>name<TAB>mode<TAB>root<TAB>source<TAB>version" line per TPL.
if [[ "$PRINT_PLAN" == "yes" ]]; then
    _pl() { printf '%s\t%s\n' "$1" "$2"; }
    _pl plan_version 1
    _pl profile "$PROFILE"
    _pl e3sm_local_fallback "${E3SM_LOCAL_FALLBACK:-no}"
    _pl machine "${MACHINE_NAME:-}"
    _pl compiler_family "${COMPILER_FAMILY:-}"
    _pl e3sm_name "${MACHINE_META_E3SM_NAME:-}"
    _pl last_validated "${MACHINE_META_LAST_VALIDATED:-}"
    _pl module_hint "${MACHINE_META_STANDALONE_HINT:-}"
    _pl machine_notes "${MACHINE_META_NOTES:-}"
    _pl cray "$(detect_cray_env && echo yes || echo no)"
    _pl build_system "$BUILD_SYSTEM"
    _pl serial "$SERIAL_BUILD"
    _pl cc "$CC_BIN"; _pl cxx "$CXX_BIN"; _pl fc "$FC_BIN"; _pl f77 "$F77_BIN"
    _pl mpi_root "${MPI_ROOT:-}"
    _pl shared "$ENABLE_SHARED"; _pl static "$ENABLE_STATIC"
    _pl debug "$ENABLE_DEBUG"; _pl optimize "$ENABLE_OPTIMIZE"
    _pl prefix "$PREFIX_PATH"; _pl tpl_prefix "$TPL_PREFIX"
    _pl build_dir "$BUILD_DIR"; _pl src_dir "$MOAB_SRC_DIR"
    _pl src_managed "$([[ "${_USER_SET_MOAB_SRC:-no}" == "yes" ]] && echo no || echo yes)"
    _pl moab_repo "$MOAB_REPO_URL"; _pl moab_branch "$MOAB_BRANCH"
    _pl tpl_mirror "$TPL_MIRROR"
    _pl with_e3sm_tpls "${WITH_E3SM_TPLS:-profile}"; _pl download_all "$DOWNLOAD_ALL"
    _pl default_tpls "$(default_tpl_set)"
    for _t in $ALL_TPLS; do
        _u=""
        [[ "$(tpl_mode "$_t")" == "build" ]] && { _u="$(tpl_git_repo "$_t")"; [[ -n "$_u" ]] || _u="$(tpl_url "$_t")"; }
        printf 'tpl\t%s\t%s\t%s\t%s\t%s\t%s\n' "$_t" "$(tpl_mode "$_t")" "$(tpl_root "$_t")" "$(tpl_src "$_t")" "$(tpl_version "$_t")" "$_u"
    done
    exit 0
fi

if [[ "$DRY_RUN" == "yes" ]]; then
    mkdir -p "$BUILD_DIR" "$TPL_PREFIX" "$MOAB_BUILD_DIR" 2>/dev/null || true
    report_state
    log ""
    log "Per-TPL recipes (would run, in order):"
    for tpl in ${TPL_LIST[@]+"${TPL_LIST[@]}"}; do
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
for tpl in ${TPL_LIST[@]+"${TPL_LIST[@]}"}; do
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
tpl_on eigen3 && log "  export EIGEN_ROOT=$(tpl_root eigen3)"
for _t in hdf5 netcdf pnetcdf metis parmetis zoltan tempestremap; do
    tpl_on "$_t" && log "  export $(tpl_env_canonical "$_t")=$(tpl_root "$_t")"
done; unset _t
exit 0
