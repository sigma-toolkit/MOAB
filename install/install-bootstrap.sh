#!/usr/bin/env bash
#
# install-bootstrap.sh -- self-fetching wrapper for MOAB's install-moab.sh
# (general-purpose / standalone MOAB users).
#
# Designed for the curl|bash handoff pattern, so a user can install MOAB
# (and the third-party libraries it needs) with a single invocation and no
# manual file shuffling. Fetches only what general MOAB users need -- NOT
# the E3SM-profile extras (scripts/e3sm_env.py, CONTRIBUTING-MACHINES.md).
#
# E3SM users: use install-bootstrap-e3sm.sh instead, which also fetches the
# E3SM env-resolution helper, defaults to --profile=e3sm, and validates
# --e3sm-root up front.
#
# Usage (one-liner):
#
#     curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap.sh \
#         | bash -s -- --machine=auto --dry-run
#
# Or save and run:
#
#     curl -fsSLo install-bootstrap.sh \
#         https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap.sh
#
#     # Default: builds HDF5, METIS and Eigen3 from source; all other TPLs
#     # are optional (MPI comes from your environment)
#     bash install-bootstrap.sh --machine=auto
#
#     # Use libraries you already have (<TPL>_PATH > <TPL>_DIR > <TPL>_ROOT,
#     # or --<tpl>-root=PATH); anything missing is built
#     HDF5_DIR=/opt/hdf5 NETCDF_DIR=/opt/netcdf bash install-bootstrap.sh
#
#     # Everything from source, or the E3SM stack on top of the defaults
#     bash install-bootstrap.sh --download-all
#     bash install-bootstrap.sh --with-e3sm-tpls
#
#     # Serial (no MPI): PnetCDF/ParMETIS/Zoltan are skipped; HDF5/NetCDF-4
#     # (given or built) are serial builds
#     bash install-bootstrap.sh --serial-build
#
# Configuration: CLI flags (preferred for the curl|bash pattern -- args
# survive the pipe naturally) OR env vars. Flags take precedence over env.
#
#     --bootstrap-branch=NAME     Branch / tag to fetch       (default: main)
#     --bootstrap-repo=URL        Raw-URL base for the repo   (default: GitHub sigma-toolkit/MOAB)
#     --bootstrap-dir=PATH        Where to download install/  (default: $PWD/install)
#     --bootstrap-refresh         Force re-download even if cache present
#
#     INSTALL_MOAB_BRANCH         (same; env-var fallback)
#     INSTALL_MOAB_REPO_RAW_URL   (same)
#     INSTALL_MOAB_DIR            (same)
#     INSTALL_MOAB_REFRESH=yes    (same)
#
# Important: env vars set BEFORE 'curl' do NOT propagate to the piped bash.
# Use --bootstrap-* flags for the curl|bash pattern, e.g.:
#
#     curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/myfork-branch/install/install-bootstrap.sh \
#         | bash -s -- --bootstrap-branch=myfork-branch --machine=auto
#
# (The bootstrap intercepts its own --bootstrap-* flags and forwards the
# rest to install-moab.sh.)
#
# Examples:
#
#     # Fetch from a fork's branch (one-liner, args survive the pipe)
#     curl -fsSL https://raw.githubusercontent.com/myuser/MOAB/refs/heads/main/install/install-bootstrap.sh \
#         | bash -s -- --bootstrap-repo=https://raw.githubusercontent.com/myuser/MOAB \
#                      --machine=auto
#
#     # Pin to a release branch
#     curl -fsSL .../install-bootstrap.sh \
#         | bash -s -- --bootstrap-branch=release-v5.6.0 --machine=auto
#
#     # Cache install/ in $HOME so re-runs across build dirs share one copy
#     curl -fsSL .../install-bootstrap.sh \
#         | bash -s -- --bootstrap-dir=$HOME/.local/share/moab-installer \
#                      --machine=auto

set -euo pipefail

BOOT_LABEL="install-bootstrap"
BOOT_SELF="${BASH_SOURCE[0]:-$0}"

BOOT_FILES=(
    "install-moab.sh"
    "INSTALL-MOAB.md"
    "scripts/bootstrap-common.sh"
)
BOOT_EXEC_FILES=(
    "install-moab.sh"
)

# Load the shared fetch/cache/exec helper. Use the local copy when run from
# an already-checked-out install/ directory (the common case for MOAB
# development); otherwise fetch it over the network first, since the
# curl|bash one-liner has nothing on disk yet to source from.
_common_local="$(dirname "$BOOT_SELF")/scripts/bootstrap-common.sh"
if [[ -f "$_common_local" ]]; then
    # shellcheck disable=SC1091
    source "$_common_local"
else
    _boot_branch="${INSTALL_MOAB_BRANCH:-main}"
    _boot_repo="${INSTALL_MOAB_REPO_RAW_URL:-https://raw.githubusercontent.com/sigma-toolkit/MOAB}"
    for _a in "$@"; do
        case "$_a" in
            --bootstrap-branch=*) _boot_branch="${_a#*=}" ;;
            --bootstrap-repo=*)   _boot_repo="${_a#*=}" ;;
        esac
    done
    _common_tmp="$(mktemp -t bootstrap-common.XXXXXX.sh)"
    trap 'rm -f "$_common_tmp"' EXIT
    if command -v curl >/dev/null 2>&1; then
        _get() { curl -fsSL -o "$_common_tmp" "$1" 2>/dev/null; }
    elif command -v wget >/dev/null 2>&1; then
        _get() { wget -q -O "$_common_tmp" "$1"; }
    else
        echo "[$BOOT_LABEL] ERROR: neither 'curl' nor 'wget' is on PATH; install one and retry" >&2
        exit 1
    fi
    # Try the name as a branch first (refs/heads/ stays unambiguous for names
    # containing slashes), then as given: a tag, commit or full ref.
    _common_path="install/scripts/bootstrap-common.sh"
    _get "$_boot_repo/refs/heads/$_boot_branch/$_common_path" \
        || _get "$_boot_repo/$_boot_branch/$_common_path" \
        || { echo "[$BOOT_LABEL] ERROR: failed to fetch $_common_path for '$_boot_branch' from $_boot_repo" >&2; exit 1; }
    # shellcheck disable=SC1090
    source "$_common_tmp"
    # Sourced content is in memory now; remove the temp file here because
    # bootstrap_run exec's install-moab.sh and an EXIT trap would never fire.
    rm -f "$_common_tmp"; trap - EXIT
    # Make bootstrap_run fetch from the same repo/branch this stub used, so a
    # stale bootstrap-common.sh default can't send it somewhere else.
    INSTALL_MOAB_BRANCH="$_boot_branch"
    INSTALL_MOAB_REPO_RAW_URL="$_boot_repo"
    unset _boot_branch _boot_repo _a _common_path _common_tmp
    unset -f _get
fi
unset _common_local

bootstrap_run "$@"
