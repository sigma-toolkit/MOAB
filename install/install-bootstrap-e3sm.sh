#!/usr/bin/env bash
#
# install-bootstrap-e3sm.sh -- self-fetching wrapper for MOAB's
# install-moab.sh (E3SM users).
#
# Same curl|bash handoff pattern as install-bootstrap.sh, but for the E3SM
# audience: also fetches the E3SM env-resolution helper and
# CONTRIBUTING-MACHINES.md, and defaults to --profile=e3sm (a plain
# --profile=standalone later in argv still wins).
#
# --e3sm-root=PATH/$E3SM_ROOT is optional -- install-moab.sh's preferred
# query_machine_env tier self-bootstraps E3SM's config from GitHub when it's
# omitted (requires git, python3 >= 3.9, network). It's required only if
# that tier is unavailable and install-moab.sh falls back to the bundled
# e3sm_env.py, which has no fetch capability. See INSTALL-MOAB.md's
# "E3SM env resolution" section.
#
# General MOAB users without an E3SM checkout: use install-bootstrap.sh
# instead, which skips these E3SM-only extras.
#
# Usage (one-liner):
#
#     curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap-e3sm.sh \
#         | bash -s -- --machine=pm-cpu --dry-run
#
# Or save and run:
#
#     curl -fsSLo install-bootstrap-e3sm.sh \
#         https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap-e3sm.sh
#
#     bash install-bootstrap-e3sm.sh --machine=pm-cpu
#     # Or with a local checkout:
#     bash install-bootstrap-e3sm.sh --e3sm-root=$E3SM_ROOT --machine=pm-cpu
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
# Use --bootstrap-* flags for the curl|bash pattern (see install-bootstrap.sh
# for the full set of examples; they apply here identically).

set -euo pipefail

BOOT_LABEL="install-bootstrap-e3sm"
BOOT_SELF="${BASH_SOURCE[0]:-$0}"

BOOT_FILES=(
    "install-moab.sh"
    "INSTALL-MOAB.md"
    "CONTRIBUTING-MACHINES.md"
    "scripts/bootstrap-common.sh"
    "scripts/e3sm_env.py"
)
BOOT_EXEC_FILES=(
    "install-moab.sh"
    "scripts/e3sm_env.py"
)
BOOT_EXTRA_FORWARD_ARGS=( "--profile=e3sm" )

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
    unset _boot_branch _boot_repo _a _common_path _common_tmp
    unset -f _get
fi
unset _common_local

bootstrap_run "$@"
