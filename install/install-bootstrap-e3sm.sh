#!/usr/bin/env bash
#
# install-bootstrap-e3sm.sh -- self-fetching wrapper for MOAB's
# install-moab.sh (E3SM users).
#
# Same curl|bash handoff pattern as install-bootstrap.sh, but for the E3SM
# audience: also fetches the E3SM env-resolution helper and
# CONTRIBUTING-MACHINES.md, defaults to --profile=e3sm (a plain
# --profile=standalone later in argv still wins), and validates
# --e3sm-root/$E3SM_ROOT up front so a missing checkout fails fast instead
# of after a network fetch.
#
# General MOAB users without an E3SM checkout: use install-bootstrap.sh
# instead, which skips these E3SM-only extras.
#
# Usage (one-liner):
#
#     curl -fsSL https://bitbucket.org/fathomteam/moab/raw/master/install/install-bootstrap-e3sm.sh \
#         | bash -s -- --e3sm-root=$E3SM_ROOT --machine=auto --dry-run
#
# Or save and run:
#
#     curl -fsSLo install-bootstrap-e3sm.sh \
#         https://bitbucket.org/fathomteam/moab/raw/master/install/install-bootstrap-e3sm.sh
#
#     bash install-bootstrap-e3sm.sh --e3sm-root=$E3SM_ROOT --machine=pm-cpu
#
# Configuration: CLI flags (preferred for the curl|bash pattern -- args
# survive the pipe naturally) OR env vars. Flags take precedence over env.
#
#     --bootstrap-branch=NAME     Branch / tag to fetch       (default: master)
#     --bootstrap-repo=URL        Raw-URL base for the repo   (default: bitbucket fathomteam/moab)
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

# Fail fast, before any network fetch, if the one thing this wrapper adds
# over install-bootstrap.sh -- an E3SM checkout -- wasn't given. Skip this
# check for --bootstrap-help, which bootstrap_run handles itself below.
_e3sm_root_check="${E3SM_ROOT:-}"
_e3sm_help_requested="no"
for _a in "$@"; do
    case "$_a" in
        --e3sm-root=*)   _e3sm_root_check="${_a#*=}" ;;
        --bootstrap-help) _e3sm_help_requested="yes" ;;
    esac
done
if [[ -z "$_e3sm_root_check" && "$_e3sm_help_requested" != "yes" ]]; then
    echo "[$BOOT_LABEL] ERROR: requires --e3sm-root=PATH or \$E3SM_ROOT (an E3SM checkout containing cime_config/machines/config_machines.xml)" >&2
    exit 1
fi
unset _e3sm_root_check _e3sm_help_requested _a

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
    _boot_branch="${INSTALL_MOAB_BRANCH:-master}"
    _boot_repo="${INSTALL_MOAB_REPO_RAW_URL:-https://bitbucket.org/fathomteam/moab/raw}"
    for _a in "$@"; do
        case "$_a" in
            --bootstrap-branch=*) _boot_branch="${_a#*=}" ;;
            --bootstrap-repo=*)   _boot_repo="${_a#*=}" ;;
        esac
    done
    _common_url="$_boot_repo/$_boot_branch/install/scripts/bootstrap-common.sh"
    _common_tmp="$(mktemp -t bootstrap-common.XXXXXX.sh)"
    trap 'rm -f "$_common_tmp"' EXIT
    if command -v curl >/dev/null 2>&1; then
        curl -fsSL -o "$_common_tmp" "$_common_url" \
            || { echo "[$BOOT_LABEL] ERROR: failed to fetch $_common_url" >&2; exit 1; }
    elif command -v wget >/dev/null 2>&1; then
        wget -q -O "$_common_tmp" "$_common_url" \
            || { echo "[$BOOT_LABEL] ERROR: failed to fetch $_common_url" >&2; exit 1; }
    else
        echo "[$BOOT_LABEL] ERROR: neither 'curl' nor 'wget' is on PATH; install one and retry" >&2
        exit 1
    fi
    # shellcheck disable=SC1090
    source "$_common_tmp"
    unset _boot_branch _boot_repo _a _common_url _common_tmp
fi
unset _common_local

bootstrap_run "$@"
