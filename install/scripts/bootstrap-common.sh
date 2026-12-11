#!/usr/bin/env bash
#
# bootstrap-common.sh -- shared fetch/cache/exec logic for the thin
# install-bootstrap*.sh wrappers. Sourced, not run directly.
#
# Kept separate from the wrappers so install-bootstrap.sh (general MOAB
# users) and install-bootstrap-e3sm.sh (E3SM users) can each fetch only the
# files their audience needs -- e.g. standalone users never download
# scripts/e3sm_env.py -- while sharing one fetch/cache/retry implementation.
#
# The including wrapper must set, before sourcing this file and calling
# bootstrap_run "$@":
#
#   BOOT_LABEL              log/die prefix, e.g. "install-bootstrap"
#   BOOT_SELF                "${BASH_SOURCE[0]:-$0}" of the *wrapper* itself
#                            (used for --bootstrap-help, which prints the
#                            wrapper's own header comment)
#   BOOT_FILES               array: install/-relative files to fetch
#   BOOT_EXEC_FILES          array: subset of BOOT_FILES to chmod +x
#   BOOT_EXTRA_FORWARD_ARGS  (optional) array: args prepended to the
#                            forwarded argv before exec'ing install-moab.sh,
#                            e.g. ( "--profile=e3sm" ). A user's own
#                            explicit flag of the same kind appears later in
#                            argv and wins, matching install-moab.sh's
#                            "last flag wins" convention.

boot_log() { printf '[%s] %s\n' "$BOOT_LABEL" "$*" >&2; }
boot_die() { printf '[%s] ERROR: %s\n' "$BOOT_LABEL" "$*" >&2; exit 1; }

bootstrap_run() {
    # Defaults (env vars seed the value; CLI flags override below)
    local BRANCH="${INSTALL_MOAB_BRANCH:-main}"
    local REPO_RAW_URL="${INSTALL_MOAB_REPO_RAW_URL:-https://raw.githubusercontent.com/sigma-toolkit/MOAB}"
    local INSTALL_DIR="${INSTALL_MOAB_DIR:-$PWD/install}"
    local REFRESH="${INSTALL_MOAB_REFRESH:-no}"

    # Intercept --bootstrap-* flags; pass the rest to install-moab.sh via exec.
    local -a FORWARDED_ARGS=()
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --bootstrap-branch=*)   BRANCH="${1#*=}" ;;
            --bootstrap-repo=*)     REPO_RAW_URL="${1#*=}" ;;
            --bootstrap-dir=*)      INSTALL_DIR="${1#*=}" ;;
            --bootstrap-refresh)    REFRESH=yes ;;
            --bootstrap-help)
                sed -n '1,/^set -euo pipefail$/p' "$BOOT_SELF" \
                    | sed 's/^# \?//; /^set -euo/d; /^#!/d'
                exit 0
                ;;
            *) FORWARDED_ARGS+=("$1") ;;
        esac
        shift
    done

    local URL_BASE="$REPO_RAW_URL/$BRANCH/install"

    # Print resolved config up-front so the user can spot "wrong branch" /
    # "wrong repo" mistakes before the fetch fails. Particularly useful when
    # the curl|bash pattern silently drops env vars (set before 'curl', not
    # 'bash') -- you'll see BRANCH=main here when you expected something
    # else, making it obvious to add --bootstrap-branch=NAME.
    boot_log "Bootstrap config:"
    boot_log "  branch     : $BRANCH"
    boot_log "  repo (raw) : $REPO_RAW_URL"
    boot_log "  cache dir  : $INSTALL_DIR"
    boot_log "  refresh    : $REFRESH"
    boot_log ""

    # Pick a downloader. Prefer curl (more common on HPC); fall back to wget.
    # Each fetch appends a cache-bust query string (?cb=<unix_ts>) so the
    # raw-URL CDN can't return a stale snapshot from a previous push. Without
    # this, a fresh push followed by a curl|bash one-liner can hit a cached
    # bootstrap that fetches files which no longer exist on the branch (404).
    _cb() { date +%s 2>/dev/null || echo $RANDOM; }
    if command -v curl >/dev/null 2>&1; then
        fetch() { curl -fsSL --retry 3 --retry-delay 2 -o "$1" "${2}?cb=$(_cb)"; }
    elif command -v wget >/dev/null 2>&1; then
        fetch() { wget -q --tries=3 --waitretry=2 -O "$1" "${2}?cb=$(_cb)"; }
    else
        boot_die "neither 'curl' nor 'wget' is on PATH; install one and retry"
    fi

    # Bash version sanity (install-moab.sh requires >= 3.2)
    if (( BASH_VERSINFO[0] < 3 )) || { (( BASH_VERSINFO[0] == 3 )) && (( BASH_VERSINFO[1] < 2 )); }; then
        boot_die "bash >= 3.2 required (you have $BASH_VERSION)"
    fi

    # Decide whether to reuse the cache. Reuse skips the download AND avoids
    # silently running stale scripts that were fetched from a different branch
    # / repo than the user is now requesting. The .bootstrap-source stamp is
    # written after each successful fetch and read here for source-of-truth
    # comparison.
    local STAMP_FILE="$INSTALL_DIR/.bootstrap-source"
    local SHOULD_REUSE="no"
    local cached_branch cached_repo
    if [[ -x "$INSTALL_DIR/install-moab.sh" && "$REFRESH" != "yes" ]]; then
        if [[ -f "$STAMP_FILE" ]]; then
            cached_branch="$(awk -F= '/^BRANCH=/{print $2; exit}' "$STAMP_FILE" 2>/dev/null || true)"
            cached_repo="$(awk -F= '/^REPO=/{print $2; exit}' "$STAMP_FILE" 2>/dev/null || true)"
            if [[ "$cached_branch" == "$BRANCH" && "$cached_repo" == "$REPO_RAW_URL" ]]; then
                SHOULD_REUSE="yes"
            else
                boot_log "Cache mismatch detected:"
                boot_log "  cached:    branch=$cached_branch repo=$cached_repo"
                boot_log "  requested: branch=$BRANCH repo=$REPO_RAW_URL"
                boot_log "  -> re-downloading"
            fi
        else
            # No stamp file = fetched by an older bootstrap version, OR the
            # directory was populated by hand. Treat as untrusted and re-download
            # once; the new fetch writes a stamp for next time.
            boot_log "Cache present at $INSTALL_DIR but has no source stamp"
            boot_log "  (probably from an older bootstrap version)"
            boot_log "  -> re-downloading once to write the stamp"
        fi
    fi

    if [[ "$SHOULD_REUSE" == "yes" ]]; then
        boot_log "Reusing cached install scripts at $INSTALL_DIR"
        boot_log "  (pass --bootstrap-refresh to force re-download from $URL_BASE)"
    else
        boot_log "Fetching install scripts from $URL_BASE"
        boot_log "  -> $INSTALL_DIR"
        mkdir -p "$INSTALL_DIR/scripts"
        # Prefer the explicit branch ref, which stays unambiguous for names
        # containing slashes; tags, commits and full refs are used as given.
        if fetch "$INSTALL_DIR/.ref-probe" "$REPO_RAW_URL/refs/heads/$BRANCH/install/install-moab.sh" 2>/dev/null; then
            URL_BASE="$REPO_RAW_URL/refs/heads/$BRANCH/install"
        fi
        rm -f "$INSTALL_DIR/.ref-probe"
        local f
        for f in "${BOOT_FILES[@]}"; do
            boot_log "  $f"
            fetch "$INSTALL_DIR/$f" "$URL_BASE/$f" \
                || boot_die "failed to fetch $f (check URL: $URL_BASE/$f)"
        done
        for f in "${BOOT_EXEC_FILES[@]}"; do
            chmod +x "$INSTALL_DIR/$f"
        done
        # Stamp the cache with the source so future invocations can detect
        # mismatch (different branch, different fork, etc.).
        {
            echo "BRANCH=$BRANCH"
            echo "REPO=$REPO_RAW_URL"
            echo "FETCHED_AT=$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || date -u)"
        } > "$STAMP_FILE"
        boot_log "Bootstrap complete."
    fi

    # Drop an injected default the user already passed verbatim (avoids
    # e.g. "--profile=e3sm --profile=e3sm" in the exec line).
    local -a extra_forward=()
    local ea ua dup
    if declare -p BOOT_EXTRA_FORWARD_ARGS >/dev/null 2>&1; then
        for ea in "${BOOT_EXTRA_FORWARD_ARGS[@]}"; do
            dup=no
            for ua in ${FORWARDED_ARGS[@]+"${FORWARDED_ARGS[@]}"}; do
                [[ "$ua" == "$ea" ]] && { dup=yes; break; }
            done
            [[ "$dup" == "no" ]] && extra_forward+=( "$ea" )
        done
    fi
    local -a exec_args=()
    exec_args+=( ${extra_forward[@]+"${extra_forward[@]}"} )
    exec_args+=( ${FORWARDED_ARGS[@]+"${FORWARDED_ARGS[@]}"} )

    boot_log "Exec: $INSTALL_DIR/install-moab.sh ${exec_args[*]:-}"
    exec "$INSTALL_DIR/install-moab.sh" ${exec_args[@]+"${exec_args[@]}"}
}
