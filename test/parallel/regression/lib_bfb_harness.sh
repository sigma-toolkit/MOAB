#!/bin/bash
# lib_bfb_harness.sh - strict byte-for-byte regression driver.
#
# For tests that can (a) write computed maps to disk via $ONLINE_FLAGS, and
# (b) emit per-cell digests of projected fields via $DIGEST_FLAG. Algorithm:
#
#   Phase A: serial run, --compute_online --write_maps  -> baseline_*.nc
#   Phase B: serial run, reload + emit digests           -> ${DIGEST_PREFIX}_${k}_1.txt
#   Phase C: for each n in RANKS (skip 1): same reload   -> ${DIGEST_PREFIX}_${k}_${n}.txt
#   Phase D: cmp -s every (kernel, n) digest pair vs the n=1 baseline
#   Phase E (optional): if config sets $H5M_ARTIFACTS, also strict-compare
#            those h5m outputs across ranks via mbcmpfiles (tolerance 0).
#   Phase O (optional): if config sets $ONLINE_DIGEST_FLAGS, run the binary at
#            EVERY rank count computing the map online and emitting digests
#            for $ONLINE_DIGEST_KERNELS; cmp -s each against its n=1 online
#            digest, and -- when the reload phases ran too -- against the
#            n=1 reload digest of the kernel named by $ONLINE_VS_RELOAD_KERNEL.
#            The reload phases (A-D) are skipped when LOAD_FLAGS is empty,
#            for binaries whose map cannot be reloaded from a file yet.
#
# Required from the sourced config:
#   EXE, TEST_NAME, SRC_FLAG, TGT_FLAG, DEFAULT_SRC, DEFAULT_TGT,
#   DIGEST_PREFIX, DEFAULT_RANKS, and either
#     ONLINE_FLAGS, LOAD_FLAGS, DIGEST_FLAG, DIGEST_KERNELS   (reload phases)
#   or
#     ONLINE_DIGEST_FLAGS, ONLINE_DIGEST_KERNELS               (online phase)
#   or both.
# Optional:
#   EXTRA_ARGS, H5M_ARTIFACTS, ONLINE_VS_RELOAD_KERNEL

source "$(dirname "${BASH_SOURCE[0]}")/lib_common.sh"

run_bfb_harness() {
    local src="$1" tgt="$2"; shift 2
    local ranks=("$@")
    if [ ${#ranks[@]} -eq 0 ]; then
        read -r -a ranks <<< "$DEFAULT_RANKS"
    fi

    setup_workdir
    cd "$RUN_WORKDIR" || die "cannot cd $RUN_WORKDIR"

    log "=== BfB regression: $TEST_NAME ==="
    log " EXE     : $EXE"
    log " SRC     : $src"
    log " TGT     : $tgt"
    log " RANKS   : ${ranks[*]}"
    log " WORKDIR : $RUN_WORKDIR"

    local reload=1
    [ -n "${LOAD_FLAGS:-}" ] || reload=0
    local fail=0
    local dtol="${DIGEST_TOLERANCE:-}"

    if [ $reload -eq 1 ]; then
    section "Phase A: serial compute online + write maps"
    run_logged step_A.log $MPIRUN -n 1 "$EXE" \
        $SRC_FLAG "$src" $TGT_FLAG "$tgt" \
        $ONLINE_FLAGS ${EXTRA_ARGS:-} \
        || die "serial map-write step exited non-zero"

    _stash_artifacts() {
        local n="$1"
        # Namespace the renamed copy by $TEST_NAME so concurrent runs of
        # different configs (which may write the same hardcoded basename)
        # cannot overwrite each other's reference artifacts in a shared
        # $WORKDIR.
        for art in ${H5M_ARTIFACTS:-}; do
            [ -s "$art" ] || die "expected artifact '$art' missing/empty after n=$n"
            mv "$art" "${TEST_NAME}_${art}.n${n}"
        done
    }

    section "Phase B: serial reload + baseline digests (n=1)"
    run_logged step_B.log $MPIRUN -n 1 "$EXE" \
        $SRC_FLAG "$src" $TGT_FLAG "$tgt" \
        $LOAD_FLAGS $DIGEST_FLAG ${EXTRA_ARGS:-} \
        || die "serial reload step exited non-zero"
    for k in $DIGEST_KERNELS; do
        local f="${DIGEST_PREFIX}_${k}_1.txt"
        [ -s "$f" ] || die "expected serial digest '$f' missing/empty"
    done
    _stash_artifacts 1

    section "Phase C: parallel reload + digests"
    for n in "${ranks[@]}"; do
        [ "$n" = "1" ] && continue
        run_logged "step_C_n${n}.log" $MPIRUN -n "$n" "$EXE" \
            $SRC_FLAG "$src" $TGT_FLAG "$tgt" \
            $LOAD_FLAGS $DIGEST_FLAG ${EXTRA_ARGS:-} \
            || die "parallel run at n=$n exited non-zero"
        _stash_artifacts "$n"
    done

    if [ -n "$dtol" ]; then
        section "Phase D: tolerance digest compare (rel-tol=$dtol)"
    else
        section "Phase D: strict cmp of per-cell digests"
    fi
    for k in $DIGEST_KERNELS; do
        for n in "${ranks[@]}"; do
            [ "$n" = "1" ] && continue
            if [ -n "$dtol" ]; then
                tol_digest_cmp "${DIGEST_PREFIX}_${k}_1.txt" \
                               "${DIGEST_PREFIX}_${k}_${n}.txt" \
                               "$dtol" "${k} n=${n}" \
                    || fail=$((fail+1))
            else
                strict_cmp "${DIGEST_PREFIX}_${k}_1.txt" \
                           "${DIGEST_PREFIX}_${k}_${n}.txt" \
                           "${k} n=${n}" \
                    || fail=$((fail+1))
            fi
        done
    done

    if [ -n "${H5M_ARTIFACTS:-}" ]; then
        section "Phase E: mbcmpfiles strict h5m compare (serial vs parallel)"
        for art in $H5M_ARTIFACTS; do
            for n in "${ranks[@]}"; do
                [ "$n" = "1" ] && continue
                mbcmp_h5m "${TEST_NAME}_${art}.n1" "${TEST_NAME}_${art}.n${n}" 0 "${art} n=${n}" \
                    || fail=$((fail+1))
            done
        done
    fi
    fi  # reload phases

    if [ -n "${ONLINE_DIGEST_FLAGS:-}" ]; then
        section "Phase O: online compute + digests at every rank count"
        local -a mpi_command online_flags extra_args
        read -r -a mpi_command <<< "$MPIRUN"
        read -r -a online_flags <<< "$ONLINE_DIGEST_FLAGS"
        read -r -a extra_args <<< "${EXTRA_ARGS:-}"
        # ${a[@]+"${a[@]}"}: bash < 4.4 (macOS /bin/bash is 3.2) treats an empty array
        # as unbound under `set -u`; EXTRA_ARGS is usually empty.
        for n in "${ranks[@]}"; do
            run_logged "step_O_n${n}.log" "${mpi_command[@]}" -n "$n" "$EXE" \
                "$SRC_FLAG" "$src" "$TGT_FLAG" "$tgt" \
                ${online_flags[@]+"${online_flags[@]}"} ${extra_args[@]+"${extra_args[@]}"} \
                || die "online run at n=$n exited non-zero"
            for k in $ONLINE_DIGEST_KERNELS; do
                local f="${DIGEST_PREFIX}_${k}_${n}.txt"
                [ -s "$f" ] || die "expected online digest '$f' missing/empty"
            done
        done
        section "Phase O: strict cmp of online digests vs n=1"
        for k in $ONLINE_DIGEST_KERNELS; do
            for n in "${ranks[@]}"; do
                [ "$n" = "1" ] && continue
                strict_cmp "${DIGEST_PREFIX}_${k}_1.txt" \
                           "${DIGEST_PREFIX}_${k}_${n}.txt" \
                           "online ${k} n=${n}" \
                    || fail=$((fail+1))
            done
            if [ $reload -eq 1 ] && [ -n "${ONLINE_VS_RELOAD_KERNEL:-}" ]; then
                strict_cmp "${DIGEST_PREFIX}_${ONLINE_VS_RELOAD_KERNEL}_1.txt" \
                           "${DIGEST_PREFIX}_${k}_1.txt" \
                           "online ${k} vs reload ${ONLINE_VS_RELOAD_KERNEL} (n=1)" \
                    || fail=$((fail+1))
            fi
        done
    fi

    log ""
    if [ $fail -eq 0 ]; then
        if [ -n "$dtol" ]; then
            log "OK: $TEST_NAME is near-BfB (rel-tol=$dtol) across rank counts ${ranks[*]}"
        else
            log "OK: $TEST_NAME is BfB across rank counts ${ranks[*]}"
        fi
        return 0
    fi
    log "FAIL: $TEST_NAME has $fail BfB regression(s)"
    return 1
}
