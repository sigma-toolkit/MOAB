"""
Compare MBTEMPEST_DUMP_OVERLAP_ORDER dumps from a serial and a parallel run.

Dump line format (v2): "<source GID> <target GID> <ghost flag> <piece area>", in the order the
rank visits the pieces. The v1 format without the ghost flag is still accepted.

The question this answers: dSourceArea[c] is accumulated per rank over that rank's own pieces
of source cell c PLUS the ghost pieces it received for c. For the sum to be bitwise equal to
serial, each rank must see the same multiset of pieces for c AND visit them in the same order.
Merging the ranks first would hide exactly that, so the per-rank sums are checked separately.

Each dump line is "<source GLOBAL_ID> <target GLOBAL_ID> <piece area>"; the parallel run
writes one file per rank. A piece with target id -1 is a ghost piece (target owned by another
rank) -- the same physical piece appears as a real piece on its owner, so ghosts are reported
separately rather than merged.

usage: python cmp_overlap_dump.py serial_dump.0 par_dump.0 par_dump.1 [...]

Reports, in order of what they would mean:
  1. pieces present in one run and not the other      -> intersection differs (geometry/coverage)
  2. shared pieces whose area differs bitwise         -> area quadrature is decomposition-dependent
  3. per-source-cell area sums that differ            -> what dSourceArea (and hence every weight
                                                         of that source cell) inherits
"""
import sys
from collections import defaultdict


def read_file(p):
    """-> list of (srcGID, tgtGID, is_ghost, area) in file (visiting) order."""
    out = []
    for line in open(p):
        f = line.split()
        if len(f) == 4:
            out.append((int(f[0]), int(f[1]), int(f[2]) != 0, float(f[3])))
        elif len(f) == 3:  # v1 dumps: ghosts carried target id -1
            t = int(f[1])
            out.append((int(f[0]), t, t < 0, float(f[2])))
    return out


def load(paths):
    real, ghost = defaultdict(list), defaultdict(list)
    for p in paths:
        for s, t, gh, a in read_file(p):
            (ghost if gh else real)[(s, t)].append(a)
    return real, ghost


def per_rank_sums(serial_path, par_paths):
    """Compare each rank's own dSourceArea-style accumulation against the serial one."""
    ser = read_file(serial_path)
    ssum, sseq = defaultdict(float), defaultdict(list)
    for s, t, _gh, a in ser:
        ssum[s] += a
        sseq[s].append((t, a))
    print("\nper-rank source-area accumulation (own pieces + received ghosts, in visiting order):")
    for p in par_paths:
        rows = read_file(p)
        rsum, rseq = defaultdict(float), defaultdict(list)
        for s, t, gh, a in rows:
            rsum[s] += a
            rseq[s].append((t, a))
        shared = [s for s in rsum if s in ssum]
        diff = [s for s in shared if rsum[s] != ssum[s]]
        # of those, how many hold the same multiset of piece areas (=> pure ordering problem)
        same_set = [s for s in diff if sorted(x[1] for x in rseq[s]) == sorted(x[1] for x in sseq[s])]
        same_order = [s for s in diff if [x[1] for x in rseq[s]] == [x[1] for x in sseq[s]]]
        missing = [s for s in diff if len(rseq[s]) != len(sseq[s])]
        print(f"  {p}: {len(shared)} source cells, {len(diff)} with a different sum")
        print(f"      same multiset of pieces (ordering only): {len(same_set)}")
        print(f"      identical sequence but different sum:    {len(same_order)}  <- impossible unless FP env differs")
        print(f"      different number of pieces:              {len(missing)}")
        for s in sorted(diff)[:3]:
            print(f"      src {s}: serial {ssum[s]:.17e} ({len(sseq[s])} pieces) "
                  f"rank {rsum[s]:.17e} ({len(rseq[s])} pieces)")
            print(f"         serial order: {[t for t, _ in sseq[s]][:12]}")
            print(f"         rank   order: {[t for t, _ in rseq[s]][:12]}")


def main(serial_path, par_paths):
    sreal, sghost = load([serial_path])
    preal, pghost = load(par_paths)
    print(f"serial pieces {len(sreal)} (+{sum(len(v) for v in sghost.values())} ghost), "
          f"parallel pieces {len(preal)} (+{sum(len(v) for v in pghost.values())} ghost)")

    dup_s = [k for k, v in sreal.items() if len(v) > 1]
    dup_p = [k for k, v in preal.items() if len(v) > 1]
    print(f"duplicated (src,tgt) keys: serial {len(dup_s)}, parallel {len(dup_p)}")
    if dup_p[:3]:
        print("  example duplicated parallel keys:", dup_p[:3])

    only_s = set(sreal) - set(preal)
    only_p = set(preal) - set(sreal)
    print(f"pieces only in serial: {len(only_s)}, only in parallel: {len(only_p)}")
    for k in list(only_s)[:5]:
        print("   serial-only", k)
    for k in list(only_p)[:5]:
        print("   parallel-only", k)

    common = set(sreal) & set(preal)
    diff = [(k, sreal[k][0], preal[k][0]) for k in common if sreal[k][0] != preal[k][0]]
    print(f"shared pieces with bitwise-different area: {len(diff)} of {len(common)}")
    diff.sort(key=lambda x: -abs(x[1] - x[2]))
    for k, a, b in diff[:5]:
        print(f"   {k}: serial {a:.17e}  parallel {b:.17e}  delta {a - b:.3e}")

    # per-source-cell sums, the quantity dSourceArea accumulates
    def sums(d):
        out = defaultdict(float)
        for (s, _t), vals in sorted(d.items()):
            for v in vals:
                out[s] += v
        return out

    ss, ps = sums(sreal), sums(preal)
    keys = set(ss) & set(ps)
    bad = [(k, ss[k], ps[k]) for k in sorted(keys) if ss[k] != ps[k]]
    print(f"source cells whose piece-area sum differs: {len(bad)} of {len(keys)}")
    bad.sort(key=lambda x: -abs(x[1] - x[2]))
    for k, a, b in bad[:5]:
        print(f"   src {k}: serial {a:.17e}  parallel {b:.17e}  rel {abs(a - b) / abs(a):.3e}")
    per_rank_sums(serial_path, par_paths)
    return 0 if (not diff and not only_s and not only_p and not bad) else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:]))
