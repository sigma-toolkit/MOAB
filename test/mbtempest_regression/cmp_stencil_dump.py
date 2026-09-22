"""Compare MBTEMPEST_DUMP_STENCIL dumps from a serial and a parallel run.

Line format: "<source GID> <n> <adj GID>:<distance> ...", one line per source cell that
contributes overlap pieces, in the order the least-squares fit consumes them.

GetAdjacentFaceVectorByEdge adds a whole ring at a time and only then checks whether it has
enough faces, so the stencil of a cell is fully determined by its ring structure. A parallel
rank can therefore only disagree with serial when its coverage mesh is missing part of a ring
(the edgemap returns InvalidFace at the coverage boundary, and the walk then expands further
to make up the count).

usage: python cmp_stencil_dump.py serial.0 par.0 par.1 [...]

  same set, same order   -> identical stencil; any weight difference is elsewhere
  same set, different order -> summation order only (roundoff)
  different set          -> the coverage boundary is truncating rings; more ghost layers, or a
                            stencil rule that does not depend on local availability, is needed
"""
import sys
from collections import defaultdict


def read(path):
    out = {}
    for line in open(path):
        f = line.split()
        if len(f) < 2:
            continue
        src = int(f[0])
        adj = [tuple(tok.split(":")) for tok in f[2:]]
        out[src] = [(int(g), int(d)) for g, d in adj]
    return out


def main(serial_path, par_paths):
    ser = read(serial_path)
    print(f"serial: {len(ser)} source cells with a stencil")
    worst = []
    for p in par_paths:
        par = read(p)
        shared = [s for s in par if s in ser]
        diff_set, diff_order, diff_count = [], [], []
        for s in shared:
            a, b = ser[s], par[s]
            ga, gb = [g for g, _ in a], [g for g, _ in b]
            if set(ga) != set(gb):
                diff_set.append(s)
                if len(ga) != len(gb):
                    diff_count.append(s)
            elif ga != gb:
                diff_order.append(s)
        print(f"  {p}: {len(par)} cells ({len(shared)} shared with serial)")
        print(f"      different stencil SET:   {len(diff_set)}"
              f"  (of which different size: {len(diff_count)})")
        print(f"      same set, different order: {len(diff_order)}")
        for s in sorted(diff_set)[:3]:
            print(f"      src {s}:")
            print(f"         serial   {ser[s]}")
            print(f"         parallel {par[s]}")
        worst.append((p, len(diff_set), len(diff_order)))
    total_set = sum(w[1] for w in worst)
    print(f"\nverdict: {'stencil SETS differ -> coverage is truncating rings' if total_set else 'stencil sets all match'}")
    return 0 if total_set == 0 else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:]))
