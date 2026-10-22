#!/usr/bin/env python3
"""
Compare MBTEMPEST_DUMP_APPLY dumps from a serial and a parallel forward apply.

Line format, one file per rank per apply (<prefix>.<apply id>.<rank>):
  C <source gdof> <value>            every source column that had a value on that rank
  R <target gdof> <owned> <result>   every target row on that rank (owned = 1 on the DoF's owner)

Two mechanisms make a parallel projection differ from serial, and this separates them:

  * a source column whose value differs between ranks, or from serial -> the coverage did not
    receive that DoF's value (comm graph built before the coverage was extended, or a cell that
    reached the coverage without its field); the weights are not involved.
  * every column agrees but a row result differs -> the row itself differs (assembly, ordering,
    or a column the row references that the rank does not hold).

Prints the offending ids with their values; exit code 1 on any difference.

Usage: cmp_apply_dump.py serial.0.0 parallel.0.0 parallel.0.1 ...
"""
import sys
from collections import defaultdict


def load(paths):
    cols = defaultdict(dict)  # gdof -> {rank: value}
    rows = defaultdict(dict)  # gdof -> {rank: (owned, value)}
    for rank, path in enumerate(paths):
        for line in open(path):
            tok = line.split()
            if not tok:
                continue
            if tok[0] == "C":
                cols[int(tok[1])][rank] = tok[2]
            elif tok[0] == "R":
                rows[int(tok[1])][rank] = (int(tok[2]), tok[3])
    return cols, rows


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    scols, srows = load(argv[1:2])
    pcols, prows = load(argv[2:])
    bad = 0
    # columns: every parallel copy must equal the serial value
    for g in sorted(pcols):
        sv = scols.get(g, {}).get(0)
        vals = pcols[g]
        distinct = sorted(set(vals.values()))
        if len(distinct) > 1 or (sv is not None and distinct[0] != sv):
            bad += 1
            if bad <= 20:
                print(f"column {g}: serial {sv} parallel {vals}")
    ncolbad = bad
    # rows: every parallel copy must equal the serial result and each other
    for g in sorted(prows):
        sv = srows.get(g, {}).get(0, (1, None))[1]
        vals = {r: v for r, (o, v) in prows[g].items()}
        distinct = sorted(set(vals.values()))
        if len(distinct) > 1 or (sv is not None and distinct[0] != sv):
            bad += 1
            if bad - ncolbad <= 20:
                print(f"row {g}: serial {sv} parallel {vals} owned {[o for o, _ in prows[g].values()]}")
    print(f"{len(pcols)} columns ({ncolbad} differ), {len(prows)} rows ({bad - ncolbad} differ)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
