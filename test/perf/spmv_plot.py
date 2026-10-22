#!/usr/bin/env python3
"""Plot and tabulate spmv_sweep.sh CSVs: time vs number of fields, one line per thread count.

    spmv_plot.py sweep1.csv [sweep2.csv ...] -o <prefix>

Writes <prefix>_time.png (time per apply call), <prefix>_perfield.png (time per field) and
prints, per map label, a markdown table of batched min time (ms/call) for threads x nfields with
the speedup over the single-thread per-field loop. Needs matplotlib for the figures; the tables
are printed even without it.
"""
import argparse
import csv
import sys
from collections import defaultdict


def load(paths):
    rows = []
    for p in paths:
        with open(p, newline="") as f:
            for r in csv.DictReader(f):
                for k in ("threads", "nfields", "iterations"):
                    r[k] = int(r[k])
                for k in ("min_us", "avg_us", "max_us"):
                    r[k] = float(r[k])
                rows.append(r)
    return rows


def grid(rows, label, path, stat="min_us"):
    g = defaultdict(dict)  # threads -> nfields -> value
    for r in rows:
        if r["label"] == label and r["path"] == path:
            g[r["threads"]][r["nfields"]] = min(r[stat], g[r["threads"]].get(r["nfields"], float("inf")))
    return g


def table(rows, label):
    bat, per = grid(rows, label, "batched"), grid(rows, label, "per_field")
    threads = sorted(bat)
    nfs = sorted({nf for t in bat for nf in bat[t]})
    ref_t = min(per) if per else None
    ref = per.get(ref_t, {}) if per else {}
    bfb = {r["bfb"] for r in rows if r["label"] == label}
    dec = {r["decision"] for r in rows if r["label"] == label and r["decision"]}
    out = [f"\n### {label}  (bfb: {', '.join(sorted(bfb))}; batched path: {', '.join(sorted(dec)) or 'n/a'})",
           "", f"Batched min time per call, ms (speedup over the {ref_t}-thread per-field loop):", "",
           "| threads \\ nfields | " + " | ".join(str(n) for n in nfs) + " |",
           "|---|" + "---|" * len(nfs)]
    if ref:
        out.append(f"| per-field, {ref_t} thr | " + " | ".join(f"{ref[n]/1e3:.2f}" if n in ref else "" for n in nfs) + " |")
    for t in threads:
        cells = []
        for n in nfs:
            v = bat[t].get(n)
            if v is None:
                cells.append("")
            elif n in ref:
                cells.append(f"{v/1e3:.2f} ({ref[n]/v:.1f}x)")
            else:
                cells.append(f"{v/1e3:.2f}")
        out.append(f"| batched, {t} thr | " + " | ".join(cells) + " |")
    return "\n".join(out)


def plot(rows, labels, prefix):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available; tables only", file=sys.stderr)
        return
    for kind, fname, ylabel, scale in (("call", "_time.png", "time per apply call [ms]", lambda v, n: v / 1e3),
                                      ("field", "_perfield.png", "time per field [ms]", lambda v, n: v / 1e3 / n)):
        fig, axes = plt.subplots(1, len(labels), figsize=(6.5 * len(labels), 5), squeeze=False)
        for ax, label in zip(axes[0], labels):
            bat, per = grid(rows, label, "batched"), grid(rows, label, "per_field")
            if per:
                t0 = min(per)
                nfs = sorted(per[t0])
                ax.plot(nfs, [scale(per[t0][n], n) for n in nfs], "k--o", lw=1.5, ms=4,
                        label=f"per-field SpMV loop, {t0} thread")
            for t in sorted(bat):
                nfs = sorted(bat[t])
                ax.plot(nfs, [scale(bat[t][n], n) for n in nfs], "-o", ms=4, label=f"batched, {t} threads")
            ax.set_xscale("log", base=2)
            ax.set_yscale("log")
            ax.set_xticks(sorted({n for t in bat for n in bat[t]}))
            ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
            ax.set_xlabel("number of fields")
            ax.set_ylabel(ylabel)
            ax.set_title(label)
            ax.grid(True, which="both", alpha=0.3)
            ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(prefix + fname, dpi=130)
        print(f"wrote {prefix}{fname}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+")
    ap.add_argument("-o", "--out", default="spmv_sweep", help="output file prefix")
    a = ap.parse_args()
    rows = load(a.csv)
    labels = sorted({r["label"] for r in rows})
    for label in labels:
        print(table(rows, label))
    plot(rows, labels, a.out)


if __name__ == "__main__":
    main()
