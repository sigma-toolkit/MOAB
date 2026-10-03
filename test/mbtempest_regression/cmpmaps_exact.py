"""
Exact (bitwise) comparison of two SCRIP map files keyed by (row, col).

usage: python cmpmaps_exact.py A.nc B.nc
Reports: nnz counts, keys only in one file, number of (row,col) entries whose
weights differ bitwise, max |dS| and max relative difference, and the same for
area_a/area_b/frac_a/frac_b/xc/yc keyed by index.
"""
import sys
import numpy as np
from netCDF4 import Dataset


def load(fn):
    d = Dataset(fn)
    out = {
        "row": d["row"][:].astype(np.int64),
        "col": d["col"][:].astype(np.int64),
        "S": d["S"][:].astype(np.float64),
    }
    for v in ("area_a", "area_b", "frac_a", "frac_b", "xc_a", "yc_a", "xc_b", "yc_b", "mask_a", "mask_b"):
        if v in d.variables:
            out[v] = np.array(d[v][:])
    d.close()
    return out


def keyed(m):
    # sum duplicates (SCRIP consumers do the same) but also count them
    key = m["row"] * (1 << 32) + m["col"]
    order = np.argsort(key, kind="stable")
    key, S = key[order], m["S"][order]
    uniq, start, counts = np.unique(key, return_index=True, return_counts=True)
    Ssum = np.add.reduceat(S, start)
    return uniq, Ssum, int((counts > 1).sum())


def main(fa, fb):
    A, B = load(fa), load(fb)
    ka, sa, dupa = keyed(A)
    kb, sb, dupb = keyed(B)
    print(f"nnz A={len(A['S'])} (dup keys {dupa}), B={len(B['S'])} (dup keys {dupb})")
    onlyA = np.setdiff1d(ka, kb)
    onlyB = np.setdiff1d(kb, ka)
    print(f"keys only in A: {len(onlyA)}, only in B: {len(onlyB)}")
    common, ia, ib = np.intersect1d(ka, kb, return_indices=True)
    da, db = sa[ia], sb[ib]
    ndiff = int((da != db).sum())
    diff = np.abs(da - db)
    rel = diff / np.maximum(np.abs(da), 1e-300)
    print(f"common keys {len(common)}: bitwise-different weights = {ndiff}"
          f"  max|dS|={diff.max() if len(diff) else 0:.3e}  max rel={rel.max() if len(rel) else 0:.3e}")
    for v in ("area_a", "area_b", "frac_a", "frac_b", "xc_a", "yc_a", "xc_b", "yc_b"):
        if v in A and v in B and A[v].shape == B[v].shape:
            nd = int((A[v] != B[v]).sum())
            md = float(np.abs(A[v].astype(float) - B[v].astype(float)).max()) if nd else 0.0
            print(f"  {v}: n={len(A[v])} bitwise-different={nd} max|d|={md:.3e}")
        elif v in A and v in B:
            print(f"  {v}: shape mismatch {A[v].shape} vs {B[v].shape}")
    return ndiff


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1], sys.argv[2]) == 0 else 2)
