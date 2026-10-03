"""
Compare MBTEMPEST_DUMP_GLL_ASSEMBLY dumps from a serial and a parallel run.

Line format: "<dof GLOBAL_DOFS> <n> <elem GID>:<jacobian> ... = <sum>", one line per degree of
freedom a rank assembles, terms in the order GenerateUniqueJacobian adds them.

The two mechanisms behind an area_a difference need different fixes, and this separates them:

  * different term SET   -> the rank's coverage lacks an element sharing that node, so its
                            nodal sum is partial; the nodes must be assembled across ranks
                            (the SharedDofDirectory / GllRowAssembler path).
  * same set, different ORDER -> the coverage element list is not in GLOBAL_ID order; only the
                            summation order needs fixing, no communication.

Usage: cmp_gll_assembly.py serial.0 parallel.0 parallel.1 ...
"""
import sys
from collections import defaultdict


def load(path):
    out = {}
    for line in open(path):
        head, _, tail = line.partition(" = ")
        tok = head.split()
        if len(tok) < 2:
            continue
        dof = int(tok[0])
        terms = []
        for t in tok[2:]:
            gid, _, val = t.partition(":")
            terms.append((int(gid), val))
        out[dof] = (terms, tail.strip())
    return out


def term_differences(serial, parallel):
    """Classify a term-set, ordering, or sum difference for one DoF."""
    s_terms, s_sum = serial
    p_terms, p_sum = parallel
    s_ids = [g for g, _ in s_terms]
    p_ids = [g for g, _ in p_terms]
    if set(s_ids) != set(p_ids):
        return {"set": (s_terms, p_terms)}
    differences = {}
    if s_ids != p_ids:
        differences["order"] = (s_terms, p_terms)
    if s_sum != p_sum:
        differences["sum"] = (s_sum, p_sum)
    return differences


def compare_dofs(ser, par):
    """Count differences and retain at most three examples of each kind."""
    n_common = n_dup = 0
    counts = dict.fromkeys(("set", "order", "sum"), 0)
    examples = defaultdict(list)
    for dof, entries in sorted(par.items()):
        if dof not in ser:
            continue
        n_dup += len(entries) > 1
        for path, parallel in entries:
            n_common += 1
            for kind, values in term_differences(ser[dof], parallel).items():
                counts[kind] += 1
                if len(examples[kind]) < 3:
                    examples[kind].append((dof, path, *values))
    return n_common, n_dup, counts, examples


def main(serial_path, parallel_paths):
    ser = load(serial_path)
    par = {}
    for p in parallel_paths:
        for dof, v in load(p).items():
            par.setdefault(dof, []).append((p, v))
    n_common, n_dup, counts, examples = compare_dofs(ser, par)
    n_setdiff, n_orderdiff, n_sumdiff = (counts[k] for k in ("set", "order", "sum"))

    print(f"serial dofs {len(ser)}; parallel dof-instances compared {n_common} "
          f"({n_dup} dofs assembled on more than one rank)")
    print(f"  differing term SET:   {n_setdiff}")
    print(f"  same set, diff ORDER: {n_orderdiff}")
    print(f"  differing SUM text:   {n_sumdiff}")
    for dof, path, a, b in examples["set"]:
        print(f"\n  [set] dof {dof} in {path}")
        print(f"        serial   {[g for g, _ in a]}")
        print(f"        parallel {[g for g, _ in b]}")
    for dof, path, a, b in examples["order"]:
        print(f"\n  [order] dof {dof} in {path}")
        print(f"        serial   {[g for g, _ in a]}")
        print(f"        parallel {[g for g, _ in b]}")
    for dof, path, a, b in examples["sum"]:
        print(f"\n  [sum] dof {dof} in {path}: serial {a} parallel {b}")

    if n_setdiff:
        print("\nverdict: nodal sums are PARTIAL in parallel -> cross-rank assembly required")
    elif n_orderdiff:
        print("\nverdict: same terms, different order -> sort the coverage elements by GLOBAL_ID")
    elif n_sumdiff:
        print("\nverdict: same terms in the same order but a different sum -> the Jacobians "
              "themselves differ (element areas), not the assembly")
    else:
        print("\nverdict: nodal assembly is identical")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:]))
