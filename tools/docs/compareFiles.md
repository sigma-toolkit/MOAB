# compareFiles {#tools_compareFiles}

Compare two MOAB `.h5m` files that represent the **same mesh** and emit a third file that carries the per-tag differences. The inputs must share `GLOBAL_ID` values on their elements, but their `EntityHandle` values can differ arbitrarily (e.g. because the two files were partitioned differently or saved by different MPI rank counts).

Output is an `.h5m` file derived from the first input, with an extra tag per compared tag whose value is the difference (`file1_value − file2_value`) per entity.

## Synopsis

```
mbcmpfiles -i <file1.h5m> -j <file2.h5m> [-o <out.h5m>] [options]
```

> Binary name on disk is `mbcmpfiles` (source file `compareFiles.cpp`).

## Options

| Flag | Default | Description |
|---|---|---|
| `-i <file1.h5m>`, `--input1 <file1.h5m>` | — | First input mesh. |
| `-j <file2.h5m>`, `--input2 <file2.h5m>` | — | Second input mesh. |
| `-o <out.h5m>`, `--outfile <out.h5m>` | *(no file)* | Output file with the per-tag difference fields added. Without it the comparison is only reported on stdout. |
| `-n <tag>`, `--tagname <tag>` | *(all tags)* | Restrict the comparison to a single tag, of type `INTEGER` or `DOUBLE`. If unset, every eligible tag of file 1 is compared (see below). |
| `-d <dim>`, `--dimension <dim>` | 2 | Topological dimension of the entities to compare. The tool loads vertices, edges and two-dimensional cells, so `2` (cells) is the useful value. |
| `-p <n>`, `--parts <n>` | *(off)* | Require file 2 to carry exactly `<n>` `PARALLEL_PARTITION` sets, each non-empty; exit with status 4 otherwise. Without `-c` the tool stops after this check. |
| `-c`, `--check_coords` | off | Compare the vertex coordinates of every element matched by `GLOBAL_ID`, in connectivity order, and exit with status 3 on any bitwise difference. No tags are compared. |

## What it does

1. Loads both files independently.
2. Builds a map keyed on `GLOBAL_ID` so corresponding entities can be matched across the two files even when their `EntityHandle` values differ. The two files must hold the same number of entities of the compared dimension; otherwise the tool exits with status 1.
3. Compares the tag values entity by entity:
   - **With `-n <tag>`**: the values of file 2 are copied onto the mesh of file 1 as `<tag>_2`, the difference `file1 − file2` is stored as `<tag>_diff`, and the l2 norm of the difference is printed. With `-o`, the whole mesh of file 1 is written, including the two new tags.
   - **Without `-n`**: every tag of file 1 is compared, except `GLOBAL_ID` and tags that are not dense, not of type `INTEGER` or `DOUBLE`, or not of length 1; those are counted as skipped. A `<tag>_diff` tag is created only for the tags that differ. The tool prints how many tags differ, agree and were skipped. With `-o`, and if at least one tag differs, the cells are written with the difference tags only.

## Examples

```bash
# Compare a single tag (e.g. a projected scalar field), only on cells
mbcmpfiles -i serial_run.h5m -j parallel_run.h5m  \
           -n AnalyticalSoln -d 2  -o diff.h5m

# Compare every eligible tag on the cells
mbcmpfiles -i baseline.h5m -j candidate.h5m  -o all_diffs.h5m

# Check that a partitioned file has 8 non-empty parts and the same coordinates
mbcmpfiles -i mesh.h5m -j mesh_p8.h5m  -p 8 -c
```

After the run, open `diff.h5m` in your favorite viewer (ParaView via the MOAB plugin, VisIt) and look at the new difference tag — anywhere it's non-zero is where the two files disagree.

## Notes

- The two files must reference the same mesh topology — same GLOBAL_ID set on the elements being compared. Entity counts must match for the compared dimension.
- A compared tag must exist in both files: a tag of file 1 that is missing in file 2 aborts the run.
- Tag types must match between the two files (e.g. you can't compare a `DOUBLE` tag in file 1 against an `INTEGER` tag of the same name in file 2).

## See also

- [`compareMaps`](compareMaps.md) — `mbcmpmaps`, for diffing remap-weight files in SCRIP format
