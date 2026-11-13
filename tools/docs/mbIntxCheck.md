# mbIntxCheck {#tools_mbIntxCheck}

Verify a precomputed mesh intersection against its source and target meshes. After `mbtempest` (or any other intersection generator) has written an intersection mesh, this tool checks that the per-element areas balance between source / target / intersection.

For each source element, sum the areas of all intersection polygons that name it as their source parent — that sum should equal the source element's own area. Same check on the target side. The differences are written as element tags to per-side verification files.

## Synopsis

```
mbintxchk  -s <source.h5m>  -t <target.h5m>  -i <intx.h5m> \
           [-v <source_verif.h5m>] [-w <target_verif.h5m>] [options]
```

> Binary name on disk is `mbintxchk` (source file `mbIntxCheck.cpp`).

## Options

| Flag | Default | Description |
|---|---|---|
| `-s <file>`, `--source <file>` | — | Source mesh (parent on one side of the intersection). |
| `-t <file>`, `--target <file>` | — | Target mesh (parent on the other side). |
| `-i <file>`, `--intersection <file>` | — | Precomputed intersection mesh. Each polygon carries the integer tags `SourceParent` / `TargetParent`, holding the `GLOBAL_ID` of its parent cells. |
| `-v <file>`, `--verif_source <file>` | `outS.h5m` | Output: source mesh with the verification tags. |
| `-w <file>`, `--verif_target <file>` | `outt.h5m` | Output: target mesh with the verification tags. |
| `-m <eps>`, `--threshold_source <eps>` | -1 (off) | If positive, also write the source cells whose area difference exceeds `<eps>` in absolute value (see below). |
| `-q <eps>`, `--threshold_target <eps>` | -1 (off) | Same, for the target side. |
| `-p {0\|1}`, `--sphere <flag>` | 1 | `1`: scale the mesh vertices to the unit sphere before computing areas; `0`: use the coordinates as they are. Areas are spherical-polygon areas in both cases. |
| `-n {0\|1}`, `--old_convention <flag>` | 0 | `1`: read the parent tags under their legacy names `BlueParent` (source) and `RedParent` (target). |

## What it does

1. Reads the three meshes.
2. For each intersection polygon, adds its area to the running total of its source parent and of its target parent.
3. Writes three tags on every source and target cell:
   - `OrigArea` — the area of the cell;
   - `AreaDiff` — `OrigArea` minus the sum of the areas of its intersection polygons;
   - `CountIntx` — the number of intersection polygons that name the cell as parent.
4. Saves the source cells to the `-v` file and the target cells to the `-w` file.
5. With a positive threshold, the cells with `|AreaDiff|` above it are also written to `filt_<verif file>`, and their intersection polygons to `filtIntx_<verif file>`.

If the intersection is correct, `AreaDiff` is zero to floating-point precision on every cell. Non-zero values indicate missing or duplicated intersection polygons.

The tool prints a line for every intersection polygon with a negative area or a non-convex shape, and collects the non-convex ones in `nonConvex.h5m`, `nonConvexSource.h5m`, `nonConvexTarget.h5m` and `nonConvexAll.h5m`. It prints no summary statistics, and its exit code does not depend on the thresholds: inspect the tags or the `filt_` files to decide pass or fail.

## Example

After an mbtempest run that produced `intx.h5m`:

```bash
mbintxchk -s source.h5m  -t target.h5m  -i intx.h5m \
          -v source_verif.h5m  -w target_verif.h5m \
          -m 1e-10  -q 1e-10
```

Open `source_verif.h5m` and `target_verif.h5m` in ParaView/VisIt and color by the `AreaDiff` tag to spot regions where the intersection is incomplete.

## Parallel runs

Run the tool on one process. Under MPI the files are read with parallel options, but the per-cell sums are not combined across ranks and the output is not written in parallel.

## See also

- [`mbtempest`](mbtempest.md) — generates the intersection meshes that `mbintxchk` verifies
- [`compareMaps`](compareMaps.md) — diff two remap weight files (different goal: matrix equivalence vs. area consistency)
