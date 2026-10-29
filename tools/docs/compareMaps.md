# compareMaps {#tools_compareMaps}

Compare two remap-weight map files in NetCDF (SCRIP) format. Loads each file's sparse weight matrix into an Eigen sparse representation, then reports the norm of the difference and the entries that differ. Useful for validating that a refactored remap workflow still produces the same matrix, or for diffing two implementations.

The tool also prints the norm of the difference of the other map-file fields — `area_a`/`area_b`, `frac_a`/`frac_b`, `xc`/`yc` and `xv`/`yv`.

## Build requirements

Requires **HDF5**, **NetCDF** and **Eigen3** in an autotools build. A CMake build compiles it only when MOAB is configured with TempestRemap and NetCDF or PnetCDF.

## Synopsis

```
mbcmpmaps -i <map1.nc> -j <map2.nc> [options]
```

> Binary name on disk is `mbcmpmaps` (source file `compareMaps.cpp`).

## Options

| Flag | Default | Description |
|---|---|---|
| `-i <map1.nc>`, `--firstMap <map1.nc>` | — | First input map file (SCRIP weights). |
| `-j <map2.nc>`, `--secondMap <map2.nc>` | — | Second input map file. |
| `-p <n>`, `--print_differences <n>` | 10 | Print up to `<n>` per-entry differences, largest first, when the weight difference fails the tolerance (any nonzero difference if no tolerance is given). |
| `-t <eps>`, `--tolerance <eps>` | -1 (off) | Pass/fail threshold on the norm of the matrix difference, ‖W1 − W2‖. The tool exits with code `1` if the norm exceeds `<eps>`. |
| `-r <eps>`, `--rel_tolerance <eps>` | -1 (off) | Pass/fail threshold on the relative norm ‖W1 − W2‖ / ‖W1‖, which does not depend on the size of the map. Combined with `-t` when both are given. |
| `-A`, `--check_areas` | off | Also apply the `-t` tolerance to `area_a` / `area_b`. |
| `-a`, `--check_fields` | off | Also apply the `-t` tolerance to `area_a/b`, `frac_a/b`, `xc`/`yc` and the vertex arrays. |

Without `-t` or `-r` the tool only reports diagnostics.

## What it reports

For each map file, the tool extracts the dimensions `n_a`, `n_b`, `n_s` and the `row[]`, `col[]`, `S[]` variables; it constructs an `Eigen::SparseMatrix<double>` of size `n_b × n_a` from them. Then between the two matrices it reports:

- **Norm of the difference** of the two matrices, and with `-r` its ratio to the norm of the first matrix. The sparsity patterns are not compared separately: an entry present in only one map counts with its full value.
- **Per-entry samples**: up to `-p N` entries that differ, largest difference first, each with its 1-based column and row, the difference and the two values. They are printed only when the difference fails the tolerance.
- **Field differences**: the norm of the difference of each of the area, fraction and coordinate fields.
- **Coordinates**, compared as points on the unit sphere rather than as longitude/latitude, so that a longitude of 0 vs 360, or a pole named by two longitudes, is no difference. Each centre contributes the chord to its counterpart. Each cell's corners are taken as a polygon: corners within 1e-12 of the previous one are dropped (a SCRIP lat-lon cell lists the pole twice; a mesh has one pole vertex and pads with a repeated corner), and the two polygons are matched at the best start corner. The tool reports how many cells differ in lon/lat at all, the norm and maximum of the chord differences, and how many cells start at another corner or have a different number of distinct corners (the latter always fails `-a`). Two maps that are equal bit for bit still compare as exactly 0. Maps with different corner widths (`nv_a`, `nv_b`) can be compared.
- A final `PASSED` or `FAILED` line when a tolerance is given.

## Exit codes

| Code | Meaning |
|---|---|
| 0 | Success, or all differences within the given tolerances |
| 1 | The two maps differ in `n_a`, `n_b` or the number of vertices per cell, or a tolerance was exceeded |
| 2 | NetCDF error while reading a file |

## Examples

```bash
# Diagnostic-only run
mbcmpmaps -i map1.nc -j map2.nc

# Show up to 50 per-entry differences
mbcmpmaps -i map1.nc -j map2.nc -p 50

# CI gate: fail if the norm of the matrix difference exceeds 1e-12
mbcmpmaps -i baseline.nc -j candidate.nc -t 1e-12
echo $?      # 0 if within tolerance, 1 if exceeded
```

## See also

- [`mbtempest`](mbtempest.md) — generates map files in this same format
- [`compareFiles`](compareFiles.md) — `mbcmpfiles`, for diffing tags on two `.h5m` files of the same mesh
