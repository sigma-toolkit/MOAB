# mbtempest maps versus TempestRemap maps {#tools_mbtempest_vs_tempestremap}

## Policy

`mbtempest` maps are **not** required to match maps from TempestRemap's `GenerateOfflineMap`
bit for bit. The requirements are:

1. **Accuracy.** Overlap areas, and hence weights, are as close to the exact spherical geometry
   as the arithmetic allows; area is conserved to roundoff.
2. **Decomposition independence.** A map computed on any number of tasks is bit-for-bit identical
   to the serial map (`mbcmpmaps -t 0.0` reports a difference norm of exactly 0, including
   `area_*`, `frac_*` and the coordinate arrays).

The comparison below shows that where the two codes disagree beyond roundoff, MOAB is the one
that agrees with the exact geometry. Matching TempestRemap would mean reproducing its errors.

## Case studied

| | |
|---|---|
| Source | `ocn.scrip.nc`: 2,558,828 cells, unstructured ocean mesh, corners in radians, up to 8 corners with padding |
| Target | `atm.scrip.nc`: 1,548,800 cells, global rectilinear lat-lon grid, corners in degrees |
| MOAB | `mbtempest --type 5 --weights -l ocn.scrip.nc -l atm.scrip.nc --method fv --order 1 --method fv --order 1` (serial; identical on 11 tasks) |
| TempestRemap | `GenerateOverlapMesh` (default `--method fuzzy`) then `GenerateOfflineMap` 2.6 (2022-10-11), FV order 1 both sides |

`mbcmpmaps` reports a weight difference norm of 1.66e-6, a maximum entry difference of 7.0e-7,
6,941,130 nonzeros for MOAB and 6,939,945 for TempestRemap. Every difference falls into one of
the three classes below.

## 1. TempestRemap drops overlap faces smaller than 1e-13 sr

`GenerateOverlapMesh` discards any overlap face whose area is below a hard-coded `1.0e-13`
(TempestRemap `src/OverlapMesh.cpp`, `if (dArea < 1.0e-13) continue;`). There is no option to
keep them.

- All 1,185 entries present only in the MOAB map are such pieces (areas 5e-20 to 9.995e-14 sr,
  3.97e-11 sr in total). No entry is present only in the TempestRemap map.
- Order-1 FV weights are `overlap area / sum of the row's overlap areas` (target areas are
  corrected to the overlap), so a dropped piece also rescales every other weight in its row.
  This accounts for the largest entry differences (`map2 = 0` and the ~1e-7 changes beside them).
- Dropping the pieces loses their area: TempestRemap's overlap recovers the source area to about
  1e-12; MOAB keeps them and recovers it to 6.8e-15 on this case.

MOAB can drop slivers too, with `--sliver_area <a>` (default 0, off). `--sliver_area 1e-13`
removes 956 of the 1,185; the other 229 remain because MOAB applies the threshold to the area in
its gnomonic projection plane, TempestRemap to the spherical area.

## 2. TempestRemap's clipping moves vertices by up to ~1e-8

TempestRemap's overlap clips the target polygon against the great circle of each source edge
(Sutherland–Hodgman). `MeshUtilitiesFuzzy::CalculateEdgeIntersectionsSemiClip` treats a point as
lying on a circle when `|N . p| < 1e-12`, where `N = c0 x c1` is the **unnormalized** cross
product of the edge's endpoints. Since `|N|` is the edge's chord length, the test actually
accepts points up to `1e-12 / |c0 x c1|` from the circle — about **1e-8 rad (6 cm on the Earth)
for 1e-4 edges**, and proportionally more on finer meshes. When it fires, the intersection is
replaced by the nearby point, and later clipping steps carry the displacement into the
polygon's vertices.

### Single-cell demonstration

Ocean cell 2082472 is a convex hexagon (edges ~1.1e-4 rad) lying entirely inside atmosphere
cell 1094349, so its overlap is the cell itself and the overlap area must equal its area.
The great circle through its edge 0→1 passes 7.95e-9 rad from target corner 1; TempestRemap
snaps to that corner, and the hexagon's corners 0 and 1 come out displaced by 7.45e-9 and
7.66e-9. (`GenerateOverlapMesh_v1` does not do this and returns the exact corners.)

| | overlap area (sr) | relative error |
|---|---|---|
| exact cell area | 3.375851653216123e-08 | |
| MOAB (one-cell map, and the full-mesh map) | 3.375851653216748e-08 | 1.9e-13 |
| TempestRemap (`GenerateOverlapMesh`, all `--method` values) | 3.375920897544211e-08 | **2.0e-5** |

TempestRemap reads the cell exactly (its own area for the source face is 3.3758516532160e-08);
the error enters during clipping.

To reproduce, save the two cells as CDL and run:

```sh
ncgen -o src_cell.nc src_cell.cdl
ncgen -o tgt_cell.nc tgt_cell.cdl
GenerateOverlapMesh --a src_cell.nc --b tgt_cell.nc --out ov.g      # prints 3.375920897544211e-08
mbtempest --type 5 --weights --load src_cell.nc --load tgt_cell.nc \
          --method fv --order 1 --method fv --order 1 --file map.nc  # area_a = 3.375851653216748e-08
```

```
netcdf src_cell {
dimensions:
	grid_size = 1 ; grid_corners = 6 ; grid_rank = 1 ;
variables:
	int grid_dims(grid_rank) ;
	double grid_center_lat(grid_size) ; grid_center_lat:units = "radians" ;
	double grid_center_lon(grid_size) ; grid_center_lon:units = "radians" ;
	double grid_corner_lat(grid_size, grid_corners) ; grid_corner_lat:units = "radians" ;
	double grid_corner_lon(grid_size, grid_corners) ; grid_corner_lon:units = "radians" ;
	int grid_imask(grid_size) ;
data:
 grid_dims = 1 ;
 grid_center_lat = 0.64605846271990108 ;
 grid_center_lon = 4.9562118460388618 ;
 grid_corner_lat = 0.64611403262648059, 0.64617245746735641, 0.64612973550412933,
    0.64600340338991236, 0.64594442445997002, 0.64598441912755244 ;
 grid_corner_lon = 4.9563374542572927, 4.9562258632156251, 4.9561002460251089,
    4.9560865644085226, 4.9562011508036727, 4.9563205314454555 ;
 grid_imask = 1 ;
}

netcdf tgt_cell {
dimensions:
	grid_size = 1 ; grid_corners = 4 ; grid_rank = 1 ;
variables:
	int grid_dims(grid_rank) ;
	double grid_center_lat(grid_size) ; grid_center_lat:units = "degrees" ;
	double grid_center_lon(grid_size) ; grid_center_lon:units = "degrees" ;
	double grid_corner_lat(grid_size, grid_corners) ; grid_corner_lat:units = "degrees" ;
	double grid_corner_lon(grid_size, grid_corners) ; grid_corner_lon:units = "degrees" ;
	int grid_imask(grid_size) ;
data:
 grid_dims = 1 ;
 grid_center_lat = 37.10391124071613 ;
 grid_center_lon = 283.90909090909088 ;
 grid_corner_lat = 37.001719518889537, 37.001719518889537, 37.206148939081267, 37.206148939081267 ;
 grid_corner_lon = 283.80681818181819, 284.01136363636363, 284.01136363636363, 283.80681818181819 ;
 grid_imask = 1 ;
}
```

### Whole-mesh evidence

The target grid is global, so every ocean cell is fully covered and its `area_a` (the sum of its
overlap pieces) must equal its exact area. Over all 2,558,828 cells:

| relative error of `area_a` | median | 99% | 99.99% | max |
|---|---|---|---|---|
| MOAB | 3.9e-13 | 2.5e-11 | 3.0e-10 | 5.6e-10 |
| TempestRemap | 5.5e-13 | 3.6e-11 | **4.4e-8** | **2.1e-5** |

The bulk of both distributions is roundoff in the area of small pieces; the tail is TempestRemap's
alone. In the weights, 99.9% of rows without a dropped sliver differ by at most 1e-11; the 57 rows
above 1e-10 (up to 3e-7) are this snapping.

The exact areas are a fan of spherical triangles with the Van Oosterom–Strackee formula, with the
triple product formed from differences, `a . ((b - a) x (c - a))`, so that nearly parallel unit
vectors do not cancel; the result is independent of the fan's starting corner to ~1e-16 and
agrees with L'Huilier's formula to ~1e-15. (The plain `a . (b x c)` form loses several digits on
cells this small, and `long double` gives no extra precision on Apple Silicon.)

A fix in TempestRemap would be to normalize `N` before the `1e-12` tests, or scale the tolerance
by `|N|`.

## 3. Roundoff and metadata

- **Weights.** Apart from the two classes above, the codes compute the same intersection points
  by different formulas (MOAB: one great-circle intersection per point, with canonically ordered
  edge endpoints; TempestRemap: successive clipping). The resulting weights differ at the 1e-15 to
  1e-11 level.
- **Cell centers and corners** (`xc_*`, `yc_*`, `xv_*`, `yv_*`). For an FV side read from a SCRIP
  grid, both codes copy `grid_center_*` and `grid_corner_*` from the file (radians converted to
  degrees), so these arrays are identical in the two maps. A SCRIP grid converted to `.h5m` keeps
  its centres as cell tags, so `xc`/`yc` are again the file's. Otherwise centres are normalised
  corner averages; corners always come from the mesh vertices (latitude as `atan2(z, hypot(x, y))`,
  within an ulp or two of the input, where `asin(z)` loses up to ~25 ulp near the poles), padded by
  repeating the last one. The weights do not depend on them.

## See also

- [`mbtempest`](mbtempest.md), in particular `--sliver_area` and `--area_method`
- [`compareMaps`](compareMaps.md) (`mbcmpmaps`)
