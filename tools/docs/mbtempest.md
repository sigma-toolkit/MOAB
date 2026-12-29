# mbtempest {#tools_mbtempest}

A unified command-line tool for **climate-style mesh generation** and **conservative remapping weight computation**, built on top of MOAB and the TempestRemap library. Used heavily in the E3SM coupler workflow and as the offline counterpart to the iMOAB remap routines.

## What it does

`mbtempest` operates in a few distinct modes selected via `--type`:

- **Generate a sphere mesh from scratch** — Cubed-Sphere (CS), Regular Lat-Lon (RLL), or Icosahedral (ICO).
- **Compute the overlap (intersection) mesh** of two sphere meshes and optionally save it.
- **Compute conservative remapping weights** between a source and target mesh, with optional high-order, monotonic, and CAAS (Clip-And-Assured-Sum) variants.

Generated meshes are written in TempestRemap's Exodus-style NetCDF format; if the `--file` name ends in `.h5m`, that file goes to `<base>.g` and a MOAB `.h5m` file is written as well. Weight maps are written as `.nc` (SCRIP) files. See [Output formats](#output-formats).

## Quick-start examples

```bash
# Cubed-Sphere mesh, resolution 25
mbtempest --type 0 --res 25 --file cs25.h5m

# RLL mesh, 180 × 90 (lon × lat)
mbtempest --type 1 --res 90 --file rll180x90.h5m

# Icosahedral dual mesh
mbtempest --type 2 --res 25 --dual --file ico25_dual.h5m

# Overlap mesh of two existing sphere meshes
mbtempest --type 5 --load source.h5m --load target.h5m --intx intx.h5m

# FV → FV conservative weight map (defaults)
mbtempest --type 5 --load source.h5m --load target.h5m --weights --file weights_fv_fv.nc

# SE → FV weights, explicitly: cgll order-4 source → fv order-1 target
mbtempest --type 5 --load source_se.h5m --load target_fv.h5m \
          --order 4 --method cgll --global_id GLOBAL_DOFS \
          --order 1 --method fv   --global_id GLOBAL_ID    \
          --weights --file weights_se4_to_fv1.nc
```

Run `mbtempest --help` for the full option list. `mbtempest --manual` prints a short usage summary, and `mbtempest --diagnostics` lists the diagnostic dump variables described below.

## Mode reference (`-t`/`--type`)

| Value | Mode | Meaning |
|---|---|---|
| 0 | `CS` | Generate a Cubed-Sphere mesh. `--res N` controls the per-face resolution (N × N quads per panel). |
| 1 | `RLL` | Generate a Regular Lat-Lon mesh. `--res N` is the half-resolution; the mesh is `2N × N` (lon × lat). |
| 2 | `ICO` | Generate an Icosahedral mesh. Add `--dual` for the hex-pentagon dual. |
| 3 | `OVERLAP_FILES` | Compute the overlap of two on-disk meshes with TempestRemap's `GenerateOverlapMesh` and write it to `--file` in TempestRemap NetCDF format. Needs a NetCDF build. |
| 4 | `OVERLAP_MEMORY` | Same computation with the source/target held in memory. The overlap is written to the fixed names `tempest_intersection.h5m` and `moab_intersection.h5m`, and with `--weights` the map to `outWeights.nc`. Needs a NetCDF build. |
| 5 | `OVERLAP_MOAB` | Compute overlap using MOAB-native intersection; recommended default for parallel runs and the path used by E3SM. `--intx` saves the overlap mesh; `--weights` computes the map and writes it to `--file`. |

For modes 3–5, you must supply both meshes with `--load src.h5m --load tgt.h5m`. A `--type` value outside 0–5 selects mode 0.

## Options

### Mesh generation

| Flag | Type | Default | Description |
|---|---|---|---|
| `-t`, `--type <0..5>` | int | 0 (CS) | Mesh type selector — see table above. |
| `-r`, `--res <N>` | int | 5 | Mesh resolution (mode-dependent meaning). |
| `-d`, `--dual` | flag | off | Output the dual mesh (ICO only). |
| `-f`, `--file <path>` | string | `outputFile.nc` | Output filename: the generated mesh (modes 0–2), the overlap mesh (mode 3), or the weight map (mode 5, used only with `--weights`). |

### Inputs for overlap / remap workflows

| Flag | Type | Description |
|---|---|---|
| `-l`, `--load <path>` | string (repeatable) | Input mesh filenames. For overlap/weights modes, give exactly two: first is source, second is target. |
| `-i`, `--intx <path>` | string | Output filename for the intersection mesh (mode 5), written as `<base>.h5m`. It is written for inspection only; `mbtempest` does not read it back. |
| `--baseline <path>` | string | Output baseline file (regression-test artifact). Written only in serial runs with `--weights --verify`. |

### Discretization

| Flag | Type | Default | Description |
|---|---|---|---|
| `-m`, `--method <name>` | string (repeatable) | `fv` | Discretization method for source then target. One of `fv`, `cgll`, `dgll`, `pcloud`. Give the flag twice (one per side) for asymmetric pairs. |
| `-o`, `--order <N>` | int (repeatable) | `1` | Discretization order for source then target, in the range 1–4. Give twice for asymmetric pairs; a single value applies to both sides. |
| `-g`, `--global_id <tag>` | string (repeatable) | `GLOBAL_ID` | Tag name carrying global DoF IDs for source then target. Spectral element meshes typically use `GLOBAL_DOFS` instead of `GLOBAL_ID`. |
| `--fvmethod <name>` | string | `none` | FV-FV sub-method. One of `invdist`, `delaunay`, `bilin`, `intbilin`, `intbilingb`, `none`. Any value other than `none` turns conservation off; `bilin` and `delaunay` also skip the intersection. The value may also be a `;`-separated list of at most one of these methods and/or `normalize`, which scales every row of the finished map to sum to one for any discretization; for example `--fvmethod "bilin;normalize"`. `repair` is for conservative FV-FV maps of source order 2 or more, see [below](#badly-conditioned-source-cells). |
| `--nobubble` | flag | off | Do not use bubble functions on interior of spectral element nodes. |

### Intersection / coverage tuning

| Flag | Type | Default | Description |
|---|---|---|---|
| `-a`, `--advfront` | flag | off | Use advancing-front intersection instead of the Kd-tree algorithm. |
| `--gnomonic` | flag | off | Leave source cells that cannot overlap out of the coverage mesh, found with boxes in the gnomonic planes of the cube panels. Sends fewer cells between ranks and gives the same map. Not used with ghost layers, which source orders above 1 need. |
| `--enforce_convexity` | flag | off | Split concave cells of the input meshes into convex ones before intersection. |
| `--area_method <name>` | string | `vos` | Formula for spherical areas: `vos` (Van Oosterom-Strackee), `lhuiller`, `girard` or `gquad` (Gauss quadrature). |
| `--tolerance <eps>` | double | `1e-12` | Tolerance for matching/merging intersection points to existing mesh nodes and edges. |
| `--rrmgrids` | flag | off | The source and target domains need not coincide (e.g. a regionally-refined mesh, or meshes with holes). Cell areas are taken from the actual overlap where a cell is only partially covered, and the covered fraction is reported. |
| `--ghost <N>` | int | auto | Number of ghost layers in the coverage mesh. Auto-selects `0` for FV order 1 and for a `cgll`/`dgll` source, `p+1` for FV order `p > 1`, `2` for `--fvmethod bilin`, and `3` for `--fvmethod delaunay`, `invdist`, `intbilin` or `intbilingb`, whose stencils read the coverage mesh. `-2` gives every rank the whole source mesh. On more than one rank, fewer than `p-1` layers for FV order `p > 1`, `2` for `invdist` or `1` for the other methods is an error. |
| `--boxeps <eps>` | double | `1e-7` | Tolerance used for bounding-box checks during the intersection. |
| `--tolerance <eps>` | double | `1e-12` | Distance at which intersection points are matched to existing mesh nodes and edges (TempestRemap's `ReferenceTolerance`). |
| `--area_method <name>` | string | `vos` | Spherical area formula: `vos` (Van Oosterom–Strackee), `lhuiller`, `girard`, `gquad` (Gauss quadrature). |
| `--sliver_area <a>` | double | `0` (off) | Intersection polygons with a smaller area are dropped instead of being emitted as overlap cells. Their area is lost, so the overlap no longer recovers the mesh areas to roundoff. |
| `--vertex_collapse <d>` | double | `1e-12` | Intersection vertices closer than this are collapsed into one. |

### Weights & filters

| Flag | Type | Default | Description |
|---|---|---|---|
| `-w`, `--weights` | flag | off | Compute and emit the remap-weights file alongside the overlap. |
| `--noconserve` | flag | off | Skip the post-projection conservation enforcement. |
| `--volumetric` | flag | off | Use the volumetric-projection variant when computing weights. |
| `--monotonicity <0\|1\|2\|3>` | int | 0 | Monotonicity of the map: 0 = none; 1 = monotone (an FV → FV map is then built at order 1); 2 and 3 = TempestRemap's `mono2` / `mono3` variants, accepted only when a CGLL/DGLL grid is involved. |
| `--limiter <N>` | int | 0 | Non-linear CAAS post-filter applied to the projected field in the `--verify` application: 1 = global, 2 = local, 3 = local with adjacent cells, 4 = QLT. It does not change the weights that are written. |
| `--gll_assembly <mode>` | string | `exchange` | How the rows of a continuous-GLL target are assembled across ranks: `exchange` or `legacy` (see `MOAB_GLL_ASSEMBLY` below). |
| `--sparseconstraints` | flag | off | Use a sparse solver for constraints — recommended when the source/target has high-valence cells (typical of high-res RLL). |
| `--gll_assembly <mode>` | string | `exchange` | How the rows of a `cgll` target are assembled across ranks: `exchange` (identical on any rank count) or `legacy` (each rank writes its partial rows; for A/B comparison only). |

### Validation / verification

| Flag | Description |
|---|---|
| `--checkmap` | After computing the weights, verify conservation and consistency on the resulting map. The explicit check runs in serial only. |
| `--verify` | Project analytical reference functions through the map and report error metrics. Needs `--weights`. |
| `--var <tagname>` | Tag name of the variable to use in the verification study. Error metrics are computed for the built-in analytical fields `SH`, `FH`, `SV` and `C`; user-defined variables may not have error metrics. |
| `--soln_output <prefix>` | With `--verify`: also write the source and target meshes with the analytical and projected solution tags, as `<prefix>_src.h5m` and `<prefix>_tgt.h5m`. |

### Badly conditioned source cells

A map of order `p` fits `p * p` polynomial terms to the cells around each source cell. Where that fit is badly conditioned, the cell drops to order 1, with the warning `Poor conditioning in fit matrix`. This happens at some cells of hexagon, triangle and latitude-longitude meshes, and at many cells near a coast. It is the default, and it does not change.

`--fvmethod repair` (`fv_method` in iMOAB) fits these cells again, and only these: the terms of total degree `p - 1` or less, on rings of cells around the corners until there are `p * p` cells, and one ring more. The degree is lowered while the weights of an overlap piece have absolute values that sum to more than 5. The map stays conservative and keeps constant fields. The run prints how many cells were fitted again, by degree, after the warnings. The option is recorded in the `remap_options` attribute of the map.

- The wider patch can need more ghost layers than the default fit. If it meets the end of the coverage mesh, every rank stops with an error that says so.
- Near a coast the repaired map is more accurate. It can also overshoot more at sharp fronts, and amplify noise more if a field is mapped back and forth many times. Use a limiter for fields that must stay within bounds.

### Performance / I/O / misc

| Flag | Description |
|---|---|
| `--skip_intersection` | Skip the mesh-intersection step. Set automatically for `--fvmethod bilin` and `delaunay`, which do not use the overlap mesh. |
| `--skip_output` | Skip all I/O (for performance studies). |
| `-v`, `--verbose` | Verbose diagnostic output during intersection and map computation. |
| `--diagnostics` | List the diagnostic dump environment variables and exit. |
| `--manual` | Print a short usage summary and exit. |
| `--version` | Print version info and exit. |
| `-h`, `--help` | Print the option list and exit. |

## Discretization-method cheat sheet

| Source | Target | Typical CLI |
|---|---|---|
| FV (order 1) | FV (order 1) | `--method fv --order 1` *(default)* |
| SE / CGLL (order p) | FV (order 1) | `--method cgll --order p --global_id GLOBAL_DOFS` source, `--method fv --order 1` target |
| FV (order 1) | SE / CGLL (order p) | symmetric of the above |
| DGLL (order p) | DGLL (order q) | `--method dgll --order p` source, `--method dgll --order q` target |
| Point cloud | FV | `--method pcloud` source, `--method fv --order 1` target |

When pairing two different discretizations you must give `--method`, `--order`, and `--global_id` **twice**: the first occurrence applies to the source, the second to the target.

## Recommended monotonicity / filter combinations

| Goal | Recipe |
|---|---|
| Plain conservative high-order (no monotonicity) | `--order 4 --method cgll --monotonicity 0` |
| Monotone map | `--monotonicity 1` |
| Check the bounded (CAAS) application of a map | `--weights --verify --limiter 2` |
| MCT-style nonlinear "dual map" CAAS, BfB across rank counts | Compute a low-order monotone map and a high-order map separately, then apply with `--limiter 2`. The iMOAB driver applies these as a `dualMapPID` — see `test/parallel/imoab_dualmap_caas.cpp`. |

## Parallel execution

Prefix with an MPI launcher. A `.h5m` input must be partitioned first; NetCDF grids are partitioned on read:

```bash
mbpart 8 -z RCB source.h5m source_p8.h5m
mbpart 8 -z RCB target.h5m target_p8.h5m
mpiexec -n 8  mbtempest --type 5 \
    --load source_p8.h5m --load target_p8.h5m \
    --weights --file weights.nc
```

The map is bit-for-bit the same on any number of ranks, coordinates included; `mbcmpmaps -t 0` checks it.

The intersection, weight computation, and output write all parallelize via MPI. `.h5m` inputs are read with `PARALLEL=READ_PART;PARTITION=PARALLEL_PARTITION;PARALLEL_RESOLVE_SHARED_ENTS`, so partition both meshes with [`mbpart`](mbpart.md) into at least as many parts as ranks: a rank that receives no elements aborts the run. Writing a `.nc` map on more than one rank needs parallel NetCDF or PnetCDF; without it the map is written to `<base>.h5m`. For very large grids combine with:

```bash
mbtempest --type 5 --load ... --load ... \
    --weights --file w.nc \
    --sparseconstraints --ghost 3 \
    --intx intx.h5m
```

`--rrmgrids` (deprecated) is for meshes that do not cover the same domain. It is a correctness
flag, not a performance one: it tells the area correction that a partially covered cell
should take its area from the overlap rather than from geometry.

`--intx` saves the intersection mesh so that it can be inspected, for example with [`mbintxchk`](mbIntxCheck.md); a later run does not read it back.

## Output formats

- Mesh generation (modes 0–2): TempestRemap's Exodus-style NetCDF file. With a `--file` name ending in `.h5m`, that file is written to `<base>.g` and the mesh is also written as MOAB `.h5m`. There is no SCRIP grid writer here; use [`mbconvert`](mbconvert.md) for that.
- Overlap meshes: TempestRemap NetCDF in `--file` (mode 3); MOAB `.h5m` in `--intx` (mode 5).
- Weight maps: `.nc` (SCRIP); a name with any other extension is written in MOAB's HDF5 map format. For an FV side read from a SCRIP grid, the map's `xc`/`yc`/`xv`/`yv` are copied from that file, as in TempestRemap. A SCRIP grid converted to `.h5m` (`mbconvert`, then `mbpart`) keeps its centres as the `GRID_CENTER_LON`/`GRID_CENTER_LAT` cell tags, so its `xc`/`yc` are the file's too, and its corners come from the mesh vertices within an ulp or two of the file's. For other meshes, centres are the normalised means of the corners. Reload with [`compareMaps`](compareMaps.md) for diffing, or via `iMOAB_LoadMapFile` in the E3SM coupler.

## Diagnostic dumps (environment variables)

`mbtempest --diagnostics` prints this list at runtime; it is reproduced here so the variables
are discoverable without running anything.

These write internal orderings and intermediate quantities that no command-line output exposes.
They exist because a bit-for-bit difference between two runs — serial versus parallel, or two
rank counts — is almost always a difference in one of them. Each takes a path *prefix*: the stencil and
GLL-assembly dumps write `<prefix>.<rank>` on every MPI rank, the overlap-order dump
`<prefix>.<seq>.<rank>`, the apply dump `<prefix>.<applyId>.<rank>`, and the in-circle dump a
single file at the given path. They are independent of each other, cost nothing when unset,
and never change the computed map.

| Variable | Dumps | Use it when |
|---|---|---|
| `MBTEMPEST_DUMP_OVERLAP_ORDER` | every intersection polygon in visiting order: `<src GID> <tgt GID> <ghost> <area> \| <x y z> ...` | cell areas (`area_a`/`area_b`) or conservative weights differ — separates a differing piece *set* from differing piece *areas* from a differing *polygon* |
| `MBTEMPEST_DUMP_STENCIL` | the reconstruction stencil of each source cell: `<src GID> <n> <adj GID>:<ring> ...` | high-order FV (`-o 2` and above) differs — a differing stencil set means the coverage is truncating a ring, so the fix is more ghost layers |
| `MBTEMPEST_DUMP_GLL_ASSEMBLY` | each continuous-GLL degree of freedom's nodal-area terms in summation order: `<GLOBAL_DOFS> <n> <elem GID>:<J_e> ... = <sum>` | `area_a` differs for a CGLL source — a differing term *set* means the sum is partial and needs cross-rank assembly; the same set in a different *order* needs only a sort |
| `MBTEMPEST_DUMP_INCIRCLE` | near-degenerate in-circle tests in the native Delaunay kernel | a Delaunay map differs by a flipped diagonal, to confirm the quad is co-circular within tolerance and the `GLOBAL_ID` tie-break decided it |
| `MBTEMPEST_DUMP_APPLY` | the vectors of every forward apply, one file per rank per apply: `C <source gdof> <value>` per source column, `R <target gdof> <owned> <result>` per target row | a projected field differs between rank counts — a differing *column* means the coverage did not receive that source value, a differing *row* with equal columns means the row itself differs; compare with `cmp_apply_dump.py` |

`MBTEMPEST_DUMP_GLL2_INPUTS` names a single file that receives the inputs of the GLL → GLL
map: the source, target and overlap face areas, the GLL Jacobians, the target nodal areas and
the node coordinates, at 17 significant digits.

One further variable is not a dump but a switch, read by the iMOAB library rather than by
`mbtempest` (whose equivalent is `--gll_assembly`):

| Variable | Effect | Use it when |
|---|---|---|
| `MOAB_GLL_ASSEMBLY` | `exchange` (default): the rows of a continuous-GLL target are assembled across ranks and every sharer of a node holds the same complete row; `legacy`: each rank keeps its partial rows normalised by its partial nodal area | A/B comparison of an online coupled run against the pre-assembly behaviour; with `legacy` the element copies of a shared target node differ between ranks |

With the default, the assembly may add source cells to the coverage of a continuous-GLL
target, so a coverage communication graph (`iMOAB_CoverageGraph`, or `iMOAB_ComputeCommGraph`
onto the intersection application) built *before* `iMOAB_ComputeScalarProjectionWeights` does
not know them. A graph from `iMOAB_ComputeCommGraph` over the intersection application's own
communicator (the E3SM coupler's case) is rebuilt by that call; any other is refused at the
receive with a message saying to build it after the weights.

The vertices in the overlap dump are written at 17 significant digits deliberately: a mesh
export (`mbconvert` to VTK) writes about 10, which is not enough to compare intersection
geometry and has twice led to the wrong conclusion that two overlap meshes were identical.

Comparison scripts for these dumps live with the `mbtempest` regression suite.

## See also

- [`mbIntxCheck`](mbIntxCheck.md) — `mbintxchk`, verify a generated intersection mesh
- [`compareMaps`](compareMaps.md) — `mbcmpmaps`, diff two weight maps in SCRIP format
- [mbtempest versus TempestRemap maps](mbtempest_vs_tempestremap.md) — why the two differ, and why matching TempestRemap is not a goal
- [`mbconvert`](mbconvert.md) — for converting outputs to other formats (e.g. emitting a generated CS mesh as SCRIP via `-o WRITE_FORMAT=SCRIP`)
- TempestRemap upstream: <https://github.com/ClimateGlobalChange/tempestremap>
