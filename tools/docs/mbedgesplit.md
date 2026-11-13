# mbedgesplit {#tools_mbedgesplit}

Compute, for two meshes on the sphere, the decomposition of each edge of the target mesh into pieces that bound the cells of their intersection mesh, in the form needed for edge-based (for example, vector or flux) maps. The tool intersects the two meshes first, then splits the edges and writes the intersection mesh, the target mesh with edge information, and, when possible, a NetCDF edge map.

## Build requirements

Requires **HDF5** and **NetCDF**. The NetCDF edge map is written only when MOAB is built with PnetCDF (`MOAB_HAVE_PNETCDF`); with MPI the parallel writer is used and the file name gets a `p<nranks>_` prefix.

## Synopsis

```
mbedgesplit -s <source_mesh> -t <target_mesh> [-i <intx_file>] [-p <edge_map.nc>] [options]
```

Run with MPI (`mpirun -n <N> mbedgesplit ...`) to distribute the meshes.

## Options

| Flag | Default | Description |
|---|---|---|
| `-s`, `--source <file>` | — | Source mesh. |
| `-t`, `--target <file>` | — | Target mesh. |
| `-i`, `--intersectionFile <file>` | `intx.h5m` | Output intersection mesh. |
| `-p`, `--edgeTarget <file>` | `target_edge.nc` | Output NetCDF edge map for the target mesh. |
| `-R`, `--radius <r>` | 1 | Radius of the sphere; both meshes are scaled to it. |
| `-e`, `--epsilon <eps>` | 1e-12 | Relative error of the intersection; the absolute tolerance is `R * eps`. |
| `-b`, `--boxerror <eps>` | 1e-4 | Relative error for box boundaries. |
| `-a`, `--areaTol <tol>` | 5e-12 | Area recovery tolerance used when splitting edges. |
| `-k`, `--kdtreeOption` | off | Intersect with a kd-tree instead of the advancing-front method. |
| `-w`, `--writeFiles` | off | Write per-rank files of the intermediate meshes (parallel runs) and of the intersection (`second_mesh<rank>.h5m`, `covering_mesh<rank>.h5m`, `intersect<rank>.h5m`). |

## What it does

1. Loads both meshes (in parallel with shared entities resolved, when run on several ranks) and scales them to radius `R`.
2. Intersects them; in parallel, first builds the covering set of the source mesh on each rank.
3. Prints, for each rank, the arrival area, the intersection area and their relative error.
4. Writes the intersection mesh (`p<nranks>_<intx_file>` with parallel HDF5; with plain MPI only rank 0 writes `<intx_file>`).
5. Creates the dense double tags `EdgeRecoveryFraction`, `NumSubEnts`, `AreaDiff` and `Area` on the target mesh, splits the target edges, and writes the target mesh with that edge information (`p<nranks>_targetWithEdges.h5m`, with parallel HDF5).
6. Writes the NetCDF edge map when built with PnetCDF, as described above.

## Example

```bash
mpirun -n 4 mbedgesplit -s ne30.h5m -t ne120.h5m -i intx.h5m -p target_edge.nc -R 1.0
```
