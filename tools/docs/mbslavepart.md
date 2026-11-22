# mbslavepart {#tools_mbslavepart}

Partition a "slave" mesh to follow the partitioning of a "master" mesh: every element of the slave mesh is assigned to the part of the master mesh in which its centroid lies. Used to give two different grids of the same domain, for example two MPAS or atmosphere/ocean grids, matching decompositions before computing intersections or maps in parallel.

## Synopsis

```
mbslavepart -m <master_mesh> -s <slave_mesh> [-o <output>] [-d <dim>] [-p <part>] [-e <eps>] [-b <eps>] [-K] [--spherical]
```

Both mesh files are required, otherwise the help text is printed and the exit status is 1. The tool can be run with MPI; the files are then read in parallel and the output is written with `PARALLEL=WRITE_PART`.

## Options

| Flag | Default | Description |
|---|---|---|
| `-m`, `--master <file>` | — | Master mesh. It must contain `PARALLEL_PARTITION` sets, otherwise the tool stops with "No partition sets found in the master mesh". |
| `-s`, `--slave <file>` | — | Slave mesh to be partitioned. |
| `-o`, `--output <file>` | `slavemesh.h5m` | Output mesh. |
| `-d`, `--dim <n>` | 3 | Dimension of the entities used for the partitioning (use 2 for surface meshes). |
| `-p`, `--defaultpart <n>` | 0 | Part given to a slave element whose centroid is not found in the master mesh. A warning with the count of such elements is printed. |
| `-e`, `--eps <tol>` | 1e-2 | Tolerance of the point search in the master mesh. |
| `-b`, `--beps <tol>` | 1e-4 | Tolerance of the bounding-box search. |
| `-K`, `--keep` | off | Keep the partition sets already present in the slave mesh. The new ones are stored with the tag `PARALLEL_PARTITION_SLAVE` instead of replacing `PARALLEL_PARTITION`. |
| `--spherical` | off | The meshes lie on a spherical surface (climate meshes). Both meshes are scaled to the unit sphere for the search and the slave mesh is scaled back to its original radius afterwards. |

## What it does

1. Loads the master and the slave mesh and finds the `PARALLEL_PARTITION` sets of the master.
2. Builds a kd-tree on the master elements of dimension `-d`.
3. For each slave element, locates its centroid in the tree and gives the element the part of the master element that contains it (or `-p` if none does).
4. Replaces the partition sets of the slave mesh (unless `-K`) by new sets, one per part, containing the slave elements assigned to it, and writes the slave mesh.
5. Prints the number of elements and parts of both meshes.

## Example

```bash
mbslavepart -d 2 --spherical -m x1.2562.grid.h5m -s x1.10242.grid.h5m -o mpas_slave.h5m -e 1e-8 -b 1e-6
```
