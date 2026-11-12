# mbsize {#tools_mbsize}

List the entity types in a MOAB-readable mesh file, plus counts and size statistics. Useful for quick inspection: "how many cells does this mesh have, what types, by which set?"

## Synopsis

```
mbsize [-f] [-h] [-g] [-m] [-t|-l|-ll] [-T] [-O <read_option>]... [-p[0|1|2]]
       [--] <mesh_file> [<mesh_file2> ...]
```

## What is printed

| Flag | Output |
|---|---|
| *(none)* | Per-type entity counts and measurement statistics (default) |
| `-t` | List tags and the count of entities of each type per tag |
| `-l` | With `-g` or `-m`: list the entities of each set, as handle ranges, instead of its statistics. On its own the statistics are still printed. |
| `-ll` | Verbose: list every entity in full. With `-g` or `-m` the entities of each set are then listed in full as well. |

`-t` takes precedence over `-ll`, which takes precedence over the statistics. With more than one file, a "Total for all files" report follows the per-file ones, unless `-l` or `-ll` is given.

## Grouping

| Flag | Adds a report |
|---|---|
| *(none)* | One report per input file (default) |
| `-g` | Per geometric topology set |
| `-m` | Per Dirichlet, Neumann and material set |

`-g` and `-m` can be given together.

## Other options

| Flag | Description |
|---|---|
| `-f` | List the available file formats and exit. |
| `-h` | Print the help text and exit. |
| `-O <option>` | Pass a read option. Repeat for multiple options. |
| `-p[0\|1\|2]` | MPI builds only: read in parallel (`0`), also resolve shared entities (`1`), also exchange ghosts (`2`). |
| `-T` | Time the read of each file. |
| `--` | Treat all subsequent arguments as file names (lets file names begin with `-`). |

## Examples

```bash
mbsize  mesh.h5m                    # per-type stats
mbsize -t  mesh.h5m                 # break down by tag
mbsize -m  mesh.h5m                 # also one report per material/BC set
mbsize -m -l  mesh.h5m              # list the entities of each material/BC set
mbsize -g  mesh.h5m mesh2.h5m       # per geometric topology, across two files
```
