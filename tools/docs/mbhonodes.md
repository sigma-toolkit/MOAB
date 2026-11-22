# mbhonodes {#tools_mbhonodes}

Add higher-order nodes to the hexahedra of a mesh, for example converting an 8-node hex mesh into a 27-node one, and write the result.

## Synopsis

```
mbhonodes [-o <output_file>] [-e] [-f] [-v] <input_file>
mbhonodes -h
```

The input file is a positional argument; `-i` is not accepted.

## Options

| Flag | Default | Description |
|---|---|---|
| `-o`, `--outFile <file>` | `outfile.h5m` (`outfile.vtk` when MOAB is built without HDF5) | Output mesh file. |
| `-e`, `--edge` | off | Do **not** create mid-edge nodes. |
| `-f`, `--face` | off | Do **not** create mid-face nodes. |
| `-v`, `--volume` | off | Do **not** create mid-volume nodes. |
| `-h` | | Print the help text. |

With none of `-e`, `-f`, `-v` all three kinds of nodes are created, giving a 27-node hexahedron.

## What it does

1. Loads the input file.
2. Collects all hexahedra of the mesh in a set and calls `Interface::convert_entities` on it with the requested kinds of mid-nodes.
3. Writes the mesh. Only hexahedra are converted; other element types are left as they are.

## Examples

```bash
# 8-node hexes to 27-node hexes
mbhonodes in.h5m -o o2.h5m

# Add mid-volume nodes only
mbhonodes in.h5m -o o.h5m -f -e
```
