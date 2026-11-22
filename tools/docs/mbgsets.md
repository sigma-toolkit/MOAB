# mbgsets {#tools_mbgsets}

Export the parent/child and containment relations between the entity sets of a mesh file as a directed graph in Graphviz `dot` format, written to standard output. Useful for inspecting the geometric topology of a CAD-based model or the block and boundary sets of a mesh.

## Synopsis

```
mbgsets [-a | [-g] [-m] [-n]] [-s] [-P | -p] [-C | -c] <input_file>
mbgsets -h
```

Single-letter flags may be combined, for example `-gm`.

## Options

Which sets are written. The default is `-gmn`; if any of `-g`, `-m`, `-n` is given, only the sets they name are written.

| Flag | Description |
|---|---|
| `-a` | All sets, including sets that have no recognised tag |
| `-g` | Geometric topology sets (vertices, curves, surfaces, volumes), labelled with their ids |
| `-m` | Material sets (blocks), Neumann sets and Dirichlet sets, labelled with their ids |
| `-n` | Sets that have a name |

How the links are drawn. By default both kinds are written with solid lines.

| Flag | Description |
|---|---|
| `-s` | Label surface-to-volume links with the sense |
| `-P` | Do not write parent/child links |
| `-p` | Write parent/child links with dashed lines |
| `-C` | Do not write containment links |
| `-c` | Write containment links with dashed lines |
| `-h` | Print the help text |

## Example

```bash
mbgsets model.h5m > sets.dot
dot -Tpng sets.dot -o sets.png

# geometry only, with surface senses, containment dashed
mbgsets -g -s -c model.h5m | dot -Tsvg -o geom.svg
```

Exit status is 1 if the file cannot be read or the command line is invalid.
