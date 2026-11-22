# mbvisumap {#tools_mbvisumap}

Visualize the weights of a remap map file. In the default "view" mode it writes one mesh with an edge for every non-zero weight, joining the source and the target point; in the other modes it writes, for a range of target or source degrees of freedom, the part of the source or target mesh that contributes to, or is affected by, each one, with the weights as a tag.

## Build requirements

Requires **HDF5**, **NetCDF** and **Eigen3**.

## Synopsis

```
mbvisumap -m <map.nc> [-r <fraction>]                                   # view mode (default)
mbvisumap -m <map.nc> -s <source.h5m> -t <target.h5m> -o <0|1> \
          [-b <first_src> -e <last_src>] [-c <first_tgt> -f <last_tgt>] [-d <dim>] [-g <dim>]
```

## Options

| Flag | Default | Description |
|---|---|---|
| `-m`, `--map <file>` | — | Map file in NetCDF (SCRIP) format, with `row`, `col` and `S`. |
| `-o`, `--typeOutput <n>` | 2 | `2`: view mode. `0`: row/column files in VTK format. `1`: row/column files in h5m format. |
| `-r`, `--raiseFraction <f>` | 0.05 | View mode: the source points are placed on a sphere of radius `1 + f`, the target points on the unit sphere, so each source point appears as the top of an umbrella. |
| `-s`, `--source <file>` | — | Source mesh (`-o 0` or `1`). Global ids must be the 1-based degrees of freedom of the map. |
| `-t`, `--target <file>` | — | Target mesh (`-o 0` or `1`), same convention. |
| `-d`, `--dimSource <n>` | 2 | Dimension of the source entities that carry the degrees of freedom: 2 for finite-volume cells, 0 for vertices of a spectral-element mesh. |
| `-g`, `--dimTarget <n>` | 2 | The same for the target mesh. |
| `-b`, `--startSourceID <n>`, `-e`, `--endSourceID <n>` | -1 | Range of source degrees of freedom (columns of the map), 1-based and inclusive. |
| `-c`, `--startTargetID <n>`, `-f`, `--endTargetID <n>` | -1 | Range of target degrees of freedom (rows of the map), 1-based and inclusive. |

## What it does

**View mode** (`-o 2`, default): only the map file is needed; the source and target centre coordinates are taken from the map itself. Writes `<map_name>.h5m` in the current directory, an edge mesh with one edge per non-zero weight, carrying the weight in the tag `weight`. The `.nc` extension and the path are removed from the map name.

**Row and column files** (`-o 0` or `1`):

- For each source degree of freedom *j* in the `-b`…`-e` range, writes `<map_name>_column<j>.vtk` (`.h5m` with `-o 1`) with the target entities that receive a non-zero weight from *j*, the weights in the tag `weight`.
- For each target degree of freedom *i* in the `-c`…`-f` range, writes `<map_name>_row<i>.vtk` (`.h5m`) with the source entities that contribute to *i*.
- With dimension 0 the vertices are extended by their adjacent cells so that the result can be displayed.

## Example

```bash
# view the whole map
mbvisumap -m map_ne30_to_ne120.nc -r 0.01

# the target cells affected by source dof 100, as VTK
mbvisumap -m map.nc -s source.h5m -t target.h5m -o 0 -b 100 -e 100
```
