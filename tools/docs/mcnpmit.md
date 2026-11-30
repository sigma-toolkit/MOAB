# mcnpmit {#tools_mcnpmit}

MCNP mesh interpolation tool. Reads a modified MCNP mesh tally (`meshtal`) file and interpolates its tally values and relative errors onto a set of target points, or onto the vertices of a target mesh, for example the vertices of a CFD mesh in IDEAS `.unv` format.

## Synopsis

```
mcnpmit <source_mesh> <target_mesh> <output_file>
```

All three arguments are required.

## Arguments

**`<source_mesh>`**: either

- a modified MCNP meshtal file, with this layout: a title card; one line naming the coordinate system, `Box` or `Cylindrical`; the line `Rotation Matrix:`; the 4x4 rotation matrix, one row per line; then the rest of the standard meshtal file. A MOAB `.h5m` file with the tally mesh is written next to the input as `<source_mesh>.h5m`; or
- that `.h5m` file from an earlier run, which skips parsing the meshtal file.

A source argument is taken as an `.h5m` file if its name contains `.h5m`.

**`<target_mesh>`**: either

- a list of points, in a file whose name contains `.qnv`: one point per line, `id,x,y,z`; or
- a mesh file readable by MOAB (for example a `.unv` file): its vertices are the points.

**`<output_file>`**: a text file with one line `id,x,y,z,tally,relative_error` for each target point found inside a cell of the tally mesh. For a target mesh the id is the vertex number in order of the mesh.

## What it does

1. Reads the meshtal file (or the `.h5m`) into a MOAB mesh of hexahedra with the tally and relative-error values as tags, and builds a kd-tree over it.
2. Transforms each target point into the coordinate system of the tally mesh, with the rotation matrix, and finds the hexahedron that contains it.
3. Writes the tally and relative error of that hexahedron to the output file, and prints timing and summary statistics.
4. For a target mesh, also writes `<output_file>.h5m`, the target mesh with the interpolated tally (tag `heating_tag`) and relative error (tag `error_tag`) as tags on its vertices.

Interpolation is piecewise constant: a point receives the values of the tally cell in which it lies.

## Example

```bash
mcnpmit meshtal.txt cfd_mesh.unv heating.csv
# later, reusing the converted tally mesh
mcnpmit meshtal.txt.h5m points.qnv heating_pts.csv
```
