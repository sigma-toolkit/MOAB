# mbaddnc {#tools_mbaddnc}

Add a variable from a NetCDF file as a tag on an existing mesh file, so that the data can be viewed with the mesh (for example in VisIt). Intended for data on unstructured climate meshes such as Homme or MPAS.

## Build requirements

Requires **HDF5** and **NetCDF**.

## Synopsis

```
mbaddnc -i <mesh_file> -n <data.nc> -v <variable> [-o <out.h5m>] [-s <coarse_se_mesh>]
```

## Options

| Flag | Default | Description |
|---|---|---|
| `-i`, `--input <file>` | — | Input mesh. Its vertices, edges or cells must carry `GLOBAL_ID`. |
| `-n`, `--netcdfFile <file>` | — | NetCDF file that holds the variable, ordered consistently with the mesh `GLOBAL_ID`s. |
| `-v`, `--var <name>` | — | Name of the variable to read. |
| `-o`, `--output <file>` | `out.h5m` | Output mesh file. |
| `-s`, `--sefile <file>` | none | Coarse spectral-element mesh that carries the `GLOBAL_DOFS` tag; if given, the data are also arranged per element of that mesh and written to `atm2.h5m`. |

## What it does

1. Loads the mesh and maps `GLOBAL_ID` to entity handle for vertices, edges and cells.
2. Opens the NetCDF file, looks up the variable and compares each of its dimension lengths with the number of vertices, edges and cells of the mesh. A dimension that matches decides which kind of entity receives the data (when several match, vertices take precedence over cells, and cells over edges).
3. Creates a dense tag named like the variable, of type integer or double (`float` variables are stored as double), with the length of the other dimension, if any. Values are matched by global id: entity with id *k* receives entry *k* − 1 of the variable.
4. For a three-dimensional double or float variable of the form (`time`, *n*, columns) on vertices, and a file that has a `time` variable, one tag of length *n* is created per time step, named `<variable>_t<time value>`.
5. Writes the mesh with the new tag(s) to the output file.

Supported are integer, float and double variables with one or two dimensions, and the three-dimensional case above. A variable with any other shape is skipped and the mesh is written unchanged.

## Example

```bash
# add the field LONGXY of a land surface data file to the atmosphere mesh
mbaddnc -i wholeFineATM.h5m -n surfdata_ne11np4_simyr1850_c160614.nc \
        -o whole_LONGXY_surfdata.h5m -v LONGXY
```
