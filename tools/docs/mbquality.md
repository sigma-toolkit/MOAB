# mbquality {#tools_mbquality}

Report mesh quality measures for every type of element in a mesh, using the Verdict library: for each element type the minimum and maximum of every applicable measure is printed. Optionally writes the per-element values to a CSV file.

## Synopsis

```
mbquality <input_file> [<output_file.csv>]
```

## What it does

1. Loads the input file. With more than one MPI rank, the file is read in parallel by partition and shared entities are resolved.
2. Creates all faces and edges that are adjacent to the 3-D cells, so that they are measured too.
3. For each entity type that has quality measures (edges, triangles, quadrilaterals, tetrahedra, pyramids, wedges, hexahedra and so on) prints the number of entities and a table with the name, minimum and maximum of each measure, for example edge ratio, aspect ratio, Jacobian or skew. In parallel the extrema are reduced to rank 0, and entities owned by other ranks are not counted twice.
4. With a second argument, writes for every entity type a header line and one row per entity (entity id followed by all of its measures, comma separated) to that file.

The size-based measures are computed relative to a unit size.

## Limits

The CSV output is not available in a parallel run; giving a second argument with more than one rank is an error. A file that cannot be read gives exit status 1.

## Examples

```bash
mbquality mesh.h5m

# also write all per-element values
mbquality mesh.h5m quality.csv

mpirun -n 4 mbquality mesh.h5m
```
