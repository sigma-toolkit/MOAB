# mbumr {#tools_mbumr}

Generate a hierarchy of uniformly refined meshes from an input mesh, using MOAB's `NestedRefine`. Each level refines the previous one by a given degree, and the levels can be written to files. Works on edge, triangle, quadrilateral, tetrahedral and hexahedral meshes.

## Synopsis

```
mbumr -d <dim> [-n <levels>] [-L <degrees>] [-V <volume>] [-t] [-s] [-o] [-O] <input_file>
mbumr -d <dim> -q <input_file>
mbumr -h
```

## Options

| Flag | Default | Description |
|---|---|---|
| `-d <dim>` | 0 | Dimension of the mesh. Required with `-L`, `-V` and `-q`. |
| `-n <levels>` | 1 | Number of levels of the hierarchy; with `-V`, a maximum number of levels. |
| `-L <degrees>` | 2 for every level | Degree of refinement of each level: a comma-separated list, or one number for all levels. Valid degrees are 2, 3 and 5 for dimensions 1 and 2, and 2 and 3 for dimension 3. A short list is padded with its first value. `-d` and `-n` must precede `-L` on the command line. |
| `-V <volume>` | — | Choose degrees and number of levels so that the maximum element volume (an absolute value) is reduced to approximately `<volume>`. Requires `-d`; `-n` can limit the number of levels. |
| `-q` | off | Print the maximum element volume of the input mesh and exit. Useful for choosing a value for `-V`. |
| `-t` | off | Print the time taken to generate the hierarchy. |
| `-s` | off | Print the number of vertices, edges, faces and cells of each level (with `-V` also the maximum volume of each level). |
| `-o` | off | Write each refined level to a file in the current directory, named `<input_name>_ML_<level>.vtk` (`.h5m` in a parallel build). |
| `-O` | off | Enable the optimized refinement mode of `generate_mesh_hierarchy`. |
| `-h` | | Print the help text. |

Options and values are separated by a space, as in `-n 3`. In an MPI build the input is read in parallel when run on more than one rank, and the shared interface is resolved.

## What it does

1. Reads the input mesh.
2. With `-q`, prints the maximum volume and stops.
3. With `-V`, computes the sequence of degrees; otherwise uses `-L`, or degree 2 for each of the `-n` levels.
4. Generates the hierarchy; level 0 is the input mesh.
5. Prints statistics (`-t`, `-s`) and writes the levels (`-o`).

The exit status is 0 on success and 1 on a usage error.

## Examples

```bash
# three levels of 2x refinement of a surface mesh
mbumr -d 2 -n 3 -s -o mesh.vtk

# one level of 3x refinement of a hex mesh
mbumr -d 3 -n 1 -L 3 -o hexes.h5m

# find out the largest volume, then refine until it is below 0.01
mbumr -d 3 -q tets.h5m
mbumr -d 3 -V 0.01 -s tets.h5m
```
