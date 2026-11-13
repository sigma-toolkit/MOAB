# mbdepth {#tools_mbdepth}

Tag every element of a mesh with its depth: the number of element layers between it and the boundary of the mesh. Writes the mesh with the new tag.

## Synopsis

```
mbdepth [-t <tag_name>] <input_file> <output_file>
```

There is no `-h` option; run with fewer than two file names to see the usage message.

## Options

| Flag | Default | Description |
|---|---|---|
| `-t <tag_name>` | `depth` | Name of the integer tag to create. An existing tag of that name is deleted first. |

## What it does

1. Loads the input file and selects the elements of the highest dimension present (3, then 2, then 1).
2. Finds the skin of that set of elements. The elements that share a vertex with the skin get depth 0.
3. Repeats inwards: the not-yet-tagged elements that share a vertex with the previous layer get the next depth value.
4. Sets the dense, one-integer tag on the elements, with initial value -1 for any element that is not reached, and writes the whole mesh to the output file.
5. Prints `Maximum depth: <n>`, the number of layers found.

## Exit codes

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Bad command line |
| 2 | The input could not be read or the output could not be written |
| 3 | Internal error |

## Example

```bash
mbdepth -t layer hex_mesh.h5m hex_mesh_depth.h5m
```
