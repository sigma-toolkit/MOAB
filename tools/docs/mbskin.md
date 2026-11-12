# mbskin {#tools_mbskin}

Compute the skin (boundary) of a mesh. Optionally writes the skin or the whole mesh to a file, tags the skin vertices, or puts the skin in a Neumann set (sideset).

## Synopsis

```
mbskin [-a] [-b <block_num> [-b ...]] [-l] [-m] [-M <n>] [-p] [-s <sideset_num>] [-S] [-t|-T <name>] [-w] <input_file> [<output_file>]
mbskin -h
```

## Options

| Flag | Effect |
|---|---|
| `-a` | Compute the skin using vertex-to-element adjacencies (more memory, less time) |
| `-b <block_num>` | Compute the skin only for material set (block) `<block_num>`; may be repeated |
| `-l` | List the number of faces or edges and of vertices in the skin |
| `-m` | Merge duplicate vertices before skinning, with tolerance `min_edge_length/4` |
| `-M <n>` | Merge duplicate vertices before skinning, with tolerance `<n>` |
| `-p` | Print CPU time and memory use |
| `-s <sideset_num>` | Put the skin in a Neumann set (sideset) with id `<sideset_num>` |
| `-S` | Use structured mesh information, when present, to speed up skinning |
| `-t` | Create an integer tag (default name `fixed`, default value 0) and set it to 1 on the skin vertices |
| `-T <name>` | As `-t`, but write the tag under `<name>` instead of `fixed` |
| `-w` | Write the whole mesh to `<output_file>` (otherwise only the skin is written) |
| `-h` | Print the help text |

## What it does

1. Reads the input mesh and, with `-m` or `-M`, merges duplicate vertices.
2. Selects the elements of the highest dimension present (volume elements if any exist; otherwise face elements), restricted to the blocks given with `-b`.
3. Generates the **skin** of that set of elements.
4. With `-t`, sets the tag to 1 on all vertices of the skin; with `-s`, adds the skin entities to a Neumann set.
5. If an output file is given, writes the skin entities as one set tagged as material set 10000, or the whole mesh with `-w`.

## Example

```bash
mbskin  volumes.h5m  skin.h5m                 # write only the skin
mbskin  -t -w  volumes.h5m  volumes_fixed.h5m # whole mesh with a `fixed` tag: 1 on skin vertices, 0 elsewhere
```

## Notes

- The `fixed` tag follows the Mesquite convention: vertices with `fixed=1` are held in place during mesh quality improvement, so `mbskin -t -w` produces Mesquite test input.
- Works on any mixed-dimension mesh by picking the highest dimension present.
