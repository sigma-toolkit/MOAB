# mbmerge {#tools_mbmerge}

Merge coincident vertices of a mesh, to obtain a conformal mesh from pieces that were meshed or loaded separately. Supports merging on the skin only (default), merging all vertices, merging by a tag, and, in a parallel build, merging many mesh files into one.

## Synopsis

```
mbmerge [-s | -a | -t <tag_name> | -f] [-e <tolerance>] <input_file> <output_file>
```

## Options

| Flag | Default | Description |
|---|---|---|
| `-s`, `--simple` | on | Simple merge: take the skin of the 3-D elements and merge the vertices that coincide within the tolerance. |
| `-a`, `--all` | off | Merge all duplicate vertices, including interior ones. |
| `-t <tag_name>` | none | Merge vertices based on an integer tag on the vertices: those with the same tag value are merged. |
| `-e`, `--mergetolerance <tol>` | 1e-4 | Distance within which two vertices are considered the same (an absolute length, in mesh units). |
| `-f`, `--file` | off | Parallel build only. `<input_file>` is a text file with one mesh file name per line; the files are read round-robin by the MPI ranks, merged with the skin-based parallel merge and written to `<output_file>`. Does not work if there are more ranks than files. |

If both `-t` and `-a` are given, `-t` wins; if `-a` is given without `-t`, it wins over `-f` and `-s`.

## Examples

```bash
# Merge duplicate nodes on the skin of a mesh assembled from several parts
mbmerge parts.h5m conformal.h5m

# Merge every pair of vertices closer than 1e-6
mbmerge -a -e 1e-6 parts.h5m conformal.h5m

# Merge many files in parallel
ls piece_*.h5m > files.txt
mpirun -n 4 mbmerge -f -e 1e-6 files.txt merged.h5m
```

The output file extension selects the format; the parallel merge requires `.h5m`. The exit status is 1 if a file cannot be read or written or the merge fails.
