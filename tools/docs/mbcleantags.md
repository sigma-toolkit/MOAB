# mbcleantags {#tools_mbcleantags}

Remove tags from a mesh file: either delete the tags in a given list, or keep only the tags in a given list and delete all others. Tags are matched by name.

## Build requirements

Built when MOAB is configured with HDF5 (CMake option `ENABLE_HDF5`).

## Synopsis

```
mbcleantags -i <input_file> -o <output_file> [-d <tag1:tag2:...>] [-k <tag1:tag2:...>]
```

## Options

| Flag | Description |
|---|---|
| `-i`, `--input <file>` | Input mesh file. |
| `-o`, `--output <file>` | Output mesh file; the format is chosen from the extension. |
| `-d`, `--deleteTags <list>` | Colon-separated names of the tags to delete. |
| `-k`, `--keepTags <list>` | Colon-separated names of the tags to keep; every other tag is deleted. |

If both `-d` and `-k` are given, `-k` is ignored and only the tags named by `-d` are deleted. Names in a list that match no tag are skipped silently.

## What it does

1. Loads the input file.
2. Builds the list of tags to delete from `-d`, or, with `-k`, from all tags of the file that are not in the keep list.
3. Deletes those tags, together with their data.
4. Writes the whole mesh to the output file.

With `-k`, the tags the file readers create themselves, such as `GLOBAL_ID` or `MATERIAL_SET`, are deleted too unless they are listed.

## Examples

```bash
# Drop two work tags
mbcleantags -i run.h5m -o clean.h5m -d tag_a:tag_b

# Keep only the global ids and one field
mbcleantags -i run.h5m -o small.h5m -k GLOBAL_ID:T_field
```
