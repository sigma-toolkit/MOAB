# mbaddchunk {#tools_mbaddchunk}

Add the decomposition of an E3SM run onto the cells of an existing mesh, as integer tags, so that the chunks and the processes that own them can be displayed (for example in VisIt). Reads either a CAM chunk description file or a coupler global-segment-map (gsmap) file.

## Build requirements

Requires **HDF5** and **NetCDF**.

## Synopsis

```
mbaddchunk -i <mesh_file> [-n <chunk_file>] [-g <gsmap_file>] [-o <out.h5m>]
```

## Options

| Flag | Default | Description |
|---|---|---|
| `-i`, `--input <file>` | `penta3d.h5m` | Input mesh. Its cells must carry `GLOBAL_ID`. |
| `-n`, `--chunkFile <file>` | none | Chunk description file written by a CAM run. |
| `-g`, `--gsMAPfile <file>` | none | gsmap file. |
| `-o`, `--output <file>` | `penta3d_ch.h5m` | Output mesh. |

## Input file formats

**Chunk file** (`-n`): a sequence of records, each `proc chunk_id ncols` followed by `ncols` global ids of cells. The cells get the integer tags `ProcID` (= `proc`) and `ChunkID` (= `chunk_id`); cells that are not listed keep the value -1.

**gsmap file** (`-g`): a first line `comp_id nsegments gsize`, followed by `nsegments` lines `start length pe`. Segment *i* covers the global ids `start … start+length-1`; its cells get the tags `<gsmap_file>_proc` (= `pe`) and `<gsmap_file>_seg` (= *i*). The tag names include the file name as given on the command line.

Both files can be given in one run. The output is the whole input mesh plus the new tags; a file given by `-n` or `-g` that cannot be opened ends the run with exit status 1.

## Example

```bash
mbaddchunk -i penta3d.h5m -n chunks_on_proc.txt -o penta3d_ch.h5m
```
