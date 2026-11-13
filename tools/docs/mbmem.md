# mbmem {#tools_mbmem}

Report how much memory MOAB uses to store a mesh: per entity type, per tag, in total, and, where the operating system provides it, for the whole process. It is also an example of how to query MOAB's memory use through `Interface::estimated_memory_use`.

## Synopsis

```
mbmem [-H|-b|-k|-m|-g] <filename> [<filename> ...]
mbmem [-H|-b|-k|-m|-g] -T
mbmem -h
```

## Options

| Flag | Description |
|---|---|
| `-H` | Human-readable units (the default) |
| `-b` | Bytes |
| `-k` | Kilobytes (1 kB = 1024 bytes) |
| `-m` | Megabytes (1 MB = 1024 kB) |
| `-g` | Gigabytes (1 GB = 1024 MB) |
| `-T` | Test mode: build a series of generated test meshes and print the statistics after each step. Input files may be given as well and are read afterwards. |
| `-h` | Print the help text |

The usage line printed on a command-line error omits `-g`, which is accepted.

## What it does

All the files given are read into the same MOAB instance, so the figures are for their union. It then prints:

1. A table per entity type with the memory used and allocated for entities, adjacency data and tag data, and their total.
2. A table per tag with its data type, storage type (dense, sparse, bit) and the memory used and allocated. Used memory is 0 for tags without data.
3. Totals for memory, entities, adjacency and tags, as used/allocated.
4. A `SYSTEM` section with the virtual memory and resident set size of the process, read from `/proc/self/stat` on Linux. On other systems only the resident set size is printed, to standard error, from `getrusage`; its value is not reliable on macOS, where `ru_maxrss` is already in bytes.

## Example

```bash
mbmem -m big_mesh.h5m
mbmem -T -k
```

The exit status is 1 if a file cannot be read.
