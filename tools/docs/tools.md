# MOAB Tools Directory {#tools_build}

This directory contains miscellaneous tools built on MOAB. Some, like `mbconvert` and `mbsize`, are useful examples of how to write MOAB applications. Others, like `mbpart`, are useful both as standalone tools and as building blocks to embed in other applications.

## Tools overview

| Tool | Purpose |
|---|---|
| `mbconvert` | Converts mesh between any two formats MOAB can read/write |
| `mbtempest` | Climate mesh generation and conservative remap weight computation |
| `mbcleantags` | Delete a list of tags from an `.h5m` file, or keep only a given list ([mbcleantags.md](mbcleantags.md)) |
| `mbintxchk` | Verify a precomputed mesh intersection ([mbIntxCheck.md](mbIntxCheck.md)) |
| `mbcmpmaps`, `mbcmpfiles` | Diff weight maps / per-tag mesh files ([compareMaps.md](compareMaps.md), [compareFiles.md](compareFiles.md)) |
| `measure` | Length / area / volume routines compiled into `mbsize` ([measure.md](measure.md)) |
| `mbsize` | Reads mesh and prints size by geometric owner or block/boundary |
| `mbskin` | Computes and outputs the mesh skin; can tag the skin vertices |
| `mbsurfplot` | Plots the mesh of a geometric surface projected to a plane |
| `mbtagprop` | Propagate tags from entity sets to their contained entities |
| `hexmodops` | Dual-based hex meshing research support |
| `spheredecomp` | Decompose a tet mesh into hexes that resolve vertex-located spheres |
| `mbpart` | Static partitioner — Zoltan / Metis ([mbpart.md](mbpart.md)) |
| `mbdepth` | Tag each element with its layer depth from the mesh boundary ([mbdepth.md](mbdepth.md)) |
| `mbhonodes` | Add higher-order nodes to hexahedra ([mbhonodes.md](mbhonodes.md)) |
| `mbgsets` | Export entity-set relations as a Graphviz graph ([mbgsets.md](mbgsets.md)) |
| `mbmerge` | Merge coincident vertices of a mesh or of many mesh files ([mbmerge.md](mbmerge.md)) |
| `mbquality` | Report mesh quality measures per element type ([mbquality.md](mbquality.md)) |
| `mbmem` | Report MOAB memory use for a mesh ([mbmem.md](mbmem.md)) |
| `mbumr` | Generate a hierarchy of uniformly refined meshes ([mbumr.md](mbumr.md)) |
| `mbslavepart` | Partition a mesh to follow the partitioning of another ([mbslavepart.md](mbslavepart.md)) |
| `mbedgesplit` | Split target mesh edges along an intersection mesh for edge maps ([mbedgesplit.md](mbedgesplit.md)) |
| `mbaddnc` | Add a NetCDF variable to a mesh as a tag ([mbaddnc.md](mbaddnc.md)) |
| `mbaddchunk` | Add E3SM chunk or gsmap decompositions to a mesh as tags ([mbaddchunk.md](mbaddchunk.md)) |
| `mbvisumap` | Visualize the weights of a remap map file ([mbvisumap.md](mbvisumap.md)) |
| `h5mtoscrip` | Convert an h5m weights file to a SCRIP map file ([h5mtoscrip.md](h5mtoscrip.md)) |
| `mcnpmit` | Interpolate MCNP meshtal tallies onto points or the vertices of a mesh ([mcnpmit.md](mcnpmit.md)) |

## Adding a new tool

### Autotools

1. Add a call to the `MB_OPTIONAL_TOOL` macro in the main MOAB `configure.ac`, with three arguments:
   1. The name of the tool
   2. `[yes]` or `[no]` — whether the tool is built by default
   3. `[yes]` or `[no]` — whether it is built when tools are enabled as a group

   For example: `MB_OPTIONAL_TOOL([mbconvert], [yes], [yes])`. The macro adds `--enable-<name>` / `--disable-<name>` and defines the `ENABLE_<name>` conditional.
2. For a tool built from sources in `tools/` itself, add to `tools/Makefile.am`:
   ```make
   if ENABLE_<name>
     bin_PROGRAMS += <name>
     doc_DATA += docs/<name>.md
   endif

   <name>_SOURCES = <sources>
   ```
3. For a tool that lives in its own subdirectory, create a `Makefile.am` there (use `tools/mcnpmit/Makefile.am` as a model), add `tools/<dir>/Makefile` to the list passed to `AC_CONFIG_FILES` in `configure.ac`, and add the directory to `SUBDIRS` in `tools/Makefile.am` through a conditional variable:
   ```make
   if ENABLE_<name>
     <name>_DIR = <dir>
   else
     <name>_DIR =
   endif

   SUBDIRS = . ... $(<name>_DIR)
   ```

### CMake

In `tools/CMakeLists.txt`, declare the switch and add the target with the `add_moab_tool` macro:

```cmake
set( MOAB_BUILD_<TOOL> TRUE CACHE INTERNAL "Build the <tool> tool?" )

if ( MOAB_BUILD_<TOOL> )
  add_moab_tool( <tool> <source>.cpp MOAB_HAVE_<TOOL> )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/<tool>.md)
endif()
```

Tools that need optional dependencies should be guarded with the corresponding `MOAB_HAVE_*` variables.
