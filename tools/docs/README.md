# MOAB Tools {#tools_index}

Command-line and library tools built on the MOAB library. Some are general-purpose mesh utilities (conversion, partitioning, inspection); others target specific application domains like climate remapping or hex meshing.

## Tool index

Each row links to the tool's dedicated page. In the Doxygen-rendered output these appear as related pages with stable anchors (`tools_<name>`); cross-references from elsewhere in MOAB can use `@ref tools_<name>`.

| Tool | Purpose | Reference |
|---|---|---|
| [mbconvert](mbconvert.md)         | Convert meshes between formats; extract subsets | full options & examples |
| [mbtempest](mbtempest.md)         | Generate climate meshes (CS/RLL/ICO) and compute conservative remap weights | full options & examples |
| [mbIntxCheck](mbIntxCheck.md)     | `mbintxchk`: verify a precomputed mesh intersection against its source/target | full options |
| [compareMaps](compareMaps.md)     | `mbcmpmaps`: diff two sparse remap-weight `.nc` map files | full options |
| [compareFiles](compareFiles.md)   | `mbcmpfiles`: diff per-tag values between two `.h5m` files of the same mesh | full options |
| [measure](measure.md)             | Source module used by `mbsize`: length/area/volume of MOAB entities | API reference |
| [mbsize](mbsize.md)               | List entity counts and per-set size statistics | full options |
| [mbpart](mbpart.md)               | Partition a mesh with Zoltan or Metis for parallel runs | full options & examples |
| [mbskin](mbskin.md)               | Compute the skin of a mesh; optionally tag the skin vertices | full options |
| [mbsurfplot](mbsurfplot.md)       | Plot a single geometric surface to GNUPlot / EPS / SVG | usage |
| [mbtagprop](mbtagprop.md)         | Propagate tags from sets to their contained entities | full options |
| [hexmodops](hexmodops.md)         | Build sample meshes for local hex modification operations | usage |
| [spheredecomp](spheredecomp.md)   | All-hex mesh around vertex-located spheres in a substrate | overview |
| [tools (overview)](tools.md)      | How tools are registered with the MOAB build system | build integration |

## Conventions across tools

- **Format detection**: readers and writers are chosen from the file extension; if no reader for that extension accepts the file, MOAB tries the remaining readers. `mbconvert -f <format>` overrides the output format.
- **Option pass-through**: `mbconvert` accepts `-o <opt>` (writer options), and `mbconvert` and `mbsize` accept `-O <opt>` (reader options); these flow through to MOAB's I/O layer.
- **Parallel execution**: start MPI-enabled tools with your MPI launcher (`mpiexec -n <N> ...`). `mbconvert -M[0|1|2]` and `mbsize -p[0|1|2]` select parallel read / shared-entity resolution / ghost exchange.
- **Native format**: MOAB's native binary format is HDF5-based `.h5m`. Lossless round-tripping is only guaranteed through `.h5m`; other formats may not capture all of MOAB's data model.

## Build system integration

See [tools.md](tools.md) for how to add a new tool to MOAB's autotools / CMake build under `tools/`.
