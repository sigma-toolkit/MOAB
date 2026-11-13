# mbpart {#tools_mbpart}

Partition a MOAB-readable mesh into a given number of parts with Zoltan or Metis, and write it with the partition recorded, so that a parallel run can read it with `PARALLEL=READ_PART`. Built when MOAB is configured with Zoltan and/or Metis. It is a serial tool: it runs on one process even in an MPI build.

## Synopsis

```
mbpart [options] <#parts> <input_file> <output_file>
```

A method option (`-z` or `-m`) is required: without one the tool stops with "Specify either Zoltan or Metis partitioner type". `mbpart -h` prints the full option list. Partitions are unweighted: every element counts the same, and every adjacency is an unweighted graph edge.

## Methods

| Flag | Method |
|---|---|
| `-z, --zoltan <m>` | Zoltan: `RR`, `RCB`, `RIB`, `HSFC`, `PHG` or `Hypergraph` (synonyms) |
| `-p, --parmetis <m>` | ParMETIS method through Zoltan (only when MOAB is built with ParMETIS); give it together with `-z` |
| `-o, --octpart <m>` | Zoltan OctPart method; give it together with `-z` |
| `-m, --metis <m>` | Metis: `ML_RB` or `ML_KWAY` |

## Geometry of the cuts (Zoltan)

| Flag | Effect |
|---|---|
| `--project_on_sphere <n>` | For meshes on a sphere: cut in spherical coordinates (`1`) or in a gnomonic projection onto the cube faces (`2`) instead of in Cartesian space. Long form only. |
| `-b, --recompute_rcb_box` | Recompute the bounding box at every RCB cut |
| `-i, --imbalance <tol>` | Imbalance tolerance for PHG/Hypergraph (default 1.03) |

## Partitioning a second mesh the same way (Zoltan)

| Flag | Effect |
|---|---|
| `--inferred <file>` | Also partition this mesh, by applying the cuts computed for the input mesh |
| `--inferred_output <file>` | Write it here (default: its name with `_inferred` inserted before the extension) |
| `--scale_sphere` | Rescale its radius to the input mesh's first, for meshes on spheres of different radii |

This is how the remapping workflow keeps a source and a target mesh aligned across ranks: the target is partitioned and the source partition is inferred from the same cuts, so the source and target cells of a rank occupy the same region.

## What is written

| Flag | Effect |
|---|---|
| `-s, --sets` | Record the partition as `PARALLEL_PARTITION`-tagged sets. This is always done; the flag changes nothing |
| `-t, --tags` | Additionally record it by tagging the entities |
| `-c, --include_closure` | Put each element's lower-dimensional closure in its part set too (Zoltan only) |
| `-R, --reorder` | Reorder the mesh so each part's entities are contiguous |
| `-j, --globalIds` | Assign `GLOBAL_ID` to entities |
| `--dimension <d>` | Partition entities of this dimension (default: the highest in the file) |
| `-l, --set_l <ids>` | Load only the material sets with these ids (comma separated) |
| `-M, --power <k>` | Write partitions into 2, 4, ..., 2^k parts (k in 1..18), one file each, named `<output>_<n>.<ext>` (with `-M 1` the single file keeps the name `<output>`); `<#parts>` must still be given but is ignored |
| `-T` | Print CPU time for each phase |

Metis-only options: `-x, --taggedsets`, `-y, --taggedents`, `-a, --aggregatingtag <tag>`, `-B, --aggregatingBCtag <tag>`, `-I, --aggregatingBCids <ids>` (group cells by tag before partitioning; `-B` and `-I` are accepted but currently unused).

## Examples

```bash
mbpart 16 -z RCB mesh.h5m mesh_p16.h5m                 # Zoltan RCB, 16 parts
mbpart 16 -m ML_KWAY mesh.h5m mesh_p16.h5m             # Metis k-way
mbpart 2 -z RCB -M 5 mesh.h5m mesh_p.h5m               # mesh_p_2.h5m ... mesh_p_32.h5m

# remapping: partition the target, infer the source from the same cuts, both on the sphere
mbpart 8 -z RCB target.h5m target_p8.h5m \
       --inferred source.h5m --inferred_output source_p8.h5m \
       --project_on_sphere 2 --recompute_rcb_box
```

## Regression tests

`test/tool_regression` runs RCB partitions of a sphere and a hex mesh, and the inferred-partition workflow above, against gold digests (labels `tool_regression`, `mbpart`); each also checks that every element lands in exactly one non-empty part and that the mesh itself is unchanged.
