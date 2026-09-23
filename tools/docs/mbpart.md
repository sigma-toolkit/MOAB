# mbpart {#tools_mbpart}

Partition a MOAB-readable mesh into a given number of parts with Zoltan or Metis, and write it with the partition recorded, so that a parallel run can read it with `PARALLEL=READ_PART`. Built when MOAB is configured with Zoltan and/or Metis. It is a serial tool: it runs on one process even in an MPI build.

## Synopsis

```
mbpart [options] <#parts> <input_file> <output_file>
```

Without a method option the default is Zoltan `RCB` (or Metis `ML_KWAY` in a Metis-only build).

## Methods

| Flag | Method |
|---|---|
| `-z, --zoltan <m>` | Zoltan: `RR`, `RCB`, `RIB`, `HFSC`, `PHG` or `Hypergraph` (synonyms) |
| `-p, --parmetis <m>` | ParMETIS through Zoltan (only when MOAB is built with ParMETIS) |
| `-o, --octpart <m>` | Zoltan OctPart |
| `-m, --metis <m>` | Metis: `ML_RB` or `ML_KWAY` |

## Geometry of the cuts (Zoltan)

| Flag | Effect |
|---|---|
| `--project_on_sphere <n>` | For meshes on a sphere: cut in spherical coordinates (`1`) or in a gnomonic projection onto the cube faces (`2`) instead of in Cartesian space. Long form only. |
| `-b, --recompute_rcb_box` | Recompute the bounding box at every RCB cut |
| `-i, --imbalance <tol>` | Imbalance tolerance for PHG/Hypergraph (default 1.03) |
| `-v, --vertex_w <n>` / `-e, --edge_w <n>` | Number of weights per graph vertex / edge. **Currently accepted but ignored**: the values are never read, and Zoltan always receives 0 |

## Partitioning a second mesh the same way (Zoltan)

| Flag | Effect |
|---|---|
| `--inferred <file>` | Also partition this mesh, by applying the cuts computed for the input mesh |
| `--inferred_output <file>` | Write it here (default: its name with `_inferred` appended) |
| `--scale_sphere` | Rescale its radius to the input mesh's first, for meshes on spheres of different radii |

This is how the remapping workflow keeps a source and a target mesh aligned across ranks: the target is partitioned and the source partition is inferred from the same cuts, so each rank's source cells cover its target cells.

## What is written

| Flag | Effect |
|---|---|
| `-s, --sets` | Record the partition as `PARALLEL_PARTITION`-tagged sets (default) |
| `-t, --tags` | Record it by tagging the entities |
| `-c, --include_closure` | Put each element's lower-dimensional closure in its part set too |
| `-R, --reorder` | Reorder the mesh so each part's entities are contiguous |
| `-j, --globalIds` | Assign `GLOBAL_ID` to entities |
| `--dimension <d>` | Partition entities of this dimension (default: the highest in the file) |
| `-l, --set_l <ids>` | Load only the material sets with these ids (comma separated) |
| `-M, --power <k>` | Write partitions into 2, 4, ..., 2^k parts (k in 1..18), one file each, named `<output>_<n>.<ext>`; `<#parts>` must still be given but is ignored |
| `-T` | Print CPU time for each phase |

Metis-only options: `-x, --taggedsets`, `-y, --taggedents`, `-a, --aggregatingtag <tag>`, `-B, --aggregatingBCtag <tag>`, `-I, --aggregatingBCids <ids>` (group cells by tag or boundary id before partitioning).

## Examples

```bash
mbpart 16 mesh.h5m mesh_p16.h5m                        # Zoltan RCB, 16 parts
mbpart 16 -m ML_KWAY mesh.h5m mesh_p16.h5m             # Metis k-way
mbpart 2 -M 5 mesh.h5m mesh_p.h5m                      # mesh_p_2.h5m ... mesh_p_32.h5m

# remapping: partition the target, infer the source from the same cuts, both on the sphere
mbpart 8 -z RCB target.h5m target_p8.h5m \
       --inferred source.h5m --inferred_output source_p8.h5m \
       --project_on_sphere 2 --recompute_rcb_box
```

## Regression tests

`test/tool_regression` runs RCB partitions of a sphere and a hex mesh, and the inferred-partition workflow above, against gold digests (labels `tool_regression`, `mbpart`); each also checks that every element lands in exactly one non-empty part and that the mesh itself is unchanged.
