# Bounds-preserving limiters for remapped fields {#tools_remap_limiters}

A high-order conservative map overshoots near sharp features: a tracer between 0 and 1 can come out
at 1.05. A limiter moves the projected field back inside bounds taken from the source field and keeps
the global mass. It is applied to the field after the projection. The weights of the map never change.

All limiters are off by default.

## The types

One number means the same limiter in `mbtempest --limiter`, in the filter type of iMOAB and in
`TempestOnlineMap::CAASType`. The prefix of the name is the method.

| Number | Name | Method | Bounds with one map | Same bits on any rank count, one map |
|---|---|---|---|---|
| 0 | `CAAS_NONE` | no limiter | | yes |
| 1 | `CAAS_GLOBAL` | clip and assured sum (CAAS) | one pair for the whole field | no, last bits differ |
| 2 | `CAAS_LOCAL` | CAAS | source cells under the target cell | no, last bits differ |
| 3 | `CAAS_LOCAL_ADJACENT` | CAAS | those and the cells around them, one more ring per iteration | no, last bits differ |
| 4 | `SPREAD_RANK_LOCAL` | spreads each defect over neighbours on the same rank | as 3 | **no, values differ** |
| 5 | `QLT_TREE` | quasi-local tree-based limiter (QLT) | as 2 and, above order 1, one ring of cells around them | **yes** |
| 6 | `ROW_PROJECTION` | row projection | as 5 | **yes** |
| 7 | `CAAS_REPRODUCIBLE` | CAAS with integer sums | as 5 | **yes** |

Any other number is an error.

**With two maps** (iMOAB, a high-order map with a low-order companion) the pair of maps sets the bounds,
and the CAAS there has always used integer sums. So 1, 2, 3 and 7 are one and the same method, in every
bit, and their result does not depend on the rank count. This is the CAAS of the E3SM coupler, which
passes 2.

**2 and 7 are not merged for one map.** 7 is what 2 would be with reproducible sums, but moving 2 to it
would change the last bits of existing results.

**Type 4 is kept for old scripts only.** It used to be called `CAAS_QLT`, and that name still compiles, but
it is not the tree algorithm of the QLT paper. Its result changes with the partition by up to 4e-2 in
relative terms in the study below, and it gave NaN for fields with flat regions. Use 5 instead.
`mbtempest` runs it with a warning. iMOAB never ran it and now says so with an error. It is also refused
with two maps.

## Which one to use

- **Smooth fields:** CAAS (7) has the lowest error or close to it.
- **Fields with fronts, maps read from files:** the tree (5). It costs about the same as CAAS and
  changes far fewer cells.
- **Fields with fronts, maps computed online by MOAB:** row projection (6). It has the lowest error
  on sharp fields and keeps the mass of every source cell where it was. It needs the overlap mesh and
  the reconstruction behind the map, so it is refused for maps read from files.

What each path supports:

| | One map computed online (FV to FV) | Two maps, computed or read from files |
|---|---|---|
| Tree (5) | yes | yes |
| Rows (6) | yes | refused |
| CAAS (7) | yes | yes, the same as 1, 2 and 3 |

Other discretizations, point clouds and transposed maps are refused with an error before any field is
changed. Order above 1 needs ghost layers, which `mbtempest` adds by itself.

## Using them

```bash
# limit the --verify field with the tree
mbtempest --type 5 --load source.h5m --load target.h5m --method fv --order 3 \
          --method fv --order 1 --weights --file map.nc --verify --limiter 5
```

```cpp
// iMOAB: filter type 5 on a map stored as "scalar", or on the pair "ho_scalar" / "scalar"
int filter = 5;
iMOAB_ApplyScalarProjectionWeights( pid, &filter, "ho_scalar", "src_field", "tgt_field" );

// C++
map.ApplyWeights( srcTag, tgtTag, false, moab::TempestOnlineMap::QLT_TREE );
```

`moab::ReproLimiter` (`src/moab/Remapping/ReproLimiter.hpp`) is the class underneath. It takes plain
arrays and can be used without a map.

## The methods

Notation: target cell *i* has area *a*, projected value *y*, bounds *lo* and *hi*, and room *a (hi - y)*
upwards and *a (y - lo)* downwards.

**Bounds.** With one map: the smallest and largest source value among the source cells that *i*
overlaps and, for order above 1, the cells that share a vertex with those. With two maps: the source
values in the whole row of the high-order map, for the tree as for CAAS. Results on the two paths are
therefore not comparable with each other. In the study, the choice of bounds changed the error more
than the choice of method.

**Required mass.** With one map: the source mass over the overlap. With two maps: the mass of the
low-order projection.

### CAAS (7)

Clip every cell to its bounds. Sum the mass that is now missing and the room that is left over all
cells. Give each cell a share in proportion to its room. Every cell with room changes, however far it
is from a violation. Two global reductions through `IntegerReprosum`.

### Tree (5)

After Bradley, Bosler, Guba, Taylor and Barnett, *Communication-efficient property preservation in
tracer transport*, SIAM J. Sci. Comput. 41 (2019), [doi:10.1137/18M1165414](https://doi.org/10.1137/18M1165414).

1. Order the target cells along a Hilbert curve on the cube, with ties broken by global id. Node *k* of
   level *l* covers positions *k* 4^*l* to (*k* + 1) 4^*l* - 1.
2. Going up, every node sums the mass, the mass at the bounds and the required mass of its children.
3. Going down, every node splits the mass it was assigned among its children by the small problem

   minimize sum (x_k - m_k)^2 / a_k, subject to sum x_k = M and lo_k <= x_k <= hi_k.

A violation is repaired among four siblings if they have room, among sixteen cells if not, and so on.

### Row projection (6)

The projected value of a target cell is a sum over overlap pieces, and each piece belongs to one source
cell. The pieces of one source cell are its row. For every row that feeds a cell out of bounds, solve
the same small problem over the pieces of that row. Mass moves only between targets that overlap the
same source cell. Repeat for cells that this pushed out of bounds, never projecting a row twice. One to
three passes were needed in the study.

## Why the bits do not depend on the partition

- **Tree.** The tree is a function of the mesh alone. One rank sums each node, over its children in
  child order, whichever ranks those come from. There is no global floating point sum.
- **Rows.** Every rank that holds a piece of a source cell receives the whole row, sorted by target
  global id, and solves the same problem on the same numbers.
- **CAAS.** The global sums add integers.

This needs inputs that are identical themselves, which MOAB's maps and areas are, and one binary for
all ranks. Another compiler, other floating point flags or a GPU build can give other bits.

## Bounds that cannot hold the mass

Mass wins. The lowest upper bounds rise first, or the highest lower bounds fall first, until the mass
fits. A warning is printed, at most ten times per map. This cannot happen on the one-map path with
source values as bounds, apart from roundoff.

## Fill values and NaN

- **Mask fill values before limiting.** One unmasked source cell at 1e30 leaves no digits for the rest
  of the field in a global sum. CAAS, with one map or two, and the tree then return wrong values
  for most of the field. These are still inside their bounds and **no message is printed**. Row
  projection confines the damage to cells near the bad one.
- **NaN.** With 5, 6 and 7 the cells that a NaN reaches stay NaN, the others are limited as usual, and
  the mass of the NaN cells is left out. CAAS with two maps (1, 2, 3 and 7) puts the NaN into its sums. Its
  other cells can then change with the partition.

## Accuracy, locality and cost

L2 error relative to CAAS (7), geometric mean over 16 maps: cubed sphere to hexagons and back, orders 2
to 4, up to 23,042 target cells, exact cell means as source, the same bounds for all three.

| | CAAS (7) | Tree (5) | Rows (6) |
|---|---|---|---|
| Y22 | 1 | 1.06 | 1.07 |
| Y32,16 | 1 | 1.04 | 1.11 |
| Cosine bells | 1 | 0.96 | 0.82 |
| Slotted cylinders | 1 | 0.93 | 0.79 |
| Y22 + cylinders | 1 | 1.00 | 0.98 |
| Target cells changed, Y32,16, mean | 8027 | 1142 | 1267 |
| Share of the correction away from any violation, bells | 41% | 6% | 0.1% |
| Largest relative mass error | 6e-16 | 1.4e-15 | 1.3e-15 |
| Messages sent per rank on 32 ranks | none | about 27 | 12 to 23 |
| Global reductions | 2 | 0 | 2 to 4 |

On smooth fields every limiter costs accuracy. Without one the Y22 error is about four times smaller.

Time to apply a map of 86,400 to 92,162 cells at order 3, limiter included, on one shared 4 core
machine: CAAS 25 to 34 ms, tree 24 to 28 ms and rows 35 to 56 ms on one rank, and 5 to 11, 6 to 7 and 9
to 14 ms on four. The map alone takes 3 ms and 1.2 ms. The tree needs two message rounds per level, 18
for 92,162 cells. How that compares with two reductions on thousands of ranks has not been measured.

## Tests

| Test | What it covers |
|---|---|
| `repro_limiter_test` | `ReproLimiter` on synthetic data: bits, mass, bounds, infeasible bounds, NaN, 1e30, cells owned twice |
| `limiter_remap_test` | whole remaps on meshes built in memory. Prints the table above for two small maps and checks bits, bounds, mass, accuracy order and locality |
| `imoab_dualmap_caas_bfb.sh` | maps read from files, CAAS and tree, through iMOAB |

The first two run on 1, 2, 4 and 5 ranks with `ctest -R "repro_limiter|limiter_remap"`. Each compares
even, very uneven and scattered partitions, and partitions with empty ranks, with the one-rank result.

## See also

- [`mbtempest`](mbtempest.md)
- [mbtempest versus TempestRemap maps](mbtempest_vs_tempestremap.md)
