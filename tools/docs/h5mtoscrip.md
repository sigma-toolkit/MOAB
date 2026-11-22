# h5mtoscrip {#tools_h5mtoscrip}

Convert a remap-weights file in MOAB's h5m format, as written by `mbtempest` (or by iMOAB, with its weights written to an h5m file), into a NetCDF map file in SCRIP format, the format used by E3SM and read by tools such as [`mbcmpmaps`](compareMaps.md).

## Build requirements

Requires **TempestRemap** and **NetCDF**. In CMake it is built together with `mbtempest`.

## Synopsis

```
h5mtoscrip -w <weights.h5m> -s <map.nc> [-c] [-m] [-d <dim>]
```

Both `-w` and `-s` are required; otherwise the help text is printed and the exit status is 1.

## Options

| Flag | Default | Description |
|---|---|---|
| `-w`, `--weights <file>` | — | Input h5m file with the remap weights. |
| `-s`, `--scrip <file>` | — | Output SCRIP map file (NetCDF, 64-bit offset); an existing file is replaced. |
| `-c`, `--coords` | off | Also write the centre and vertex coordinates in latitude/longitude format. |
| `-m`, `--mesh` | off | Documented as "only convert the mesh and exclude the remap weight details"; currently accepted but without effect. |
| `-d`, `--dim <n>` | 2 | Accepted but currently unused. |

## What it does

1. Loads the h5m file and finds the source and target mesh sets (from the `MATERIAL_SET` and `SMAT_DATA` metadata).
2. Reads the source and target global ids and areas and the sparse matrix rows, columns and values stored as tags (`SMAT_ROWS`, `SMAT_COLS`, `SMAT_VALS`).
3. Writes the dimensions and the SCRIP variables (`row`, `col`, `S`, areas, fractions and, with `-c`, the coordinates) to the NetCDF file.
4. If a file `<weights_basename>.meta` exists next to the input, its entries are copied as global attributes of the output, together with a `Command` attribute that records the conversion.

## Example

```bash
h5mtoscrip -w map_atm_to_ocn.h5m -s map_atm_to_ocn.nc --coords
```
