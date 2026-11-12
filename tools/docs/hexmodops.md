# hexmodops {#tools_hexmodops}

Build sample meshes that illustrate the local hex modification operations developed by Tautges. Useful for studying the operations themselves and for generating test inputs.

## Synopsis

```
hexmodops [-g | -h5m | -vtk] {-ap | -foc | -fs | -cp | -tcp | -thp}...
```

Without arguments the tool prints its usage and exits with code 1.

## Output format

| Flag | Description |
|---|---|
| `-h5m` | Write MOAB `.h5m` files *(default)*. |
| `-g` | Write Exodus `.g` files. |
| `-vtk` | Write VTK `.vtk` files. |

Only one format is used: if several are given, the last one wins.

## Operation selectors

Each selector writes one file, named after the operation, in the current directory. Several selectors can be given in one run; the mesh is not cleared between them, so each later file also contains the meshes of the earlier operations.

| Flag | Operation | Output file |
|---|---|---|
| `-ap`  | Atomic pillow | `atomic_pillow.<ext>` |
| `-foc` | Face open-collapse | `face_open_collapse.<ext>` |
| `-fs`  | Face shrink | `face_shrink.<ext>` |
| `-cp`  | Chord push | `chord_push.<ext>` |
| `-tcp` | Triple chord-push | `triple_chord_push.<ext>` |
| `-thp` | Triple hex-push | `triple_hex_push.<ext>` |

`-foc` and `-thp` are not implemented: the file is still written, but the tool exits with code 1. Unrecognized arguments are ignored, and a run without a selector writes nothing.

## Example

```bash
hexmodops -ap        # atomic-pillow sample → atomic_pillow.h5m
hexmodops -vtk -tcp  # triple chord-push sample → triple_chord_push.vtk
```
