# `add_lattice`

**Add a 2D or 3D photonic-crystal lattice** · access `edit`: changes the project

Expands into `Circle`/`Rect` (2D) or `Cylinder`/`Box` (3D when `height` is given) primitives and an optional `Union` feature without adding new `geom::Op` variants. Supports `hexagonal`, `square`, and `rectangular` grids with optional `omit` defects and per-site `shift` offsets.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `height` | number | no |  | 3D projects: extrusion height along +z in metres |
| `kind` | text: `hexagonal`, `square`, `rectangular` | no |  | lattice type, default "hexagonal" |
| `name` | text | no |  | base feature name (and union name when union is true), default "lattice" |
| `nx` | integer | yes |  | number of sites along the first lattice vector (>= 1) |
| `ny` | integer | yes |  | number of sites along the second lattice vector (>= 1) |
| `omit` | list of list of 2 (integer) | no |  | optional [i, j] integer lattice indices to omit (e.g. L3 or W1 defects) |
| `origin` | list of 2 (number) | no |  | origin [x0, y0] (3D) or [x0, z0] (2D) in metres, default [0, 0] |
| `pitch` | number | no |  | lattice constant a in metres (required for square/hexagonal; optional default for rectangular) |
| `pitch_x` | number | no |  | x lattice constant in metres for rectangular lattices |
| `pitch_y` | number | no |  | y (3D) or z (2D) lattice constant in metres for rectangular lattices |
| `radius` | number | no |  | radius in metres when shape is "circle" |
| `shape` | text: `circle`, `rect` | no |  | site geometry: "circle" (default) or "rect" |
| `shift` | list of object | no |  | optional per-site positional offsets { ij: [i, j], dx, dy } in metres |
| `shift[].dx` | number | no |  |  |
| `shift[].dy` | number | no |  |  |
| `shift[].ij` | list of 2 (integer) | yes |  |  |
| `size` | list of 2 (number) | no |  | extent [wx, wy_or_wz] in metres when shape is "rect" |
| `union` | true or false | no |  | combine generated sites into one Union feature named `name`, default true |
| `z0` | number | no |  | 3D projects: base z elevation in metres, default 0 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_lattice","args":{"nx":0,"ny":0}}
```
