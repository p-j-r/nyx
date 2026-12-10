# `add_taper`

**Add a smooth 3D waveguide taper** · access `edit`: changes the project

Expands into `n_sections` 2D rectangular `Rect` cross-section profiles and a single `Op::Loft { axis: "Y", interp }` feature along `+y` without adding new `geom::Op` variants (`scriptout` replays cleanly). Supports `"linear"`, `"parabolic"`, `"exponential"`, and `"cosine"` width profiles across `[y0, y0 + length]` centered laterally at `x0` and spanning `[z0, z0 + h]` vertically.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `exponent` | number | no |  | power-law exponent used when profile is "parabolic" (must be > 0, default 2.0) |
| `h` | number | yes |  | waveguide core height along z in metres (> 0) |
| `interp` | text: `Linear`, `CatmullRom`, `CubicSplineC2`, `SmoothStepC2` | no |  | Op::Loft axial interpolation law, default "SmoothStepC2" |
| `length` | number | yes |  | taper propagation length along +y in metres (> 0) |
| `n_sections` | integer | no |  | number of cross-section stations along y (>= 2), default 16 |
| `name` | text | no |  | Loft feature name, default "taper" |
| `profile` | text: `linear`, `parabolic`, `exponential`, `cosine` | no |  | width variation law w(t) over t in [0, 1], default "linear" |
| `w_end` | number | yes |  | ending waveguide width along x at y = y0 + length in metres (> 0) |
| `w_start` | number | yes |  | starting waveguide width along x at y = y0 in metres (> 0) |
| `x0` | number | no |  | waveguide lateral center x in metres, default 0.0 |
| `y0` | number | no |  | taper start coordinate along +y in metres, default 0.0 |
| `z0` | number | no |  | waveguide base z elevation in metres (spans [z0, z0 + h]), default 0.0 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_taper","args":{"h":0.0,"length":0.0,"w_end":0.0,"w_start":0.0}}
```
