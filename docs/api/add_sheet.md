# `add_sheet`

**Zero-thickness sheet or conformal slab** · access `edit`: changes the project

Embeds a 2D open/closed wire or profile at offset z in 2D (`dim = 2`, zero-thickness interior/boundary 1D sheet edges with `thickness = 0`, `etch_depth = 0`), or embeds a 2D profile/boolean at plane z in 3D (`dim = 3`) as a zero-thickness conductive sheet (`thickness = 0`) or a conformal finite-thickness conductor slab (`thickness > 0`) with optional substrate over-etch trench (`etch_depth > 0`). [build; dimensions [2, 3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `etch_depth` | number or text | no | `0.0` | 3D substrate over-etch trench depth below z in metres (0 for unetched interface). a number in metres (or the unit of the field) or an expression over the model parameters |
| `input` | text or integer | yes |  | the 2D profile, open polygon/polyline, or boolean feature. the name of an earlier feature (or its id) |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `thickness` | number or text | no | `0.0` | 3D conformal metal film thickness above z in metres (must be 0 in 2D or for zero-thickness sheets). a number in metres (or the unit of the field) or an expression over the model parameters |
| `z` | number or text | no | `0.0` | z coordinate of the 3D sheet plane, or 2D local z shift, in metres. a number in metres (or the unit of the field) or an expression over the model parameters |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_sheet","args":{"input":"<input>"}}
```
