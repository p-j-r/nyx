# `add_loft`

**Loft** · access `edit`: changes the project

Lofts ordered 2D cross-section stations into a smooth 3D solid. [build; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `axis` | text: `X`, `Y`, `Z` | no | `null` | optional axis when sections are ordered along a coordinate axis |
| `interp` | text: `Linear`, `CatmullRom`, `CubicSplineC2`, `SmoothStepC2` | no | `CatmullRom` | axial interpolation law (`Linear`, `CatmullRom`, `CubicSplineC2`, `SmoothStepC2`) |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `sections` | list of object | yes |  | ordered cross-section stations `{ profile, origin, normal?, up? }` |
| `sections[].normal` | null or list of 3 (number or text) | no |  |  |
| `sections[].origin` | list of 3 (number or text) | yes |  | each item: a number in metres (or the unit of the field) or an expression over the model parameters |
| `sections[].profile` | text or integer | yes |  |  |
| `sections[].up` | null or list of 3 (number or text) | no |  |  |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_loft","args":{"sections":[]}}
```
