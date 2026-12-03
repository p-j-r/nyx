# `add_sweep`

**Sweep** · access `edit`: changes the project

Sweeps a 2D profile feature along a parametric 3D spine using rotation-minimizing Bishop frames. [build; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `closed` | true or false | no | `false` | whether the spine forms a closed loop without end caps |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `profile` | text or integer | yes |  | the 2D profile feature. the name of an earlier feature (or its id) |
| `spine` | list of object | yes |  | ordered 3D spine segments (`Line`, `Arc`, `QuadBezier`, `CubicBezier`). each item: {"Line": {p0, p1}} \| {"Arc": {center, start, axis, angle_deg}} \| {"QuadBezier": {p0, p1, p2}} \| {"CubicBezier": {p0, p1, p2, p3}} |
| `up` | list of 3 (number or text) | no | `null` | optional initial cross-section up vector. each item: a number in metres (or the unit of the field) or an expression over the model parameters |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_sweep","args":{"profile":"<profile>","spine":[]}}
```
