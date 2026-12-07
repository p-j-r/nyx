# `add_contour`

**Curved contour** · access `edit`: changes the project

A closed 2D profile built from connected line, circular-arc, elliptical-arc, and Bézier segments. [shape; dimensions [2]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `segs` | list of object | yes |  | ordered boundary segments (`Line`, `Arc`, `EllArc`, `QuadBezier`, `CubicBezier`) forming a closed loop. each item: {"Line": {p0, p1, role?}} \| {"Arc": {center, r, a0_deg, sweep_deg, role?}} \| {"EllArc": {center, radii, angle_deg?, a0_deg, sweep_deg, role?}} \| {"QuadBezier": {p0, p1, p2, role?}} \| {"CubicBezier": {p0, p1, p2, p3, role?}} |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_contour","args":{"segs":[{}]}}
```
