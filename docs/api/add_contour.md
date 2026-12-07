# `add_contour`

**Contour** · access `edit`: changes the project

Closed parametric 2D contour in the x-z cross-section with `Line`, circular `Arc`, `QuadBezier`, and `CubicBezier` segments. [shape; dimensions [2]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `segs` | list of object | yes |  | ordered 2D contour segments (`Line`, `Arc`, `QuadBezier`, `CubicBezier`) forming a closed loop. each item: {"Line": {p0, p1, role?}} \| {"Arc": {p0, p1, center, ccw, role?}} \| {"QuadBezier": {p0, p1, p2, role?}} \| {"CubicBezier": {p0, p1, p2, p3, role?}} |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_contour","args":{"segs":[{}]}}
```
