# `place_on`

**Place a feature onto a reference feature's face** · access `edit`: changes the project

Evaluates the 2D/3D bounding boxes of `target` and `on`, computes a translation placing `target` flush onto `on`'s `face` (`"zmax"` default in 3D/2D) with optional `clearance` gap and tangential `align` (`"center"` default, `"min"`, `"max"`, or `"none"`), and appends a parametric `Op::Transform` (`TStep::Translate`) feature.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `align` | text or list of text or object | no |  | tangential alignment along transverse axes (`"center"` default, `"min"`, `"max"`, or `"none"`; or per-axis list/map) |
| `clearance` | number or text | no |  | optional gap distance normal to `face` in metres (or parameter expression, default 0.0) |
| `face` | text: `xmin`, `xmax`, `ymin`, `ymax`, `zmin`, `zmax` | no |  | face of `on` (`"zmax"` default; in 2D `"zmin"`/`"zmax"` and `"ymin"`/`"ymax"` address the vertical x-z cross-section axis) |
| `name` | text | no |  | optional name for the created Transform feature; default `transform1`, `transform2`, ... |
| `on` | text or integer | yes |  | reference feature name or id whose face `target` sits on |
| `target` | text or integer | yes |  | feature name or id to move |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"place_on","args":{"on":"<on>","target":"<target>"}}
```
