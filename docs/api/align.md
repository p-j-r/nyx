# `align`

**Align a feature's bounding box to another feature** · access `edit`: changes the project

Evaluates the 2D/3D bounding boxes of `target` and `to`, computes a translation aligning `target`'s `min`/`center`/`max` coordinate(s) to `to`'s along selected `axes` (`"x"`, `"y"`, `"z"`, `["x", "y"]`, etc.) plus optional `offset`, and appends a parametric `Op::Transform` (`TStep::Translate`) feature.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `axes` | text or list of text | no |  | axis or axes to align (`"x"`, `"y"`, `"z"`, `["x", "y"]`, etc.; default all active axes) |
| `mode` | text or object | no |  | bounding-box anchor (`"min"`, `"center"` default, `"max"`, or `{ target, to }`) |
| `name` | text | no |  | optional name for the created Transform feature; default `transform1`, `transform2`, ... |
| `offset` | number or text or list of number or text | no |  | optional offset in metres added along the aligned axes (scalar applied per selected axis, or [dx, dz] / [dx, dy, dz] vector, default 0.0) |
| `target` | text or integer | yes |  | feature name or id to move |
| `to` | text or integer | yes |  | reference feature name or id to align to |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"align","args":{"target":"<target>","to":"<to>"}}
```
