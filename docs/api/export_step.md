# `export_step`

**Export 3D CAD B-Rep geometry to STEP** · access `expensive`: starts a mesh build or a solve, or writes files

Evaluates the current 3D project geometry at Tier::Complex (including imported PLC assets) and writes an ISO 10303-21 ASCII STEP AP242 or AP214 file (`export_step`), with exact analytic surfaces (cylinders, planes, spheres, cones, tori) and watertight tessellated fallbacks. Returns `{ path, bytes, schema, solid_count, analytic_faces, faceted_faces, warnings, euler_chars }`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `path` | text | yes |  | output file path (.step or .stp) |
| `product_name` | text | no |  | STEP PRODUCT entity identifier, default project title or "nyx" |
| `schema` | text: `ap242`, `ap214` | no |  | STEP application protocol schema, default "ap242" |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"export_step","args":{"path":"<path>"}}
```
