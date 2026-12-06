# `geometry_probe`

**Probe regions and SDF bounds at sample points** · access `read`: reads the project or the results

Evaluates points `[x, z]` (2D, mapped to `[x, 0, z]`) or `[x, y, z]` at `Tier::Classify` without building the boundary complex or mesh, returning per-point `{ point, region, region_id, sdf_bound }`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `points` | list of list of number | yes |  | array of [x, z] (2D) or [x, y, z] (3D) points in metres |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"geometry_probe","args":{"points":[[0.0,0.0]]}}
```
