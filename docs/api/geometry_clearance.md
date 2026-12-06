# `geometry_clearance`

**Exact minimum clearance between two selectors** · access `read`: reads the project or the results

Evaluates the geometry at Tier::Complex and computes exact minimum Euclidean distance, clearance status (`Flush`, `NearGap`, `Intersecting`, `Disjoint`), and closest world-space witness points `[x, y, z]` between `sel_a` and `sel_b` without meshing.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `sel_a` | text | yes |  | first selector (region, boundary, feature, or selector expression such as "sharp(30)") |
| `sel_b` | text | yes |  | second selector (region, boundary, feature, or selector expression) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"geometry_clearance","args":{"sel_a":"<sel_a>","sel_b":"<sel_b>"}}
```
