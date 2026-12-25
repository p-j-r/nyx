# `add_condition`

**Add a boundary or domain condition** · access `edit`: changes the project

`on` is a selector over the geometry (`outer & plane(x = 0)`), a boundary name or a region name. Note: `dim=2` models lie in the `(x, z)` cross-section plane (`x` lateral, `z` normal, `plane(x = ...)` / `plane(z = ...)`, `in_box([x0, 0, z0], [x1, 0, z1])`, and 3-component loads/displacements use `[x, y, z]`). Formula parameters use `where(cond, a, b)` (C-style ternary `a ? b : c` is not supported).

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `kind` | text | yes |  | condition kind (see describe_physics) |
| `on` | text | yes |  | selector, boundary or region |
| `params` | object | no |  | condition parameters |
| `physics` | text: `dfs`, `ems`, `sms` | yes |  | the three-letter code of the physics |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_condition","args":{"kind":"<kind>","on":"<on>","physics":"dfs"}}
```
