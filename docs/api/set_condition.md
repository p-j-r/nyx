# `set_condition`

**Add or update a boundary or domain condition** · access `edit`: changes the project

Updates an existing condition (by `index`, or matching `kind` and `on`) or appends a new one when no matching condition exists.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `index` | integer | no |  | optional 0-based condition index to replace directly |
| `kind` | text | yes |  | condition kind (see describe_physics) |
| `on` | text | yes |  | selector, boundary or region |
| `params` | object | no |  | condition parameters |
| `physics` | text: `dfs`, `ems`, `sms` | yes |  | the three-letter code of the physics |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"set_condition","args":{"kind":"<kind>","on":"<on>","physics":"dfs"}}
```
