# `add_imprint`

**Imprint** · access `edit`: changes the project

Non-destructively imprints `tool` curves (2D) or faces/sheet/solid (3D) onto `target`, creating conformal boundary patches or internal baffles while preserving target volume/area. [build; dimensions [2, 3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `target` | text or integer | yes |  | the target feature to imprint onto. the name of an earlier feature (or its id) |
| `tool` | text or integer | yes |  | the tool curve, sheet, or solid feature. the name of an earlier feature (or its id) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_imprint","args":{"target":"<target>","tool":"<tool>"}}
```
