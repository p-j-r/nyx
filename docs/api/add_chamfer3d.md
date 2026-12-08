# `add_chamfer3d`

**3D Chamfer** · access `edit`: changes the project

Applies symmetric equal-distance planar bevel chamfers along selected planar creases of a 3D solid. [build; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `dist` | number or text | yes |  | symmetric chamfer setback distance [m] (> 0). a number in metres (or the unit of the field) or an expression over the model parameters |
| `edges` | text | yes |  | selector of planar creases to chamfer (e.g. `creases(extreme(+z))`). selector text, e.g. `outer & plane(x = 0)` |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `target` | text or integer | yes |  | the 3D solid feature to chamfer. the name of an earlier feature (or its id) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_chamfer3d","args":{"dist":0.0,"edges":"<edges>","target":"<target>"}}
```
