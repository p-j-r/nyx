# `add_fillet3d`

**3D Fillet** · access `edit`: changes the project

Applies constant-radius rolling-ball fillets along planar creases (`Cylinder3`), coaxial cylinder-plane rims (`Torus3`), and 3-edge convex corners (`Sphere3`). [build; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `edges` | text | yes |  | selector of creases to round (e.g. `creases(extreme(+z))`). selector text, e.g. `outer & plane(x = 0)` |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `radius` | number or text | yes |  | fillet radius [m] (> 0). a number in metres (or the unit of the field) or an expression over the model parameters |
| `target` | text or integer | yes |  | the 3D solid feature to fillet. the name of an earlier feature (or its id) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_fillet3d","args":{"edges":"<edges>","radius":0.0,"target":"<target>"}}
```
