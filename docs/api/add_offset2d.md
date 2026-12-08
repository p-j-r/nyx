# `add_offset2d`

**2D offset** · access `edit`: changes the project

Exact 2D offset of a closed 2D profile by signed `delta` (`> 0` outward, `< 0` inward) with `join` style and self-intersection trimming. [build; dimensions [2]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `delta` | number or text | yes |  | signed offset distance in metres (> 0 outward, < 0 inward). a number in metres (or the unit of the field) or an expression over the model parameters |
| `join` | text: `Miter`, `Round`, `Bevel`, `miter`, `round`, `bevel` | no | `Round` | corner join style: `Miter`, `Round` (default), or `Bevel` |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `target` | text or integer | yes |  | the 2D closed profile feature. the name of an earlier feature (or its id) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_offset2d","args":{"delta":0.0,"target":"<target>"}}
```
