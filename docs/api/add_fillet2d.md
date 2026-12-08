# `add_fillet2d`

**2D fillet** · access `edit`: changes the project

Inserts circular tangent arc blends of `radius` at all (`corners` empty) or selected 0-based corners of a 2D closed profile. [build; dimensions [2]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `corners` | list of integer | no | `[]` | 0-based corner indices to fillet (empty: all corners) |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `radius` | number or text | yes |  | fillet arc radius in metres (> 0). a number in metres (or the unit of the field) or an expression over the model parameters |
| `target` | text or integer | yes |  | the 2D closed profile feature. the name of an earlier feature (or its id) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_fillet2d","args":{"radius":0.0,"target":"<target>"}}
```
