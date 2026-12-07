# `add_shell`

**3D Shell** · access `edit`: changes the project

Hollows a convex/analytic 3D solid inward to uniform wall `thickness`, optionally leaving selected planar faces open. [build; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `open_faces` | text or null | no | `null` | optional selector of planar faces to open (omit or null for closed hollow shell). optional selector text, e.g. `extreme(+z)` |
| `target` | text or integer | yes |  | the convex/analytic 3D solid feature to hollow. the name of an earlier feature (or its id) |
| `thickness` | number or text | yes |  | inward wall thickness [m] (> 0). a number in metres (or the unit of the field) or an expression over the model parameters |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_shell","args":{"target":"<target>","thickness":0.0}}
```
