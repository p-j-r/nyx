# `add_size`

**Mesh size** · access `edit`: changes the project

Sets the element size or 3D boundary-layer prism stack near the selected boundaries or regions. [naming; dimensions [2, 3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `boundary_layers` | number or text | no | `null` | number of 3D boundary-layer prism layers (>= 1). a number in metres (or the unit of the field) or an expression over the model parameters |
| `box` | list of 2 (list of number or text) | no | `null` | optional axis-aligned box `[min, max]` scoping this size rule spatially (with graded transition outside). two corners [min, max] in metres: [x, z] (2D) or [x, y, z] (3D) |
| `first_layer` | number or text | no | `null` | first 3D boundary-layer thickness in metres (> 0). a number in metres (or the unit of the field) or an expression over the model parameters |
| `growth_ratio` | number or text | no | `null` | 3D boundary-layer thickness growth ratio (>= 1.0). a number in metres (or the unit of the field) or an expression over the model parameters |
| `h` | number or text | no | `null` | element size. a number in metres (or the unit of the field) or an expression over the model parameters |
| `max_deviation` | number or text | no | `null` | largest distance of a chord from its curve. a number in metres (or the unit of the field) or an expression over the model parameters |
| `min_layers` | number or text | no | `null` | fewest element layers across a thin region. a dimensionless layer count (>= 1) or an expression over the model parameters |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `sel` | text | yes |  | where the size applies (selector grammar: `outer`, `name(...)`, `region(...)`, `boundary(...)`, `interface(a, b)`, `plane(axis = v)`, `in_box(min, max)` (also volumetric refinement via `touching(...)` or `in_box`), combined with `\|` union, `&` intersect, `-` diff, `!` not; in 2D use (x, z) coordinates and 3-component `in_box` vectors; see docs/ux/selectors.md). selector text, e.g. `outer & plane(x = 0)` |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_size","args":{"sel":"<sel>"}}
```
