# `add_cpw`

**Add a 2D CPW cross-section** · access `edit`: changes the project

Builds a 2D coplanar waveguide (CPW) cross-section (`dim: 2`) with a layered substrate stack (`layers`), finite- or zero-thickness center and ground conductors (`t >= 0`), a local `Size { box }` mesh refinement box covering both gaps (`O2-1`), and optional `dfs` electrostatic terminal/ground setup (`setup_dfs: true`, `order: 2`) ready for `analyse("transmission_line", ...)`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `air_height` | number | no |  | vacuum/air height above z = 0 in metres (> t), default max(10*(w+2*s), total_sub_thickness) |
| `air_material` | any | no |  | material assignment for the air region (name or property map), default { "eps_r": 1.0 } |
| `gap_mesh_size` | number | no |  | local mesh element size h in the gap refinement box in metres (> 0) |
| `ground` | text: `outer`, `planes` | no |  | ground boundary extent: "outer" (ground planes + outer box walls, default) or "planes" (coplanar ground planes only) |
| `half_width` | number | no |  | lateral half-width in metres (> w/2 + s), default max(10*(w+2*s), 5*w+10*s) |
| `layers` | list of object | no |  | substrate layers stacked top-to-bottom below z = 0, each { name, thickness, material? } |
| `layers[].material` | any | no |  |  |
| `layers[].name` | text | yes |  |  |
| `layers[].thickness` | number | yes |  |  |
| `order` | integer: `1`, `2` | no |  | element order for auto-configured `dfs` study, default 2 |
| `overlay` | true or false | no |  | create or update the project's Overlay feature with the CPW regions, default true |
| `s` | number | yes |  | coplanar gap width in metres (> 0) |
| `setup_dfs` | true or false | no |  | configure `dfs` electrostatic study, layer materials, terminal, and ground BCs automatically, default true |
| `t` | number | no |  | metal conductor thickness in metres (>= 0; 0 creates zero-thickness 2D Sheet edges, > 0 carves conductor pockets out of air), default 0 |
| `w` | number | yes |  | center conductor width in metres (> 0) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_cpw","args":{"s":0.0,"w":0.0}}
```
