# `export_gds`

**Export 2D layout or layer stack to binary GDSII** · access `expensive`: starts a mesh build or a solve, or writes files

Exports evaluated 2D regions or 3D `LayerStack` layers to binary GDSII (`.gds`). When solved 2D `topology_density` cell fields are available (for `physics` or the active physics), extracts closed iso-contour `BOUNDARY` polygons at `threshold` (default 0.5) on `(topology_layer, topology_datatype)` (default `[100, 0]`). Returns `{ path, bytes, dbu_m, cells, polygons, topology_contours }`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `dbu_m` | number | no |  | GDSII database unit in metres, default 1e-9 |
| `lib_name` | text | no |  | top GDSII library and structure name, default "NYX" |
| `path` | text | yes |  | output file path (.gds) |
| `physics` | text | no |  | solved 2D physics code used to extract "topology_density" iso-contours (optional) |
| `threshold` | number | no |  | iso-contour threshold for topology_density, default 0.5 |
| `topology_datatype` | integer | no |  | GDSII datatype for extracted topology contours, default 0 |
| `topology_layer` | integer | no |  | GDSII layer number for extracted topology contours, default 100 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"export_gds","args":{"path":"<path>"}}
```
