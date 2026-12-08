# `import_plc`

**Import 3D CAD surface mesh** · access `edit`: changes the project

Reads a binary/ASCII .stl, .msh v4.1, or .obj closed surface mesh in a 3D project, applies mandatory coordinate scaling (`unit_scale`) and optional `up_axis` normalization to Nyx Z-up metres, welds vertices scale-invariantly, verifies watertightness and consistent outward normals, segments STL surfaces by `crease_angle_deg`, stores the content-addressed asset in `project.plc_assets`, and adds an `ImportPlc` feature (plus optional `Overlay` region). Returns `{ feature, id, asset_hash, region, bbox, verts, tris, faces, creases, corners }`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `crease_angle_deg` | number | no |  | dihedral angle threshold in degrees (0..180) for STL face segmentation and crease extraction, default 30 |
| `name` | text | no |  | optional feature identifier for the added ImportPlc feature |
| `path` | text | yes |  | file path to the .stl, .msh (v4.1 binary/ASCII), or .obj surface mesh |
| `region` | text | no |  | optional region name to add to the project's Overlay feature (creating one if absent) |
| `relative_weld_tol` | number | no |  | scale-relative vertex welding tolerance as a fraction of bounding-box diagonal when weld_tol is omitted, default 1e-7 |
| `unit_scale` | number | yes |  | mandatory uniform coordinate scale factor converting input CAD units to SI metres (> 0, e.g. 0.001 for mm or 1.0 for m) |
| `up_axis` | text: `Z`, `Y`, `X` | no | `Z` | input coordinate up-axis rotated deterministically into Nyx Z-up right-handed metres |
| `weld_tol` | number | no |  | optional explicit vertex welding tolerance in metres (omit for automatic scale-relative welding at relative_weld_tol * bbox_diag) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"import_plc","args":{"path":"<path>","unit_scale":0.0}}
```
