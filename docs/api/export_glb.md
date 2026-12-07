# `export_glb`

**Export 3D model or mesh surface to binary glTF 2.0** · access `expensive`: starts a mesh build or a solve, or writes files

Exports evaluated 3D/2D geometry (`source: "geometry"`, default) or mixed mesh boundary surfaces (`source: "mesh"`, filtering `Void` regions) transformed from Nyx Z-up metres to glTF Y-up binary `.glb` with per-region PBR materials and named nodes. Returns `{ path, bytes, nodes, meshes, triangles }`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `path` | text | yes |  | output file path (.glb) |
| `physics` | text | no |  | physics code used when source = "mesh" (optional) |
| `source` | text: `geometry`, `mesh` | no |  | surface source ('geometry' or 'mesh'), default "geometry" |
| `z_scale` | number | no |  | positive vertical z exaggeration around z_mid, default 1.0 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"export_glb","args":{"path":"<path>"}}
```
