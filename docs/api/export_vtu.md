# `export_vtu`

**Export mesh and solved fields to ParaView VTU** · access `expensive`: starts a mesh build or a solve, or writes files

Exports the native mixed P1 or P2 mesh (`Tri`, `Quad`, `Tet`, `Prism`, `Hex` and quadratic VTK types 22/23/28/24/26/25) to VTK XML UnstructuredGrid (`.vtu`) with `<CellData>` `domain` and `quality`, plus mapped scalar/vector `<PointData>` and `<CellData>` fields (splitting complex phasors into `_re`, `_im`, `_mag`) when `physics` is solved. Returns `{ path, bytes, points, cells, p2, compressed, fields }`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `compressed` | true or false | no |  | compress data arrays with vtkZLibDataCompressor, default true |
| `include_quality` | true or false | no |  | include CellData 'quality' (scaled Jacobian min), default true |
| `p2` | true or false | no |  | emit quadratic P2 VTK cells; defaults to true when curved or order >= 2, else false |
| `path` | text | yes |  | output file path (.vtu) |
| `physics` | text | no |  | solved physics code whose fields are mapped onto points and cells (optional) |
| `solution` | integer | no |  | 1-based solution index within the physics result, default 1 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"export_vtu","args":{"path":"<path>"}}
```
