# `add_import_plc`

**Imported 3D PLC** · access `edit`: changes the project

Watertight closed 3D surface mesh imported from STL/MSH/OBJ and referenced by content-addressed `asset_hash` in `project.plc_assets`. [shape; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `asset_hash` | text | yes |  | content-addressed BLAKE3 hash of the normalized TaggedPlc asset in `project.plc_assets` |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `name_prefix` | text | no | `` | prefix for logical imported face selector roles |
| `unit_scale` | number or text | no | `1.0` | additional uniform coordinate multiplier applied to the stored asset (default 1.0). a number in metres (or the unit of the field) or an expression over the model parameters |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_import_plc","args":{"asset_hash":"<asset_hash>"}}
```
