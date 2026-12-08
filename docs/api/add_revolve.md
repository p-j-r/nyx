# `add_revolve`

**Revolve** · access `edit`: changes the project

A full or partial turn (`0 < |angle_deg| <= 360`, starting at `start_deg`) of a straight or curved 2D profile about `axis` (default Z) through `center` (3D). The profile's (x, y) are the radius (>= 0) and height along the axis; supports 3D Booleans and flush/transverse intersections. [build; dimensions [3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `angle_deg` | number or text | no | `360.0` | sweep angle in degrees (0 < \|angle_deg\| <= 360, default 360). a number in metres (or the unit of the field) or an expression over the model parameters |
| `axis` | text: `X`, `Y`, `Z` | no | `Z` | the axis of revolution (`X`, `Y`, or `Z`, default `Z`) |
| `center` | list of 3 (number or text) | yes |  | a point on the axis. each item: a number in metres (or the unit of the field) or an expression over the model parameters |
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `profile` | text or integer | yes |  | the 2D profile feature. the name of an earlier feature (or its id) |
| `start_deg` | number or text | no | `0.0` | starting azimuth angle in degrees (default 0). a number in metres (or the unit of the field) or an expression over the model parameters |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_revolve","args":{"center":[0.0,0.0,0.0],"profile":"<profile>"}}
```
