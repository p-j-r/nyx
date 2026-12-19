# `slice_grid`

**Values of an expression on a 2D regular grid** · access `read`: reads the project or the results

Evaluates an expression across a regular `ny x nx` grid in mesh coordinates (2D wafer `(x, z)` or a 2D slice plane in 3D via `plane`/`offset` or `origin`/`u`/`v`), returning `values` in row-major `[ny, nx]` order with coordinates and an `inside` mask. Each axis accepts `2` to `1024` samples subject to a total point cap `nx * ny <= 16384` for JSON `slice_grid` (`nx * ny <= 262144` via binary RPC `array`).

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `bounds` | list of 2 (list of 2 (number)) | no |  | optional [[u0, v0], [u1, v1]] corners (metres) clipping the 2D plane |
| `expr` | text or number or object or list of any | yes |  | a formula text such as "abs2(Ex)" (see integrate), a handle, a field name, a number or {op, args} |
| `nx` | integer | no |  | number of grid samples along u (default 64, 2 to 1024; total nx * ny <= 16384 in JSON slice_grid, or <= 262144 via binary RPC array) |
| `ny` | integer | no |  | number of grid samples along v (default 64, 2 to 1024; total nx * ny <= 16384 in JSON slice_grid, or <= 262144 via binary RPC array) |
| `offset` | number | no |  | on a 3D mesh with `plane`, coordinate along the plane normal in metres (default mid-plane of mesh bounds) |
| `origin` | list of number | no |  | explicit slice origin point in mesh coordinates (must be paired with `u` and `v`) |
| `physics` | text: `dfs`, `ems`, `sms` | no |  | the three-letter code of the physics |
| `plane` | text: `xy`, `xz`, `yz` | no |  | on a 3D mesh, slice plane orientation (default "xy") |
| `solution` | integer | no |  | default 0 |
| `u` | list of number | no |  | explicit slice u-axis span vector in mesh coordinates |
| `v` | list of number | no |  | explicit slice v-axis span vector in mesh coordinates |
| `wavelength` | number | no |  | metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"slice_grid","args":{"expr":"<expr>"}}
```
