# `active_reflection`

**Run a Floquet active-reflection scan** · access `expensive`: starts a mesh build or a solve, or writes files

Sweeps oblique Floquet scan angles `(theta_deg, phi_deg)` on the configured 3D `ems` unit-cell `driven` problem with `periodic` Bloch pairs and `diffraction_port`, returning `(0,0)` TE/TM active reflection coefficient `s00`, `active_reflection_mag`, `active_reflection_db`, `scan_vswr`, `scan_loss_db`, and normalized `scan_impedance_norm`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `angles` | list of list of 2 (number) | no |  | explicit [theta_deg, phi_deg] scan pairs (alternative to theta_deg x phi_deg) |
| `phi_deg` | number or list of number | no |  | azimuthal scan plane angle(s) in degrees (default [0]) |
| `physics` | text: `dfs`, `ems`, `sms` | no |  | the three-letter code of the physics |
| `port` | text | no |  | optional diffraction_port name when multiple Floquet ports exist |
| `theta_deg` | number or list of number | no |  | polar scan angle(s) from broadside in degrees (e.g. [0, 15, 30, 45]) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"active_reflection","args":{}}
```
