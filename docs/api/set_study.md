# `set_study`

**Set the study of a physics** · access `edit`: changes the project

Sets the active study kind, parameters, and element order of a loaded physics. For `ems` `kind = "fdtd"`, pass a JSON-encoded `FdtdStudyConfig` string in `params.config_json` (top-level keys `run_time_s`, `max_steps`, `courant`, `shutoff_energy_ratio`, `grid`, `boundaries`, `sources`, `monitors`, `dispersive_domains`, `resonance_finder`, with `sources[].kind` in `mode_source` | `plane_wave` | `gaussian_beam` | `tfsf` | `point_dipole` and `monitors[].kind` in `field_monitor` | `flux_monitor` | `mode_monitor` | `diffraction_monitor` | `field_time_monitor`; see `docs/FDTD.md`).

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `kind` | text | yes |  | study kind |
| `order` | integer or text | no |  | element order (1..=8) or "auto" (omit to leave unchanged) |
| `params` | object | no |  | study parameters |
| `physics` | text: `dfs`, `ems`, `sms` | yes |  | the three-letter code of the physics |
| `target_error` | number or null | no |  | optional target relative error (> 0) for order = "auto" (null clears) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"set_study","args":{"kind":"<kind>","physics":"dfs"}}
```
