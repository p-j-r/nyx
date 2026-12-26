# `add_physics`

**Add a physics to the project** · access `edit`: changes the project

Adds a problem for a physics (a project loads one to three). The study defaults to the first the physics lists. For `ems` `study = "fdtd"`, pass a JSON-encoded `FdtdStudyConfig` string in `study_params.config_json` (`grid`, `boundaries.faces`, `sources` with `kind`: `mode_source` | `plane_wave` | `gaussian_beam` | `tfsf` | `point_dipole` and `waveform.kind`: `gaussian_pulse` | `ricker` | `continuous_wave`, `monitors` with `kind`: `field_monitor` | `flux_monitor` | `mode_monitor` | `diffraction_monitor` | `field_time_monitor`, `run_time_s`, `dispersive_domains`, `resonance_finder`; see `docs/FDTD.md`).

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `order` | integer or text | no |  | element order (1..=8) or "auto" (automatic order/refinement selection), default 1 |
| `physics` | text: `dfs`, `ems`, `sms` | yes |  | the three-letter code of the physics |
| `study` | text | no |  | study kind (see describe_physics) |
| `study_params` | object | no |  | study parameters |
| `target_error` | number | no |  | optional target relative error (> 0) for order = "auto" |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_physics","args":{"physics":"dfs"}}
```
