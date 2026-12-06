# `set_coupled_loop`

**Configure two-way Anderson coupled loop** · access `edit`: changes the project

Configures or disables an explicit opt-in two-way Anderson-accelerated self-consistent coupled loop (`femcore::linalg::snes::anderson`, default history depth `m = 5`) for photothermal (`ems` <-> `dfs` `heat_stationary`), electrothermal (`dfs` `conduction` `auxiliary` <-> `dfs` `heat_stationary`), or Brillouin-thermal (`ems` + `sms` <-> `dfs` `heat_stationary`) convergence (`||T^{k+1} - T^k||_inf / max(1, ||T^k||_inf) <= rtol`). Pass `enabled: false` to clear.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `anderson_m` | integer | no |  | Anderson type-II history depth m (0..=64; 0 is Picard), default 5 |
| `auxiliary` | object or null | no |  | optional auxiliary source ProblemSpec (e.g. dfs conduction problem for intra-physics electrothermal V <-> T coupling); null clears auxiliary |
| `brillouin` | object or null | no |  | optional Brillouin phonon-heating coupling object ({ pump_power_w, stokes_power_w, optical_mode, stokes_mode, mechanical_mode, scattering, length_m, q_mech_override, f_visc_override, anti_stokes, track_mode, stokes_problem, update_wavevector, kappa_opt_hz }) for ems + sms <-> dfs self-consistent heating; null clears |
| `enabled` | true or false | no |  | when false, clears coupled_loop so solve_run enforces acyclic one-way chains; default true |
| `max_iters` | integer | no |  | maximum outer Anderson iterations (>= 1), default 25 |
| `picard_damping` | number or null | no |  | optional relaxation damping factor beta in (0, 1] used for automatic damped-Picard fallback when Anderson stalls; null clears |
| `rtol` | number | no |  | relative L_inf temperature convergence tolerance (> 0), default 1e-6 |
| `source_scale` | number | no |  | non-negative multiplier applied to exported heat_source before thermal assembly (e.g. input optical power in W), default 1.0 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"set_coupled_loop","args":{}}
```
