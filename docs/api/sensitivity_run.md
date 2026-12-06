# `sensitivity_run`

**Compute discrete adjoint sensitivities** · access `expensive`: starts a mesh build or a solve, or writes files

Evaluates the scalar or composite (`weighted_sum`, `smooth_min`) objective `J(p)` and its exact discrete adjoint, modal, or analytical Redheffer EME sensitivity gradient `dJ/dp` across named CAD parameters (`param_var`, via harmonic mesh-velocity extension), scalar material properties (`material_scalar`), EME segment lengths (`eme_segment_length`, via `dP_c/dL_c = -j beta_c P_c`), and Helmholtz-filtered SIMP/RAMP/optical cellwise densities (`topology_density`) without finite-difference solve loops (ADR 140, ADR 142). Pass `fd_check` (`true` or `{ step, params? }`) to spot-check central finite differences against the adjoint gradient.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `fd_check` | true or false or object | no |  | optional central finite-difference spot-check against the adjoint gradient |
| `include_densities` | true or false | no |  | include projected physical densities in the reply when topology parameters are present, default true |
| `isolate` | true or false | no |  | run in an isolated worker process so out-of-memory stops or cancellation cannot affect the engine (default: follows engine worker isolation policy) |
| `objective` | object | yes |  | scalar or composite objective (`weighted_sum`, `smooth_min`) differentiated by discrete adjoint or modal sensitivity |
| `params` | list of object | yes |  | design parameters differentiated or optimized (`param_var`, `material_scalar`, `eme_segment_length`, or `topology_density`). each item: one scalar CAD, scalar material, EME segment-length, or cellwise topology-density design parameter |
| `params[].beta` | number | no |  | Heaviside tanh projection sharpness beta (>= 0, default 1.0) |
| `params[].densities` | list of number | no |  | optional explicit per-cell raw densities in [0, 1] |
| `params[].domain` | text | no |  | design region name or pattern (for topology_density) |
| `params[].eta` | number | no |  | Heaviside projection threshold eta in [0, 1] (default 0.5); volume_fraction constraints and compliance integrate the projected physical density |
| `params[].filter_radius` | number | no |  | unstructured Helmholtz PDE filter length scale l_f in metres (>= 0, default 0; equivalent cone-filter radius is R = 2*sqrt(3)*l_f) |
| `params[].initial_density` | number | no |  | uniform initial raw density in [0, 1] when densities is omitted |
| `params[].kind` | text: `param_var`, `material_scalar`, `eme_segment_length`, `topology_density` | yes |  | design parameter category |
| `params[].max` | number | no |  | optional upper box bound |
| `params[].min` | number | no |  | optional lower box bound |
| `params[].name` | text | no |  | geometry parameter name in FeatureList::params (for param_var) |
| `params[].plasmon_damping` | number | no |  | intermediate extinction floor for plasmon-safe metallic optical interpolation (default 0.0) |
| `params[].property` | text | no |  | scalar material property name such as eps_r, k, E, nu, rho, Q (for material_scalar or topology_density) |
| `params[].ramp_q` | number | no |  | optional RAMP concavity parameter q (>= 0); overrides simp_penalty when given |
| `params[].region` | text | no |  | material region name (for material_scalar) |
| `params[].segment` | integer | no |  | 0-based EME segment index for eme_segment_length (default 0) |
| `params[].simp_penalty` | number | no |  | SIMP power-law exponent p (>= 1, default 3.0) |
| `params[].val_max` | number | no |  | solid endpoint scalar/real property value at rho_bar = 1 (default 1.0) |
| `params[].val_max_im` | number | no |  | solid imaginary permittivity endpoint at rho_bar = 1 (default 0.0) |
| `params[].val_min` | number | no |  | void endpoint scalar/real property value at rho_bar = 0 (default 1e-3) |
| `params[].val_min_im` | number | no |  | void imaginary permittivity endpoint at rho_bar = 0 (default 0.0) |
| `physics` | text: `dfs`, `ems`, `sms` | no |  | the three-letter code of the physics |
| `shape_step_rel` | number | no |  | optional relative CAD step size for harmonic boundary velocity extraction, default 1e-6 |
| `wait` | true or false | no |  | wait until finished (default true); when false, start as a background job and return { job } |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"sensitivity_run","args":{"objective":{"kind":"eigenfrequency"},"params":[{"kind":"param_var"}]}}
```
