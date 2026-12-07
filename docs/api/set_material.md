# `set_material`

**Assign a material to a region** · access `edit`: changes the project

A material by name (library or project: list_materials), a named material placed at an angle (`{"material": "sapphire", "euler_deg": [0, 57.6, 0]}`, Bunge Z-X-Z angles in degrees), or inline scalar/tensor properties by descriptor name (`{"E": 1.7e11, "nu": 0.28}`, diagonal `{"eps_r": [9.4, 9.4, 11.6]}`, symmetric 6-vector `{"eps_r": [xx, yy, zz, xy, xz, yz]}`, symmetric 3x3 matrix `{"eps_r": [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]}`, or loss/conductivity keys `{"eps_r": -37.0, "eps_r_im": 2.4}`, `loss_tangent`, `sigma`). Under `exp(+j*omega*t)` (`eps* = eps_r - j*eps_r_im`), positive `eps_r_im` / `loss_tangent` represent passive absorption while negative `eps_r_im` is permitted for optical gain / QNM analytic continuation. In 2D waveguide cross-sections the wafer field frame is lateral `x`, normal `z`, propagation `+y` (left-handed): e.g. a [110] SOI wire on a (001) wafer uses `euler_deg: [45, 0, 0]`. Optical `[optical] dn_dT` is applied as a linear shift `dn_dT * (T - T_ref)`; photoelastic perturbations obey `Delta eps_r = -eps_r * (p : S) * eps_r`. Library materials with `[viscoelastic]` (e.g. `silicon`) yield finite intrinsic mechanical Q under `sms::eigenfrequency` unless `damping: "off"` is set, and `[residual_stress]` (e.g. `silicon_nitride`) activates with `prestress: true`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `material` | text or object | yes |  | material name, { material, euler_deg }, or inline scalar/tensor property map (scalar, [xx, yy, zz], [xx, yy, zz, xy, xz, yz], or symmetric 3x3 matrix) |
| `physics` | text: `dfs`, `ems`, `sms` | yes |  | the three-letter code of the physics |
| `region` | text | yes |  | region name |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"set_material","args":{"material":"<material>","physics":"dfs","region":"<region>"}}
```
