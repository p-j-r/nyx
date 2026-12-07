# `evaluate_material`

**Evaluate a material at temperature, frequency and wavelength** · access `read`: reads the project or the results

Evaluates a material's temperature-, frequency-, wavelength- and electric-field-dependent properties: thermal curves at T, optical (n, k) and complex permittivity at (wavelength, T), microwave complex permittivity and TLS loss tangent at (frequency, T, e_field), piezoelectric Legendre duals (eps_clamped, eps_free, C^E, C^D), photoelastic, electro-optic, viscoelastic, BCS superconducting surface impedance, and `[sheet_2d]` tensor conductivity (`sigma_xx`, `sigma_xy`, `sigma_yx`, `sigma_yy`).

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `b_0_t` | number | no |  | out-of-plane magnetic bias override in Tesla for Kubo/Hall [sheet_2d] conductivity |
| `e_field` | number | no |  | electric-field amplitude in V/m for saturable TLS dielectric loss |
| `euler_deg` | list of 3 (number) | no |  | Bunge Z-X-Z crystal orientation angles in degrees [phi1, Phi, phi2] |
| `film_model` | text: `kerr`, `two_sided`, `thin_limit` | no |  | thin-film boundary formula for BCS sheet impedance, default kerr |
| `frequency` | number | no |  | evaluation frequency in Hz for microwave dielectric, BCS superconducting, and [sheet_2d] models |
| `mu_c_ev` | number | no |  | chemical potential override in eV for Kubo [sheet_2d] graphene conductivity |
| `name` | text | yes |  | material name in the library or active project |
| `temperature` | number | no |  | evaluation temperature in K (default: material reference_temperature) |
| `thickness` | number | no |  | film thickness in m for BCS superconducting sheet impedance |
| `wavelength` | number | no |  | evaluation free-space wavelength in m for optical and [sheet_2d] dispersion models |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"evaluate_material","args":{"name":"<name>"}}
```
