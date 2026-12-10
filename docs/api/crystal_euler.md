# `crystal_euler`

**Resolve a crystal wafer cut to Bunge Z-X-Z Euler angles** · access `read`: reads the project or the results

Converts a crystal wafer plane `cut` (for example `r-plane`, `c-plane`, `a-plane`, `m-plane`, `x-cut`, `y-cut`, `z-cut`, `(001)`, `(110)`, `(111)`) and optional waveguide propagation axis `guide_along` (for example `c_proj`, `a`, `m`, `[110]`, `[100]`) into canonical Bunge Z-X-Z angles `euler_deg = [phi1, Phi, phi2]` in the Nyx wafer frame (`+x` lateral, `+y` propagation, `+z` wafer normal). Examples for `sapphire`: `r-plane` + `c_proj` -> `[0, 57.6, 0]` (`eps_yz != 0, eps_xz = 0`); `r-plane` + `a` -> `[90, 57.6, 0]` (`eps_xz != 0, eps_yz = 0`); `c-plane` -> `[0, 0, 0]`; for `silicon`: `(001)` + `[110]` -> `[45, 0, 0]`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `cut` | text | yes |  | crystal wafer plane cut ('r-plane', 'c-plane', 'a-plane', 'm-plane', 'x-cut', 'y-cut', 'z-cut', '(001)', '(110)', '(111)') |
| `guide_along` | text | no |  | optional waveguide propagation axis in the wafer plane (e.g. 'c_proj', 'a', 'm', 'x', 'y', '[110]', '[100]') |
| `material` | text | yes |  | material name in the library or active project (e.g. 'sapphire', 'lithium_niobate', 'silicon') |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"crystal_euler","args":{"cut":"<cut>","material":"<material>"}}
```
