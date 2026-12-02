# `pce_surrogate`

**Fit sparse PCE surrogate and Sobol indices** · access `read`: reads the project or the results

Fits an orthonormal Legendre/Hermite Polynomial Chaos Expansion surrogate on QMC sweep samples or inline data, returning analytic Sobol sensitivity indices (sobol_first, sobol_total), moments, and isolated LOO error interval while enforcing Blatman-Sudret Q^2_LOO >= 0.99 when strict_guard is enabled.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `max_degree` | integer | no |  | maximum sparse hyperbolic PCE polynomial degree <= 16 (default 6) |
| `min_q2_loo` | number | no |  | Blatman-Sudret leave-one-out Q^2 threshold below which strict_guard refuses certification (default 0.99) |
| `parameters` | list of any | no |  | inline marginal definitions [{name, dist: {kind: 'uniform'\|'normal', min/max or mean/sigma}}] |
| `q_norm` | number | no |  | hyperbolic truncation exponent q in (0, 1] (default 1.0) |
| `qoi_name` | text | no |  | output quantity label recorded in UqQuantity (defaults to quantity or 'qoi') |
| `quantity` | text | no |  | output scalar quantity key from sweep_table numbers or metrics (e.g. 'eigenvalue[0].re' or 'ems.eigenvalue[0].re') |
| `samples` | list of any | no |  | inline N x D sample matrix matching parameters when not using a sweep |
| `strict_guard` | true or false | no |  | refuse surrogate certification when Q^2_LOO < min_q2_loo and isolate error as epistemic (default true) |
| `sweep` | integer | no |  | completed QMC sweep id from sweep_run (provides marginals and samples) |
| `unit` | text | no |  | physical unit label for the surrogate output |
| `values` | list of any | no |  | inline length-N scalar response vector matching samples |
| `wait_s` | number | no |  | seconds to wait if the sweep is still running (default 300) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"pce_surrogate","args":{}}
```
