# `circuit_inspect`

**Inspect a quantized circuit handle** · access `read`: reads the project or the results

Queries full eigenenergies, labeled transitions, Lowdin h_eff, basis/truncation diagnostics, operator matrix elements (charge, flux, cos_phi, sin_phi), or analytic Hellmann-Feynman/SOS derivatives on a solved circuit handle.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `handle` | text | yes |  | handle returned by circuit_quantize |
| `junction` | text | no |  | junction branch name for cos_phi / sin_phi matrix_element |
| `mode` | integer | no |  | 0-based transformed mode index for matrix_element |
| `n_states` | integer | no |  | number of lowest eigenstates included in matrix_element |
| `operator` | text: `charge`, `flux`, `cos_phi`, `sin_phi` | no |  | operator for matrix_element query |
| `param_key` | text | no |  | loop, junction branch, or node key for derivative query |
| `param_kind` | text: `flux_phi0`, `ej_hz`, `offset_charge` | no |  | parameter category for derivative query |
| `query` | text: `levels`, `effective_hamiltonian`, `basis`, `matrix_element`, `derivative` | yes |  | inspection query kind |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"circuit_inspect","args":{"handle":"<handle>","query":"levels"}}
```
