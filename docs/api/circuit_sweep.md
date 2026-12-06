# `circuit_sweep`

**Sweep parameters of a superconducting circuit** · access `expensive`: starts a mesh build or a solve, or writes files

Runs a deterministic 1D or 2D parameter sweep over flux_phi0, offset_charge, ej_hz, c_f, or l_h (and optional analytic Hellmann-Feynman/SOS derivatives) on the heavy job lane from either a circuit_quantize handle or an inline circuit specification.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `axis_a` | object | yes |  | primary sweep axis |
| `axis_a.param_key` | text | yes |  | inductive loop/branch name, junction branch name, or island node name |
| `axis_a.param_kind` | text: `flux_phi0`, `offset_charge`, `ej_hz`, `ej_GHz`, `c_f`, `c_fF`, `l_h`, `l_nH`, `r_ohm`, `r_kOhm`, `r_MOhm`, `z0_ohm` | yes |  | parameter category to sweep |
| `axis_a.values` | list of number | yes |  | parameter grid values |
| `axis_b` | object | no |  | optional secondary sweep axis for 2D grid sweeps |
| `axis_b.param_key` | text | yes |  | inductive loop/branch name, junction branch name, or island node name |
| `axis_b.param_kind` | text: `flux_phi0`, `offset_charge`, `ej_hz`, `ej_GHz`, `c_f`, `c_fF`, `l_h`, `l_nH`, `r_ohm`, `r_kOhm`, `r_MOhm`, `z0_ohm` | yes |  | parameter category to sweep |
| `axis_b.values` | list of number | yes |  | parameter grid values |
| `basis` | object | no |  | basis/eigensolver/HD options (n_charge_cut, n_ho_cut, n_dvr, n_po_dvr, n_zak_q, n_zak_p, extended_basis ['harmonic' \| 'sinc_dvr' \| 'po_dvr' \| 'zak_modular'], eigensolver ['auto' \| 'dense' \| 'lobpcg' \| 'jacobi_davidson'], target_energy_hz, n_evals, tol, hierarchy, adaptive_ho_cutoff, adaptive_hd, mode_cutoffs, phi_grid_range) |
| `branches` | list of object | no |  | lumped-element circuit branches (SI units c_f, l_h, e_j_hz, c_j_f, r_ohm, z0_ohm or c_fF, c_pF, e_c_GHz, l_nH, l_uH, e_j_GHz, c_j_fF, harmonics_GHz, r_kOhm, r_MOhm). each item: one two-terminal circuit element |
| `branches[].c_f` | number | no |  | capacitance in farads |
| `branches[].c_fF` | number | no |  | capacitance alias in femtofarads |
| `branches[].c_j_f` | number | no |  | parallel junction capacitance in farads |
| `branches[].c_j_fF` | number | no |  | parallel junction capacitance alias in femtofarads |
| `branches[].c_pF` | number | no |  | capacitance alias in picofarads |
| `branches[].e_c_GHz` | number | no |  | capacitor charging energy E_C = e^2/(2hC) alias in GHz |
| `branches[].e_j_GHz` | number | no |  | Josephson energy E_{J,1} alias in GHz |
| `branches[].e_j_hz` | number | no |  | Josephson energy E_{J,1} in hertz |
| `branches[].harmonics` | list of any | no |  | higher Josephson harmonics [[m, E_{J,m}_Hz], ...] (signed) |
| `branches[].harmonics_GHz` | list of any | no |  | higher Josephson harmonics alias [[m, E_{J,m}_GHz], ...] |
| `branches[].l_h` | number | no |  | inductance in henries |
| `branches[].l_nH` | number | no |  | inductance alias in nanohenries |
| `branches[].l_uH` | number | no |  | inductance alias in microhenries |
| `branches[].name` | text | yes |  | unique branch name |
| `branches[].node_a` | text | yes |  | first endpoint node name |
| `branches[].node_b` | text | yes |  | second endpoint node name |
| `branches[].r_MOhm` | number | no |  | resistance alias in mega-ohms (> 0, for type = 'resistor') |
| `branches[].r_kOhm` | number | no |  | resistance alias in kilo-ohms (> 0, for type = 'resistor') |
| `branches[].r_ohm` | number | no |  | series/shunt resistor value in ohms (> 0, for type = 'resistor') |
| `branches[].type` | text: `capacitor`, `inductor`, `junction`, `resistor`, `port` | yes |  | branch element kind |
| `branches[].z0_ohm` | number | no |  | transmission-line / port reference impedance in ohms (> 0, for type = 'port') |
| `custom_z` | list of any | no |  | optional custom unimodular integer coordinate transformation matrix Z |
| `flux_grouping` | text or object | no |  | external flux grouping policy ('auto', 'irrotational', 'closure', or custom branch map) |
| `ground_node` | text | no |  | reference ground node name (defaults to '0', 'gnd', or lexicographically first node) |
| `gyrators` | list of object | no |  | non-reciprocal two-port gyrator couplings between pairs of terminal branches (Faddeev–Jackiw / Williamson). each item: gyrator coupling entry: { name, port1_a, port1_b, port2_a, port2_b, g_s \| g_mS \| r_ohm } |
| `gyrators[].g_mS` | number | no |  | gyration conductance G alias in millisiemens |
| `gyrators[].g_s` | number | no |  | gyration conductance G in Siemens |
| `gyrators[].name` | text | no |  | gyrator identifier |
| `gyrators[].port1_a` | text | yes |  | first node of port 1 |
| `gyrators[].port1_b` | text | yes |  | second node of port 1 |
| `gyrators[].port2_a` | text | yes |  | first node of port 2 |
| `gyrators[].port2_b` | text | yes |  | second node of port 2 |
| `gyrators[].r_ohm` | number | no |  | gyration resistance R = 1/G alias in Ohms |
| `handle` | text | no |  | existing circuit_quantize handle to sweep (alternative to inline branches) |
| `loop_flux_phi0` | object | no |  | external magnetic flux biases in units of Phi_0 keyed by loop or closure branch name |
| `mutual_inductances` | list of object | no |  | mutual inductance couplings between pairs of inductor branches. each item: mutual coupling entry |
| `mutual_inductances[].branch_a` | text | yes |  | first inductor branch name |
| `mutual_inductances[].branch_b` | text | yes |  | second inductor branch name |
| `mutual_inductances[].m_h` | number | no |  | mutual inductance M in henries |
| `mutual_inductances[].m_nH` | number | no |  | mutual inductance M alias in nanohenries |
| `mutual_inductances[].m_uH` | number | no |  | mutual inductance M alias in microhenries |
| `name` | text | no |  | optional circuit identifier |
| `offset_charges` | object | no |  | static gate offset charges n_g in units of 2e keyed by node or periodic mode index |
| `singular_policy` | object | no |  | massless-node policy: { policy: 'reject' } or { policy: 'regularize_parasitic', c_p_f } |
| `wait` | true or false | no |  | block until sweep completes (default true); when false, returns { job } |
| `with_derivative` | true or false | no |  | compute analytic Hellmann-Feynman and SOS 2nd derivatives along axis_a, default false |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"circuit_sweep","args":{"axis_a":{"param_key":"<param_key>","param_kind":"flux_phi0","values":[0.0]}}}
```
