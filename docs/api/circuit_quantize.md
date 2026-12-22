# `circuit_quantize`

**Quantize a superconducting circuit** · access `expensive`: starts a mesh build or a solve, or writes files

Quantizes a lumped-element or 3D-FEM-bridged (`from_fem`) superconducting circuit via 3-stage unimodular LLL-reduced transform, Harmonic/SincDvr/PO-DVR/Charge spectral bases, Dense / matrix-free LOBPCG or Jacobi-Davidson, or Hierarchical Diagonalization, returning transition frequencies, anharmonicities, full-shift cross-Kerr `chi_matrix_hz` (`chi_convention: "full_shift_2chi"`), Unitary Lowdin effective Hamiltonian `h_eff`, and a session handle. Unlabeled modes whose excitations are absent from the computed `n_evals` eigenstates return `null` with warnings.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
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
| `from_fem` | object | no |  | synthesize CircuitSpec from solved/stashed 3D FEM results: { cap_slot?, ind_slot?, em_slot?, junctions?, c_j_included_in_fem?, max_modes?, f_min_ghz?, f_max_ghz?, terminal_nodes? } |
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

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"circuit_quantize","args":{}}
```
