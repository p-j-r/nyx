# `circuit_inspect`

**Inspect a quantized circuit handle** · access `read`: reads the project or the results

Queries full eigenenergies, labeled transitions, Lowdin h_eff, basis/truncation diagnostics, operator matrix elements (charge, flux, cos_phi, sin_phi), analytic Hellmann-Feynman/SOS derivatives, dressed-state T1/Tphi/T2 coherence, two-qubit Makhlin/Cartan Weyl-chamber gate invariants, Kato-Temple certified two-sided spectral bounds, Cederbaum-Schirmer-Meyer multi-block unitary block diagonalization, Shirley-Sambe-Breuer-Holthaus Floquet & MIST analysis, Bode-Fano broadband matching / Herglotz sum rules, or Anderson KYP passive multi-port synthesis on a solved circuit handle.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `blocks` | list of any | no |  | manifold block definitions for block_diagonalize query: [{ label, bare_labels }] |
| `bode_fano_params` | object | no |  | Bode-Fano broadband limit and Herglotz check parameters (port_index, center_freq_hz, bandwidth_hz, matching_order_n, load_r_ohm, load_c_f, load_l_series_h, target_reflection_db, qubit_freq_hz, jpa_target_gain_db) |
| `em_slot` | text | no |  | optional EM slot or physics name containing passive CircuitRom for Purcell admittance, bode_fano, or kyp_synthesis |
| `floquet_params` | object | no |  | Floquet/MIST parameters (drive_freq_hz, drive_amplitudes_hz, drive_phase_rad, operator, mode, junction, n_harmonics, n_states, tracked_states, ramp_rate_hz_per_s) |
| `g_gyr_r` | list of any | no |  | optional skew-symmetric reduced-basis gyrator conductance matrix G_gyr in Siemens for kyp_synthesis |
| `gate_time_ns` | number | no |  | optional gate duration in nanoseconds for gate_invariants query |
| `gate_time_s` | number | no |  | optional gate duration in seconds for gate_invariants query (auto-selected from h_eff coupling if omitted) |
| `handle` | text | yes |  | handle returned by circuit_quantize |
| `junction` | text | no |  | junction branch name for cos_phi / sin_phi matrix_element |
| `max_levels` | integer | no |  | maximum number of lowest levels to certify in spectral_bounds query |
| `mode` | integer | no |  | 0-based transformed mode index for matrix_element |
| `n_states` | integer | no |  | number of lowest eigenstates included in matrix_element |
| `noise_params` | object | no |  | noise channel parameters for coherence query (state_i, state_j, temperature_k, q_cap, tan_delta_cap, tls_interfaces, q_ind, delta_bcs_ev, x_qp, purcell_ports, flux_line_m_h, charge_line_c_f, line_z0_ohm, a_flux_phi0, a_charge_2e, a_ic_rel, shot_noise_chi_hz, shot_noise_kappa_hz, shot_noise_f_cav_hz) |
| `operator` | text: `charge`, `flux`, `cos_phi`, `sin_phi` | no |  | operator for matrix_element query |
| `param_key` | text | no |  | loop, junction branch, or node key for derivative query |
| `param_kind` | text: `flux_phi0`, `ej_hz`, `offset_charge` | no |  | parameter category for derivative query |
| `query` | text: `levels`, `effective_hamiltonian`, `basis`, `matrix_element`, `derivative`, `coherence`, `gate_invariants`, `spectral_bounds`, `block_diagonalize`, `floquet`, `bode_fano`, `kyp_synthesis` | yes |  | inspection query kind |
| `tls_slot` | text | no |  | optional electrostatic/EM slot or physics name containing electric field for 3D FEM TLS participations |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"circuit_inspect","args":{"handle":"<handle>","query":"levels"}}
```
