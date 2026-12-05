# 148. Backward Stokes Waveguide Modes, Cylindrical Axisymmetric Optomechanics, and Result Stashing for Brillouin Scattering (`FR-BRI-1`, `FR-BRI-2`)

Date: 2026-11-30

## Status

Accepted. Extends ADR 24, ADR 26, ADR 45, ADR 46, ADR 68, ADR 135, and ADR 141.

## Context

Following ADR 141 (`"optomechanics"` cross-mesh optomechanical & SBS analysis), an 8-persona Expert Group Meeting (EGM) audit evaluated two Brillouin scattering feature requests (`FR-BRI-1` backward Stokes wave and `FR-BRI-2` round/axisymmetric cavities) against the alternative workaround of exposing raw FEM cell/nodal field arrays to sandboxed Monty `.nys` scripts:

1. **Rejected alternative (raw FEM arrays in `.nys`):** Exporting cell-wise `Ex/Ey/Ez`, `ux/uy/uz`, mesh connectivity, and Jacobians into `.nys` scripts would exhaust Monty's sandboxed `Limits::memory_bytes` and force script authors to reimplement P2 Nedelec/Lagrange quadrature, cross-mesh `TransferIndex`/`BoundaryIndex`, two-sided Dyson/Johnson normal-displacement interface jumps, cylindrical $1/r$ axis regularity, and crystal-rotated Pockels contractions in Python without verification.
2. **Rejected alternative (reviving ADR 24's monolithic `Physics::Brillouin`):** Violates ADR 26's 15-crate `ALLOWED` DAG (`nyx-analysis` must not depend on `nyx-ems` or `nyx-sms`).
3. **Deeper physics gaps uncovered by the EGM audit in `nyx-ems`, `nyx-sms`, and `nyx-analysis::optomechanics`:**
   * Lossless `nyx-ems::modes` ignored `n_target < 0` (unlike `modes_complex.rs`) and used `|beta|` instead of signed `beta`, preventing backward-propagating Stokes modes.
   * `optomechanics.rs` discarded `.im` of mechanical displacement $\mathbf{u}$, hardcoded $\partial_y \mathbf{u} = 0$ (missing the dominant BSBS longitudinal strain $S_{yy} = -j q u_y$ and shear terms $\gamma_{xy}, \gamma_{yz}$), and took `.re` inside quadrature loops instead of accumulating complex overlap integrals $Q_{\text{PE}}, Q_{\text{MB}} \in \mathbb{C}$.
   * `optomechanics.rs` always weighted 2D integrals by flat `length_m` rather than $2\pi r$, lacked cylindrical strain $(S_{rr}, S_{\theta\theta}, S_{zz}, \gamma_{r\theta}, \gamma_{\theta z}, \gamma_{rz})$, lacked azimuthal photoelastic averaging $\bar{p}_{IJ}$ about $z$, lacked azimuthal phase-matching validation ($m_p - m_s = M$), and divided by $r = 0$ when pre-evaluating strain at cell nodes.
   * `Engine` held only one `Stored` result per physics code, preventing `.nys` scripts from pairing two optical solves (e.g. $m_p \ne \pm m_s$, $\omega_p \ne \omega_s$, or non-reciprocal backward `n_target < 0`) in one `analyse("optomechanics", ...)` call.
   * **`NOTE-1` (SBS gain prefactor `16 -> 4`):** `sbs_gain_w_inv_m_inv` previously used `16.0 * Q_m * L |g_0|^2 / (hbar * omega * Omega * v_gp * v_gs)`, which was $4\times$ too large from omitting the $\frac{1}{2}$ cycle-average factor in optical power $P = \frac{v_g}{2}\int \varepsilon_0 \varepsilon_r |\mathbf{E}|^2 dA$ for both pump and Stokes. Deriving from $\hat{H}_{\text{int}} = \hbar g_0 \hat{a}_s^\dagger \hat{b}^\dagger \hat{a}_p$, the bulk-silica plane-wave Boyd/Agrawal limit, and Wiederhecker et al. (*APL Photonics* 4, 071101, 2019) proves the exact prefactor is `4.0`.

## Decision

* **Backward waveguide modes in `nyx-ems::modes` (`FR-BRI-1`):**
  * Honor `n_target < 0` when `!evanescent` in `solve_mode_pairs`, returning `-|neff|` and negating the signed longitudinal $E_y$ (`-beta * phi`) in `mode_fields_cells` and `mode_fields_cells_mixed` while preserving 0-ULP parity for forward modes (`n_target > 0`).
  * Emit `"azimuthal_order"` scalar in `nyx-ems::axisym` and `"azimuthal_order"` / `"wavevector"` scalars in `nyx-sms::cross_section`.
* **Complex traveling-wave & axisymmetric Brillouin coupling in `nyx-analysis::optomechanics` (`FR-BRI-1`, `FR-BRI-2`):**
  * Add `ScatteringDirection` (`"forward"` | `"backward"`), `optomechanics_with_stokes_meshes`, `average_photoelastic_about_z`, and additive `OptomechanicsOptions` / `OptomechanicsReport` fields (`scattering`, `axisymmetric`, `acoustic_wavevector`, `optical_azimuthal_order`, `stokes_azimuthal_order`, `mechanical_azimuthal_order`, `phase_matched`, `r_eff_m`, `q_pe_um2_inv`, `q_mb_um2_inv`, `pe_mb_phase_deg`).
  * For single-solve `scattering = "backward"`, enforce a reciprocity and non-tilt permittivity guard ($\boldsymbol{\varepsilon}_r = \boldsymbol{\varepsilon}_r^T$, $\varepsilon_{xy} = \varepsilon_{zy} = 0$) before negating Stokes $E_{s,y} \to -E_{p,y}$ (waveguide axial $E_y$ or axisymmetric azimuthal $E_\theta$).
  * Preserve full complex displacement $\tilde{\mathbf{u}}$, interpolate complex $\mathbf{u}$ via 6-component `BoundaryIndex` (`[re_x, im_x, re_y, im_y, re_z, im_z]`), evaluate complex strain $\mathbf{S}(\mathbf{x}_q)$ directly at interior Gauss points (`fine_rule()` 24-pt triangle rule in 2D, 4-pt Gauss-Legendre on 2D interface facets), and accumulate complex $\langle \mathbf{E}_s \mid \Delta\boldsymbol{\varepsilon}[\mathbf{S}^*] \mid \mathbf{E}_p \rangle$ and moving-boundary integrals.
  * In axisymmetric mode, weight all volume and surface integrals by $2\pi r(\mathbf{x}_q)$, compute cylindrical strains with $1/r$ and $-jM/r$ terms without touching $r = 0$, enforce $m_p - m_s = M$ (when `check_phase_matching = true`), and azimuthally average $p_{IJ}$ about wafer $z$.
  * Preserve exact signed real convention for standing-wave / $q=0, M=0$ self-coupling and apply phase-alignment gauge for complex traveling-wave overlaps; accept negative `v_g` / `n_g` / `neff` via `.abs()` in `infer_v_g`.
* **In-memory `stash_result` and multi-order slot pairing in `nyx-engine`:**
  * Add `Engine::saved_results` and command `stash_result(physics, name)` (`Edit`), allowing `analyse("optomechanics", ...)` to reference `optical_slot`, `stokes_slot`, and `mechanical_slot` while auto-populating `wavevector`, `azimuthal_order`, and `stokes_freq_hz` from the stashed `ProblemSpec`s.

## Consequences

* Both forward (FSBS) and backward (BSBS) Brillouin scattering in 2D waveguides and 2D axisymmetric disks/rings run natively in Rust via `.nys` scripts, CLI, MCP, and `Engine::analyse_with` without exposing raw FEM arrays or breaking crate layering.

## Code

`crates/nyx-ems/src/{modes,axisym}.rs`, `crates/nyx-sms/src/cross_section.rs`, `crates/nyx-analysis/src/{optomechanics,lib}.rs`, `crates/nyx-engine/src/{engine,commands,analyse}.rs`, `crates/nyx-ems/tests/backward_modes.rs`, `crates/nyx-analysis/tests/brillouin_optomechanics.rs`, `crates/nyx-engine/tests/brillouin_e2e.rs`.
