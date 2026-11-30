+++
title = "Bridging 3D Cavity Maxwell Solves and Nonlinear Circuit Hamiltonians"
date = 2026-11-24
description = "Why standard Fock bases overflow on Fluxonium and DC-SQUID circuits, how Craig–Bampton port-interior splitting enables fast flux sweeps, and how three independent cQED formulations cross-check each other."

[extra]
note_number = "03"
crates = "nyx-analysis::hamiltonian · nyx-analysis::network · nyx-ems::rom"
reading_time = "8 min"
+++

Weakly nonlinear transmons work well with standard normal-mode Fock quantisation because six to eight photon states per mode capture qubit frequencies and cross-Kerr shifts accurately.

Swap in a Fluxonium, Cooper-pair box, or flux-tunable DC-SQUID coupler, however, and normal-mode Fock bases blow up fast. Deep inductive shunts and multi-well potentials need `30–40` local states per junction, and taking a tensor product of `40` states across four or five modes exhausts workstation RAM long before a flux sweep finishes.

To fix that scaling inside `nyx-analysis::hamiltonian`, `nyx` borrows the **Craig–Bampton** substructuring method from structural mechanics.

## Splitting Nonlinear Junctions From Linear Cavities

First, `nyx-ems::cavity` extracts a compact port-augmented reduced-order model (`CircuitRom`) from the 3D finite-element solve. Next, `build_linear_cb_decomposition` rotates those reduced coordinates into two orthogonal blocks around the $J$ Josephson junctions:

1. **Static port lifts ($T\_p$):** Unit-flux shapes localised at each nonlinear junction ($\mathbf{B}\_{r,\mathrm{nl}}^T T\_p = I\_J$).
2. **Shorted interior cavity modes ($T\_c$):** Electromagnetic cavity modes computed with all junction ports shorted ($\mathbf{B}\_{r,\mathrm{nl}}^T T\_c = 0$).

Each 1D junction block is diagonalised on its own first: inductively shunted loops ($E\_{L,\mathrm{eff}} > 1\text{ kHz}$) use a `40`-state harmonic basis with Padé-13 matrix exponentials, while charge islands use a `31`-state periodic charge basis. Keeping only the lowest `8` converged local eigenstates per junction compresses the coupled Hilbert space below `4,096` states, letting `squid_flux_sweep` scan `100` bias points in ~`1.1 s`.{% <sidenote id="sn-labeling" label="1"> %}Near avoided crossings, dressed eigenvalues map cleanly back onto bare product states using globally optimal greedy matching on eigenvector overlaps $|\langle n | \psi\_k \rangle|^2$.{% </sidenote> %}

## Three Independent Cross-Checks on the Same 3D Mesh

Because subtle normalisation or port-sign errors are easy to miss inside one solver, we cross-checked Craig–Bampton against two completely separate derivations across `12` SQuADDS transmon–resonator meshes (six $\lambda/4$ couplers and six $\lambda/2$ `NCap` chips, `149.8k–221.8k` tetrahedra each):

- **Companion `QEP` (`M2`):** Leaves feedline ports open and solves the $2r \times 2r$ complex quadratic eigenvalue problem $(K + i k\_0 C - k\_0^2 M)\mathbf{z} = 0$ directly.
- **3-Port Schur `BBQ` + Exact `Kubo` (`M3`):** Drives the full 3D mesh, eliminates $50\,\Omega$-loaded ports via Schur complement

$$
Y\_{\mathrm{red}}(\omega) = Y\_{AA}(\omega) - Y\_{AT}(\omega)\left(Y\_{TT}(\omega) + Y\_{\mathrm{load}}\right)^{-1} Y\_{TA}(\omega)
$$

and extracts Foster parallel zeros plus exact two-pole Kubo susceptibilities.

Across all `12` meshes, closed Craig–Bampton (`M1`) matched companion QEP (`M2`) to `1.38e-6%` median frequency difference and Schur BBQ (`M3`) to `5.0e-6%` (`11/12` within `0.0001%`), while the Thomas–Reiche–Kuhn (`TRK`) sum rule held to $1.000000000000 \pm 2.7\times 10^{-10}$.

{% <solver_log cmd="cargo test --release -p nyx-analysis --test squadds_smoke -- --test-threads=1"> %}
transmon_cross_3net_mode_g2_far_field_and_i_edge_thickness_smoke ... ok
dissipator_dc_squid_craig_bampton_vs_rom_port_flux_sweep_smoke ... ok
  4-mode S4.3 Dissipator ROM (qubit, dissipator_jj, readout, filter):
  25-point native squid_flux_sweep (10.32 -> 2.93 GHz in < 0.25 s)
  matches point-by-point ej_hz_override craig_bampton eigenvalues to < 1e-12
muninn_3d_tls_participation_nine_param_oxide_and_purcell_smoke ... ok
{% </solver_log> %}

## Cryogenic Hardware Results & Limits Fixed After `9480093a`

Across multi-qubit hardware chips (`Phase 1`, `30/30` core runs):

- **`WM1` (`6`-qubit MIT-LL chip):** With the measured `+0.9 µm` lithographic etch bias, `ems::cavity` matches all six readout resonator frequencies to **`1.32%`** `RMSRE` against millikelvin data (**`2.3×`** closer than the published `3.0%` HFSS reference).
- **`MUNINN` (`3`-qubit coherence chip):** On a `1.085M`-tet (`1.402M`-DOF) full chip solved in `82.55 s`, `nyx` reproduces the exact measured $T\_1$ ordering (`Ancilla > Qubit > Env`).
- **`Dissipator` (flux coupler):** Sweeps `100` DC-SQUID flux points in `1.10 s`, resolving the `166.8 MHz` avoided crossing cleanly.

Two `9480093a` baseline bottlenecks have since been fixed and verified in CI (`FR-26` and `FR-32`):
1. Locking an unrefined `30 µm` port exclusion box around `rank1` lumped ports inflated baseline linewidth (`kappa` HT median `435.8%`, `41.6%` hybrid); multi-component terminal lifting (`FR-26`, `ADR 0125`) removes the `krylov_schur` stall so port boxes can refine freely.
2. Ungraded `P1` Nédélec elements underestimated surface oxide participation `p_interface` by `~350×`; `FR-32` (`ADR 0127`) now pairs full-chip `ems::cavity` ROMs with fine `P2` `dfs::electrostatic` fields for converged modal Two-Level System (`TLS`) loss. See the [EM & Cryogenic Hardware Benchmark report](@/benchmarks/02-squadds-em-resonators-and-cryogenic-hardware.md).
