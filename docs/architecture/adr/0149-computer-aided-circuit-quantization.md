# 149. Pure-Rust Computer-Aided Superconducting Circuit Quantization, Hierarchical Diagonalization, 3D FEM Bridge, and Dressed-State Decoherence

Date: 2026-12-01

## Status

Accepted. Extends ADR 11, ADR 26, ADR 33, ADR 56, ADR 103, ADR 104, ADR 105, ADR 106, ADR 118, ADR 120, ADR 127, and ADR 133.

## Context

`nyx` already provides 3D finite-element superconducting circuit characterization (`nyx-dfs` electrostatics with Prager–Synge bounds and London magnetostatics, `nyx-ems` 3D `cavity` `CircuitRom` and `driven` `ImageProm`/`DrivenPortData`, and `nyx-analysis` `epr`, `hamiltonian`, `capacitance_matrix`, `network`, `tls_participation`, and `uq_cqed`). However:

1. Standalone lumped/multi-node superconducting circuit quantization without a 2D/3D FEM mesh was unsupported (`Engine::analyse_with` and `solve_run` unconditionally required a FEM `Mesh` + `SolveResult`).
2. `nyx-analysis::hamiltonian` was restricted to `normal_fock` and 1-level `1D port × linear cavity` `craig_bampton` (`d_tot <= 4096`), missing arbitrary circuit graphs, graph spanning-tree & You–Sauls–Koch irrotational flux allocation, unimodular integer + simultaneous-congruence mode separation, multi-harmonic `JJ<n>` terms, mutual inductance `ML`, multi-level Hierarchical Diagonalization (HD), non-perturbative Löwdin effective-Hamiltonian extraction, dressed-state $T_1/T_\phi/T_2$ decoherence, and direct FEM $(\mathbf{C}, \mathbf{L}/\mathbf{M}, \mathbf{Y}(\omega))$ → circuit netlist synthesis (Chitta et al., *New J. Phys.* 24, 103020, 2022; Rajabzadeh et al., *Quantum* 7, 1118, 2023; Willsch et al., *Nat. Phys.* 20, 815, 2024; Bryon et al., *PRApplied* 19, 034031, 2023; Rymarz & DiVincenzo, *PRX* 13, 021017, 2023).
3. Five concrete defects (`BUG-01..05`) existed in `hamiltonian.rs`, `uq.rs`, `capacitance.rs`, and `network.rs`, alongside greedy bipartite bare-to-dressed state matching (`hamiltonian.rs:237-404`).

## Decision

1. **Preserve the 15-crate `ALLOWED` DAG (ADR 26):** Add zero new workspace crates and keep `femcore` free of circuit-specific code, adding only general `femcore::linalg` primitives (`sens::hungarian_rectangular`, `LinearOperator`-generic `lobpcg`, and `driver::dense::{thin_svd_f64, pinv_f64}`).
2. **Phase 0 bug fixes:** Fix `BUG-01..05`, export `RomPort::dc_shunted` (`nyx-physics::cqed` / `nyx-ems::rom`) to guard open transmons from numerical curl noise while projecting 3D passive/mutual inductance in `craig_bampton`, and upgrade `label_spectrum_bipartite` to `hungarian_rectangular`.
3. **Pure-Rust general circuit quantization (`nyx-physics::circuit` + `nyx-analysis::circuit`):** Implement `CircuitSpec` (nodes, `C`, `L`, multi-harmonic `JJ<n>`, mutual `ML`, loops, `n_g`, irrotational gauge, singular-$\mathbf{C}$ Rymarz–DiVincenzo policy, `SubsystemTree`, `Harmonic` + `SincDvr` + `Charge` bases), 3-stage block-triangular unimodular-congruence transforms (`i128` HNF/SNF + Schur shear + `dense_gen_eigh`), Factorized Operator Monomial IR, dense `faer` `Par::Seq` ($d \le 1024$) + matrix-free shifted preconditioned `lobpcg` over `KronSumOperator` ($d \le 65{,}536$), recursive multi-level HD, non-perturbative Unitary Löwdin effective Hamiltonians, and Hellmann–Feynman + Sum-Over-States 1st/2nd derivatives.
4. **Standalone Engine/Script/MCP surface:** Expose plain-dict commands `circuit_quantize` (`Access::Read`, `<16 KiB` summary + LRU handle), `circuit_sweep` (`JobRunner` + `POLLABLE`), `circuit_inspect` (`Access::Read`), and `circuit_export` (`Access::Expensive`, guarded `"path"` arg).
5. **First-principles 3D FEM bridge & unified decoherence/UQ:** Export passive `ImageProm` `(K_r, C_r, M_r, B_r)` in `nyx-ems::driven`; bridge `dfs` $\mathbf{C}/\mathbf{L}$, `CircuitRom`, and 1-port Lanczos Foster/Cauer `DrivenPortData` into `CircuitSpec`; implement dressed-state $T_1$ (capacitive/3D TLS, inductive/BCS, dual-parity $4\pi$ quasiparticle $\sin(\hat\varphi/2)$, multi-port Purcell $\mathbf{v}_{if}^\dagger \operatorname{Re}[\mathbf{Y}]\mathbf{v}_{if}$, flux/charge bias) + $T_\phi$ + $T_2$ and upgraded `uq_cqed` with ASME V&V 20 Prager–Synge epistemic separation.

## Consequences

* `nyx` supports standalone arbitrary superconducting circuit quantization and 3D-FEM-coupled quantization, effective Hamiltonian extraction, and first-principles coherence/UQ prediction natively in pure Rust with Tier A `0-ULP` determinism and ASME V&V 20 certification.
* Floquet/MIST (`v1.1`), non-reciprocal gyrators & multi-port VF (`v1.2`), and dedicated `app` Analysis GUI panels (`v1.3`) are cleanly staged as post-core extensions.

## Code

* `docs/architecture/CIRCUIT_QUANTIZATION_PLAN_V2_EGM.md`
* *(Populated incrementally across Phases 0–4 in `CODE_TO_ADR.md`.)*

## Contract

* `docs/architecture/contracts/engine_commands.v1.json` (bumped additively per phase)
* `docs/architecture/contracts/script_api.v1.json` (`1.6 -> 1.7` for `POLLABLE` `circuit_sweep`)
* `crates/nyx-physics/tests/contracts.rs` (`physics_api` `1.8 -> 1.9` for additive `RomPort::dc_shunted` and `CircuitSpec`)
