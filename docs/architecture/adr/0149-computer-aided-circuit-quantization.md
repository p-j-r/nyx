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
* `crates/femcore/src/linalg/sens.rs` (`hungarian_rectangular`), `crates/femcore/src/linalg/lobpcg.rs` (`?Sized` `LinearOperator` + complex `Par::Seq` dotc stability), `crates/femcore/src/linalg/driver/dense.rs` (`thin_svd_f64`, `pinv_f64`)
* `crates/nyx-physics/src/cqed.rs` (`RomPort::dc_shunted`), `crates/nyx-physics/src/circuit.rs` (`CircuitSpec`, `CircuitBranch`, `CircuitBranchKind`, `MutualInductance`, `FluxGrouping`, `SingularPolicy`, `SubsystemTree`, `ExtendedBasis`, `EigensolverKind`, `CircuitBasisConfig`, `validate_circuit_spec`)
* `crates/nyx-ems/src/driven.rs` (`extract_driven_circuit_rom` passive `CircuitRom` emission on `ImageProm` sweeps)
* `crates/nyx-analysis/src/circuit/{integer,graph,transform,basis,ir,kron_op,assemble,hd,effective,foster,fem_bridge,noise,report,mod}.rs`
  * IEEE-754 power-of-2 pre-scaling around `dense_eigh`/`dense_gen_eigh` (`graph.rs`, `transform.rs`, `assemble.rs`, `foster.rs`, `fem_bridge.rs`) for `1e-15 F` / `1e11 Hz` numerical conditioning
  * Hartree self-consistent 1D mean-field bare-mode labeling (`hd.rs`, `effective.rs`) for sheared multi-mode Josephson cosines
  * Multi-port positive-real Foster synthesis (`foster.rs`), `dfs`/`ems` bridge (`fem_bridge.rs`), and dressed-state $T_1/T_\phi/T_2$ noise engine (`noise.rs`) with dual-parity $4\pi$ $\sin(\hat\varphi/2)$ tunneling, Mattis–Bardeen thermal QP loss, and Hallmann–Feynman/SOS $1/f$ curvature
* `crates/nyx-analysis/src/hamiltonian.rs` (`basis = "circuit_hd"`, `BUG-01`/`BUG-02` fixes, Hungarian labeling)
* `crates/nyx-analysis/src/uq.rs` (`basis = "circuit_hd"`, Ambegaokar–Baratoff `R_n_ohm`/`delta_gap_ev` propagation, `correlated_tls` shared interface loss seeds, strict ASME V&V 20 Prager–Synge epistemic separation, `BUG-03` fix)
* `crates/nyx-analysis/src/{capacitance,network,piezo_resonator}.rs` (`BUG-04` and `BUG-05` fixes)
* `crates/nyx-engine/src/{circuit,commands,engine}.rs`, `crates/nyx-script/src/kernel.rs` (`POLLABLE`), `cards/cqed.md`
* `benchmarks/validation/circuit_chitta2022.json`, `crates/nyx-analysis/tests/circuit_vvuq.rs` (ASME V&V 20 strict `AND` gates + Tier A `0-ULP` determinism under `NYX_THREADS={1,4}`, `NYX_FACTOR_THREADS=1`), `tools/vvuq_ci.{sh,ps1}`, `.github/workflows/vvuq-ci.yml`

## Contract

* `docs/architecture/contracts/VERSIONS.md` (`physics_api` `1.10`, `engine_commands` `1.42`, `script_api` `1.7`)
* `docs/architecture/contracts/engine_commands.v1.json` (`circuit_quantize` + `from_fem`, `circuit_sweep`, `circuit_inspect` + `coherence`, `circuit_export`)
* `docs/architecture/contracts/script_api.v1.json` (`1.6 -> 1.7` for `POLLABLE` `circuit_sweep`)
* `crates/nyx-physics/tests/contracts.rs` (`physics_api` `1.8 -> 1.10` for `RomPort::dc_shunted` and `CircuitSpec`)
* `docs/api/circuit_{quantize,sweep,inspect,export}.md`

## Verification

* `nyx-analysis --lib`: Transmon (`< 1e-11` vs Mathieu), Fluxonium (`< 1e-9` HO vs Sinc-DVR), 4-node 0-$\pi$, 5-node 2-level & 3-level HD, 7-node free-mode elimination, Bryon/Riwar–DiVincenzo gauge invariance (`< 1e-12`), Willsch 2024 multi-harmonic JJs (`< 1e-10`), KITE dual-JJ loop, Foster open-port `Z_open` (`< 1e-10`), `circuit_hd` vs `craig_bampton`, dressed-state coherence ($T_1$, sweet-spot $1/f$ $T_\phi$, dual-parity QP), and Ambegaokar–Baratoff + Prager–Synge UQ isolation.
* `nyx-analysis --test circuit_vvuq`: 12/12 strict ASME V&V 20 `AND` & Tier A `0-ULP` bitwise determinism tests pass across repeated runs and subprocesses with `NYX_THREADS=1` vs `NYX_THREADS=4` (`NYX_FACTOR_THREADS=1`).
* `nyx-ems --test driven_prom`: passive `CircuitRom` emission matching `DrivenPortData::z_matrix` to `< 1e-4`.
