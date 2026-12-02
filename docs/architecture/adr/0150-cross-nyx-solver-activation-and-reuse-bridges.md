# 150. Cross-`nyx` Solver Activation, Deterministic `faer` Linear Algebra, `GCRO-DR`, Adaptive BDF Heat, and Network Analysis Bridges

Date: 2026-12-02

## Status

Accepted. Extends ADR 8, ADR 11, ADR 33, ADR 56, ADR 106, ADR 118, ADR 125, ADR 127, ADR 133, ADR 139, and ADR 149.

## Context

An 8-persona Expert Group Meeting audit across the workspace (`CLASSICS_CROSS_NYX_IDEAS.md`) established four Phase 1 gaps between `femcore::linalg`, the physics crates, and `nyx-analysis`:

1. **`faer_glue` `0-ULP` determinism & un-gated `femcore` solvers:** `thin_svd_c64` and `thin_svd_uv_c64` dispatched multi-threaded `Par::rayon` unconditionally on tall thin $N\times k$ matrices and `generalized_eig_c64` relied on `.generalized_eigen(&fb)` without explicit `Par` control, while `MixedPrecisionLu`, `ksp::gcrodr`, and `ts::bdf` were gated behind `extra-solvers`. `MixedPrecisionLu` was also `!Sync` (via `Cell` counters), kept both `f32`/`c32` and `f64`/`c64` LU factors resident simultaneously on fallback, and used raw preconditioned Richardson iteration without GMRES-IR (`Carson–Higham 2017`) or `ShiftedSolver` / `driver` integration.
2. **Normal-equations squaring & cold sweeps in `ksp::gcrodr` / `ems::driven`:** `ksp::gcrodr::harmonic_ritz_coefficients` solved $\bar{G}^H \bar{G} z = \bar{G}^H \bar{F} z$ via Cholesky (squaring condition number $\kappa \to \kappa^2$), and `nyx-ems::driven` re-solved shifted `ams_fgmres` frequency sweeps cold at every frequency without subspace recycling.
3. **Fixed-step transient heat in `nyx-dfs`:** `Study::HeatTransient` stepped uniformly in time on both linear and nonlinear problems without LTE-controlled adaptive BDF(1–2) step selection or `ts::bdf` reuse.
4. **Duplication & missing network bounds in `nyx-analysis`:** `passivity` (KYP/Youla/Brayton–Moser) and `bode_fano` core bounds lived inside `circuit/` coupled to `CircuitRom`; `network.rs` lacked the Wigner–Smith time-delay operator $\mathbf{Q}_{\text{WS}}(\omega) = +j\,\mathbf{S}^\dagger d\mathbf{S}/d\omega$ (positive `+j` under `nyx`'s $e^{+j\omega t}$ phasor convention) and `DrivenPortData` Bode–Fano integration.

## Decision

1. **`faer_glue` `0-ULP` determinism:** Clamp `thin_svd_c64` and `thin_svd_uv_c64` to `Par::Seq` when `cols <= 128 || n <= PAR_FACTOR_MIN_N`, and replace `.generalized_eigen(&fb)` in `generalized_eig_c64` with explicit `gevd_cplx(..., par)` using `dense_par_dim(n)`.
2. **Surgical `MixedPrecisionLu` & solver un-gating:** Un-gate `femcore::linalg::mixed`, `femcore::linalg::ts::{mod, bdf}`, and `femcore::linalg::ksp::gcrodr` into default builds (keeping experimental `ts::{newmark, rosenbrock}` and `Hodlr` behind `extra-solvers`). Make `MixedPrecisionLu<T>` `Send + Sync` via `RwLock<MixedState<T>>`, `Mutex<MixedStats>`, and `AtomicUsize`, explicitly drop low-precision `Low` before allocating `Exact` on fallback, and upgrade refinement to right-preconditioned Carson–Higham `Gmres` (`gmres_ir_solves`) with `matrix_norm_1` backward-error stopping and cooperative cancellation checks. Wire `DirectSolver::new_mixed`, `eigs_near_mixed`, `ParShiftInvert` over `&(dyn ShiftedSolver<T> + Sync)`, `SparseDrivenSolver::Mixed`, and `"mixed"` in `nyx-ems` `driven`.
3. **QR-fixed `ksp::gcrodr` & monotonic `ems::driven` sweeps:** Replace normal-equations Cholesky in `harmonic_ritz_coefficients` with two-pass MGS thin QR ($\bar{G} = Q_G R_G$) + `generalized_eig_c64`, add `AmsFgmresSolver::solve_many_gcrodr`, and wire monotonic `GCRO-DR(m=30, k=12)` recycling into `nyx-ems::driven` `"ams_fgmres"` sweeps (resetting on $|\Delta\omega/\omega| > 0.15$).
4. **Adaptive BDF(1–2) transient heat in `nyx-dfs`:** Add `time_stepper` (`"fixed"` | `"adaptive"`) on `Problem` (`heat_transient`), dispatching linear heat systems to `femcore::linalg::ts::bdf` and nonlinear radiative/temperature-dependent systems to Richardson BDF1 step-doubling + variable-step BDF2 Milne predictor-corrector LTE control with quadratic interpolation onto requested output instants (across simplex and mixed-cell meshes).
5. **Shared `nyx-analysis` cores & Wigner–Smith delay operator:** Extract generic `crates/nyx-analysis/src/{passivity, bode_fano_core}.rs` with zero `crate::circuit::*` imports (re-exported by `circuit::{kyp, bode_fano, assemble}.rs`) and add `bode_fano_from_driven_port`. Extend `nyx-analysis::network` with opt-in `wigner_smith` ($\mathbf{Q}_{\text{WS}} = +j\,\mathbf{S}^\dagger d\mathbf{S}/d\omega$, analytical $d\mathbf{S}/d\omega$ on `CircuitRom` and 2nd-order non-uniform Lagrange FD on `DrivenPortData`, plus $|\Delta\phi| > \pi/4$ coarse-grid warnings) and `bode_fano`.

## Consequences

* `MixedPrecisionLu`, `GcroDr`, and `ts::bdf` are first-class default solvers with `0-ULP` determinism and cooperative cancellation.
* `nyx-ems::driven` gains `"mixed"` direct LU and recycled `AmsFgmres+GCRO-DR` frequency sweeps, and `nyx-dfs` `heat_transient` gains `"adaptive"` BDF(1–2) time stepping without breaking existing `fixed` workflows or `Study::HeatTransient` callers.
* Multi-port `network` analysis computes strictly positive Wigner–Smith dwell delays under $e^{+j\omega t}$ and Bode–Fano matching feasibility for both `CircuitRom` and `DrivenPortData`, while sharing `passivity` and `bode_fano_core` ahead of Phase 4 macromodel passivity certification.

## Code

* `crates/femcore/src/linalg/{mod.rs, faer_glue.rs, mixed.rs, ams.rs, prom.rs}`
* `crates/femcore/src/linalg/driver/{mod.rs, direct.rs, eigs.rs}`
* `crates/femcore/src/linalg/ksp/{mod.rs, gcrodr.rs}`
* `crates/femcore/src/linalg/ts/{mod.rs, bdf.rs}`
* `crates/femcore/tests/linalg/{determinism.rs, gcrodr.rs, main.rs, mixed.rs}`
* `crates/nyx-ems/src/{driven.rs, lib.rs, problem.rs}`, `crates/nyx-ems/tests/driven_prom.rs`
* `crates/nyx-dfs/src/{heat.rs, lib.rs, problem.rs}`, `crates/nyx-dfs/tests/heat_bdf2_order.rs`
* `crates/nyx-analysis/src/{lib.rs, passivity.rs, bode_fano_core.rs, network.rs}`
* `crates/nyx-analysis/src/circuit/{assemble.rs, bode_fano.rs, kyp.rs}`
* `crates/nyx-engine/src/commands.rs` (`analyse` `network` description & schema)

## Contract

* `docs/architecture/contracts/VERSIONS.md` (`physics_ems` `1.15`, `physics_dfs` `1.10`, `engine_commands` `1.47`)
* `docs/architecture/contracts/physics_ems.v1.json` (`driven` `solver` adds `"mixed"`)
* `docs/architecture/contracts/physics_dfs.v1.json` (`heat_transient` adds `time_stepper` `"fixed"` | `"adaptive"`)
* `docs/architecture/contracts/engine_commands.v1.json`, `docs/api/{README,analyse}.md`, and `website/site-prep/src/api.rs`

## Verification

* `femcore` (`--lib --test linalg --test linalg_contract` and `--features extra-solvers`): `0-ULP` SVD/GEVD determinism across `NYX_THREADS={1,4}`, GMRES-IR convergence at $\kappa \sim 10^{10}$ with `Low` dropped before `Exact`, `GcroDr` QR convergence at $\kappa \sim 10^8$, monotonic `AmsFgmres+GCRO-DR` sweep reduction, and default-tier `ts::bdf` stiff heat test.
* `nyx-ems --test driven_prom`: `"mixed"` LU and `"ams_fgmres"` (`AmsFgmres+GCRO-DR`) agree with direct reference across waveport sweeps (`14/14`).
* `nyx-dfs --test heat_bdf2_order --test fr38_thermal --test vvuq_mms_convergence`: `"adaptive"` linear (simplex + mixed Quad) and nonlinear radiative BDF(1–2) match analytical/reference solutions.
* `nyx-analysis --lib`: `WignerSmithReport` recovers exact $+2.5\text{ ns}$ delay line, Fabry–Pérot peak eigen-delay $4Q/\omega_0$, $|\Delta\phi| > \pi/4$ warning, analytical `CircuitRom` $d\mathbf{S}/d\omega$ (`< 1e-6` vs central FD, `< 1e-12` non-Hermiticity), `DrivenPortData` Bode–Fano load extraction, and extracted `passivity`/`bode_fano_core` suites (`127/127`).
