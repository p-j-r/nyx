# 151. Shared `HMatrix2d` BEM/Magneto, Mandelshtam–Taylor FDM, Prestressed Modal, and Phononics Guide Card

Date: 2026-12-02

## Status

Accepted. Extends ADR 12, ADR 41, ADR 42, ADR 45, ADR 94, ADR 103, ADR 113, ADR 115, ADR 128, ADR 133, ADR 144, ADR 145, and ADR 150.

## Context

Phase 2 of the Cross-`nyx` Classics plan (`NYX_CLASSICS_CROSS_PLAN_V2_EGM.md`) addresses four algorithmic, physics, and usability gaps across `femcore`, `nyx-dfs`, `nyx-ems`, `nyx-sms`, and `nyx-engine`:

1. **$O(N^2)$ dense bottleneck in 2D planar capacitance BEM & thin-sheet magnetostatics:** `femcore::linalg::lowrank` gated `aca_partial` behind `extra-solvers`, and both `nyx-dfs::planar_bem` ($N$ panels) and `nyx-dfs::magneto::solve_planar_stream` ($N_{\text{free}}$ Biot–Savart stream-function DOFs) allocated dense $O(N^2)$ matrices and called full dense eigendecomposition (`dense_eigh`), blowing up memory and runtime above ~512 unknowns; meanwhile `nyx-dfs::magneto` mislabeled 2D `cross_section` per-unit-length inductance as `"(H)"` instead of `"(H/m)"`.
2. **Rayleigh resolution limit on short ringdowns in time-domain EM:** `nyx-ems::fdtd` only exposed `find_resonances_prony`, with no band-limited Filter Diagonalization Method (Mandelshtam & Taylor, 1997) option to resolve closely spaced high-$Q$ modes below the FFT Rayleigh limit $1/T$ in `fdtd` and `dgtd`.
3. **Lack of geometric stiffness / stress stiffening and Euler buckling in solid eigenfrequency solves:** `MaterialSpec::residual_stress` existed in `femcore::material::spec` but was not plumbed through `Anisotropy` / `TensorKind` / `decode` into `nyx-sms`, and `Study::Eigenfrequency` lacked linearized prestressed modal analysis $(K + K_\sigma)\phi = \omega^2 M\phi$.
4. **Prompt-budget pressure on `nyx-instructions.md` and missing phononics/MEMS guidance:** `crates/nyx-engine/cards/nyx-instructions.md` sat near the `< 3600` LF-byte card limit while `sms`/`dfs` workflows lacked a dedicated guide card.

## Decision

1. **Shared `HMatrix2d` & `faer` dense Cholesky (`femcore`, `nyx-dfs`):**
   * Un-gate `aca_partial` and `norm2` in `femcore::linalg::lowrank` into the default build with `progress::is_cancelled()` checks.
   * Add clean-room `femcore::linalg::hmat2d` providing `dense_cholesky_solve_many` (`faer` Cholesky with exact power-of-2 symmetric equilibration) and symmetric strong-admissibility 2D hierarchical matrices (`HMatrix2d`, upper-triangle block storage applying both $B x_\sigma \to y_\tau$ and $B^T x_\tau \to y_\sigma$ for exact `0-ULP` floating-point symmetry and deterministic `chunk_map` assembly) coupled with `ksp::Cg` + `DiagPreconditioner`.
   * Switch `nyx-dfs::planar_bem` (`DENSE_CHOLESKY_MAX_N = 512`) and factored `nyx-dfs::magneto::solve_planar_stream` ($K_{\text{kin}} + G_x^T V G_x + G_y^T V G_y$ with `PLANAR_STREAM_HMAT_THRESHOLD = 512`, avoiding $O(N^2)$ dense allocation) to `dense_cholesky_solve_many` / `HMatrix2d` + `Cg`, and fix `cross_section` inductance units to `"(H/m)"`.
2. **Clean-room Mandelshtam–Taylor FDM (`nyx-ems`):**
   * Add `crates/nyx-ems/src/fdm.rs` (`find_resonances_fdm`) building band-limited complex-symmetric Fourier-Krylov pencils $(U^{(1)}, U^{(0)})$ regularized via deterministic `femcore::linalg::faer_glue::{thin_svd_uv_c64, generalized_eig_c64}` (`Par::Seq` on small dense blocks) and Householder Vandermonde least squares to reject spurious poles.
   * Wire opt-in `resonance_finder: Option<String>` (`None` / `"prony"` default, `"fdm"` opt-in) on `FdtdMonitorSpec::FieldTimeMonitor` across CPU & GPU paths, plus `resonances` and `DgtdTimeSeries::extract_resonances_fdm`.
3. **Linearized prestressed modal analysis (`femcore`, `nyx-physics`, `nyx-sms`):**
   * Plumb `residual_stress` through `Anisotropy`, `MaterialSpec::anisotropy`, `TensorKind::ResidualStress`, and `nyx_physics::decode`.
   * Add `ParamDesc::boolean("prestress", ..., false)` on `sms::eigenfrequency` and `PropDesc::tensor("residual_stress")`, keeping `Study::Eigenfrequency { n_modes, f_search }` unchanged via `Problem::prestress` (allowing boundary loads and non-zero static displacements when `prestress = true`).
   * Assemble geometric stiffness $K_\sigma = \operatorname{block\_diag}(\int (\nabla N_a)^T \boldsymbol{\sigma}_0 \nabla N_b\, h\, d\Omega)$ across simplex and mixed meshes using per-QP total equilibrium stress $\boldsymbol{\sigma}_0 = \mathbf{C}(\boldsymbol{\varepsilon}(u_0) - \boldsymbol{\varepsilon}_{\text{th}}) + \boldsymbol{\sigma}_{\text{res}}$ (with initial-stress RHS $-\int B^T \boldsymbol{\sigma}_{\text{res}}\, h\, d\Omega$), solve $(K + K_\sigma)\phi = \omega^2 M\phi$ via `eigs_sym_indefinite`, and surface `"max prestress von Mises (Pa)"`, `"buckled_modes"`, and `"prestressed_buckling"` warnings on $\lambda \le 0$ without producing `NaN`.
4. **Compact router & `phononics-mems` guide card (`nyx-engine`, `nyx-mcp`):**
   * Trim `crates/nyx-engine/cards/nyx-instructions.md` cleanly below 3600 LF bytes as a compact workflow router and add `crates/nyx-engine/cards/phononics-mems.md` registered in `guide.rs`, `commands::get_guide`, and `nyx-mcp`'s `api` tool.

## Consequences

* Large 2D planar capacitance BEM and Biot–Savart superconducting thin-sheet problems scale near-linearly with `HMatrix2d` + `Cg` while small systems use `faer` Cholesky.
* Time-domain electromagnetic monitors can resolve sub-Rayleigh closely spaced high-$Q$ modes bit-deterministically using `fdm`.
* Structural resonators, membranes, and thermal-stressed waveguides support tension stiffening and compressive buckling detection through `prestress` + `residual_stress`.
* Agents receive concise Phononics/MEMS/Piezoelectric/Thermal workflows via `get_guide` / `api` topic `"phononics-mems"` without bloating `nyx-instructions`.

## Code

* `crates/femcore/src/linalg/{faer_glue.rs, hmat2d.rs, lowrank.rs, mod.rs}`
* `crates/femcore/src/{props.rs, material/mod.rs, material/spec.rs}`
* `crates/nyx-physics/src/decode.rs`
* `crates/nyx-dfs/src/{magneto.rs, planar_bem.rs}`, `crates/nyx-dfs/tests/vvuq_solver_diagnostics.rs`
* `crates/nyx-ems/src/{fdm.rs, lib.rs, dgtd.rs}`, `crates/nyx-ems/src/fdtd/{mod.rs, gpu.rs, sources_monitors.rs}`, `crates/nyx-ems/tests/{fr42_fdtd.rs, fr43_td_gpu.rs}`
* `crates/nyx-sms/src/{lib.rs, problem.rs, piezo.rs, solid.rs}`, `crates/nyx-sms/tests/prestressed_modal.rs`
* `crates/nyx-engine/cards/{nyx-instructions.md, phononics-mems.md}`, `crates/nyx-engine/src/{guide.rs, commands.rs}`
* `crates/nyx-mcp/src/lib.rs`

## Contract

* `docs/architecture/contracts/VERSIONS.md` (`physics_sms`, `engine_commands`, and `mcp_tools` updated if drifted)
* `docs/architecture/contracts/{physics_sms.v1.json, engine_commands.v1.json, mcp_tools.v3.json}`
* `docs/api/` and `website/site-prep/src/api.rs` (`EXPECTED_CATALOG_HASH`)

## Verification

* `femcore`: `hmat2d` unit test (`N=256` `< 1e-6`, `N=1024` `< 50%` storage, `0-ULP` parallel determinism) and `--features extra-solvers --lib`.
* `nyx-dfs`: `--lib` (`planar_bem` `HMatrix2d` vs Cholesky `< 1e-6`, factored `planar_stream` `< 1e-6`, `cross_section` `(H/m)`) and full `nyx-dfs` VVUQ/contract suites.
* `nyx-ems`: `fdm::tests` resolves $10.00\text{ GHz} / 10.02\text{ GHz}$ ($Q = 5000, 3000$) doublet on $T = 25\text{ ns}$ sub-Rayleigh trace (`< 0.5%` $f_0$, `< 2%` $Q$, `0-ULP` deterministic), plus `fr42_fdtd`, `fr42_dgtd`, `contracts`.
* `nyx-sms`: `prestressed_modal` Green–Lagrange FD tangent `< 1e-7`, clamped beam frequency shift `< 0.5%` (simplex + mixed `Quad`), Euler buckling detection, and 3D tension stiffening.
* `nyx-engine` & `nyx-mcp`: `guide::tests` (`< 3600` LF bytes), `contracts`, `api_docs`, `layering`, `site-prep --check`.
