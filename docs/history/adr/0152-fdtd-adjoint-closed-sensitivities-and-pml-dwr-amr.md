# 152. FDTD Two-Pass Adjoint, Closed Sensitivity Gaps, Degenerate Mode Subgradients, and PML-Aware DWR AMR

Date: 2026-12-02

## Status

Accepted. Extends ADR 7, ADR 11, ADR 41, ADR 42, ADR 45, ADR 52, ADR 53, ADR 61, ADR 80, ADR 106, ADR 120, ADR 128, ADR 129, ADR 133, ADR 142, ADR 143, ADR 145, and ADR 151.

## Context

Phase 3 of the Cross-`nyx` Classics plan (`NYX_CLASSICS_CROSS_PLAN_V2_EGM.md`) closes four inverse-design and goal-oriented error estimation gaps across `femcore`, `nyx-physics`, `nyx-dfs`, `nyx-sms`, `nyx-ems`, and `nyx-engine`:

1. **Missing discrete adjoint for linear `Study::Fdtd` and interior-wide CPML arrays:** `nyx-ems::fdtd` lacked a `Physics::sensitivity` implementation, forcing finite-difference gradients over full 2D/3D FDTD runs, while `CpmlState` allocated CPML auxiliary $\psi$ storage across the full grid instead of compact boundary strips.
2. **Breakdown of modal adjoints on degenerate eigenvalue clusters and unimplemented study sensitivities:** Standard biorthogonal derivatives blow up when two or more elastic (`nyx-sms`) or electromagnetic (`nyx-ems`) modes share a repeated or near-degenerate eigenvalue ($\Delta\lambda / |\lambda| \le 10^{-5}$), and `dfs::conduction`, `sms::{piezo, piezo_driven}`, and `ems::{NonlinearDriven, NonlinearModes}` still returned unsupported/missing sensitivity errors.
3. **Lack of goal-oriented Dual-Weighted Residual (DWR) AMR across leaky/open PML models:** Existing residual estimators ignored quantity-of-interest weighting (such as cavity $Q$-factor, anchor loss, or driven $|S_{21}|$) and either skipped PML domains or smeared recovered gradients across material and absorbing-layer discontinuities.

## Decision

1. **Compact `CpmlStrip` storage & two-pass FDTD adjoint (`nyx-ems`):**
   * Introduce `CpmlStrip` (`crates/nyx-ems/src/fdtd/ade_pml.rs`) inside `CpmlState` so CPML auxiliary fields allocate only on active absorbing boundary strips with zero interior allocation.
   * Implement `crates/nyx-ems/src/fdtd/adjoint.rs` (`compute_fdtd_sensitivity`), executing Pass 1 (forward leapfrog Yee with staggered DFT field accumulation over objective frequencies) and Pass 2 (a single time-reversed reciprocal dipole adjoint pass driven by Yee reciprocity), contracting against fixed-grid subpixel tensor and dispersive/geometry variations in $O(N_{\text{param}})$ with `0-ULP` thread determinism.
2. **Seyranian–Lund–Olhoff degenerate eigenvalue cluster subgradients (`femcore`, `nyx-sms`, `nyx-ems`):**
   * Add `detect_degenerate_cluster`, `biorthogonalize_cluster`, `degenerate_eigenvalue_derivative`, `rotated_cluster_cell_derivatives`, and `clarke_subgradient_from_interactions` (`DegenerateSensitivity`) in `femcore::linalg::sens`.
   * Wire degenerate cluster handling into `nyx-sms::sensitivity` and `nyx-ems::sensitivity` so repeated square-cavity/waveguide modes produce smooth minimum/Clarke subgradients matching directional finite differences.
3. **Close remaining physics sensitivity paths (`nyx-dfs`, `nyx-sms`, `nyx-ems`):**
   * Implement discrete adjoint sensitivities for steady DC Joule conduction (`dfs::conduction`), coupled piezoelectric static/eigenfrequency and multi-port driven admittance (`sms::piezo`, `sms::piezo_driven`), and nonlinear Harmonic Balance `ems::NonlinearDriven` and `ems::NonlinearModes` (`eval_chi2_residual_and_jacobian`, `eval_chi3_residual_and_jacobian`).
4. **Complex Zienkiewicz–Zhu SPR & PML-aware DWR AMR (`femcore`, `nyx-physics`, `nyx-sms`, `nyx-ems`, `nyx-engine`):**
   * Add `crates/femcore/src/adapt/dwr.rs` with `recover_spr_complex` and material-group-isolated `recover_spr_complex_with_groups` (`P1`/`P2`, 2D/3D) plus sliver-immune RMS-edge cell sizing, Gershgorin `metric_floor_sizes`, scalar `0.4` isotropic gradation simulation, and per-pass ratio clamping in `dwr_indicator_metrics_2d` / `dwr_indicator_metrics_3d`.
   * Add `CellErrorIndicator` (`nyx-physics::cqed`, validating non-negativity, finite `est_error`, and `pml_share` in $[0, 1]$) and opt-in `adapt_goal: Option<String>` (`"auto"`, `"q_factor"`, `"eigenfrequency"`, `"s21"`, `"compliance"`, `"energy"`, `null`) on `MeshSettings`, `set_mesh`, and `scriptout::mesh_args`.
   * Implement `nyx_sms::dwr::compute_sms_dwr_indicator` (with `sms_spr_cell_groups` isolating PML/inactive domains while grouping shared-constitutive polysilicon bodies) and `femcore::meshing::pml_geom::extract_physical_simplex_2d` so 2D outward structured PML models (`disk` + `post` + `substrate` anchor loss) rebuild structured PML around DWR-adapted physical meshes.
   * Implement `nyx_ems::dwr::{compute_ems_cavity_dwr_indicator, compute_ems_driven_dwr_indicator}` (with `ems_spr_cell_groups`) and wire `solve_ems_driven_with_amr_opts`, `solve_ems_cavity_with_amr`, and `solve_sms_with_amr` in `nyx-engine::amr` / `solve.rs`, stripping `CellErrorIndicator` when `!retain_amr_data`.

## Consequences

* Inverse design via `sensitivity_run` and `optimize_run` now spans `fdtd`, `dfs::conduction`, `sms::{piezo, piezo_driven}`, and `ems::{NonlinearDriven, NonlinearModes}` as well as degenerate symmetric cavities and waveguides.
* Goal-oriented DWR AMR (`adapt_goal`) concentrates elements along physical singularities and absorbing PML wavepaths simultaneously, delivering accurate `est_error` effectivity ratios ($I_{\text{eff}} \approx 1.3$–$1.45$) and large DOF savings on open-boundary resonators and driven 3D structures.

## Code

* `crates/femcore/src/linalg/sens.rs`
* `crates/femcore/src/adapt/{dwr.rs, mod.rs}`
* `crates/femcore/src/meshing/pml_geom.rs`
* `crates/nyx-physics/src/{cqed.rs, lib.rs}`
* `crates/nyx-dfs/src/sensitivity.rs`, `crates/nyx-dfs/tests/conduction_adjoint.rs`
* `crates/nyx-sms/src/{dwr.rs, lib.rs, piezo.rs, piezo_driven.rs, sensitivity.rs}`, `crates/nyx-sms/tests/{degenerate_subgradient.rs, piezo_adjoints.rs}`
* `crates/nyx-ems/src/{dwr.rs, lib.rs, nonlinear.rs, sensitivity.rs}`, `crates/nyx-ems/src/fdtd/{ade_pml.rs, adjoint.rs, mod.rs, stepper.rs, subpixel.rs}`, `crates/nyx-ems/tests/{degenerate_subgradient.rs, fdtd_adjoint.rs, nonlinear_adjoints.rs}`
* `crates/nyx-engine/src/{amr.rs, commands.rs, project.rs, scriptout.rs, solve.rs}`, `crates/nyx-engine/tests/dwr_amr.rs`
* `crates/app/src/app.rs`

## Contract

* `docs/architecture/contracts/VERSIONS.md` (`physics_api` `1.15`, `engine_commands` `1.49`)
* `docs/architecture/contracts/engine_commands.v1.json`, `docs/api/{README,set_mesh}.md`, and `website/site-prep/src/api.rs` (`EXPECTED_CATALOG_HASH`)

## Verification

* `femcore`: `--lib` (`adapt::dwr` SPR zero cross-domain smearing + metric determinism, `linalg::sens` 3/3).
* `nyx-dfs`: `--test conduction_adjoint`.
* `nyx-sms`: `--test degenerate_subgradient --test piezo_adjoints --test piezo_driven --test fr40_sensitivity`.
* `nyx-ems`: `--test fdtd_adjoint --test degenerate_subgradient --test nonlinear_adjoints --test fr40_sensitivity --test fr41_nonlinear --test fr42_fdtd`.
* `nyx-engine` & `nyx-mcp`: `--test dwr_amr` (2D anchor-loss $Q$ ladder $I_{\text{eff}} = 1.30$–$1.45$, $2.66\times$ DOF reduction, 3D `ems::cavity` $Q$ & `ems::driven` $|S_{21}|$ with `pml_share > 0`, `retain_amr_data` stripping, and `NYX_THREADS=1` vs `8` `0-ULP` determinism), `--test vvuq_phase3`, `--test contracts`, `--test api_docs`, `--test layering`, and `site-prep --check`.
