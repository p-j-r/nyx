# 156. Composable Multiphysics, Damping Parity & Thermally Coupled Brillouin Scattering

Date: 2026-12-05

## Status

Accepted. Extends ADR 25, ADR 45, ADR 56, ADR 61, ADR 80, ADR 133, ADR 135, ADR 139, ADR 141, ADR 148, and ADR 152.

## Context

`nyx` v0.5.0 includes optical (`ems`), solid mechanics / viscoelastic (`sms`), diffusive / electrothermal (`dfs`), and optomechanical Brillouin (`nyx-analysis::optomechanics`) solvers, but several gaps prevented seamless multi-physics composition within a single experiment (such as self-heating Stimulated Brillouin Scattering with thermo-optic `dn/dT`, thermo-elastic softening `c_T(T)`, and temperature-dependent viscoelasticity `viscosity_T` / `cryo_qm_floor`):

1. **Coarse physics-level dependency cycles:** `imports()` and `exports()` were declared per physics module rather than per study, creating false cycles (e.g. time-domain `ems::fdtd` against `dfs::heat_stationary`), while `sms` modal exports risked breaking `Engine::default_targets()` or leaking spurious `"heat_source"` links.
2. **Single-source thermal overwriting & shared-mesh cladding leakage:** `dfs::heat_stationary` could not linearly superpose multiple simultaneous heat sources (such as `Q_opt + Q_joule + Q_sbs`), and interpolating core-confined Brillouin phonon heating `Q_sbs` on shared nodal vertices bled ~23% of total heat across high-contrast core/cladding or PML interfaces.
3. **Silent damping/PML/2nd-law hazards:** Uninitialized `eigenvalue` outputs on `sms` PML studies, `viscosity_T_unit` parsing bugs in `femcore::material::coupled`, Voigt index mismatches (`[xy, yz, xz]` vs `[yz, xz, xy]`), and unguarded phonon heating paths threatened thermodynamic energy balance (non-zero heating at zero pump power or lossless acoustics).
4. **Rigid fixed-point loop:** `solve_coupled_models` lacked native `{ems, sms, auxiliary} <-> dfs` Brillouin feedback, mode-overlap tracking across thermal crossings, and a damped Picard fallback when Anderson acceleration stalls.

## Decision

* **Study-scoped port contracts & additive superposition (`nyx-physics`, `nyx-dfs`, `nyx-ems`, `nyx-sms`):**
  * Add `DefaultSolution::{Last, First}`, `CombineOp::{Replace, Sum}`, `Physics::study_imports`, `Physics::study_exports`, `Registry::solve_order_for_studies`, and `Ctx::{input_lists, transferred_input_lists}`.
  * Keep `ems::fdtd` `study_imports` empty; emit conservative axisymmetric `Q_opt` (`W/m^3`) via `compute_2d_axisym_heat_source_{simplex,mixed}` and verify `sheet_2d` thermal sensitivity; restore `"displacement"`/`"strain"` (`DefaultSolution::First`) on `sms::{modes, axisymmetric_eigenfrequency}` while never exporting `"heat_source"`.
  * Transport `"Q_sbs"` via discontinuous cell-scoped `CellField` into `problem.heat_source_cell_nodes` even on shared meshes (`tf.is_same_mesh(mesh)`), and sum multiple simultaneous `heat_source` inputs cleanly.
* **Thermodynamically consistent damping & Brillouin phonon heating (`femcore`, `nyx-sms`, `nyx-analysis`):**
  * Fix `Viscoelastic::read` `viscosity_T_unit` scaling in `femcore`, populate `eigenvalue` in `sms` PML field extraction, and enforce unified `exp(+i\omega t)` sign parity (`C* = C(1 + i\eta_{s,\mathrm{eff}}) + i\omega\eta`, `Im(f) > 0`, `Q > 0`).
  * Implement `optomechanics_with_stokes_meshes_core`, non-PML `MechDissipationData` (`q_visc`, `f_visc`, `t_eff_k`, `n_th_phonons`), `BrillouinHeatingParams`, `BrillouinHeatingField`, `compute_brillouin_phonon_heating`, and `track_mode_index`. Enforce exact `0.0` heating at zero pump/Stokes power or lossless mechanics (no silent `Q_m = 1000` fallback unless overridden via `q_mech_override`), exact Manley-Rowe power balance with pump-depletion cap, anti-Stokes cooling clamped to $n_\mathrm{mech} \ge 0$, and viscoelastic partition weighting `f_visc = clamp(Q_total / Q_visc, 0, 1)` excluding PML cells.
* **Engine orchestration, Voigt parity & additive contracts (`nyx-engine`):**
  * Add `solver_to_textbook_m6` and `populate_optomechanics_options_from_specs` in `crates/nyx-engine/src/analyse.rs`.
  * Add `BrillouinLoopConfig`, `CoupledLoopConfig::{picard_damping, brillouin}`, `set_coupled_loop` catalog support (additive schema updates on `engine_commands.v1.json`, `material_schema.v2.json`, `physics_sms.v1.json`, and `physics_sms_result.v1.json`), generalized `solve_coupled_multi_models`, `track_mode_index`, damped Picard fallback (`coupled_picard_fallback`), and `coupled_brillouin_*` telemetry.
  * Keep 3-letter physics codes (`ems`, `sms`, `dfs`) in `v0.5.x` (deferring multi-instance `ProblemSpec.id` / `Project::couplings` to `v0.6.0`), keep `material_schema.v1.json` / `engine_project.v2.json` unchanged, and make zero edits to the 15 `formal-ci.yml` protected files.

## Consequences

* **What becomes true:**
  * Users can run coupled `ems` + `sms` + `dfs` (including axisymmetric `Q_opt`, electrothermal `conduction` `Q_joule`, graphene `sheet_2d`, temperature-dependent `c_T` / `viscosity_T` / `cryo_qm_floor` / `dn/dT`, and Manley-Rowe-exact `Q_sbs`) seamlessly over shared or independent per-physics meshes via `set_coupled_loop` + `solve_run`.
  * Discontinuous cell-scoped `Q_sbs` eliminates shared-mesh core/cladding leakage, yielding `< 1e-10` integrated power conservation in `dfs::integrate("Q_sbs")`.
* **Deferred scope & non-goals:**
  * Multiple independent instances of the same physics crate (e.g. dual EM pump/Stokes modal instances via `ProblemSpec.id` and `Project::couplings`) remain deferred to `v0.6.0` as documented in `docs/architecture/MULTIPHYSICS_COMPOSABILITY_PLAN_EGM.md`.

## Code

`docs/architecture/MULTIPHYSICS_COMPOSABILITY_PLAN_EGM.md`, `crates/femcore/src/material/{coupled,elastic,mod,schema,spec}.rs`, `crates/femcore/src/transfer.rs`, `crates/femcore/tests/material_contract.rs`, `crates/nyx-physics/src/{decode,desc,physics}.rs`, `crates/nyx-dfs/src/{conduction,heat,lib,problem}.rs`, `crates/nyx-sms/src/{axisym,cross_section,floquet,lib,lrb,piezo_asm,piezo_mat,pml,problem,solid,waveguide}.rs`, `crates/nyx-sms/tests/damping_and_thermal_parity.rs`, `crates/nyx-ems/src/{axisym,bloch,cavity,dgtd,driven,heat_source,ibc,lib,mixed_ops,modes_complex,nonlinear,problem}.rs`, `crates/nyx-ems/tests/multiphysics_wiring.rs`, `crates/nyx-analysis/src/{lib,optomechanics}.rs`, `crates/nyx-analysis/tests/{brillouin_optomechanics,fr39_optomechanics}.rs`, `crates/nyx-engine/src/{amr,analyse,commands,engine,lib,optimize,pml,project,solve}.rs`, `crates/nyx-engine/tests/{brillouin_thermal_coupled,multiphysics_composability}.rs`, `docs/api/{README,set_coupled_loop}.md`, `website/site-prep/src/api.rs`, `website/data/api.json`, `docs/architecture/contracts/{engine_commands.v1.json,material_schema.v2.json,physics_dfs.v1.json,physics_ems.v1.json,physics_sms.v1.json,physics_sms_result.v1.json}`.
