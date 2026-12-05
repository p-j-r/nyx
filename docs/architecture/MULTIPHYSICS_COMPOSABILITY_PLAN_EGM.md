# Multiphysics Composability & Thermally Coupled Brillouin Scattering (`EGM` Plan & Design Record)

> Status: Implemented on `v0.5.0` (`feat/composable-multiphysics-brillouin-thermal`, ADR 156)  
> Scope: `femcore`, `nyx-physics`, `nyx-dfs`, `nyx-sms`, `nyx-ems`, `nyx-analysis`, `nyx-engine`, and additive contracts (`engine_commands.v1.json`, `material_schema.v2.json`, `physics_sms.v1.json`, `physics_sms_result.v1.json`).

---

## 1. Core Principles of Composable Multiphysics in `nyx`

To guarantee that optical (`ems`), structural/viscoelastic (`sms`), thermal/conduction (`dfs`), and derived nonlinear/optomechanical analyses compose seamlessly inside a single experiment without silent approximations, energy leaks, or cycle deadlocks, `nyx` enforces seven architectural principles:

1. **Study-Scoped Port Contracts (No Coarse Physics-Level Cycles):**  
   A `Physics` implementation declares `study_imports(study)` and `study_exports(study)` on `FieldLink` (`DefaultSolution::{Last, First}`, `CombineOp::{Replace, Sum}`). Time-domain studies that do not consume continuous steady-state fields (e.g. `ems::fdtd`) declare empty `study_imports`, preventing false dependency cycles with `dfs::heat_stationary`. Conversely, solid mechanics (`sms`) never exports `"heat_source"` directly, while restoring `"displacement"` and `"strain"` (`DefaultSolution::First`) on modal studies so `Engine::default_targets()` continues to include `sms` automatically.

2. **Conservative Multi-Source Heat Superposition (`CombineOp::Sum`):**  
   `dfs::{heat_stationary, heat_transient}` accepts arbitrary additive volumetric heat sources (`ems::Q_opt`, `dfs::Q_joule` from auxiliary `conduction`, Brillouin phonon heating `Q_sbs`, etc.) via `Ctx::{input_lists, transferred_input_lists}`. Cross-mesh sources are conservatively projected (`project_scalar_conservative` + `MassKind::Consistent`) into `heat_source_cell_nodes`; same-mesh sources accumulate into `heat_source_extra` or cell-scoped `heat_source_cell_nodes`. Linear heat conduction obeys exact superposition: $\Delta T(\sum_i Q_i) = \sum_i \Delta T(Q_i)$ to solver tolerance.

3. **Discontinuous Cell-Scoped Interface Fidelity (`Q_sbs`):**  
   When an internal heat source is confined to an optically/mechanically active core surrounded by low-conductivity air cladding or PML (e.g. a suspended silicon nanowire), continuous shared-mesh vertex interpolation leaks heat across material discontinuities. `Q_sbs` is transported as a discontinuous per-cell `CellField` (`heat_source_cell_nodes`) even when `ems`, `sms`, and `dfs` share the exact same mesh, ensuring exact volumetric power conservation ($\int_\Omega Q_\mathrm{SBS}\,dV = P_\mathrm{heat}$) with zero cladding or PML bleed.

4. **Thermodynamic Second-Law & Manley-Rowe Exactness:**  
   Brillouin phonon heating satisfies:
   - **Zero-power / lossless guard:** `P_p <= 0`, `P_s <= 0`, or zero mechanical loss (`Q_total = inf`, no silent `Q_m = 1000` fallback unless `q_mech_override` is explicitly requested) yields exact `0.0` `Q_sbs`, `P_SBS`, and `P_heat`.
   - **Manley-Rowe conversion:** Stokes Brillouin power transfer uses $P_\mathrm{SBS} = (\Omega_m / \omega_s) G_B P_p P_s$ (in `W/m` for 2D waveguides and scaled by $2\pi R_\mathrm{eff}$ in `W` for axisymmetric WGM rings), capped by pump depletion. Anti-Stokes cooling clamps phonon occupation at $n_\mathrm{mech} \ge 0$ via $\hbar \Omega_m \Gamma_B n_\mathrm{th}(T_\mathrm{eff})$.
   - **Viscoelastic partition & PML isolation:** Only physical non-PML domains contribute to internal dissipation (`f_visc = clamp(Q_total / Q_visc, 0, 1)`), separating radiation/PML leakage from bulk phonon thermalization. Thermal occupation $n_\mathrm{th}(T_\mathrm{eff})$ modulates spontaneous telemetry and material curves (`c_T`, `viscosity_T`, `dn/dT`) without violating zero-power equilibrium.

5. **Single-Source-of-Truth Sign & Voigt Conventions:**  
   All frequency-domain kernels share `exp(+i * omega * t)` time-harmonic and `exp(-i * q * y)` / `exp(-i * m * theta)` propagation conventions:
   - Passive mechanical stiffness/damping: $C^* = C(1 + i\,\eta_{s,\mathrm{eff}}) + i\,\omega\,\eta$ (**positive** imaginary part).
   - Passive dielectric permittivity: $\varepsilon = \varepsilon' - i\,\varepsilon''$ (**negative** imaginary part).
   - Complex coordinate-stretched PML: $s = \kappa - i\,\psi$.
   - Damped eigenfrequencies: $\operatorname{Im}(f) > 0$ with $Q = \operatorname{Re}(f)/(2\operatorname{Im}(f)) > 0$.  
   Solver Voigt ordering `(xx, yy, zz, xy, yz, xz)` from `stiffness_global` / `isotropic_stiffness` is explicitly permuted via `solver_to_textbook_m6` before entering textbook Voigt `(xx, yy, zz, yz, xz, xy)` optomechanics/viscosity tensors (`rotate_m6_textbook`).

6. **Mode-Tracked Fixed-Point Acceleration with Damped Picard Resilience:**  
   Multi-physics fixed-point loops (`solve_coupled_multi_models` via Anderson acceleration) support `track_mode_index` to prevent mode-hop divergence across thermal eigenfrequency crossings, and fall back gracefully to damped Picard relaxation (`depth: 0, beta = picard_damping.unwrap_or(0.5)`) if Anderson stalls, exposing `coupled_picard_fallback` telemetry.

7. **Strict Contract, Layering & Formal-CI Isolation:**  
   New fields use additive `#[serde(default, skip_serializing_if = ...)]` so frozen schemas (`material_schema.v1.json`, `material_kitchen_sink*.v1.json`, `engine_project.v2.json`), public kernel stage APIs, and the 15 `formal-ci.yml` protected files remain completely untouched.

---

## 2. EGM Review Summary & Resolved Design Decisions (`D1`–`D8`)

Before implementation, six EGM specialist perspectives audited the architecture (`egm-zoom-out`, `egm-design`, `egm-codebase-details`, `egm-structural`, `egm-implementation-readiness`, and `egm-inventive-catalyst` TRIZ):

- **`egm-inventive-catalyst` (TRIZ Contradiction Resolution):**  
  Resolved the continuity-vs-discontinuity contradiction on shared meshes (nodal interpolation corrupts `Core/Air` heat boundaries while forcing remeshing breaks shared-mesh efficiency) by carrying `"Q_sbs"` as a cell-scoped discontinuous P1/P2 `CellField` into `problem.heat_source_cell_nodes` even when `tf.is_same_mesh(mesh)` is true. Resolved the thermo-optic mode-crossing instability via overlap-weighted `track_mode_index` + Anderson-to-Picard damped fallback.
- **`egm-design` & `egm-codebase-details`:**  
  Caught Voigt permutation mismatches (`[xy, yz, xz]` vs `[yz, xz, xy]`), missing `Viscoelastic::read` `viscosity_T_unit` parsing, unpopulated `eigenvalue` in `sms` PML solves, silent `Q_m = 1000` fallback hazards, and missing thermo-optic/thermo-elastic material curve wiring inside post-solve `optomechanics` analysis.
- **`egm-zoom-out` & `egm-structural`:**  
  Scoped `v0.5.0` to minimal additive changes (`D1`–`D8`) rather than breaking the 3-letter physics ID invariant across contracts and layering tests.

### Resolved Design Decisions

| ID | Decision | Rationale |
|---|---|---|
| **D1** | Keep 3-letter physics codes (`dfs`, `ems`, `sms`) in `v0.5.x`; defer `ProblemSpec.id` / `Project::couplings` to `v0.6.0`. | Preserves `engine_project.v2.json`, existing command contracts, and `layering.rs` guarantees without breaking changes. |
| **D2** | Generalize `solve_coupled_models` / `run_chain_core` to `{ems, sms, auxiliary} <-> dfs::heat_stationary` + optional `BrillouinLoopConfig` + `track_mode_index` + damped Picard fallback. | Zero behavior change when `brillouin` is `None` (`fr38_coupled_thermal`, `phase1_integration`, `vvuq_phase4_materials` unchanged). |
| **D3** | Exact 2nd-law + Manley-Rowe Brillouin phonon heating (`Q_sbs = 0` when lossless or zero power; `f_visc = clamp(Q_total / Q_visc, 0, 1)`; physical non-PML cells only). | Prevents unphysical perpetual self-heating, PML self-absorption inflation, and silent `Q_m` fabrication. |
| **D4** | Enforce `e^{+i\omega t}`, `C* = C(1 + i\eta_{s,\mathrm{eff}}) + i\omega\eta`, `\varepsilon = \varepsilon' - i\varepsilon''`, `s = \kappa - i\psi`, `Im(f) > 0`. | Aligns `nyx-sms`, `nyx-ems`, and `nyx-analysis` across all 2D, axisymmetric, Floquet, and PML studies. |
| **D5** | Study-aware `study_imports`/`study_exports`; never export `"heat_source"` on `Sms`; restore `"displacement"`/`"strain"` (`DefaultSolution::First`) on `sms::{modes, axisymmetric_eigenfrequency}`. | Eliminates false `fdtd`/`dfs` cycles while keeping `Engine::default_targets()` auto-selecting `sms` in Brillouin projects. |
| **D6** | Add `DefaultSolution::{Last, First}` and `CombineOp::{Replace, Sum}` to `FieldLink`. | Makes multi-source summation and eigenmode selection declarative and inspectable. |
| **D7** | Keep `material_schema.v1.json`, `material_kitchen_sink*.v1.json`, and `engine_project.v2.json` byte-for-byte unchanged; gate new fields with `#[serde(default, skip_serializing_if = ...)]`. | Zero regression risk for serialized user projects and contract fixtures. |
| **D8** | Preserve public kernel stage APIs and make zero edits to the 15 `formal-ci.yml` protected files. | Keeps Tier 1–3 Rust CI and AlphaProof Lean 4 verification completely decoupled. |

---

## 3. Summary of Implemented Changes

- **`nyx-physics` (`crates/nyx-physics/src/{physics,desc,decode}.rs`):** Added `DefaultSolution`, `CombineOp`, `Physics::study_imports`, `Physics::study_exports`, `Registry::solve_order_for_studies`, and `Ctx::{input_lists, transferred_input_lists}`.
- **`femcore` (`crates/femcore/src/{material/{coupled,elastic,mod,schema,spec},transfer}.rs`):** Extended material schemas (`c_T`, `loss_factor`, `cryo_qm_floor`, `viscosity_T`, `viscosity_T_unit`), fixed `Viscoelastic::read` `viscosity_T_unit` parsing so temperature-dependent viscosity tables scale properly, and verified with `crates/femcore/tests/material_contract.rs`.
- **`nyx-sms` (`crates/nyx-sms/src/{lib,solid,problem,axisym,cross_section,floquet,lrb,piezo_asm,piezo_mat,pml,waveguide}.rs`):** Cleaned dead wrappers; populated complex `eigenvalue` in `pml_fields` and `pml_fields_mixed`; enabled same-mesh `temperature` field transfer in `apply_transferred_inputs_sms`; restored `displacement`/`strain` (`First`) exports without `heat_source`; regenerated `material_schema.v2.json`, `physics_sms.v1.json`, `physics_sms_result.v1.json`; verified with `crates/nyx-sms/tests/damping_and_thermal_parity.rs`.
- **`nyx-ems` (`crates/nyx-ems/src/{lib,heat_source,problem,axisym,bloch,cavity,dgtd,driven,ibc,mixed_ops,modes_complex,nonlinear}.rs`):** Emitted study-scoped `study_imports`/`study_exports` (`fdtd` empty imports); added `compute_2d_axisym_heat_source_{simplex,mixed}` and `axisym_finalize_heat_source` for `Q_opt`; verified `sheet_2d` thermal sensitivity and conservative axisymmetric `Q_opt` in `crates/nyx-ems/tests/multiphysics_wiring.rs`.
- **`nyx-dfs` (`crates/nyx-dfs/src/{lib,heat,conduction,problem}.rs`):** Extended `apply_transferred_inputs_dfs` for multi-source additive `heat_source` accumulation and cell-scoped `CellField` prolongation of `"Q_sbs"` into `heat_source_cell_nodes` even on shared meshes.
- **`nyx-analysis` (`crates/nyx-analysis/src/{lib,optomechanics}.rs`):** Implemented non-PML physical domain strain/viscous dissipation extraction (`MechDissipationData`, `q_visc`, `f_visc`, `t_eff_k`, `n_th_phonons`), `BrillouinHeatingParams`, `BrillouinHeatingField` (`q_sbs_p1`, `q_sbs_cell_p1`, `prolongate_to_order`, `prolongate_cell_to_order`), `compute_brillouin_phonon_heating`, and `track_mode_index`.
- **`nyx-engine` (`crates/nyx-engine/src/{amr,analyse,commands,engine,lib,optimize,pml,project,solve}.rs`):**
  - Added `solver_to_textbook_m6` and `populate_optomechanics_options_from_specs` in `analyse.rs`.
  - Added `BrillouinLoopConfig`, validation helpers, `CoupledLoopConfig::{picard_damping, brillouin}`, `set_coupled_loop` command support, and regenerated `engine_commands.v1.json`.
  - Generalized `solve.rs` (`coupled_plan`, `solve_coupled_multi_models`, `run_chain_core`, Brillouin `Q_sbs` routing, damped Picard fallback, and `coupled_brillouin_*` telemetry).
  - Verified end-to-end with `crates/nyx-engine/tests/brillouin_thermal_coupled.rs` and `crates/nyx-engine/tests/multiphysics_composability.rs`.

---

## 4. `v0.6.0` Roadmap: Multi-Instance `ProblemSpec.id` & `Project::couplings`

In `v0.5.x`, each physics crate is keyed by its 3-letter `physics` code (`"ems"`, `"sms"`, `"dfs"`), requiring auxiliary passes (e.g., `dfs::conduction` + `dfs::heat_stationary`) to live in `CoupledLoopConfig.auxiliary`. For `v0.6.0`, the planned next evolution removes that restriction:

1. **Instance Identifiers (`ProblemSpec.id: Option<String>`):** Allow multiple independent instances of the same physics module in `Project::physics` (e.g., `"heater_conduction"` and `"lattice_heat"`, or `"pump_ems"` and `"stokes_ems"`), defaulting to `spec.physics` when `None` for backwards compatibility with `engine_project.v2.json`.
2. **Explicit Coupling Graph (`Project::couplings: Vec<CouplingEdge>`):** Replace implicit role-only matching when desired with explicit directed edges `(from_instance, export_field, combine_op) -> (to_instance, import_role, scale)` validated against `study_exports` / `study_imports`.
3. **General Fixed-Point Blocks:** Automatically partition any Strongly Connected Component (SCC) of the instance graph into an Anderson / damped-Picard block while executing upstream/downstream DAG nodes once in topological order.
