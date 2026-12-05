---
type: reference
status: active
crate: nyx-engine
owned_files:
  - crates/femcore/src/adapt
  - crates/femcore/src/transfer.rs
  - crates/femcore/src/topology.rs
  - crates/nyx-engine/src/solve.rs
  - crates/nyx-engine/src/amr.rs
  - crates/nyx-engine/src/optimize.rs
  - crates/nyx-engine/src/pml.rs
do_not_touch:
  - crates/geom/src
tests:
  - cargo test --profile ci -p nyx-engine --locked --test it -- cross_mesh:: dwr_amr:: fr38_coupled_thermal:: fr39_cross_mesh_eoom:: fr40_optimize:: multiphysics_composability:: brillouin_thermal_coupled::
decisions:
  - ../decisions/0025-physics-trait.md
  - ../decisions/0128-native-mixed-pml.md
---
# Cross-Mesh Coupling, Adjoint Optimization & Goal-Oriented AMR

## Entry Points
- `crates/femcore/src/{transfer,topology}.rs` · `crates/femcore/src/adapt/{mod,electro,dwr,maxwell,ops,ops3,drive,drive3,work}.rs`
- `crates/nyx-engine/src/{solve,amr,optimize,pml}.rs`

## Invariants
- Cross-mesh transfer filters strictly by canonical `geom` domain names so material jumps are never smeared across interfaces; discontinuous cell-scoped `Q_sbs` transfers via `heat_source_cell_nodes` even on shared meshes to eliminate cladding/PML leakage.
- Multi-physics coupling uses study-scoped `study_imports`/`study_exports` (`spec_exports`), `DefaultSolution::{First, Last}`, standalone upstream seed collection, and `CombineOp::Sum` (`Q_opt + Q_joule + Q_sbs` superposition); cycles require `set_coupled_loop` (`BrillouinLoopConfig`, damped Picard fallback, `track_mode_index`).
- `exp(+i*omega*t)` damping parity holds across `femcore`, `nyx-sms` (`loss_factor`, `cryo_qm_floor`, `viscosity_T`, `c_T`), and `nyx-analysis` (`compute_brillouin_phonon_heating` 2nd-law zero at zero power/lossless, Manley-Rowe conservation, non-PML `f_visc`).
- Native mixed-cell DWR AMR (`compute_sms_dwr_indicator_mixed`, `recover_spr_complex_with_groups_mixed`, `extract_physical_simplex_2d_from_mixed`) avoids splitting structured PML quads.
- Adjoint sensitivities cover shape (`param_var`), material scalars, EME segment length, and PDE-filtered `topology_density` across L-BFGS / NCG / MMA (with Clarke subgradients on degenerate modes, `weighted_sum` / `smooth_min` composite objectives, and `fd_check`).

## Known Limits
- `analyse.rs:461` / `optimize.rs:418` missing `#[cfg(feature = "ems")]` guards and uncached `TransferIndex` / `active_domains` pre-filtering are fixed in Phases 1–3.
- Private `adapt::work::SimplexMesh<D>` stays internal for topological adaptation even after public `femcore::mesh::SimplexMesh` retires.
