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
  - cargo test --release -p nyx-engine --locked --test cross_mesh --test dwr_amr --test fr38_coupled_thermal --test fr39_cross_mesh_eoom --test fr40_optimize
decisions:
  - ../decisions/0025-physics-trait.md
  - ../decisions/0128-native-mixed-pml.md
---
# Cross-Mesh Coupling, Adjoint Optimization & Goal-Oriented AMR

## Entry Points
- `crates/femcore/src/{transfer,topology}.rs` · `crates/femcore/src/adapt/{mod,electro,dwr,maxwell,ops,ops3,drive,drive3,work}.rs`
- `crates/nyx-engine/src/{solve,amr,optimize,pml}.rs`

## Invariants
- Cross-mesh transfer filters strictly by canonical `geom` domain names so material jumps are never smeared across interfaces.
- Multi-physics coupling cycles are rejected unless `set_coupled_loop` configures Anderson acceleration explicitly.
- Adjoint sensitivities cover shape (`param_var`), material scalars, EME segment length, and PDE-filtered `topology_density` across L-BFGS / NCG / MMA (with Clarke subgradients on degenerate modes).

## Known Limits
- `analyse.rs:461` / `optimize.rs:418` missing `#[cfg(feature = "ems")]` guards and uncached `TransferIndex` / `active_domains` pre-filtering are fixed in Phases 1–3.
- Private `adapt::work::SimplexMesh<D>` stays internal for topological adaptation even after public `femcore::mesh::SimplexMesh` retires.
