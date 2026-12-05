---
type: decision
id: "0128"
status: active
owned_files:
  - crates/femcore/src/mesh/mixed.rs
  - crates/femcore/src/fem_mixed.rs
  - crates/femcore/src/edge_mixed.rs
  - crates/femcore/src/pml.rs
  - docs/knowledge/concepts/native-cellmesh-model.md
---
# 0128: Native `CellMesh`/`MixedDiscretisation`, Curvilinear PML & Open Boundaries

## Decision
Meshes remain natively mixed (`Tri`/`Quad` in 2D; `Tet`/`Prism`/`Hex` in 3D, with 1-based labels) across solvers, analyses, and HDF5 storage via `MixedDiscretisation` — **zero transition pyramids** and no destructive simplex splitting (`Hex -> 6 Tet`). Pure-simplex (`Tri`/`Tet`) meshes run natively on fast zero-overhead simplex paths inside `CellMesh`/`MixedDiscretisation`.

## Constraints & Rules
- Enforce exact discrete de Rham cohomology (`||K G||_inf < 1e-13`), lockstep curvilinear shells, and `Evaluated::validate_pml_ray_invariance`.
- Physical vertex and cell IDs must stay unchanged when structured PML layers are appended.
- In Phase 3, `MixedToSimplexProjector` and public `femcore::mesh::SimplexMesh` are retired once all solvers, `nyx-analysis`, `h5io`, and `app` read native `CellMesh`/`MixedDiscretisation` directly (retaining only private `adapt::work::Work2/Work3`).
