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
- Phase 3 is complete: `MixedToSimplexProjector`, `SimplexMesh::from_cells_split*`, `SplitMode`, and `SplitReport` are retired; `nyx-dfs`, `nyx-sms`, `nyx-ems`, `nyx-analysis`, and `h5io` read and write native `CellMesh`/`MixedDiscretisation` directly, while `SimplexMesh::from_cells` / `Mesh::discretise` strictly accept pure `Tri`/`Tet` meshes for simplex-only algorithms (`cdt3d`, `adapt`, `dwr`, `sensitivity`, `eme`, `fdtd`, `nonlinear`, `qnm`, and simplex fast paths).
