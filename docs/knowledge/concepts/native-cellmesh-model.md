---
type: concept
status: active
owned_files:
  - crates/femcore/src/mesh/cells.rs
  - crates/femcore/src/mesh/mixed.rs
  - crates/femcore/src/mesh/exchange.rs
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0128-native-mixed-pml.md
---
# Native `CellMesh` & `MixedDiscretisation` Model

## Core Representation
- `femcore::mesh::CellMesh<D>` (wrapped in `femcore::mesh::Mesh`) is the canonical exchange mesh across meshing, physics, analysis, and storage.
- Pure-simplex meshes (`Tri` in 2D, `Tet` in 3D) are represented natively inside `CellMesh<D>` / `MixedDiscretisation` with empty non-simplex element lists — zero splitting needed.
- Structured boundary layers (`Quad` in 2D; `Prism` and `Hex` in 3D) conform node-for-node with `Tri`/`Tet` faces using canonical $D_3$/$D_4$ face keys and **zero transition pyramids**.
- Domain and boundary labels are strictly **1-based** everywhere (`0` is invalid/unassigned).
- Curved order-2 edges/faces (`edge_nodes`, `quad_face_nodes`) and Barsoum quarter-point edges (`qp_edges`) live in sparse sorted side tables so straight meshes incur zero extra cost.
- `nyx_physics::PreparedMesh` wraps `Arc<Mesh>` with one-time validation atomics (`validated`, `geometry_validated`) and a weak cached `MixedDiscretisation`, eliminating redundant per-stage rebuilds (`<= 1x` for FEM solves; `0x` for FDTD/DGTD/EME).

## Pure-Simplex vs Native Mixed Boundary (Phase 3 Completed)
- Stage 3A added `PreparedMesh`, unified `MixedDiscretisation` checking, and 3D `active_domains` pre-filtering; Stage 3B migrated all mixed solvers (`nyx-dfs`, `nyx-sms`, `nyx-ems`), `nyx-analysis`, and `h5io` to native `MixedDiscretisation` outputs and retired `MixedToSimplexProjector`.
- Stage 3C retired `SimplexMesh::from_cells_split`, `from_cells_split_with`, `SplitMode`, and `SplitReport`: `SimplexMesh::from_cells` and `Mesh::discretise` strictly validate pure-simplex (`Tri`+2-node facets in 2D, `Tet`+3-node facets in 3D) and refuse `Quad`/`Prism`/`Hex` or `Quad4` facets. `SimplexMesh` (alongside private `adapt::work::Work2/Work3`) is retained strictly for pure-simplex algorithms (`cdt3d`, `adapt`, `dwr`, `sensitivity`, `eme`, `fdtd`, `nonlinear`, `qnm`, and simplex fast paths).
