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

## Evolution Roadmap (Phase 3)
- Historically, `femcore::mesh::SimplexMesh` and `MixedToSimplexProjector` split `Hex`/`Prism` blocks into `SimplexMesh` (6 Tets per Hex = 60 P2 nodes/Hex). Stage 3A adds `PreparedMesh` + unified `MixedDiscretisation` checking + 3D `active_domains` pre-filtering; Stage 3B/3C retire public `femcore::mesh::SimplexMesh` and `MixedToSimplexProjector` completely (retaining private `adapt::work::Work2/Work3` solely for simplex topological adaptation).
