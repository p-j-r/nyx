---
type: reference
status: active
crate: femcore
owned_files:
  - crates/femcore/src/meshing
  - crates/femcore/src/mesh
  - crates/femcore/src/planar
  - crates/femcore/src/fem.rs
do_not_touch:
  - crates/geom/src
  - crates/nyx-dfs/src
tests:
  - cargo test --release -p femcore --locked --test contracts --test option15_joint_acceptance
  - cargo test --release -p femcore --locked --features testkit --test meshing --test periodic_mesh3d --test sheet_mesh3d --test curved --test singularity_qp
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0054-mesh-request-contract.md
  - ../decisions/0128-native-mixed-pml.md
---
# Meshing & Native Mesh Representation (`cdt3d`, `mesher3d`, `sheet3d`)

## Entry Points
- `crates/femcore/src/meshing/{mod,request,geomdrive,geomdrive3,mesher,mesher3d,cdt3d,adapt3d,curve3,singularity,physics_size,refine3d}.rs`
- `crates/femcore/src/meshing/sheet3d/mod.rs` · `crates/femcore/src/mesh/{cells,mixed,exchange,mod}.rs` · `crates/femcore/src/planar/{mod,stack,wilton,model}.rs`

## Invariants
- Canonical exchange mesh: `femcore::mesh::Mesh` (`CellMesh<D>`, 1-based domain & boundary labels, sparse `edge_nodes` / `quad_face_nodes` / `qp_edges`).
- `femcore::planar::{PlanarModel, LayeredStack, StaticGreenTable, wilton}` builds mesh-free 2D conformal overlay sheet triangulations (`build_sized_overlay_mesh_2d`), generalized $M$-layer static Green's tables, and coarse PEC enclosure wall panels directly from `Evaluated` + `LabelMap` without generating 3D tetrahedra (`PlanarBuildError::Unsupported` on `thickness > 0`, `etch_depth > 0`, non-prismatic, or non-coplanar sheets).
- `mesh_request_native_active` / `mesh_for_sizing_native_with_active` pre-filter inactive 3D domains before volumetric meshing (`skip` mask) and omit `WorkMesh`/`TaggedTopo3` construction under `Mesher::Simple`.
- `pml_box` provides structured 3D Cartesian PML sweeps directly over native `CellMesh<3>` (legacy `pml3.rs` wrapper retired in Stage 3A).
- Curved non-QP tets pass 20-coeff Bernstein scaled-Jacobian certification (`> 0.10`); QP elements pass interior Q8 positivity (`> 0`).
- `strict_mesh` defaults to `true`; `max_cells` and `z_coarsen` cap runaway allocations cleanly.
- Pure-prismatic `LayerStack` models the lattice mesher cannot fit exactly (`stack_fits_lattice_exactly`), with enclosed void holes in the active layer union (`n_bnd_comps > n_cell_comps`, excluding filled solid inclusions) or with z-sandwiched cavities route through conformal `sheet3d` instead of `mesher3d`, also when the cell repeats in the plane of a Z stack. A periodic stack that only a thin slab or a size rule sends to `sheet3d` goes there when it has a curved wall.
- `collect_3d_mesh_audit_warnings` allows a straight mesh 1.5 times the volume its chords cut off the curved faces (`Σ area/R · h²/8`, at most 8 %) before it reports a meshed volume that differs from the CAD volume.
- Coupled periodic-orbit surface recovery in `cdt3d` (`crates/femcore/src/meshing/cdt3d/periodic.rs`) partitions periodic face orbits congruently and synchronizes Steiner splits across 1D, 2D rectangular/oblique/hexagonal, and 3D Bravais lattices (locking periodic patches/creases through Stage 5b `sliver.rs`, `adapt3d`, and `curve3`); lateral-periodic `sheet3d` models synchronize 2D overlay chains via `synchronize_periodic_chains_2d` and preserve periodic vertical wall diagonals under `z_coarsen`.

## Known Limits
- Public `femcore::mesh::SimplexMesh` legacy bridge is slated for retirement in Phase 3 (keeping internal `adapt::work::Work2/Work3`).
