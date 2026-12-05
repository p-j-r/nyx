---
type: reference
status: active
crate: geom
owned_files:
  - crates/geom/src
  - crates/nyx-engine/src/geomdesc.rs
  - crates/nyx-engine/src/gds.rs
do_not_touch:
  - crates/femcore/src/linalg
  - crates/nyx-storage
tests:
  - cargo test --release -p geom --locked
  - cargo test --release -p nyx-engine --locked --test geomdesc --test import_gds
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0002-named-feature-list.md
  - ../decisions/0003-geom-lean-kernel.md
  - ../decisions/0100-dual-license.md
---
# Geometry Kernel, Selectors, BVH & GDSII (`geom`)

## Entry Points
- `crates/geom/src/{model,eval,arrange,plc3,poly_batch,bvh,expr,predicates,gds,select,labels}.rs`
- `crates/nyx-engine/src/{geomdesc,gds}.rs` (exhaustive `Op` schemas + GDS import bindings)

## Invariants
- Pure Rust, `serde` + optional `rayon` only (`layering.rs`). Dual-licensed (`AGPL-3.0-only OR LicenseRef-nyx-Commercial`).
- Wafer frame (`x` lateral, `+y` propagation, `z` normal), 1-based `LabelMap`, exact projection oracles (`facet_project`, `edge_closest`), 1-DOF endpoint-anchored arc fitting, and bounded binary GDSII parsing (`fuzz_gds` + Kani `K3`).
- `Evaluated::validate_pml_ray_invariance` rejects non-ray-invariant spherical/cylindrical PMLs before meshing.

## Known Limits
- `femcore` currently maintains separate `expr.rs` and BVH/predicate copies scheduled for cleanup/deduplication (`femcore` depends on `geom`).
