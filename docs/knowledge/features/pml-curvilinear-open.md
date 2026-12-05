---
type: reference
status: active
crate: femcore
owned_files:
  - crates/femcore/src/pml.rs
  - crates/femcore/src/fem_mixed.rs
  - crates/femcore/src/edge_mixed.rs
  - crates/femcore/src/farfield.rs
  - crates/femcore/src/meshing/pml_box.rs
  - crates/femcore/src/meshing/pml_cyl.rs
  - crates/femcore/src/meshing/pml_sphere.rs
  - crates/femcore/src/meshing/pml_geom.rs
  - crates/femcore/src/meshing/pml_geom3.rs
do_not_touch:
  - crates/nyx-storage/src
tests:
  - cargo test --release -p femcore --locked --test pml_curvilinear --test contracts
  - cargo test --release -p nyx-ems --locked --test pml_mixed_curvilinear
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0128-native-mixed-pml.md
---
# Structured Curvilinear PML & Open Boundaries

## Entry Points
- Topology extruders: `crates/femcore/src/meshing/{pml_box,pml_cyl,pml_sphere,pml_geom,pml_geom3}.rs`
- Quadrature pullbacks & mixed FEM/Nédélec bases: `crates/femcore/src/{pml,fem_mixed,edge_mixed,farfield}.rs`

## Invariants
- Zero transition pyramids: `Tet <-> Prism` and `Prism <-> Hex` conform node-for-node (`||K G||_inf < 1e-13`).
- Physical vertex and cell numbering is preserved identically under outward PML extrusion.
- Concentric curved PML shells project in lockstep to prevent thin-shell sagitta inversion; `KappaPolynomial` is selected for eigenproblems/`AMS` and `Rational` for direct-solved open problems.

## Known Limits
- Legacy `meshing/pml3.rs` remains test-only until deleted in Phase 3.
