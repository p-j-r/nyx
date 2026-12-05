---
type: reference
status: active
crate: nyx-ems
owned_files:
  - crates/nyx-ems/src/fdtd
  - crates/nyx-ems/src/dgtd.rs
  - crates/nyx-ems/src/dgtd_gpu.rs
  - crates/nyx-ems/src/fdm.rs
do_not_touch:
  - crates/femcore/src/mesh
  - crates/nyx-storage/src
tests:
  - cargo test --release -p nyx-ems --locked --test fr42_fdtd --test fr42_dgtd --test fdtd_adjoint
decisions:
  - ../decisions/0011-two-tier-determinism.md
  - ../decisions/0025-physics-trait.md
---
# EM Time-Domain: Subpixel FDTD & Curved LTS DGTD (`nyx-ems`)

## Entry Points
- FDTD: `crates/nyx-ems/src/fdtd/{mod,stepper,ade_pml,cpml,mode_source,adjoint,gpu}.rs`
- DGTD: `crates/nyx-ems/src/{dgtd,dgtd_gpu,fdm}.rs`

## Invariants
- FDTD uses 64-byte aligned SoA Yee grids with Farjadpour subpixel tensor averaging, FEM-seeded `ModeSource`, and two-pass adjoint gradients.
- DGTD uses SBP + power-of-two RK4 Local Time-Stepping on straight/curved mixed elements with opt-in `wgpu` (`--features gpu`).
- Neither FDTD nor EME needs tetrahedral/triangular FE discretisation (`discretise()`) when dispatching from `nyx-ems::run`.

## Known Limits
- FDTD CPML/PMC currently forces serial slab loops + per-step `Vec` allocs, and DGTD `eval_cell_rhs` allocates per cell; both are Phase 2 fixes.
- `DgtdData` JSON smuggling migrates to typed `SolveResult::extensions` in Phase 3B.
