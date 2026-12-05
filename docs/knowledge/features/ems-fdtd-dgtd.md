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
- FDTD uses 64-byte aligned SoA Yee grids with Farjadpour subpixel tensor averaging, FEM-seeded `ModeSource`, parallel disjoint `CpmlXSliceMut` CPML/PMC `x`-slab stepping, preallocated `FdtdStepScratch` and monitor step buffers (zero per-step heap allocations), and two-pass adjoint gradients.
- DGTD uses SBP + power-of-two RK4 Local Time-Stepping on straight/curved mixed elements with stack/TLS `eval_cell_rhs` scratch, `Bvh3` cell location, CSR cell-bucketed dipoles, opt-in volumetric DFT (`record_volume_dft`), and opt-in `wgpu` (`--features gpu`).
- Neither FDTD nor EME needs tetrahedral/triangular FE discretisation (`discretise()`) when dispatching from `nyx-ems::run`.

## Known Limits
- `DgtdData` now travels via typed POD `SolveResult::extensions.dgtd` (v2.3) and both `FdtdAssembly` and `DgtdAssembly` skip `CellFields` assembly when `Ctx::compute_cell_fields` is false; Stage 3B-2 completes end-to-end native mixed `CellMesh` support without `SimplexMesh`.
