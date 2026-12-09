---
type: reference
status: active
crate: nyx-physics
owned_files:
  - crates/nyx-physics/src
do_not_touch:
  - crates/nyx-dfs/src
  - crates/nyx-sms/src
  - crates/nyx-ems/src
tests:
  - cargo test --release -p nyx-physics --locked --test contracts --test validation --test inline_tensor
decisions:
  - ../decisions/0019-versioned-contracts.md
  - ../decisions/0025-physics-trait.md
  - ../decisions/0063-format-and-no-bulk-json.md
---
# Physics Trait, Problem Envelope & Result Model (`nyx-physics`)

## Entry Points
- `crates/nyx-physics/src/{physics,spec,desc,schema,decode,result,validate,registry,cqed,circuit,lumped,sensitivity,frame}.rs`

## Invariants
- Object-safe `Physics` trait, `ProblemSpec` (`format = 1`), `SolveResult` (`solve_result.v2.json`), and JSON Schema generation (`schema.rs`).
- `nyx_physics::lumped` defines `BranchModel`, `LumpedBranch`, `TouchstoneNetwork` (Touchstone v1 `.s1p`/`.s2p` parser + complex-symmetric passivity checks), and `AirbridgeCalibrationParams` / `calibrate_airbridge_pi_network` for stepped-airbridge `PiNetwork` equivalents under $\exp(+i\omega t)$.
- `Ctx::planar_model: Option<Arc<femcore::planar::PlanarModel>>` delivers pre-extracted 2D conformal sheet panels, $M$-layer `LayeredStack` metadata, and PEC enclosure wall panels from `nyx-engine` to planar solvers without requiring a 3D volumetric mesh.
- `check_result_finite` allows lossless `Q = f64::INFINITY` while rejecting `NaN` across fields, cell fields, and cQED metadata.
- `FieldFrame` records coordinate handedness and absorbing domains cleanly for downstream analyses.

## Known Limits
- `validate.rs` / `decode.rs` carry `ems`-specific property allowlists (`cqed.rs` also encodes some structs as `Scalar::Text` JSON until Phase 3B `SolveResult::extensions`).
