---
type: decision
id: "0025"
status: active
owned_files:
  - crates/nyx-physics/src/physics.rs
  - crates/nyx-physics/src/spec.rs
  - crates/nyx-physics/src/registry.rs
  - crates/nyx-engine/Cargo.toml
---
# 0025: `Physics` Trait, `ProblemSpec` Envelope & Three-Letter Crate IDs

## Decision
Each physics module (`dfs`, `sms`, `ems`) is an isolated crate implementing the object-safe `Physics` trait over the serializable `ProblemSpec` (`format = 1`) envelope, wired into `nyx-engine` behind optional Cargo features (`dfs`, `sms`, `ems`).

## Constraints & Rules
- Nothing outside `nyx-engine` and a physics crate itself may name a specific physics crate (enforced by `layering.rs`). Calls from `nyx-engine` to optional physics crates (`analyse.rs`, `optimize.rs`, `amr.rs`) must compile under `--no-default-features --features dfs` (`#[cfg(feature = "ems")]` etc.).
- Kernels specify their study explicitly (`Study::Modes`, `Cavity`, `Driven`, `Fdtd`, etc.) rather than inferring physics from mesh dimension.
- Mesh validation/discretisation across `Physics::{validate_prepared, solve_prepared}` uses `nyx_physics::PreparedMesh` (`Arc<Mesh>`, one-time validation atomics, `Mutex<Weak<MixedDiscretisation>>`) wired via `Ctx::prepared_mesh` / `ensure_prepared` so FEM solves build `MixedDiscretisation` at most once (`<= 1x`) and FDTD/DGTD/EME use `check_geometry_only()` (`0x`).
