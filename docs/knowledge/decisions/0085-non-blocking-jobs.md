---
type: decision
id: "0085"
status: active
owned_files:
  - crates/nyx-engine/src/jobs.rs
  - crates/nyx-engine/src/preview.rs
  - crates/nyx-engine/src/results_file.rs
  - crates/app/src/feedback.rs
---
# 0085: Asynchronous Non-Blocking Jobs & Pure-Value Edit Preview

## Decision
Every long-running operation (`solve`, `convergence_check`, `sweep_run`, `export_results`, `open_results`, `circuit_sweep`) runs asynchronously as a cancellable job under `JobRunner`, while edit-time feedback (`preview`, consolidating ADR `0092`) is a pure read-only value that never auto-solves or mutates cached results.

## Constraints & Rules
- GUI event loop must stay non-blocking: heavy HDF5 writes run off-thread, idle polling stays throttled, and clean frames perform zero redundant CSG evaluations or undo JSON serializations.
- Background geometry/polarization tasks verify `Arc::ptr_eq` against the current model before publishing preview state.
