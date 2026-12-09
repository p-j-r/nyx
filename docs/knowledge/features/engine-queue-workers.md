---
type: reference
status: active
crate: nyx-engine
owned_files:
  - crates/nyx-engine/src/engine.rs
  - crates/nyx-engine/src/commands.rs
  - crates/nyx-engine/src/meshing.rs
  - crates/nyx-engine/src/solve.rs
  - crates/nyx-engine/src/rpc.rs
  - crates/nyx-engine/src/project.rs
  - crates/nyx-engine/src/jobs.rs
  - crates/nyx-engine/src/queue.rs
  - crates/nyx-engine/src/shared_queue.rs
  - crates/nyx-engine/src/worker.rs
  - crates/nyx-engine/src/estimate.rs
  - crates/nyx-engine/src/process.rs
  - crates/nyx-engine/src/sweep.rs
  - crates/nyx-engine/src/qmc.rs
  - crates/nyx-engine/src/reduce
  - crates/nyx-engine/src/convergence
  - crates/nyx-engine/src/validated.rs
  - crates/nyx-engine/src/store_link.rs
do_not_touch:
  - crates/app/src
tests:
  - cargo test --release -p nyx-engine --locked --test contracts --test layering --test worker --test shared_queue --test sweep --test reduce
decisions:
  - ../decisions/0019-versioned-contracts.md
  - ../decisions/0064-blake3-identity.md
  - ../decisions/0084-per-physics-staleness.md
  - ../decisions/0085-non-blocking-jobs.md
  - ../decisions/0086-worker-isolation.md
  - ../decisions/0157-compute-profiles-and-multi-slot-queue.md
---
# Engine, Shared Queue, Sweeps & Workers (`nyx-engine`)

## Entry Points
- Core & catalog: `crates/nyx-engine/src/{engine,commands,meshing,solve,project,commandlist,apiref,validated,provenance,vvuq_report,store_link}.rs`
- Execution & reductions: `crates/nyx-engine/src/{jobs,queue,shared_queue,worker,estimate,process,reuse,sweep,qmc,preview,figure}.rs`, `reduce/`, `convergence/`
- Headless stdio RPC: `crates/nyx-engine/src/rpc.rs` (`nyx-mcp --rpc`, `nyx rpc`; NDJSON JSON-RPC 2.0 + binary array streaming + cooperative cancellation)

## Invariants
- Single command catalog drives GUI, `.nys` scripts, CLI, and `docs/api/`; persisted artifacts obey `format: 1`, `b3:` identity, and per-physics `problem_key` staleness.
- `is_mesh_free_planar_study` (`dfs` `planar_bem`/`planar_stream`, `ems` `planar_ie`) routes `resolve_solve_mesh` through zero-tet `MeshedModel::from_planar_placeholder` (skipping `Mesher::mesh`, `check_and_mixed()`, `snapshot_mixed_mesh`, cold-start admission, and guarding HDF5 snapshot writers on `cells == 0` without polluting `stages`), while `build_solve_ctx_with_project` attaches `Ctx::planar_model` (excluding explicit-`start`/`end` `lumped_branch` gap sheets from PEC `sheet_labels` and setting `generate_box_walls: false` for `ems::planar_ie`).
- `FlatDag` reductions (`BLOCK = 2048`) execute single-pass bit-exactly across thread counts; workers enforce `ChildJob`/`PR_SET_PDEATHSIG` isolation and `solve_history.jsonl` admission estimates.
- `Engine::call` and `sweep_run_qmc` enforce `isolate_locked` boundaries cleanly.
- `project::validate` and `solve_spec_with_inputs_opts` expand wildcard `pml`/`infinite_element` selectors (`*`) prior to selector/spec validation, emit orphan PML warnings, and normalize `add_condition`/`set_study` sugar (`abc`/`open` -> `radiation`, `lumped_port.excitation`, `lumped_element.{R,L,C}`, `driven.freq_grid`).

## Known Limits
- Phases 1–3B-1 eliminate idle queue `order.json`/FFI storms, support `RemoteDone::meshes` for MCP `mesh_by_physics`, stream `canonical_mesh_blake3`, cache effective `Library`, wire `compute_cell_fields` skips, stage worker `results.h5` under `<workspace>/.tmp-jobs/` for O(1) store placement, add DOF-gated (`<= 5_000`) allowlisted local fast-path execution, and isolate `sweep_run_qmc` samples in `nyx-worker`.
- Phase 2 RPC & Worker Pool: `WorkerPool` + `--worker-loop` (`nyx-worker`, `nyx-mcp`, `nyx`) keep loaded base materials, cached `MeshedModel`, Rayon thread pool, and bounded `femcore` symbolic LU/Cholesky caches (`PatternCache`) warm across sequential solves/optimizations while preserving instant tree-kill cancellation and OOM crash respawn (`NYX_WORKER_SANDBOX=1` and `NYX_WORKER_PERSISTENT=0` cleanly fall back to single-shot `--job`); `sensitivity_run` and `optimize_run` run as `JobRunner` heavy-lane jobs with `wait` / `isolate` and worker isolation (`kind: "sensitivity" | "optimize"`).
