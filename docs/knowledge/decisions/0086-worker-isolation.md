---
type: decision
id: "0086"
status: active
owned_files:
  - crates/nyx-engine/src/worker.rs
  - crates/nyx-engine/src/shared_queue.rs
  - crates/nyx-engine/src/estimate.rs
  - crates/nyx-engine/src/process.rs
---
# 0086: Subprocess Worker Isolation, Shared Queue & Local Fast-Path

## Decision
Heavy and untrusted solves run in isolated worker child processes (`ChildJob` on Windows, `PR_SET_PDEATHSIG` on Linux) coordinated via the cluster-safe filesystem `SharedQueue` (`NYX_SHARED_GROUP`, NFS/Lustre safe), with empirical power-law memory admission (`solve_history.jsonl`).

## Constraints & Rules
- **Worker materials & multi-mesh:** Serialize only the transitive closure of materials referenced by `project.physics` under `HOME=job_dir` isolation, and return `RemoteDone::meshes` (`BTreeMap<String, Mesh>`) so `mesh_by_physics` works cleanly in isolated MCP runs.
- **Same-FS results placement:** Stage `job_dir` under `<workspace>/.tmp-jobs/` (`RemoteSpec::job_root` + `StagedJobH5`) so finalized `results.h5` hard-links or renames into `runs/<id>/results.h5` in O(1) without double HDF5 writes (falling back to parent serialization if cross-FS).
- **Local fast-path (Phase 3B-1):** Trusted interactive solves may execute in-process **strictly when** `!isolate_locked && explicit_isolate.is_none() && NYX_WORKER_DRILL.is_none() && project.coupled_loop.is_none() && !has_own_mesh && estimated_dofs <= 5_000 && allowlisted_study`. `sweep_run_qmc` honors `isolate_locked`, explicit `isolate`, and the same `5_000`-DOF fast-path gate.
- **Single MCP queue:** MCP sessions share one workspace `SharedQueue` (`owner = "ai:<session>"`).
