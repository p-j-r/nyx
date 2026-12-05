---
type: decision
id: "0063"
status: active
owned_files:
  - crates/nyx-engine/src/project.rs
  - crates/geom/src/model.rs
  - crates/nyx-physics/src/spec.rs
  - crates/nyx-store/src/model.rs
---
# 0063: Explicit `format: 1` Gates & No Bulk Data in JSON

## Decision
Persisted configuration documents (`Project`, `FeatureList`, `ProblemSpec`, `Workflow`, `install_manifest`) carry an explicit integer version gate (`format: 1`) and refuse unknown/unversioned versions rather than silently guessing. Bulk arrays (meshes, nodal/cell fields, time traces) belong strictly in HDF5 ([`0107`](0107-hdf5-storage.md)), never in JSON.

## Constraints & Rules
- Keep small structured JSON manifests human-readable (`*.nyx.json`, `experiment.nyx.json`, `runs.jsonl`).
- Reject legacy un-versioned files at deserialization boundaries (`Project::from_json`, `validate_spec`).
- `phdf5` MPI-IO parallel HDF5 writer remains an unsupported stub (`nyx-storage` pure Rust only).
