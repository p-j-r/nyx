---
type: decision
id: "0019"
status: active
owned_files:
  - docs/architecture/contracts/README.md
  - docs/architecture/contracts/VERSIONS.md
  - crates/nyx-engine/tests/contracts.rs
---
# 0019: Structural Interface Contracts & Versioned Formats

## Decision
Persisted file formats and programmatic interfaces that outlive a run are pinned by JSON Schema / exemplar tests in `docs/architecture/contracts/` and versioned in `VERSIONS.md`, compared by parsed `serde_json::Value` equality (never key order or text whitespace).

## Constraints & Rules
- Pin **structural contracts** (command names, argument names, types, required sets, defaults); strip free-text `"description"` / `"doc"` keys from `engine_commands.v1.json` so docstring edits do not churn 240 KB snapshots (API docs remain verified separately by `api_docs.rs`).
- Never smuggle multi-MB binary/array solver payloads as ASCII JSON inside `SolveResult::scalars` (`Scalar::Text`); add typed extension fields instead (`SolveResult::extensions` v2.3 with POD `EmeData`/`DgtdData`, `physics_ems_result` v1.7, and HDF5 `results_file` v4 `extensions_json`).
