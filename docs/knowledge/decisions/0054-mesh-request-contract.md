---
type: decision
id: "0054"
status: active
owned_files:
  - crates/femcore/src/meshing/request.rs
  - crates/nyx-engine/src/meshing.rs
---
# 0054: Data-Driven `MeshRequest` & `MeshReport` Contract

## Decision
Meshing between `nyx-engine` (GUI, `.nys` scripts, MCP) and `femcore::meshing` goes exclusively through serializable `MeshRequest` (`additionalProperties: false`) and `MeshReport` (`element_counts`, warnings, quality stats).

## Constraints & Rules
- `strict_mesh` defaults to `true`; explicit `false` emits a `MeshReport::warnings` entry.
- Hard budgets (`max_cells`, `max_z_slabs`, `z_coarsen`) fail cleanly before unbounded memory allocation.
- Schema changes require updating `mesh_request.{v1,schema.v1}.json` / `mesh_report.{v1,schema.v1}.json` in `docs/architecture/contracts/` and `VERSIONS.md`.
