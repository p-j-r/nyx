---
type: decision
id: "0084"
status: active
owned_files:
  - crates/nyx-engine/src/engine.rs
  - crates/nyx-engine/src/validated.rs
  - crates/nyx-engine/src/convergence
---
# 0084: Per-Physics `problem_key` Staleness & Validation Tiers

## Decision
Staleness and scientific verification are tracked **per physics** via `Engine::problem_key` (hashing geometry, mesh settings, domain mesh ownership, materials, `base_library_hash`, `coupled_loop`, and `ProblemSpec`). Editing one physics never invalidates another independent physics' results.

## Constraints & Rules
- Late/stale jobs from older `problem_key`s or project generations are discarded cleanly upon completion.
- `Validated` state (`ValidationTier`: `two_grid_checked`, `gci_verified`, `bound_certified`, `non_convergent`, consolidating ADR `0091`) is recorded per `problem_key` inside the run log and `/provenance/validated_json`.
- Cache key computations by revision on `Engine` so idle GUI/MCP frames do not re-serialize canonical JSON.
