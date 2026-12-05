---
type: decision
id: "0147"
status: active
owned_files:
  - deny.toml
  - .github/workflows/vvuq-ci.yml
  - crates/nyx-engine/src/path_guard.rs
  - crates/nyx-engine/src/material_fetch.rs
---
# 0147: Supply-Chain Security, Multi-Tenant Isolation & Bounded I/O

## Decision
Harden `nyx` across supply chain (`deny.toml`, `cargo-audit`, 40-hex SHA-pinned GitHub Actions, zero-git `build.rs`, SLSA provenance), network boundaries (`material_fetch` HTTPS allowlist, zero redirects, blocked inside Monty sandbox), bounded parsers (`gds`, `nyx-storage` `ReadBudgetConfig`, single-handle `nyx-store::archive`), `path_guard::confine`, and OS process containment (`ChildJob`/`PR_SET_PDEATHSIG`, Landlock/seccomp in `nyx-script-worker`).

## Constraints & Rules
- Fix `SEC-08`: MCP `isolate_locked = true` supports ADR 135 `mesh_by_physics` via per-physics `/results/<phys>/mesh` and `RemoteDone::meshes`, and `sweep_run_qmc` honors `isolate_locked`.
- Retire `SEC-42` (`check_code_to_adr.sh` Python dependency); use pure-Rust OKF validation in `layering.rs` ([`0026`](0026-workspace-layering.md)).
