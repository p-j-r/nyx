---
type: decision
id: "0026"
status: active
owned_files:
  - Cargo.toml
  - crates/nyx-engine/tests/layering.rs
  - docs/knowledge/index.md
---
# 0026: Single 16-Crate Workspace DAG & Pure-Rust OKF Gate

## Decision
All 16 production crates (including `nyx-materials`) share one root `Cargo.toml` workspace (excluding standalone verification harnesses in `formal/harnesses/*`) governed by an acyclic dependency DAG in `crates/nyx-engine/tests/layering.rs`.

## Constraints & Rules
- `nyx-store`, `nyx-storage`, `nyx-connect`, and `geom` remain workspace leaf crates (`&[]` normal workspace deps).
- `nyx-dfs`, `nyx-sms`, `nyx-ems`, and `nyx-analysis` remain mutually independent (`TEMPORARY` empty).
- Architecture governance is checked in pure Rust by `layering.rs`: Mermaid DAG parity against `ALLOWED`, valid OKF frontmatter, existing `owned_files`, working Markdown links, and full crate coverage — replacing `CODE_TO_ADR.md`, `check_code_to_adr.sh`, and Structurizr/Perl scripts.
- Workspace formatting uses `cargo fmt --all` (with initial formatting commit ignored in `.git-blame-ignore-revs`).
