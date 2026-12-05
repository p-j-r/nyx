---
type: decision
id: "0003"
status: active
owned_files:
  - crates/geom/Cargo.toml
  - crates/geom/src/lib.rs
---
# 0003: `geom` One-Way Lean Kernel Boundary

## Decision
`geom` depends solely on `serde` (and optional `rayon` under `--features parallel`), with zero dependencies on `femcore`, `faer`, physics, storage, or GUI crates (`layering.rs::geom_depends_on_serde_and_optional_rayon_only`).

## Constraints & Rules
- Do **not** add `serde_json` or solver dependencies to `geom/Cargo.toml` normal dependencies (keeps geometry evaluation pure and Miri/Kani-friendly).
- Because `femcore` depends on `geom`, shared math primitives (`expr`, `bvh`, exact predicates) should live in `geom` and be consumed by `femcore` rather than duplicated.
- Dual-licensed identically to the workspace (`license.workspace = true` = `AGPL-3.0-only OR LicenseRef-nyx-Commercial`, see [`0100`](0100-dual-license.md)).
