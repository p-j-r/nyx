---
type: decision
id: "0100"
status: active
owned_files:
  - LICENSE
  - NOTICE
  - Cargo.toml
  - crates/geom/Cargo.toml
  - crates/femcore/Cargo.toml
  - crates/nyx-install/tests/it/license_audit.rs
---
# 0100: Dual Licensing (`AGPL-3.0-only` or Commercial) & BSD-2-Clause Ports

## Decision
All 15 workspace crates — **including `crates/geom` (`license.workspace = true` since PR `#32` / v0.5.0)** — are dual-licensed under `AGPL-3.0-only OR LicenseRef-nyx-Commercial` (`Cargo.toml`, `LICENSE`, `NOTICE`). The sole upstream permissive carve-out inside workspace code is the ported solver and mesher code in `crates/femcore` listed under `docs/ports/*/PROVENANCE.md` (`BSD-2-Clause`, giving `femcore` `(AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause`).

## Constraints & Rules
- Preserve `BSD-2-Clause` copyright and PETSc/SLEPc attribution notices in `docs/ports/*/THIRD_PARTY_NOTICES.md` and `NOTICE`.
- Preserve bundled font notices (`egui` / `epaint_default_fonts`: `OFL-1.1`, `Ubuntu-font-1.0`, etc.) and interactive AGPL §5(d) notices in `crates/app/src/sheets.rs` and `nyx-setup`.
- Every distribution bundle must ship `LICENSE`, `NOTICE`, and offline-generated `THIRD_PARTY_NOTICES.txt` (`cargo test --release -p nyx-install --test it -- license_audit::`).
