---
type: reference
status: active
crate: nyx-materials
owned_files:
  - crates/nyx-materials/Cargo.toml
  - crates/nyx-materials/build.rs
  - crates/nyx-materials/src/lib.rs
  - crates/nyx-materials/materials
  - materials
do_not_touch:
  - crates/geom/src
tests:
  - cargo test --release -p nyx-materials
decisions:
  - ../decisions/0013-pure-rust-default.md
---
# Embedded Default Material Library (`nyx-materials`)

## Entry Points
- Embedded table: `crates/nyx-materials/src/lib.rs` (`EMBEDDED_MATERIALS`) generated at build time by `crates/nyx-materials/build.rs` from `crates/nyx-materials/materials/*.toml`.
- Consumer overlay chain: `crates/nyx-engine/src/materials.rs::load_library`.

## Invariants
- Zero workspace or external runtime dependencies; purely embeds the default `format = 2` TOML library into binaries via `nyx-engine`.
- `crates/nyx-materials/materials/*.toml` must remain byte-for-byte identical to repo-root `materials/*.toml`.
- Precedence order in `nyx-engine` is strictly `embedded < sibling/share (<install_root>/materials) < NYX_MATERIALS < user_materials_dir() (<workspace>/materials)`.

## Known Limits
- Does not embed `materials/examples/` sample files.
