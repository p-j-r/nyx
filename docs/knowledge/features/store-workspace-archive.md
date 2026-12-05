---
type: reference
status: active
crate: nyx-store
owned_files:
  - crates/nyx-store/src
do_not_touch:
  - crates/femcore/src
  - crates/nyx-engine/src
tests:
  - cargo test --release -p nyx-store --locked --test contracts
decisions:
  - ../decisions/0026-workspace-layering.md
  - ../decisions/0063-format-and-no-bulk-json.md
  - ../decisions/0064-blake3-identity.md
---
# Workflow Store, Runs & `.nyx` Archives (`nyx-store`)

## Entry Points
- `crates/nyx-store/src/{lib,model,runs,archive,flow,workspace,search,card,util,versions}.rs`

## Invariants
- Zero workspace dependencies (`&[]` leaf crate); never imports `femcore`, `nyx-physics`, or XML.
- `runs.jsonl` is append-only and crash-safe; manifests enforce explicit `format` gates; `.nyx` archive extraction uses single-handle `ZipArchive` path-escape / compression-ratio bounds (`fuzz_path_and_archive`).
- `util::hash_bytes` produces `b3:` 32-hex canonical BLAKE3 digests; workspace root precedence obeys `CLI > NYX_WORKSPACE > config.json > ~/Documents/nyx`.
