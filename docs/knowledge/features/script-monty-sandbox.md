---
type: reference
status: active
crate: nyx-script
owned_files:
  - crates/nyx-script/src
  - crates/nyx-engine/src/path_guard.rs
  - crates/nyx-engine/src/scriptout.rs
do_not_touch:
  - crates/femcore/src
tests:
  - cargo build --release -p nyx-script --locked
  - cargo test --release -p nyx-script --locked --test contract --test fuzz_script_trace --test kernel --test resilience
  - cargo test --release -p nyx-engine --locked --test path_guard
decisions:
  - ../decisions/0094-four-tool-mcp.md
  - ../decisions/0147-security-supply-chain.md
---
# Monty Scripting Engine (`*.nys`) & Path Guard (`nyx-script`)

## Entry Points
- `crates/nyx-script/src/{lib,kernel,local_pool,host,stubs,trace,lint,highlight,convert}.rs`
- Worker binary: `crates/nyx-script/src/bin/nyx-script-worker.rs` · Path confinement: `crates/nyx-engine/src/path_guard.rs`

## Invariants
- Executes `.nys` Python-syntax scripts inside memory-bounded pure-Rust Monty worker processes (`local_pool` + OS Landlock/seccomp/Win32 mitigations; `nyx-script-worker` must sit next to caller).
- Every command file-path argument is registered in `path_guard::PATH_ARGS` (`test/path_guard`) and confined against symlinks, reparse points, ADS, and traversal.
- Outbound network commands (`fetch_material`, live search), `open`/`os`/`pathlib`, clock access, and destructive commands (unless explicitly permitted) are blocked inside scripts.
- `Options::on_print` streams live print fragments synchronously and `host::run_with_params` seeds initial `params` (`nyx run --param/--params`).
- Traced formulas prevent branch-on-symbolic-point (`if`/`while` on `p`).

## Known Limits
- Phase 1B raises stateless `script_check` worker `max_checkouts_per_worker` from `1` to `Some(64)` with clean state reset and caches `catalog()`/`nyx_pyi`.
