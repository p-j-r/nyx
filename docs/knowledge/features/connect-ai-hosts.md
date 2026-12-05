---
type: reference
status: active
crate: nyx-connect
owned_files:
  - crates/nyx-connect/src
do_not_touch:
  - crates/nyx-engine/src
tests:
  - cargo test --release -p nyx-connect --locked --test contracts --test behaviour
decisions:
  - ../decisions/0019-versioned-contracts.md
  - ../decisions/0026-workspace-layering.md
  - ../decisions/0094-four-tool-mcp.md
---
# AI Host Configuration Connector (`nyx-connect`)

## Entry Points
- `crates/nyx-connect/src/{lib,hosts,config,installs,server,report,env,main}.rs`

## Invariants
- Zero workspace dependencies (`&[]` leaf crate); single source of truth shared by `nyx-connect` CLI, `nyx` Connect menu, and `nyx-setup`.
- Preserves host config key order, writes atomic immutable `.nyx-backup`, only removes entries matching this installation, and pins output schemas via `contracts/connect_{hosts,report}.v1.*`.
