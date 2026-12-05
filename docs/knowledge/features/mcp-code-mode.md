---
type: reference
status: active
crate: nyx-mcp
owned_files:
  - crates/nyx-mcp/src
do_not_touch:
  - crates/femcore/src
  - crates/nyx-storage/src
tests:
  - cargo build --release -p nyx-script --locked
  - cargo test --release -p nyx-mcp --locked --test contracts --test fuzz_mcp_framing --test multi_session --test stdio
decisions:
  - ../decisions/0086-worker-isolation.md
  - ../decisions/0094-four-tool-mcp.md
  - ../decisions/0147-security-supply-chain.md
---
# Code-Mode MCP Server (`nyx-mcp`)

## Entry Points
- `crates/nyx-mcp/src/{lib,main}.rs`

## Invariants
- Exposes strictly the four Code-Mode tools (`script_run`, `script_wait`, `script_check`, `api`) pinned by `contracts/mcp_tools.v3.json`.
- Uses bounded stdio JSON-RPC reader, session cap, `--max-wait` cap (90s), and `isolate_locked = true` for child-process solver isolation.
- Never dumps bulk field arrays into MCP JSON replies; directs hosts to reductions, figures, or files.

## Known Limits
- Phase 1 shares one workspace `SharedQueue` and `Arc<BaseLibrary>` across sessions, multiplexes wait slices cleanly, and unblocks `mesh_by_physics` under `isolate_locked = true`.
