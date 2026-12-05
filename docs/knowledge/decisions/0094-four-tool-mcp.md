---
type: decision
id: "0094"
status: active
owned_files:
  - crates/nyx-mcp/src/lib.rs
  - crates/nyx-script/src/kernel.rs
  - crates/nyx-script/src/local_pool.rs
  - crates/nyx-engine/src/path_guard.rs
---
# 0094: Code-Mode 4-Tool MCP Server & Monty Script Sandbox

## Decision
`nyx-mcp` exposes **four script tools** (`script_run`, `script_wait`, `script_check`, `api`) over one session-persistent `nyx-script` kernel (replacing per-command MCP tools, consolidating ADR `0093`). Scripts (`*.nys`) execute Python syntax in pure-Rust Monty inside sandboxed `nyx-script-worker` processes (`local_pool` + OS confinement), with every file path checked by `nyx_engine::path_guard`.

## Constraints & Rules
- Keep deterministic `random.seed(0)`, block clock/network/filesystem builtins inside Monty, and cap outputs/timeouts strictly (`contracts/script_api.v1.json`, `contracts/mcp_tools.v3.json`).
- Reuse stateless check workers (`max_checkouts_per_worker = Some(64)` with clean state reset verification) and multiplex `Server::drive` across MCP sessions without 90s head-of-line blocking.
