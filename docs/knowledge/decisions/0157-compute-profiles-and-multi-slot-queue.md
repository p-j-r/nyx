---
type: decision
id: "0157"
status: active
owned_files:
  - crates/nyx-store/src/hardware.rs
  - crates/nyx-store/src/compute.rs
  - crates/femcore/src/par.rs
  - crates/femcore/src/calibrate.rs
  - crates/nyx-engine/src/shared_queue.rs
  - crates/nyx-engine/src/worker.rs
  - crates/nyx-engine/src/estimate.rs
---
# 0157: Hardware-Aware Compute Profiles & Multi-Slot Workspace Queue

## Decision
Replace static core-count and serial queue assumptions with hardware-aware hierarchical thread budgets, moldable multi-slot queue scheduling, and optional >L3 DRAM-bandwidth calibration across `nyx-store`, `femcore`, `nyx-engine`, `nyx-mcp`, `nyx-install`, and `nyx`.

## Constraints & Rules
- **Topology & compute modes (`nyx-store::{hardware,compute}`):** Pure-Rust `probe_hardware()` reads P/E cores, caches, NUMA, memory, and AC/battery state without C `-sys` or `wgpu` deps; precedence is `CLI > env (NYX_THREADS, NYX_FACTOR_THREADS, NYX_MAX_CONCURRENT_SOLVES, NYX_COMPUTE_PROFILE) > Manual Setting > Mode (Interactive | Balanced | Dedicated)`.
- **Deferred pool init & solver hygiene (`femcore::par`, `nyx-engine`, `nyx-mcp`, `app`):** Entrypoints defer `init_thread_pool()` past CLI/subcommand dispatch (`--calibrate`, `queue`); `femcore::par` clamps Linux cgroup v2 ancestor quotas, sets macOS QoS, and guards nested Rayon entry cleanly so determinism (`0-ULP` across thread counts) holds.
- **Multi-slot `SharedQueue` (`crates/nyx-engine/src/shared_queue.rs`):** Enforces Scout-First unestimated exclusivity, synchronous dual-inequality RAM admission with bounded backfill (`MAX_BACKFILL_JUMPS = 3`), same-band estimation, borrowable priority-1 fast-lane with stdin JSON budget updates, `RUNNER_STATUS` telemetry, and `SEC-08` session-scoped MCP queue isolation while keeping `order.json` (`Vec<String>`) backwards-compatible.
- **Calibration & UX (`femcore::calibrate`, `nyx-install`, `crates/app`):** `nyx --calibrate` / `nyx-setup` / Settings offer optional non-fatal >L3 STREAM-triad calibration (with autonomous idle retry on AC when `Noisy`), plain-English mode selection (`Keep PC Smooth`, `Balanced`, `Max Performance`), and inside-out macOS ad-hoc bundle re-signing when invalid or non-Developer-ID on upgrade.
