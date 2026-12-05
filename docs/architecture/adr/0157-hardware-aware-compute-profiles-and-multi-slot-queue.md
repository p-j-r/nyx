# 157. Hardware-aware compute profiles and multi-slot workspace queue

Date: 2026-12-05

## Status

Accepted (supersedes the single-job heavy lane and uncoordinated session-queue clauses of ADRs 0086, 0087, 0095, and amends ADR 0122).

## Context

Prior `nyx` releases assumed uniform, single-user workstation execution:

* `femcore::par::threads()` defaulted to all logical CPUs (up to 32) and fixed `factor_threads` at `min(threads, 8)`, grabbing 100% of CPU ready-queue capacity (`rho_cpu -> 1+`) regardless of hybrid P/E topology, shared L3 CCD boundaries, or memory-bandwidth limits. Measurements already recorded in `crates/femcore/src/par.rs` on a 6 P-core + 8 E-core (20-thread) host show sparse 3D Cholesky regressing from 2.8 s at 6 threads to 5.3 s (+89%) at 20 threads.
* `nyx`, `nyx-mcp`, and `nyx-worker` all called `nyx_engine::init_thread_pool()` eagerly at process entry before parsing CLI arguments or role flags, locking Rayon's global `OnceLock` pool prematurely, while `process::{system_memory, peak_memory}` returned `None` on macOS.
* `shared_queue::run_queue` (ADR 95) ran strictly 1 solve at a time with head-of-line memory blocking, while named `nyx-mcp` sessions created isolated per-session `shared_queue` folders (`crates/nyx-mcp/src/lib.rs`) that bypassed shared admission control altogether.

Queuing theory (Kingman's VUT / Sakasegawa $G/G/c$) dictates reserving interactive CPU headroom and separating high-variability batch traffic from interactive requests, whereas Gunther's Universal Scalability Law (USL) and the Roofline memory-bandwidth model cap intra-solve thread width and favor multi-slot execution ($c \times t$) for closed parameter sweeps when physical RAM permits.

## Decision

* **Live pure-Rust hardware topology & derived compute plans (`nyx-store::{hardware, compute}`):**
  * `nyx_store::hardware::probe_hardware()` inspects Windows Processor Groups + `EfficiencyClass` / caches / NUMA / memory / power status, Linux sysfs topology / x86 Intel hybrid PMU cpulists / ARM `cpu_capacity` / L3 cache domains / cgroup ancestors / `/proc/meminfo`, and macOS `sysctlbyname` in `< 2 ms` with zero C `-sys` or `wgpu` dependencies.
  * `UserConfig` in per-user `config.json` (`USER_CONFIG_FORMAT = 1`) gains an optional `compute: Option<ComputePreferences>` section updated via locked read-modify-write alongside `workspace_dir`. `Settings::run_at_once` in `workspace.json` is deprecated and kept only for deserialization backwards compatibility.
  * Precedence is strictly `CLI flag > Environment variable (NYX_THREADS, NYX_FACTOR_THREADS, NYX_MAX_CONCURRENT_SOLVES, NYX_COMPUTE_PROFILE, cgroup/Slurm/JobObject) > Manual Setting > Mode (Interactive | Balanced | Dedicated from live topology + optional hardware-fingerprinted bandwidth calibration)`.

* **Deferred role-scoped pool init, macOS memory, and solver pool hygiene:**
  * `nyx`, `nyx-mcp`, and `nyx-worker` defer `init_thread_pool()` until after CLI/subcommand dispatch, sizing lightweight coordinator/UI/MCP hosts appropriately without over-throttling in-process meshing or QMC.
  * `femcore::par` fixes Linux cgroup v2 ancestor walks (`cpu.max`, `cpuset.cpus.effective`), sets macOS `QOS_CLASS_USER_INITIATED` on pool workers, guards nested Rayon entry across chunk helpers (`par`, `linalg::par`, `linalg::ams`), replaces raw `std::thread::scope` in `nyx_analysis::farfield` with `femcore::par::map_chunks`, and routes `ShiftedFactorization` numeric factorizations onto `on_factor_pool()` only when `Threads::Global && par != Par::Seq && rayon::current_thread_index().is_none()` (preserving multi-worker `contour.rs`).
  * `nyx_engine::process` implements native macOS `peak_memory()` (`ru_maxrss` in bytes) and `system_memory()` (`hw.memsize` + `vm_statistics64` via `sysconf(_SC_PAGESIZE)`).

* **`SEC-08`-safe unified MCP shared queue:**
  * Named MCP sessions share the server's configured `queue` directory and unified `solve_history.jsonl` without adding the queue directory to `extra_roots`, carrying `owner = "ai"` + `Request.session: Option<String>`.
  * Under `isolate_locked`, `nyx_engine::queue` scopes `queue_list`, `queue_get`, `queue_cancel`, `queue_hold`, `queue_release`, and `queue_set_priority` strictly to the caller's own `(owner, session)`, strips out-of-root `results` paths, and refuses global `queue_pause` / `queue_resume`.

* **Multi-slot queue scheduling, optional >L3 calibration, and plain-English UX:**
  * `shared_queue::run_queue` evolves to moldable multi-slot dispatch with same-band RAM estimation, Scout-First unestimated-job exclusivity, dual-inequality synchronous RAM admission with bounded backfill, borrowable interactive priority-1 fast-lane with OS priority demotion, and `order.json` (`Vec<String>`) stability.
  * `femcore::calibrate` provides an optional out-of-L3 DRAM-bandwidth sweep integrated non-fatally into `nyx-setup` (GUI + CLI) and Settings UI with plain-English controls (`Keep PC Smooth`, `Balanced`, `Max Performance`).

## Consequences

* Installations and runtime processes adapt cleanly across laptops, hybrid P/E CPUs, multi-CCD workstations, HPC containers, and macOS without static one-size-fits-all core grabbing.
* Interactive GUI frames and priority-1 solves stay responsive during heavy sweeps and multi-session MCP workflows without compromising `SEC-08` tenant isolation or ADR 11 bitwise determinism.

## Code

`crates/nyx-store/src/{hardware,compute,workspace,lib}.rs`, `crates/femcore/src/{par,linalg/{par,direct,ams}}.rs`, `crates/nyx-analysis/src/{farfield,beam}.rs`, `crates/nyx-engine/src/{lib,process,shared_queue,engine,queue,worker,estimate}.rs`, `crates/nyx-engine/src/bin/nyx-worker.rs`, `crates/nyx-mcp/src/{main,lib}.rs`, `crates/app/src/main.rs`.
