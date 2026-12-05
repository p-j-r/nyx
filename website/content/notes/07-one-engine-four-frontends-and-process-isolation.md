+++
title = "One Engine, Four Front-Ends, and Why Every Solve Runs in Its Own Process"
date = 2026-11-28
description = "How nyx split an early monolith into 15 strictly layered crates, why Monty beat Starlark and Rhai for *.nys scripts, and why even small solves pay a 70 ms worker startup cost."

[extra]
note_number = "07"
crates = "nyx-engine · nyx-script · nyx-mcp · geom"
reading_time = "7 min"
math = false
+++

Early builds of `nyx` started as a narrow stimulated-Brillouin-scattering tool with photonic waveguide recipes hardcoded directly inside `femcore`, HDF5 storage, and an AI Model Context Protocol (`MCP`) prototype sitting in a separate Cargo workspace.

When `nyx` expanded to cover general photonics, solid mechanics, piezoelectrics, thermal transport, and superconducting circuits (`ADR 0024`), keeping specialised device code inside the core solver stopped working. We refactored the codebase into `15` workspace crates governed by automated dependency tests (`crates/nyx-engine/tests/layering.rs`).

## 1. Splitting the Monolith and Isolating `geom`

Before the restructure, `nyx-store` pulled in the entire Finite Element Method (`FEM`) stack just to read two fields of a JSON summary, project state lived inside the GUI crate where headless scripts could not open it, and `nyx-mcp` kept its own `Cargo.lock`. Splitting geometry (`geom`), FEM kernels (`femcore`), typed physics (`nyx-physics`, `nyx-dfs`, `nyx-sms`, `nyx-ems`), reductions (`nyx-analysis`), HDF5 I/O (`nyx-storage`), and orchestration (`nyx-engine`) placed every front-end behind one catalog of `118` commands.

One architectural rule is enforced strictly in CI: **`geom` must never depend on `femcore`** (`geom_depends_on_serde_and_optional_rayon_only`). Because parametric formulas run in both geometry construction (`geom::expr`) and field post-processing (`femcore::expr`), `crates/femcore/tests/expr_grammar.rs` feeds the same expression corpus into both parsers to ensure identical acceptance, error messages, and bit-for-bit numbers.

Architectural boundaries and crate rules are tracked in `docs/knowledge/index.md` and verified automatically by `crates/nyx-engine/tests/layering.rs`.

{{ <interactive_figure src="figures/interactive/geometry_domains.html" number="FIG 01" title="Interactive Colorfigure: Geometry Evaluation Without FEM Dependencies" meta="Colorfigures · 3D Orbit" caption="Inside `geom` (isolated from `femcore`), ordered features resolve into integer domains, split into PML sub-regions, or sweep along `+y` before any mesh or solver crate touches the model." height="560" /> }}

## 2. Why Monty Beat Starlark and Rhai for `*.nys` Scripts

Driving parameter sweeps required loops and variables that flat JSON command lists cannot express cleanly (`ADR 0089`), while bundling CPython would break our zero-Python requirement (`ADR 0013`). In `ADR 0093`, we wired all `118` engine commands into three pure-Rust embeddable languages:

- **Starlark:** Cleanly sandboxed, but adding `starlark` enabled `serde_json`'s global `arbitrary_precision` feature, immediately breaking nine project-loading tests. It also lacked `while` loops, `try`/`except`, and standard Python string formatting.
- **Rhai:** Fast and safe in-process with zero dependency issues—yet every scientist and AI coding agent would have needed to learn a non-standard Rust-like scripting syntax.
- **Monty (`nyx-script`):** Runs familiar Python syntax in pure Rust with CPython-style tracebacks and static checking against `nyx.pyi`. Its single hazard is memory exhaustion: an infinite allocation like `[0] * 10**12` aborts the host process.

Running Monty inside an isolated sandbox binary (`nyx-script-worker`) eliminates that crash risk cleanly. Scripts forbid `open`, `os`, `pathlib`, and network access, lock random seeds to `0`, and validate every path through `nyx_engine::path_guard` (`tests/path_guard.rs`). For AI agents (`ADR 0094`), `nyx-mcp` compresses all `118` commands behind four stable tools: `script_run`, `script_wait`, `script_check`, and `api`.

## 3. Why Small Solves Pay a 70 ms Child-Process Tax

Large 3D cavities routinely allocate `10.7 GB` to `22 GB` of RAM (`ADR 0086`), and sparse `LU` inside `faer` cannot check cancellation flags mid-factorisation. Solving inside the GUI process caused two serious failures: running out of RAM crashed the window with unsaved work, and clicking **Stop** froze the UI until factorisation finished.

`nyx` therefore runs every `solve_run` inside an isolated `nyx-worker` process by default (`isolate = true`), trading `~70 ms` of startup overhead (`~7%` at `39,000` unknowns) for three safeguards:

{{ <interactive_figure src="figures/interactive/process_isolation.html" number="FIG A2" title="Interactive Colorfigure: Four Front-Ends and Process Isolation" meta="Colorfigures · 3D Orbit" caption="Use the **Scenario** menu to step through normal `solve_run` telemetry, 40 ms mid-flight LU cancellation (`< 1.5 s`), isolated worker OOM failures, and `nyx-script-worker` path-guard sandboxing." height="560" /> }}

1. **Cancellation under `1.5 s`:** Polling every `40 ms` and terminating the worker stops a stalled 3D factorisation immediately without crashing the GUI or server (`tests/worker_crash.rs`).
2. **Exact per-solve memory telemetry:** OS watermarks (`/proc` on Linux, working set on Windows) measure the true memory of each solve cleanly.
3. **Power-law memory admission (`estimate.rs`):** Completed solves append cell counts, RAM, and runtime to `solve_history.jsonl`. Once two sizes exist for a physics and dimension, `nyx` fits a power law (3D cavities scale roughly as $\text{DOFs}^{1.5}$). Jobs projected above `90%` of physical RAM refuse cleanly unless `force = true`, and jobs exceeding current free RAM wait in the queue.{% <sidenote id="sn-07-power" label="1"> %}On Windows, background piped workers can get throttled onto efficiency cores by the OS unless they opt out explicitly via `nyx_engine::process::opt_out_of_power_throttling`.{% </sidenote> %}

One honest boundary remains (`ADR 0086`): multi-grid `convergence_check` runs still execute sequentially inside one worker or process, and distributed cluster scheduling across separate machines is not implemented yet.
