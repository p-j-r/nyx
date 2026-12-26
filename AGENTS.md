# nyx

Desktop and headless multiphysics simulation workbench for photonics, phononics, superconducting circuits, MEMS, and electronics (CPU core in Rust; optional `wgpu`/WGSL GPU compute kernels under `--features gpu`). No Python is needed to build or run anything (tests and CI use Python 3.12 with `h5py` and `numpy` as a second HDF5 reader, and `tools/vvuq_telemetry.py` is a CI script). Read [`docs/knowledge/index.md`](docs/knowledge/index.md) and `crates/nyx-engine/tests/layering.rs` **before changing crate layout, mesh types, solvers, or problem types**. Historical Nygard ADRs and earlier restructure logs are kept in `docs/history/` for reference only; live OKF cards/decisions under `docs/knowledge/` win over them. **This file is the single source of truth for all coding agents** ([`CLAUDE.md`](CLAUDE.md) points here). [`README.md`](README.md) is the overview of what nyx is, how to build and drive it, and what it solves, and [`docs/HOW_IT_WORKS.md`](docs/HOW_IT_WORKS.md) explains what the solver does and what each log line means.

## Layout

| Path | What |
|---|---|
| `crates/geom` | geometry kernel (parametric wafer-frame models, selectors, golden files) |
| `crates/femcore` | the FEM core: meshes (`mesh`, with `Mesh`, the exchange mesh the physics take), meshing, adaptation, the linear algebra (`linalg`, including backend-agnostic `Vector` traits, opt-in `wgpu` GPU kernels under `--features gpu`, and opt-in additional ODE/nonlinear/iterative solvers under `--features extra-solvers`), the finite-element basics (`fem`, `edge`, `pml`, `periodic`, `props` for materials per domain), the material specification and library (`material`, TOML files in `materials/`), and fixtures for tests (`testkit`, `testkit::soi`). The physics kernels, old window problem types, and use cases are gone from it |
| `crates/nyx-physics` | the `Physics` trait, the problem envelope (`ProblemSpec`), descriptors, `SolveResult`, `Registry`, validation, JSON Schemas (ADR 25) |
| `crates/nyx-dfs`, `nyx-sms`, `nyx-ems` | one physics each since phase 4 (ADR 41 to 47): its typed `Problem` and `decode` of the envelope, the kernels in three stages, `run`, `Physics::solve`, descriptors, its goldens and tests. `nyx-sms` covers static, eigenfrequency, axisymmetric eigenfrequency (`(r, z)` half-plane, axis conditions, cylindrical absorbing layers; ADR 68, 69), `modes` (2.5D elastic waveguide modes `exp(-j q y)` on `(x, z)`; ADR 101), and piezoelectric coupling (ADR 129, 141); `nyx-ems` covers frequency-domain modes/cavities/driven/EME plus DGTD and FDTD time-domain solvers (ADRs 136–146) |
| `crates/nyx-analysis` | analyses of results: polarization (Stokes parameters, Poincare sphere, classes, degenerate groups), circuit quantisation (`craig_bampton`, `bbq_modes`, Taubin `S_21`), optomechanics, farfield/beam overlap, and figure rendering (`figure` command, ADR 99) |
| `crates/nyx-store` | workspace, workflow, experiment and run storage (JSON specs; no dependency on another crate of the workspace, ADR 59). Not to be confused with `nyx-storage` |
| `crates/nyx-storage` | the zero-dependency pure-Rust HDF5/XDMF storage engine (`hdf5-pure` + `zlib-rs`, packed 5D layout and POD DTOs; ADR 107) |
| `crates/nyx-materials` | embedded 47-material TOML library kept in sync with `materials/*.toml` |
| `crates/nyx-install` | installer and packager: `nyx-setup` (GUI installer), `nyx-uninstall`, `nyx-pack` (`.nyxpack`, zip, dmg; ADR 122) |
| `crates/nyx-engine` | `Engine`: the project, commands (every action by name, with JSON Schemas; the window and scripts use the same commands; the MCP server has four script tools, ADR 94), the job runner, geometry operation descriptors, session materials (library plus project's own, ADR 58), analyses, guide cards, store wiring, and registry of compiled-in physics (`dfs`, `sms`, `ems`). Examples (`examples/`) and benchmark programs live alongside |
| `crates/app` | the `egui` desktop application (package and binary `nyx`; on Windows a GUI-subsystem program that joins the parent terminal on CLI invocations, ADR 123; workflow window layout per ADR 124): a front-end of `nyx-engine`; Study, Physics, and Materials tabs generated from physics descriptors (`forms.rs`) |
| `crates/nyx-script` | scripts, a third front-end of `nyx-engine` (ADR 93): Python syntax (`*.nys`, not `.py`, which is git-ignored) run by Monty in a **worker process** (`nyx-script-worker`, built from this package, must sit next to `nyx`; `NYX_SCRIPT_WORKER` names it); its `kernel` is one session that outlives a script (ADR 94). `nyx check FILE.nys`, `nyx run FILE.nys`, `nyx rpc`, `nyx api stubs [--client]`, `nyx api python`. `nyx-engine::path_guard` confines script file arguments inside one folder. `monty-*` crates are pinned with `=` and `Cargo.lock` pins `salsa` to `0.28.2` |
| `crates/nyx-mcp`, `nyx-connect` | the AI interface (stdio MCP server with four script tools: `script_run`, `script_wait`, `script_check`, `api`, over one script kernel of `nyx-script`: no tool per command, ADR 94, amends ADR 57; needs `nyx-script-worker` next to it, so `cargo build --release -p nyx-script` before `cargo test -p nyx-mcp`; `--rpc` exposes persistent headless stdio JSON-RPC 2.0 + binary array streaming via `nyx_engine::rpc`; one-click host connection) |
| `python/` | zero-dependency pure-Python stdio RPC client (`nyx.Session`, dual-licensed `AGPL-3.0-only OR LicenseRef-nyx-Commercial`, allowlisted in `.gitignore`) driving `nyx-mcp --rpc` / `nyx rpc`, plus unit & live integration tests |
| `examples/`, `materials/` | example projects (`*.nyx.json`, written by `crates/nyx-engine/tests/it/make_examples.rs`) and the material library (`*.toml`), found next to the program or in a parent folder |
| `docs/` | `HOW_IT_WORKS.md`, `MATERIALS.md`, `HOST_SETUP.md`, generated command reference `api/`, `knowledge/` (OKF decisions, feature cards, concepts), `architecture/contracts/`, `vvuq/`, `scripting-samples/`; `history/` holds earlier plans, status logs, and frozen historical ADRs (read-only archive) |
| `docs/knowledge/` | Live OKF knowledge base (`index.md` + Mermaid DAG verified by `layering.rs`), `decisions/` (enduring architectural decisions), `features/` (crate/feature tracker cards), and `concepts/` (uncapped, grows organically). Interface contracts live in `docs/architecture/contracts/` |
| `website/` | Zola static project hub and standalone `website/site-prep` extractor generating JSON data, `config.toml` consistency checks, and local-path hygiene checks; `website/public/` and `website/site-prep/target/` are git-ignored |
| `formal/` | Lean 4 formal verification suite (`core/` zero-Mathlib `C1`/`B1`/`A1`, `binary/` AArch64 ELF `A4`/`A1-pure`/`C1-FP`, `math/` Mathlib `C4a`/`C2`/`C4b`/`C3`, `harnesses/` excluded from `[workspace]`, `kernel-lock.json`, POSIX `scripts/`; ADR 155) |
| `tools/` | `vvuq_ci.sh` / `vvuq_ci.ps1` (CI tiers), allowlisted Python scripts (`vvuq_telemetry.py`, `verify_tutorials_and_benchmarks.py`, `vvuq_release_gate.py`, `test_vvuq_release_gate.py`), `package_dist.sh`, `bench_mesh3d.sh`, `ux-shots.sh`, `gen_site_figures.{ps1,sh}`, `workflows/` |
| `.github/workflows/` | 6 workflows: `vvuq-ci.yml` (Tier 1/2/3), `formal-ci.yml`, `formal-release.yml`, `pages.yml` (Zola hub check + GitHub Pages deploy), `release.yml` (cross-OS binaries + Python wheel), and `release-benchmarks-tutorials.yml` |
| `runs/`, `dist/`, `release-out/` | local outputs, git-ignored; never commit results |

Dependency rules are in `crates/nyx-engine/tests/layering.rs` (the list of temporary edges is empty since phase 7). Nothing outside the physics crates names a physics. The window depends on `nyx-engine`, `nyx-script`, and `nyx-connect`; the MCP server depends on `nyx-engine` and `nyx-script`.

## Build and test

```sh
cargo run --release -p nyx                                  # the application
cargo test --release --workspace                            # everything; a few minutes
cargo test --release --workspace -- --ignored               # slow tests (solver library); `-p nyx-engine --test it -- make_examples:: --ignored` rewrites examples/*.nyx.json
cargo clippy --release --workspace --all-targets --no-deps -- -D warnings   # workspace clippy gate (ADR 65)
cargo fmt --all -- --check                                  # workspace-wide rustfmt check
cargo test --release -p femcore -p geom -p nyx-store -p nyx-mcp -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-engine --test contracts --test layering   # interface contracts & OKF check
bash formal/scripts/verify.sh                                 # Lean 4 Core (--paranoid), AArch64 Binary, Mathlib, ELF digests & vector checks (ADR 155)
cargo test --release -p nyx-engine --test it -- h5::          # results files (no external HDF5 library needed, ADR 107; NYX_REQUIRE_H5PY=1 makes h5py cross-check mandatory)
cargo run --manifest-path website/site-prep/Cargo.toml -- --repo . --out website --check   # website data extraction & confidentiality check (ADR 134)
zola --root website check && zola --root website build      # static site link & build verification
```

Always use `--release`: the solvers are unusably slow unoptimised. The toolchain is pinned in `rust-toolchain.toml` (`1.99.1`). Opt-in GPU kernels compile behind `--features gpu` (`wgpu` / WGSL compute shaders; default builds compile zero GPU dependencies). The build goes to `target/` inside the checkout; several checkouts on one machine can share one directory with `CARGO_TARGET_DIR`. If a long build or test is needed, run it in the background.

## Conventions

* Units are SI (metres) everywhere in the library and the MCP tools.
* **Solver & workflow selection:** Consult [`.agents/skills/nyx-solver-selection/SKILL.md`](.agents/skills/nyx-solver-selection/SKILL.md) (and its machine-readable catalog `resources/solver_matrix.json`) when choosing `physics`, `study`, `set_mesh`, `bc_kinds`, or `analyse` pipelines.
* **Wafer frame:** x lateral, z normal to the wafer, waves propagate along **+y** (`exp(-j beta y)`). `femcore::section` is the one place that knows axis numbers (`plane_tensor`, `local_tensor`, `LOCAL_AXES`, `wafer_point`); do not scatter axis permutations elsewhere. Solid kernels use the Voigt order `(x, z, y)`.
* Physics carry three-letter codes chosen by Paul: `dfs` (diffusion), `sms` (solid mechanics), `ems` (EM waves). Brillouin (`sbs`) is removed (ADR 24). Name new physics the same way; a physics is a crate behind the `Physics` trait (ADR 25).
* Golden files (`crates/nyx-{dfs,sms,ems}/tests/golden/*.json`, `crates/geom/golden/`) are the numerical oracle; the harness is `nyx_physics::testkit`. `NYX_WRITE_GOLDEN=1` rewrites them; do it only for a kernel known to be right, and say so in the commit. Never regenerate a golden to hide a difference (ADR 10).
* **Tests never compare JSON text or key order** (ADR 26): `serde_json` keeps insertion order when any crate of the build enables `preserve_order` and sorts otherwise, so `--workspace` and `-p` builds differ. Compare `Value`s or `nyx_physics::canonical_json`.
* Contract exemplars (`docs/architecture/contracts/`) change only with a line in `VERSIONS.md` (ADR 19). `NYX_WRITE_CONTRACT=1` rewrites them.
* New Rust files start with the dual-license header (`// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial`, `// Copyright (C) 2026 p-j-r`) and a short `//!` comment saying what the file does (`femcore` ported modules remain `BSD-2-Clause`, see `NOTICE`). Some older files in `geom` and `femcore` have no licence header yet; add the header when you touch them.
* `*.py` is git-ignored on purpose except explicit allowlists in `.gitignore`: the 4 CI/release scripts in `tools/` (`vvuq_telemetry.py`, `verify_tutorials_and_benchmarks.py`, `vvuq_release_gate.py`, `test_vvuq_release_gate.py`) and `python/` (the zero-dependency pure-Python stdio RPC client package `nyx.Session` + tests, dual-licensed `AGPL-3.0-only OR LicenseRef-nyx-Commercial`). Any GDS layout is built with `gdsfactory`, never raw `gdstk`.
* Determinism: the same input gives the same numbers for any thread count. `NYX_THREADS=N` sets the rayon pool, `NYX_PROFILE=1` echoes the solver log.
* **Curved geometry** (ADR 82, 83): the mesh setting `curved` (`set_mesh`, default off) gives the 3D cells on a curved surface quadratic geometry (`CellMesh::edge_nodes`, `femcore::fem::CurvedTet`); only the `ems` `cavity` study uses it, while other physics see straight cells. `add_size` on a face and `max_dev` act in the 3D lattice mesher.
* **File format** (ADR 63): `Project`, `FeatureList`, and `ProblemSpec` carry `format` (value `1`); files without it or of another format are refused. Project and spec files are JSON (`*.nyx.json`, `experiment.nyx.json`); results and meshes are HDF5 (feature `hdf5`), never JSON.

## State of the checks

CI is the record: `.github/workflows/vvuq-ci.yml` (Tier 1 on every pull request with `[profile.ci]` and 29 consolidated test binaries; Tier 2 and 3 on `main`, `release.yml` tags via `workflow_call`, and nightly) and `.github/workflows/pages.yml` (website validation and GitHub Pages deploy). Test counts are not tracked in this file. The toolchain is Rust `1.99.1`. Earlier numbers and restructure timings are in `docs/history/RESTRUCTURE_STATUS.md`. Two SOI-wire goldens pass at G2 tolerances (`5e-5` relative on `n_eff`, `1e-3` on field maxima; `nyx-ems/tests/it/golden.rs`); a geom area property test can be flaky. Do not regenerate a golden to hide a difference.

## Version control

* **`wot` (`wotd` + `.wot-ws`) is the primary version control workflow; `github.com/p-j-r/nyx` (`main`) is a fast-forward Git mirror.** Daily workspaces are zero-`.git` Wot checkouts (`wot open nyx --local-full`, `wot --json st/diff/start/submit`), and AI agents operate under `WOT_AGENT_TOKEN` grants with `wot-git-shim` shadowing `git` on `PATH` (build/telemetry scripts read `.wot-ws/base-rev` first, falling back to `.wot-ws/shim-state.json`). Set `WOT_REAL_GIT_BIN` to the real `git` binary when running Lean/formal tooling (`[workspace].scratch_paths` passthrough in `.wot/config.toml` allows `formal/math/.lake/` and `formal/.vendor/` git operations without exposing `.git` in the workspace).
* Protected paths (`OWNERS`, `.wot/**`, `deny.toml`, `rust-toolchain.toml`, `formal/**`, `tools/vvuq_release_gate.py`, `tools/nyx-verify-gate/**`, `.github/workflows/**`) cannot be self-approved by agents; owner approval requires hardware-key authentication (`self_approve = true` for `p-j-r`).
* In Git mirror checkouts or external contributor forks, work on a branch (`<topic>`) and open a pull request against `main`; do not push to `main` directly.
* Commit/change descriptions say what changed and why in one line, then details if needed. Do not leave work only in an uncommitted working tree.
* Before submitting (`wot submit` or opening a PR): `cargo fmt --all -- --check`, `clippy`, `contracts` and `layering` tests (which also verify OKF links and crate DAG parity in `docs/knowledge/`). Update or add the relevant OKF Feature Card / Decision in `docs/knowledge/`.
* Where the code conflicts with a doc, the code and the ADRs are right: fix the doc. Where an instruction here conflicts with what you find, ask paul.
