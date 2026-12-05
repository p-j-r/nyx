# Architectural Decisions

Enduring cross-crate trade-offs and invariants (`type: decision`). New decisions may be added organically without an upper count cap and compacted periodically. Superseded and consolidated ADRs live untouched in [`docs/history/adr/`](../../history/adr/README.md).

| ID | Decision | Scope |
|---|---|---|
| `0001` | [Single public wafer frame & `+y` propagation](0001-wafer-frame.md) | `femcore`, `geom`, physics |
| `0002` | [Geometry as serializable named feature list](0002-named-feature-list.md) | `geom`, `nyx-engine` |
| `0003` | [`geom` one-way lean kernel boundary](0003-geom-lean-kernel.md) | `geom`, `femcore` |
| `0010` | [Golden files & ASME V&V 20 verification oracles](0010-golden-and-vvuq-oracles.md) | workspace verification |
| `0011` | [Shared Rayon pool & two-tier determinism](0011-two-tier-determinism.md) | `femcore::par`, `linalg` |
| `0013` | [Pure-Rust default build (zero C/Python runtime SDKs)](0013-pure-rust-default.md) | `Cargo.toml`, `tools/` |
| `0019` | [Structural interface contracts & versioned formats](0019-versioned-contracts.md) | `docs/architecture/contracts/` |
| `0025` | [`Physics` trait, `ProblemSpec` envelope & crate IDs](0025-physics-trait.md) | `nyx-physics`, `nyx-{dfs,sms,ems}` |
| `0026` | [Single 15-crate workspace DAG & OKF gate](0026-workspace-layering.md) | `layering.rs`, `Cargo.toml` |
| `0054` | [Data-driven `MeshRequest` & `MeshReport` contract](0054-mesh-request-contract.md) | `femcore::meshing`, `nyx-engine` |
| `0060` | [External `.nyx.json` examples (no built-in chip code)](0060-external-examples.md) | `examples/`, `app` |
| `0063` | [`format: 1` gates & no bulk data in JSON](0063-format-and-no-bulk-json.md) | `nyx-engine`, `geom`, `nyx-store` |
| `0064` | [`b3:` persisted BLAKE3 identity vs ephemeral cache keys](0064-blake3-identity.md) | `nyx-store`, `nyx-engine` |
| `0084` | [Per-physics `problem_key` staleness & validation tiers](0084-per-physics-staleness.md) | `nyx-engine`, `nyx-store` |
| `0085` | [Asynchronous non-blocking jobs & edit-time preview](0085-non-blocking-jobs.md) | `nyx-engine`, `app` |
| `0086` | [Isolated worker processes, shared queue & local fast-path](0086-worker-isolation.md) | `nyx-engine`, `nyx-mcp`, `app` |
| `0094` | [Code-Mode 4-tool MCP & Monty script sandbox](0094-four-tool-mcp.md) | `nyx-script`, `nyx-mcp` |
| `0100` | [Dual licensing (AGPL-3.0 or Commercial) & BSD-2-Clause ports](0100-dual-license.md) | workspace, `NOTICE` |
| `0107` | [Pure-Rust HDF5 layout v4 & zero-copy storage views](0107-hdf5-storage.md) | `nyx-storage`, `nyx-engine` |
| `0122` | [Standalone installer, packager & `--omit-worker`](0122-installer-packaging.md) | `nyx-install`, `release.yml` |
| `0128` | [Native `CellMesh` / `MixedDiscretisation` & curvilinear PML](0128-native-mixed-pml.md) | `femcore`, physics, `nyx-engine` |
| `0134` | [Isolated Zola project hub & confidentiality gate](0134-github-pages-confidentiality.md) | `website/`, `pages.yml` |
| `0147` | [Supply-chain security, OS containment & bounded I/O](0147-security-supply-chain.md) | workspace, `.github/workflows/` |
| `0155` | [Tiered Lean 4 formal verification (`Core`/`Math` PR, `Binary` release)](0155-formal-verification-tiers.md) | `formal/`, `formal-ci.yml` |
| `0157` | [Hardware-aware compute profiles & multi-slot workspace queue](0157-compute-profiles-and-multi-slot-queue.md) | `nyx-store`, `femcore`, `nyx-engine`, `nyx-install`, `app` |
