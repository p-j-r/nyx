# Contributing to nyx

Thank you for your interest in contributing to `nyx`.

## Before Opening a Pull Request

1. **Read the conventions:** See `README.md`, `AGENTS.md` / `CLAUDE.md`, and [`docs/knowledge/index.md`](docs/knowledge/index.md) for crate layering, architectural decisions, and feature ownership.
2. **Keep feature cards & contracts up to date:** Update the matching OKF Feature Card in `docs/knowledge/features/` when changing a subsystem (`cargo test --release -p nyx-engine --test layering` checks all paths & links).
3. **Do not silently edit golden test baselines** (`**/tests/golden/**`, `crates/geom/golden/**`) without explaining the numerical cause and verification in the PR description.
4. **Always test in `--release` mode** — debug builds of the FEM solvers are too slow for the test suite.

## Local Checks (Tier 1 CI Mirror)

Run the fast gate locally before pushing:

```bash
# Linux / macOS / WSL
bash tools/vvuq_ci.sh --tier 1

# Windows (PowerShell)
powershell -NoProfile -ExecutionPolicy Bypass -File .\tools\vvuq_ci.ps1 -Tier 1
```

Or run the core checks individually:

```bash
cargo fmt --all -- --check
cargo clippy --release --workspace --all-targets --no-deps -- -D warnings
cargo test --release --workspace
```

> Note: Build `nyx-script` (`cargo build --release -p nyx-script`) and `nyx-worker` (`cargo build --release -p nyx-engine --bin nyx-worker`) before running integration suites that spawn workers.

## Pull Request & Contribution Process

- **Core contributors (Wot):** Work in a zero-`.git` Wot workspace (`wot open nyx --local-full`, `wot st`, `wot start`, `wot submit`), which automatically mirrors landed changes fast-forward to `github.com/p-j-r/nyx`. When running Lean/formal builds (`formal/scripts/verify.sh`) inside a Wot workspace where `wot-git-shim` shadows `git`, set `WOT_REAL_GIT_BIN` to your real `git` executable (`scratch_paths` in `.wot/config.toml` restricts passthrough to build/vendor directories such as `formal/.vendor/` and `formal/math/.lake/`).
- **External contributors (GitHub mirror):** Fork `https://github.com/p-j-r/nyx`, target `main` via a feature branch and pull request (`git clone https://github.com/p-j-r/nyx.git`).
- Keep changes focused and include tests for bug fixes and new physics/geometry features.
- External PRs require maintainer approval and passing `Tier 1: PR Fast Gate` checks on Linux and Windows.

## Licensing of Contributions

`nyx` is dual-licensed under **AGPL-3.0-only OR LicenseRef-nyx-Commercial** (see `LICENSE` and `NOTICE`), while ported solver/mesher modules in `crates/femcore` remain under BSD-2-Clause.

By submitting a pull request, you confirm that your contribution is your original work (or that you have the right to submit it) and agree that it may be distributed under the repository's dual licence (AGPL-3.0-only and commercial licences offered by the copyright holder), or BSD-2-Clause for files under BSD-2-Clause modules.
