---
type: reference
status: active
crate: workspace
owned_files:
  - .github/workflows/vvuq-ci.yml
  - .github/workflows/formal-ci.yml
  - .github/workflows/pages.yml
  - .github/workflows/release.yml
  - tools/vvuq_ci.sh
  - tools/vvuq_ci.ps1
  - tools/vvuq_telemetry.py
  - tools/verify_tutorials_and_benchmarks.py
  - formal
  - website/site-prep
do_not_touch:
  - crates/geom/golden
tests:
  - cargo test --release -p nyx-engine --locked --test layering --test contracts --test it -- api_docs::
  - python3 tools/vvuq_telemetry.py --dry-run
decisions:
  - ../decisions/0010-golden-and-vvuq-oracles.md
  - ../decisions/0134-github-pages-confidentiality.md
  - ../decisions/0147-security-supply-chain.md
  - ../decisions/0155-formal-verification-tiers.md
---
# VVUQ Verification Tiers, Formal Proofs & Website Confidentiality Gate

## Entry Points
- CI & scripts: `.github/workflows/{vvuq-ci,formal-ci,formal-release,pages,release}.yml` · `tools/vvuq_ci.{sh,ps1}` · `tools/vvuq_telemetry.py` · `tools/verify_tutorials_and_benchmarks.py`
- Formal: `formal/{core,math,binary,harnesses,scripts}/` · Website: `website/site-prep/`

## Invariants
- All GitHub Actions are pinned to full 40-hex commit SHAs; supply chain checked by `cargo tree` + `deny.toml` + `cargo audit` (installed via `taiki-e/install-action` on Linux).
- PR formal CI checks fast Lean 4 `core` (`--paranoid`) + `math` + `nyx-fv-vectors`; heavy AArch64 Track A ELF digest checks run on schedule & `formal-release.yml` with zero path bypasses.
- Tier 1 builds its tests in one `cargo test --workspace --exclude nyx --no-run` call, and every later call names the same packages and picks tests by module name. A call with its own `-p` set resolves other features for shared dependencies and compiles them again.
- `website/site-prep --check` fails closed on restricted tokens (`EXPECTED_COMMAND_COUNT` / `EXPECTED_CATALOG_HASH` in `api.rs`).
- Phase 4 consolidated CI onto single `[profile.ci]` (`opt-level = 2` + debug/overflow checks on PRs) + 29 integration test binaries (`tests/it/main.rs`) + deduplicated Tier 3 self-spawning determinism matrix + `workflow_call` release gating in `release.yml`.
