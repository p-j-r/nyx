---
type: reference
status: active
crate: workspace
owned_files:
  - .github/workflows/vvuq-ci.yml
  - .github/workflows/formal-ci.yml
  - .github/workflows/pages.yml
  - tools/vvuq_ci.sh
  - tools/vvuq_ci.ps1
  - tools/vvuq_telemetry.py
  - formal
  - website/site-prep
do_not_touch:
  - crates/geom/golden
tests:
  - cargo test --release -p nyx-engine --locked --test layering --test contracts --test api_docs
  - python3 tools/vvuq_telemetry.py --dry-run
decisions:
  - ../decisions/0010-golden-and-vvuq-oracles.md
  - ../decisions/0134-github-pages-confidentiality.md
  - ../decisions/0147-security-supply-chain.md
  - ../decisions/0155-formal-verification-tiers.md
---
# VVUQ Verification Tiers, Formal Proofs & Website Confidentiality Gate

## Entry Points
- CI & scripts: `.github/workflows/{vvuq-ci,formal-ci,formal-release,pages}.yml` · `tools/vvuq_ci.{sh,ps1}` · `tools/vvuq_telemetry.py`
- Formal: `formal/{core,math,binary,harnesses,scripts}/` · Website: `website/site-prep/`

## Invariants
- All GitHub Actions are pinned to full 40-hex commit SHAs; supply chain checked by `cargo tree` + `deny.toml` + `cargo audit`.
- PR formal CI checks fast Lean 4 `core` (`--paranoid`) + `math` + `nyx-fv-vectors`; heavy AArch64 Track A ELF digest checks run on schedule & `formal-release.yml` with zero path bypasses.
- `website/site-prep --check` fails closed on restricted tokens (`EXPECTED_COMMAND_COUNT` / `EXPECTED_CATALOG_HASH` in `api.rs`).
- Phase 4 consolidates CI onto single `[profile.ci]` + ~25 test binaries + `workflow_call` release gating.
