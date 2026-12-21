# Changelog

All notable user-facing changes to `nyx` are documented in this file.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Fixed
- Bundled `nyx-setup` alongside `nyx-uninstall` in release archives, installers, and macOS `.dmg` payloads so post-install commands (`nyx-setup doctor|status|update`) and GUI **Install update** work in place.
- Added fallback from `nyx-setup` to `nyx-uninstall` during GUI self-update, Windows temp-dir evacuation during `nyx-setup update`, and changed the browser fallback URL to `https://nyxart.org/install/`.
- Included `LICENSE` and `NOTICE` in the `nyx-photonics` Python wheel and sdist, and included BSD-2-Clause license texts under `docs/ports/` in native bundles.
- Synced `python/src/nyx/__init__.pyi` with `python/src/nyx/_client.py`, added `rpc_protocol.v1.json`, and updated `nyx-connect disconnect all`, CLI `--help`/`-V` handling, unknown GUI flag rejection, and installed `examples/` path lookup for `nyx --batch`.
- Removed obsolete `ADR 0134` token rewriting in `website/site-prep` and synced website metadata (`155` commands, `47` materials, `16` crates) and `/releases/latest` fetch logic.
- Updated `CITATION.cff`, `docs/HOW_IT_WORKS.md`, `docs/README.md`, `docs/ports/` links, and archived historical memos into `docs/history/`.
- Filtered `THIRD_PARTY_NOTICES.txt` to normal runtime dependencies and pinned `.zip` entry timestamps for reproducible packaging.

### Added
- Root `CHANGELOG.md`, `CODE_OF_CONDUCT.md`, and `.github/dependabot.yml`.
- Windows `VS_VERSION_INFO` resources for `nyx.exe` and `nyx-setup.exe`.

## [0.8.1] - 2026-12-20

### Fixed
- Resolved nonlinear `chi3` / XPM residual compensation and preserved Newton `f0` in `nyx-ems`.
- Fixed Brillouin and SBS audit bugs (`N5`–`N9`), documentation/contract updates (`N1`–`N4`, `N10`–`N11`), and added FDTD documentation and `21_soi_fdtd_pulse.nyx.json`.
- Fixed `arnoldi_real` restart thrashing, 24-thread contention, and COLAMD LU false singularity in `femcore`.
- Kept `>100k` DOF COLAMD LU regression test within 7 GB CI runner memory budgets and serialized Tier 3 ignored tests.
- Restored `nyx-fv-mixed` AArch64 ELF lock matching Ubuntu 24.04 CI and stabilized `check_topo` timing checks.

## [0.8.0] - 2026-12-18

### Added
- Pure-Python `nyx-photonics` RPC client wheel and sdist with length-prefixed binary array framing.
- Interior unilateral Huygens wave ports, backward SBS transpose, `q_leak` guard, sapphire crystal cuts, and `nyx-storage` v5 `L4ShuffleDeflatePacked` default.
- Auditable VVUQ tree-hash reuse gate and Tier 1 Python wheel smoke test.
- Krylov continuation, mixed cladding filter, `sms` Sturm window, and `EME` `highest_guided`.

## [0.5.0]

- Expanded multiphysics workbench across photonics, phononics, piezoelectrics, cQED, and thermal simulations.

## [0.3.1]

- Added `nyx-setup` verified in-place upgrades over pinned OS `curl` and `SHA256SUMS.txt`.

## [0.2.0]

- First cross-platform installer bundles (`nyx-setup`, `.dmg`, `.zip`, `SHA256SUMS.txt`).

## [0.1.0]

- Initial public pre-release.
