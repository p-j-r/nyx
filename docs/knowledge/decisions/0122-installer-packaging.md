---
type: decision
id: "0122"
status: active
owned_files:
  - crates/nyx-install/src/lib.rs
  - crates/nyx-install/src/bundle.rs
  - crates/nyx-install/src/tx.rs
  - tools/package_dist.sh
  - .github/workflows/release.yml
---
# 0122: Cross-Platform Standalone Installer, Packager & `--omit-worker`

## Decision
`nyx-install` provides a pure-Rust cross-platform installer (`nyx-setup`, also bundled as `nyx-uninstall`) and deterministic bundle packager (`nyx-pack`), producing split installs, `.zip`, macOS `.dmg`, and PE Authenticode-safe self-extracting installers (`NYXINST1` 96-byte 8-byte-aligned trailer).

## Constraints & Rules
- Omit redundant `nyx-worker` (`--omit-worker`, cutting ~60 MB on Windows) because `nyx --job` and `nyx-mcp --job` embed the exact same worker entrypoint (`nyx-worker` stays dev/test-built in `vvuq-ci.yml`).
- Release packaging uses `[profile.dist]` (`lto = "thin"`, `strip = "symbols"`), preserving `[profile.release]` (`strip = "debuginfo"`) for readable panic backtraces.
- Preserve macOS `_CodeSignature` (no Mach-O trailer mutation; external receipt), LIFO rollback (`install-journal.jsonl`), symlink/poison-prefix denylists, and configurable workspace precedence (`CLI` > `NYX_WORKSPACE` > `config.json` > default).
