---
type: reference
status: active
crate: nyx-install
owned_files:
  - crates/nyx-install/src
  - crates/nyx-install/tests
  - tools/package_dist.sh
  - .github/workflows/release.yml
do_not_touch:
  - crates/femcore/src
tests:
  - cargo test --release -p nyx-install --locked --test contracts --test license_audit --test hermetic_tx --test e2e_smoke
decisions:
  - ../decisions/0013-pure-rust-default.md
  - ../decisions/0100-dual-license.md
  - ../decisions/0122-installer-packaging.md
  - ../decisions/0157-compute-profiles-and-multi-slot-queue.md
---
# Cross-Platform Installer & Bundle Packager (`nyx-install`)

## Entry Points
- `crates/nyx-install/src/{lib,bundle,tx,safety,notices,discovery,gui,tokens}.rs` · `crates/nyx-install/src/bin/{nyx-pack,nyx-setup}.rs`

## Invariants
- Default `nyx-install` build has zero `-sys` / `wgpu` / `eframe` deps (`license_audit.rs`); optional `--features gui` builds `nyx-setup`.
- `NYXINST1` 96-byte 8-byte-aligned PE trailer leaves Windows Authenticode certificates intact; macOS uses `.dmg` external receipts without mutating `_CodeSignature`.
- An install that signs the macOS bundle (every bundle without a Developer ID signature) records the signed files in the manifest, so uninstall recognises and removes them; a program the user replaced is still kept unless `--force` is given.
- Never calls `remove_dir_all` on install roots; refuses poison/symlink/overlapping roots; rolls back LIFO via `install-journal.jsonl`.

## Known Limits
- Phase 1 defaults `nyx-pack` to `--omit-worker` and adds `[profile.dist]` (`lto = "thin"`, `strip = "symbols"`).
