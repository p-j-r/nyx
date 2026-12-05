---
type: decision
id: "0155"
status: active
owned_files:
  - formal/kernel-lock.json
  - formal/scripts/verify.sh
  - formal/scripts/check-elf-digests.sh
  - .github/workflows/formal-ci.yml
  - .github/workflows/formal-release.yml
---
# 0155: Tiered Lean 4 Formal Verification (`Core`/`Math` PR, `Binary` Release)

## Decision
Separate formal verification into three Lean 4 tracks:
- **PR & Main Gate:** Track C (`formal/core`, zero-Mathlib algebraic invariants `--paranoid` + `TrustedClosure`), Track B (`formal/math`, Mathlib proofs), and `nyx-fv-vectors` differential Rust tests.
- **Release & Schedule Gate:** Track A (`formal/binary`, AArch64 ELF `.text` digest pinning + `arm64-semantics`) runs on weekly schedule, `workflow_dispatch` (`run_binary=true`), and `formal-release.yml` release tags — keeping PR iteration fast without deadlocking `femcore`/`nyx-storage` refactors.

## Constraints & Rules
- `check-elf-digests.sh` enforces uniform exact `.text` verification across all checkout paths (zero host-specific bypasses), using `--remap-path-prefix="$REPO_ROOT"=/nyx` during `--repair`.
