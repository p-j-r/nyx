# 155. AlphaProof-Style Lean 4 Formal Verification (`formal/`)

Date: 2026-12-01

## Status

Accepted. Extends ADR 13, ADR 19, ADR 131, ADR 132, ADR 133, ADR 147, ADR 148, and ADR 149.

## Context

`p-j-r/nyx` enforces Tier 1–3 VVUQ checks (`cargo-deny`, `cargo-audit`, layering contracts, Kani bounded harnesses `K1`–`K3`, Miri, and `bolero` fuzzing in `vvuq-ci.yml`). Those dynamic and bounded tools leave two structural assurance gaps:

1. **Unbounded algebraic & numerical kernel properties (Track C):** Bounded model checking cannot establish exact rational polynomial identities, partition-of-unity/convex-hull guarantees, discrete linear-system error propagation bounds (`‖M⁻¹‖_∞ = 10` on the 20-node cubic Bezier Lagrange inversion), or unbounded simplicial subdivision coverage over all parameterizations in `crates/femcore`.
2. **Compiler & target-binary machine-code preservation (Track A):** Source-level proofs or finite property tests do not establish that compiled AArch64 machine code emitted by `rustc 1.99.1` + LLVM preserves separation-logic memory safety, panics only where guarded (`perm < 6` on `d3_apply`), handles calling-convention / stack / SIMD register transfers, and refines algebraic $S_3$/$D_4$ face-canonicalization invariants across unmodified `crates/femcore::mesh::{mixed, cells}` routines.

To avoid duplicating Rust kernel code into unlinked verification mirrors (VVUQ v2 decision) and to keep trusted auditing crisp (`std3` axioms only), `nyx` adopts DeepMind's AlphaProof Code architecture (`google-deepmind/code-verification`, pinned commit `8c8d371f1962ac73435c8eb148678991f5c3470d`) isolated under `formal/`.

## Decision

* **Isolated 3-package Lean 4 workspace (`formal/`, toolchain `leanprover/lean4:v4.35.0`):**
  * `formal/lakefile.toml` (`name = "nyx-formal"`) binds standalone `formal/core/` (`NyxCore`, zero `Mathlib`, zero `arm64-semantics`) and `formal/binary/` (`NyxBinary`, zero `Mathlib`, uses sparse `arm64-semantics` vendored at gitignored `formal/.vendor/code-verification`) inside a single working directory so strict `bubblewrap` `lake comparator` can replay challenge and solution modules hermetically, while standalone `formal/math/` (`NyxMath`) isolates `mathlib4` `v4.35.0` behind `lake exe cache get`.
  * Standalone monomorphization harnesses under `formal/harnesses/` (`nyx-fv-mixed`, `nyx-fv-storage`, `nyx-fv-curve3fp`, `nyx-fv-vectors`) are excluded from root `[workspace]` (`Cargo.toml`) so ADR 26's 15-crate `ALLOWED` DAG in `crates/nyx-engine/tests/layering.rs` remains untouched while unmodified `femcore` and `nyx-storage::budget_core` routines are extracted to AArch64 static musl ELFs (`strip = "debuginfo"` retaining `.symtab`, digests pinned in `formal/kernel-lock.json` and checked by `formal/scripts/check-elf-digests.sh`).
* **Two-tier floating-point honesty:**
  * Track C (`NyxCore.Specs.Bernstein3`) proves exact `Rat` mathematical theorems plus explicit floating-point margin propagation (`bernstein3_convex_hull_fp_margin`, `bernstein3_lagrange_inversion_error_bound`), refusing to claim IEEE-754 bit-exactness from rational algebra alone.
* **6-Layer Anti-Spec-Hacking Governance:**
  * Every headline theorem pairs a clean specification module (`Specs/*`), separate proof synthesis (`Proofs/*`), thin public theorem re-export (`Theorems/*`), minimal `sorry`-stubbed challenge (`Challenge/*`), independent `lake comparator` kernel replay (`std3` axioms `propext`, `Quot.sound`, `Classical.choice` only; 6-kernel `--paranoid` on `core/`), `TrustedClosure.lean` Rule 5 closure audit (zero proof/test/`ProofLib` constants unfolded in spec closures; C1 repo TCB `<= 300`, A4 repo TCB `<= 500` code lines), SHA-256 ELF provenance (`file_bytes%`), non-vacuity witnesses, and formal mutation / bounds-check panic disproofs (`Tests/*`).
* **POSIX Bash only & zero Rust Tier 1 blocking:**
  * All `formal/scripts/*.sh` entrypoints are POSIX Bash (zero `.py` files under `formal/`, matching ADR 13 and `.gitignore`).
  * `.github/workflows/formal-ci.yml` (with `.github/workflows/formal-release.yml` on `v*` tags) uses 40-hex SHA-pinned Actions (ADR 147), triggers on `formal/**`, verified Rust paths, nightly `schedule`, and `workflow_dispatch`, and does not gate unrelated Tier 1 Rust/UI/website PRs.

## Consequences

* **What becomes true:**
  * `docs/vvuq/PROOF_BUDGET_REPORT.md` records green Gate `G-01`–`G-10` verification across Phases 0–3 (`40` `NyxCore` headlines, `33` `NyxBinary` headlines, and `32` `NyxMath` headlines = `105` audited theorems total; `std3` only; `0` Rule 5 violations; C1 repo TCB `209 <= 300`; A4 `143`, A1-pure `191`, C1-FP `138 <= 500`).
  * `bash docs/architecture/check_code_to_adr.sh` covers `formal/*` and `.gitattributes` cleanly while ignoring `.lake/`, `formal/.vendor/`, and `.GeneratedLean/` in its `find` fallback.
* **Bounded claim & explicit non-goals:**
  * Track C proofs apply to exact `Rat` specifications (paired with explicit margin bounds) rather than unguarded `f64` codegen; Track A proofs verify the exact SHA-256-pinned `aarch64-unknown-linux-musl` binary image under single-threaded `arm64-semantics` user-mode semantics with explicit `panic_bounds_check` extern modeling, not x86_64/Windows/macOS codegen or concurrent threading.

## Code

`formal/*`, `.gitattributes`, `.github/workflows/{formal-ci,formal-release}.yml`, `docs/vvuq/{ALPHAPROOF_CODE_REFERENCE,ALPHAPROOF_FV_PLAN_EGM_REFINED,PROOF_BUDGET_REPORT}.md`, `docs/architecture/check_code_to_adr.sh`, `Cargo.toml`, `.gitignore`, `NOTICE`, `AGENTS.md`.
