# `nyx` AlphaProof Code Formal Verification Plan (v2 — EGM Refined)

> **Supersedes:** [ALPHAPROOF_NYX_PLAN_V1.md](file:///C:/Users/robin-adm/.gemini/antigravity/brain/845c76e5-22bc-4cd6-b3a1-081c06a673bf/ALPHAPROOF_NYX_PLAN_V1.md)  
> **Companion Reference:** [ALPHAPROOF_CODE_REFERENCE.md](file:///C:/Users/robin-adm/.gemini/antigravity/brain/845c76e5-22bc-4cd6-b3a1-081c06a673bf/ALPHAPROOF_CODE_REFERENCE.md)  
> **Verified Repository Baseline (`nyx` v0.3.1):** `15` workspace crates (`Cargo.toml:3-19`), Rust `1.99.1` (`rust-toolchain.toml:2`), `134` ADRs indexed through `0148` (`docs/architecture/ADR_INDEX.md:140`; next free = **`0149`**), `378` rows in `docs/architecture/CODE_TO_ADR.md`, existing CI formal gates (`10` Kani proofs `K1–K3`, 3-mode nightly Miri, `11` Bolero LibFuzzer targets, Proptest, ASME 6-pillar VVUQ).  
> **Document Structure:** **Part I** records the 8-persona Expert Group Meeting (EGM) audit of Plan v1, deduplicated findings, binding decisions (zero open forks), TRIZ contradiction resolutions, and live codebase corrections. **Part II** is the standalone, self-contained v2 engineering specification.

---

## Table of Contents

- **PART I — EGM Multi-Agent Review Synthesis & Refinement Ledger**
  - [P1.1 Persona Audit Matrix](#p11-persona-audit-matrix)
  - [P1.2 Deduplicated Cross-Referenced Findings Table (P0 / P1 / P2)](#p12-deduplicated-cross-referenced-findings-table-p0--p1--p2)
  - [P1.3 Binding Architectural Decisions & YAGNI Cuts](#p13-binding-architectural-decisions--yagni-cuts)
  - [P1.4 TRIZ Contradiction Resolutions Matrix](#p14-triz-contradiction-resolutions-matrix)
  - [P1.5 Codebase, Edge-Case & Toolchain Corrections Ledger](#p15-codebase-edge-case--toolchain-corrections-ledger)
  - [P1.6 v1 to v2 Delta Summary](#p16-v1-to-v2-delta-summary)
- **PART II — Authoritative Refined AlphaProof Code Plan for `nyx` (v2)**
  - [§0 Notation, Identifier Disambiguation & Dual-Audience Glossary](#0-notation-identifier-disambiguation--dual-audience-glossary)
  - [§1 Executive Summary, VVUQ v2 Reconciliation & Track-Stratified TCB](#1-executive-summary-vvuq-v2-reconciliation--track-stratified-tcb)
  - [§2 Stage A & B: Standalone WSL2 Prototype & 10 Binary Satisfaction Gates](#2-stage-a--b-standalone-wsl2-prototype--10-binary-satisfaction-gates)
  - [§3 Stage C & Phase 0: Clean Branch, 3-Package Diamond Layout, Governance & CI](#3-stage-c--phase-0-clean-branch-3-package-diamond-layout-governance--ci)
  - [§4 Standardized 6-Field Theorem Contracts (Prototype & Phases 1–3)](#4-standardized-6-field-theorem-contracts-prototype--phases-13)
  - [§5 Right-Sized Multi-Agent Campaign Protocol & Blind Critic Governance](#5-right-sized-multi-agent-campaign-protocol--blind-critic-governance)
  - [§6 Single-Owner Phased Roadmap, Traceability Matrix & Verified Commands](#6-single-owner-phased-roadmap-traceability-matrix--verified-commands)

---

# PART I — EGM Multi-Agent Review Synthesis & Refinement Ledger

## P1.1 Persona Audit Matrix

Eight specialized EGM review personas audited Plan v1 directly against the live `p-j-r/nyx` v0.3.1 repository and DeepMind's Signal artifacts (`Formal_Verification_of_Signal_4.pdf`, `code_verification_README.md`, `comparator_README.md`, `TRUSTED_BASE.md`, `Arm64_Syntax.lean`).

| Persona | Primary Audit Lens | Finding Profile | Decisive Findings Adopted in v2 |
|---|---|---|---|
| **`egm-codebase-details`** | Exact file/line, visibility, CI, glob rules & layering | `8 P0`, `5 P1`, `3 P2` | Caught `.gitignore` blocking `*.py` (`check_deps.py`), `check_code_to_adr.sh:20-25` banning `**`/`*/*` and failing on dead rows, `nyx-fv-harness` needing standalone `[workspace]`, `1.98.1` vs `1.99.1` MSRV mismatch, `curve3.rs:59` `TET_FACES` reversed vs `fem.rs:577`, non-`pub` + `anyhow` A1/A2/A3 fns, generic `#[inline]` A4 fns + `d3_apply` panic on `perm >= 6`, and 40-hex SHA CI pinning. |
| **`egm-design`** | Soundness, TCB, Pollack consistency & real bugs | `4 P0`, `3 P1`, `3 P2` | Exposed AArch64-vs-shipped-target (`x86_64` Windows/Linux/Darwin) and dead `#[cfg(windows)]` gap; exposed real FP rounding/cancellation issues in `curve3.rs`/`fem.rs` (Pollack inconsistency for pure-$\mathbb{R}$ proofs); proved $D_4$ orbit-invariance fails on equal keys in `mixed.rs`; discovered real bugs in `archive.rs:78` (`.trim_end_matches(' ')`), `path_guard.rs:48,116` (`0x7F` DEL), and `reader.rs:834-988` (`0` overflow order & negative `tail[i]` clamping). |
| **`egm-implementation-readiness`** | Build, Lake, `bwrap`/`landrun`, WSL2 ext4 & Cargo | `6 P0`, `4 P1`, `3 P2` | Identified Ubuntu 26.04 AppArmor blocking `lake comparator`'s `bwrap` (fix + `landrun` fallback); prevented 6.5M-LOC clone via SHA-pinned blobless sparse checkout; mandated standalone `[workspace]` + `strip = "none"` + `rust-lld` musl flags; banned `/mnt/c` 9P builds in favor of WSL2 ext4; showed Track C1 (`Bernstein3`) is exact `Rat` algebra provable without Mathlib. |
| **`egm-zoom-out`** | ROI, YAGNI cuts & maintenance cost | `5 P0`, `4 P1`, `3 P2` | Cut low-ROI/redundant binary targets A2 (`archive`) & A3 (`material_fetch`/`path_guard`); routed `fdtd::grid` to 20-line Kani `K4`; cut `femcore::section` & standalone `tree_reduce_sum`; physically isolated Mathlib from binary proofs; decoupled binary CI from Tier 1/2 Rust PRs; right-sized 40–80 agents down to 5–7 agents + deterministic Gatekeeper script. |
| **`egm-inventive-catalyst`** | TRIZ contradictions & leverage | `3 P0`, `3 P1`, `2 P2` | Designed 3-Package Diamond Lake split (`Core` ← `{Binary, Math}`), Functional Core / Imperative Shell `#[repr(u8)]` decoupling without duplicating logic, hybrid Mathlib + `Float.lean` scalar guards for `curve3`/`eme`, `kernel-lock.json` `.text` SHA-256 fast-path, and cross-ISA differential test bridge. |
| **`egm-comprehension`** | Dual-audience clarity (Rust/FEM ↔ Lean 4) | `5 P0`, `6 P1`, `4 P2` | Eliminated 4-way/5-way terminology collisions (`kernel`, `tier`, `spec`, `model`, `contract`, `verified`), reconciled Plan v2 explicitly with VVUQ v2 `§P1.3 #1` (Verus/Creusot cut), added Track-Stratified TCB table + concrete 5-minute theorem readouts, and stratified Windows vs WSL2 onboarding traps. |
| **`egm-structural`** | Repo layout, ADR/CODE_TO_ADR, GFM & stage ownership | `4 P0`, `4 P1`, `2 P2` | Removed `.py` tooling (ADR 13), added `.lake/`/`.vendor/`/`.GeneratedLean/` exclusions to `.gitignore` and `check_code_to_adr.sh:95`, cut `formal/harnesses/` shadow crate bloat or isolated it cleanly without breaking `layering.rs`, mapped `formal/*` to single ADR `0149` row + existing row appends, and separated `.github/workflows/formal-ci.yml`. |
| **`egm-style`** | Quantitative rigor, bounded claims & binary gates | `5 P0`, `4 P1`, `3 P2` | Reconciled paper (`39` hooks, `95k` GeneratedLean, `7,532` LOC) vs repo (`0` non-panic hooks, `0` Tier-3b lines, `v4.35.0`, `6,763` closure code lines); replaced vague "if satisfied" with 10 binary `AND` gates (`G-01..G-10`); banned overclaims; mandated standardized 6-field Theorem Contract blocks. |

---

## P1.2 Deduplicated Cross-Referenced Findings Table (P0 / P1 / P2)

### P0 — Critical Blockers (Soundness, Governance, Build & Scope)

| ID | Finding | Attribution | Verified Evidence | Binding Resolution in v2 |
|---|---|---|---|---|
| **F-P0-01** | **`.py` tooling forbidden by `.gitignore` & ADR 13; `.lake`/`.vendor`/`target` unignored; `check_code_to_adr.sh` rejects `**` and `*/*` and fails on dead rows** | `codebase-details` (P0-1,2), `structural` (S-P0-01..03), `impl-readiness` (P0-4,5) | `.gitignore:2,13-15,45`; `check_code_to_adr.sh:20-25,82-125`; `adr/0013` | Delete `check_deps.py` (use Lean 4 `TrustedClosure.lean` + POSIX `verify.sh`). Add `/formal/**/.lake/`, `/formal/.vendor/`, `/formal/.GeneratedLean/`, `/formal/harnesses/*/target/` to `.gitignore` (keeping `lake-manifest.json` tracked) + update `check_code_to_adr.sh:95`. Land `docs/architecture/adr/0149-*.md` + `ADR_INDEX.md` + `.gitattributes` + single `formal/*` row in `CODE_TO_ADR.md` atomically. |
| **F-P0-02** | **`layering.rs` & root `Cargo.toml` reject new crates inside `[workspace]`, while `strip = "debuginfo"` drops `.symtab` needed by `rust-obj2lean`** | `codebase-details` (P0-3,4), `impl-readiness` (P0-1), `structural` (S-P0-04) | `Cargo.toml:3-40`; `layering.rs:87-134`; `website/site-prep/Cargo.toml:8-9` | Keep 15-crate `ALLOWED` DAG untouched. Isolate the tiny Track A monomorphization harness (`formal/harnesses/nyx-fv-mixed/`) with standalone `[workspace]` + root `exclude`, `rustc 1.99.1`, `opt-level = 2` (or `3`), `codegen-units = 1`, `panic = "abort"`, and **`strip = "none"`**. Do NOT touch root `rust-toolchain.toml`. |
| **F-P0-03** | **Low-ROI / impossible binary targets (`material_fetch`, `path_guard`, `archive`) + `anyhow`/`format!`/`#[cfg(windows)]` bloat** | `zoom-out` (ZO-P0-1,2), `design` (P0-1,3), `codebase-details` (P0-5,6,7) | `reader.rs:833-996`; `archive.rs:63-125`; `path_guard.rs:31-123`; `release.yml:31-55` | **Cut A2 (`archive`) & A3 (`material_fetch`/`path_guard`)** from Track A (covered by Bolero/Miri; log bugs found for Phase 1 Rust fixes). **Cut `fdtd::grid`** from Lean 4 (route to 20-line Kani `K4`). **Cut `section` & standalone `tree_reduce_sum`**. Focus Track A on **A4 (`mixed.rs` $D_3$/$D_4$)** in Phase 0 and decoupled `#![no_std]` **`#[repr(u8)]` A1-pure (`nyx-storage` budgets)** in Phase 1. Reframe Track A TCB honestly for AArch64 ELF vs x86_64/Windows. |
| **F-P0-04** | **Mathlib + `arm64-semantics` bundling breaks toolchain/cache alignment & clones 6.5M-LOC `code-verification`** | `zoom-out` (ZO-P0-3), `inventive` (C5), `impl-readiness` (P0-3, P1-1), `structural` (S-P0-03) | `TRUSTED_BASE.md:133,206`; `Arm64_Syntax.lean` | Split into **3-Package Diamond Lake Layout**: `formal/core/` (zero Mathlib, zero `arm64-semantics`: C1 `Bernstein3` over `Rat`, B1/B2 specs, `TrustedClosure.lean`), `formal/binary/` (zero Mathlib, uses `arm64-semantics` via SHA-pinned blobless sparse checkout into `formal/.vendor/code-verification/`: A4 & A1-pure), and `formal/math/` (Phase 2+ ONLY — Mathlib via `lake exe cache get`). |
| **F-P0-05** | **Track A4 & Track C1 domain edge cases and Track C IEEE-754 Pollack inconsistency** | `design` (P0-2, P1-1), `style` (P0-4), `codebase-details` (P0-8, P1-1) | `mixed.rs:145-205`; `cells.rs:117-126`; `curve3.rs:52-71,389-525`; `fem.rs:311-365,577` | In **A4**: require `perm < 6` on `d3_apply`, quantify `pairwise_distinct` for $D_3$/$D_4$ orbit uniqueness, and prove unconditional `d4_apply_dihedral == canonical_quad_face`. In **C1**: use `curve3.rs:59` `TET_FACES` (not `fem.rs:577`), exclude Barsoum QP cells, include exact 1→8 subdivision cover, and split **Layer C-Math ($\mathbb{Q}/\mathbb{R}$)** from **Phase 2 Layer C-FP (`Float.lean` rounding guard)** — never claim $\mathbb{Q}/\mathbb{R}$ proofs certify `f64` roundoff. |
| **F-P0-06** | **WSL2 `/mnt/c`, Ubuntu 26.04 AppArmor `bwrap`, `ulimit`, `LEAN_NUM_THREADS`, and self-grading Gatekeeper risks** | `impl-readiness` (P0-2,6), `comprehension` (C-P0-05, C-P1-03), `design` (P0-4) | WSL2 Ubuntu 26.04, `CONFIG_SECURITY_LANDLOCK=y`, `comparator_README.md:69-101` | Run prototype strictly on WSL2 `ext4` (`~/nyx-fv-proto`), enforce `ulimit -S -s 524288`, size `LEAN_NUM_THREADS` to RAM (`<= 8` on 47 GiB), install/configure `bwrap` (or fallback to `landrun`), and enforce 6-layer anti-spec-hacking Gatekeeper (`SPEC_BASELINE_SHA` read-only freeze, deterministic `lake comparator` + `TrustedClosure` Rule 5, `std3` only, non-vacuity + formal mutation disproof). |
| **F-P0-07** | **Paper-vs-Repo metric confusion, vague "if satisfied" trigger, overclaims & VVUQ v2 Verus-cut contradiction** | `style` (P0-1,2,3,5), `comprehension` (C-P0-01..04) | `TRUSTED_BASE.md` (`b62b68b0`); `VVUQ_VERIFICATION_PLAN_EGM_REFINED.md` `§P1.3 #1` | Reconcile paper vs `CliElfLib` snapshot (`v4.35.0`, `0` non-panic hooks, `0` Tier-3b lines); replace "if satisfied" with **10 binary `AND` gates (`G-01..G-10`)**; ban overclaims via bounded per-track claim templates; enforce §0 disambiguation table; explain explicitly why unmodified-binary/Mathlib Lean 4 complements VVUQ v2 without Verus leaf mirrors. |

### P1 — High-Priority Fixes

| ID | Finding | Attribution | Binding Resolution in v2 |
|---|---|---|---|
| **F-P1-01** | **Right-sized multi-agent topology & CI decoupling** | `zoom-out` (ZO-P0-4,5), `structural` (S-P1-01) | Cut 40–80 agents/Team Leads to **5–7 agents** (Spec-Writer + Cross-Family Reviewer -> 1 Architect-Orchestrator + 2–4 single-writer Workers + 1 Integrator + 1 Blind Critic + **deterministic non-AI Gatekeeper script**). Put Lean CI in separate 40-hex SHA-pinned `.github/workflows/formal-ci.yml` (never blocking Tier 1/2 Rust PRs). |
| **F-P1-02** | **Real bugs uncovered during EGM audit of `nyx` targets** | `design` (P0-2, P1-2,3) | Log verified bugs for Phase 1 Rust remediation PRs (outside Phase 0 prototype): `archive.rs:78` missing `.trim_end_matches(' ')`, `path_guard.rs:48,116` missing `0x7F` DEL, `reader.rs:834-988` zero-order overflow & negative `tail[i]` clamping, and `curve3.rs:481`/`fem.rs:311-365` zero FP guard & unshifted `dx_dlam` & `NaN` threshold. |
| **F-P1-03** | **`C3` (`rt.rs` Prager–Synge) Mathlib Sobolev risk & `C4` split** | `zoom-out` (ZO-P1-1, P2-3), `codebase-details` (P1-3) | Narrow `C3` to abstract Hilbert-space hypercircle + Loewner PSD consequence (Phase 3); split `C4` into `C4a` (Cayley $Z \to S$, Phase 2) and `C4b` (Craig–Bampton SPD Schur, Phase 2); state `C2` (`eme.rs`) over exact unregularized `ℂ` (excluding `1e-13` `solve_with_reg`). |
| **F-P1-04** | **Standardized 6-field Theorem Contracts, `C-FP` & `NOTICE` Apache-2.0 attribution** | `style` (P1-1..3), `inventive` (P1-2), `codebase-details` (P1-5) | Require 6-field Theorem Contract on all headlines; document Apache-2.0 provenance in `NOTICE` for any files adapted from `google-deepmind/code-verification` (`TrustedClosure.lean`, `trusted-closure.sh`); defer `kernel-lock.json` ELF digest fast-path & cross-ISA test to Phase 1. |

### P2 — Polish & Hygiene

| ID | Finding | Attribution | Binding Resolution in v2 |
|---|---|---|---|
| **F-P2-01** | **Strict single-owner stage/phase deliverables + GFM hygiene + doc sync** | `structural` (S-P1-02, S-P2-01,02), `style` (P2-1..3), `comprehension` (C-P2-01..04) | Assign each deliverable to exactly one stage/phase; keep zero raw `|` in table cells, multiline `$$`, zero LaTeX in headings, section-opening `> **User Impact:**` callouts; update `AGENTS.md`, `docs/README.md`, and `docs/architecture/README.md` when landing Phase 0. |

---

## P1.3 Binding Architectural Decisions & YAGNI Cuts

1. **Zero Workspace Crate Pollution:** Preserve `nyx`'s 15-crate `ALLOWED` DAG (`layering.rs:16-46`). Place any Track A monomorphization harness under `formal/harnesses/` with its own `[workspace]` and root `Cargo.toml` `exclude`.
2. **3-Package Diamond Lake Split (`Core` ← `{Binary, Math}`):** Never bundle Mathlib into binary/combinatorial proofs. `formal/core/` stays zero-Mathlib (`< 60 s`); `formal/binary/` imports `arm64-semantics` via SHA-pinned sparse checkout (`< 5–15 min`); `formal/math/` (Phase 2+) uses `lake exe cache get`.
3. **Ruthless Track Pruning:** Cut A2 (`archive`), A3 (`material_fetch`/`path_guard`), B4 (`section`), and B5 (`tree_reduce_sum`) from Lean; route `fdtd::grid` to Kani `K4`; decouple Phase 1 A1 (`nyx-storage` budgets) into a zero-alloc `#[repr(u8)]` core; narrow C3 (`rt.rs`) to Hilbert/Loewner algebra in Phase 3.
4. **Functional Core / Imperative Shell for `nyx` Track A Targets:** Extract `anyhow`/`format!`/`Vec`/Unicode out of verified integer/byte functions instead of proving allocator/formatting/backtrace plumbing in AArch64 assembly.
5. **Explicit Track C-Math vs. Track C-FP Separation:** C1 proves exact rational/real Bernstein algebra and 1→8 subdivision over `ℚ`/`ℝ`; floating-point rounding safety requires Phase 2 Layer C-FP (`Float.lean` guard).
6. **Zero `.py` Files in `formal/` & Single-Glob Governance:** Use Lean 4 (`TrustedClosure.lean`) + POSIX Bash (`verify.sh`) instead of `.py` scripts (ADR 13); map `formal/*` to ADR `0149` in `CODE_TO_ADR.md` (zero `**` or `*/*` globs, zero dead rows).
7. **Deterministic Non-AI Gatekeeper & Binary `AND` Prototype Gates:** Branch creation (`feat/alphaproof-formal-verification`) requires all 10 binary `AND` gates (`G-01`..`G-10`) to pass in the standalone WSL2 prototype `~/nyx-fv-proto`.

---

## P1.4 TRIZ Contradiction Resolutions Matrix

| Contradiction | TRIZ Principle | Binding Resolution |
|---|---|---|
| Zero-duplication production binary vs. `anyhow`/`core::fmt`/`faer` bloat | Segmentation + Extraction | Monomorphization harness (`formal/harnesses/nyx-fv-mixed/`) calling `femcore` directly + in-place `#[repr(u8)]` pure cores (`reader.rs` Phase 1) wrapped by thin `anyhow` shell. |
| Exact $\mathbb{R}$ Mathlib theorems vs. IEEE-754 `f64` rounding/cancellation | Inversion + Prior Action | Exact algebra in `NyxCore`/`NyxMath` + (Phase 2) scalar `f64` guard (`b_min - margin > threshold`) and a posteriori passivity check (`I - S^H S`) verified via `Arm64/Trusted/ISA/Float.lean`. |
| Active `v0.3.1` / `rustc` churn vs. brittle assembly proofs | Quarantine + Self-Service | Decoupled `formal-ci.yml` (never blocking Tier 1/2 Rust PRs), `opt-level = 2`, and (Phase 1) `.text` SHA-256 `kernel-lock.json` fast-path. |
| Windows `x86_64` primary target vs. Linux-only `bwrap`/`landrun` + AArch64 ISA | Another Dimension + Local Quality | Level 1 (`Core`/`Math`) runs natively on Windows/Linux; Level 2 (`Binary`/comparator) runs in WSL2 ext4 + Linux CI; Phase 1 differential vector tests compare AArch64-verified output to `x86_64`. |
| Rapid interactive proof iteration vs. Mathlib / `arm64-semantics` cold builds | Diamond Split + Caching | Separate `formal/core/` (seconds), `formal/binary/` (minutes, sparse `arm64-semantics`), and Phase 2+ `formal/math/` (`lake exe cache get`). |

---

## P1.5 Codebase, Edge-Case & Toolchain Corrections Ledger

1. **Lean version:** `google-deepmind/code-verification` pins `leanprover/lean4:v4.35.0` (not `v4.34.0`); core `lake comparator` replaces standalone `leanprover/comparator` from `v4.35.0`.
2. **Rust version:** `nyx` pins `1.99.1` (`rust-toolchain.toml:2`, `rust-version = "1.99"`), while `code-verification` pins `1.98.1`. Track A harness compiles `nyx` crates with **`1.99.1`** + `strip = "none"` (overriding root `[profile.release] strip = "debuginfo"`).
3. **`curve3.rs:59` vs `fem.rs:577` `TET_FACES`:** `curve3.rs:59` defines `[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]` — reversed relative to `fem.rs:577` `[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]`. C1 MUST match `curve3.rs:59`.
4. **`mixed.rs` & `cells.rs` domain guards:** `d3_apply` panics if `perm >= 6` (`mixed.rs:172`); $D_3$/$D_4$ orbit invariance is false on duplicate keys (counterexample `[1,1,3,2]` vs `[1,1,2,3]`), whereas `d4_apply(d4_dihedral_for_keys(q), q) == canonical_quad_face(q)` holds for ALL `[u32; 4]`.
5. **Live `nyx` edge-case defects logged for Phase 1 remediation:** `archive.rs:78` missing `.trim_end_matches(' ')`, `path_guard.rs:48,116` missing `0x7F`, `reader.rs:834-988` `0`-dimension overflow order & negative `tail[i]` clamping bypassing `mode_idx` check, `curve3.rs:481`/`fem.rs:311-365` zero FP margin & unshifted `dx_dlam` & `NaN` threshold exhaustive 37,449-tet walk.

---

## P1.6 v1 to v2 Delta Summary
Plan v2 cuts 4 low-ROI targets (`A2`, `A3`, `B4`, `B5`), offloads `fdtd::grid` to Kani `K4`, splits monolithic `formal/` into the 3-package Diamond Lake workspace (`core`, `binary`, Phase 2+ `math`), replaces `check_deps.py` with Lean/Bash, isolates CI in `.github/workflows/formal-ci.yml`, replaces 40–80 agents with 5–7 agents + deterministic script Gatekeeper, and gates branch creation on 10 binary `AND` criteria (`G-01..G-10`).

---

# PART II — Authoritative Refined AlphaProof Code Plan for `nyx` (v2)

## §0 Notation, Identifier Disambiguation & Dual-Audience Glossary

> **User Impact:** Disambiguating overlapping engineering and formal-methods terms upfront prevents Rust/FEM maintainers from misinterpreting Lean TCB claims and prevents Lean engineers from writing mathematically false specifications (such as ignoring Barsoum quarter-point singularities or lossless `Q = +∞`).

### §0.1 Identifier Disambiguation Table

| Colliding Term | Mandatory Qualified Usage in Plan v2 |
|---|---|
| `kernel` | Always write **`FEM kernel`**, **`Lean kernel`**, **`Linux kernel`**, or **`script host (`nyx-script/src/kernel.rs`)`**. |
| `spec` | Always write **`ProblemSpec`** (`nyx-physics` JSON envelope) vs. **`Lean spec`** (trusted formal specification). |
| `tier` / `layer` / `track` | Always prefix: **`CI Tier 1–3`**, **`Determinism Tier A/B`**, **`Validated tier`**, **`TCB Tier 1–3`**, **`VVUQ Layer 1–5`**, **`FV Track A–C`**. |
| `verified` / `validated` | Reserve **ASME verification / validation** for numerical/experimental VVUQ; write **`Lean-proved`** or **`kernel-checked`** for formal proofs. |
| `model` | Always write **`FEM/CAD model`**, **`Lean reference model`**, or **`AI model`**. |
| `contract` | Always write **`versioned API contract`** (`VERSIONS.md`) vs. **`extern stub contract`** / **`function contract`**. |
| `P0/P1/P2` | Hyphenated (`F-P0-01`) = audit severity; unhyphenated (`P1`/`P2`) = FEM polynomial degree. |

### §0.2 Essential Dual-Audience Terms
- **`std3` axioms:** Lean's three standard axioms (`propext`, `Classical.choice`, `Quot.sound`). Excludes `sorryAx`, `native_decide`, `bv_decide`, custom axioms, and `@[implemented_by]`/`@[extern]`.
- **Rule 5 (`TrustedClosure.lean`):** Automated check over `.olean` environments proving no headline theorem unfolds any definition from `Proofs/` or `Tests/`.
- **Non-vacuity witness & Mutation disproof:** Every headline theorem requires both a proved witness showing hypotheses are jointly satisfiable on non-trivial inputs and a formal proof `¬ Spec(Mutated)` on a bug-injected target.
- **Barsoum Quarter-Point (QP) vs. Non-QP `CurvedTet`:** QP elements intentionally place mid-edge nodes at `xi_qp in [0.25, 0.50]` so $\det J = 0$ at singular conductor edges (`curve3.rs:10-11, 213-214`); Bernstein positivity certification (`C1`) applies strictly to non-QP elements with `det_s > 0`.

---

## §1 Executive Summary, VVUQ v2 Reconciliation & Track-Stratified TCB

> **User Impact:** `nyx` gains machine-checked proofs for properties that bounded model checking and fuzzing cannot establish (unbounded `∀`-quantified mesh/CSR/budget invariants and exact mathematical FEM kernel theorems), while preserving `nyx`'s existing CI speed and zero-duplication guarantees.

### §1.1 Reconciliation with VVUQ v2 (`§P1.3 #1` Verus/Creusot Cut)
VVUQ v2 cut Verus/Creusot mirrors to eliminate 6 manually maintained `*_core` Rust duplicates. This Lean 4 initiative preserves that rule:
1. **FV Track A (AArch64 ELF Binary):** Compiles *unmodified* workspace Rust crates via a thin monomorphization harness (or decoupled in-place `#![no_std]` core functions called directly by production code).
2. **FV Track B (Unbounded Discrete Models):** Proves properties over unbounded sizes (`∀ n`) for stable combinatorial/CSR specs where Kani's finite unwind caps (`n <= 4`, `nrows <= 6`) cannot reach production scales.
3. **FV Track C (Mathematical Kernel Theorems):** Proves exact `ℚ`/`ℝ`/`ℂ` FEM theorems (`curve3`, `eme`, `network`, `hamiltonian`, `rt`) entirely outside Kani/Miri's expressive domain, paired with differential Rust checks.

### §1.2 Track-Stratified TCB Table & Bounded Claim Templates

| Component | FV Track A (Binary) | FV Track B (Unbounded) | FV Track C (Math) |
|---|---|---|---|
| **TCB Tier 1–2 (Trusted Statements & Unfolded Defs)** | Human-audited (`<= 500` repo code lines target) | Human-audited | Human-audited (`<= 300` repo code lines for C1) |
| **TCB Tier 3a (`arm64-semantics` + `.symtab` labels)** | Trusted (`6,763` closure code lines in Signal; smaller subset used) | 0 LOC (unless backed by Track A) | **0 LOC** |
| **TCB Tier 3b (`GeneratedLean.*`)** | **0 LOC** (under ELF-direct; off-TCB cross-check only) | **0 LOC** | **0 LOC** |
| **`rustc` / LLVM Backend** | **Checked by Lean** (on AArch64 ELF) | Not checked (or via Track A) | N/A |
| **All AI Proofs (`Proofs/`, `ProofLib/`)** | **Checked by Lean (Untrusted)** | **Checked by Lean (Untrusted)** | **Checked by Lean (Untrusted)** |

**Banned Phrases (Across All Docs/ADRs/Comments):** `"mathematically bulletproof"`, `"proves nyx bug-free"`, `"100% formally verified"`, `"eliminates compiler trust for nyx"` (unqualified), `"proves Windows/x86_64 safety"` (from AArch64 ELF), `"proves IEEE-754 exactness"` (from $\mathbb{Q}/\mathbb{R}$ math).

**Mandatory Bounded Claim Templates:**
- **Track A:** *Proves the exact SHA-256-pinned AArch64 Linux static ELF compiled from unmodified `<crate>/<file>` under pinned `rustc <ver>`, target, flags, and single-threaded user-mode `arm64-semantics` (`<sha>`), with explicit panic/syscall hooks (`std3` axioms only). Does NOT verify x86_64/Windows/macOS codegen, multi-threading, or external callers.*
- **Track C:** *Proves `<Theorem>` over exact mathematical structures (`ℚ`, `ℝ`, `ℂ`) under `<Preconditions>` (`std3` axioms only). Does NOT verify Rust transcription fidelity or IEEE-754 `f64` rounding unless paired with an explicit rounding-error bound (e.g., `bernstein3_convex_hull_fp_margin`, `bernstein3_lagrange_inversion_error_bound`) or verified scalar `f64` guard (`Arm64.Trusted.ISA.Float`).*

---

## §2 Stage A & B: Standalone WSL2 Prototype & 10 Binary Satisfaction Gates

> **User Impact:** Validates toolchain speed, RAM footprint, Lean `v4.35.0` `lake comparator`, `arm64-semantics` integration with Rust `1.99.1`, and bug-catching power in an isolated WSL2 ext4 directory (`~/nyx-fv-proto`) **before touching a single file in `p-j-r/nyx`**.

### §2.1 Stage A Prototype Scope (`~/nyx-fv-proto`, Zero Edits to `nyx`)
1. **Environment:** WSL2 Ubuntu 26.04 native ext4 (`~/nyx-fv-proto`), `elan` (`leanprover/lean4:v4.35.0`), `rustup` `1.99.1` with `--target aarch64-unknown-linux-musl,aarch64-unknown-linux-gnu --component rust-src,llvm-tools`, `bubblewrap` (or `landrun` fallback), and SHA-pinned blobless sparse checkout of `google-deepmind/code-verification` (`arm64-semantics/`, `scripts/TrustedClosure.lean`, `scripts/trusted-closure.sh`).
2. **Prototype Target 1 — Track C1 (`core/` — Zero Mathlib):** All 5 `Bernstein3` rational theorems matching `curve3.rs:52-71, 389-514` (partition of unity, basis non-negativity, convex-hull lower bound, 20-node Lagrange inversion exactness, 1→8 Freudenthal/Bey subdivision covering), **plus** `bernstein3_convex_hull_fp_margin` and `bernstein3_lagrange_inversion_error_bound` (`‖M⁻¹‖_∞ = 10` exact rational rounding bounds), plus non-vacuity witness and synthetic mutation disproof (`-5/6` → `-1/2`).
3. **Prototype Target 2 — Track A4 (`binary/` + `harnesses/nyx-fv-mixed/` — Zero Mathlib):** Static `aarch64-unknown-linux-musl` harness calling unmodified `femcore::mesh::mixed::{sorted_tri_face, d3_perm_for_keys, d3_apply, d4_dihedral_for_keys, d4_apply, canonical_quad_by_keys}` and `cells::canonical_quad_face` on `u32`, `rust-obj2lean` extraction + `Arm64`/`ProofLib` machine-code proofs, `S_3`/`D_4` orbit invariants (`pairwise_distinct`), `d3_apply` `perm < 6`, unconditional `d4_apply_dihedral == canonical_quad_face`, non-vacuity witness, synthetic mutation disproof (`prev < next` → `prev <= next`), and 1 recompilation perturbation test.

### §2.2 Stage B Binary `AND` Satisfaction Gates (`PASS := G-01 ∧ ... ∧ G-10`)

| Gate | Exact Binary Criterion | Verification Evidence |
|---|---|---|
| **`G-01`** | Incremental `nyx` prototype build `<= 15 min`; clean `nyx`-only rebuild `<= 10 min`; peak RSS `<= 12 GiB` (`ulimit -S -s 524288`, `LEAN_NUM_THREADS <= 8`). | `/usr/bin/time -v` log in `PROOF_BUDGET_REPORT.md` |
| **`G-02`** | `0` `sorry`, `sorryAx`, `admit`, custom `axiom`, `native_decide`, `bv_decide`, `unsafe`, `@[implemented_by]`, `@[extern]` in `Specs`/`Theorems`/`Proofs`. | Lint + Lean output exit `0` |
| **`G-03`** | `lake comparator` (or documented WSL2 `lean4export` + fresh replay + `landrun` fallback) exits `0`, prints `Your solution is okay!`, enforces `std3` axioms only. | Comparator stdout + exit `0` |
| **`G-04`** | `TrustedClosure` exits `0` with `0` Rule 5 violations; C1 repo TCB `<= 300` code lines (`0` `arm64-semantics`); A4 repo TCB `<= 500` code lines. | `trusted_closure.{md,csv}` |
| **`G-05`** | Track A4 binary theorems proved over SHA-256-pinned AArch64 binary compiled with `rustc 1.99.1` (`strip = "debuginfo"`, retaining `.symtab`) from unmodified `femcore`. | A4 headlines pass `G-03` |
| **`G-06`** | All 5 Track C1 `Bernstein3` theorems matching `curve3.rs:52-71, 389-514` proved. | C1 headlines pass `G-03` |
| **`G-07`** | `>= 1` kernel-checked non-vacuity witness per headline (`>= 2` total). | `Tests/` witnesses pass `G-03` |
| **`G-08`** | `>= 1` kernel-checked formal mutation disproof (`¬ Spec(Mutated)`, `std3` only). | `Tests/` disproofs pass `G-03` |
| **`G-09`** | Zero regression on `nyx` Tier 1 checks (`layering`, `check_code_to_adr.sh`, `fmt`, `clippy`). | Tier 1 logs exit `0` |
| **`G-10`** | Recompilation perturbation test + proof-to-TCB LOC ratio recorded in `PROOF_BUDGET_REPORT.md`. | Report completed |

---

## §3 Stage C & Phase 0: Clean Branch, 3-Package Diamond Layout, Governance & CI

> **User Impact:** Isolates Lean 4 verification from `nyx`'s 15-crate Rust workspace and PR CI so everyday physics/GUI development remains untouched while formal assurance scales cleanly on release/nightly checks.

### §3.1 Clean Local Branch (Stage C)
Once `G-01..G-10` pass, clone `nyx-brillouin` to WSL2 ext4 `~/nyx-fv`, restore remote `origin`, and branch `feat/alphaproof-formal-verification` (never pushing to `main`).

### §3.2 3-Package Diamond Layout (`formal/`)
```text
formal/
├── core/                               # Phase 0: ZERO Mathlib, ZERO arm64-semantics (<60s CI)
│   ├── lean-toolchain                  # leanprover/lean4:v4.35.0
│   ├── lakefile.toml / lake-manifest.json
│   ├── comparator.json
│   ├── NyxCore/{Specs,Theorems,Proofs,Tests}/
│   ├── NyxCoreChallenge.lean / NyxCoreSolution.lean
│   └── TrustedClosure.lean
├── binary/                             # Phase 0: ZERO Mathlib, uses sparse arm64-semantics
│   ├── lean-toolchain / lakefile.toml / lake-manifest.json
│   ├── comparator.json
│   ├── NyxBinary/{Specs,Theorems,Proofs,Tests}/
│   └── NyxBinaryChallenge.lean / NyxBinarySolution.lean
├── math/                               # Phase 2+ ONLY (NOT created in Phase 0/1) — Mathlib
├── harnesses/
│   └── nyx-fv-mixed/                   # Phase 0: standalone [workspace], excluded in root Cargo.toml
├── vectors/                            # Phase 1+: shared deterministic JSON test vectors
└── scripts/
    ├── fetch-arm64-semantics.sh        # SHA-pinned blobless sparse checkout into formal/.vendor/
    ├── trusted-closure.sh
    └── verify.sh                       # POSIX Bash gatekeeper runner (ZERO .py files)
```

### §3.3 Phase 0 Governance & `.github/workflows/formal-ci.yml`
1. **`.gitignore`:** Exclude `/formal/**/.lake/`, `/formal/.vendor/`, `/formal/.GeneratedLean/`, `/formal/harnesses/*/target/` (keep `lake-manifest.json` tracked; keep `*.py` rule intact). Update `docs/architecture/check_code_to_adr.sh:95` `find` fallback.
2. **`.gitattributes`:** Force `text eol=lf` on `formal/**/*.{lean,sh,toml,json}` and `lean-toolchain`.
3. **Root `Cargo.toml`:** Add `exclude = ["formal/harnesses/nyx-fv-mixed"]` (zero change to `[workspace].members` or `layering.rs`).
4. **ADR `0149` + `CODE_TO_ADR.md`:** Create `docs/architecture/adr/0149-alphaproof-lean4-formal-verification.md`, add row `149` to `ADR_INDEX.md`, append `, 149` to `.gitignore`, `check_code_to_adr.sh`, `docs/vvuq/*`, `.github/workflows/*`, and add `.gitattributes` + single row `formal/*` (no `**`, no `*/*`, no dead rows).
5. **`NOTICE`:** Document Apache-2.0 attribution for files adapted from `google-deepmind/code-verification` alongside `formal/`'s dual `AGPL-3.0-only OR LicenseRef-nyx-Commercial` header.
6. **`.github/workflows/formal-ci.yml`:** Dedicated Linux workflow with 40-hex SHA-pinned Actions (ADR 147), SHA-pinned `elan` & `code-verification` commits, path-filtered on `formal/**` and verified Rust targets + `schedule` + `workflow_dispatch` (never blocking Tier 1/2 Rust PRs).

---

## §4 Standardized 6-Field Theorem Contracts (Prototype & Phases 1–3)

Every headline theorem across `core/`, `binary/`, and `math/` MUST declare a 6-field contract: **(1) Target & Provenance, (2) Quantified Statement & Domain Guards, (3) `std3` Axiom Cone, (4) Non-Vacuity Witness, (5) Mutation Disproof Pair, (6) Measured `TrustedClosure` TCB Ledger**.

| Phase | Track | Target & Symbol Scope | Key Domain Guards & Notes |
|---|---|---|---|
| **Phase 0** | **C1 (`core/`)** | `femcore::meshing::curve3.rs:52-71, 389-514` (`Bernstein3`) | Exact `ℚ` algebra, `curve3::TET_FACES`, non-QP cells, exact 1→8 subdivision cover, plus **FP safety margin** (`bernstein3_convex_hull_fp_margin`) & **exact `‖M⁻¹‖_∞ = 10` error propagation** (`bernstein3_lagrange_inversion_error_bound`). |
| **Phase 0** | **A4 (`binary/`)** | `femcore::mesh::{mixed.rs:145-205, cells.rs:117-126}` (`u32`) | Explicit `perm < 6` on `d3_apply`; `pairwise_distinct` for $D_3$/$D_4$ orbit uniqueness; total equivalence `d4_apply(d4_dihedral(q), q) == canonical_quad_face(q)`. |
| **Phase 1** | **Kani `K4`** | `nyx-ems/src/fdtd/grid.rs:36-72` (`checked_fdtd_grid_dims`) | Loop-free `u128`/`usize` check routed to 20-line Kani harness (`vvuq-ci.yml`). |
| **Phase 1** | **A1-pure (`binary/`)** | `nyx-storage/src/reader.rs:833-996` (decoupled `#[repr(u8)]` pure integer core) | Fix zero-order overflow & negative `tail[i]` clamping; unbounded anti-overflow + slice range safety (`std3`). |
| **Phase 1** | **B1 (`core/`+vectors)** | `femcore::linalg::{par::RawCols, csr::{Csr, Triplets}}` | Unbounded `∀ n ncols` disjoint tile slicing + `Csr::spmv` `get_unchecked` safety beyond Kani `K1`. |
| **Phase 2** | **C1-FP + C4a + C2 + C4b (`binary/`+`math/`)** | `curve3` `Arm64.Trusted.ISA.Float` scalar `f64` `NaN`/threshold guard (`fpFormat64`); `network.rs:547` Cayley $Z\to S$; `eme.rs:4097-4266` Redheffer star + `redheffer_pow`; `hamiltonian.rs:652-950` Craig–Bampton SPD Schur | Bridges Track C1 `ε`/`10·δ` rounding margins to verified scalar `f64` AArch64 guards; `C2` over exact nonsingular `ℂ` + passivity checker; isolated in `formal/math/`. |
| **Phase 3** | **C3 (`math/`)** | `femcore::rt.rs` Prager–Synge Loewner bounds | Narrowed strictly to abstract Hilbert-space hypercircle + Loewner PSD quadratic-form consequence (`C_low ⪯ C_exact ⪯ C_up`). |

*Also queued for Phase 1 Rust remediation PRs (from EGM audit):* `archive.rs:78` `.trim_end_matches(' ')`, `path_guard.rs:48,116` `0x7F` DEL, `curve3.rs:481`/`fem.rs:311-365` `x[0]`-shifted `dx_dlam` + `NaN` threshold guard + FP margin.

---

## §5 Right-Sized Multi-Agent Campaign Protocol & Blind Critic Governance

> **User Impact:** Prevents AI proving swarms from silently weakening specifications ("reward hacking") while eliminating the coordination bloat of a 40–80 agent setup on compact `nyx` targets.

1. **6-Layer Anti-Spec-Hacking Firewall:**
   - **L1 Baseline Freeze:** Spec-Writer + Cross-Family Reviewer + Human sign off `SPEC_BASELINE_SHA` before proving starts.
   - **L2 Read-Only Protection:** Challenge/Spec directories are write-protected during proof synthesis (`chmod -R a-w`).
   - **L3 Deterministic Replay:** `lake comparator` (or `landrun` fallback) checks syntactic equivalence of every headline and transitive constant + fresh-kernel replay + `std3` only.
   - **L4 Rule 5 Audit:** `TrustedClosure.lean` rejects any proof definition unfolded in a headline closure.
   - **L5 Binary Provenance:** CI deterministically rebuilds the AArch64 ELF (`Cargo.lock`, `rustc 1.99.1`, `strip = "debuginfo"` preserving `.symtab`) and checks exact SHA-256 match.
   - **L6 Empirical Sanity:** Mandatory non-vacuity witness + formal mutation disproof (`¬ Spec(Mutated)`).
2. **Blind Critic 3-Rule Spec Amendment Protocol:** Provers submit proposals to a Blind Critic (no proof logs) only if **(1) Necessary** (counterexample/disproof), **(2) Non-weakening** (weakening escalates as a potential Rust bug), and **(3) Minimal** (few lines, logged, human-approved).

---

## §6 Single-Owner Phased Roadmap, Traceability Matrix & Verified Commands

### §6.1 Single-Owner Stage/Phase Matrix

| Stage / Phase | Sole Deliverables Owned | Exit Gate |
|---|---|---|
| **Stage A (Prototype)** | `~/nyx-fv-proto` toolchain, sparse `arm64-semantics`, `Bernstein3` (C1), `nyx-fv-mixed` + `Mixed` (A4), non-vacuity + mutation disproofs, perturbation test | Build & test logs + `PROOF_BUDGET_REPORT.md` |
| **Stage B (Gate)** | Formal evaluation of `G-01`..`G-10` | `PASS := G-01 ∧ ... ∧ G-10` |
| **Stage C (Branch)** | WSL2 ext4 clone `~/nyx-fv` on branch `feat/alphaproof-formal-verification` | Clean branch off `main`, zero `/mnt/c` edits |
| **Phase 0 (Foundation)** | Artifacts -> `docs/vvuq/`, `.gitignore`, `.gitattributes`, `check_code_to_adr.sh:95`, root `Cargo.toml` `exclude`, `ADR 0149`, `CODE_TO_ADR.md`, `NOTICE`, `formal/{core,binary,harnesses/nyx-fv-mixed,scripts}/`, `.github/workflows/formal-ci.yml` | `check_code_to_adr.sh`, `layering`, `fmt`, `clippy`, `formal/scripts/verify.sh` all exit `0` |
| **Phase 1 (Core Unbounded & Security)** | Kani `K4` (`fdtd::grid`), A1-pure `nyx-storage` decoupling + AArch64 proof, B1 `RawCols`/`Csr` proofs, `formal/vectors/` differential tests, Rust bug fixes (`archive.rs:78`, `path_guard.rs:48,116`) | `formal/scripts/verify.sh` + `vvuq-ci` Tier 1/2/3 green |
| **Phase 2 (Mathlib Physics Kernels)** | `formal/math/` (`lake exe cache get`), `C1-FP` (`Float.lean` + `curve3` fix), `C4a` (Cayley $Z\to S$), `C2` (Redheffer), `C4b` (Craig–Bampton) | `formal/scripts/verify.sh` (incl. `math/`) green |
| **Phase 3 (Selective Deepening)** | `C3` (narrowed Hilbert Prager–Synge + Loewner PSD), release-tag ELF digest repair workflow | Release `v*` gate green |

### §6.2 Verification Commands (WSL2 / Linux Bash vs. Windows PowerShell)

**WSL2 / Linux Bash (Track A4, `comparator`, `TrustedClosure`, ADR check):**
```bash
ulimit -S -s 524288
export LAKE_RESTORE_ARTIFACTS=true
export LEAN_NUM_THREADS=8
bash docs/architecture/check_code_to_adr.sh
bash formal/scripts/verify.sh
```

**Windows PowerShell (`nyx` Tier 1 Rust governance & layering checks):**
```powershell
cargo test --release -p nyx-engine --test layering
cargo fmt --check -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-analysis -p nyx-engine
cargo clippy --release --workspace --all-targets --no-deps -- -D warnings
```
