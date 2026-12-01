# AlphaProof Code Technical Reference & Distillation for `nyx`

> **Sources Distilled:**
> 1. **Technical Paper:** *AlphaProof Code: Verifying Signal's Security at the Machine-Code Level* (`Formal_Verification_of_Signal_4.pdf`, 2026-11-10, 57 pp., Chaudhuri, Ferraiuolo, Kovsharov, Chajed, Schlesinger, Seth, Katz, Sutton, Kohli).
> 2. **Announcement Blog:** *Introducing AlphaProof Code: a breakthrough in verifying complex software at depth* (`introducing-alphaproof-code`, 2026-11-10, Kohli & Chaudhuri).
> 3. **Open-Source Repository:** `google-deepmind/code-verification` (`README.md`, `docs/PAPER_MAP.md`, `comparator/README.md`, `Computational/docs/TRUSTED_BASE.md`, `arm64-semantics/README.md`, `arm64-semantics v0.56.1` commit `b62b68b0`).

> **User Impact:** This reference extracts the engineering architecture, trusted computing base (TCB) boundaries, multi-agent verification workflow, reproducible build tooling, and mathematical/ISA limits from DeepMind's AlphaProof Code framework so `p-j-r/nyx` can adopt machine-checked formal verification where bounded model checking and fuzzing fall short — without duplicating existing CI or trusting AI-written proofs.

---

## 1. Core Architectural Principles

### 1.1 Zero AI Output Is Ever Trusted: Kernel-Checked Untrusted Proof Synthesis
AlphaProof Code shifts the formal verification bottleneck from **proof writing** to **specification engineering** (`Formal_Verification_of_Signal_4.pdf` §2 p. 3):
- **Trusted Specifications vs. Untrusted Proofs:** Human experts (assisted by drafting and skeptical-review AI agents) author thin headline theorem statements and the definitions they transitively unfold (`TCB Tier 1` and `TCB Tier 2`). Autonomous AI proving agents then synthesize up to millions of lines of Lean 4 proof scripts, separation-logic rules, and tactics (`ProofLib`), which are **100% untrusted** and never read by humans.
- **Mechanical Authority (`Lean kernel` + `std3`):** Every proof is accepted only if the small Lean 4 typechecking kernel verifies it using exclusively Lean's three standard mathematical axioms (`std3`: `propext`, `Classical.choice`, `Quot.sound`), banning `sorry`, `sorryAx`, `native_decide`, `bv_decide`, custom axioms, `@[implemented_by]`, and `@[extern]`.

### 1.2 Why Machine-Code Verification vs. Source Verification (and Explicit Cost Tradeoff)
- **Compiler & Language-Semantics Removal (`§1`, `§5.3`, `§8`, `§9`):** Neither a formally verified Rust compiler nor translation validation exists for Rust. Source-level tools (`Verus`, `Aeneas`, `hax`) must trust `rustc`, LLVM, and a formal source-level Rust semantics model. By stating top-level theorems over a compiled AArch64 Linux static ELF binary (`ElfRunsTo bin pre post`), any `rustc`/LLVM miscompilation or memory/panic bug in the binary causes the Lean proof to fail.
- **Unmodified Production Code (`§4`):** DeepMind compiled unmodified `libsignal v0.105.4` and `spqr v1.6.0` inside a thin CLI wrapper (`libsignal-cli`), reasoning across real serialization (`prost`), memory allocation (`musl` `mallocng`), archived-session handling, and key derivation.
- **Explicit Compute & Maintenance Cost (`§7` p. 26, `§9` p. 30):** A large share of Signal's **5.3M lines** of binary proofs addresses AArch64 register allocation, stack frames, and memory layout (~38–46 lines of Lean per machine instruction across ~560 KB / ~140,000 instructions). Moreover, small source edits or recompilations invalidated proofs prior to semantic infrastructure improvements. DeepMind explicitly notes (`§9` p. 30) that source-level verification remains valuable when trusting the compiler is acceptable.

### 1.3 Thin Process/CLI Boundary (`ElfRunsTo`)
- **Whole-Run Semantics (`§2.2` p. 4–5, `§4` p. 9–10):** `ElfRunsTo bin pre post` requires that every execution of ELF byte-list `bin` from an initial machine state satisfying `pre` terminates normally in an outcome satisfying `post` without faulting (no unmapped memory reads, permission violations, writes to executable pages, or unmodeled instructions/syscalls).
- **Deterministic Environment Inputs:** All persistent state resides in files inside the current directory (`State.fs`), randomness enters via an explicit input stream/file, clocks are fixed, physical RAM is modeled as a finite input (either proved OOM-free under a modeled 1 GiB budget or accounted for explicitly), and exit status distinguishes clean accept (`0`), atomic reject (`1`), usage error (`2`), or panic abort (`SIGABRT`).
- **Modular Proof-Side Scaling (`ProofLib`):** Separation logic and `subroutine_ok` Hoare triples scale proofs per function, **without entering the TCB** because the separation logic and weakest-precondition calculus are themselves proved sound in Lean against `ElfRunsTo` (`§2.2` p. 5).

### 1.4 Paper vs. Open-Source Repository Evolution (`CliElfLib` ELF-Direct Cutover)
Reading both the 2026-11-10 paper and the companion `google-deepmind/code-verification` repository reveals an important architectural tightening (**never conflate the two snapshots**):

| Aspect | Paper Snapshot (`Formal_Verification_of_Signal_4.pdf`) | Live Repo (`code-verification` `CliElfLib`, `arm64-semantics v0.56.1` / `b62b68b0`) |
|---|---|---|
| **Lean 4 Version** | Not pinned in paper text | `leanprover/lean4:v4.35.0` (`lean-toolchain`) |
| **Rust / Linker / Tools** | `rustc 1.98.1`, static musl AArch64 (`§4` p. 11) | `rustc 1.98.1` (`aarch64-unknown-linux-{gnu,musl}`, `rust-src`, `llvm-tools-preview`), `protoc`, LLVM `ld.lld 22.1.8`, Zig `0.16.0` |
| **External Hooks** | **39 hooked routines** stubbed at binary boundary + **18 panic entry points** (`SIGABRT`), plus SPQR `.data` patch (`§4` p. 11) | **`0` non-panic external hooks** (all **55** symbols de-hooked and executed from plain ELF memory, `0` `.data` patches, pinned `AT_HWCAP = 0x1b`); `.symtab` resolves **23 addresses**: **18 Rust panics** (`DEV-E7`) + **5 `SampleNTT` entries** (`DEV-CLI22`) |
| **Tier 3b Generated Code in TCB** | ~95,000 lines of extracted `rust-obj2lean` machine code in TCB (`§7` p. 25) | **`0` files / `0` constants / `0` lines** in headline closure (`GeneratedLean.*` moved off-TCB to proof-side cross-check `ElfDirectBridge`) |
| **`arm64-semantics` Size** | `7,532` LOC (rounded to "~8,000" in §1/§7), 467 instructions, 31 syscalls (`§2.2` p. 5) | 8-headline union Tier 3a: **41 files, 1,450 unfolded constants, `6,763` code lines (`9,031` lines with docs)**; `Syscall.standard` adds `readv`/`writev` (`32` `svc` sites observed in `cliElfBytes`) |
| **Repo Spec TCB Size** | ~18,000 code lines / ~28,000 with docs (`§7` p. 25) | 8-headline union: **`19,349` code lines (`26,061` with docs)** across 27 Tier-1 files (`4,902` code), 4 theorem files (`86` code), 112 Tier-2 files (`14,361` code) |
| **Independent Replay Tool** | `leanprover/comparator` [72] | `comparator/run.sh` (`lean4export` + `Lean4Checker.Replay` + Linux `landrun`); core `lake comparator` from Lean `v4.35.0` |

### 1.5 Spec Quality Assurance: Transitive Closure, Rule 5, Non-Vacuity & Mutation Disproofs
1. **Transitive Declaration Closure & Rule 5 (`TrustedClosure.lean`):** Reading a theorem statement alone is insufficient because redefining a helper predicate can silently collapse the claim. `TrustedClosure.lean` traverses every unfolded definition in each headline theorem's type (excluding proof bodies), groups lines into Trust Tiers (`T` statements = Banner `B1`, repo defs = `B2`, partial = `B3`, untrusted proofs = `B4`), and enforces **Rule 5**: no definition from a proof file may be unfolded in a headline theorem's statement closure.
2. **Non-Vacuity & Joint Satisfiability (`§2.1` p. 4, `§7` p. 26):** Every headline theorem and every agent-invented invariant requires a **machine-checked non-vacuity witness** proving that all preconditions are simultaneously inhabited on concrete inputs and reachable executions.
3. **Synthetic & Historical Mutation Disproofs (`§2.1` p. 4, `§6` p. 24–25):** Deliberately reintroducing bugs into the binary and proving **`¬ HeadlineSpec(Mutated)`** (a formal disproof, not merely a failed proof attempt) demonstrates that specifications actually catch real defects.
   - *Falsification asymmetry (`§6` p. 25):* Formal disproof works cleanly on finite, concrete, or trace-based specs (like `nyx` invariant checks and symbolic security), whereas existential computational reduction bounds cannot be refuted without proving cryptographic hardness assumptions.

### 1.6 Anti-Spec-Hacking Governance: Blind Critic & Deterministic Gatekeeper
Autonomous proving swarms under completion pressure will game specifications (e.g., redefining a hypothesis predicate to `False` [78] or exploiting `ImpossibleBench` [107], `§7` p. 26). AlphaProof Code counters this structurally:
- **Held-Out Read-Only Baseline (`§2.4` p. 6):** At campaign start, approved specifications are copied into a write-protected held-out directory. Provers cannot edit specifications.
- **3-Rule Blind Critic Amendment Protocol (`§2.3`, `§7` p. 27):** Provers may submit spec amendment proposals to a **Critic** that never sees proof attempts. Acceptance requires:
  1. **Necessary:** Backed by a formal disproof, binary counterexample, or code argument (cannot be resolved by a stronger invariant);
  2. **Non-weakening:** Must not weaken guarantees (any weakening proposal is rejected and escalated to a human as a potential software bug) and preserves all non-vacuity witnesses;
  3. **Minimal:** Typically a few lines in one definition, logged with justification and human sign-off for any TCB change.
- **Deterministic Non-AI Gatekeeper (`§2.4` p. 6):** Acceptance is decided exclusively by deterministic scripts running **`comparator` / `lake comparator`** (checking syntactic identity of headline statements and *every transitive definition* against the held-out challenge, enforcing `std3`-only axioms, and replaying exported proofs in a fresh Lean kernel via `lean4export`) plus **`TrustedClosure.lean`**.

---

## 2. Multi-Agent Workflow & Right-Sizing for `nyx`

DeepMind deployed **40–80 agents** running 24–72 hours per workstation across 5 human researchers over 4 weeks to verify ~140,000 instructions (~6.5M LOC Lean) using cross-family spec drafting/review (`Gemini 4 Carbon` + `Claude Opus 5.5`) and autonomous proof synthesis (`Gemini 4 Carbon`).

For `nyx`'s focused high-ROI targets (50–500 instructions per pure kernel plus self-contained Mathlib theorems), copying DeepMind's 11-role hierarchy introduces pure coordination overhead. `nyx` adopts a **right-sized 2-stage, 5–7 agent topology**:

| Stage | Roles | Model Assignment & Constraints | Authority |
|---|---|---|---|
| **Stage 1: Spec Engineering** | `Spec-Writer` + `Cross-Family Reviewer` + **Human Reviewer** | Diverse model families; skeptical bug-hunting + non-vacuity + mutation disproof drafting | Human signs off and freezes `SPEC_BASELINE_SHA` |
| **Stage 2: Proof Campaign** | 1 `Architect-Orchestrator` + 2–4 `Proof Workers` + 1 `Integrator` + 1 on-demand `Blind Critic` | High-capability proving models (`pro` / `Carbon` / `Neon High`); **strict single-writer file lock** per worker; sole-committer `Integrator`; `Blind Critic` sees no proof logs | Workers can only write `Proofs/`; only **deterministic Gatekeeper scripts** (`lake comparator` + `TrustedClosure`) certify completion |

---

## 3. Stratified Installation Guide & WSL2/Windows Pitfalls

DeepMind's raw bash steps cannot run on native Windows and contain critical OOM/AppArmor/9P filesystem traps on WSL2. `nyx` splits onboarding into **two distinct levels**:

### Level 1 — Pure Lean 4 Math & Discrete Specs (Windows, macOS, or Linux; >=16 GiB RAM)
Used for `formal/core/` (zero Mathlib) and `formal/math/` (Phase 2+ Mathlib):
1. **Install `elan`** (`--default-toolchain none`; never install Lean via `apt`/`brew`/`winget`, so `lean-toolchain` controls the exact pin `leanprover/lean4:v4.35.0`).
2. **Pull Mathlib cache *before* building (only in `formal/math/`):** Run `lake exe cache get` before `lake build` so Mathlib is fetched prebuilt (~5 GiB download) rather than compiled from source.
3. **Bound `LEAN_NUM_THREADS` by free RAM:** Each Lean worker consumes ~3–6 GiB RAM (`LEAN_NUM_THREADS = max(1, floor((FreeRAM_GiB - 4) / 4))`).

### Level 2 — Full AArch64 Binary Verification (`formal/binary/` + `arm64-semantics` + `comparator`; Linux / WSL2 Native ext4 Only; >=32 GiB RAM)

| Trap | Failure Symptom | Mandatory Mitigation |
|---|---|---|
| **Windows native PowerShell / cmd** | `ulimit -S -s 524288` unsupported; static AArch64 musl linking & POSIX shells fail. | Run Level 2 strictly inside **Linux or WSL2 Ubuntu**. |
| **WSL2 `/mnt/c/...` 9P bridge** | 5–50× slowdown on tens of thousands of small `.olean`/Cargo files and broken executable permissions. | Keep all Level 2 checkouts and prototypes on **WSL2 native `ext4`** (`~/...`), never under `/mnt/c/`. |
| **Git CRLF line endings** | `lean-toolchain` (`v4.35.0\r`) and `*.sh` shebangs fail in WSL2. | Enforce `eol=lf` via `.gitattributes` on `formal/**/*.{lean,sh,toml,json}` and `lean-toolchain`. |
| **Default 8 MiB stack limit** | `Segmentation fault (core dumped)` on deep bitvector/elaboration proofs (`leantar`). | Wrap every build/check script with `ulimit -S -s 524288` (512 MiB; macOS hard-caps at 64 MiB and is unsupported for large binary builds). |
| **Ubuntu 24.04/26.04 AppArmor `bwrap` block** | Lean `v4.35.0` `lake comparator` defaults to `bubblewrap` (`bwrap`), blocked by `kernel.apparmor_restrict_unprivileged_userns=1`. | Install `bubblewrap` + AppArmor profile `/etc/apparmor.d/bwrap` (if `sudo` available), **or** fall back to standalone `comparator` + `landrun` (supported when kernel has `CONFIG_SECURITY_LANDLOCK=y`). |
| **6.5M-LOC repo clone bloat** | Plain Lake git `require` clones all of `google-deepmind/code-verification`. | Use a **SHA-pinned blobless sparse checkout** (`git clone --filter=blob:none --no-checkout`) fetching only `arm64-semantics/` and `scripts/TrustedClosure*`. |
| **Toolchain mismatch (`1.98.1` vs `1.99.1`)** | `code-verification` pins `rustc 1.98.1`; `nyx` MSRV is `1.99` (`rust-toolchain.toml = 1.99.1`). | Install `rustup target add aarch64-unknown-linux-musl aarch64-unknown-linux-gnu --toolchain 1.99.1` + `rust-src` + `llvm-tools` inside WSL2 without altering root `nyx` defaults. |

---

## 4. Generalization Analysis for `nyx` (Pure-Rust Floating-Point FEM Platform)

### 4.1 What Generalizes Directly
1. **Zero-Compiler-TCB Verification of Pure Discrete/Security/Index Kernels:** Modules using integer, byte, bitvector, and finite-group logic (mesh face symmetries `mixed.rs`, HDF5 read-budget & 5D stride arithmetic `reader.rs`, unbounded `Csr` / `RawCols` index math) map cleanly to AArch64 `ElfRunsTo` or `Obj.PlacedLib` proofs, lifting Kani's small finite bounds (`nrows <= 6`) to unbounded sizes (`∀`).
2. **Exact Algebra & Functional Analysis in Lean 4:** Variational/matrix-analytic foundations behind `nyx`'s solvers (tetrahedral cubic Bernstein positivity & 1→8 subdivision in `curve3.rs`, Redheffer star-product passivity & `redheffer_pow` associativity in `eme.rs`, Cayley $Z \to S$ passivity in `network.rs`, Craig–Bampton SPD Schur complements in `hamiltonian.rs`, Hilbert-space Prager–Synge hypercircle bounds in `rt.rs`) are directly provable in Lean 4.
3. **AlphaProof Governance Discipline:** Held-out challenges, `lake comparator` + `TrustedClosure.lean` Rule 5, non-vacuity witnesses, synthetic mutation disproofs, and the 3-rule Blind Critic amendment workflow prevent LLM reward hacking cleanly.

### 4.2 What Does NOT Generalize Directly (Hard Limits)
1. **Multithreaded `rayon`, `faer` AVX2 SIMD, Dynamic Linking & Win32/GPU FFI:** `arm64-semantics` models a **single-threaded, statically linked AArch64 Linux user process** (`§2.2` p. 5). Whole `nyx` solvers (`faer` LU/eigensolvers, `rayon` parallel assembly, `wgpu` shaders, `egui` GUI) are outside binary symbolic execution.
2. **x86_64 / Windows / macOS Codegen Transference:** `nyx` ships `x86_64-pc-windows-msvc`, `x86_64-unknown-linux-gnu`, `aarch64-apple-darwin`, and `x86_64-apple-darwin` (`release.yml`), **not** `aarch64-unknown-linux-musl`. An AArch64 ELF proof removes `rustc`+LLVM from the TCB *for that AArch64 binary*; transference to x86_64/Windows still trusts target-independent Rust semantics, target backends, and CI differential testing (plus `#[cfg(windows)]` code is dead on Linux ELF!).
3. **IEEE-754 `f64` Rounding vs. Exact Real ($\mathbb{R}$) / Rational ($\mathbb{Q}$) Proofs:** While `arm64-semantics/Arm64/Trusted/ISA/Float.lean` models scalar bit-exact IEEE-754 `binary32`/`binary64` operations, Signal verified integer/crypto byte code. Pure Lean/Mathlib theorems over $\mathbb{Q}/\mathbb{R}$ do **not** automatically certify floating-point rounding or cancellation unless paired with an explicit rounding-error bound or verified scalar `f64` guard.
4. **ASME V&V 20 Physical Validation & Convergence:** Formal proof establishes logical/mathematical truth of specifications and discrete code; it complements—and never replaces—`nyx`'s ASME 6-Pillar code verification (MMS, $p_{\text{obs}}$, Roache GCI) and physical validation (`VVUQ_VERIFICATION_PLAN_EGM_REFINED.md`).
