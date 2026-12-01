# Proof Budget & Gate Report (`ALPHAPROOF_NYX` Stage A/B Prototype)

- **Lean toolchain:** `leanprover/lean4:v4.35.0` (`elan 4.5.0`)
- **Rust toolchain:** `rustc 1.99.1` (`aarch64-unknown-linux-musl`, `lto = false`, `strip = "debuginfo"`)
- **Pinned `arm64-semantics`:** `google-deepmind/code-verification` @ `8c8d371f1962ac73435c8eb148678991f5c3470d` (`Arm64` + `ProofLib`, cached build `760 jobs`, `24:26.10` wall time, `2,250,996 KB` max RSS)
- **Verified ELF binary:** `nyx_fv_mixed_cli.elf` (`583 KB` static musl AArch64, `lto = false`, `strip = "debuginfo"` retaining `.symtab`):
  - Stage A/B prototype (`~/nyx-fv-proto`): SHA-256 `a6cfe62c48471f0d93fd99cfea2543242163147bf0b3660b60cb18712992dedd` (`.text` `297,240 B`, `.rodata` `29,796 B`, zero `.debug_*`)
  - Stage C in-repo (`formal/binary/Elf/nyx_fv_mixed_cli.elf` against `../../../crates/femcore`): SHA-256 `171f3ab6b14e29efa96f1f9ec8314cc7bf682d2edc3b387393e551558198e0dc` (`0` manual proof lines changed on relocation & regeneration)

---

## 1. Stage B Satisfaction Gates (`G-01` .. `G-10`)

| Gate | Criterion | Measured Evidence | Status |
|---|---|---|---|
| **`G-01`** | `nyx`-only clean rebuild `<= 10 min`, incremental `<= 15 min`, peak RSS `<= 12 GiB` (`ulimit -S -s 524288`, `LEAN_NUM_THREADS <= 8`) | `NyxCore`: `0:54.36`, `813,304 KB` RSS (`0.78 GiB`). `NyxBinary` rebuild: `0:58.80`, `6,681,532 KB` RSS (`6.37 GiB`; max `6,904,772 KB` = `6.58 GiB` during Test 2 perturbation). Combined `~1m 53s <= 10 min`, max RSS `6.58 GiB <= 12 GiB`. | **PASS** |
| **`G-02`** | Zero `sorry`, `sorryAx`, `admit`, custom `axiom`, `native_decide`, `bv_decide`, `unsafe`, `@[implemented_by]`, `@[extern]` in `Specs`/`Theorems`/`Proofs`/`Tests` | Verified by workspace `grep` across `core/NyxCore/` and `binary/NyxBinary/{Specs,Proofs,Theorems,Tests}/`; all `Challenge/*.lean` `sorry` declarations exist solely in isolated Challenge stubs. | **PASS** |
| **`G-03`** | `lake comparator` exits `0`, prints `Your solution is okay!`, enforces `std3` axioms only | `NyxCore`: `lake comparator` (`1:03.36`, `172,936 KB` RSS) AND `lake comparator --paranoid` **all 6 kernels passed** (`Lean paranoid`, `lean4lean` `4428` decls, `nanoda`, `con-leche` `4431` decls `--verified`, `con-ron` `4431` decls `--verified`, `Lean default`), `2:48.40`, `170,584 KB` RSS (`19` headlines). `NyxBinary`: strict `bwrap` `lake comparator --config=binary/comparator.json` passed (`1:08.22`, `407,728 KB` RSS, `12` headlines). | **PASS** |
| **`G-04`** | `TrustedClosure` exits `0` with `0` Rule 5 violations; C1 repo TCB `<= 300` code lines (`0` `arm64-semantics`); A4 repo TCB `<= 500` code lines | `core/TrustedClosure.lean`: exit `0`, `19` headlines audited, `0` `Arm64`/`ProofLib`/`Mathlib` modules, `0` Rule 5/axiom violations; C1 repo TCB = `209` (`<= 300`), Mixed repo TCB = `115`. `binary/TrustedClosure.lean`: exit `0`, `12` headlines audited, `0` `Mathlib`/`Arm64.Testing`, `0` untrusted/`ProofLib` symbols in spec closure, `43` `Arm64.Trusted.*` modules, A4 repo TCB = `143` (`<= 500`; `225` transitive incl. `NyxCore.Specs.Mixed`). | **PASS** |
| **`G-05`** | Track A4 binary theorems proved over SHA-256-pinned AArch64 ELF compiled with `rustc 1.99.1` (`strip = "debuginfo"`) from unmodified `femcore` | `nyxFvMixed_linkedIn` + layout-generic `MultiPlacedLib.subroutineOk` proved across all 7 exported wrappers and internal Block 7 (`femcore::mesh::cells::canonical_quad_face`) over pinned SHA-256 `a6cfe62c...` (prototype) and `171f3ab6...` (`formal/binary/Elf/nyx_fv_mixed_cli.elf`). | **PASS** |
| **`G-06`** | All 5 Track C1 `Bernstein3` theorems matching `curve3.rs:52-71, 389-514` proved | Proved all 5 core theorems (`bernstein3_partition_of_unity`, `bernstein3_basis_nonneg`, `bernstein3_convex_hull_lb`, `bernstein3_lagrange_inversion_exact`, `bernstein3_subdivision_covers` + step lemma) **plus** both floating-point margin theorems (`bernstein3_convex_hull_fp_margin`, `bernstein3_lagrange_inversion_error_bound` with `‖M⁻¹‖_∞ = 10`). | **PASS** |
| **`G-07`** | `>= 1` kernel-checked non-vacuity witness per track (`>= 2` total) | 3 independent witnesses passed `lake comparator`: `bernstein3_non_vacuity` (`C1-W`), `mixed_non_vacuity` (`M-W`), and `nyxFvMixed_non_vacuity` (`A4-W`, concrete ELF `LinkedIn`, `nyxFvMixedPlacement` `Placeable`, and `AapcsEntry` machine state). | **PASS** |
| **`G-08`** | `>= 1` kernel-checked formal mutation disproof (`¬ Spec(Mutated)`, `std3` only) | 3 independent refutations passed `lake comparator`: `bernstein3_mutation_disproof` (`-5/6 -> -1/2`), `mixed_mutation_disproof` (`prev < next -> prev <= next`), and `d3_apply_perm6_panic_disproof` (machine-code `ReachesPanicked` at `perm = 6` -> `panic_bounds_check` refuting `D3ApplyUnguardedStmt`). | **PASS** |
| **`G-09`** | Zero regression on `nyx` Tier 1 checks (`check_code_to_adr.sh`, `layering`, `fmt`, `clippy`) | Verified on clean branch `feat/alphaproof-formal-verification`: `check_code_to_adr.sh` (`1573 files checked, 0 without a row, 0 dead pattern(s)`, `0:01.72`), `layering` (`3 passed`, `1:15.67`), `cargo fmt --check` (`0:01.85`), `cargo clippy --release --workspace --all-targets --no-deps -- -D warnings` (`0:41.53`), and `formal/scripts/verify.sh` (`2:52.41`, `6.43 GiB` max RSS) all exited `0`. | **PASS** |
| **`G-10`** | Recompilation perturbation test + proof-to-TCB LOC ratio recorded | Test 1 (`src/lib.rs` comment: identical SHA `a6cfe62c...`, `0:43.88`, `0` proof lines changed) and Test 2 (`src/main.rs` anchor: SHA `527e62d2...`, `+0x42c` address shift across all 8 blocks, `0:55.00`, `6.58 GiB` RSS, `0` proof lines changed). Exact LOC ratios below. | **PASS** |

---

## 2. Headline Inventory (`31` Audited Theorems, `std3` Axioms Only)

### 2.1 `NyxCore` (`19` Headlines, 6-Kernel `--paranoid` Verified)
- **Track C1 (`Bernstein3`, `10` headlines):** `bernstein3_partition_of_unity`, `bernstein3_basis_nonneg`, `bernstein3_convex_hull_lb`, `bernstein3_lagrange_inversion_exact`, `bernstein3_subdivision_covers`, `bernstein3_subdivision_step_covers`, `bernstein3_convex_hull_fp_margin`, `bernstein3_lagrange_inversion_error_bound`, `bernstein3_non_vacuity`, `bernstein3_mutation_disproof`.
- **Track C1-Mixed (`S_3`/`D_4`, `9` headlines):** `d3_perm_lt_six`, `d4_dihedral_lt_eight`, `sorted_tri_face_sorted`, `d3_eq_sorted_tri_face`, `d3_orbit_invariant_of_distinct`, `d4_orbit_invariant_of_distinct`, `d4_apply_dihedral_eq_canonical_quad_face`, `mixed_non_vacuity`, `mixed_mutation_disproof`.

### 2.2 `NyxBinary` (`12` Headlines, Strict `bwrap` Comparator Verified)
- `NyxBinary.Theorems.nyxFvMixed_linkedIn` (`nyxFvMixedLib.LinkedIn nyxFvMixedElfBytes` against `a6cfe62c...`)
- `NyxBinary.Theorems.sorted_tri_face_subroutineOk` (Block `6`, 52 B / 13 insns)
- `NyxBinary.Theorems.d3_perm_subroutineOk` (Block `3`, 132 B / 33 insns)
- `NyxBinary.Theorems.d3_apply_subroutineOk` (Block `2`, 112 B / 28 insns, `BitVec.ult perm 6#8`, `.rodata..Lanon.0` lookup table, handles `ADRP+ADD` and relaxed `NOP+ADR`)
- `NyxBinary.Theorems.d4_dihedral_subroutineOk` (Block `5`, 100 B / 25 insns)
- `NyxBinary.Theorems.d4_apply_subroutineOk` (Block `4`, 76 B / 19 insns)
- `NyxBinary.Theorems.canonical_quad_by_keys_subroutineOk` (Block `0`, 164 B / 41 insns, 9th stack arg `[sp, #0x20]`)
- `NyxBinary.Theorems.canonical_quad_face_core_ok` (Block `7`, internal `femcore::mesh::cells::canonical_quad_face`, 108 B / 27 insns)
- `NyxBinary.Theorems.canonical_quad_face_subroutineOk` (Block `1`, 68 B / 17 insns, cross-block `bl` to Block 7 + SIMD `ldr q0` / `str q0`)
- `NyxBinary.Theorems.mixed_binary_spec_invariants` (composition with `NyxCore.Theorems.Mixed`)
- `NyxBinary.Tests.nyxFvMixed_non_vacuity`
- `NyxBinary.Tests.d3_apply_perm6_panic_disproof` (formal machine-code panic refutation of unguarded `D3ApplyUnguardedStmt` at `perm = 6`)

---

## 3. Exact Line-of-Code & Proof-to-TCB Budget Ledger

| Layer / Role | File | Total Lines | Code Lines | Budget / Ratio |
|---|---|---:|---:|---|
| **C1 TCB** | `core/NyxCore/Specs/Bernstein3.lean` | 203 | 161 | — |
| **C1 TCB** | `core/NyxCore/Theorems/Bernstein3.lean` | 66 | 48 | **C1 Repo TCB = `209` (`<= 300`)** |
| **C1 Proof** | `core/NyxCore/Proofs/Bernstein3.lean` | 840 | 760 | Proof-only / TCB = `3.64x` |
| **C1 Tests** | `core/NyxCore/Tests/Bernstein3{NonVacuity,MutationDisproof}.lean` | 102 | 82 | Proof+Test / TCB = `4.03x` |
| **C1-Mixed TCB** | `core/NyxCore/Specs/Mixed.lean` | 111 | 82 | — |
| **C1-Mixed TCB** | `core/NyxCore/Theorems/Mixed.lean` | 50 | 33 | **C1-Mixed TCB = `115`** |
| **C1-Mixed Proof** | `core/NyxCore/Proofs/Mixed.lean` | 743 | 694 | Proof-only / TCB = `6.03x` |
| **C1-Mixed Tests** | `core/NyxCore/Tests/Mixed{NonVacuity,MutationDisproof}.lean` | 51 | 31 | Proof+Test / TCB = `6.30x` |
| **A4 TCB** | `binary/NyxBinary/Specs/Mixed.lean` | 137 | 86 | — |
| **A4 TCB** | `binary/NyxBinary/Theorems/Mixed.lean` | 77 | 57 | **A4 Repo TCB = `143` (`<= 500`; `225` transitive)** |
| **A4 Proof** | `binary/NyxBinary/Proofs/PlacedCode.lean` | 331 | 267 | — |
| **A4 Proof** | `binary/NyxBinary/Proofs/Tri.lean` | 598 | 532 | — |
| **A4 Proof** | `binary/NyxBinary/Proofs/Quad.lean` | 640 | 570 | **A4 Proof-only = `1,369` (`9.57x` vs `143` TCB; `6.08x` transitive)** |
| **A4 Tests** | `binary/NyxBinary/Tests/{NonVacuity,MutationDisproof}.lean` | 214 | 176 | Proof+Test = `1,545` (`10.80x` vs `143` TCB) |

---

## 4. Recompilation Perturbation Measurements

1. **Test 1 — Benign comment in `harnesses/nyx-fv-mixed/src/lib.rs`:**
   - Rebuilt `nyx-fv-mixed-cli` (`0:00.63`, `162,296 KB` RSS) -> bit-for-bit identical ELF SHA-256 (`a6cfe62c...`).
   - Re-running `lake build NyxBinary`: `0:43.88` elapsed (`6,684,316 KB` max RSS), **`0` manual proof lines modified**.
2. **Test 2 — Address-shifting perturbation in `harnesses/nyx-fv-mixed/src/main.rs`:**
   - Added benign CLI branch in `main.rs`, shifting all 8 block bases by `+0x42c` (`0x224c8c..0x224f78` -> `0x2250b8..0x2253a4`), `panic_bounds_check` (`0x268c10` -> `0x269ab0`), and `.rodata..Lanon.0` (`0x2018f8` -> `0x201970`); ELF SHA-256 changed to `527e62d2e476dd435404b62db02ec9b60e7ebf7c5b6c83bd846ad193452750bf`.
   - Re-ran `rust-obj2lean --multi-placed` + `lake build NyxBinary NyxBinarySolution`: **`0:55.00` elapsed**, `6,904,772 KB` max RSS (`6.58 GiB`), **`0` manual proof lines modified** (exit `0`).
   - Restored baseline (`a6cfe62c...`) and re-verified `lake build` (`0:58.80`, `6,681,532 KB` RSS), `lake comparator --config=binary/comparator.json` (`1:08.22`, `407,728 KB` RSS), and `TrustedClosure.lean` (all exit `0`).

---

## 5. Stage C / Phase 0 Branch Checks (`feat/alphaproof-formal-verification`, **10/10 Gates PASS**)

| Check Command (run in `~/nyx-fv`) | Outcome | Wall Time | Max RSS |
|---|---|---:|---:|
| `bash docs/architecture/check_code_to_adr.sh` | `1573 files checked, 0 without a row, 0 dead pattern(s), 440 patterns`, exit `0` | `0:01.72` | `14,404 KB` |
| `cargo test --release -p nyx-engine --test layering` | `3 passed; 0 failed`, exit `0` | `1:15.67` | `2,420,108 KB` |
| `cargo fmt --check -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-analysis -p nyx-engine` | Clean, exit `0` | `0:01.85` | `109,936 KB` |
| `cargo clippy --release --workspace --all-targets --no-deps -- -D warnings` | Clean, exit `0` | `0:41.53` | `1,740,340 KB` |
| `bash formal/scripts/verify.sh` (`NyxCore` 6-kernel `--paranoid` + `NyxBinary` strict `bwrap` + `TrustedClosure`) | Clean, exit `0` | `2:52.41` | `6,742,156 KB` |
