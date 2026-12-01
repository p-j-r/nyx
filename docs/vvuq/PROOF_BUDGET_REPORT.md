# Proof Budget & Gate Report (`ALPHAPROOF_NYX` Phase 0 & Phase 1)

- **Branch / Base:** `feat/alphaproof-formal-verification` (rebased onto `origin/main` `149863b` / `v0.3.1` `bbfe214`)
- **Lean toolchain:** `leanprover/lean4:v4.35.0` (`elan 4.5.0`)
- **Rust toolchain:** `rustc 1.99.1` (`aarch64-unknown-linux-musl`, `lto = false`, `strip = "debuginfo"`)
- **Pinned `arm64-semantics`:** `google-deepmind/code-verification` @ `8c8d371f1962ac73435c8eb148678991f5c3470d` (`Arm64` + `ProofLib`, `760 jobs`)
- **Verified Static AArch64 ELFs (retaining `.symtab`, zero `.debug_*`):**
  - `formal/binary/Elf/nyx_fv_mixed_cli.elf`: SHA-256 `171f3ab6b14e29efa96f1f9ec8314cc7bf682d2edc3b387393e551558198e0dc` (`8` code blocks + `1` `.rodata` block)
  - `formal/binary/Elf/nyx_fv_storage_cli.elf`: SHA-256 `f4750f09c4067ac8486ffdc5f3a4c4f0d5f56c81ab6a937df6b45db2c0c1406c` (`10` code blocks `0..9`, `1,092 B` placed code, `0` externs, `0` `.rodata` blocks)

> **Scope Statement:** All Lean 4 kernel proofs apply strictly within `std3` axioms (`propext`, `Quot.sound`, `Classical.choice`) to the specified mathematical models (`NyxCore`) and the pinned AArch64 static musl ELF slices (`NyxBinary`). Differential vectors (`nyx-fv-vectors`) cross-check the host Rust execution of `femcore` and `nyx-storage::budget_core` against JSON reference cases; host x86_64/Windows binaries and unmodeled I/O paths remain outside the binary formal scope.

---

## 1. Phase 0 + Phase 1 Satisfaction Gates (`G-01` .. `G-10` + Phase 1 Extensions)

| Gate | Criterion | Measured Evidence | Status |
|---|---|---|---|
| **`G-01`** | `nyx` formal build & verify wall time / peak RSS (`ulimit -S -s 524288`, `LEAN_NUM_THREADS <= 8`) | `NyxBinary` Phase 1 cold module compile (`831` jobs incl. `ElfFacts` `30s`, `PlacedWitness` `14s`, `StoragePacked` `11s`): `0:46.89` wall, `6,818,088 KB` (`6.50 GiB`) max RSS. Incremental `NyxBinary` rebuild: `0:02.24`, `2,070,096 KB`. Full `formal/scripts/verify.sh` end-to-end: `3:21.81` wall, `4,064,860 KB` (`3.88 GiB`) max RSS (`<= 12 GiB`). | **PASS** |
| **`G-02`** | Zero `sorry`, `sorryAx`, `admit`, custom `axiom`, `native_decide`, `bv_decide`, `unsafe`, `@[implemented_by]`, `@[extern]` in `Specs`/`Proofs`/`Theorems`/`Tests` | Enforced by Gate 2 of `formal/scripts/verify.sh` across `core/NyxCore/` and `binary/NyxBinary/{Specs,Proofs,Theorems,Tests}/`; all `sorry` declarations exist solely in isolated `*Challenge*` stubs. Zero `.py` files under `formal/`. | **PASS** |
| **`G-03`** | `lake comparator` exits `0`, prints `Your solution is okay!`, enforces `std3` axioms only | `NyxCore`: `lake comparator --paranoid --config=comparator.json` passed **all 6 independent kernels** (`Lean paranoid`, `lean4lean` `4845` decls, `nanoda`, `con-leche` `4848` decls `--verified`, `con-ron` `4848` decls `--verified`, `Lean default`), `0:52.45` wall, `181,244 KB` max RSS (`40` headlines). `NyxBinary`: strict `bwrap` `lake comparator --config=binary/comparator.json` passed (`2:08.42` wall, `598,976 KB` max RSS, `25` headlines). | **PASS** |
| **`G-04`** | `TrustedClosure` exits `0` with `0` Rule 5 violations; C1 repo TCB `<= 300`; A4 & A1-pure binary repo TCB `<= 500` each | `core/TrustedClosure.lean`: `40` headlines audited, `0` `Arm64`/`ProofLib`/`Mathlib` modules, `0` Rule 5/axiom violations (`C1 = 209 <= 300`, `Mixed = 115`, `Linalg = 136`, `Storage = 153`). `binary/TrustedClosure.lean`: `25` headlines audited, `0` `Mathlib`/`Arm64.Testing`, `0` untrusted/`ProofLib` symbols in spec closure, `43` `Arm64.Trusted.*` modules, `0` violations (`A4 Mixed = 143 <= 500`, `A1-pure Storage = 191 <= 500`; `511` transitive incl. `NyxCore.Specs.*`). | **PASS** |
| **`G-05`** | Track A4 (`nyx-fv-mixed`) & Track A1-pure (`nyx-fv-storage`) binary theorems proved over SHA-256-pinned AArch64 ELFs (`strip = "debuginfo"`) | `nyxFvMixed_linkedIn` + layout-generic `subroutineOk` proved across `8` mixed blocks (`171f3ab6...`) and `nyxFvStorage_linkedIn` + `subroutineOk` proved across all `10` storage blocks (`f4750f09...`, including arbitrary-length loop Block `7`, cross-block `bl` Blocks `2`/`3`, tail-call `b` Block `1->9`, and SIMD `ldur q0`/`str q0`). | **PASS** |
| **`G-06`** | Pure core tracks C1 (`Bernstein3`), C1-Mixed (`S_3`/`D_4`), B1 (`RawCols` & `Csr`/`Triplets`), and A1-pure (`budget_core`) proved | `40` `NyxCore` headlines verified across all 4 tracks: `Bernstein3` (10), `Mixed` (9), `Linalg` (11, unbounded `Nat` indices & ranges), `Storage` (10, exact `u64` / `i64` arithmetic + `u64::MAX` saturation bound + permutation-invariant zero-dim handling). | **PASS** |
| **`G-07`** | `>= 1` kernel-checked non-vacuity witness per track | `6` non-vacuity witnesses passed comparator: `bernstein3_non_vacuity`, `mixed_non_vacuity`, `linalg_non_vacuity`, `storage_non_vacuity`, `nyxFvMixed_non_vacuity`, `nyxFvStorage_non_vacuity`. | **PASS** |
| **`G-08`** | `>= 1` kernel-checked formal mutation disproof per track (`¬ Spec(Mutated)`) | `6` formal mutation refutations passed comparator: `bernstein3_mutation_disproof`, `mixed_mutation_disproof`, `rawCols_mutation_disproof`, `csr_mutation_disproof`, `storage_neg_tail_mutation_disproof`, `d3_apply_perm6_panic_disproof`, and `packed_1d_clamped_mutation_disproof` (`7` total disproof theorems). | **PASS** |
| **`G-09`** | Differential vector harness (`nyx-fv-vectors`), Rust security/FP fixes, Kani `K4`, and `nyx` workspace checks pass | `nyx-fv-vectors` (`phase1_vectors.json` across C1, A4, A1-pure, B1) passed `1/1`; `check_code_to_adr.sh` (`1586 files, 0 unmapped, 0 dead`), `fmt --check` (`7` crates), `clippy -D warnings`, `layering` (`3/3`), `path_guard` (`5/5`), `femcore --lib` (`313/313`), `nyx-storage --lib` (`18/18`), `nyx-store --lib` (`50/50`), `nyx-ems --lib fdtd::grid::` (`1/1`), `wgm_cylindrical_pml_matches_exact_step_index_cylinder_modes` (`1/1`) all passed. | **PASS** |
| **`G-10`** | CI workflows updated with SHA-256 ELF provenance & K4 | `.github/workflows/formal-ci.yml` triggers on `budget_core.rs`, `reader.rs`, `fem.rs`, `par.rs`, `csr.rs` and verifies both `nyx_fv_mixed_cli.elf` and `nyx_fv_storage_cli.elf`; `.github/workflows/vvuq-ci.yml` includes `K4` (`fdtd::grid`). | **PASS** |

---

## 2. Headline Inventory (`65` Audited Theorems, `std3` Axioms Only)

### 2.1 `NyxCore` (`40` Headlines, 6-Kernel `--paranoid` Verified)
- **Track C1 (`Bernstein3`, `10` headlines):** `bernstein3_partition_of_unity`, `bernstein3_basis_nonneg`, `bernstein3_convex_hull_lb`, `bernstein3_lagrange_inversion_exact`, `bernstein3_subdivision_covers`, `bernstein3_subdivision_step_covers`, `bernstein3_convex_hull_fp_margin`, `bernstein3_lagrange_inversion_error_bound`, `bernstein3_non_vacuity`, `bernstein3_mutation_disproof`.
- **Track C1-Mixed (`S_3`/`D_4`, `9` headlines):** `d3_perm_lt_six`, `d4_dihedral_lt_eight`, `sorted_tri_face_sorted`, `d3_eq_sorted_tri_face`, `d3_orbit_invariant_of_distinct`, `d4_orbit_invariant_of_distinct`, `d4_apply_dihedral_eq_canonical_quad_face`, `mixed_non_vacuity`, `mixed_mutation_disproof`.
- **Track B1 (`Linalg`: `RawCols` & `Csr`/`Triplets`, `11` headlines):** `rawCols_tile_in_bounds`, `rawCols_disjoint_tiles`, `rawCols_tile_u64_no_overflow`, `rawCols_row_chunk_partition_disjoint_and_covers`, `csr_indptr_monotone_le_nnz`, `csr_rows_into_get_unchecked_safe`, `csr_spmv_chunk_partition_exact`, `csr_from_triplets_valid_and_sorted`, `linalg_non_vacuity`, `rawCols_mutation_disproof`, `csr_mutation_disproof`.
- **Track A1-pure Math (`Storage`: `budget_core`, `10` headlines):** `storage_account_budget_safe`, `storage_validate_solution_count_safe`, `storage_capped_solution_capacity_bounded`, `storage_packed_5d_slice_safe`, `storage_packed_1d_slice_range_safe`, `storage_packed_shape_from_tail_safe`, `storage_check_shape_budget_zero_and_safe`, `storage_packed_1d_rejects_neg_tail`, `storage_non_vacuity`, `storage_neg_tail_mutation_disproof`.

### 2.2 `NyxBinary` (`25` Headlines, Strict `bwrap` Comparator Verified)
- **Track A4 (`nyx-fv-mixed`, `12` headlines):** `nyxFvMixed_linkedIn`, `sorted_tri_face_subroutineOk`, `d3_perm_subroutineOk`, `d3_apply_subroutineOk`, `d4_dihedral_subroutineOk`, `d4_apply_subroutineOk`, `canonical_quad_by_keys_subroutineOk`, `canonical_quad_face_core_ok`, `canonical_quad_face_subroutineOk`, `mixed_binary_spec_invariants`, `nyxFvMixed_non_vacuity`, `d3_apply_perm6_panic_disproof`.
- **Track A1-pure (`nyx-fv-storage`, `13` headlines):** `nyxFvStorage_linkedIn`, `account_budget_bytes_subroutineOk` (Block `0`), `capped_solution_capacity_subroutineOk` (Block `1` tail-call `b` -> Block `9`), `validate_solution_count_subroutineOk` (Block `6`), `packed_5d_slice_bytes_subroutineOk` (Block `4`), `packed_shape_from_tail_subroutineOk` (Block `5`), `packed_1d_slice_range_core_ok` (Block `8`), `packed_1d_slice_range_subroutineOk` (Block `3` `bl` -> Block `8` + `ldur q0`/`str q0`), `check_shape_budget_core_ok` (Block `7`, arbitrary-length slice loops), `check_shape_budget_subroutineOk` (Block `2` `bl` -> Block `7`), `storage_binary_spec_invariants`, `nyxFvStorage_non_vacuity`, `packed_1d_clamped_mutation_disproof` (Block `3` -> Block `8` trace on `tail = [-1, 10, 10, 2]`).

---

## 3. Exact Line-of-Code & Proof-to-TCB Budget Ledger

| Layer / Role | File | Total Lines | Code Lines | Budget / Ratio |
|---|---|---:|---:|---|
| **C1 TCB** | `core/NyxCore/Specs/Bernstein3.lean` + `Theorems/Bernstein3.lean` | 269 | 209 | `209` in closure (`<= 300`) |
| **C1 Proof + Tests** | `core/NyxCore/Proofs/Bernstein3.lean` + `Tests/Bernstein3*.lean` | 942 | 842 | Proof `760` (`3.64x`), Proof+Test `4.03x` |
| **C1-Mixed TCB** | `core/NyxCore/Specs/Mixed.lean` + `Theorems/Mixed.lean` | 161 | 115 | `115` in closure |
| **C1-Mixed Proof + Tests** | `core/NyxCore/Proofs/Mixed.lean` + `Tests/Mixed*.lean` | 794 | 725 | Proof `694` (`6.03x`), Proof+Test `6.30x` |
| **B1 TCB** | `core/NyxCore/Specs/Linalg.lean` + `Theorems/Linalg.lean` | 337 | 253 | `136` in type closure; `253` total TCB |
| **B1 Proof + Tests** | `core/NyxCore/Proofs/Linalg.lean` + `Tests/Linalg*.lean` | 984 | 894 | Proof `810` (`3.20x` vs `253`, `5.96x` vs `136`), Proof+Test `3.53x` |
| **A1-pure Core TCB** | `core/NyxCore/Specs/Storage.lean` + `Theorems/Storage.lean` | 355 | 283 | `153` in type closure; `283` total TCB |
| **A1-pure Core Proof + Tests** | `core/NyxCore/Proofs/Storage.lean` + `Tests/Storage*.lean` | 537 | 491 | Proof `451` (`1.59x` vs `283`), Proof+Test `1.73x` |
| **A4 Binary TCB** | `binary/NyxBinary/Specs/Mixed.lean` + `Theorems/Mixed.lean` | 214 | 143 | `143` (`<= 500`; `225` transitive) |
| **A4 Binary Proof + Tests** | `binary/NyxBinary/Proofs/{PlacedCode,Tri,Quad}.lean` + `Tests/{NonVacuity,MutationDisproof}.lean` | 1,783 | 1,545 | Proof `1,369` (`9.57x` vs `143`), Proof+Test `10.80x` |
| **A1-pure Binary TCB** | `binary/NyxBinary/Specs/Storage.lean` + `Theorems/Storage.lean` | 267 | 191 | `191` (`<= 500`; `344` transitive) |
| **A1-pure Binary Proof** | `binary/NyxBinary/Proofs/Storage{PlacedCode,Scalar,Packed,Loop}.lean` | 2,653 | 2,421 | Proof-only `2,421` (`12.68x` vs `191`, `7.04x` transitive) |
| **A1-pure Binary Tests** | `binary/NyxBinary/Tests/Storage{NonVacuity,MutationDisproof}.lean` | 223 | 184 | Proof+Test `2,605` (`13.64x` vs `191`) |

---

## 4. Phase 1 Workspace & Formal Check Results (`feat/alphaproof-formal-verification`)

| Check Command | Scope / Outcome |
|---|---|
| `NYX_FORMAL_VENDOR_SRC=~/nyx-fv-proto/.vendor/code-verification bash formal/scripts/verify.sh` | Clean exit `0` (`3:21.81` wall, `4,064,860 KB` max RSS): zero `.py`, zero forbidden tokens, `NyxCore` 6-kernel `--paranoid` (`40` headlines), `NyxBinary` strict `bwrap` (`25` headlines), `TrustedClosure` (`0` violations), and `nyx-fv-vectors` (`1 passed; 0 failed`) |
| `bash docs/architecture/check_code_to_adr.sh` | Clean exit `0`: `1586 files checked, 0 without a row, 0 dead pattern(s), 441 patterns` |
| `cargo fmt --check -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-analysis -p nyx-engine` | Clean exit `0` |
| `cargo clippy --release --workspace --all-targets --no-deps -- -D warnings` | Clean exit `0` (`26.33s`) |
| `cargo test --release -p nyx-engine --test layering` | `3 passed; 0 failed` (`0.01s`) |
| `cargo test --release -p nyx-engine --test path_guard` | `5 passed; 0 failed` (`0.04s`) |
| `cargo test --release -p femcore -p nyx-storage -p nyx-store --lib` | `femcore` `313 passed`, `nyx-storage` `18 passed`, `nyx-store` `50 passed` |
| `cargo test --release -p nyx-ems --lib fdtd::grid::` | `1 passed; 0 failed` (`3 filtered out`) |
| `cargo test --release -p nyx-engine --test examples wgm_cylindrical_pml_matches_exact_step_index_cylinder_modes` | `1 passed; 0 failed` (`26 filtered out`, `1.20s`) |
