# Proof Budget & Gate Report (`ALPHAPROOF_NYX` Phases 0–3)

- **Branch / Base:** `feat/alphaproof-formal-verification` (rebased onto `origin/main` `149863b` / `v0.3.1` `bbfe214`)
- **Lean toolchain:** `leanprover/lean4:v4.35.0` (`elan 4.5.0`)
- **Mathlib dependency (`formal/math/` only):** `leanprover-community/mathlib4` @ `56a005855ea17e0b0958f73ec801ae140b0a1679` (`v4.35.0`, `9031/9031` precompiled `.olean`s fetched via `lake exe cache get`)
- **Rust toolchain:** `rustc 1.99.1` (`aarch64-unknown-linux-musl`, `lto = false`, `strip = "debuginfo"`)
- **Pinned `arm64-semantics`:** `google-deepmind/code-verification` @ `8c8d371f1962ac73435c8eb148678991f5c3470d` (`Arm64` + `ProofLib`, `760 jobs`)
- **Verified Static AArch64 ELFs (retaining `.symtab`, zero `.debug_*`, pinned in `formal/kernel-lock.json`):**
  - `formal/binary/Elf/nyx_fv_mixed_cli.elf`: ELF SHA-256 `171f3ab6b14e29efa96f1f9ec8314cc7bf682d2edc3b387393e551558198e0dc`, `.text` SHA-256 `e549f8027f45b575c49871ba927097404cb8a13dde2d83285da615b8d8f9aac2` (`297,240 B`; `8` code blocks + `1` `.rodata` block)
  - `formal/binary/Elf/nyx_fv_storage_cli.elf`: ELF SHA-256 `f4750f09c4067ac8486ffdc5f3a4c4f0d5f56c81ab6a937df6b45db2c0c1406c`, `.text` SHA-256 `98d9e3c30486c4333c7e1c1d436784ba2f82e642f0ede44aad89ddb0498ba0c1` (`298,152 B`; `10` code blocks `0..9`, `0` externs, `0` `.rodata` blocks)
  - `formal/binary/Elf/nyx_fv_curve3fp_cli.elf`: ELF SHA-256 `cac1d688034141bf259fc24ca6c44152a5db0eff443c979d9319cb41e376037b`, `.text` SHA-256 `9fe6389d2caaf9dae75342bbac4bf71ed7757a1a915a4f92213ad5d9742a72d5` (`296,264 B`; `3` code blocks `0..2`, `0` externs, `0` `.rodata` blocks)

> **Scope Statement:** All Lean 4 kernel proofs apply strictly within `std3` axioms (`propext`, `Quot.sound`, `Classical.choice`) to the specified mathematical models (`NyxCore` over `ℚ`/`Nat`, `NyxMath` over `ℝ`/`ℂ`/Hilbert spaces) and the pinned AArch64 static musl ELF slices (`NyxBinary`). Differential vectors (`nyx-fv-vectors`) cross-check host Rust execution of `femcore` (including bit-exact IEEE-754 `c1_fp_scalar_guard` patterns) and `nyx-storage::budget_core` against JSON reference cases; host `x86_64`/Windows binaries and unmodeled I/O paths remain outside the binary formal scope.

---

## 1. Phase 0–3 Satisfaction Gates (`G-01` .. `G-10`)

| Gate | Criterion | Measured Evidence | Status |
|---|---|---|---|
| **`G-01`** | `nyx` formal build & verify wall time / peak RSS (`ulimit -S -s 524288`, `LEAN_NUM_THREADS <= 8`) | Cold `NyxBinary` Curve3Fp (`804` jobs): `Proofs/Curve3Fp` `6.3s`. `NyxMath` (`2,767` jobs): `0:08.59` wall, `3,234,312 KB` (`3.08 GiB`) max RSS. Full `formal/scripts/verify.sh` end-to-end across `Core + Binary + Math + TrustedClosure + Vectors`: `4:38.73` wall, `4,832,252 KB` (`4.61 GiB`) max RSS (`<= 12 GiB`). | **PASS** |
| **`G-02`** | Zero `sorry`, `sorryAx`, `admit`, custom `axiom`, `native_decide`, `bv_decide`, `unsafe`, `@[implemented_by]`, `@[extern]` in `Specs`/`Proofs`/`Theorems`/`Tests` | Enforced by Gate 2 of `formal/scripts/verify.sh` across `core/NyxCore/`, `binary/NyxBinary/{Specs,Proofs,Theorems,Tests}/`, and `math/NyxMath/{Specs,Proofs,Theorems,Tests}/`; all `sorry` declarations live solely in isolated `*Challenge*` stubs. Zero `.py` files under `formal/`. | **PASS** |
| **`G-03`** | `lake comparator` exits `0`, prints `Your solution is okay!`, enforces `std3` axioms only | `NyxCore`: `lake comparator --paranoid --config=comparator.json` passed **all 6 kernels** (`0:49.30` wall, `181,312 KB` max RSS, `40` headlines). `NyxBinary`: strict `bwrap` `lake comparator --config=binary/comparator.json` passed (`2:34.53` wall, `685,232 KB` max RSS, `33` headlines). `NyxMath`: `lake comparator --config=comparator.json` passed (`0:28.09` wall, `402,280 KB` max RSS, `32` headlines). | **PASS** |
| **`G-04`** | `TrustedClosure` exits `0` with `0` Rule 5 violations; C1 repo TCB `<= 300`; binary repo TCB `<= 500` each; Mathlib free of `Arm64`/`ProofLib` | `core/TrustedClosure.lean`: `40` headlines audited, `0` external modules, `0` violations (`C1 = 209 <= 300`, `Mixed = 115`, `Linalg = 136`, `Storage = 153`). `binary/TrustedClosure.lean`: `33` headlines audited, `0` `Mathlib`/`Arm64.Testing`, `0` violations, `43` `Arm64.Trusted.*` modules (`A4 Mixed = 143 <= 500`, `A1-pure Storage = 191 <= 500`, `C1-FP Curve3Fp = 138 <= 500`, `610` transitive). `math/TrustedClosure.lean`: `32` headlines audited, `0` `Arm64`/`ProofLib`, `0` violations (`C4a = 34`, `C2 = 92`, `C4b = 37`, `C3 = 46` unfolded spec code lines). | **PASS** |
| **`G-05`** | Track A4 (`nyx-fv-mixed`), A1-pure (`nyx-fv-storage`), & C1-FP (`nyx-fv-curve3fp`) binary theorems proved over SHA-256-pinned AArch64 ELFs | `nyxFvMixed_linkedIn` (`8` blocks, `171f3ab6...`), `nyxFvStorage_linkedIn` (`10` blocks, `f4750f09...`), and `nyxFvCurve3Fp_linkedIn` (`3` blocks, `cac1d688...`: bit-twiddling `is_finite_pos_det`, `fminnm`/`fmaxnm`/`fmul` margin, IEEE-754 `scalar_guard` NaN/Inf/threshold gates) all pass strict `bwrap` comparator. | **PASS** |
| **`G-06`** | Pure `NyxCore` (`40`) & Mathlib `NyxMath` (`32`) tracks proved | `NyxCore`: `C1 Bernstein3` (`10`), `C1-Mixed` (`9`), `B1 Linalg` (`11`), `A1-pure Storage` (`10`). `NyxMath`: `C4a Cayley` (`7`), `C2 Redheffer` (`11`), `C4b Craig–Bampton` (`7`), `C3 Prager–Synge` (`7`). | **PASS** |
| **`G-07`** | `>= 1` kernel-checked non-vacuity witness per track | `11` non-vacuity witnesses passed comparator (`bernstein3_non_vacuity`, `mixed_non_vacuity`, `linalg_non_vacuity`, `storage_non_vacuity`, `nyxFvMixed_non_vacuity`, `nyxFvStorage_non_vacuity`, `nyxFvCurve3Fp_non_vacuity`, `cayley_non_vacuity`, `redheffer_non_vacuity`, `cb_non_vacuity`, `prager_synge_non_vacuity`). | **PASS** |
| **`G-08`** | `>= 1` kernel-checked formal mutation disproof per track (`¬ Spec(Mutated)`) | `12` formal mutation refutations passed comparator (`bernstein3_mutation_disproof`, `mixed_mutation_disproof`, `rawCols_mutation_disproof`, `csr_mutation_disproof`, `storage_neg_tail_mutation_disproof`, `d3_apply_perm6_panic_disproof`, `packed_1d_clamped_mutation_disproof`, `curve3fp_nan_mutation_disproof`, `cayley_sign_mutation_disproof`, `redheffer_sign_mutation_disproof`, `cb_missing_schur_mutation_disproof`, `prager_synge_orthogonality_mutation_disproof`). | **PASS** |
| **`G-09`** | Differential vectors, ELF/`.text` rebuild verification, ADR check, and Rust workspace checks pass | `check-elf-digests.sh --check --rebuild` exact match on all `3` ELFs; `nyx-fv-vectors` (`1/1`); `check_code_to_adr.sh` (`1679` files, `0` unmapped, `0` dead); `fmt --check` (`7` crates); `clippy -D warnings` (`22.50s`); `layering` (`3/3`); `femcore --lib` (`314/314`). | **PASS** |
| **`G-10`** | CI workflows, ELF repair tooling, and release-tag gates active | `.github/workflows/formal-ci.yml` + `.github/workflows/formal-release.yml` (`tags: ["v*"]`) fetch `formal/math` cache, verify `check-elf-digests.sh --check --rebuild`, run `verify.sh`, and upload all 3 `trusted_closure/` reports; `vvuq-ci.yml` runs Kani `K1`–`K4`. | **PASS** |

---

## 2. Complete Headline Inventory (`105` Audited Theorems, `std3` Axioms Only)

### 2.1 `NyxCore` (`40` Headlines, 6-Kernel `--paranoid` Verified)
- **Track C1 (`Bernstein3`, `10` headlines):** `bernstein3_partition_of_unity`, `bernstein3_basis_nonneg`, `bernstein3_convex_hull_lb`, `bernstein3_lagrange_inversion_exact`, `bernstein3_subdivision_covers`, `bernstein3_subdivision_step_covers`, `bernstein3_convex_hull_fp_margin`, `bernstein3_lagrange_inversion_error_bound`, `bernstein3_non_vacuity`, `bernstein3_mutation_disproof`.
- **Track C1-Mixed (`S_3`/`D_4`, `9` headlines):** `d3_perm_lt_six`, `d4_dihedral_lt_eight`, `sorted_tri_face_sorted`, `d3_eq_sorted_tri_face`, `d3_orbit_invariant_of_distinct`, `d4_orbit_invariant_of_distinct`, `d4_apply_dihedral_eq_canonical_quad_face`, `mixed_non_vacuity`, `mixed_mutation_disproof`.
- **Track B1 (`Linalg`: `RawCols` & `Csr`/`Triplets`, `11` headlines):** `rawCols_tile_in_bounds`, `rawCols_disjoint_tiles`, `rawCols_tile_u64_no_overflow`, `rawCols_row_chunk_partition_disjoint_and_covers`, `csr_indptr_monotone_le_nnz`, `csr_rows_into_get_unchecked_safe`, `csr_spmv_chunk_partition_exact`, `csr_from_triplets_valid_and_sorted`, `linalg_non_vacuity`, `rawCols_mutation_disproof`, `csr_mutation_disproof`.
- **Track A1-pure Math (`Storage`: `budget_core`, `10` headlines):** `storage_account_budget_safe`, `storage_validate_solution_count_safe`, `storage_capped_solution_capacity_bounded`, `storage_packed_5d_slice_safe`, `storage_packed_1d_slice_range_safe`, `storage_packed_shape_from_tail_safe`, `storage_check_shape_budget_zero_and_safe`, `storage_packed_1d_rejects_neg_tail`, `storage_non_vacuity`, `storage_neg_tail_mutation_disproof`.

### 2.2 `NyxBinary` (`33` Headlines, Strict `bwrap` Comparator Verified)
- **Track A4 (`nyx-fv-mixed`, `12` headlines):** `nyxFvMixed_linkedIn`, `sorted_tri_face_subroutineOk`, `d3_perm_subroutineOk`, `d3_apply_subroutineOk`, `d4_dihedral_subroutineOk`, `d4_apply_subroutineOk`, `canonical_quad_by_keys_subroutineOk`, `canonical_quad_face_core_ok`, `canonical_quad_face_subroutineOk`, `mixed_binary_spec_invariants`, `nyxFvMixed_non_vacuity`, `d3_apply_perm6_panic_disproof`.
- **Track A1-pure (`nyx-fv-storage`, `13` headlines):** `nyxFvStorage_linkedIn`, `account_budget_bytes_subroutineOk`, `capped_solution_capacity_subroutineOk`, `validate_solution_count_subroutineOk`, `packed_5d_slice_bytes_subroutineOk`, `packed_shape_from_tail_subroutineOk`, `packed_1d_slice_range_core_ok`, `packed_1d_slice_range_subroutineOk`, `check_shape_budget_core_ok`, `check_shape_budget_subroutineOk`, `storage_binary_spec_invariants`, `nyxFvStorage_non_vacuity`, `packed_1d_clamped_mutation_disproof`.
- **Track C1-FP (`nyx-fv-curve3fp`, `8` headlines):** `nyxFvCurve3Fp_linkedIn`, `bernstein_is_finite_pos_det_subroutineOk` (Block `0`), `bernstein_margin_f64_subroutineOk` (Block `1`), `bernstein_scalar_guard_subroutineOk` (Block `2`), `curve3fp_nan_inf_never_certifies`, `curve3fp_certify_implies_strict_margin`, `nyxFvCurve3Fp_non_vacuity`, `curve3fp_nan_mutation_disproof`.

### 2.3 `NyxMath` (`32` Headlines, Mathlib `v4.35.0` Verified)
- **Track C4a (`Cayley`: `network.rs:547`, `7` headlines):** `cayley_zn_plus_one_invertible_of_passive`, `cayley_commutes`, `cayley_passive_contraction`, `cayley_lossless_unitary`, `cayley_reciprocal_symmetric`, `cayley_non_vacuity`, `cayley_sign_mutation_disproof`.
- **Track C2 (`Redheffer`: `eme.rs:4097-4266`, `11` headlines):** `redheffer_push_through_invertible`, `redheffer_star_id_left`, `redheffer_star_id_right`, `redheffer_star_wave_semantics`, `redheffer_star_preserves_passivity`, `redheffer_star_preserves_unitarity`, `redheffer_star_assoc`, `redheffer_propagation_passive`, `redheffer_pow_binary_eq_linear`, `redheffer_non_vacuity`, `redheffer_sign_mutation_disproof`.
- **Track C4b (`CraigBampton`: `hamiltonian.rs:652-953`, `7` headlines):** `cb_congruence_spd`, `cb_port_basis_full_rank`, `cb_schur_augmented_spd`, `cb_schur_block_inverse_exact`, `cb_schur_complement_recovers_c_port`, `cb_non_vacuity`, `cb_missing_schur_mutation_disproof`.
- **Track C3 (`PragerSynge`: `rt.rs:57-68, 1944-1990`, `7` headlines):** `prager_synge_hypercircle`, `primal_capacitance_loewner_upper`, `dual_capacitance_loewner_lower`, `capacitance_sandwich_loewner`, `capacitance_midpoint_entrywise_error_bound`, `prager_synge_non_vacuity`, `prager_synge_orthogonality_mutation_disproof`.

---

## 3. Exact Line-of-Code & Proof-to-TCB Budget Ledger

| Layer / Role | File(s) | Total Lines | Code Lines | Budget / Ratio |
|---|---|---:|---:|---|
| **C1 TCB** | `core/NyxCore/Specs/Bernstein3.lean` + `Theorems/Bernstein3.lean` | 269 | 209 | `209` in closure (`<= 300`) |
| **C1 Proof + Tests** | `core/NyxCore/Proofs/Bernstein3.lean` + `Tests/Bernstein3*.lean` | 942 | 842 | Proof `760` (`3.64x`), Proof+Test `4.03x` |
| **C1-Mixed TCB** | `core/NyxCore/Specs/Mixed.lean` + `Theorems/Mixed.lean` | 161 | 115 | `115` in closure |
| **C1-Mixed Proof + Tests** | `core/NyxCore/Proofs/Mixed.lean` + `Tests/Mixed*.lean` | 794 | 725 | Proof `694` (`6.03x`), Proof+Test `6.30x` |
| **B1 TCB** | `core/NyxCore/Specs/Linalg.lean` + `Theorems/Linalg.lean` | 337 | 253 | `136` in type closure; `253` total TCB |
| **B1 Proof + Tests** | `core/NyxCore/Proofs/Linalg.lean` + `Tests/Linalg*.lean` | 984 | 894 | Proof `810` (`3.20x` vs `253`), Proof+Test `3.53x` |
| **A1-pure Core TCB** | `core/NyxCore/Specs/Storage.lean` + `Theorems/Storage.lean` | 355 | 283 | `153` in type closure; `283` total TCB |
| **A1-pure Core Proof + Tests** | `core/NyxCore/Proofs/Storage.lean` + `Tests/Storage*.lean` | 537 | 491 | Proof `451` (`1.59x` vs `283`), Proof+Test `1.73x` |
| **A4 Binary TCB** | `binary/NyxBinary/Specs/Mixed.lean` + `Theorems/Mixed.lean` | 214 | 143 | `143` (`<= 500`; `225` transitive) |
| **A4 Binary Proof + Tests** | `binary/NyxBinary/Proofs/{PlacedCode,Tri,Quad}.lean` + `Tests/{NonVacuity,MutationDisproof}.lean` | 1,783 | 1,545 | Proof `1,369` (`9.57x` vs `143`), Proof+Test `10.80x` |
| **A1-pure Binary TCB** | `binary/NyxBinary/Specs/Storage.lean` + `Theorems/Storage.lean` | 267 | 191 | `191` (`<= 500`; `344` transitive) |
| **A1-pure Binary Proof + Tests** | `binary/NyxBinary/Proofs/Storage*.lean` + `Tests/Storage*.lean` | 2,876 | 2,605 | Proof `2,421` (`12.68x` vs `191`), Proof+Test `13.64x` |
| **C1-FP Binary TCB** | `binary/NyxBinary/Specs/Curve3Fp.lean` + `Theorems/Curve3Fp.lean` | 205 | 138 | `138` (`<= 500`) |
| **C1-FP Binary Proof + Tests** | `binary/NyxBinary/Proofs/Curve3Fp*.lean` + `Tests/Curve3Fp*.lean` | 1,307 | 1,170 | Proof `942` (`6.83x` vs `138`), Proof+Test `8.48x` |
| **C4a Cayley TCB** | `math/NyxMath/Specs/Cayley.lean` + `Theorems/Cayley.lean` | 110 | 64 | `34` unfolded in spec (`64` total Specs+Thm) |
| **C4a Cayley Proof + Tests** | `math/NyxMath/Proofs/Cayley.lean` + `Tests/Cayley*.lean` | 311 | 269 | Proof `168` (`2.63x` vs `64`), Proof+Test `4.20x` |
| **C2 Redheffer TCB** | `math/NyxMath/Specs/Redheffer.lean` + `Theorems/Redheffer.lean` | 216 | 161 | `92` unfolded in spec (`161` total Specs+Thm) |
| **C2 Redheffer Proof + Tests** | `math/NyxMath/Proofs/Redheffer.lean` + `Tests/Redheffer*.lean` | 834 | 775 | Proof `535` (`3.32x` vs `161`), Proof+Test `4.81x` |
| **C4b Craig–Bampton TCB** | `math/NyxMath/Specs/CraigBampton.lean` + `Theorems/CraigBampton.lean` | 158 | 115 | `37` unfolded in spec (`115` total Specs+Thm) |
| **C4b Craig–Bampton Proof + Tests** | `math/NyxMath/Proofs/CraigBampton.lean` + `Tests/CraigBampton*.lean` | 263 | 221 | Proof `138` (`1.20x` vs `115`), Proof+Test `1.92x` |
| **C3 Prager–Synge TCB** | `math/NyxMath/Specs/PragerSynge.lean` + `Theorems/PragerSynge.lean` | 139 | 90 | `46` unfolded in spec (`90` total Specs+Thm) |
| **C3 Prager–Synge Proof + Tests** | `math/NyxMath/Proofs/PragerSynge.lean` + `Tests/PragerSynge*.lean` | 424 | 377 | Proof `232` (`2.58x` vs `90`), Proof+Test `4.19x` |

---

## 4. End-to-End Workspace & Formal Check Summary (`feat/alphaproof-formal-verification`)

| Check Command | Scope / Outcome |
|---|---|
| `NYX_FORMAL_VENDOR_SRC=~/nyx-fv-proto/.vendor/code-verification bash formal/scripts/verify.sh` | Clean exit `0` (`4:38.73` wall, `4,832,252 KB` max RSS): zero `.py`, zero forbidden tokens, `kernel-lock.json` ELF/`.text` checks, `NyxCore` 6-kernel `--paranoid` (`40`), `NyxBinary` strict `bwrap` (`33`), `NyxMath` comparator (`32`), `TrustedClosure` (`105` headlines, `0` violations), and `nyx-fv-vectors` (`1 passed; 0 failed`) |
| `bash formal/scripts/check-elf-digests.sh --check --rebuild` | Clean exit `0`: exact full-ELF + `.text` rebuild match for all `3` harnesses (`nyx-fv-mixed`, `nyx-fv-storage`, `nyx-fv-curve3fp`) |
| `bash docs/architecture/check_code_to_adr.sh` | Clean exit `0`: `1679 files checked, 0 without a row, 0 dead pattern(s), 441 patterns` |
| `cargo fmt --check -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-analysis -p nyx-engine` | Clean exit `0` |
| `cargo clippy --release --workspace --all-targets --no-deps -- -D warnings` | Clean exit `0` (`22.50s`) |
| `cargo test --release -p nyx-engine --test layering` | `3 passed; 0 failed` (`0.01s`) |
| `cargo test --release -p femcore --lib` | `314 passed; 0 failed` (`2.74s`) |
