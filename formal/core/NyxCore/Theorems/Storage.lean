-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Storage
import NyxCore.Proofs.Storage

/-!
# Track A1-pure Storage Budget Core Theorems (`NyxCore.Theorems.Storage`)

Thin public entrypoint exposing 8 quantified Track A1-pure mathematical guarantees over
`NyxCore.Specs.Storage` (`std3` axioms only).
-/

namespace NyxCore.Theorems

open NyxCore.Specs.Storage
open NyxCore.Proofs.Storage

/--
1. **Target & Provenance:** `nyx_storage::budget_core::account_budget_bytes_core`.
2. **Quantified Statement:** Returning `errOk` certifies `next = total + add ≤ maxTotal < 2^64`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_account_budget_safe (total add maxTotal : BitVec 64)
    (hok : (accountBudgetBytes total add maxTotal).1 = errOk) :
    (accountBudgetBytes total add maxTotal).2.toNat = total.toNat + add.toNat ∧
    total.toNat + add.toNat ≤ maxTotal.toNat ∧
    total.toNat + add.toNat < u64Mod :=
  accountBudgetBytes_safe_proof total add maxTotal hok

/--
1. **Target & Provenance:** `nyx_storage::budget_core::validate_solution_count_core`.
2. **Quantified Statement:** Negative `rawN` yields `errNegativeDimension`; `errOk` yields `0 ≤ rawN ≤ maxSol` and `rawN * minBps ≤ fileBytes < 2^64`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_validate_solution_count_safe (rawN minBps maxSol fileBytes : BitVec 64) :
    (i64IsNeg rawN = true → (validateSolutionCount rawN minBps maxSol fileBytes).1 = errNegativeDimension) ∧
    ((validateSolutionCount rawN minBps maxSol fileBytes).1 = errOk →
      rawN.toNat < i64Sign ∧
      (validateSolutionCount rawN minBps maxSol fileBytes).2 = rawN ∧
      rawN.toNat ≤ maxSol.toNat ∧
      (0 < minBps.toNat → (satMulU64 rawN minBps).toNat ≤ fileBytes.toNat) ∧
      (0 < minBps.toNat → fileBytes.toNat + 1 < u64Mod →
        rawN.toNat * minBps.toNat ≤ fileBytes.toNat ∧ rawN.toNat * minBps.toNat < u64Mod)) :=
  validateSolutionCount_safe_proof rawN minBps maxSol fileBytes

/--
1. **Target & Provenance:** `nyx_storage::budget_core::capped_solution_capacity_core`.
2. **Quantified Statement:** Returned reservation capacity is `≤ min(nSol, maxSol, 4096, fileBytes / 16)`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_capped_solution_capacity_bounded (nSol maxSol fileBytes : BitVec 64) :
    let cap := cappedSolutionCapacity nSol maxSol fileBytes
    cap.toNat ≤ nSol.toNat ∧ cap.toNat ≤ maxSol.toNat ∧ cap.toNat ≤ 4096 ∧
      cap.toNat ≤ fileBytes.toNat / 16 :=
  cappedSolutionCapacity_bounded_proof nSol maxSol fileBytes

/--
1. **Target & Provenance:** `nyx_storage::budget_core::packed_5d_slice_bytes_core`.
2. **Quantified Statement:** Any zero trailing dimension short-circuits to `(errOk, 0, 0)` when `modeIdx < s0`; `errOk` bounds `rowBytes ≤ maxDs < 2^64`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_packed_5d_slice_safe (s0 s1 s2 s3 s4 modeIdx maxDs : BitVec 64) :
    let res := packed5dSliceBytes s0 s1 s2 s3 s4 modeIdx maxDs
    ((s1 = 0#64 ∨ s2 = 0#64 ∨ s3 = 0#64 ∨ s4 = 0#64) → modeIdx.toNat < s0.toNat →
      res = (errOk, 0#64, 0#64)) ∧
    (res.1 = errOk →
      modeIdx.toNat < s0.toNat ∧
      res.2.1.toNat = s1.toNat * s2.toNat * s3.toNat * s4.toNat ∧
      res.2.2.toNat = res.2.1.toNat * 8 ∧
      res.2.2.toNat ≤ maxDs.toNat ∧
      res.2.2.toNat < u64Mod) :=
  packed5dSliceBytes_safe_proof s0 s1 s2 s3 s4 modeIdx maxDs

/--
1. **Target & Provenance:** `nyx_storage::budget_core::packed_1d_slice_range_core`.
2. **Quantified Statement:** Rejects any negative `tail[i]` with `errNegativeDimension`; on `errOk` guarantees `modeBytes ≤ maxDs` and `[start, start + modeElems) ⊆ [0, flatLen)`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_packed_1d_slice_range_safe (flatLen t0 t1 t2 t3 modeIdx maxDs : BitVec 64) :
    let res := packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs
    ((i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) = true →
      res.1 = errNegativeDimension) ∧
    (res.1 = errOk →
      i64IsNeg t0 = false ∧ i64IsNeg t1 = false ∧ i64IsNeg t2 = false ∧ i64IsNeg t3 = false ∧
      res.2.1.toNat = t0.toNat * t1.toNat * t2.toNat * t3.toNat ∧
      res.2.2.1.toNat = res.2.1.toNat * 8 ∧
      res.2.2.1.toNat ≤ maxDs.toNat ∧
      res.2.2.1.toNat < u64Mod ∧
      (0 < res.2.1.toNat →
        res.2.2.2.toNat = modeIdx.toNat * res.2.1.toNat ∧
        res.2.2.2.toNat + res.2.1.toNat ≤ flatLen.toNat ∧
        res.2.2.2.toNat + res.2.1.toNat < u64Mod)) :=
  packed1dSliceRange_safe_proof flatLen t0 t1 t2 t3 modeIdx maxDs

/--
1. **Target & Provenance:** `nyx_storage::budget_core::packed_shape_from_tail_core`.
2. **Quantified Statement:** Rejects negative `tail[i]`; on `errOk`, either flags `needs_nsol = 1` when `modeElems = 0` or certifies `m = flatLen / modeElems` and `m * modeElems ≤ flatLen`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_packed_shape_from_tail_safe (flatLen t0 t1 t2 t3 : BitVec 64) :
    let res := packedShapeFromTail flatLen t0 t1 t2 t3
    ((i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) = true →
      res.1 = errNegativeDimension) ∧
    (res.1 = errOk →
      i64IsNeg t0 = false ∧ i64IsNeg t1 = false ∧ i64IsNeg t2 = false ∧ i64IsNeg t3 = false ∧
      t0.toNat * t1.toNat * t2.toNat * t3.toNat < u64Mod ∧
      (let pm := t0.toNat * t1.toNat * t2.toNat * t3.toNat
       if pm = 0 then
         res.2.2.2.2.2.2 = 1#8
       else
         res.2.2.2.2.2.2 = 0#8 ∧
         res.2.1.toNat = flatLen.toNat / pm ∧
         res.2.1.toNat * pm ≤ flatLen.toNat)) :=
  packedShapeFromTail_safe_proof flatLen t0 t1 t2 t3

/--
1. **Target & Provenance:** `nyx_storage::budget_core::check_shape_budget_core`.
2. **Quantified Statement:** Permutation-invariant zero-dim handling (`0 ∈ shape → Ok 0`) and unbounded anti-overflow/budget guarantee `prod(shape) * elemBytes ≤ maxDs < 2^64`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_check_shape_budget_zero_and_safe
    (shape : List (BitVec 64)) (elemBytes maxDs : BitVec 64) :
    (0#64 ∈ shape → checkShapeBudget shape elemBytes maxDs = (errOk, 0#64) ∧ listProdNat shape * elemBytes.toNat = 0) ∧
    ((checkShapeBudget shape elemBytes maxDs).1 = errOk →
      (checkShapeBudget shape elemBytes maxDs).2.toNat = listProdNat shape ∧
      listProdNat shape * elemBytes.toNat ≤ maxDs.toNat ∧
      listProdNat shape * elemBytes.toNat < u64Mod) :=
  checkShapeBudget_zero_and_safe_proof shape elemBytes maxDs

/--
1. **Target & Provenance:** `nyx_storage::budget_core::packed_1d_slice_range_core`.
2. **Quantified Statement:** Unclamped `packed1dSliceRange` satisfies `StorageNegTailRejectSpec`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.storage_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.storage_neg_tail_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem storage_packed_1d_rejects_neg_tail : StorageNegTailRejectSpec packed1dSliceRange :=
  fun flatLen t0 t1 t2 t3 modeIdx maxDs hneg =>
    (packed1dSliceRange_safe_proof flatLen t0 t1 t2 t3 modeIdx maxDs).1 hneg

end NyxCore.Theorems
