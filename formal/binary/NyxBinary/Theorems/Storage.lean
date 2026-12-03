-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxCore.Specs.Storage
import NyxCore.Theorems.Storage
import NyxBinary.Specs.Storage
import NyxBinary.GeneratedStorage.NyxFvStoragePlacedWitness
import NyxBinary.Proofs.StorageScalar
import NyxBinary.Proofs.StoragePacked
import NyxBinary.Proofs.StorageLoop

/-!
# Public Track A1-pure Theorems for `nyx-fv-storage` (`NyxBinary.Theorems.Storage`)

Thin public entrypoint exporting:
1. Stock-linked ELF witness (`nyxFvStorage_linkedIn`),
2. Layout-generic `MultiPlacedLib.subroutineOk` proofs for all 7 exported C-ABI wrappers
   plus internal blocks `packed_1d_slice_range_core` (Block 8) and
   `check_shape_budget_core` (Block 7), and
3. Core arithmetic invariants bridging `NyxBinary.Specs.Storage` to `NyxCore.Theorems.Storage`.
-/

namespace NyxBinary.Theorems

open Arm64 Arm64.Obj Arm64.Process
open NyxCore.Specs.Storage NyxBinary.Specs.Storage

theorem nyxFvStorage_linkedIn :
    nyxFvStorageLib.LinkedIn nyxFvStorageElfBytes :=
  NyxBinary.nyxFvStorageLib_linkedIn

theorem account_budget_bytes_subroutineOk : AccountBudgetBytesStmt :=
  NyxBinary.Proofs.accountBudgetBytes_subroutineOk

theorem capped_solution_capacity_subroutineOk : CappedSolutionCapacityStmt :=
  NyxBinary.Proofs.cappedSolutionCapacity_subroutineOk

theorem validate_solution_count_subroutineOk : ValidateSolutionCountStmt :=
  NyxBinary.Proofs.validateSolutionCount_subroutineOk

theorem packed_5d_slice_bytes_subroutineOk : Packed5dSliceBytesStmt :=
  NyxBinary.Proofs.packed5dSliceBytes_subroutineOk

theorem packed_shape_from_tail_subroutineOk : PackedShapeFromTailStmt :=
  NyxBinary.Proofs.packedShapeFromTail_subroutineOk

theorem packed_1d_slice_range_core_ok : Packed1dSliceRangeCoreStmt :=
  NyxBinary.Proofs.packed1dSliceRangeCore_ok

theorem packed_1d_slice_range_subroutineOk : Packed1dSliceRangeStmt :=
  NyxBinary.Proofs.packed1dSliceRange_subroutineOk

theorem check_shape_budget_core_ok : CheckShapeBudgetCoreStmt :=
  NyxBinary.Proofs.checkShapeBudgetCore_ok

theorem check_shape_budget_subroutineOk : CheckShapeBudgetStmt :=
  NyxBinary.Proofs.checkShapeBudget_subroutineOk

theorem storage_binary_spec_invariants :
    (∀ total add maxTotal : BitVec 64, (accountBudgetBytes total add maxTotal).1 = errOk →
      (accountBudgetBytes total add maxTotal).2.toNat = total.toNat + add.toNat ∧
      total.toNat + add.toNat ≤ maxTotal.toNat ∧
      total.toNat + add.toNat < u64Mod) ∧
    (∀ nSol maxSol fileBytes : BitVec 64,
      let cap := cappedSolutionCapacity nSol maxSol fileBytes
      cap.toNat ≤ nSol.toNat ∧ cap.toNat ≤ maxSol.toNat ∧ cap.toNat ≤ 4096 ∧
        cap.toNat ≤ fileBytes.toNat / 16) ∧
    StorageNegTailRejectSpec packed1dSliceRange ∧
    (∀ (shape : List (BitVec 64)) (elemBytes maxDs : BitVec 64),
      0#64 ∈ shape → checkShapeBudget shape elemBytes maxDs = (errOk, 0#64)) :=
  ⟨NyxCore.Theorems.storage_account_budget_safe,
   NyxCore.Theorems.storage_capped_solution_capacity_bounded,
   NyxCore.Theorems.storage_packed_1d_rejects_neg_tail,
   fun shape elemBytes maxDs h0 =>
     (NyxCore.Theorems.storage_check_shape_budget_zero_and_safe shape elemBytes maxDs).1 h0 |>.1⟩

end NyxBinary.Theorems
