-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxCore.Specs.Storage
import NyxBinary.Specs.Storage

/-!
# Track A1-pure Comparator Challenge Declarations (`NyxBinaryChallenge.Storage`)

Independent challenge declarations importing ONLY trusted specifications
(`NyxCore.Specs.Storage`, `NyxBinary.Specs.Storage`, `Arm64.*`, zero `ProofLib`,
zero `Proofs/`, zero `Tests/`, zero `PlacedWitness`/`ElfFacts`).
-/

namespace NyxBinary.Theorems

open Arm64 Arm64.Obj Arm64.Process
open NyxCore.Specs.Storage NyxBinary.Specs.Storage

theorem nyxFvStorage_linkedIn :
    nyxFvStorageLib.LinkedIn nyxFvStorageElfBytes := by sorry

theorem account_budget_bytes_subroutineOk : AccountBudgetBytesStmt := by sorry

theorem capped_solution_capacity_subroutineOk : CappedSolutionCapacityStmt := by sorry

theorem validate_solution_count_subroutineOk : ValidateSolutionCountStmt := by sorry

theorem packed_5d_slice_bytes_subroutineOk : Packed5dSliceBytesStmt := by sorry

theorem packed_shape_from_tail_subroutineOk : PackedShapeFromTailStmt := by sorry

theorem packed_1d_slice_range_core_ok : Packed1dSliceRangeCoreStmt := by sorry

theorem packed_1d_slice_range_subroutineOk : Packed1dSliceRangeStmt := by sorry

theorem check_shape_budget_core_ok : CheckShapeBudgetCoreStmt := by sorry

theorem check_shape_budget_subroutineOk : CheckShapeBudgetStmt := by sorry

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
      0#64 ∈ shape → checkShapeBudget shape elemBytes maxDs = (errOk, 0#64)) := by sorry

end NyxBinary.Theorems

namespace NyxBinary.Tests

open Arm64 Arm64.Obj Arm64.Process
open NyxBinary.Specs.Storage

theorem nyxFvStorage_non_vacuity :
    Nonempty (nyxFvStorageLib.LinkedIn nyxFvStorageElfBytes) ∧
      ∃ (mpl : Obj.MultiPlacement),
        nyxFvStorageLib.Placeable mpl ∧
        ∃ (s0 : State) (total add maxTotal out oldOut : BitVec 64),
          AapcsEntry s0 (nyxFvStorageLib.fnAddr mpl "nyx_fv_account_budget_bytes") ∧
          (s0.mem ⊨ (nyxFvStorageLib.withCodeLoaded mpl accountBudgetBytesSpec).pre
            (total, add, maxTotal, out, oldOut) s0) := by
  sorry

theorem packed_1d_clamped_mutation_disproof : ¬ Packed1dSliceRangeClampedStmt := by sorry

end NyxBinary.Tests
