-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Storage
import NyxBinary.Proofs.StoragePlacedCode
import ProofLib
import ProofLib.SepLogic
import ProofLib.Sep.Interval

/-!
# Track A1 Machine-Code Correctness Proofs for Scalar Blocks of `nyx-fv-storage` (`NyxBinary.Proofs.StorageScalar`)

Proves layout-generic AArch64 correctness (`MultiPlacedLib.subroutineOk` / `subroutine_ok`)
for the scalar storage budget blocks of `nyx_fv_storage_cli.elf`:
- Block 0: `nyx_fv_account_budget_bytes` (`accountBudgetBytes_subroutineOk`)
- Block 9: `nyx_storage::budget_core::capped_solution_capacity_core` (`cappedSolutionCapacityCore_block_ok`)
- Block 1: `nyx_fv_capped_solution_capacity` (`cappedSolutionCapacity_subroutineOk`)
- Block 6: `nyx_fv_validate_solution_count` (`validateSolutionCount_subroutineOk`)
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib
open NyxBinary NyxBinary.Specs.Storage

section
arm64_proof_prelude

/-! ## Shared BitVec & Postcondition Helpers -/

private theorem bv64_ult_eq_decide (x y : BitVec 64) :
    x.ult y = decide (x.toNat < y.toNat) := by
  cases h : x.ult y
  · have hnt : ¬ (x.toNat < y.toNat) := fun hlt => by
      have := BitVec.ult_iff_lt.mpr (BitVec.lt_def.mpr hlt)
      rw [h] at this; cases this
    simp [hnt]
  · have hlt : x.toNat < y.toNat := BitVec.lt_def.mp (BitVec.ult_iff_lt.mp h)
    simp [hlt]

private theorem bv64_ule_eq_decide (x y : BitVec 64) :
    x.ule y = decide (x.toNat ≤ y.toNat) := by
  cases h : x.ule y
  · have hnt : ¬ (x.toNat ≤ y.toNat) := fun hle => by
      have := BitVec.ule_iff_le.mpr (BitVec.le_def.mpr hle)
      rw [h] at this; cases this
    simp [hnt]
  · have hle : x.toNat ≤ y.toNat := BitVec.le_def.mp (BitVec.ule_iff_le.mp h)
    simp [hle]

private theorem ushiftRight_4_eq_div16 (x : BitVec 64) :
    x >>> 4 = BitVec.ofNat 64 (x.toNat / 16) := by
  apply BitVec.eq_of_toNat_eq
  have hx := x.isLt
  simp only [BitVec.toNat_ushiftRight, BitVec.toNat_ofNat, Nat.shiftRight_eq_div_pow]
  rw [Nat.mod_eq_of_lt (by omega)]

private theorem bv64_csel_min3_eq_cappedSolutionCapacity (nSol maxSol fileBytes : BitVec 64) :
    (let x8 := fileBytes >>> 4
     let x9 := if maxSol.ult nSol = true then maxSol else nSol
     let x8' := if x9.ult x8 = true then x9 else x8
     if x8'.ult 4096#64 = true then x8' else 4096#64) =
    NyxCore.Specs.Storage.cappedSolutionCapacity nSol maxSol fileBytes := by
  dsimp only [NyxCore.Specs.Storage.cappedSolutionCapacity, NyxCore.Specs.Storage.u64Min]
  rw [ushiftRight_4_eq_div16]
  simp only [bv64_ult_eq_decide, decide_eq_true_eq]
  apply BitVec.eq_of_toNat_eq
  have h4096 : (4096#64 : BitVec 64).toNat = 4096 := by decide
  have hdiv : (BitVec.ofNat 64 (fileBytes.toNat / 16)).toNat = fileBytes.toNat / 16 := by
    rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt (Nat.lt_of_le_of_lt (Nat.div_le_self _ _) fileBytes.isLt)]
  simp only [apply_ite BitVec.toNat, h4096, hdiv]
  grind

private theorem add_ult_left_iff (total add : BitVec 64) :
    (add + total).ult add = true ↔ ¬ (total.toNat + add.toNat < NyxCore.Specs.Storage.u64Mod) := by
  dsimp only [NyxCore.Specs.Storage.u64Mod]
  rw [bv64_ult_eq_decide, decide_eq_true_eq]
  have ht := total.isLt
  have ha := add.isLt
  rw [BitVec.toNat_add]
  by_cases hlt : total.toNat + add.toNat < 2 ^ 64
  · have hlt' : add.toNat + total.toNat < 2 ^ 64 := by omega
    rw [Nat.mod_eq_of_lt hlt']
    omega
  · have hmod : (add.toNat + total.toNat) % 2 ^ 64 = add.toNat + total.toNat - 2 ^ 64 := by
      omega
    rw [hmod]
    omega

private theorem add_ult_right_iff (total add : BitVec 64) :
    (total + add).ult add = true ↔ ¬ (total.toNat + add.toNat < NyxCore.Specs.Storage.u64Mod) := by
  rw [BitVec.add_comm]
  exact add_ult_left_iff total add

private theorem getLsbD_63_eq_i64IsNeg (x : BitVec 64) :
    x.getLsbD 63 = NyxCore.Specs.Storage.i64IsNeg x := by
  dsimp only [NyxCore.Specs.Storage.i64IsNeg, NyxCore.Specs.Storage.i64Sign]
  rw [Bool.eq_iff_iff]
  simp only [decide_eq_true_eq, BitVec.getLsbD, Nat.testBit_eq_decide_div_mod_eq]
  have hx := x.isLt
  omega

private theorem umulh_eq_zero_iff (x y : BitVec 64) :
    (BitVec.setWidth 64 ((BitVec.setWidth 128 x * BitVec.setWidth 128 y) >>> 64) == 0#64) =
      decide (x.toNat * y.toNat < NyxCore.Specs.Storage.u64Mod) := by
  rw [Bool.eq_iff_iff, beq_iff_eq, decide_eq_true_eq]
  exact ProofLib.mulHi64_eq_zero_iff x y

local macro "finish_scalar_out" ppSpace hrun:ident ppSpace hres:term : tactic =>
  `(tactic| (
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, $hrun:ident]) ?_
    refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
      by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
    rw [pure_sepConj_of_true (by simp [$hres:term, wp_norm, arm64_norm])]
    simp (config := { decide := true }) only [$hres:term, emp_sepConj, Bool.false_eq_true, ↓reduceIte] at hm ⊢
    exact hm))

/-! ## Block 0: `nyx_fv_account_budget_bytes` -/

/-- Machine-code correctness of `nyx_fv_account_budget_bytes` (Block 0) across all valid placements. -/
theorem accountBudgetBytes_subroutineOk : AccountBudgetBytesStmt := by
  refine nyxStgMultiSubroutineOk_of_plain "nyx_fv_account_budget_bytes" 0 (off := 0)
    (fun P X => nyxStgProg0_rebase P X) (fun _ => accountBudgetBytesSpec) (hok := fun P => ?_)
  dsimp only [accountBudgetBytesSpec]
  wp_entry "nyx_fv_account_budget_bytes" args s0
  rcases args with ⟨total, add, maxTotal, out, oldOut⟩
  dsimp only at *
  wp_sym_steps
  wp_if hcs
  · have hovf : ¬ (total.toNat + add.toNat < NyxCore.Specs.Storage.u64Mod) := by
      first | exact (add_ult_left_iff total add).mp hcs | exact (add_ult_right_iff total add).mp hcs
    have hchk : NyxCore.Specs.Storage.checkedAddU64 total add = none := by
      simp [NyxCore.Specs.Storage.checkedAddU64, hovf]
    have hres : NyxCore.Specs.Storage.accountBudgetBytes total add maxTotal =
        (NyxCore.Specs.Storage.errOverflow, 0#64) := by
      simp [NyxCore.Specs.Storage.accountBudgetBytes, hchk]
    finish_scalar_out hrun hres
  · wp_sym_steps
    wp_if hls
    all_goals
      have hsum : total.toNat + add.toNat < NyxCore.Specs.Storage.u64Mod := by
        by_cases hlt : total.toNat + add.toNat < NyxCore.Specs.Storage.u64Mod
        · exact hlt
        · exfalso
          first | exact hcs ((add_ult_left_iff total add).mpr hlt) | exact hcs ((add_ult_right_iff total add).mpr hlt)
      have hchk : NyxCore.Specs.Storage.checkedAddU64 total add =
          some (BitVec.ofNat 64 (total.toNat + add.toNat)) := by
        simp [NyxCore.Specs.Storage.checkedAddU64, hsum]
      have heq_bv1 : add + total = BitVec.ofNat 64 (total.toNat + add.toNat) := by
        apply BitVec.eq_of_toNat_eq
        rw [BitVec.toNat_add, BitVec.toNat_ofNat, Nat.add_comm]
      have heq_bv2 : total + add = BitVec.ofNat 64 (total.toNat + add.toNat) := by
        rw [BitVec.add_comm]; exact heq_bv1
      have htonat : (BitVec.ofNat 64 (total.toNat + add.toNat)).toNat = total.toNat + add.toNat := by
        rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt hsum]
    · have hle : total.toNat + add.toNat ≤ maxTotal.toNat := by
        rw [bv64_ule_eq_decide, decide_eq_true_eq] at hls
        first | rw [heq_bv1, htonat] at hls | rw [heq_bv2, htonat] at hls
        exact hls
      have hmax : ¬ (maxTotal.toNat < total.toNat + add.toNat) := by omega
      have hres : NyxCore.Specs.Storage.accountBudgetBytes total add maxTotal =
          (NyxCore.Specs.Storage.errOk, BitVec.ofNat 64 (total.toNat + add.toNat)) := by
        unfold NyxCore.Specs.Storage.accountBudgetBytes
        simp only [hchk, htonat, hmax, ↓reduceIte]
      wp_sym_steps
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
      refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
        by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
      rw [pure_sepConj_of_true (by simp [hres, wp_norm, arm64_norm])]
      simpa [hres, heq_bv1, heq_bv2, emp_sepConj] using hm
    · have hmax : maxTotal.toNat < total.toNat + add.toNat := by
        rw [bv64_ule_eq_decide, decide_eq_true_eq] at hls
        first | rw [heq_bv1, htonat] at hls | rw [heq_bv2, htonat] at hls
        omega
      have hres : NyxCore.Specs.Storage.accountBudgetBytes total add maxTotal =
          (NyxCore.Specs.Storage.errExceedsBudget, 0#64) := by
        unfold NyxCore.Specs.Storage.accountBudgetBytes
        simp only [hchk, htonat, hmax, ↓reduceIte]
      finish_scalar_out hrun hres

/-! ## Block 9: `nyx_storage::budget_core::capped_solution_capacity_core` -/

/-- Block-level `subroutine_ok` for Block 9 (`nyx_storage::budget_core::capped_solution_capacity_core`)
    wrapped with `nyxFvStorageLib.withCodeLoaded`, parameterized by `X` for tail-call transfer. -/
theorem cappedSolutionCapacityCore_block_ok (P : NyxStoragePlaced)
    (X : String → Option (State → State) := fun _ => none) :
    subroutine_ok (nyxFvStorageLib.blockProgram P.mpl 9 X) P.pl9.base
      (nyxFvStorageLib.withCodeLoaded P.mpl cappedSolutionCapacitySpec) := by
  rw [← nyxStgProg9_rebase P X]
  dsimp only [MultiPlacedLib.withCodeLoaded, cappedSolutionCapacitySpec]
  wp_entry "nyx_storage::budget_core::capped_solution_capacity_core" args s0
  rcases args with ⟨nSol, maxSol, fileBytes⟩
  dsimp only at *
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
  refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
    by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
  rw [pure_sepConj_of_true (by
    simp only [wp_norm, arm64_norm]
    exact bv64_csel_min3_eq_cappedSolutionCapacity nSol maxSol fileBytes)]
  simpa [emp_sepConj] using hm

/-! ## Block 1: `nyx_fv_capped_solution_capacity` -/

/-- Layout-generic `CappedSolutionCapacityStmt` for Block 1 (`nyx_fv_capped_solution_capacity`),
    discharging its tail-call `b` into Block 9 (`cappedSolutionCapacityCore_block_ok`). -/
theorem cappedSolutionCapacity_subroutineOk : CappedSolutionCapacityStmt := by
  refine nyxStgMultiSubroutineOk_of_withCL "nyx_fv_capped_solution_capacity" 1 (off := 0)
    (fun P X => nyxStgProg1_rebase P X) (fun _ => cappedSolutionCapacitySpec) (hok := fun P => ?_)
  dsimp only [MultiPlacedLib.withCodeLoaded, cappedSolutionCapacitySpec]
  wp_entry "nyx_fv_capped_solution_capacity" args s0
  rcases args with ⟨nSol, maxSol, fileBytes⟩
  dsimp only at *
  have hcall_blk := Arm64.Obj.MultiPlacedLib.subroutine_ok_of_block
    (P := (nyxStgProg1 P).rebase P.pl1.base) (j := 9) (by decide)
    (cappedSolutionCapacityCore_block_ok P)
    (by intro pc; simp only [nyxStgProg1, Arm64.Obj.PlacedLib.externAt?_program_rebase_none])
    (by simp [nyxStgProg1, Arm64.Obj.PlacedLib.program, Arm64.Program.rebase])
  wp_tailcall hcall_blk (nSol, maxSol, fileBytes)
  wp_done

/-! ## Block 6: `nyx_fv_validate_solution_count` -/

/-- Machine-code correctness of `nyx_fv_validate_solution_count` (Block 6) across all valid placements. -/
theorem validateSolutionCount_subroutineOk : ValidateSolutionCountStmt := by
  refine nyxStgMultiSubroutineOk_of_plain "nyx_fv_validate_solution_count" 6 (off := 0)
    (fun P X => nyxStgProg6_rebase P X) (fun _ => validateSolutionCountSpec) (hok := fun P => ?_)
  dsimp only [validateSolutionCountSpec]
  wp_entry "nyx_fv_validate_solution_count" args s0
  rcases args with ⟨rawN, minBps, maxSol, fileBytes, out, oldOut⟩
  dsimp only at *
  by_cases hneg : NyxCore.Specs.Storage.i64IsNeg rawN = true
  · have hbit : rawN.getLsbD 63 = true := by rw [getLsbD_63_eq_i64IsNeg]; exact hneg
    have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
        (NyxCore.Specs.Storage.errNegativeDimension, 0#64) := by
      simp [NyxCore.Specs.Storage.validateSolutionCount, hneg]
    finish_scalar_out hrun hres
  · simp only [Bool.not_eq_true] at hneg
    have hbit : rawN.getLsbD 63 = false := by rw [getLsbD_63_eq_i64IsNeg]; exact hneg
    by_cases hsol : maxSol.toNat < rawN.toNat
    · have hhi : maxSol.ult rawN = true := by rw [bv64_ult_eq_decide]; exact decide_eq_true hsol
      have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
          (NyxCore.Specs.Storage.errExceedsBudget, 0#64) := by
        simp [NyxCore.Specs.Storage.validateSolutionCount, hneg, hsol]
      finish_scalar_out hrun hres
    · have hhi : maxSol.ult rawN = false := by rw [bv64_ult_eq_decide]; exact decide_eq_false hsol
      by_cases hmin : minBps = 0#64
      · have hcbz : (minBps == 0#64) = true := beq_iff_eq.mpr hmin
        have hmin0 : ¬ (0 < minBps.toNat) := by subst hmin; decide
        have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
            (NyxCore.Specs.Storage.errOk, rawN) := by
          simp [NyxCore.Specs.Storage.validateSolutionCount, hneg, hsol, hmin0]
        finish_scalar_out hrun hres
      · have hcbz : (minBps == 0#64) = false := beq_eq_false_iff_ne.mpr hmin
        have hmin_pos : 0 < minBps.toNat := by
          have : minBps.toNat ≠ 0 := fun h0 => hmin (BitVec.eq_of_toNat_eq (by simpa using h0))
          omega
        by_cases hmul : rawN.toNat * minBps.toNat < NyxCore.Specs.Storage.u64Mod
        · have humulh :
              (BitVec.setWidth 64 ((BitVec.setWidth 128 rawN * BitVec.setWidth 128 minBps) >>> 64) == 0#64) = true := by
            rw [umulh_eq_zero_iff]; exact decide_eq_true hmul
          have hsat : NyxCore.Specs.Storage.satMulU64 rawN minBps = rawN * minBps := by
            dsimp only [NyxCore.Specs.Storage.satMulU64]
            simp only [hmul, ↓reduceIte]
            apply BitVec.eq_of_toNat_eq
            rw [BitVec.toNat_ofNat, BitVec.toNat_mul]
          by_cases hfile : fileBytes.toNat < (rawN * minBps).toNat
          · have hls : (rawN * minBps).ule fileBytes = false := by
              rw [bv64_ule_eq_decide]; exact decide_eq_false (by omega)
            have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
                (NyxCore.Specs.Storage.errExceedsBudget, 0#64) := by
              unfold NyxCore.Specs.Storage.validateSolutionCount
              simp only [hneg, Bool.false_eq_true, ↓reduceIte, hsol, hmin_pos, hsat, true_and, hfile]
            finish_scalar_out hrun hres
          · have hls : (rawN * minBps).ule fileBytes = true := by
              rw [bv64_ule_eq_decide]; exact decide_eq_true (by omega)
            have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
                (NyxCore.Specs.Storage.errOk, rawN) := by
              unfold NyxCore.Specs.Storage.validateSolutionCount
              simp only [hneg, Bool.false_eq_true, ↓reduceIte, hsol, hmin_pos, hsat, true_and, hfile]
            finish_scalar_out hrun hres
        · have humulh :
              (BitVec.setWidth 64 ((BitVec.setWidth 128 rawN * BitVec.setWidth 128 minBps) >>> 64) == 0#64) = false := by
            rw [umulh_eq_zero_iff]; exact decide_eq_false hmul
          have hsat : NyxCore.Specs.Storage.satMulU64 rawN minBps = 0xFFFFFFFFFFFFFFFF#64 := by
            dsimp only [NyxCore.Specs.Storage.satMulU64]
            simp only [hmul, ↓reduceIte]
          by_cases hfile : fileBytes.toNat < (0xFFFFFFFFFFFFFFFF#64 : BitVec 64).toNat
          · have hhi2 : fileBytes.ult 0xFFFFFFFFFFFFFFFF#64 = true := by
              rw [bv64_ult_eq_decide]; exact decide_eq_true hfile
            have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
                (NyxCore.Specs.Storage.errExceedsBudget, 0#64) := by
              unfold NyxCore.Specs.Storage.validateSolutionCount
              simp only [hneg, Bool.false_eq_true, ↓reduceIte, hsol, hmin_pos, hsat, true_and, hfile]
            finish_scalar_out hrun hres
          · have hhi2 : fileBytes.ult 0xFFFFFFFFFFFFFFFF#64 = false := by
              rw [bv64_ult_eq_decide]; exact decide_eq_false hfile
            have hres : NyxCore.Specs.Storage.validateSolutionCount rawN minBps maxSol fileBytes =
                (NyxCore.Specs.Storage.errOk, rawN) := by
              unfold NyxCore.Specs.Storage.validateSolutionCount
              simp only [hneg, Bool.false_eq_true, ↓reduceIte, hsol, hmin_pos, hsat, true_and, hfile]
            finish_scalar_out hrun hres

end

end NyxBinary.Proofs
