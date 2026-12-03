-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Storage
import NyxBinary.Proofs.StoragePlacedCode
import ProofLib
import ProofLib.SepLogic
import ProofLib.Sep.Interval
import ProofLib.SepLogic.WP.StepsSimd
import ProofLib.Disproof

/-!
# Machine-Code Correctness Proofs & Mutation Disproof for Packed Storage Blocks (`NyxBinary.Proofs.StoragePacked`)

Proves layout-generic AArch64 correctness (`MultiPlacedLib.subroutineOk` / `subroutine_ok`) for:
- Block 4: `nyx_fv_packed_5d_slice_bytes` (`packed5dSliceBytes_subroutineOk`)
- Block 5: `nyx_fv_packed_shape_from_tail` (`packedShapeFromTail_subroutineOk`)
- Block 8: `nyx_storage::budget_core::packed_1d_slice_range_core`
  (`packed1dSliceRangeCore_block_ok`, `packed1dSliceRangeCore_ok`)
- Block 3: `nyx_fv_packed_1d_slice_range` (`packed1dSliceRange_subroutineOk`)

Also refutes the mutated legacy `.max(0)` negative-tail-clamped contract
`Packed1dSliceRangeClampedStmt` (`packed1dSliceRangeClamped_not_subroutineOk`).
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib ProofLib.Disproof
open NyxBinary NyxBinary.Specs.Storage NyxCore.Specs.Storage

section
arm64_proof_prelude

/-! ## Shared `BitVec` / `UInt64` / Spatial Helpers -/

private theorem bv64_beq_zero_eq_decide (a : BitVec 64) :
    (a == 0#64) = decide (a.toNat = 0) := by
  by_cases h : a = 0#64
  · subst h; decide
  · have hne : a.toNat ≠ 0 := fun hz => h (BitVec.eq_of_toNat_eq (by simpa using hz))
    simp [h, hne]

private theorem umulh_eq_zero_iff (a b : BitVec 64) :
    (BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64) == 0#64) =
      decide (a.toNat * b.toNat < u64Mod) := by
  rw [BitVec.setWidth_umulh, bv64_beq_zero_eq_decide]
  have ha := a.isLt
  have hb := b.isLt
  have hpow : 2 ^ 64 * 2 ^ 64 = 2 ^ 128 := by decide
  have hprod : a.toNat * b.toNat < 2 ^ 128 := by
    calc a.toNat * b.toNat < 2 ^ 64 * 2 ^ 64 := Nat.mul_lt_mul'' ha hb
      _ = 2 ^ 128 := hpow
  have hhi : (a.toNat * b.toNat) >>> 64 < 2 ^ 64 := by
    rw [Nat.shiftRight_eq_div_pow]
    exact Nat.div_lt_of_lt_mul (by omega)
  rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt hhi, Nat.shiftRight_eq_div_pow]
  have hdiv : ((a.toNat * b.toNat) / 2 ^ 64 = 0) ↔ (a.toNat * b.toNat < u64Mod) :=
    Nat.div_eq_zero_iff.trans (or_iff_right (by decide))
  by_cases h : a.toNat * b.toNat < u64Mod
  · simp [h, hdiv.mpr h]
  · simp [h, show ¬ ((a.toNat * b.toNat) / 2 ^ 64 = 0) from fun hz => h (hdiv.mp hz)]

private theorem zero_ne_umulh_eq (a b : BitVec 64) :
    (0#64 != BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64)) =
      !decide (a.toNat * b.toNat < u64Mod) := by
  have h := umulh_eq_zero_iff a b
  have hcomm : (0#64 != BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64)) =
      !(BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64) == 0#64) := by
    generalize BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64) = z
    by_cases hz : z = 0#64
    · subst hz; decide
    · have h1 : (0#64 != z) = true := bne_iff_ne.mpr (Ne.symm hz)
      have h2 : (z == 0#64) = false := beq_false_of_ne hz
      rw [h1, h2]; rfl
  rw [hcomm, h]

private theorem checkedMulU64_of_lt {a b : BitVec 64} (h : a.toNat * b.toNat < u64Mod) :
    checkedMulU64 a b = some (a * b) := by
  unfold checkedMulU64
  simp only [h, ↓reduceIte]
  rfl

private theorem checkedMulU64_of_not_lt {a b : BitVec 64} (h : ¬ a.toNat * b.toNat < u64Mod) :
    checkedMulU64 a b = none := by
  unfold checkedMulU64
  simp [h]

private theorem lsr61_eq_zero_iff (x : BitVec 64) :
    (x >>> 61 == 0#64) = decide (x.toNat * 8 < u64Mod) := by
  rw [bv64_beq_zero_eq_decide, BitVec.toNat_ushiftRight, Nat.shiftRight_eq_div_pow]
  have hdiv : (x.toNat / 2 ^ 61 = 0) ↔ (x.toNat * 8 < u64Mod) := by
    rw [Nat.div_eq_zero_iff, or_iff_right (by decide)]
    dsimp only [u64Mod]
    constructor <;> intro h <;> omega
  by_cases h : x.toNat * 8 < u64Mod
  · simp [h, hdiv.mpr h]
  · simp [h, show ¬ (x.toNat / 2 ^ 61 = 0) from fun hz => h (hdiv.mp hz)]

private theorem checkedMul8_of_lt {x : BitVec 64} (h : x.toNat * 8 < u64Mod) :
    checkedMulU64 x 8#64 = some (x <<< 3) := by
  unfold checkedMulU64
  have h8 : (8#64 : BitVec 64).toNat = 8 := by decide
  simp only [h8, h, ↓reduceIte]
  congr 1
  apply BitVec.eq_of_toNat_eq
  rw [BitVec.toNat_ofNat, BitVec.toNat_shiftLeft, Nat.shiftLeft_eq]

private theorem checkedMul8_of_not_lt {x : BitVec 64} (h : ¬ x.toNat * 8 < u64Mod) :
    checkedMulU64 x 8#64 = none := by
  unfold checkedMulU64
  have h8 : (8#64 : BitVec 64).toNat = 8 := by decide
  simp [h8, h]

private theorem u64_ule_iff_le (a b : BitVec 64) :
    a.ule b = decide (a.toNat ≤ b.toNat) := by
  cases h : a.ule b
  · have hnt : ¬ a.toNat ≤ b.toNat := fun hle => by
      have := BitVec.ule_iff_le.mpr (BitVec.le_def.mpr hle)
      rw [h] at this; cases this
    simp [hnt]
  · have hle : a.toNat ≤ b.toNat := BitVec.le_def.mp (BitVec.ule_iff_le.mp h)
    simp [hle]

private theorem u64_ule_eq_not_decide_lt (a b : BitVec 64) :
    a.ule b = !decide (b.toNat < a.toNat) := by
  rw [u64_ule_iff_le]
  by_cases h : b.toNat < a.toNat
  · have hnt : ¬ a.toNat ≤ b.toNat := by omega
    simp only [h, hnt, decide_false, decide_true, Bool.not_true]
  · have hle : a.toNat ≤ b.toNat := by omega
    simp only [h, hle, decide_false, decide_true, Bool.not_false]

private theorem ccmp4_ne_chain (d1 d2 d3 d4 : BitVec 64) :
    (if (if (if (d4 != 0#64) = true then (d3 != 0#64) else false) = true then
        (d2 != 0#64) else false) = true then
      (d1 != 0#64) else false) =
      !(d1 == 0#64 || d2 == 0#64 || d3 == 0#64 || d4 == 0#64) := by
  cases h1 : d1 == 0#64 <;> cases h2 : d2 == 0#64 <;>
    cases h3 : d3 == 0#64 <;> cases h4 : d4 == 0#64 <;>
    simp [bne, h1, h2, h3, h4]

/-! ## Block 4: `nyx_fv_packed_5d_slice_bytes` -/

theorem packed5dSliceBytes_subroutineOk : Packed5dSliceBytesStmt := by
  refine nyxStgMultiSubroutineOk_of_plain "nyx_fv_packed_5d_slice_bytes" 4 (off := 0)
    (fun P X => nyxStgProg4_rebase P X) (fun _ => packed5dSliceBytesSpec) (hok := fun P => ?_)
  dsimp only [packed5dSliceBytesSpec]
  wp_entry "nyx_fv_packed_5d_slice_bytes" args s0
  rcases args with ⟨d0, d1, d2, d3, d4, modeIdx, maxDs, out, old0, old1⟩
  dsimp only at *
  have hpc0 : s0.pc = P.pl4.base + 0#64 := by simp [hpc]
  wp_sym_steps 2
  dsimp only [packed5dSliceBytes]
  by_cases h0 : d0.toNat ≤ modeIdx.toNat
  · have hule : d0.ule modeIdx = true := by rw [u64_ule_iff_le]; exact decide_eq_true h0
    simp only [h0, hule, ↓reduceIte]
    wp_sym_steps
    wp_done
  · have hule : d0.ule modeIdx = false := by rw [u64_ule_iff_le]; exact decide_eq_false h0
    simp only [h0, hule, Bool.false_eq_true, ↓reduceIte]
    wp_sym_steps
    simp only [ccmp4_ne_chain]
    by_cases hz : (d1 == 0#64 || d2 == 0#64 || d3 == 0#64 || d4 == 0#64) = true
    · simp only [hz, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
      wp_sym_steps
      dsimp only [u64PairAt] at *
      wp_sym_steps
      wp_done
    · simp only [hz, Bool.not_false, Bool.false_eq_true, ↓reduceIte]
      wp_sym_steps
      simp only [zero_ne_umulh_eq]
      by_cases h12 : d1.toNat * d2.toNat < u64Mod
      · simp only [h12, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
          checkedMulU64_of_lt h12]
        wp_sym_steps
        simp only [zero_ne_umulh_eq]
        by_cases h123 : (d1 * d2).toNat * d3.toNat < u64Mod
        · simp only [h123, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
            checkedMulU64_of_lt h123]
          wp_sym_steps
          simp only [zero_ne_umulh_eq]
          by_cases h1234 : (d1 * d2 * d3).toNat * d4.toNat < u64Mod
          · simp only [h1234, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
              checkedMulU64_of_lt h1234]
            wp_sym_steps
            simp only [lsr61_eq_zero_iff]
            by_cases h8 : (d1 * d2 * d3 * d4).toNat * 8 < u64Mod
            · simp only [h8, checkedMul8_of_lt h8]
              wp_sym_steps
              simp only [u64_ule_eq_not_decide_lt]
              by_cases hmax : maxDs.toNat < ((d1 * d2 * d3 * d4) <<< 3).toNat
              · simp only [hmax, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
                wp_sym_steps
                wp_done
              · simp only [hmax, decide_false, Bool.not_false, ↓reduceIte]
                wp_sym_steps
                dsimp only [u64PairAt] at *
                wp_sym_steps
                wp_done
            · simp only [h8, checkedMul8_of_not_lt h8]
              wp_sym_steps
              wp_done
          · simp only [h1234, decide_false, Bool.not_false, ↓reduceIte,
              checkedMulU64_of_not_lt h1234]
            wp_sym_steps
            wp_done
        · simp only [h123, decide_false, Bool.not_false, ↓reduceIte,
            checkedMulU64_of_not_lt h123]
          wp_sym_steps
          wp_done
      · simp only [h12, decide_false, Bool.not_false, ↓reduceIte, checkedMulU64_of_not_lt h12]
        wp_sym_steps
        wp_done

/-! ## Block 5: `nyx_fv_packed_shape_from_tail` -/

private theorem bv64_getLsbD63_eq_i64IsNeg (x : BitVec 64) :
    x.getLsbD 63 = i64IsNeg x := by
  unfold i64IsNeg
  have hm := BitVec.msb_eq_getLsbD_last x
  change x.msb = x.getLsbD 63 at hm
  rw [← hm]
  dsimp only [i64Sign]
  cases h : x.msb
  · have hlt : 2 * x.toNat < 2 ^ 64 := BitVec.msb_eq_false_iff_two_mul_lt.mp h
    simp [show ¬ (2 ^ 63 ≤ x.toNat) by omega]
  · have hge : ¬ (2 * x.toNat < 2 ^ 64) := fun hlt => by
      have hf := BitVec.msb_eq_false_iff_two_mul_lt.mpr hlt
      rw [h] at hf; cases hf
    simp [show 2 ^ 63 ≤ x.toNat by omega]

private theorem or4_getLsbD63_eq (t0 t1 t2 t3 : BitVec 64) :
    ((t1 ||| t0 ||| (t2 ||| t3)).getLsbD 63) =
      (i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) := by
  rw [BitVec.getLsbD_or, BitVec.getLsbD_or, BitVec.getLsbD_or]
  simp only [bv64_getLsbD63_eq_i64IsNeg]
  cases i64IsNeg t0 <;> cases i64IsNeg t1 <;> cases i64IsNeg t2 <;> cases i64IsNeg t3 <;> rfl

private theorem bv64_div_eq_u64Div (a b : BitVec 64) :
    a / b = u64Div a b := by
  apply BitVec.eq_of_toNat_eq
  unfold u64Div
  rw [BitVec.toNat_udiv, BitVec.toNat_ofNat]
  exact (Nat.mod_eq_of_lt (Nat.lt_of_le_of_lt (Nat.div_le_self _ _) a.isLt)).symm

theorem packedShapeFromTail_subroutineOk : PackedShapeFromTailStmt := by
  refine nyxStgMultiSubroutineOk_of_plain "nyx_fv_packed_shape_from_tail" 5 (off := 0)
    (fun P X => nyxStgProg5_rebase P X) (fun _ => packedShapeFromTailSpec) (hok := fun P => ?_)
  dsimp only [packedShapeFromTailSpec]
  wp_entry "nyx_fv_packed_shape_from_tail" args s0
  rcases args with ⟨flatLen, t0, t1, t2, t3, outDims, outNeeds, old0, old1, old2, old3, old4, oldNeeds⟩
  dsimp only at *
  have hpc0 : s0.pc = P.pl5.base + 0#64 := by simp [hpc]
  wp_sym_steps
  dsimp only [packedShapeFromTail]
  simp only [or4_getLsbD63_eq]
  by_cases hneg : (i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) = true
  · simp only [hneg, ↓reduceIte]
    wp_sym_steps
    wp_done
  · simp only [hneg, Bool.false_eq_true, ↓reduceIte]
    wp_sym_steps
    simp only [zero_ne_umulh_eq]
    by_cases h01 : t0.toNat * t1.toNat < u64Mod
    · simp only [h01, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
        checkedMulU64_of_lt h01]
      wp_sym_steps
      simp only [zero_ne_umulh_eq]
      by_cases h012 : (t0 * t1).toNat * t2.toNat < u64Mod
      · simp only [h012, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
          checkedMulU64_of_lt h012]
        wp_sym_steps
        simp only [zero_ne_umulh_eq]
        by_cases h0123 : (t0 * t1 * t2).toNat * t3.toNat < u64Mod
        · simp only [h0123, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
            checkedMulU64_of_lt h0123]
          wp_sym_steps
          by_cases hzero : (t0 * t1 * t2 * t3 == 0#64) = true
          · simp only [hzero, ↓reduceIte]
            dsimp only [u64FiveAt] at *
            wp_sym_steps
            wp_done
          · simp only [hzero, Bool.false_eq_true, ↓reduceIte]
            wp_sym_steps
            dsimp only [u64FiveAt] at *
            wp_sym_steps
            simp only [bv64_div_eq_u64Div]
            wp_done
        · simp only [h0123, decide_false, Bool.not_false, ↓reduceIte,
            checkedMulU64_of_not_lt h0123]
          wp_sym_steps
          wp_done
      · simp only [h012, decide_false, Bool.not_false, ↓reduceIte,
          checkedMulU64_of_not_lt h012]
        wp_sym_steps
        wp_done
    · simp only [h01, decide_false, Bool.not_false, ↓reduceIte, checkedMulU64_of_not_lt h01]
      wp_sym_steps
      wp_done

/-! ## Block 8: `nyx_storage::budget_core::packed_1d_slice_range_core` -/

private theorem memRegion32_to_err (p : BitVec 64) :
    memRegion p 32 ⊢
      (∃∗ b0 : BitVec 8, p ↦₈ b0) ∗ (∃∗ b1 : BitVec 8, (p + 1#64) ↦₈ b1) ∗
        memRegion (p + 2#64) 30 := by
  sep_interval

private theorem memRegion32_to_ok (p : BitVec 64) :
    memRegion p 32 ⊢
      (∃∗ b0 : BitVec 8, p ↦₈ b0) ∗ memRegion (p + 1#64) 7 ∗
        (∃∗ w0 : BitVec 64, (p + 8#64) ↦₆₄ w0) ∗
        (∃∗ w1 : BitVec 64, (p + 16#64) ↦₆₄ w1) ∗
        (∃∗ w2 : BitVec 64, (p + 24#64) ↦₆₄ w2) := by
  sep_interval

private theorem ult_add_iff_not_lt (a b : BitVec 64) :
    (a + b).ult a = !decide (a.toNat + b.toNat < u64Mod) := by
  have h : (a + b).ult a = decide ((a + b).toNat < a.toNat) := by
    cases hc : (a + b).ult a
    · have hnt : ¬ (a + b).toNat < a.toNat := fun hlt => by
        have := BitVec.ult_iff_lt.mpr (BitVec.lt_def.mpr hlt)
        rw [hc] at this; cases this
      simp only [hnt, decide_false]
    · have hlt : (a + b).toNat < a.toNat := BitVec.lt_def.mp (BitVec.ult_iff_lt.mp hc)
      simp only [hlt, decide_true]
  rw [h, BitVec.toNat_add]
  have ha := a.isLt
  have hb := b.isLt
  dsimp only [u64Mod]
  by_cases hlt : a.toNat + b.toNat < 2 ^ 64
  · rw [Nat.mod_eq_of_lt hlt]
    simp [hlt, show ¬ (a.toNat + b.toNat < a.toNat) by omega]
  · have hsub : (a.toNat + b.toNat) % 2 ^ 64 = a.toNat + b.toNat - 2 ^ 64 := by
      rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
    rw [hsub]
    simp [hlt, show a.toNat + b.toNat - 2 ^ 64 < a.toNat by omega]

private theorem checkedAddU64_of_lt {a b : BitVec 64} (h : a.toNat + b.toNat < u64Mod) :
    checkedAddU64 a b = some (a + b) := by
  unfold checkedAddU64
  simp only [h, ↓reduceIte]
  rfl

private theorem checkedAddU64_of_not_lt {a b : BitVec 64} (h : ¬ a.toNat + b.toNat < u64Mod) :
    checkedAddU64 a b = none := by
  unfold checkedAddU64
  simp [h]

local macro "finish_sret_err" : tactic =>
  `(tactic| (
    wp_sym_steps
    refine SepWP.weaken_pre (sepConj_mono_right (memRegion32_to_err _)) ?_
    wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
    refine SepWP.exists_elim fun b0 => SepWP.exists_elim fun b1 => ?_
    wp_conv_pre => simp only [sepConj_assoc]
    wp_sym_steps
    dsimp only [sretTripleResultAt]
    wp_done))

local macro "finish_sret_ok" : tactic =>
  `(tactic| (
    wp_sym_steps
    refine SepWP.weaken_pre (sepConj_mono_right (memRegion32_to_ok _)) ?_
    wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
    refine SepWP.exists_elim fun b0 => SepWP.exists_elim fun w0 =>
      SepWP.exists_elim fun w1 => SepWP.exists_elim fun w2 => ?_
    wp_conv_pre => simp only [sepConj_assoc]
    wp_sym_steps
    dsimp only [sretTripleResultAt, u64TripleAt]
    wp_done))

/-- Block-level `subroutine_ok` for Block 8 (`nyx_storage::budget_core::packed_1d_slice_range_core`)
    wrapped with `nyxFvStorageLib.withCodeLoaded`, parameterized by `X` for `subroutine_ok_of_block`. -/
theorem packed1dSliceRangeCore_block_ok (P : NyxStoragePlaced)
    (X : String → Option (State → State) := fun _ => none) :
    subroutine_ok (nyxFvStorageLib.blockProgram P.mpl 8 X) P.pl8.base
      (nyxFvStorageLib.withCodeLoaded P.mpl packed1dSliceRangeCoreSpec) := by
  rw [← nyxStgProg8_rebase P X]
  dsimp only [MultiPlacedLib.withCodeLoaded, packed1dSliceRangeCoreSpec]
  wp_entry "nyx_storage::budget_core::packed_1d_slice_range_core" args s0
  rcases args with ⟨flatLen, tailPtr, modeIdx, maxDs, sretOut, t0, t1, t2, t3⟩
  dsimp only [u64QuadAt] at *
  have hpc0 : s0.pc = P.pl8.base + 0#64 := by simp [hpc]
  dsimp only [packed1dSliceRange]
  wp_sym_steps
  simp only [bv64_getLsbD63_eq_i64IsNeg]
  by_cases hn0 : i64IsNeg t0 = true
  · simp only [hn0, Bool.true_or, ↓reduceIte]
    finish_sret_err
  · simp only [hn0, Bool.false_or]
    wp_sym_steps
    simp only [bv64_getLsbD63_eq_i64IsNeg]
    by_cases hn1 : i64IsNeg t1 = true
    · simp only [hn1, Bool.true_or, ↓reduceIte]
      finish_sret_err
    · simp only [hn1, Bool.false_or]
      wp_sym_steps
      simp only [bv64_getLsbD63_eq_i64IsNeg]
      by_cases hn2 : i64IsNeg t2 = true
      · simp only [hn2, Bool.true_or, ↓reduceIte]
        finish_sret_err
      · simp only [hn2, Bool.false_or]
        wp_sym_steps
        simp only [bv64_getLsbD63_eq_i64IsNeg]
        by_cases hn3 : i64IsNeg t3 = true
        · simp only [hn3, ↓reduceIte]
          finish_sret_err
        · simp only [hn3, Bool.false_eq_true, ↓reduceIte]
          wp_sym_steps
          simp only [ccmp4_ne_chain]
          by_cases hz : (t0 == 0#64 || t1 == 0#64 || t2 == 0#64 || t3 == 0#64) = true
          · simp only [hz, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
            finish_sret_ok
          · simp only [hz, Bool.not_false, Bool.false_eq_true, ↓reduceIte]
            wp_sym_steps
            simp only [zero_ne_umulh_eq]
            by_cases h01 : t0.toNat * t1.toNat < u64Mod
            · simp only [h01, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
                checkedMulU64_of_lt h01]
              wp_sym_steps
              simp only [zero_ne_umulh_eq]
              by_cases h012 : (t0 * t1).toNat * t2.toNat < u64Mod
              · simp only [h012, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
                  checkedMulU64_of_lt h012]
                wp_sym_steps
                simp only [zero_ne_umulh_eq]
                by_cases h0123 : (t0 * t1 * t2).toNat * t3.toNat < u64Mod
                · simp only [h0123, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
                    checkedMulU64_of_lt h0123]
                  wp_sym_steps
                  simp only [lsr61_eq_zero_iff]
                  by_cases h8 : (t0 * t1 * t2 * t3).toNat * 8 < u64Mod
                  · simp only [h8, checkedMul8_of_lt h8]
                    wp_sym_steps
                    simp only [u64_ule_eq_not_decide_lt]
                    by_cases hmax : maxDs.toNat < ((t0 * t1 * t2 * t3) <<< 3).toNat
                    · simp only [hmax, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
                      finish_sret_err
                    · simp only [hmax, decide_false, Bool.not_false, ↓reduceIte]
                      wp_sym_steps
                      simp only [zero_ne_umulh_eq]
                      by_cases hidx : modeIdx.toNat * (t0 * t1 * t2 * t3).toNat < u64Mod
                      · simp only [hidx, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
                          checkedMulU64_of_lt hidx]
                        wp_sym_steps
                        simp only [ult_add_iff_not_lt]
                        by_cases hadd : (modeIdx * (t0 * t1 * t2 * t3)).toNat + (t0 * t1 * t2 * t3).toNat < u64Mod
                        · simp only [hadd, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte,
                            checkedAddU64_of_lt hadd]
                          wp_sym_steps
                          simp only [u64_ule_eq_not_decide_lt]
                          by_cases hfl : flatLen.toNat < (modeIdx * (t0 * t1 * t2 * t3) + t0 * t1 * t2 * t3).toNat
                          · simp only [hfl, decide_true, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
                            finish_sret_err
                          · simp only [hfl, decide_false, Bool.not_false, ↓reduceIte]
                            finish_sret_ok
                        · simp only [hadd, decide_false, Bool.not_false, ↓reduceIte,
                            checkedAddU64_of_not_lt hadd]
                          finish_sret_err
                      · simp only [hidx, decide_false, Bool.not_false, ↓reduceIte,
                          checkedMulU64_of_not_lt hidx]
                        finish_sret_err
                  · simp only [h8, checkedMul8_of_not_lt h8]
                    finish_sret_err
                · simp only [h0123, decide_false, Bool.not_false, ↓reduceIte,
                    checkedMulU64_of_not_lt h0123]
                  finish_sret_err
              · simp only [h012, decide_false, Bool.not_false, ↓reduceIte,
                  checkedMulU64_of_not_lt h012]
                finish_sret_err
            · simp only [h01, decide_false, Bool.not_false, ↓reduceIte,
                checkedMulU64_of_not_lt h01]
              finish_sret_err

/-- Layout-generic `Packed1dSliceRangeCoreStmt` for Block 8
    (`nyx_storage::budget_core::packed_1d_slice_range_core`). -/
theorem packed1dSliceRangeCore_ok : Packed1dSliceRangeCoreStmt := by
  intro mpl hmpl
  have h := packed1dSliceRangeCore_block_ok ⟨mpl, hmpl⟩
  unfold NyxStoragePlaced.pl8 at h
  exact h

/-! ## Block 3: `nyx_fv_packed_1d_slice_range` -/

/-- Layout-generic `Packed1dSliceRangeStmt` for Block 3 (`nyx_fv_packed_1d_slice_range`),
    allocating a 96-byte stack frame, delegating to Block 8 (`packed1dSliceRangeCore_block_ok`),
    and forwarding either the `err` byte (`[sp, #1]`) or the 24-byte `u64` triple via
    128-bit SIMD `ldur q0` / `str q0` + 64-bit `ldr` / `str`. -/
theorem packed1dSliceRange_subroutineOk : Packed1dSliceRangeStmt := by
  refine nyxStgMultiSubroutineOk_of_withCL "nyx_fv_packed_1d_slice_range" 3 (off := 0)
    (fun P X => nyxStgProg3_rebase P X) (fun _ => packed1dSliceRangeSpec) (hok := fun P => ?_)
  dsimp only [MultiPlacedLib.withCodeLoaded, packed1dSliceRangeSpec]
  wp_entry "nyx_fv_packed_1d_slice_range" args s0
  rcases args with ⟨flatLen, t0, t1, t2, t3, modeIdx, maxDs, out, sp, old0, old1, old2⟩
  dsimp only at *
  subst sp
  have hpc0 : s0.pc = P.pl3.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre (P' :=
    memRegion (s0.sp - 96#64) 32 ∗
      (s0.sp - 64#64) ↦₆₄ v_stk_4 ∗
      (s0.sp - 56#64) ↦₆₄ v_stk_5 ∗
      (s0.sp - 48#64) ↦₆₄ v_stk_6 ∗
      (s0.sp - 40#64) ↦₆₄ v_stk_7 ∗
      (s0.sp - 32#64) ↦₆₄ v_stk_8 ∗
      (s0.sp - 24#64) ↦₆₄ v_stk_9 ∗
      (s0.sp - 16#64) ↦₆₄ v_stk_10 ∗
      (s0.sp - 8#64) ↦₆₄ v_stk_11 ∗
      u64TripleAt out (old0, old1, old2)) (by sep_interval) ?_
  apply Arm64.Obj.MultiPlacedLib.seq_codeLoaded (mid := P.pl3.base + 44#64) ‹_›
  wp_sym_steps 11
  apply SepWP.done
  · simp
  · simp [hrun]
  intro hcl_call
  have hx0_call : s0.sp - 96#64 + 32#64 = s0.sp - 64#64 := by bv_arith
  have hcall_blk := Arm64.Obj.MultiPlacedLib.subroutine_ok_of_block
    (P := (nyxStgProg3 P).rebase P.pl3.base) (j := 8) (by decide)
    (packed1dSliceRangeCore_block_ok P)
    (by intro pc; simp only [nyxStgProg3, Arm64.Obj.PlacedLib.externAt?_program_rebase_none])
    (by simp [nyxStgProg3, Arm64.Obj.PlacedLib.program, Arm64.Program.rebase])
  wp_call hcall_blk (flatLen, s0.sp - 64#64, modeIdx, maxDs, s0.sp - 96#64, t0, t1, t2, t3)
  let res := packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs
  have hsp_sf_al : sf.spAligned = true := by
    simpa [State.spAligned, hsp_sf] using hsp_align
  by_cases hres : (res.1 == errOk) = true
  · wp_conv_pre =>
      dsimp only [sretTripleResultAt, u64QuadAt, u64TripleAt]
      simp only [res, hres, ↓reduceIte]
    simp only [res, hres, ↓reduceIte]
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun_sf]) ?_
    refine ⟨?_, by simp [wp_norm, arm64_norm], ?_⟩
    · intro hm_f
      have hres_eq : (packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs).fst = errOk :=
        beq_iff_eq.mp hres
      rw [hres_eq]
      rw [pure_sepConj_of_true (by simp [wp_norm, arm64_norm])]
      refine Satisfies.mono ?_ hm_f
      dsimp only [u64TripleAt]
      sep_interval
    · rw [CalleeSavedPreserved.iff_regs]
      refine ⟨by simp [wp_norm, arm64_norm],
        by simpa [wp_norm, arm64_norm] using h_10,
        by simpa [wp_norm, arm64_norm] using h_11,
        by simpa [wp_norm, arm64_norm] using h_12,
        by simpa [wp_norm, arm64_norm] using h_13,
        by simpa [wp_norm, arm64_norm] using h_14,
        by simpa [wp_norm, arm64_norm] using h_15,
        by simpa [wp_norm, arm64_norm] using h_16,
        by simpa [wp_norm, arm64_norm] using h_17,
        by simpa [wp_norm, arm64_norm] using h_18,
        by simp [wp_norm, arm64_norm],
        by simpa [calleeSavedVRegs, wp_norm, arm64_norm] using hvregs⟩
  · simp only [Bool.not_eq_true] at hres
    wp_conv_pre =>
      dsimp only [sretTripleResultAt, u64QuadAt, u64TripleAt]
      simp only [res, hres, Bool.false_eq_true, ↓reduceIte]
    simp only [res, hres, Bool.false_eq_true, ↓reduceIte]
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun_sf]) ?_
    refine ⟨?_, by simp [wp_norm, arm64_norm], ?_⟩
    · intro hm_f
      rw [pure_sepConj_of_true (by simp [wp_norm, arm64_norm])]
      refine Satisfies.mono ?_ hm_f
      dsimp only [u64TripleAt]
      sep_interval
    · rw [CalleeSavedPreserved.iff_regs]
      refine ⟨by simp [wp_norm, arm64_norm],
        by simpa [wp_norm, arm64_norm] using h_10,
        by simpa [wp_norm, arm64_norm] using h_11,
        by simpa [wp_norm, arm64_norm] using h_12,
        by simpa [wp_norm, arm64_norm] using h_13,
        by simpa [wp_norm, arm64_norm] using h_14,
        by simpa [wp_norm, arm64_norm] using h_15,
        by simpa [wp_norm, arm64_norm] using h_16,
        by simpa [wp_norm, arm64_norm] using h_17,
        by simpa [wp_norm, arm64_norm] using h_18,
        by simp [wp_norm, arm64_norm],
        by simpa [calleeSavedVRegs, wp_norm, arm64_norm] using hvregs⟩

/-! ## Block 3: `nyx_fv_packed_1d_slice_range` Clamped-Mutation Disproof -/

private def disproofMpl : MultiPlacement where
  base i := BitVec.ofNat 64 (0x400000 + i * 0x1000)
  ρ _ := 0#64
  relax _ _ := false
  b2b _ _ := false

private theorem disproofMpl_placeable : nyxFvStorageLib.Placeable disproofMpl :=
  nyxFvStorageLib.placeable_of_checkPlaceable (by decide +kernel)

private abbrev disproofOutAddr : BitVec 64 := 0x430000#64
private abbrev disproofSp0     : BitVec 64 := 0x0000_7fff_ffff_0000#64
private abbrev disproofEntry   : BitVec 64 := 0x403000#64

private def disproofProg3 : Program :=
  nyxFvStorageLib.blockProgram disproofMpl 3

private def disproofProg8 : Program :=
  nyxFvStorageLib.blockProgram disproofMpl 8

private def disproofRegions : List DisproofRegion :=
  [ .rwRegion (disproofSp0 - 96#64) 96,
    .rw64 disproofOutAddr 0#64,
    .rw64 (disproofOutAddr + 8#64) 0#64,
    .rw64 (disproofOutAddr + 16#64) 0#64 ]

private def disproofProgs : List Program :=
  (List.range 10).map (fun i => nyxFvStorageLib.blockProgram disproofMpl i)

private def loadProgList (m : Memory) : List Program → Memory
  | [] => m
  | p :: ps => loadProgList (loadCodeMem p m) ps

private def disproofS0 : State :=
  { mkDisproofState disproofProg3 disproofEntry
      (sp0 := disproofSp0)
      (regs :=
        [ (.x0, 100#64),
          (.x1, 0xFFFFFFFFFFFFFFFF#64),
          (.x2, 10#64),
          (.x3, 10#64),
          (.x4, 2#64),
          (.x5, 0#64),
          (.x6, 10000#64),
          (.x7, disproofOutAddr) ])
      (rs := disproofRegions) with
    mem := loadProgList (buildRegionsMem (disproofRegions.map DisproofRegion.toSpec)) disproofProgs }

private def progSpec (p : Program) : MemRegionSpec :=
  { base := p.base, len := p.code.length, perm := Perm.rx, bytes := p.code }

private def progAlignB (p : Program) : Bool :=
  decide (p.base.toNat % 4 = 0 ∧ p.base.toNat + p.code.length ≤ 2 ^ 64)

private def progPairwiseDisjointB : List Program → Bool
  | [] => true
  | p :: ps => ps.all (fun q => (progSpec p).disjointB (progSpec q)) && progPairwiseDisjointB ps

private def progDisjointRegionsB (ps : List Program) (rs : List MemRegionSpec) : Bool :=
  ps.all fun p => rs.all fun r => (progSpec p).disjointB r

private theorem disproof_align : disproofProgs.all progAlignB = true := by decide +kernel
private theorem disproof_pw : progPairwiseDisjointB disproofProgs = true := by decide +kernel
private theorem disproof_disj_r :
    progDisjointRegionsB disproofProgs (disproofRegions.map DisproofRegion.toSpec) = true := by
  decide +kernel
private theorem disproof_rs_pw :
    RegionsPairwiseDisjointB (disproofRegions.map DisproofRegion.toSpec) = true := by
  decide +kernel

private theorem codeLoaded_pres_loadCodeMem {p q : Program} {m : Memory}
    (hq : q.CodeLoaded m)
    (hdisj : (progSpec p).disjointB (progSpec q) = true) :
    q.CodeLoaded (loadCodeMem p m) := by
  have hdisj' := (MemRegionSpec.disjointB_iff (progSpec p) (progSpec q)).mp hdisj
  dsimp only [progSpec] at hdisj'
  obtain ⟨hal, hnw, hcell⟩ := Program.codeLoaded_iff.1 hq
  refine Program.CodeLoaded.intro hal hnw fun i hi => ?_
  have hlen_q : q.code.length ≤ 2 ^ 64 := Nat.le_trans (Nat.le_add_left _ _) hnw
  have ha_in : InRegion q.base q.code.length (q.base + BitVec.ofNat 64 i) := by
    change ((q.base + BitVec.ofNat 64 i) - q.base).toNat < q.code.length
    have hlt : i < 2 ^ 64 := Nat.lt_of_lt_of_le hi hlen_q
    rw [show (q.base + BitVec.ofNat 64 i) - q.base = BitVec.ofNat 64 i from by
      rw [BitVec.add_comm, BitVec.add_sub_cancel]]
    simpa [BitVec.toNat_ofNat, Nat.mod_eq_of_lt hlt] using hi
  have hnot_p : ¬ InRegion p.base p.code.length (q.base + BitVec.ofNat 64 i) :=
    (outsideRegion_iff_not_inRegion _ _ _).mp (hdisj'.outside ha_in hlen_q)
  obtain ⟨hr, hp, hl⟩ := hcell i hi
  rw [loadCodeMem_read8_out hnot_p, loadCodeMem_perm_out hnot_p, loadCodeMem_isLazyFree_out hnot_p]
  exact ⟨hr, hp, hl⟩

private theorem loadProgList_codeLoaded (ps : List Program) (m : Memory)
    (hal : ps.all progAlignB = true)
    (hpw : progPairwiseDisjointB ps = true) :
    ∀ q ∈ ps, q.CodeLoaded (loadProgList m ps) := by
  induction ps generalizing m with
  | nil => intro q hq; simp at hq
  | cons p ps ih =>
    simp only [List.all_cons, Bool.and_eq_true, progAlignB, decide_eq_true_eq] at hal
    simp only [progPairwiseDisjointB, Bool.and_eq_true, List.all_eq_true] at hpw
    have hp_cl : p.CodeLoaded (loadCodeMem p m) :=
      codeLoaded_loadCodeMem m hal.1.1 hal.1.2
    have hrest := ih (loadCodeMem p m) hal.2 hpw.2
    intro q hq
    rcases List.mem_cons.mp hq with rfl | hmem
    · clear hrest ih
      suffices hpres : ∀ (qs : List Program) (m' : Memory),
          q.CodeLoaded m' →
          (∀ r ∈ qs, (progSpec r).disjointB (progSpec q) = true) →
          q.CodeLoaded (loadProgList m' qs) by
        refine hpres ps (loadCodeMem q m) hp_cl fun r hr => ?_
        have hd := (MemRegionSpec.disjointB_iff (progSpec q) (progSpec r)).mp (hpw.1 r hr)
        exact (MemRegionSpec.disjointB_iff (progSpec r) (progSpec q)).mpr hd.symm
      intro qs
      induction qs with
      | nil => intro m' hm' _; exact hm'
      | cons r rs ihr =>
        intro m' hm' hdisj
        refine ihr (loadCodeMem r m') ?_ (fun x hx => hdisj x (List.mem_cons_of_mem _ hx))
        exact codeLoaded_pres_loadCodeMem hm' (hdisj r List.mem_cons_self)
    · exact hrest q hmem

private theorem loadProgList_satisfies (ps : List Program) (m : Memory) (Q : SepProp)
    (hal : ps.all progAlignB = true)
    (hpw : progPairwiseDisjointB ps = true)
    (hm : m ⊨ Q)
    (hfresh : ∀ p ∈ ps, ∀ a, InRegion p.base p.code.length a → m.perm a = none) :
    loadProgList m ps ⊨ Q := by
  induction ps generalizing m with
  | nil => exact hm
  | cons p ps ih =>
    simp only [List.all_cons, Bool.and_eq_true] at hal
    simp only [progPairwiseDisjointB, Bool.and_eq_true, List.all_eq_true] at hpw
    refine ih (loadCodeMem p m) hal.2 hpw.2 ?_ ?_
    · exact satisfies_loadCodeMem_of_perm_none (hfresh p List.mem_cons_self) hm
    · intro q hq a ha
      have hd := (MemRegionSpec.disjointB_iff (progSpec p) (progSpec q)).mp (hpw.1 q hq)
      dsimp only [progSpec] at hd
      have hlen_q : q.code.length ≤ 2 ^ 64 := by
        have hqa := List.all_eq_true.mp hal.2 q hq
        simp only [progAlignB, decide_eq_true_eq] at hqa
        exact Nat.le_trans (Nat.le_add_left _ _) hqa.2
      have hnot_p : ¬ InRegion p.base p.code.length a :=
        (outsideRegion_iff_not_inRegion _ _ _).mp (hd.outside ha hlen_q)
      rw [loadCodeMem_perm_out hnot_p]
      exact hfresh q (List.mem_cons_of_mem _ hq) a ha

private def ReachesReturned (prog : Program) (s0 s : State) : Prop :=
  ∃ sf, Steps prog s sf ∧ Returned s0 sf ∧ (sf.readReg32 Reg.x0).truncate 8 = 3#8

private theorem ReachesReturned.of_block_step {prog q : Program} {s0 s : State}
    (hrun : s.status = .Running := by with_unfolding_all rfl)
    (hcl : nyxFvStorageLib.CodeLoaded disproofMpl s.mem)
    (hq_cl : nyxFvStorageLib.CodeLoaded disproofMpl s.mem → q.CodeLoaded s.mem)
    (hext_p : prog.externAt? s.pc = none := by with_unfolding_all rfl)
    (hext_q : q.externAt? s.pc = none := by with_unfolding_all rfl)
    (hsvc : q.svc = prog.svc := by with_unfolding_all rfl)
    (hsome : (q.fetch s.pc).isSome = true := by with_unfolding_all decide)
    (hrest : nyxFvStorageLib.CodeLoaded disproofMpl (ProofLib.stepInst q s).mem →
      ReachesReturned prog s0 (ProofLib.stepInst q s)) :
    ReachesReturned prog s0 s := by
  have hq := hq_cl hcl
  have hkf : s.mem.KeepsFrozen (ProofLib.stepInst q s).mem := by
    rw [stepInst_eq_evalInst_fetchInstD hsome]
    exact evalInst_keepsFrozen q _ s
  obtain ⟨sf, hsteps, hret, hres⟩ := hrest (MultiPlacedLib.CodeLoaded.of_keepsFrozen hcl hkf)
  rw [stepInst_eq_evalInst_fetchInstD hsome] at hsteps
  have hfm_q := Program.fetchMem_of_fetch hq (fetch_eq_some_fetchInstD hsome)
  have hfm_p : prog.fetchMem s.mem s.pc = some (fetchInstD q s) := by
    unfold Program.fetchMem at hfm_q ⊢
    rw [hext_p]
    rw [hext_q] at hfm_q
    exact hfm_q
  have heval : prog.evalInst (fetchInstD q s) s = q.evalInst (fetchInstD q s) s := by
    simp [Program.evalInst, hsvc]
  rw [← heval] at hsteps
  exact ⟨sf, .step (Step.exec hrun hfm_p) hsteps, hret, hres⟩

private theorem ReachesReturned.step3 {s : State}
    (hrun : s.status = .Running := by with_unfolding_all rfl)
    (hcl : nyxFvStorageLib.CodeLoaded disproofMpl s.mem)
    (hsome : (disproofProg3.fetch s.pc).isSome = true := by with_unfolding_all decide)
    (hrest : nyxFvStorageLib.CodeLoaded disproofMpl (ProofLib.stepInst disproofProg3 s).mem →
      ReachesReturned disproofProg3 disproofS0 (ProofLib.stepInst disproofProg3 s)) :
    ReachesReturned disproofProg3 disproofS0 s :=
  ReachesReturned.of_block_step hrun hcl (fun h => h 3 (by decide))
    (Arm64.Obj.MultiPlacedLib.externAt?_blockProgram_none _ _ _ _)
    (Arm64.Obj.MultiPlacedLib.externAt?_blockProgram_none _ _ _ _)
    rfl hsome hrest

private theorem ReachesReturned.step8 {s : State}
    (hrun : s.status = .Running := by with_unfolding_all rfl)
    (hcl : nyxFvStorageLib.CodeLoaded disproofMpl s.mem)
    (hsome : (disproofProg8.fetch s.pc).isSome = true := by with_unfolding_all decide)
    (hrest : nyxFvStorageLib.CodeLoaded disproofMpl (ProofLib.stepInst disproofProg8 s).mem →
      ReachesReturned disproofProg3 disproofS0 (ProofLib.stepInst disproofProg8 s)) :
    ReachesReturned disproofProg3 disproofS0 s :=
  ReachesReturned.of_block_step hrun hcl (fun h => h 8 (by decide))
    (Arm64.Obj.MultiPlacedLib.externAt?_blockProgram_none _ _ _ _)
    (Arm64.Obj.MultiPlacedLib.externAt?_blockProgram_none _ _ _ _)
    rfl hsome hrest

private theorem ReachesReturned.done {prog : Program} {s0 s : State}
    (hpc : s.pc = s0.readReg64 Reg.lr := by with_unfolding_all decide)
    (hsp : s.sp = s0.sp := by with_unfolding_all decide)
    (hrun : s.status = .Running := by with_unfolding_all rfl)
    (hres : (s.readReg32 Reg.x0).truncate 8 = 3#8 := by with_unfolding_all decide) :
    ReachesReturned prog s0 s :=
  ⟨s, .refl s, ⟨hpc, hsp, hrun⟩, hres⟩

/-- Machine-code disproof of `Packed1dSliceRangeClampedStmt`: calling `nyx_fv_packed_1d_slice_range`
    with `flatLen = 100`, `t0 = -1` (`0xFFFFFFFFFFFFFFFF#64`), `t1 = 10`, `t2 = 10`, `t3 = 2`,
    `modeIdx = 0`, `maxDs = 10000` enters Block 8, branches at `+0x04` (`tbnz x10, #0x3f`) to
    store `errNegativeDimension` (`3#8`) in the `sret` buffer, and returns `w0 = 3#8`, whereas
    `packed1dSliceRangeClampedSpec` requires `w0 = errOk = 0#8`. -/
theorem packed1dSliceRangeClamped_not_subroutineOk : ¬ Packed1dSliceRangeClampedStmt := by
  rintro ⟨_, i, off, hlook, hforall⟩
  have h3 : Obj.lookupBlockSym "nyx_fv_packed_1d_slice_range" nyxFvStorageLib.blocks = some (3, 0) := by
    decide
  rw [h3] at hlook
  injection hlook with hpair
  injection hpair with hi hoff
  subst hi hoff
  have hok := hforall disproofMpl disproofMpl_placeable
  have hfn : nyxFvStorageLib.fnAddr disproofMpl "nyx_fv_packed_1d_slice_range" = disproofEntry := by
    simp [MultiPlacedLib.fnAddr, h3, disproofMpl, disproofEntry]
  rw [hfn] at hok
  have hcl_all : nyxFvStorageLib.CodeLoaded disproofMpl disproofS0.mem := by
    intro idx hidx
    have hmem : nyxFvStorageLib.blockProgram disproofMpl idx ∈ disproofProgs := by
      simp only [disproofProgs, List.mem_map, List.mem_range]
      exact ⟨idx, by simpa using hidx, rfl⟩
    exact loadProgList_codeLoaded disproofProgs _ disproof_align disproof_pw _ hmem
  have hcl3 : disproofProg3.CodeLoaded disproofS0.mem := by
    obtain ⟨hal, hnw, hcell⟩ := Program.codeLoaded_iff.1 (hcl_all 3 (by decide))
    exact Program.CodeLoaded.intro hal hnw hcell
  have hsat : disproofS0.mem ⊨ DisproofRegion.listToSepProp disproofRegions := by
    refine loadProgList_satisfies disproofProgs _ _ disproof_align disproof_pw
      (buildRegionsMem_satisfies disproofRegions disproof_rs_pw) ?_
    intro p hp a ha
    refine buildRegionsMem_perm_none _ a fun r hr => ?_
    have hdisj := List.all_eq_true.mp (List.all_eq_true.mp disproof_disj_r p hp) r hr
    have hd := (MemRegionSpec.disjointB_iff (progSpec p) r).mp hdisj
    dsimp only [progSpec] at hd
    have hlen_p : p.code.length ≤ 2 ^ 64 := by
      have := List.all_eq_true.mp disproof_align p hp
      simp only [progAlignB, decide_eq_true_eq] at this
      exact Nat.le_trans (Nat.le_add_left _ _) this.2
    exact (outsideRegion_iff_not_inRegion _ _ _).mp (hd.symm.outside ha hlen_p)
  let args : BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 ×
      BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 :=
    (100#64, 0xFFFFFFFFFFFFFFFF#64, 10#64, 10#64, 2#64, 0#64, 10000#64,
      disproofOutAddr, disproofSp0, 0#64, 0#64, 0#64)
  have hpre : disproofS0.mem ⊨
      (nyxFvStorageLib.withCodeLoaded disproofMpl packed1dSliceRangeClampedSpec).pre
        args disproofS0 ∗ SepProp.emp := by
    rw [sepConj_emp]
    dsimp only [MultiPlacedLib.withCodeLoaded, packed1dSliceRangeClampedSpec]
    rw [sepConj_comm _ ⌜nyxFvStorageLib.CodeLoaded disproofMpl disproofS0.mem⌝,
      satisfies_pure_sepConj]
    refine ⟨hcl_all, ?_⟩
    rw [satisfies_pure_sepConj]
    refine ⟨⟨by decide, by decide, by decide, by decide, by decide, by decide, by decide,
      by decide, rfl⟩, ?_⟩
    rw [stackFrameAt_eq_memRegion disproofSp0 96 (by decide)]
    dsimp only [disproofRegions, DisproofRegion.listToSepProp, DisproofRegion.toSepProp,
      u64TripleAt] at hsat ⊢
    simpa [sepConj_assoc] using hsat
  have ⟨sf, hsteps, hret, hret_val⟩ : ReachesReturned disproofProg3 disproofS0 disproofS0 := by
    -- Block 3: +0x00 .. +0x2c (12 steps into `bl packed_1d_slice_range_core`)
    refine ReachesReturned.step3 (hcl := hcl_all) (hrest := fun hc1 => ?_)
    refine ReachesReturned.step3 (hcl := hc1) (hrest := fun hc2 => ?_)
    refine ReachesReturned.step3 (hcl := hc2) (hrest := fun hc3 => ?_)
    refine ReachesReturned.step3 (hcl := hc3) (hrest := fun hc4 => ?_)
    refine ReachesReturned.step3 (hcl := hc4) (hrest := fun hc5 => ?_)
    refine ReachesReturned.step3 (hcl := hc5) (hrest := fun hc6 => ?_)
    refine ReachesReturned.step3 (hcl := hc6) (hrest := fun hc7 => ?_)
    refine ReachesReturned.step3 (hcl := hc7) (hrest := fun hc8 => ?_)
    refine ReachesReturned.step3 (hcl := hc8) (hrest := fun hc9 => ?_)
    refine ReachesReturned.step3 (hcl := hc9) (hrest := fun hc10 => ?_)
    refine ReachesReturned.step3 (hcl := hc10) (hrest := fun hc11 => ?_)
    refine ReachesReturned.step3 (hcl := hc11) (hrest := fun hc12 => ?_)
    -- Block 8: +0x00 (`ldr`), +0x04 (`tbnz`), +0x44 (`mov`), +0x48 (`strh`), +0x4c (`ret`)
    refine ReachesReturned.step8 (hcl := hc12) (hrest := fun hc13 => ?_)
    refine ReachesReturned.step8 (hcl := hc13) (hrest := fun hc14 => ?_)
    refine ReachesReturned.step8 (hcl := hc14) (hrest := fun hc15 => ?_)
    refine ReachesReturned.step8 (hcl := hc15) (hrest := fun hc16 => ?_)
    refine ReachesReturned.step8 (hcl := hc16) (hrest := fun hc17 => ?_)
    -- Block 3: +0x30 (`ldrb`), +0x34 (`cbz`), +0x38 (`ldrb`), +0x3c (`b`), +0x54..+0x60 (4 steps)
    refine ReachesReturned.step3 (hcl := hc17) (hrest := fun hc18 => ?_)
    refine ReachesReturned.step3 (hcl := hc18) (hrest := fun hc19 => ?_)
    refine ReachesReturned.step3 (hcl := hc19) (hrest := fun hc20 => ?_)
    refine ReachesReturned.step3 (hcl := hc20) (hrest := fun hc21 => ?_)
    refine ReachesReturned.step3 (hcl := hc21) (hrest := fun hc22 => ?_)
    refine ReachesReturned.step3 (hcl := hc22) (hrest := fun hc23 => ?_)
    refine ReachesReturned.step3 (hcl := hc23) (hrest := fun hc24 => ?_)
    refine ReachesReturned.step3 (hcl := hc24) (hrest := fun _ => ?_)
    exact ReachesReturned.done
  have hpost_false :
      ¬ (sf.mem ⊨
        (nyxFvStorageLib.withCodeLoaded disproofMpl packed1dSliceRangeClampedSpec).post
          args disproofS0 sf ∗ SepProp.emp) := by
    rw [sepConj_emp]
    intro h
    dsimp only [MultiPlacedLib.withCodeLoaded, packed1dSliceRangeClampedSpec] at h
    rw [satisfies_pure_sepConj] at h
    have hclamped :
        (packed1dSliceRangeClamped 100#64 0xFFFFFFFFFFFFFFFF#64 10#64 10#64 2#64 0#64 10000#64).1 =
          0#8 := by
      decide
    have h0 := h.1
    rw [hclamped, hret_val] at h0
    cases h0
  exact not_safe_subroutine_ok_of_post_false args SepProp.emp
    ⟨rfl, rfl, by decide⟩
    hcl3 hpre hsteps hret hpost_false
    (HaltsAtReturn.of_unaligned (by with_unfolding_all rfl) (by with_unfolding_all decide))
    hok.to_safe

end

end NyxBinary.Proofs
