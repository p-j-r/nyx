-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Mixed
import NyxBinary.Proofs.PlacedCode
import ProofLib
import ProofLib.SepLogic
import ProofLib.Sep.Interval
import ProofLib.SepLogic.WP.StepsSimd

/-!
# Track A4 Machine-Code Correctness Proofs for Quad & Dihedral Blocks (`NyxBinary.Proofs.Quad`)

Proves layout-generic AArch64 correctness (`MultiPlacedLib.subroutineOk` / `subroutine_ok`)
for the 5 quad canonicalization and dihedral blocks of `nyx_fv_mixed_cli.elf`:
- Block 7: `femcore::mesh::cells::canonical_quad_face`
  (`canonicalQuadFaceCore_block_ok`, `canonicalQuadFaceCore_ok`)
- Block 1: `nyx_fv_canonical_quad_face` (`canonicalQuadFace_subroutineOk`)
- Block 5: `nyx_fv_d4_dihedral_u32` (`d4Dihedral_subroutineOk`)
- Block 4: `nyx_fv_d4_apply_u32` (`d4Apply_subroutineOk`)
- Block 0: `nyx_fv_canonical_quad_by_keys_u32` (`canonicalQuadByKeys_subroutineOk`)
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib
open NyxBinary NyxBinary.Specs.Mixed

section
arm64_proof_prelude

/-! ## Shared `BitVec` / `UInt32` / Spatial Helpers -/

private theorem memRegion16_entails_u32Quad (a : BitVec 64) :
    memRegion a 16 ⊢
      (∃∗ w0 : BitVec 32, a ↦₃₂ w0) ∗
      (∃∗ w1 : BitVec 32, (a + 4#64) ↦₃₂ w1) ∗
      (∃∗ w2 : BitVec 32, (a + 8#64) ↦₃₂ w2) ∗
      (∃∗ w3 : BitVec 32, (a + 12#64) ↦₃₂ w3) := by
  sep_interval

private theorem memRegion16_entails_u64Pair (a : BitVec 64) :
    memRegion a 16 ⊢
      (∃∗ w0 : BitVec 64, a ↦₆₄ w0) ∗ (∃∗ w1 : BitVec 64, (a + 8#64) ↦₆₄ w1) := by
  sep_interval

private theorem u32Quad_to_u64Pair (a : BitVec 64) (q : UInt32 × UInt32 × UInt32 × UInt32) :
    u32QuadAt a q ⊢
      ((a ↦₆₄ (q.2.1.toBitVec ++ q.1.toBitVec)) ∗
       ((a + 8#64) ↦₆₄ (q.2.2.2.toBitVec ++ q.2.2.1.toBitVec))) := by
  dsimp only [u32QuadAt]
  sep_interval

private theorem setWidth32_zeroExtend64 (x : BitVec 32) :
    BitVec.setWidth 32 (BitVec.zeroExtend 64 x) = x := by
  bv_omega

private theorem bv_argmin4_eq (q0 q1 q2 q3 : BitVec 32) :
    (if q3.ult (if (if q0.ult q1 = true then q0 else q1).ult q2 = true then
        if q0.ult q1 = true then q0 else q1 else q2) = true then 3#64
     else if q2.ult (if q0.ult q1 = true then q0 else q1) = true then 2#64
     else if q0.ule q1 = true then 0#64 else 1#64) =
    (if q0.ule q1 && q0.ule q2 && q0.ule q3 then 0#64
     else if q1.ule q2 && q1.ule q3 then 1#64
     else if q2.ule q3 then 2#64
     else 3#64) := by
  simp only [BitVec.ule, BitVec.ult, Bool.and_eq_true, decide_eq_true_eq]
  grind

private theorem min32_ult_eq_ule (a b : BitVec 32) :
    (if a.ult b = true then a else b) = (if a.ule b = true then a else b) := by
  by_cases h : a = b
  · subst h; simp
  · have hne : a.toNat ≠ b.toNat := fun hnat => h (BitVec.eq_of_toNat_eq hnat)
    by_cases hlt : a.toNat < b.toNat <;>
      simp [BitVec.ult, BitVec.ule, hlt, show (a.toNat ≤ b.toNat) ↔ (a.toNat < b.toNat) by omega]

private theorem max32_ult_eq_ule (a b : BitVec 32) :
    (if b.ult a = true then a else b) = (if a.ule b = true then b else a) := by
  by_cases h : a = b
  · subst h; simp
  · have hne : a.toNat ≠ b.toNat := fun hnat => h (BitVec.eq_of_toNat_eq hnat)
    by_cases hlt : b.toNat < a.toNat <;>
      simp [BitVec.ult, BitVec.ule, hlt, show (a.toNat ≤ b.toNat) ↔ ¬ (b.toNat < a.toNat) by omega]

private theorem decide_u32_le (a b : BitVec 32) :
    decide ((⟨a⟩ : UInt32) ≤ ⟨b⟩) = a.ule b := by
  simp [UInt32.le_iff_toBitVec_le, BitVec.ule, BitVec.le_def]

private theorem u32_le_iff_ule (a b : BitVec 32) :
    ((⟨a⟩ : UInt32) ≤ ⟨b⟩) ↔ a.ule b = true := by
  simp [UInt32.le_iff_toBitVec_le, BitVec.ule, BitVec.le_def]

private theorem u32_lt_iff_ult (a b : BitVec 32) :
    ((⟨a⟩ : UInt32) < ⟨b⟩) ↔ a.ult b = true := by
  simp [UInt32.lt_iff_toBitVec_lt, BitVec.ult, BitVec.lt_def]

private theorem ule_false_of_ult_true {a b : BitVec 32} (h : a.ult b = true) :
    b.ule a = false := by
  simp_all [BitVec.ult, BitVec.ule]

private theorem ule_true_of_ult_false {a b : BitVec 32} (h : a.ult b = false) :
    b.ule a = true := by
  simp_all [BitVec.ult, BitVec.ule]

/-! ## Block 7: `femcore::mesh::cells::canonical_quad_face` -/

private theorem canonicalQuadFace_case0 (q0 q1 q2 q3 : BitVec 32)
    (h0 : (q0.ule q1 && q0.ule q2 && q0.ule q3) = true) :
    NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩ =
      if q1.ule q3 then (⟨q0⟩, ⟨q1⟩, ⟨q2⟩, ⟨q3⟩) else (⟨q0⟩, ⟨q3⟩, ⟨q2⟩, ⟨q1⟩) := by
  dsimp only [NyxCore.Specs.Mixed.canonicalQuadFace]
  simp only [decide_u32_le, h0, ↓reduceIte]
  change (if (⟨q1⟩ : UInt32) ≤ ⟨q3⟩ then ((⟨q0⟩ : UInt32), (⟨q1⟩ : UInt32), (⟨q2⟩ : UInt32), (⟨q3⟩ : UInt32))
    else ((⟨q0⟩ : UInt32), (⟨q3⟩ : UInt32), (⟨q2⟩ : UInt32), (⟨q1⟩ : UInt32))) = _
  simp only [u32_le_iff_ule]

private theorem canonicalQuadFace_case1 (q0 q1 q2 q3 : BitVec 32)
    (h0 : (q0.ule q1 && q0.ule q2 && q0.ule q3) = false)
    (h1 : (q1.ule q2 && q1.ule q3) = true) :
    NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩ =
      if q2.ule q0 then (⟨q1⟩, ⟨q2⟩, ⟨q3⟩, ⟨q0⟩) else (⟨q1⟩, ⟨q0⟩, ⟨q3⟩, ⟨q2⟩) := by
  dsimp only [NyxCore.Specs.Mixed.canonicalQuadFace]
  simp only [decide_u32_le, h0, h1, Bool.false_eq_true, ↓reduceIte]
  change (if (⟨q2⟩ : UInt32) ≤ ⟨q0⟩ then ((⟨q1⟩ : UInt32), (⟨q2⟩ : UInt32), (⟨q3⟩ : UInt32), (⟨q0⟩ : UInt32))
    else ((⟨q1⟩ : UInt32), (⟨q0⟩ : UInt32), (⟨q3⟩ : UInt32), (⟨q2⟩ : UInt32))) = _
  simp only [u32_le_iff_ule]

private theorem canonicalQuadFace_case2 (q0 q1 q2 q3 : BitVec 32)
    (h0 : (q0.ule q1 && q0.ule q2 && q0.ule q3) = false)
    (h1 : (q1.ule q2 && q1.ule q3) = false)
    (h2 : q2.ule q3 = true) :
    NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩ =
      if q3.ule q1 then (⟨q2⟩, ⟨q3⟩, ⟨q0⟩, ⟨q1⟩) else (⟨q2⟩, ⟨q1⟩, ⟨q0⟩, ⟨q3⟩) := by
  dsimp only [NyxCore.Specs.Mixed.canonicalQuadFace]
  simp only [decide_u32_le, h0, h1, Bool.false_eq_true, ↓reduceIte]
  have h2p : ((⟨q2⟩ : UInt32) ≤ ⟨q3⟩) := (u32_le_iff_ule q2 q3).mpr h2
  simp only [h2p, ↓reduceIte]
  change (if (⟨q3⟩ : UInt32) ≤ ⟨q1⟩ then ((⟨q2⟩ : UInt32), (⟨q3⟩ : UInt32), (⟨q0⟩ : UInt32), (⟨q1⟩ : UInt32))
    else ((⟨q2⟩ : UInt32), (⟨q1⟩ : UInt32), (⟨q0⟩ : UInt32), (⟨q3⟩ : UInt32))) = _
  simp only [u32_le_iff_ule]

private theorem canonicalQuadFace_case3 (q0 q1 q2 q3 : BitVec 32)
    (h0 : (q0.ule q1 && q0.ule q2 && q0.ule q3) = false)
    (h1 : (q1.ule q2 && q1.ule q3) = false)
    (h2 : q2.ule q3 = false) :
    NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩ =
      if q0.ule q2 then (⟨q3⟩, ⟨q0⟩, ⟨q1⟩, ⟨q2⟩) else (⟨q3⟩, ⟨q2⟩, ⟨q1⟩, ⟨q0⟩) := by
  dsimp only [NyxCore.Specs.Mixed.canonicalQuadFace]
  simp only [decide_u32_le, h0, h1, Bool.false_eq_true, ↓reduceIte]
  have h2p : ¬((⟨q2⟩ : UInt32) ≤ ⟨q3⟩) := by rw [u32_le_iff_ule, h2]; exact Bool.false_ne_true
  simp only [h2p, ↓reduceIte]
  change (if (⟨q0⟩ : UInt32) ≤ ⟨q2⟩ then ((⟨q3⟩ : UInt32), (⟨q0⟩ : UInt32), (⟨q1⟩ : UInt32), (⟨q2⟩ : UInt32))
    else ((⟨q3⟩ : UInt32), (⟨q2⟩ : UInt32), (⟨q1⟩ : UInt32), (⟨q0⟩ : UInt32))) = _
  simp only [u32_le_iff_ule]

local macro "finish_quad_core" ppSpace a:term:max ppSpace b:term:max : tactic =>
  `(tactic| (
    wp_sym_steps
    simp only [min32_ult_eq_ule, max32_ult_eq_ule]
    by_cases hnp : ($a).ule ($b) = true
    · simp only [hnp, ↓reduceIte, u32QuadAt]; wp_done
    · simp only [hnp, Bool.false_eq_true, ↓reduceIte, u32QuadAt]; wp_done))

/-- Block-level `subroutine_ok` for Block 7 (`femcore::mesh::cells::canonical_quad_face`)
    wrapped with `nyxFvMixedLib.withCodeLoaded`, parameterized by `X` for `wp_call_block`. -/
theorem canonicalQuadFaceCore_block_ok (P : NyxPlaced)
    (X : String → Option (State → State) := fun _ => none) :
    subroutine_ok (nyxFvMixedLib.blockProgram P.mpl 7 X) P.pl7.base
      (nyxFvMixedLib.withCodeLoaded P.mpl canonicalQuadFaceCoreSpec) := by
  rw [← nyxProg7_rebase P X]
  dsimp only [MultiPlacedLib.withCodeLoaded, canonicalQuadFaceCoreSpec]
  wp_entry "femcore::mesh::cells::canonical_quad_face" args s0
  rcases args with ⟨inp, out, q0, q1, q2, q3⟩
  dsimp only at h_1 h_2 ⊢
  have hpc0 : s0.pc = P.pl7.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre
    (sepConj_mono (by dsimp only [u32QuadAt]; exact Entails.refl _) (memRegion16_entails_u32Quad out)) ?_
  wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
  refine SepWP.exists_elim fun ow0 => SepWP.exists_elim fun ow1 =>
    SepWP.exists_elim fun ow2 => SepWP.exists_elim fun ow3 => ?_
  wp_conv_pre => simp only [sepConj_assoc]
  wp_sym_steps 12
  simp only [setWidth32_zeroExtend64, bv_argmin4_eq]
  by_cases hm0 : (q0.ule q1 && q0.ule q2 && q0.ule q3) = true
  · rw [canonicalQuadFace_case0 q0 q1 q2 q3 hm0]
    simp only [hm0, ↓reduceIte]
    finish_quad_core q1 q3
  · simp only [Bool.not_eq_true] at hm0
    by_cases hm1 : (q1.ule q2 && q1.ule q3) = true
    · rw [canonicalQuadFace_case1 q0 q1 q2 q3 hm0 hm1]
      simp only [hm0, hm1, Bool.false_eq_true, ↓reduceIte]
      finish_quad_core q2 q0
    · simp only [Bool.not_eq_true] at hm1
      by_cases hm2 : q2.ule q3 = true
      · rw [canonicalQuadFace_case2 q0 q1 q2 q3 hm0 hm1 hm2]
        simp only [hm0, hm1, hm2, Bool.false_eq_true, ↓reduceIte]
        finish_quad_core q3 q1
      · simp only [Bool.not_eq_true] at hm2
        rw [canonicalQuadFace_case3 q0 q1 q2 q3 hm0 hm1 hm2]
        simp only [hm0, hm1, hm2, Bool.false_eq_true, ↓reduceIte]
        finish_quad_core q0 q2

/-- Layout-generic `CanonicalQuadFaceCoreStmt` for Block 7
    (`femcore::mesh::cells::canonical_quad_face`). -/
theorem canonicalQuadFaceCore_ok : CanonicalQuadFaceCoreStmt := by
  intro mpl hmpl
  have h := canonicalQuadFaceCore_block_ok ⟨mpl, hmpl⟩
  unfold NyxPlaced.pl7 at h
  exact h

/-! ## Block 1: `nyx_fv_canonical_quad_face` -/

/-- Layout-generic `CanonicalQuadFaceStmt` for Block 1 (`nyx_fv_canonical_quad_face`),
    delegating the canonicalization computation to Block 7 (`canonicalQuadFaceCore_block_ok`)
    and transferring the 16-byte result via 128-bit SIMD `ldr q0` / `str q0`. -/
theorem canonicalQuadFace_subroutineOk : CanonicalQuadFaceStmt := by
  refine nyxMultiSubroutineOk_of_withCL "nyx_fv_canonical_quad_face" 1 (off := 0)
    (fun P X => nyxProg1_rebase P X) (fun _ => canonicalQuadFaceSpec) (hok := fun P => ?_)
  dsimp only [MultiPlacedLib.withCodeLoaded, canonicalQuadFaceSpec]
  wp_entry "nyx_fv_canonical_quad_face" args s0
  rcases args with ⟨q0, q1, q2, q3, out, sp⟩
  dsimp only at h_1 h_2 h_3 h_4 h_5 h_6 ⊢
  subst sp
  have hpc0 : s0.pc = P.pl1.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre (P' :=
    memRegion (s0.sp - 64#64) 16 ∗
      (s0.sp - 48#64) ↦₃₂ v_stk_2.extractLsb' 0 32 ∗
      (s0.sp - 44#64) ↦₃₂ v_stk_2.extractLsb' 32 32 ∗
      (s0.sp - 40#64) ↦₃₂ v_stk_3.extractLsb' 0 32 ∗
      (s0.sp - 36#64) ↦₃₂ v_stk_3.extractLsb' 32 32 ∗
      (s0.sp - 32#64) ↦₆₄ v_stk_4 ∗
      (s0.sp - 24#64) ↦₆₄ v_stk_5 ∗
      (s0.sp - 16#64) ↦₆₄ v_stk_6 ∗
      (s0.sp - 8#64) ↦₆₄ v_stk_7 ∗
      memRegion out 16) (by sep_interval) ?_
  apply Arm64.Obj.MultiPlacedLib.seq_codeLoaded (mid := P.pl1.base + 40#64) ‹_›
  wp_sym_steps 10
  apply SepWP.done
  · simp
  · simp [hrun]
  intro hcl_call
  have hx0_call : s0.sp - 64#64 + 16#64 = s0.sp - 48#64 := by bv_arith
  have hcall_blk := Arm64.Obj.MultiPlacedLib.subroutine_ok_of_block
    (P := (nyxProg1 P).rebase P.pl1.base) (j := 7) (by decide)
    (canonicalQuadFaceCore_block_ok P)
    (by intro pc; simp only [nyxProg1, Arm64.Obj.PlacedLib.externAt?_program_rebase_none])
    (by simp [nyxProg1, Arm64.Obj.PlacedLib.program, Arm64.Program.rebase])
  wp_call hcall_blk (s0.sp - 48#64, s0.sp - 64#64, q0, q1, q2, q3)
  let res := NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩
  change SepWP ((nyxProg1 P).rebase P.pl1.base) (s0.readReg64 Reg.lr) sf
    (u32QuadAt (s0.sp - 48#64) (⟨q0⟩, ⟨q1⟩, ⟨q2⟩, ⟨q3⟩) ∗
      u32QuadAt (s0.sp - 64#64) res ∗
      (s0.sp - 32#64) ↦₆₄ s0.readReg64 (Reg.gpr 29#5) ∗
      (s0.sp - 24#64) ↦₆₄ s0.readReg64 (Reg.gpr 30#5) ∗
      (s0.sp - 16#64) ↦₆₄ s0.readReg64 (Reg.gpr 19#5) ∗
      (s0.sp - 8#64) ↦₆₄ v_stk_7 ∗ memRegion out 16) _ _
  refine SepWP.weaken_pre (P' :=
    u32QuadAt (s0.sp - 48#64) (⟨q0⟩, ⟨q1⟩, ⟨q2⟩, ⟨q3⟩) ∗
      ((s0.sp - 64#64) ↦₆₄ (res.2.1.toBitVec ++ res.1.toBitVec) ∗
       (s0.sp - 56#64) ↦₆₄ (res.2.2.2.toBitVec ++ res.2.2.1.toBitVec)) ∗
      (s0.sp - 32#64) ↦₆₄ s0.readReg64 (Reg.gpr 29#5) ∗
      (s0.sp - 24#64) ↦₆₄ s0.readReg64 (Reg.gpr 30#5) ∗
      (s0.sp - 16#64) ↦₆₄ s0.readReg64 (Reg.gpr 19#5) ∗
      (s0.sp - 8#64) ↦₆₄ v_stk_7 ∗
      (∃∗ ow0 : BitVec 64, out ↦₆₄ ow0) ∗ (∃∗ ow1 : BitVec 64, (out + 8#64) ↦₆₄ ow1)) ?_ ?_
  · have hq := u32Quad_to_u64Pair (s0.sp - 64#64) res
    have hsp8 : s0.sp - 64#64 + 8#64 = s0.sp - 56#64 := by bv_arith
    rw [hsp8] at hq
    exact sepConj_mono_right (sepConj_mono hq
      (sepConj_mono_right (sepConj_mono_right (sepConj_mono_right (sepConj_mono_right (memRegion16_entails_u64Pair out))))))
  wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
  refine SepWP.exists_elim fun ow0 => SepWP.exists_elim fun ow1 => ?_
  wp_conv_pre => simp only [sepConj_assoc]
  have hsp_sf_al : sf.spAligned = true := by
    simpa [State.spAligned, hsp_sf] using hsp_align
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun_sf]) ?_
  refine ⟨?_, by simp [wp_norm, arm64_norm], ?_⟩
  · intro hm_f
    refine Satisfies.mono ?_ hm_f
    dsimp only [u32QuadAt, res]
    sep_interval
  · rw [CalleeSavedPreserved.iff_regs]
    refine ⟨by simp [wp_norm, arm64_norm],
      by simpa [wp_norm, arm64_norm] using h_7,
      by simpa [wp_norm, arm64_norm] using h_8,
      by simpa [wp_norm, arm64_norm] using h_9,
      by simpa [wp_norm, arm64_norm] using h_10,
      by simpa [wp_norm, arm64_norm] using h_11,
      by simpa [wp_norm, arm64_norm] using h_12,
      by simpa [wp_norm, arm64_norm] using h_13,
      by simpa [wp_norm, arm64_norm] using h_14,
      by simpa [wp_norm, arm64_norm] using h_15,
      by simp [wp_norm, arm64_norm],
      by simpa [calleeSavedVRegs, wp_norm, arm64_norm] using hvregs⟩

/-! ## Block 5: `nyx_fv_d4_dihedral_u32` -/

private theorem d4DihedralForKeys_case0 (k0 k1 k2 k3 : BitVec 32)
    (h0 : (k0.ule k1 && k0.ule k2 && k0.ule k3) = true) :
    (NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩).toBitVec =
      if k3.ult k1 then 4#8 else 0#8 := by
  dsimp only [NyxCore.Specs.Mixed.d4DihedralForKeys]
  simp only [decide_u32_le, h0, ↓reduceIte]
  change (UInt8.ofNat 0 ||| ((if (⟨k3⟩ : UInt32) < ⟨k1⟩ then (1 : UInt8) else 0) <<< 2)).toBitVec = _
  simp only [u32_lt_iff_ult]
  by_cases h : k3.ult k1 = true <;> simp [h] <;> decide

private theorem d4DihedralForKeys_case1 (k0 k1 k2 k3 : BitVec 32)
    (h0 : (k0.ule k1 && k0.ule k2 && k0.ule k3) = false)
    (h1 : (k1.ule k2 && k1.ule k3) = true) :
    (NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩).toBitVec =
      if k0.ult k2 then 5#8 else 1#8 := by
  dsimp only [NyxCore.Specs.Mixed.d4DihedralForKeys]
  simp only [decide_u32_le, h0, h1, Bool.false_eq_true, ↓reduceIte]
  change (UInt8.ofNat 1 ||| ((if (⟨k0⟩ : UInt32) < ⟨k2⟩ then (1 : UInt8) else 0) <<< 2)).toBitVec = _
  simp only [u32_lt_iff_ult]
  by_cases h : k0.ult k2 = true <;> simp [h] <;> decide

private theorem d4DihedralForKeys_case2 (k0 k1 k2 k3 : BitVec 32)
    (h0 : (k0.ule k1 && k0.ule k2 && k0.ule k3) = false)
    (h1 : (k1.ule k2 && k1.ule k3) = false)
    (h2 : k2.ule k3 = true) :
    (NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩).toBitVec =
      if k1.ult k3 then 6#8 else 2#8 := by
  dsimp only [NyxCore.Specs.Mixed.d4DihedralForKeys]
  simp only [decide_u32_le, h0, h1, Bool.false_eq_true, ↓reduceIte]
  have h2p : ((⟨k2⟩ : UInt32) ≤ ⟨k3⟩) := (u32_le_iff_ule k2 k3).mpr h2
  simp only [h2p, ↓reduceIte]
  change (UInt8.ofNat 2 ||| ((if (⟨k1⟩ : UInt32) < ⟨k3⟩ then (1 : UInt8) else 0) <<< 2)).toBitVec = _
  simp only [u32_lt_iff_ult]
  by_cases h : k1.ult k3 = true <;> simp [h] <;> decide

private theorem d4DihedralForKeys_case3 (k0 k1 k2 k3 : BitVec 32)
    (h0 : (k0.ule k1 && k0.ule k2 && k0.ule k3) = false)
    (h1 : (k1.ule k2 && k1.ule k3) = false)
    (h2 : k2.ule k3 = false) :
    (NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩).toBitVec =
      if k2.ult k0 then 7#8 else 3#8 := by
  dsimp only [NyxCore.Specs.Mixed.d4DihedralForKeys]
  simp only [decide_u32_le, h0, h1, Bool.false_eq_true, ↓reduceIte]
  have h2p : ¬((⟨k2⟩ : UInt32) ≤ ⟨k3⟩) := by rw [u32_le_iff_ule, h2]; exact Bool.false_ne_true
  simp only [h2p, ↓reduceIte]
  change (UInt8.ofNat 3 ||| ((if (⟨k2⟩ : UInt32) < ⟨k0⟩ then (1 : UInt8) else 0) <<< 2)).toBitVec = _
  simp only [u32_lt_iff_ult]
  by_cases h : k2.ult k0 = true <;> simp [h] <;> decide

local macro "finish_d4_dihedral" ppSpace a:term:max ppSpace b:term:max ppSpace hrun:term:max : tactic =>
  `(tactic| (
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, $hrun:term]) ?_
    refine ⟨fun hm_f => ?_, by simp [wp_norm, arm64_norm],
      by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
    rw [pure_sepConj_of_true (by
      simp only [wp_norm, arm64_norm, setWidth32_zeroExtend64]
      by_cases h : ($a).ult ($b) = true <;> simp [h] <;> decide)]
    exact Satisfies.mono (by sep_interval) hm_f))

/-- Layout-generic `D4DihedralStmt` for Block 5 (`nyx_fv_d4_dihedral_u32`). -/
theorem d4Dihedral_subroutineOk : D4DihedralStmt := by
  refine nyxMultiSubroutineOk_of_plain "nyx_fv_d4_dihedral_u32" 5 (off := 0)
    (fun P X => nyxProg5_rebase P X) (fun _ => d4DihedralSpec) (hok := fun P => ?_)
  dsimp only [d4DihedralSpec]
  wp_entry "nyx_fv_d4_dihedral_u32" args s0
  rcases args with ⟨k0, k1, k2, k3, sp⟩
  dsimp only at h h_1 h_2 h_3 h_4 ⊢
  subst sp
  have hpc0 : s0.pc = P.pl5.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre (P' :=
    (s0.sp - 16#64) ↦₃₂ v_stk.extractLsb' 0 32 ∗
      (s0.sp - 12#64) ↦₃₂ v_stk.extractLsb' 32 32 ∗
      (s0.sp - 8#64) ↦₃₂ v_stk_1.extractLsb' 0 32 ∗
      (s0.sp - 4#64) ↦₃₂ v_stk_1.extractLsb' 32 32) (by sep_interval) ?_
  wp_sym_steps 13
  simp only [bv_argmin4_eq]
  by_cases hm0 : (k0.ule k1 && k0.ule k2 && k0.ule k3) = true
  · rw [d4DihedralForKeys_case0 k0 k1 k2 k3 hm0]
    simp only [hm0, ↓reduceIte]
    finish_d4_dihedral k3 k1 hrun
  · simp only [Bool.not_eq_true] at hm0
    by_cases hm1 : (k1.ule k2 && k1.ule k3) = true
    · rw [d4DihedralForKeys_case1 k0 k1 k2 k3 hm0 hm1]
      simp only [hm0, hm1, Bool.false_eq_true, ↓reduceIte]
      finish_d4_dihedral k0 k2 hrun
    · simp only [Bool.not_eq_true] at hm1
      by_cases hm2 : k2.ule k3 = true
      · rw [d4DihedralForKeys_case2 k0 k1 k2 k3 hm0 hm1 hm2]
        simp only [hm0, hm1, hm2, Bool.false_eq_true, ↓reduceIte]
        finish_d4_dihedral k1 k3 hrun
      · simp only [Bool.not_eq_true] at hm2
        rw [d4DihedralForKeys_case3 k0 k1 k2 k3 hm0 hm1 hm2]
        simp only [hm0, hm1, hm2, Bool.false_eq_true, ↓reduceIte]
        finish_d4_dihedral k2 k0 hrun

/-! ## Block 4: `nyx_fv_d4_apply_u32` -/

private theorem d4_and3_eq (x : BitVec 64) :
    x &&& 3#64 = BitVec.zeroExtend 64 (BitVec.zeroExtend 8 x &&& 3#8) := by
  bv_bits

private theorem d4_tst4_eq (x : BitVec 64) :
    (BitVec.setWidth 32 (BitVec.setWidth 64 (BitVec.setWidth 32 x) &&& 17179869188#64) == 0#32) =
    ((BitVec.zeroExtend 8 x &&& 4#8) == 0#8) := by
  bv_bits

private theorem d4_add3_and3_eq (x : BitVec 64) :
    BitVec.setWidth 64 (BitVec.setWidth 32 x + 3#32) &&& 3#64 =
    BitVec.zeroExtend 64 (((BitVec.zeroExtend 8 x &&& 3#8) + 3#8) &&& 3#8) := by
  bv_bits

private theorem d4_add1_and3_eq (x : BitVec 64) :
    BitVec.setWidth 64 (BitVec.setWidth 32 (BitVec.setWidth 64 (BitVec.setWidth 32 x) + 1#64)) &&& 3#64 =
    BitVec.zeroExtend 64 (((BitVec.zeroExtend 8 x &&& 3#8) + 1#8) &&& 3#8) := by
  bv_bits

private theorem bv8_and3_cases (d : BitVec 8) :
    d &&& 3#8 = 0#8 ∨ d &&& 3#8 = 1#8 ∨ d &&& 3#8 = 2#8 ∨ d &&& 3#8 = 3#8 := by
  have hlt : (d &&& 3#8).toNat < 4 := by
    have hle : (d &&& 3#8).toNat ≤ 3 := by
      rw [BitVec.toNat_and]
      exact Nat.le_trans Nat.and_le_right (by decide)
    omega
  have h : (d &&& 3#8).toNat = 0 ∨ (d &&& 3#8).toNat = 1 ∨ (d &&& 3#8).toNat = 2 ∨
      (d &&& 3#8).toNat = 3 := by omega
  rcases h with h | h | h | h
  · left; exact BitVec.eq_of_toNat_eq (by simpa using h)
  · right; left; exact BitVec.eq_of_toNat_eq (by simpa using h)
  · right; right; left; exact BitVec.eq_of_toNat_eq (by simpa using h)
  · right; right; right; exact BitVec.eq_of_toNat_eq (by simpa using h)

private theorem d4_rot_fold :
    (BitVec.zeroExtend 64 ((0#8 + 3#8) &&& 3#8) = 3#64) ∧
    (BitVec.zeroExtend 64 ((1#8 + 3#8) &&& 3#8) = 0#64) ∧
    (BitVec.zeroExtend 64 ((2#8 + 3#8) &&& 3#8) = 1#64) ∧
    (BitVec.zeroExtend 64 ((3#8 + 3#8) &&& 3#8) = 2#64) ∧
    (BitVec.zeroExtend 64 ((0#8 + 1#8) &&& 3#8) = 1#64) ∧
    (BitVec.zeroExtend 64 ((1#8 + 1#8) &&& 3#8) = 2#64) ∧
    (BitVec.zeroExtend 64 ((2#8 + 1#8) &&& 3#8) = 3#64) ∧
    (BitVec.zeroExtend 64 ((3#8 + 1#8) &&& 3#8) = 0#64) ∧
    (BitVec.zeroExtend 64 0#8 = 0#64) ∧
    (BitVec.zeroExtend 64 1#8 = 1#64) ∧
    (BitVec.zeroExtend 64 2#8 = 2#64) ∧
    (BitVec.zeroExtend 64 3#8 = 3#64) := by
  decide

private theorem d4Apply_of_noflip (d : BitVec 8) (hf : (d &&& 4#8 == 0#8) = true)
    (v0 v1 v2 v3 : UInt32) :
    NyxCore.Specs.Mixed.d4Apply ⟨d⟩ v0 v1 v2 v3 =
      match (d &&& 3#8).toNat with
      | 0 => (v0, v1, v2, v3)
      | 1 => (v1, v2, v3, v0)
      | 2 => (v2, v3, v0, v1)
      | _ => (v3, v0, v1, v2) := by
  dsimp only [NyxCore.Specs.Mixed.d4Apply]
  have hfu : (((⟨d⟩ : UInt8) &&& 4) != 0) = false := by
    simp only [beq_iff_eq] at hf
    change ((d &&& 4#8 != 0#8) = false)
    simp [hf]
  rw [hfu]
  rcases bv8_and3_cases d with hr | hr | hr | hr <;>
    (change (if !false then _ else _) = _; rw [show ((⟨d⟩ : UInt8) &&& 3).toNat = (d &&& 3#8).toNat from rfl, hr]; rfl)

private theorem d4Apply_of_flip (d : BitVec 8) (hf : (d &&& 4#8 == 0#8) = false)
    (v0 v1 v2 v3 : UInt32) :
    NyxCore.Specs.Mixed.d4Apply ⟨d⟩ v0 v1 v2 v3 =
      match (d &&& 3#8).toNat with
      | 0 => (v0, v3, v2, v1)
      | 1 => (v1, v0, v3, v2)
      | 2 => (v2, v1, v0, v3)
      | _ => (v3, v2, v1, v0) := by
  dsimp only [NyxCore.Specs.Mixed.d4Apply]
  have hfu : (((⟨d⟩ : UInt8) &&& 4) != 0) = true := by
    change ((d &&& 4#8 != 0#8) = true)
    simpa [bne] using hf
  rw [hfu]
  rcases bv8_and3_cases d with hr | hr | hr | hr <;>
    (change (if !true then _ else _) = _; rw [show ((⟨d⟩ : UInt8) &&& 3).toNat = (d &&& 3#8).toNat from rfl, hr]; rfl)

/-- Layout-generic `D4ApplyStmt` for Block 4 (`nyx_fv_d4_apply_u32`), parameterized by
    all `d : BitVec 8` via bit 2 (`d &&& 4#8`) and rotation `d &&& 3#8`. -/
theorem d4Apply_subroutineOk : D4ApplyStmt := by
  refine nyxMultiSubroutineOk_of_plain "nyx_fv_d4_apply_u32" 4 (off := 0)
    (fun P X => nyxProg4_rebase P X) (fun _ => d4ApplySpec) (hok := fun P => ?_)
  dsimp only [d4ApplySpec]
  wp_entry "nyx_fv_d4_apply_u32" args s0
  rcases args with ⟨d, v0, v1, v2, v3, out, sp⟩
  dsimp only at h h_1 h_2 h_3 h_4 h_5 h_6 ⊢
  subst sp
  have hpc0 : s0.pc = P.pl4.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre (P' :=
    (s0.sp - 16#64) ↦₃₂ v_stk.extractLsb' 0 32 ∗
      (s0.sp - 12#64) ↦₃₂ v_stk.extractLsb' 32 32 ∗
      (s0.sp - 8#64) ↦₃₂ v_stk_1.extractLsb' 0 32 ∗
      (s0.sp - 4#64) ↦₃₂ v_stk_1.extractLsb' 32 32 ∗
      (∃∗ ow0 : BitVec 32, out ↦₃₂ ow0) ∗
      (∃∗ ow1 : BitVec 32, (out + 4#64) ↦₃₂ ow1) ∗
      (∃∗ ow2 : BitVec 32, (out + 8#64) ↦₃₂ ow2) ∗
      (∃∗ ow3 : BitVec 32, (out + 12#64) ↦₃₂ ow3)) (by sep_interval) ?_
  wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
  refine SepWP.exists_elim fun ow0 => SepWP.exists_elim fun ow1 =>
    SepWP.exists_elim fun ow2 => SepWP.exists_elim fun ow3 => ?_
  wp_conv_pre => simp only [sepConj_assoc]
  wp_sym_steps 9
  simp only [d4_tst4_eq, h_1]
  by_cases hf : (d &&& 4#8 == 0#8) = true
  · rw [d4Apply_of_noflip d hf]
    simp only [hf, Bool.not_true, Bool.false_eq_true, ↓reduceIte, d4_add1_and3_eq, h_1]
    simp only [d4_and3_eq, h_1]
    rcases bv8_and3_cases d with hr | hr | hr | hr <;>
    · simp only [hr, d4_rot_fold]
      wp_sym_steps 3
      simp only [d4_add3_and3_eq, h_1, hr, d4_rot_fold]
      wp_sym_steps
      dsimp only [u32QuadAt]
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
      refine ⟨fun hm_f => Satisfies.mono (by sep_interval) hm_f, by simp [wp_norm, arm64_norm],
        by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
  · simp only [Bool.not_eq_true] at hf
    rw [d4Apply_of_flip d hf]
    simp only [hf, Bool.not_false, Bool.false_eq_true, ↓reduceIte, d4_add3_and3_eq, h_1]
    simp only [d4_and3_eq, h_1]
    rcases bv8_and3_cases d with hr | hr | hr | hr <;>
    · simp only [hr, d4_rot_fold]
      wp_sym_steps 3
      simp only [d4_add1_and3_eq, h_1, hr, d4_rot_fold]
      wp_sym_steps
      dsimp only [u32QuadAt]
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
      refine ⟨fun hm_f => Satisfies.mono (by sep_interval) hm_f, by simp [wp_norm, arm64_norm],
        by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩

/-! ## Block 0: `nyx_fv_canonical_quad_by_keys_u32` -/

private theorem canonicalQuadByKeys_case (k0 k1 k2 k3 v0 v1 v2 v3 : BitVec 32)
    (d : BitVec 8) (hd : (NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩).toBitVec = d) :
    NyxCore.Specs.Mixed.canonicalQuadByKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩ ⟨v3⟩ =
      (⟨d⟩, NyxCore.Specs.Mixed.d4Apply ⟨d⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩ ⟨v3⟩) := by
  dsimp only [NyxCore.Specs.Mixed.canonicalQuadByKeys]
  have hd' : NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩ = ⟨d⟩ := by
    apply UInt8.eq_of_toBitVec_eq; exact hd
  rw [hd']

private theorem d4_u8_lt8_cases :
    ((4#8 &&& 4#8 == 0#8) = false ∧ (4#8 &&& 3#8).toNat = 0) ∧
    ((0#8 &&& 4#8 == 0#8) = true  ∧ (0#8 &&& 3#8).toNat = 0) ∧
    ((5#8 &&& 4#8 == 0#8) = false ∧ (5#8 &&& 3#8).toNat = 1) ∧
    ((1#8 &&& 4#8 == 0#8) = true  ∧ (1#8 &&& 3#8).toNat = 1) ∧
    ((6#8 &&& 4#8 == 0#8) = false ∧ (6#8 &&& 3#8).toNat = 2) ∧
    ((2#8 &&& 4#8 == 0#8) = true  ∧ (2#8 &&& 3#8).toNat = 2) ∧
    ((7#8 &&& 4#8 == 0#8) = false ∧ (7#8 &&& 3#8).toNat = 3) ∧
    ((3#8 &&& 4#8 == 0#8) = true  ∧ (3#8 &&& 3#8).toNat = 3) := by
  decide

local macro "finish_quad_by_keys" ppSpace a:term:max ppSpace b:term:max ppSpace hd:term:max
    ppSpace d_flip:term:max ppSpace hflip_eq:term:max
    ppSpace d_noflip:term:max ppSpace hnoflip_eq:term:max ppSpace hrun:term:max : tactic =>
  `(tactic| (
    wp_sym_steps 15
    by_cases hpn : ($a).ult ($b) = true
    · rw [canonicalQuadByKeys_case _ _ _ _ _ _ _ _ $d_flip (by simpa [hpn] using $hd),
          d4Apply_of_flip $d_flip ($hflip_eq).1, ($hflip_eq).2]
      wp_sym_steps 6
      simp only [ule_false_of_ult_true hpn, Bool.false_eq_true, ↓reduceIte]
      wp_sym_steps
      dsimp only [u32QuadAt]
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, $hrun:term]) ?_
      refine ⟨fun hm_f => ?_, by simp [wp_norm, arm64_norm],
        by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
      rw [pure_sepConj_of_true (by simp [wp_norm, arm64_norm])]
      exact Satisfies.mono (by sep_interval) hm_f
    · simp only [Bool.not_eq_true] at hpn
      rw [canonicalQuadByKeys_case _ _ _ _ _ _ _ _ $d_noflip (by simpa [hpn] using $hd),
          d4Apply_of_noflip $d_noflip ($hnoflip_eq).1, ($hnoflip_eq).2]
      wp_sym_steps 6
      simp only [ule_true_of_ult_false hpn, ↓reduceIte]
      wp_sym_steps
      dsimp only [u32QuadAt]
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, $hrun:term]) ?_
      refine ⟨fun hm_f => ?_, by simp [wp_norm, arm64_norm],
        by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
      rw [pure_sepConj_of_true (by simp [wp_norm, arm64_norm])]
      exact Satisfies.mono (by sep_interval) hm_f))

/-- Layout-generic `CanonicalQuadByKeysStmt` for Block 0 (`nyx_fv_canonical_quad_by_keys_u32`),
    handling the 9th stack-passed `out` argument at `[sp]` (`[sp_new, #0x20]`). -/
theorem canonicalQuadByKeys_subroutineOk : CanonicalQuadByKeysStmt := by
  refine nyxMultiSubroutineOk_of_plain "nyx_fv_canonical_quad_by_keys_u32" 0 (off := 0)
    (fun P X => nyxProg0_rebase P X) (fun _ => canonicalQuadByKeysSpec) (hok := fun P => ?_)
  dsimp only [canonicalQuadByKeysSpec]
  wp_entry "nyx_fv_canonical_quad_by_keys_u32" args s0
  rcases args with ⟨k0, k1, k2, k3, v0, v1, v2, v3, sp, out⟩
  dsimp only at h h_1 h_2 h_3 h_4 h_5 h_6 h_7 h_8 ⊢
  subst sp
  have hpc0 : s0.pc = P.pl0.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre (P' :=
    (s0.sp - 32#64) ↦₃₂ v_stk.extractLsb' 0 32 ∗
      (s0.sp - 28#64) ↦₃₂ v_stk.extractLsb' 32 32 ∗
      (s0.sp - 24#64) ↦₃₂ v_stk_1.extractLsb' 0 32 ∗
      (s0.sp - 20#64) ↦₃₂ v_stk_1.extractLsb' 32 32 ∗
      (s0.sp - 16#64) ↦₃₂ v_stk_2.extractLsb' 0 32 ∗
      (s0.sp - 12#64) ↦₃₂ v_stk_2.extractLsb' 32 32 ∗
      (s0.sp - 8#64) ↦₃₂ v_stk_3.extractLsb' 0 32 ∗
      (s0.sp - 4#64) ↦₃₂ v_stk_3.extractLsb' 32 32 ∗
      (s0.sp ↦₆₄ out) ∗
      (∃∗ ow0 : BitVec 32, out ↦₃₂ ow0) ∗
      (∃∗ ow1 : BitVec 32, (out + 4#64) ↦₃₂ ow1) ∗
      (∃∗ ow2 : BitVec 32, (out + 8#64) ↦₃₂ ow2) ∗
      (∃∗ ow3 : BitVec 32, (out + 12#64) ↦₃₂ ow3)) (by sep_interval) ?_
  wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
  refine SepWP.exists_elim fun ow0 => SepWP.exists_elim fun ow1 =>
    SepWP.exists_elim fun ow2 => SepWP.exists_elim fun ow3 => ?_
  wp_conv_pre => simp only [sepConj_assoc]
  wp_sym_steps 12
  simp only [bv_argmin4_eq]
  by_cases hm0 : (k0.ule k1 && k0.ule k2 && k0.ule k3) = true
  · have hd0 := d4DihedralForKeys_case0 k0 k1 k2 k3 hm0
    simp only [hm0, ↓reduceIte]
    finish_quad_by_keys k3 k1 hd0 4#8 d4_u8_lt8_cases.1 0#8 d4_u8_lt8_cases.2.1 hrun
  · simp only [Bool.not_eq_true] at hm0
    by_cases hm1 : (k1.ule k2 && k1.ule k3) = true
    · have hd1 := d4DihedralForKeys_case1 k0 k1 k2 k3 hm0 hm1
      simp only [hm0, hm1, Bool.false_eq_true, ↓reduceIte]
      finish_quad_by_keys k0 k2 hd1 5#8 d4_u8_lt8_cases.2.2.1 1#8 d4_u8_lt8_cases.2.2.2.1 hrun
    · simp only [Bool.not_eq_true] at hm1
      by_cases hm2 : k2.ule k3 = true
      · have hd2 := d4DihedralForKeys_case2 k0 k1 k2 k3 hm0 hm1 hm2
        simp only [hm0, hm1, hm2, Bool.false_eq_true, ↓reduceIte]
        finish_quad_by_keys k1 k3 hd2 6#8 d4_u8_lt8_cases.2.2.2.2.1 2#8 d4_u8_lt8_cases.2.2.2.2.2.1 hrun
      · simp only [Bool.not_eq_true] at hm2
        have hd3 := d4DihedralForKeys_case3 k0 k1 k2 k3 hm0 hm1 hm2
        simp only [hm0, hm1, hm2, Bool.false_eq_true, ↓reduceIte]
        finish_quad_by_keys k2 k0 hd3 7#8 d4_u8_lt8_cases.2.2.2.2.2.2.1 3#8 d4_u8_lt8_cases.2.2.2.2.2.2.2 hrun

end

end NyxBinary.Proofs
