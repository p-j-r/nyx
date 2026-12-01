-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Mixed
import NyxBinary.Proofs.PlacedCode
import ProofLib.Disproof

/-!
# Track A4 Triangular Face & $D_3$ Permutation Machine-Code Proofs (`NyxBinary.Proofs.Tri`)

Proves layout-generic AArch64 `subroutineOk` correctness for the triangular canonicalization
and $D_3$ permutation blocks of `nyxFvMixedLib` (`nyx_fv_sorted_tri_face`, `nyx_fv_d3_perm_u32`,
`nyx_fv_d3_apply_u32`), and refutes the unguarded specification `D3ApplyUnguardedStmt` by
constructing a concrete `perm = 6` bounds-check panic counterexample.
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib ProofLib.Disproof NyxBinary NyxBinary.Specs.Mixed

section
arm64_proof_prelude

/-! ## Shared BitVec & Separation-Logic Helpers -/

private theorem memRegion12_eq (p : BitVec 64) :
    memRegion p 12 =
      ((∃∗ w0 : BitVec 32, p ↦₃₂ w0) ∗
       (∃∗ w1 : BitVec 32, (p + 4#64) ↦₃₂ w1) ∗
       (∃∗ w2 : BitVec 32, (p + 8#64) ↦₃₂ w2)) := by
  sep_interval_eq

private theorem bv32_ult_eq_decide (x y : BitVec 32) :
    x.ult y = decide (x.toNat < y.toNat) := by
  cases h : x.ult y
  · have hnt : ¬ (x.toNat < y.toNat) := fun hlt => by
      have := BitVec.ult_iff_lt.mpr (BitVec.lt_def.mpr hlt)
      rw [h] at this; cases this
    simp [hnt]
  · have hlt : x.toNat < y.toNat := BitVec.lt_def.mp (BitVec.ult_iff_lt.mp h)
    simp [hlt]

private theorem bv32_ule_eq_decide (x y : BitVec 32) :
    x.ule y = decide (x.toNat ≤ y.toNat) := by
  cases h : x.ule y
  · have hnt : ¬ (x.toNat ≤ y.toNat) := fun hle => by
      have := BitVec.ule_iff_le.mpr (BitVec.le_def.mpr hle)
      rw [h] at this; cases this
    simp [hnt]
  · have hle : x.toNat ≤ y.toNat := BitVec.le_def.mp (BitVec.ule_iff_le.mp h)
    simp [hle]

private theorem ui32_le_eq_decide (x y : BitVec 32) :
    ((⟨x⟩ : UInt32) ≤ ⟨y⟩) ↔ x.toNat ≤ y.toNat := by
  change (UInt32.ofBitVec x ≤ UInt32.ofBitVec y) ↔ x.toNat ≤ y.toNat
  rw [UInt32.le_iff_toNat_le]
  rfl

/-! ## Block 6: `nyx_fv_sorted_tri_face` -/

private theorem ite_swap_gt (a b : UInt32) :
    (if a > b then (b, a) else (a, b)) =
      (⟨if a.toNat < b.toNat then a.toBitVec else b.toBitVec⟩,
       ⟨if b.toNat < a.toNat then a.toBitVec else b.toBitVec⟩) := by
  by_cases hab : a.toNat < b.toNat
  · have hng : ¬ (a > b) := fun h => by
      have h2 := UInt32.lt_iff_toNat_lt.mp h; omega
    have hba : ¬ (b.toNat < a.toNat) := by omega
    simp [hng, hab, hba]
  · by_cases hba : b.toNat < a.toNat
    · have hg : a > b := UInt32.lt_iff_toNat_lt.mpr hba
      simp [hg, hab, hba]
    · have heq : a.toBitVec = b.toBitVec := BitVec.eq_of_toNat_eq (by
        change a.toNat = b.toNat; omega)
      have ha : a = ⟨a.toBitVec⟩ := rfl
      have hb : b = ⟨b.toBitVec⟩ := rfl
      rw [ha, hb, heq]
      simp [show ¬ (b.toNat < b.toNat) by omega]

private theorem sortedTriFace_net_eq (a b c : BitVec 32) :
    (let a1 := if a.ult b = true then a else b
     let b1 := if b.ult a = true then a else b
     let c2 := if c.ult b1 = true then b1 else c
     let b2 := if b1.ult c = true then b1 else c
     let b3 := if c.ult a1 = true then a1 else b2
     let a3 := if a1.ult b2 = true then a1 else b2
     (a3, b3, c2)) =
    ((NyxCore.Specs.Mixed.sortedTriFace ⟨a⟩ ⟨b⟩ ⟨c⟩).1.toBitVec,
     (NyxCore.Specs.Mixed.sortedTriFace ⟨a⟩ ⟨b⟩ ⟨c⟩).2.1.toBitVec,
     (NyxCore.Specs.Mixed.sortedTriFace ⟨a⟩ ⟨b⟩ ⟨c⟩).2.2.toBitVec) := by
  dsimp only [NyxCore.Specs.Mixed.sortedTriFace]
  rw [ite_swap_gt ⟨a⟩ ⟨b⟩]; dsimp only
  rw [ite_swap_gt]; dsimp only
  rw [ite_swap_gt]; dsimp only
  simp only [bv32_ult_eq_decide, decide_eq_true_eq]
  grind

/-- Machine-code correctness of `nyx_fv_sorted_tri_face` (Block 6) across all valid placements. -/
theorem sortedTriFace_subroutineOk : SortedTriFaceStmt := by
  refine nyxMultiSubroutineOk_of_plain "nyx_fv_sorted_tri_face" 6 (off := 0)
    (fun P X => nyxProg6_rebase P X)
    (fun _ => sortedTriFaceSpec) (fun _ => none) (by decide) (by decide) (by decide) fun P => ?_
  dsimp only [sortedTriFaceSpec]
  wp_entry "nyx_fv_sorted_tri_face" v s0
  rcases v with ⟨a, b, c, out⟩
  dsimp only at *
  wp_conv_pre =>
    rw [memRegion12_eq out]
    simp only [sepExists_sepConj_left, sepExists_sepConj_right]
  refine SepWP.exists_elim fun m0 => SepWP.exists_elim fun m1 => SepWP.exists_elim fun m2 => ?_
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
  refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
    by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
  have heq := sortedTriFace_net_eq a b c
  dsimp only at heq
  injection heq with h1 hrest
  injection hrest with h2 h3
  dsimp only [u32TriAt]
  rw [← h1, ← h2, ← h3]
  exact hm

/-! ## Block 3: `nyx_fv_d3_perm_u32` -/

private theorem cond_ls_c_true : ConditionHolds .LS { c := true } = false := rfl

/-- Machine-code correctness of `nyx_fv_d3_perm_u32` (Block 3) across all valid placements. -/
theorem d3Perm_subroutineOk : D3PermStmt := by
  refine nyxMultiSubroutineOk_of_plain "nyx_fv_d3_perm_u32" 3 (off := 0)
    (fun P X => nyxProg3_rebase P X)
    (fun _ => d3PermSpec) (fun _ => none) (by decide) (by decide) (by decide) fun P => ?_
  dsimp only [d3PermSpec]
  wp_entry "nyx_fv_d3_perm_u32" v s0
  rcases v with ⟨k0, k1, k2⟩
  dsimp only at *
  have h01_d := bv32_ule_eq_decide k0 k1
  have h12_d := bv32_ule_eq_decide k1 k2
  have h02_d := bv32_ule_eq_decide k0 k2
  have h21_d := bv32_ule_eq_decide k2 k1
  have h10_d := bv32_ule_eq_decide k1 k0
  have h20_d := bv32_ule_eq_decide k2 k0
  have h01_lt := bv32_ult_eq_decide k0 k1
  have h10_lt := bv32_ult_eq_decide k1 k0
  have h12_lt := bv32_ult_eq_decide k1 k2
  have h21_lt := bv32_ult_eq_decide k2 k1
  have h02_lt := bv32_ult_eq_decide k0 k2
  have h20_lt := bv32_ult_eq_decide k2 k0
  by_cases h01 : k0.toNat ≤ k1.toNat <;>
  by_cases h12 : k1.toNat ≤ k2.toNat <;>
  by_cases h02 : k0.toNat ≤ k2.toNat <;>
  by_cases h21 : k2.toNat ≤ k1.toNat <;>
  by_cases h10 : k1.toNat ≤ k0.toNat <;>
  by_cases h20 : k2.toNat ≤ k0.toNat
  all_goals
    try (exfalso; omega)
  all_goals
    have h01' : k0.ule k1 = decide (k0.toNat ≤ k1.toNat) := h01_d
    have h12' : k1.ule k2 = decide (k1.toNat ≤ k2.toNat) := h12_d
    have h02' : k0.ule k2 = decide (k0.toNat ≤ k2.toNat) := h02_d
    have h21' : k2.ule k1 = decide (k2.toNat ≤ k1.toNat) := h21_d
    have h10' : k1.ule k0 = decide (k1.toNat ≤ k0.toNat) := h10_d
    have h20' : k2.ule k0 = decide (k2.toNat ≤ k0.toNat) := h20_d
    have h01lt' : k0.ult k1 = decide (k0.toNat < k1.toNat) := h01_lt
    have h10lt' : k1.ult k0 = decide (k1.toNat < k0.toNat) := h10_lt
    have h12lt' : k1.ult k2 = decide (k1.toNat < k2.toNat) := h12_lt
    have h21lt' : k2.ult k1 = decide (k2.toNat < k1.toNat) := h21_lt
    have h02lt' : k0.ult k2 = decide (k0.toNat < k2.toNat) := h02_lt
    have h20lt' : k2.ult k0 = decide (k2.toNat < k0.toNat) := h20_lt
    simp only [h01, h12, h02, h21, h10, h20,
      show (k0.toNat < k1.toNat) ↔ ¬ (k1.toNat ≤ k0.toNat) from by omega,
      show (k1.toNat < k0.toNat) ↔ ¬ (k0.toNat ≤ k1.toNat) from by omega,
      show (k1.toNat < k2.toNat) ↔ ¬ (k2.toNat ≤ k1.toNat) from by omega,
      show (k2.toNat < k1.toNat) ↔ ¬ (k1.toNat ≤ k2.toNat) from by omega,
      show (k0.toNat < k2.toNat) ↔ ¬ (k2.toNat ≤ k0.toNat) from by omega,
      show (k2.toNat < k0.toNat) ↔ ¬ (k0.toNat ≤ k2.toNat) from by omega,
      decide_true, decide_false, not_true_eq_false, not_false_eq_true]
      at h01' h12' h02' h21' h10' h20' h01lt' h10lt' h12lt' h21lt' h02lt' h20lt'
    wp_sym_steps
    try rw [cond_ls_c_true]; wp_sym_steps
    try rw [cond_ls_c_true]; wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
    refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
      by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
    rw [pure_sepConj_of_true (by
      simp only [wp_norm, arm64_norm, NyxCore.Specs.Mixed.d3PermForKeys, ui32_le_eq_decide]
      grind)]
    simpa [emp_sepConj] using hm

/-! ## Block 2: `nyx_fv_d3_apply_u32` (Guarded Correctness) -/

private theorem bv64_and_0xff_eq (x : BitVec 64) (p : BitVec 8)
    (h : BitVec.zeroExtend 8 x = p) :
    x &&& 255#64 = BitVec.zeroExtend 64 p := by
  subst h
  apply BitVec.eq_of_toNat_eq
  rw [BitVec.toNat_and, show (255#64 : BitVec 64).toNat = 2 ^ 8 - 1 from rfl,
    Nat.and_two_pow_sub_one_eq_mod]
  simp only [BitVec.toNat_setWidth, show (2 ^ 8 : Nat) = 256 from rfl]
  have hlt : x.toNat % 256 < 2 ^ 64 := Nat.lt_of_lt_of_le (Nat.mod_lt _ (by decide)) (by decide)
  rw [Nat.mod_eq_of_lt hlt]

private theorem bv_w32_and_0xff_eq (x : BitVec 64) (p : BitVec 8)
    (h : BitVec.zeroExtend 8 x = p) :
    BitVec.setWidth 32 (BitVec.setWidth 64 (BitVec.setWidth 32 x) &&& 0xff000000ff#64) =
      BitVec.zeroExtend 32 p := by
  subst h
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  have hmask : ∀ j : Fin 32, (0xff000000ff#64 : BitVec 64).getLsbD j.1 = decide (j.1 < 8) := by decide
  have hm := hmask ⟨i, hi⟩
  simp only [BitVec.getLsbD_setWidth, BitVec.getLsbD_and, hi, show i < 64 by omega, decide_true,
    Bool.true_and, hm]
  by_cases h8 : i < 8 <;> simp [h8]

private def nyxD3TableCells (tbl : BitVec 64) : SepProp :=
  ((tbl + 0#64) ↦₆₄ᵣ 0#64) ∗ ((tbl + 8#64) ↦₆₄ᵣ 1#64) ∗ ((tbl + 16#64) ↦₆₄ᵣ 2#64) ∗
  ((tbl + 24#64) ↦₆₄ᵣ 0#64) ∗ ((tbl + 32#64) ↦₆₄ᵣ 2#64) ∗ ((tbl + 40#64) ↦₆₄ᵣ 1#64) ∗
  ((tbl + 48#64) ↦₆₄ᵣ 1#64) ∗ ((tbl + 56#64) ↦₆₄ᵣ 0#64) ∗ ((tbl + 64#64) ↦₆₄ᵣ 2#64) ∗
  ((tbl + 72#64) ↦₆₄ᵣ 1#64) ∗ ((tbl + 80#64) ↦₆₄ᵣ 2#64) ∗ ((tbl + 88#64) ↦₆₄ᵣ 0#64) ∗
  ((tbl + 96#64) ↦₆₄ᵣ 2#64) ∗ ((tbl + 104#64) ↦₆₄ᵣ 0#64) ∗ ((tbl + 112#64) ↦₆₄ᵣ 1#64) ∗
  ((tbl + 120#64) ↦₆₄ᵣ 2#64) ∗ ((tbl + 128#64) ↦₆₄ᵣ 1#64) ∗ ((tbl + 136#64) ↦₆₄ᵣ 0#64)

private theorem nyxD3Table_eq_cells (tbl : BitVec 64) :
    (tbl ↦ᵣ nyxFvMixedPlacedData1) = nyxD3TableCells tbl := by
  rw [pointsToBytesRO_nyxD3Table_eq]
  unfold nyxD3TableWords nyxD3TableCells
  simp only [pointsToWords64RO_cons, pointsToWords64RO_nil, sepConj_emp, BitVec.add_assoc]
  sep_interval_eq

private theorem nyxD3Table_dup_row_of (tbl o0 o1 o2 i0 i1 i2 : BitVec 64)
    (h : nyxD3TableCells tbl =
      (nyxD3TableCells tbl ∗ ((tbl + o0) ↦₆₄ᵣ i0) ∗ ((tbl + o1) ↦₆₄ᵣ i1) ∗ ((tbl + o2) ↦₆₄ᵣ i2))) :
    (tbl ↦ᵣ nyxFvMixedPlacedData1) =
      ((tbl ↦ᵣ nyxFvMixedPlacedData1) ∗
       ((tbl + o0) ↦₆₄ᵣ i0) ∗ ((tbl + o1) ↦₆₄ᵣ i1) ∗ ((tbl + o2) ↦₆₄ᵣ i2)) := by
  rw [nyxD3Table_eq_cells, ← h]

private theorem bv8_cases_lt6 (p : BitVec 8) (h : p.toNat < 6) :
    p = 0#8 ∨ p = 1#8 ∨ p = 2#8 ∨ p = 3#8 ∨ p = 4#8 ∨ p = 5#8 := by
  have hk : p.toNat = 0 ∨ p.toNat = 1 ∨ p.toNat = 2 ∨ p.toNat = 3 ∨ p.toNat = 4 ∨ p.toNat = 5 := by
    omega
  rcases hk with h0 | h1 | h2 | h3 | h4 | h5
  · exact Or.inl (BitVec.eq_of_toNat_eq h0)
  · exact Or.inr (Or.inl (BitVec.eq_of_toNat_eq h1))
  · exact Or.inr (Or.inr (Or.inl (BitVec.eq_of_toNat_eq h2)))
  · exact Or.inr (Or.inr (Or.inr (Or.inl (BitVec.eq_of_toNat_eq h3))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl (BitVec.eq_of_toNat_eq h4)))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (BitVec.eq_of_toNat_eq h5)))))

private theorem stack32_restore (sp : BitVec 64) (b0 a0 a1 a2 : BitVec 32) (r29 r30 : BitVec 64) :
    (((sp - 32#64) ↦₃₂ b0 ∗ (sp - 32#64 + 4#64) ↦₃₂ a0) ∗
     ((sp - 24#64) ↦₃₂ a1 ∗ (sp - 24#64 + 4#64) ↦₃₂ a2) ∗
     (sp - 16#64) ↦₆₄ r29 ∗ (sp - 8#64) ↦₆₄ r30) ⊢
    stackFrameAt sp 32 := by
  sep_interval

private theorem d3Apply_post_entails {tbl sp out o0 o1 o2 i0 i1 i2 : BitVec 64}
    {b0 a0 a1 a2 r0 r1 r2 : BitVec 32} {r29 r30 : BitVec 64} {R : SepProp}
    (hrow : (tbl ↦ᵣ nyxFvMixedPlacedData1) =
      ((tbl ↦ᵣ nyxFvMixedPlacedData1) ∗
       ((tbl + o0) ↦₆₄ᵣ i0) ∗ ((tbl + o1) ↦₆₄ᵣ i1) ∗ ((tbl + o2) ↦₆₄ᵣ i2))) :
    (((tbl ↦ᵣ nyxFvMixedPlacedData1 ∗
        ((tbl + o0) ↦₆₄ᵣ i0) ∗ ((tbl + o1) ↦₆₄ᵣ i1) ∗ ((tbl + o2) ↦₆₄ᵣ i2)) ∗
      ((sp - 32#64) ↦₃₂ b0 ∗ (sp - 32#64 + 4#64) ↦₃₂ a0) ∗
      ((sp - 24#64) ↦₃₂ a1 ∗ (sp - 24#64 + 4#64) ↦₃₂ a2) ∗
      (sp - 16#64) ↦₆₄ r29 ∗ (sp - 8#64) ↦₆₄ r30 ∗
      (out ↦₃₂ r0) ∗ ((out + 4#64) ↦₃₂ r1) ∗ ((out + 8#64) ↦₃₂ r2)) ∗ R) ⊢
    ((tbl ↦ᵣ nyxFvMixedPlacedData1 ∗ stackFrameAt sp 32 ∗
      ((out ↦₃₂ r0) ∗ ((out + 4#64) ↦₃₂ r1) ∗ ((out + 8#64) ↦₃₂ r2))) ∗ R) := by
  rw [← hrow]
  have hstk := stack32_restore sp b0 a0 a1 a2 r29 r30
  have h1 := sepConj_mono (Entails.refl (tbl ↦ᵣ nyxFvMixedPlacedData1))
    (sepConj_mono hstk (Entails.refl ((out ↦₃₂ r0) ∗ ((out + 4#64) ↦₃₂ r1) ∗ ((out + 8#64) ↦₃₂ r2))))
  refine Entails.trans (sepConj_mono_left ?_) (sepConj_mono_left h1)
  sep_entail

private theorem d3Apply_wp_done {prog : Program} {s0 sf : State}
    {tbl sp out o0 o1 o2 i0 i1 i2 : BitVec 64}
    {b0 a0 a1 a2 r0 r1 r2 : BitVec 32} {r29 r30 : BitVec 64} {R : SepProp}
    (hrow : (tbl ↦ᵣ nyxFvMixedPlacedData1) =
      ((tbl ↦ᵣ nyxFvMixedPlacedData1) ∗
       ((tbl + o0) ↦₆₄ᵣ i0) ∗ ((tbl + o1) ↦₆₄ᵣ i1) ∗ ((tbl + o2) ↦₆₄ᵣ i2)))
    (hpc : sf.pc = s0.readReg64 Reg.lr := by simp [wp_norm, arm64_norm])
    (hrun : sf.status = .Running)
    (hsp : sf.sp = s0.sp := by simp [wp_norm, arm64_norm])
    (hcs : CalleeSavedPreserved s0 sf := by
      simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]) :
    SepWP prog (s0.readReg64 Reg.lr) sf
      ((tbl ↦ᵣ nyxFvMixedPlacedData1 ∗
          ((tbl + o0) ↦₆₄ᵣ i0) ∗ ((tbl + o1) ↦₆₄ᵣ i1) ∗ ((tbl + o2) ↦₆₄ᵣ i2)) ∗
        ((sp - 32#64) ↦₃₂ b0 ∗ (sp - 32#64 + 4#64) ↦₃₂ a0) ∗
        ((sp - 24#64) ↦₃₂ a1 ∗ (sp - 24#64 + 4#64) ↦₃₂ a2) ∗
        (sp - 16#64) ↦₆₄ r29 ∗ (sp - 8#64) ↦₆₄ r30 ∗
        (out ↦₃₂ r0) ∗ ((out + 4#64) ↦₃₂ r1) ∗ ((out + 8#64) ↦₃₂ r2))
      (fun sf' P_f =>
        (sf'.mem ⊨ P_f ∗ R →
          sf'.mem ⊨
            (tbl ↦ᵣ nyxFvMixedPlacedData1 ∗ stackFrameAt sp 32 ∗
              ((out ↦₃₂ r0) ∗ ((out + 4#64) ↦₃₂ r1) ∗ ((out + 8#64) ↦₃₂ r2))) ∗ R) ∧
        sf'.sp = s0.sp ∧ CalleeSavedPreserved s0 sf') :=
  SepWP.done hpc hrun ⟨fun hm => Satisfies.mono (d3Apply_post_entails hrow) hm, hsp, hcs⟩

/-- Guarded machine-code correctness of `nyx_fv_d3_apply_u32` (Block 2) for `perm < 6`,
    covering both unrelaxed (`ADRP`+`ADD`) and relaxed (`NOP`+`ADR`) placements. -/
theorem d3Apply_subroutineOk : D3ApplyStmt := by
  refine nyxMultiSubroutineOk_of_plain "nyx_fv_d3_apply_u32" 2 (off := 0)
    (fun P X => nyxProg2_rebase P X)
    (fun mpl => d3ApplySpec (mpl.ρ d3PermsDataSym)) (fun _ => none) (by decide) (by decide) (by decide) fun P => ?_
  dsimp only [d3ApplySpec]
  wp_entry "nyx_fv_d3_apply_u32" v s0
  rcases v with ⟨perm, v0, v1, v2, out, sp⟩
  dsimp only at *
  have hsp : s0.sp = sp := ‹_›
  subst hsp
  have hlt6 : perm.toNat < 6 := BitVec.ult_iff_lt.mp ‹perm.ult 6#8 = true›
  have hx0_p : BitVec.zeroExtend 8 (s0.readReg64 .x0) = perm := ‹_›
  have _hw32 := bv_w32_and_0xff_eq (s0.readReg64 .x0) perm hx0_p
  have _hw64 := bv64_and_0xff_eq (s0.readReg64 .x0) perm hx0_p
  wp_conv_pre =>
    rw [memRegion12_eq out, ProofLib.pointsTo64_split32 (s0.sp - 32#64), ProofLib.pointsTo64_split32 (s0.sp - 24#64)]
    simp only [sepExists_sepConj_left, sepExists_sepConj_right]
  refine SepWP.exists_elim fun m0 => SepWP.exists_elim fun m1 => SepWP.exists_elim fun m2 => ?_
  rcases bv8_cases_lt6 perm hlt6 with rfl | rfl | rfl | rfl | rfl | rfl
  · have hrow := nyxD3Table_dup_row_of (P.mpl.ρ d3PermsDataSym) 0#64 8#64 16#64 0#64 1#64 2#64
      (by unfold nyxD3TableCells; sep_interval_eq)
    wp_conv_pre => rw [hrow]
    wp_sym_steps
    exact d3Apply_wp_done hrow (hrun := by simp [wp_norm, arm64_norm, hrun])
  · have hrow := nyxD3Table_dup_row_of (P.mpl.ρ d3PermsDataSym) 24#64 32#64 40#64 0#64 2#64 1#64
      (by unfold nyxD3TableCells; sep_interval_eq)
    wp_conv_pre => rw [hrow]
    wp_sym_steps
    exact d3Apply_wp_done hrow (hrun := by simp [wp_norm, arm64_norm, hrun])
  · have hrow := nyxD3Table_dup_row_of (P.mpl.ρ d3PermsDataSym) 48#64 56#64 64#64 1#64 0#64 2#64
      (by unfold nyxD3TableCells; sep_interval_eq)
    wp_conv_pre => rw [hrow]
    wp_sym_steps
    exact d3Apply_wp_done hrow (hrun := by simp [wp_norm, arm64_norm, hrun])
  · have hrow := nyxD3Table_dup_row_of (P.mpl.ρ d3PermsDataSym) 72#64 80#64 88#64 1#64 2#64 0#64
      (by unfold nyxD3TableCells; sep_interval_eq)
    wp_conv_pre => rw [hrow]
    wp_sym_steps
    exact d3Apply_wp_done hrow (hrun := by simp [wp_norm, arm64_norm, hrun])
  · have hrow := nyxD3Table_dup_row_of (P.mpl.ρ d3PermsDataSym) 96#64 104#64 112#64 2#64 0#64 1#64
      (by unfold nyxD3TableCells; sep_interval_eq)
    wp_conv_pre => rw [hrow]
    wp_sym_steps
    exact d3Apply_wp_done hrow (hrun := by simp [wp_norm, arm64_norm, hrun])
  · have hrow := nyxD3Table_dup_row_of (P.mpl.ρ d3PermsDataSym) 120#64 128#64 136#64 2#64 1#64 0#64
      (by unfold nyxD3TableCells; sep_interval_eq)
    wp_conv_pre => rw [hrow]
    wp_sym_steps
    exact d3Apply_wp_done hrow (hrun := by simp [wp_norm, arm64_norm, hrun])

/-! ## Block 2: `nyx_fv_d3_apply_u32` (Unguarded Bounds-Check Panic Disproof) -/

private def disproofMpl : MultiPlacement where
  base i := BitVec.ofNat 64 (0x400000 + i * 0x1000)
  ρ s :=
    if s == "nyx_fv_mixed:.rodata.str1.1+0x0" then 0x410000#64
    else if s == d3PermsDataSym then 0x411000#64
    else if s == "nyx_fv_mixed:.rodata..Lanon.2" then 0x412000#64
    else if s == panicBoundsCheckSym then 0x420000#64
    else 0#64
  relax _ _ := false
  b2b _ _ := false

private theorem disproofMpl_placeable : nyxFvMixedLib.Placeable disproofMpl :=
  nyxFvMixedLib.placeable_of_checkPlaceable (by decide +kernel)

private abbrev disproofTblAddr : BitVec 64 := 0x411000#64
private abbrev disproofOutAddr : BitVec 64 := 0x430000#64
private abbrev disproofSp0     : BitVec 64 := 0x0000_7fff_ffff_0000#64
private abbrev disproofEntry   : BitVec 64 := 0x402000#64

private def disproofProg2 : Program :=
  nyxFvMixedLib.blockProgram disproofMpl 2 d3ApplyPanicExterns

private def disproofRegions : List DisproofRegion :=
  [ .roBytes disproofTblAddr nyxFvMixedPlacedData1,
    .rwRegion (disproofSp0 - 32#64) 32,
    .rwRegion disproofOutAddr 12 ]

private def disproofProgs : List Program :=
  (List.range 8).map (fun i => nyxFvMixedLib.blockProgram disproofMpl i)

private def loadProgList (m : Memory) : List Program → Memory
  | [] => m
  | p :: ps => loadProgList (loadCodeMem p m) ps

private def disproofS0 : State :=
  { mkDisproofState disproofProg2 disproofEntry
      (sp0 := disproofSp0)
      (regs := [(.x0, 6#64), (.x4, disproofOutAddr)])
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

private def ReachesPanicked (prog : Program) (s : State) : Prop :=
  ∃ sf, Steps prog s sf ∧ sf.status = .Panicked

private theorem ReachesPanicked.of_exec_step {prog : Program} {s : State}
    (hrun : s.status = .Running := by with_unfolding_all rfl)
    (hcode : prog.CodeLoaded s.mem)
    (hsome : (prog.fetch s.pc).isSome = true := by with_unfolding_all decide)
    (hrest : prog.CodeLoaded (ProofLib.stepInst prog s).mem →
      ReachesPanicked prog (ProofLib.stepInst prog s)) :
    ReachesPanicked prog s := by
  obtain ⟨sf, hsteps, hpan⟩ := hrest (Program.CodeLoaded.stepInst hcode)
  rw [stepInst_eq_execInst_fetchInstD hsome] at hsteps
  exact ⟨sf, .step (Step.exec hrun (Program.fetchMem_of_fetch hcode (fetch_eq_some_fetchInstD hsome))) hsteps, hpan⟩

private theorem ReachesPanicked.of_extern_panic {prog : Program} {s : State}
    (hrun : s.status = .Running := by with_unfolding_all rfl)
    (hextern : prog.externAt? s.pc = some Arm64.Rust.panicked := by with_unfolding_all rfl) :
    ReachesPanicked prog s :=
  ⟨Arm64.Rust.panicked s, .step (Step.extern hrun hextern (Memory.KeepsFrozen.refl _) rfl) (.refl _), rfl⟩

/-- Machine-code disproof of `D3ApplyUnguardedStmt`: calling `nyx_fv_d3_apply_u32` with
    `perm = 6` takes the `b.hs` branch at `+0x20` and calls `core::panicking::panic_bounds_check`,
    reaching `.Panicked` where `d3ApplyUnguardedSpec.onPanic = ⌜False⌝`. -/
theorem d3ApplyUnguarded_not_subroutineOk : ¬ D3ApplyUnguardedStmt := by
  rintro ⟨_, i, off, hlook, hforall⟩
  have h2 : Obj.lookupBlockSym "nyx_fv_d3_apply_u32" nyxFvMixedLib.blocks = some (2, 0) := by decide
  rw [h2] at hlook
  injection hlook with hpair
  injection hpair with hi hoff
  subst hi hoff
  have hok := hforall disproofMpl disproofMpl_placeable
  have hfn : nyxFvMixedLib.fnAddr disproofMpl "nyx_fv_d3_apply_u32" = disproofEntry := by
    simp [MultiPlacedLib.fnAddr, h2, disproofMpl, disproofEntry]
  rw [hfn] at hok
  have hcl_all : nyxFvMixedLib.CodeLoaded disproofMpl disproofS0.mem := by
    intro idx hidx
    have hmem : nyxFvMixedLib.blockProgram disproofMpl idx ∈ disproofProgs := by
      simp only [disproofProgs, List.mem_map, List.mem_range]
      exact ⟨idx, by simpa using hidx, rfl⟩
    exact loadProgList_codeLoaded disproofProgs _ disproof_align disproof_pw _ hmem
  have hcl2 : disproofProg2.CodeLoaded disproofS0.mem := by
    obtain ⟨hal, hnw, hcell⟩ := Program.codeLoaded_iff.1 (hcl_all 2 (by decide))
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
  have hpre : disproofS0.mem ⊨
      (nyxFvMixedLib.withCodeLoaded disproofMpl (d3ApplyUnguardedSpec (disproofMpl.ρ d3PermsDataSym))).pre
        (6#8, 0#32, 0#32, 0#32, disproofOutAddr, disproofSp0) disproofS0 ∗ SepProp.emp := by
    rw [sepConj_emp]
    dsimp only [MultiPlacedLib.withCodeLoaded, d3ApplyUnguardedSpec]
    rw [sepConj_comm _ ⌜nyxFvMixedLib.CodeLoaded disproofMpl disproofS0.mem⌝, satisfies_pure_sepConj]
    refine ⟨hcl_all, ?_⟩
    rw [satisfies_pure_sepConj]
    refine ⟨⟨by decide, by decide, by decide, by decide, by decide, rfl⟩, ?_⟩
    rw [stackFrameAt_eq_memRegion disproofSp0 32 (by decide)]
    dsimp only [disproofRegions, DisproofRegion.listToSepProp, DisproofRegion.toSepProp] at hsat
    simpa [disproofMpl, d3PermsDataSym, disproofTblAddr, sepConj_emp, sepConj_assoc] using hsat
  have ⟨sf, hsteps, hpan⟩ : ReachesPanicked disproofProg2 disproofS0 := by
    refine ReachesPanicked.of_exec_step (hcode := hcl2) (hrest := fun hc1 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc1) (hrest := fun hc2 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc2) (hrest := fun hc3 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc3) (hrest := fun hc4 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc4) (hrest := fun hc5 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc5) (hrest := fun hc6 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc6) (hrest := fun hc7 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc7) (hrest := fun hc8 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc8) (hrest := fun hc9 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc9) (hrest := fun hc10 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc10) (hrest := fun hc11 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc11) (hrest := fun hc12 => ?_)
    refine ReachesPanicked.of_exec_step (hcode := hc12) (hrest := fun _ => ?_)
    exact ReachesPanicked.of_extern_panic
  have honpanic_false :
      ¬ (sf.mem ⊨
        (nyxFvMixedLib.withCodeLoaded disproofMpl (d3ApplyUnguardedSpec (disproofMpl.ρ d3PermsDataSym))).onPanic
          (6#8, 0#32, 0#32, 0#32, disproofOutAddr, disproofSp0) disproofS0 sf ∗ SepProp.emp) := by
    rw [sepConj_emp]
    intro h
    simp [MultiPlacedLib.withCodeLoaded, d3ApplyUnguardedSpec] at h
  exact not_subroutine_ok_of_panic_post_false
    (6#8, 0#32, 0#32, 0#32, disproofOutAddr, disproofSp0) SepProp.emp
    ⟨rfl, rfl, by decide⟩
    hcl2 hpre hsteps hpan honpanic_false
    (HaltsAtReturn.of_unaligned (by with_unfolding_all rfl) (by with_unfolding_all decide)) hok

end

end NyxBinary.Proofs
