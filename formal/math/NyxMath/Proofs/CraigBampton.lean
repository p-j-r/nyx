-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.CraigBampton
import Mathlib.Algebra.Order.Star.Real

/-!
# Track C4b Proofs: Craig–Bampton SPD & Schur Complement (`NyxMath.Proofs.CraigBampton`)

Formal proofs (`std3` axioms only) for `NyxMath.Specs.CraigBampton` matching
`crates/nyx-analysis/src/hamiltonian.rs:652-953` (`build_linear_cb_decomposition`):
1. Congruence preservation of SPD under full-column-rank basis `Tᵀ C_tot T`.
2. Full column rank of the port/cavity basis `[T_p | T_c]` from biorthogonality `Bᵀ T_p = I, Bᵀ T_c = 0`.
3. Positive definiteness of Schur-augmented `cbBlock`.
4. Exact two-sided block inverse `cbBlock * cbBlockInv = I` and `cbBlockInv * cbBlock = I`.
5. Schur complement recovery `(cbBlock C_port C_pc cScale)⁻¹.toBlocks₁₁ = C_port⁻¹`.
-/

namespace NyxMath.Proofs.CraigBampton

open Matrix
open NyxMath.Specs.CraigBampton

/-- Congruent reduction `Tᵀ * Ctot * T` preserves positive definiteness when `T` has full column rank. -/
theorem cb_congruence_spd_proof {r k : Type} [Fintype r] [Fintype k]
    (Ctot : Matrix r r ℝ) (T : Matrix r k ℝ)
    (hCtot : Ctot.PosDef) (hT : Function.Injective T.mulVec) :
    (cbCongruent Ctot T).PosDef := by
  unfold cbCongruent
  rw [← Matrix.conjTranspose_eq_transpose_of_trivial]
  exact hCtot.conjTranspose_mul_mul_same hT

/-- Biorthogonal port modes `Bᵀ * Tp = 1, Bᵀ * Tc = 0` with injective `Tc.mulVec` give injective `[Tp | Tc]`. -/
theorem cb_port_basis_full_rank_proof {r J M : Type} [Fintype r] [Fintype J] [Fintype M]
    [DecidableEq J]
    (B : Matrix r J ℝ) (Tp : Matrix r J ℝ) (Tc : Matrix r M ℝ)
    (hBTp : Bᵀ * Tp = 1) (hBTc : Bᵀ * Tc = 0)
    (hTc : Function.Injective Tc.mulVec) :
    Function.Injective
      (Matrix.of (fun i (jk : J ⊕ M) => Sum.elim (Tp i) (Tc i) jk)).mulVec := by
  intro x y hxy
  let Tfull : Matrix r (J ⊕ M) ℝ := Matrix.of (fun i jk => Sum.elim (Tp i) (Tc i) jk)
  have hdiff : Tfull *ᵥ (x - y) = 0 := by
    rw [mulVec_sub, hxy, sub_self]
  let u : J → ℝ := fun j => (x - y) (Sum.inl j)
  let w : M → ℝ := fun m => (x - y) (Sum.inr m)
  have hsplit : Tp *ᵥ u + Tc *ᵥ w = 0 := by
    ext i
    have hi := congrFun hdiff i
    simpa [Tfull, mulVec, dotProduct, u, w, Fintype.sum_sum_type] using hi
  have hBu : u = 0 := by
    have h1 := congrArg (Bᵀ *ᵥ ·) hsplit
    simp only [mulVec_add, mulVec_mulVec, hBTp, hBTc, one_mulVec, zero_mulVec, add_zero,
      mulVec_zero] at h1
    exact h1
  have hw : w = 0 := by
    rw [hBu, mulVec_zero, zero_add] at hsplit
    exact hTc (by rw [hsplit, mulVec_zero])
  ext jk
  rcases jk with j | m
  · exact sub_eq_zero.mp (congrFun hBu j)
  · exact sub_eq_zero.mp (congrFun hw m)

/-- Schur-augmented Craig–Bampton block matrix `cbBlock` is positive definite whenever `Cport.PosDef` and `0 < cScale`. -/
theorem cb_schur_augmented_spd_proof {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    (cbBlock Cport Cpc cScale).PosDef := by
  unfold cbBlock
  have hD : (cScale • (1 : Matrix M M ℝ)).PosDef := Matrix.PosDef.one.smul hcScale
  let _ : Invertible (cScale • (1 : Matrix M M ℝ)) := hD.isUnit.invertible
  let _ : Invertible cScale := invertibleOfNonzero hcScale.ne'
  have hDinv : (cScale • (1 : Matrix M M ℝ))⁻¹ = (1 / cScale) • (1 : Matrix M M ℝ) := by
    rw [Matrix.inv_smul _ _ (by simp), inv_one, one_div, invOf_eq_inv]
  have hschur :
      (Cport + (1 / cScale) • (Cpc * Cpcᵀ)) -
        Cpc * (cScale • (1 : Matrix M M ℝ))⁻¹ * Cpcᴴ = Cport := by
    rw [hDinv, Matrix.conjTranspose_eq_transpose_of_trivial]
    simp [Matrix.mul_smul, Matrix.smul_mul]
  have hsemidef :
      (fromBlocks (Cport + (1 / cScale) • (Cpc * Cpcᵀ)) Cpc Cpcᵀ
        (cScale • (1 : Matrix M M ℝ))).PosSemidef := by
    have hct : Cpcᴴ = Cpcᵀ := Matrix.conjTranspose_eq_transpose_of_trivial Cpc
    rw [← hct]
    refine (Matrix.PosDef.fromBlocks₂₂ (Cport + (1 / cScale) • (Cpc * Cpcᵀ)) Cpc hD).mpr ?_
    rw [hschur]
    exact hCport.posSemidef
  have hunit :
      IsUnit (fromBlocks (Cport + (1 / cScale) • (Cpc * Cpcᵀ)) Cpc Cpcᵀ
        (cScale • (1 : Matrix M M ℝ))) := by
    rw [Matrix.isUnit_fromBlocks_iff_of_invertible₂₂, invOf_eq_nonsing_inv]
    have hschurT :
        (Cport + (1 / cScale) • (Cpc * Cpcᵀ)) -
          Cpc * (cScale • (1 : Matrix M M ℝ))⁻¹ * Cpcᵀ = Cport := by
      simpa [Matrix.conjTranspose_eq_transpose_of_trivial] using hschur
    rw [hschurT]
    exact hCport.isUnit
  exact hsemidef.posDef_iff_isUnit.mpr hunit

/-- Exact two-sided inverse identity for `cbBlock` and `cbBlockInv`. -/
theorem cb_schur_block_inverse_exact_proof {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    cbBlock Cport Cpc cScale * cbBlockInv Cport Cpc cScale = 1 ∧
      cbBlockInv Cport Cpc cScale * cbBlock Cport Cpc cScale = 1 := by
  have hdet : IsUnit Cport.det := (Matrix.isUnit_iff_isUnit_det Cport).mp hCport.isUnit
  have hcne : cScale ≠ 0 := hcScale.ne'
  have hmul : Cport * Cport⁻¹ = 1 := Matrix.mul_nonsing_inv Cport hdet
  have hmul' : Cport⁻¹ * Cport = 1 := Matrix.nonsing_inv_mul Cport hdet
  have hL1 : ∀ {k : Type} (X : Matrix J k ℝ), Cport * (Cport⁻¹ * X) = X := fun X => by
    rw [← Matrix.mul_assoc, hmul, Matrix.one_mul]
  have hR1 : ∀ {k : Type} (X : Matrix k J ℝ), X * Cport⁻¹ * Cport = X := fun X => by
    rw [Matrix.mul_assoc, hmul', Matrix.mul_one]
  have hcc1 : (1 / cScale) * (1 / cScale) = 1 / (cScale * cScale) := by grind
  have hcc2 : cScale * (1 / (cScale * cScale)) = 1 / cScale := by grind
  have hcc3 : (1 / (cScale * cScale)) * cScale = 1 / cScale := by grind
  have hc1 : cScale * (1 / cScale) = 1 := mul_one_div_cancel hcne
  have hc2 : (1 / cScale) * cScale = 1 := one_div_mul_cancel hcne
  unfold cbBlock cbBlockInv
  constructor
  · rw [Matrix.fromBlocks_multiply, ← Matrix.fromBlocks_one]
    congr 1
    · simp only [Matrix.add_mul, Matrix.mul_neg, Matrix.mul_smul, Matrix.smul_mul,
        Matrix.mul_assoc, hmul, add_neg_cancel_right]
    · simp only [Matrix.add_mul, Matrix.mul_add, Matrix.mul_neg, Matrix.mul_smul, Matrix.smul_mul,
        Matrix.mul_one, Matrix.mul_assoc, hL1, smul_add, smul_smul, hcc1]
      module
    · simp only [Matrix.mul_neg, Matrix.mul_smul, Matrix.smul_mul, Matrix.one_mul, smul_smul,
        hc2, one_smul, add_neg_cancel]
    · simp only [Matrix.mul_add, Matrix.mul_neg, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one,
        Matrix.one_mul, Matrix.mul_assoc, smul_smul, hc2, hcc3, one_smul]
      module
  · rw [Matrix.fromBlocks_multiply, ← Matrix.fromBlocks_one]
    congr 1
    · simp only [Matrix.mul_add, Matrix.neg_mul, Matrix.mul_smul, Matrix.smul_mul,
        Matrix.mul_assoc, hmul', add_neg_cancel_right]
    · simp only [Matrix.mul_smul, Matrix.mul_one, smul_neg, smul_smul, hc1, one_smul,
        add_neg_cancel]
    · simp only [Matrix.add_mul, Matrix.mul_add, Matrix.neg_mul, Matrix.mul_smul, Matrix.smul_mul,
        Matrix.one_mul, hR1, Matrix.mul_assoc, smul_neg, smul_smul, hcc1]
      module
    · simp only [Matrix.neg_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one,
        Matrix.mul_assoc, smul_add, smul_smul, hc1, hcc2, one_smul]
      module

/-- Top-left block of `(cbBlock Cport Cpc cScale)⁻¹` recovers `Cport⁻¹` exactly. -/
theorem cb_schur_complement_recovers_c_port_proof {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    (cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ = Cport⁻¹ := by
  have hinv := (cb_schur_block_inverse_exact_proof Cport Cpc cScale hCport hcScale).1
  rw [Matrix.inv_eq_right_inv hinv]
  rfl

end NyxMath.Proofs.CraigBampton
