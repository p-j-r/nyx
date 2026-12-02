-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Cayley

/-!
# Track C4a Proofs: Cayley Transform `Z → S` (`NyxMath.Proofs.Cayley`)

Internal proof implementations for `NyxMath.Theorems.Cayley` (`std3` axioms only).
-/

namespace NyxMath.Proofs.Cayley

open NyxMath.Specs.Cayley Matrix
open scoped ComplexOrder

private lemma diagInvSqrt_conjTranspose {n : Type} [DecidableEq n] (z0 : n → ℝ) :
    (diagInvSqrt z0)ᴴ = diagInvSqrt z0 := by
  ext i j
  by_cases hij : i = j
  · subst hij
    simp [diagInvSqrt]
  · simp [diagInvSqrt, hij, Ne.symm hij]

private lemma diagInvSqrt_transpose {n : Type} [DecidableEq n] (z0 : n → ℝ) :
    (diagInvSqrt z0)ᵀ = diagInvSqrt z0 := by
  simp [diagInvSqrt]

private lemma normalizeImpedance_add_conjTranspose {n : Type} [Fintype n] [DecidableEq n]
    (Z : Matrix n n ℂ) (z0 : n → ℝ) :
    normalizeImpedance Z z0 + (normalizeImpedance Z z0)ᴴ =
      (diagInvSqrt z0)ᴴ * (Z + Zᴴ) * diagInvSqrt z0 := by
  unfold normalizeImpedance
  rw [conjTranspose_mul, conjTranspose_mul, diagInvSqrt_conjTranspose]
  noncomm_ring

private lemma normalizeImpedance_isPassiveZ {n : Type} [Fintype n] [DecidableEq n]
    (Z : Matrix n n ℂ) (z0 : n → ℝ) (hP : IsPassiveZ Z) :
    IsPassiveZ (normalizeImpedance Z z0) := by
  unfold IsPassiveZ
  rw [normalizeImpedance_add_conjTranspose]
  exact hP.conjTranspose_mul_mul_same (diagInvSqrt z0)

theorem cayley_zn_plus_one_invertible_of_passive_proof
    {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ)
    (_hz0 : ∀ i, 0 < z0 i) (hP : IsPassiveZ Z) :
    IsUnit (normalizeImpedance Z z0 + 1) := by
  let Zn := normalizeImpedance Z z0
  have hPn : IsPassiveZ Zn := normalizeImpedance_isPassiveZ Z z0 hP
  refine Matrix.mulVec_injective_iff_isUnit.mp ?_
  intro u w huw
  have hv0 : (Zn + 1) *ᵥ (u - w) = 0 := by
    rw [Matrix.mulVec_sub, huw, sub_self]
  set v : n → ℂ := u - w
  have hZv : Zn *ᵥ v = -v := by
    have hadd : Zn *ᵥ v + v = 0 := by
      simpa [Matrix.add_mulVec, Matrix.one_mulVec] using hv0
    exact eq_neg_of_add_eq_zero_left hadd
  have hnonneg : 0 ≤ star v ⬝ᵥ ((Zn + Znᴴ) *ᵥ v) :=
    hPn.dotProduct_mulVec_nonneg v
  have hquad : star v ⬝ᵥ ((Zn + Znᴴ) *ᵥ v) = -(star v ⬝ᵥ v) + -(star v ⬝ᵥ v) := by
    rw [Matrix.add_mulVec, dotProduct_add]
    have h1 : star v ⬝ᵥ (Zn *ᵥ v) = -(star v ⬝ᵥ v) := by
      rw [hZv, dotProduct_neg]
    have h2 : star v ⬝ᵥ (Znᴴ *ᵥ v) = -(star v ⬝ᵥ v) := by
      rw [dotProduct_mulVec, ← Matrix.star_mulVec, hZv, star_neg, neg_dotProduct]
    rw [h1, h2]
  have hle0 : star v ⬝ᵥ v + star v ⬝ᵥ v ≤ 0 := by
    rw [hquad] at hnonneg
    have hneg : 0 ≤ -(star v ⬝ᵥ v + star v ⬝ᵥ v) := by
      simpa [neg_add] using hnonneg
    exact neg_nonneg.mp hneg
  have hge0 : 0 ≤ star v ⬝ᵥ v + star v ⬝ᵥ v :=
    add_nonneg (dotProduct_star_self_nonneg v) (dotProduct_star_self_nonneg v)
  have hsum0 : star v ⬝ᵥ v + star v ⬝ᵥ v = 0 := le_antisymm hle0 hge0
  have hmul0 : (2 : ℂ) * (star v ⬝ᵥ v) = 0 := by
    simpa [two_mul] using hsum0
  have hdot0 : star v ⬝ᵥ v = 0 :=
    (mul_eq_zero.mp hmul0).resolve_left two_ne_zero
  have hvzero : v = 0 := dotProduct_star_self_eq_zero.mp hdot0
  exact sub_eq_zero.mp hvzero

theorem cayley_commutes_proof
    {n : Type} [Fintype n] [DecidableEq n] (A : Matrix n n ℂ) (hU : IsUnit (A + 1)) :
    (A - 1) * (A + 1)⁻¹ = (A + 1)⁻¹ * (A - 1) := by
  have hdet : IsUnit (A + 1).det := (Matrix.isUnit_iff_isUnit_det _).mp hU
  have hcomm : (A - 1) * (A + 1) = (A + 1) * (A - 1) := by noncomm_ring
  calc
    (A - 1) * (A + 1)⁻¹
        = ((A + 1)⁻¹ * (A + 1)) * (A - 1) * (A + 1)⁻¹ := by
          rw [Matrix.nonsing_inv_mul _ hdet, Matrix.one_mul]
    _ = (A + 1)⁻¹ * ((A + 1) * (A - 1)) * (A + 1)⁻¹ := by
          simp only [Matrix.mul_assoc]
    _ = (A + 1)⁻¹ * ((A - 1) * (A + 1)) * (A + 1)⁻¹ := by rw [hcomm]
    _ = (A + 1)⁻¹ * (A - 1) * ((A + 1) * (A + 1)⁻¹) := by
          simp only [Matrix.mul_assoc]
    _ = (A + 1)⁻¹ * (A - 1) := by
          rw [Matrix.mul_nonsing_inv _ hdet, Matrix.mul_one]

private lemma one_sub_cayley_conjTranspose_mul_self
    {n : Type} [Fintype n] [DecidableEq n] (Zn : Matrix n n ℂ) (hU : IsUnit (Zn + 1)) :
    1 - ((Zn - 1) * (Zn + 1)⁻¹)ᴴ * ((Zn - 1) * (Zn + 1)⁻¹) =
      (2 : ℂ) • (((Zn + 1)⁻¹)ᴴ * (Zn + Znᴴ) * (Zn + 1)⁻¹) := by
  have hdet : IsUnit (Zn + 1).det := (Matrix.isUnit_iff_isUnit_det _).mp hU
  set B : Matrix n n ℂ := (Zn + 1)⁻¹
  have hright : (Zn + 1) * B = 1 := Matrix.mul_nonsing_inv _ hdet
  have hleftH : Bᴴ * (Znᴴ + 1) = 1 := by
    have h1 : ((Zn + 1) * B)ᴴ = 1 := by rw [hright, conjTranspose_one]
    simpa [conjTranspose_mul, conjTranspose_add, conjTranspose_one] using h1
  have hS : (Zn - 1) * B = 1 - (B + B) := by
    calc
      (Zn - 1) * B = ((Zn + 1) - (1 + 1)) * B := by
        congr 1
        noncomm_ring
      _ = (Zn + 1) * B - (B + B) := by noncomm_ring
      _ = 1 - (B + B) := by rw [hright]
  have hSH : ((Zn - 1) * B)ᴴ = 1 - (Bᴴ + Bᴴ) := by
    rw [hS, conjTranspose_sub, conjTranspose_add, conjTranspose_one]
  have hBZnB : Bᴴ * (Zn + Znᴴ) * B = Bᴴ + B - (Bᴴ * B + Bᴴ * B) := by
    calc
      Bᴴ * (Zn + Znᴴ) * B
          = Bᴴ * ((Zn + 1) + (Znᴴ + 1) - (1 + 1)) * B := by
            congr 2
            noncomm_ring
      _ = Bᴴ * ((Zn + 1) * B) + (Bᴴ * (Znᴴ + 1)) * B - (Bᴴ * B + Bᴴ * B) := by
            noncomm_ring
      _ = Bᴴ + B - (Bᴴ * B + Bᴴ * B) := by
            rw [hright, hleftH, Matrix.mul_one, Matrix.one_mul]
  have htwo : (2 : ℂ) • (Bᴴ * (Zn + Znᴴ) * B) =
      (Bᴴ * (Zn + Znᴴ) * B) + (Bᴴ * (Zn + Znᴴ) * B) := by
    rw [show (2 : ℂ) = 1 + 1 by norm_num, add_smul, one_smul]
  rw [hSH, hS, htwo, hBZnB]
  noncomm_ring

theorem cayley_passive_contraction_proof
    {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ)
    (hz0 : ∀ i, 0 < z0 i) (hP : IsPassiveZ Z) :
    IsPassiveS (cayleyTransform Z z0) := by
  unfold IsPassiveS cayleyTransform
  dsimp only
  have hU : IsUnit (normalizeImpedance Z z0 + 1) :=
    cayley_zn_plus_one_invertible_of_passive_proof Z z0 hz0 hP
  have hPn : IsPassiveZ (normalizeImpedance Z z0) :=
    normalizeImpedance_isPassiveZ Z z0 hP
  rw [one_sub_cayley_conjTranspose_mul_self _ hU]
  exact (hPn.conjTranspose_mul_mul_same _).smul (by norm_num)

theorem cayley_lossless_unitary_proof
    {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ)
    (hz0 : ∀ i, 0 < z0 i) (hL : IsLosslessZ Z) :
    IsUnitaryS (cayleyTransform Z z0) := by
  have hZZ : Z + Zᴴ = 0 := by
    rw [hL, add_neg_cancel]
  have hP : IsPassiveZ Z := by
    unfold IsPassiveZ
    rw [hZZ]
    exact Matrix.PosSemidef.zero
  have hU : IsUnit (normalizeImpedance Z z0 + 1) :=
    cayley_zn_plus_one_invertible_of_passive_proof Z z0 hz0 hP
  have hZn : normalizeImpedance Z z0 + (normalizeImpedance Z z0)ᴴ = 0 := by
    rw [normalizeImpedance_add_conjTranspose, hZZ, Matrix.mul_zero, Matrix.zero_mul]
  have hleft : (cayleyTransform Z z0)ᴴ * cayleyTransform Z z0 = 1 := by
    unfold cayleyTransform
    dsimp only
    have hid := one_sub_cayley_conjTranspose_mul_self (normalizeImpedance Z z0) hU
    rw [hZn, Matrix.mul_zero, Matrix.zero_mul, smul_zero, sub_eq_zero] at hid
    exact hid.symm
  exact ⟨hleft, mul_eq_one_comm.mp hleft⟩

theorem cayley_reciprocal_symmetric_proof
    {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ)
    (hz0 : ∀ i, 0 < z0 i) (hP : IsPassiveZ Z) (hT : Zᵀ = Z) :
    (cayleyTransform Z z0)ᵀ = cayleyTransform Z z0 := by
  let Zn := normalizeImpedance Z z0
  have hU : IsUnit (Zn + 1) :=
    cayley_zn_plus_one_invertible_of_passive_proof Z z0 hz0 hP
  have hZnT : Znᵀ = Zn := by
    dsimp [Zn, normalizeImpedance]
    rw [Matrix.transpose_mul, Matrix.transpose_mul, diagInvSqrt_transpose, hT, Matrix.mul_assoc]
  have hinvT : ((Zn + 1)⁻¹)ᵀ = (Zn + 1)⁻¹ := by
    rw [Matrix.transpose_nonsing_inv, transpose_add, transpose_one, hZnT]
  unfold cayleyTransform
  dsimp only
  change ((Zn - 1) * (Zn + 1)⁻¹)ᵀ = (Zn - 1) * (Zn + 1)⁻¹
  rw [Matrix.transpose_mul, hinvT, Matrix.transpose_sub, Matrix.transpose_one, hZnT]
  exact (cayley_commutes_proof Zn hU).symm

end NyxMath.Proofs.Cayley