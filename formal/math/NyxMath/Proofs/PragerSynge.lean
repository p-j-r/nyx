-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.PragerSynge

/-!
# Track C3 Proofs: Prager–Synge Hypercircle & Loewner Capacitance Bounds (`NyxMath.Proofs.PragerSynge`)

Internal proof module for `NyxMath.Theorems.PragerSynge`.
-/

namespace NyxMath.Proofs.PragerSynge

open Matrix NyxMath.Specs.PragerSynge

private lemma gramMatrix_isHermitian
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (f : Fin n → H) :
    (gramMatrix f f).IsHermitian := by
  ext i j
  simp [gramMatrix, real_inner_comm]

private lemma gramMatrix_dotProduct_mulVec
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (f g : Fin n → H) (u v : Fin n → ℝ) :
    u ⬝ᵥ ((gramMatrix f g) *ᵥ v) =
      inner ℝ (∑ i : Fin n, u i • f i) (∑ j : Fin n, v j • g j) := by
  rw [sum_inner]
  simp only [dotProduct, mulVec, gramMatrix, Matrix.of_apply, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [inner_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [real_inner_smul_left, real_inner_smul_right]
  ring

private lemma gramMatrix_self_dotProduct_mulVec
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (f : Fin n → H) (c : Fin n → ℝ) :
    c ⬝ᵥ ((gramMatrix f f) *ᵥ c) = ‖∑ i : Fin n, c i • f i‖ ^ 2 := by
  rw [gramMatrix_dotProduct_mulVec, real_inner_self_eq_norm_sq]

private lemma inner_orth_sub_sq
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (a b : H) (hab : inner ℝ a b = 0) :
    ‖a - b‖ ^ 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 := by
  have hba : inner ℝ b a = 0 := by rw [real_inner_comm, hab]
  rw [← real_inner_self_eq_norm_sq]
  simp only [inner_sub_left, inner_sub_right]
  rw [hab, hba, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
  ring

private lemma inner_orth_add_sq
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (a b : H) (hab : inner ℝ a b = 0) :
    ‖a + b‖ ^ 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 := by
  have hba : inner ℝ b a = 0 := by rw [real_inner_comm, hab]
  rw [← real_inner_self_eq_norm_sq]
  simp only [inner_add_left, inner_add_right]
  rw [hab, hba, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
  ring

/-- Proof of the Prager–Synge hypercircle Pythagoras and midpoint identity. -/
theorem prager_synge_hypercircle_proof
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (u_ex u_h u_tilde : H)
    (h : inner ℝ (u_h - u_ex) (u_tilde - u_ex) = 0) :
    ‖u_h - u_ex‖ ^ 2 + ‖u_tilde - u_ex‖ ^ 2 = ‖u_h - u_tilde‖ ^ 2 ∧
      ‖u_ex - (1 / 2 : ℝ) • (u_h + u_tilde)‖ ^ 2 = (1 / 4 : ℝ) * ‖u_h - u_tilde‖ ^ 2 := by
  have hpyth : ‖u_h - u_ex‖ ^ 2 + ‖u_tilde - u_ex‖ ^ 2 = ‖u_h - u_tilde‖ ^ 2 := by
    have hsub : u_h - u_tilde = (u_h - u_ex) - (u_tilde - u_ex) := by abel
    rw [hsub, inner_orth_sub_sq _ _ h]
  refine ⟨hpyth, ?_⟩
  have hmid : u_ex - (1 / 2 : ℝ) • (u_h + u_tilde) =
      (-(1 / 2 : ℝ)) • ((u_h - u_ex) + (u_tilde - u_ex)) := by
    module
  rw [hmid, norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, inner_orth_add_sq _ _ h, hpyth]
  norm_num

/-- Proof of the primal Loewner upper capacitance bound `C_exact ⪯ C_up`. -/
theorem primal_capacitance_loewner_upper_proof
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h : Fin n → H)
    (h_prim : PrimalOrthogonal D_ex D_h) :
    loewnerLe (cExact D_ex) (cUpper D_h) := by
  rw [loewnerLe, Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨(gramMatrix_isHermitian D_h).sub (gramMatrix_isHermitian D_ex), fun c => ?_⟩
  simp only [star_trivial, sub_mulVec, dotProduct_sub]
  change 0 ≤ c ⬝ᵥ (cUpper D_h) *ᵥ c - c ⬝ᵥ (cExact D_ex) *ᵥ c
  rw [cUpper, cExact, gramMatrix_self_dotProduct_mulVec, gramMatrix_self_dotProduct_mulVec]
  set x_ex : H := ∑ i : Fin n, c i • D_ex i
  set x_h : H := ∑ i : Fin n, c i • D_h i
  have horth : inner ℝ x_ex (x_h - x_ex) = 0 := by
    have hdiff : x_h - x_ex = ∑ i : Fin n, c i • (D_h i - D_ex i) := by
      simp only [x_h, x_ex, ← Finset.sum_sub_distrib, smul_sub]
    rw [real_inner_comm, hdiff, sum_inner]
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [real_inner_smul_left, inner_sum]
    have hzero : (∑ j : Fin n, inner ℝ (D_h i - D_ex i) (c j • D_ex j)) = 0 := by
      refine Finset.sum_eq_zero fun j _ => ?_
      rw [real_inner_smul_right, h_prim i j, mul_zero]
    rw [hzero, mul_zero]
  have hpyth : ‖x_h‖ ^ 2 = ‖x_ex‖ ^ 2 + ‖x_h - x_ex‖ ^ 2 := by
    have hdecomp : x_h = x_ex + (x_h - x_ex) := by abel
    conv_lhs => rw [hdecomp]
    exact inner_orth_add_sq x_ex (x_h - x_ex) horth
  rw [hpyth]
  linarith [sq_nonneg ‖x_h - x_ex‖]

/-- Proof of PSD property and Loewner lower bound `C_low ⪯ C_exact`. -/
theorem dual_capacitance_loewner_lower_proof
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) (W_plus : Matrix (Fin n) (Fin n) ℝ)
    (h_prim : PrimalOrthogonal D_ex D_h)
    (h_ps : PragerSyngeOrthogonal D_ex D_h D_tilde)
    (h_w : IsSpectralSubInverse (wFlux D_tilde) W_plus) :
    (cLower (qPairing D_h D_tilde) W_plus).PosSemidef ∧
      loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex) := by
  have hcLow : (cLower (qPairing D_h D_tilde) W_plus).PosSemidef := by
    rw [cLower]
    simpa [Matrix.conjTranspose_eq_transpose_of_trivial] using
      h_w.1.mul_mul_conjTranspose_same (qPairing D_h D_tilde)
  refine ⟨hcLow, ?_⟩
  rw [loewnerLe, Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨(gramMatrix_isHermitian D_ex).sub hcLow.isHermitian, fun c => ?_⟩
  simp only [star_trivial, sub_mulVec, dotProduct_sub]
  change 0 ≤ c ⬝ᵥ (cExact D_ex) *ᵥ c - c ⬝ᵥ (cLower (qPairing D_h D_tilde) W_plus) *ᵥ c
  let Q := qPairing D_h D_tilde
  let q := Qᵀ *ᵥ c
  let d := W_plus *ᵥ q
  let x_ex : H := ∑ i : Fin n, c i • D_ex i
  let y_tilde : H := ∑ j : Fin n, d j • D_tilde j
  have hQ : Q = gramMatrix D_ex D_tilde := by
    ext i j
    simp only [Q, qPairing, gramMatrix, Matrix.of_apply]
    have h1 : inner ℝ (D_h i - D_ex i) (D_tilde j) = 0 := by
      have hdecomp : D_tilde j = (D_tilde j - D_ex j) + D_ex j := by abel
      rw [hdecomp, inner_add_right, h_ps i j, h_prim i j, add_zero]
    rw [inner_sub_left] at h1
    linarith
  have hCex : c ⬝ᵥ (cExact D_ex) *ᵥ c = ‖x_ex‖ ^ 2 := by
    rw [cExact, gramMatrix_self_dotProduct_mulVec]
  have hvecMulQ : c ᵥ* Q = q := (mulVec_transpose Q c).symm
  have hClow : c ⬝ᵥ (cLower Q W_plus) *ᵥ c = q ⬝ᵥ d := by
    rw [cLower, mul_assoc, ← mulVec_mulVec, dotProduct_mulVec, hvecMulQ, ← mulVec_mulVec]
  have hinner : inner ℝ x_ex y_tilde = q ⬝ᵥ d := by
    rw [← gramMatrix_dotProduct_mulVec D_ex D_tilde c d, ← hQ, dotProduct_mulVec, hvecMulQ]
  have hW_symm : W_plusᵀ = W_plus := by
    simpa [Matrix.conjTranspose_eq_transpose_of_trivial] using h_w.1.isHermitian.eq
  have hy_norm : ‖y_tilde‖ ^ 2 = q ⬝ᵥ ((W_plus * wFlux D_tilde * W_plus) *ᵥ q) := by
    rw [← gramMatrix_self_dotProduct_mulVec D_tilde d]
    change d ⬝ᵥ (wFlux D_tilde) *ᵥ d = q ⬝ᵥ ((W_plus * wFlux D_tilde * W_plus) *ᵥ q)
    symm
    rw [mul_assoc, ← mulVec_mulVec, dotProduct_mulVec, ← mulVec_transpose, hW_symm, ← mulVec_mulVec]
  have hsubinv : ‖y_tilde‖ ^ 2 ≤ q ⬝ᵥ d := by
    have hpsd := (Matrix.posSemidef_iff_dotProduct_mulVec.mp h_w.2).2 q
    simp only [star_trivial, sub_mulVec, dotProduct_sub] at hpsd
    rw [hy_norm]
    change 0 ≤ q ⬝ᵥ d - q ⬝ᵥ ((W_plus * wFlux D_tilde * W_plus) *ᵥ q) at hpsd
    linarith
  have hsq : ‖x_ex - y_tilde‖ ^ 2 = ‖x_ex‖ ^ 2 - 2 * inner ℝ x_ex y_tilde + ‖y_tilde‖ ^ 2 := by
    rw [← real_inner_self_eq_norm_sq]
    simp only [inner_sub_left, inner_sub_right]
    rw [real_inner_comm x_ex y_tilde, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
    ring
  rw [hCex, hClow]
  have h0 : 0 ≤ ‖x_ex - y_tilde‖ ^ 2 := sq_nonneg _
  linarith [hsq, hinner, hsubinv]

/-- Proof of the two-sided Loewner capacitance sandwich `C_low ⪯ C_exact ⪯ C_up`. -/
theorem capacitance_sandwich_loewner_proof
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) (W_plus : Matrix (Fin n) (Fin n) ℝ)
    (h_prim : PrimalOrthogonal D_ex D_h)
    (h_ps : PragerSyngeOrthogonal D_ex D_h D_tilde)
    (h_w : IsSpectralSubInverse (wFlux D_tilde) W_plus) :
    loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex) ∧
      loewnerLe (cExact D_ex) (cUpper D_h) :=
  ⟨(dual_capacitance_loewner_lower_proof D_ex D_h D_tilde W_plus h_prim h_ps h_w).2,
    primal_capacitance_loewner_upper_proof D_ex D_h h_prim⟩

/-- Proof of the entrywise midpoint error bound `|C_mid_{ij} - C_exact_{ij}| ≤ delta_C_{ij}`. -/
theorem capacitance_midpoint_entrywise_error_bound_proof
    {n : ℕ} (C_low C_exact C_up : Matrix (Fin n) (Fin n) ℝ)
    (h_low : loewnerLe C_low C_exact)
    (h_up : loewnerLe C_exact C_up) :
    ∀ i j : Fin n, |cMid C_up C_low i j - C_exact i j| ≤ cErrorBound C_up C_low i j := by
  intro i j
  set A : Matrix (Fin n) (Fin n) ℝ := C_exact - C_low
  set B : Matrix (Fin n) (Fin n) ℝ := C_up - C_exact
  have hA : A.PosSemidef := h_low
  have hB : B.PosSemidef := h_up
  have hA_symm : ∀ a b : Fin n, A a b = A b a := fun a b => by
    simpa using hA.isHermitian.apply b a
  have hB_symm : ∀ a b : Fin n, B a b = B b a := fun a b => by
    simpa using hB.isHermitian.apply b a
  have hquad (M : Matrix (Fin n) (Fin n) ℝ) (hM : M.PosSemidef)
      (hMsymm : ∀ a b : Fin n, M a b = M b a) (t : ℝ) :
      0 ≤ M i i + 2 * t * M i j + t ^ 2 * M j j := by
    let v : Fin n → ℝ := Pi.single i 1 + t • Pi.single j 1
    have hv := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hM).2 v
    simp only [star_trivial] at hv
    have hdot (w : Fin n → ℝ) : v ⬝ᵥ w = w i + t * w j := by
      simp only [v, dotProduct, Pi.add_apply, Pi.smul_apply, smul_eq_mul, add_mul,
        Finset.sum_add_distrib, Pi.single_apply, ite_mul, one_mul, zero_mul,
        Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, mul_ite, mul_zero]
      ring
    have hmul (r : Fin n) : (M *ᵥ v) r = M r i + t * M r j := by
      simp only [v, mulVec, dotProduct, Pi.add_apply, Pi.smul_apply, smul_eq_mul, mul_add,
        Finset.sum_add_distrib, Pi.single_apply, mul_ite, mul_one, mul_zero,
        Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
      ring
    rw [hdot, hmul i, hmul j, hMsymm j i] at hv
    linarith
  have hpoly : ∀ t : ℝ, 0 ≤ (A j j + B j j) * t ^ 2 - 2 * (B i j - A i j) * t + (A i i + B i i) := by
    intro t
    have h1 := hquad A hA hA_symm t
    have h2 := hquad B hB hB_symm (-t)
    linarith
  have ha_nonneg : 0 ≤ A j j + B j j := add_nonneg hA.diag_nonneg hB.diag_nonneg
  set a : ℝ := A j j + B j j
  set d : ℝ := B i j - A i j
  set c0 : ℝ := A i i + B i i
  have hsq_le : d ^ 2 ≤ c0 * a := by
    by_cases ha : a = 0
    · have hd0 : d = 0 := by
        by_contra hne
        have ht := hpoly ((c0 + 1) / (2 * d))
        have hcalc : a * ((c0 + 1) / (2 * d)) ^ 2 - 2 * d * ((c0 + 1) / (2 * d)) + c0 = -1 := by
          rw [ha]
          field_simp [hne]
          ring
        linarith
      rw [hd0, ha]
      norm_num
    · have ha_pos : 0 < a := lt_of_le_of_ne ha_nonneg (Ne.symm ha)
      have ht := hpoly (d / a)
      have hcalc : a * (d / a) ^ 2 - 2 * d * (d / a) + c0 = c0 - d ^ 2 / a := by
        field_simp [ne_of_gt ha_pos]
        ring
      rw [hcalc] at ht
      have hm := mul_le_mul_of_nonneg_right (by linarith : d ^ 2 / a ≤ c0) ha_nonneg
      rw [div_mul_cancel₀ _ (ne_of_gt ha_pos)] at hm
      exact hm
  have hsqrt : |d| ≤ Real.sqrt (c0 * a) := by
    apply Real.le_sqrt_of_sq_le
    rw [sq_abs]
    exact hsq_le
  have hmid : cMid C_up C_low i j - C_exact i j = (1 / 2 : ℝ) * d := by
    simp only [cMid, Matrix.smul_apply, Matrix.add_apply, smul_eq_mul, d, A, B, Matrix.sub_apply]
    ring
  have herr : cErrorBound C_up C_low i j = (1 / 2 : ℝ) * Real.sqrt (c0 * a) := by
    simp only [cErrorBound, c0, a, A, B, Matrix.sub_apply]
    ring_nf
  rw [hmid, herr, abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2)]
  exact mul_le_mul_of_nonneg_left hsqrt (by norm_num)

end NyxMath.Proofs.PragerSynge
