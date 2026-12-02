-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Redheffer
import NyxMath.Theorems.Redheffer

/-!
# Track C2 Non-Vacuity Witness (`NyxMath.Tests.RedhefferNonVacuity`)

Explicit `Fin 1` lossless Fabry-Pérot mirror pair `A, B` witnessing joint satisfiability of
`Admissible`, `IsUnitary`, `redhefferStar` unitarity, and `redhefferPowBinary = redhefferPowLinear`.
-/

open NyxMath.Specs.Redheffer
open NyxMath.Theorems
open Matrix

namespace NyxMath.Tests

private noncomputable def fpMirror (r t : ℝ) : ScatterBlock (Fin 1) (Fin 1) where
  s11 := Matrix.of fun _ _ => (r : ℂ)
  s12 := Matrix.of fun _ _ => (t : ℂ) * Complex.I
  s21 := Matrix.of fun _ _ => (t : ℂ) * Complex.I
  s22 := Matrix.of fun _ _ => (r : ℂ)

private lemma fpMirror_isUnitary (r t : ℝ) (h : r ^ 2 + t ^ 2 = 1) :
    (fpMirror r t).IsUnitary := by
  have hc : (r : ℂ) ^ 2 + (t : ℂ) ^ 2 = 1 := by exact_mod_cast h
  have hleft : (fpMirror r t).toMatrixᴴ * (fpMirror r t).toMatrix = 1 := by
    ext (i | i) (j | j) <;> fin_cases i <;> fin_cases j <;>
      simp [fpMirror, ScatterBlock.toMatrix, Matrix.fromBlocks_conjTranspose, Matrix.mul_apply]
    · ring_nf
      simp only [Complex.I_sq]
      linear_combination hc
    · ring
    · ring
    · ring_nf
      simp only [Complex.I_sq]
      linear_combination hc
  exact ⟨hleft, mul_eq_one_comm.mp hleft⟩

private lemma fin1_admissible_of_normSq_lt_one
    (X Y : ScatterBlock (Fin 1) (Fin 1))
    (hX : Complex.normSq (X.s22 0 0) < 1)
    (hY : Complex.normSq (Y.s11 0 0) < 1) :
    X.Admissible Y := by
  have hmul_lt : Complex.normSq (X.s22 0 0 * Y.s11 0 0) < 1 := by
    rw [map_mul]
    nlinarith [Complex.normSq_nonneg (X.s22 0 0), Complex.normSq_nonneg (Y.s11 0 0)]
  have hne1 : 1 - X.s22 0 0 * Y.s11 0 0 ≠ 0 := by
    intro heq
    have hprod : X.s22 0 0 * Y.s11 0 0 = 1 := (sub_eq_zero.mp heq).symm
    rw [hprod, Complex.normSq_one] at hmul_lt
    exact lt_irrefl 1 hmul_lt
  have hne2 : 1 - Y.s11 0 0 * X.s22 0 0 ≠ 0 := by
    rw [mul_comm]
    exact hne1
  constructor
  · rw [Matrix.isUnit_iff_isUnit_det, Matrix.det_fin_one]
    have hval : (1 - X.s22 * Y.s11) 0 0 = 1 - X.s22 0 0 * Y.s11 0 0 := by
      simp [Matrix.mul_apply]
    rw [hval]
    exact isUnit_iff_ne_zero.mpr hne1
  · rw [Matrix.isUnit_iff_isUnit_det, Matrix.det_fin_one]
    have hval : (1 - Y.s11 * X.s22) 0 0 = 1 - Y.s11 0 0 * X.s22 0 0 := by
      simp [Matrix.mul_apply]
    rw [hval]
    exact isUnit_iff_ne_zero.mpr hne2

private lemma fin1_unitary_normSq_sum
    (U : ScatterBlock (Fin 1) (Fin 1)) (hU : U.IsUnitary) :
    Complex.normSq (U.s11 0 0) + Complex.normSq (U.s12 0 0) = 1 ∧
    Complex.normSq (U.s12 0 0) + Complex.normSq (U.s22 0 0) = 1 := by
  have h1 := congr_arg (fun M : Matrix (Fin 1 ⊕ Fin 1) (Fin 1 ⊕ Fin 1) ℂ =>
    (M (Sum.inl 0) (Sum.inl 0)).re) hU.2
  have h2 := congr_arg (fun M : Matrix (Fin 1 ⊕ Fin 1) (Fin 1 ⊕ Fin 1) ℂ =>
    (M (Sum.inr 0) (Sum.inr 0)).re) hU.1
  dsimp only [ScatterBlock.toMatrix] at h1 h2
  rw [Matrix.fromBlocks_conjTranspose, Matrix.fromBlocks_multiply] at h1 h2
  simp only [Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₂₂, Matrix.add_apply,
    Matrix.mul_apply, Matrix.conjTranspose_apply, Finset.univ_unique, Fin.default_eq_zero,
    Finset.sum_singleton, Matrix.one_apply_eq, Complex.one_re, Complex.add_re] at h1 h2
  have hc (z : ℂ) : (z * star z).re = Complex.normSq z := by
    rw [Complex.star_def, Complex.mul_conj, Complex.ofReal_re]
  have hc' (z : ℂ) : (star z * z).re = Complex.normSq z := by
    rw [Complex.star_def, mul_comm, Complex.mul_conj, Complex.ofReal_re]
  rw [hc, hc] at h1
  rw [hc', hc'] at h2
  exact ⟨h1, h2⟩

private lemma fin1_star_sub_unitary
    (X Y : ScatterBlock (Fin 1) (Fin 1))
    (hX : X.IsUnitary) (hY : Y.IsUnitary)
    (hX22 : Complex.normSq (X.s22 0 0) < 1)
    (hY11 : Complex.normSq (Y.s11 0 0) < 1) :
    (redhefferStar X Y).IsUnitary ∧
    Complex.normSq ((redhefferStar X Y).s11 0 0) < 1 ∧
    Complex.normSq ((redhefferStar X Y).s22 0 0) < 1 := by
  have hadm := fin1_admissible_of_normSq_lt_one X Y hX22 hY11
  have hU := redheffer_star_preserves_unitarity X Y hadm hX hY
  have hXsum := fin1_unitary_normSq_sum X hX
  have hYsum := fin1_unitary_normSq_sum Y hY
  have hX12_ne : X.s12 0 0 ≠ 0 := by
    intro h0
    rw [h0, Complex.normSq_zero, zero_add] at hXsum
    linarith [hXsum.2, hX22]
  have hY12_ne : Y.s12 0 0 ≠ 0 := by
    intro h0
    rw [h0, Complex.normSq_zero, add_zero] at hYsum
    linarith [hYsum.1, hY11]
  have hdet2 : IsUnit (1 - Y.s11 * X.s22).det := (Matrix.isUnit_iff_isUnit_det _).mp hadm.2
  have hinv_mul : ((1 - Y.s11 * X.s22) * (1 - Y.s11 * X.s22)⁻¹) 0 0 = 1 := by
    rw [Matrix.mul_nonsing_inv _ hdet2, Matrix.one_apply_eq]
  have hd2_ne : (1 - Y.s11 * X.s22)⁻¹ 0 0 ≠ 0 := by
    intro h0
    rw [Matrix.mul_apply, Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, h0,
      mul_zero] at hinv_mul
    exact one_ne_zero hinv_mul.symm
  have hs12_ne : (redhefferStar X Y).s12 0 0 ≠ 0 := by
    have hval : (redhefferStar X Y).s12 0 0 =
        X.s12 0 0 * (1 - Y.s11 * X.s22)⁻¹ 0 0 * Y.s12 0 0 := by
      simp [redhefferStar, Matrix.mul_apply]
    rw [hval]
    exact mul_ne_zero (mul_ne_zero hX12_ne hd2_ne) hY12_ne
  have hs12_pos : 0 < Complex.normSq ((redhefferStar X Y).s12 0 0) :=
    Complex.normSq_pos.mpr hs12_ne
  have hUsum := fin1_unitary_normSq_sum (redhefferStar X Y) hU
  exact ⟨hU, by linarith [hUsum.1], by linarith [hUsum.2]⟩

theorem redheffer_non_vacuity :
    ∃ (A B : ScatterBlock (Fin 1) (Fin 1)),
      A.Admissible B ∧
      A.IsUnitary ∧
      B.IsUnitary ∧
      (redhefferStar A B).IsUnitary ∧
      redhefferPowBinary A 5 none = some (redhefferPowLinear A 5) := by
  let A := fpMirror (3 / 5) (4 / 5)
  let B := fpMirror (5 / 13) (12 / 13)
  have hA : A.IsUnitary := fpMirror_isUnitary (3 / 5) (4 / 5) (by norm_num)
  have hB : B.IsUnitary := fpMirror_isUnitary (5 / 13) (12 / 13) (by norm_num)
  have hA11 : Complex.normSq (A.s11 0 0) < 1 := by
    simp only [A, fpMirror, Matrix.of_apply, Complex.normSq_ofReal]
    norm_num
  have hA22 : Complex.normSq (A.s22 0 0) < 1 := hA11
  have hB11 : Complex.normSq (B.s11 0 0) < 1 := by
    simp only [B, fpMirror, Matrix.of_apply, Complex.normSq_ofReal]
    norm_num
  have hadm : A.Admissible B := fin1_admissible_of_normSq_lt_one A B hA22 hB11
  have hstar : (redhefferStar A B).IsUnitary :=
    redheffer_star_preserves_unitarity A B hadm hA hB
  have hpow_step : ∀ k : ℕ, 1 ≤ k →
      (redhefferPowLinear A k).IsUnitary ∧
      Complex.normSq ((redhefferPowLinear A k).s11 0 0) < 1 ∧
      Complex.normSq ((redhefferPowLinear A k).s22 0 0) < 1 := by
    intro k hk
    induction k, hk using Nat.le_induction with
    | base =>
      simpa [redhefferPowLinear] using ⟨hA, hA11, hA22⟩
    | succ k hk ih =>
      obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
      change (redhefferStar (redhefferPowLinear A (k' + 1)) A).IsUnitary ∧
        Complex.normSq ((redhefferStar (redhefferPowLinear A (k' + 1)) A).s11 0 0) < 1 ∧
        Complex.normSq ((redhefferStar (redhefferPowLinear A (k' + 1)) A).s22 0 0) < 1
      exact fin1_star_sub_unitary (redhefferPowLinear A (k' + 1)) A ih.1 hA ih.2.2 hA11
  have hpowA : PowerAdmissible A := by
    intro i j hi hj
    exact fin1_admissible_of_normSq_lt_one _ _ (hpow_step i hi).2.2 (hpow_step j hj).2.1
  exact ⟨A, B, hadm, hA, hB, hstar, redheffer_pow_binary_eq_linear A 5 (by decide) hpowA⟩

end NyxMath.Tests
