-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.PragerSynge
import NyxMath.Theorems.PragerSynge

/-!
# Track C3 Non-Vacuity Witness (`NyxMath.Tests.PragerSyngeNonVacuity`)

Concrete multi-terminal (`n = 2`) witness in `EuclideanSpace ℝ (Fin 6)` (the minimal dimension
supporting simultaneous 2D orthogonal primal error, exact flux, and invertible dual flux subspaces)
with `W_plus = (wFlux D_tilde)⁻¹`, `(wFlux D_tilde).det ≠ 0`, and strict positive-definite
Loewner separation `C_low ≺ C_exact ≺ C_up`.
-/

namespace NyxMath.Tests

open Matrix NyxMath.Specs.PragerSynge

theorem prager_synge_non_vacuity :
    ∃ (D_ex D_h D_tilde : Fin 2 → EuclideanSpace ℝ (Fin 6)),
      let W_plus := (wFlux D_tilde)⁻¹
      let C_low := cLower (qPairing D_h D_tilde) W_plus
      let C_exact := cExact D_ex
      let C_up := cUpper D_h
      PrimalOrthogonal D_ex D_h ∧
      PragerSyngeOrthogonal D_ex D_h D_tilde ∧
      IsSpectralSubInverse (wFlux D_tilde) W_plus ∧
      (wFlux D_tilde).det ≠ 0 ∧
      C_low.PosSemidef ∧
      loewnerLe C_low C_exact ∧
      loewnerLe C_exact C_up ∧
      (C_exact - C_low).PosDef ∧
      (C_up - C_exact).PosDef := by
  let e : Fin 6 → EuclideanSpace ℝ (Fin 6) := fun k => WithLp.toLp 2 (Pi.single k 1)
  have he (a b : Fin 6) : inner ℝ (e a) (e b) = if a = b then (1 : ℝ) else 0 := by
    rw [PiLp.inner_apply]
    simp only [e, RCLike.inner_apply, conj_trivial, Pi.single_apply]
    rw [Finset.sum_eq_single a]
    · by_cases hab : a = b <;> simp [hab]
    · intro k _ hka
      by_cases h1 : k = a
      · exact False.elim (hka h1)
      · simp [h1]
    · simp
  let D_ex : Fin 2 → EuclideanSpace ℝ (Fin 6) := fun i => if i = 0 then e 0 + e 2 else e 1 + e 3
  let D_h : Fin 2 → EuclideanSpace ℝ (Fin 6) := fun i => if i = 0 then e 0 + e 2 + e 4 else e 1 + e 3 + e 5
  let D_tilde : Fin 2 → EuclideanSpace ℝ (Fin 6) := fun i => if i = 0 then e 0 else e 1
  have hprim : PrimalOrthogonal D_ex D_h := by
    intro i j
    fin_cases i <;> fin_cases j <;> dsimp [D_ex, D_h] <;>
      simp only [inner_sub_left, inner_add_left, inner_add_right, he] <;> norm_num
  have hps : PragerSyngeOrthogonal D_ex D_h D_tilde := by
    intro i j
    fin_cases i <;> fin_cases j <;> dsimp [D_ex, D_h, D_tilde] <;>
      simp only [inner_sub_left, inner_sub_right, inner_add_left, inner_add_right, he] <;> norm_num
  have hwFlux : wFlux D_tilde = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> dsimp [wFlux, gramMatrix, D_tilde] <;>
      simp only [he, Matrix.one_apply] <;> norm_num
  have hQ : qPairing D_h D_tilde = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> dsimp [qPairing, gramMatrix, D_h, D_tilde] <;>
      simp only [inner_add_left, he, Matrix.one_apply] <;> norm_num
  have hCex : cExact D_ex = (2 : ℝ) • (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
    ext i j
    fin_cases i <;> fin_cases j <;> dsimp [cExact, gramMatrix, D_ex] <;>
      simp only [inner_add_left, inner_add_right, he, Matrix.one_apply] <;> norm_num
  have hCup : cUpper D_h = (3 : ℝ) • (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
    ext i j
    fin_cases i <;> fin_cases j <;> dsimp [cUpper, gramMatrix, D_h] <;>
      simp only [inner_add_left, inner_add_right, he, Matrix.one_apply] <;> norm_num
  have hWplus : (wFlux D_tilde)⁻¹ = (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
    rw [hwFlux, inv_one]
  have hClow : cLower (qPairing D_h D_tilde) (wFlux D_tilde)⁻¹ = 1 := by
    rw [cLower, hQ, hWplus, transpose_one, mul_one, mul_one]
  have hOnePD : (1 : Matrix (Fin 2) (Fin 2) ℝ).PosDef := by
    rw [Matrix.posDef_iff_dotProduct_mulVec]
    refine ⟨Matrix.isHermitian_one, fun x hx => ?_⟩
    simp only [star_trivial, one_mulVec, dotProduct, Fin.sum_univ_two]
    have hne : x 0 ≠ 0 ∨ x 1 ≠ 0 := by
      by_contra h0
      push Not at h0
      apply hx
      ext i
      fin_cases i <;> simp [h0.1, h0.2]
    rcases hne with h0 | h1
    · exact add_pos_of_pos_of_nonneg (mul_self_pos.mpr h0) (mul_self_nonneg (x 1))
    · exact add_pos_of_nonneg_of_pos (mul_self_nonneg (x 0)) (mul_self_pos.mpr h1)
  have hSpec : IsSpectralSubInverse (wFlux D_tilde) (wFlux D_tilde)⁻¹ := by
    rw [hWplus, hwFlux]
    refine ⟨hOnePD.posSemidef, ?_⟩
    rw [loewnerLe, mul_one, mul_one, sub_self]
    exact Matrix.PosSemidef.zero
  have hLow := NyxMath.Theorems.dual_capacitance_loewner_lower
    D_ex D_h D_tilde (wFlux D_tilde)⁻¹ hprim hps hSpec
  have hUp := NyxMath.Theorems.primal_capacitance_loewner_upper D_ex D_h hprim
  refine ⟨D_ex, D_h, D_tilde, hprim, hps, hSpec, ?_, hLow.1, hLow.2, hUp, ?_, ?_⟩
  · rw [hwFlux, det_one]; exact one_ne_zero
  · rw [hCex, hClow, two_smul, add_sub_cancel_right]
    exact hOnePD
  · rw [hCup, hCex, show (3 : ℝ) • (1 : Matrix (Fin 2) (Fin 2) ℝ) - (2 : ℝ) • 1 = 1 by
      rw [← sub_smul]; norm_num]
    exact hOnePD

end NyxMath.Tests
