-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.PragerSynge

/-!
# Track C3 Comparator Challenge (`NyxMathChallenge.PragerSynge`)

Imports ONLY `NyxMath.Specs.PragerSynge` and restates all 7 target theorems with `:= by sorry`.
-/

open NyxMath.Specs.PragerSynge

namespace NyxMath.Theorems

theorem prager_synge_hypercircle
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (u_ex u_h u_tilde : H)
    (h : inner ℝ (u_h - u_ex) (u_tilde - u_ex) = 0) :
    ‖u_h - u_ex‖ ^ 2 + ‖u_tilde - u_ex‖ ^ 2 = ‖u_h - u_tilde‖ ^ 2 ∧
      ‖u_ex - (1 / 2 : ℝ) • (u_h + u_tilde)‖ ^ 2 = (1 / 4 : ℝ) * ‖u_h - u_tilde‖ ^ 2 := by
  sorry

theorem primal_capacitance_loewner_upper
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h : Fin n → H)
    (h_prim : PrimalOrthogonal D_ex D_h) :
    loewnerLe (cExact D_ex) (cUpper D_h) := by
  sorry

theorem dual_capacitance_loewner_lower
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) (W_plus : Matrix (Fin n) (Fin n) ℝ)
    (h_prim : PrimalOrthogonal D_ex D_h)
    (h_ps : PragerSyngeOrthogonal D_ex D_h D_tilde)
    (h_w : IsSpectralSubInverse (wFlux D_tilde) W_plus) :
    (cLower (qPairing D_h D_tilde) W_plus).PosSemidef ∧
      loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex) := by
  sorry

theorem capacitance_sandwich_loewner
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) (W_plus : Matrix (Fin n) (Fin n) ℝ)
    (h_prim : PrimalOrthogonal D_ex D_h)
    (h_ps : PragerSyngeOrthogonal D_ex D_h D_tilde)
    (h_w : IsSpectralSubInverse (wFlux D_tilde) W_plus) :
    loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex) ∧
      loewnerLe (cExact D_ex) (cUpper D_h) := by
  sorry

theorem capacitance_midpoint_entrywise_error_bound
    {n : ℕ} (C_low C_exact C_up : Matrix (Fin n) (Fin n) ℝ)
    (h_low : loewnerLe C_low C_exact)
    (h_up : loewnerLe C_exact C_up) :
    ∀ i j : Fin n, |cMid C_up C_low i j - C_exact i j| ≤ cErrorBound C_up C_low i j := by
  sorry

end NyxMath.Theorems

namespace NyxMath.Tests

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
  sorry

theorem prager_synge_orthogonality_mutation_disproof :
    ¬ (∀ {n : ℕ} (D_ex D_h D_tilde : Fin n → ℝ) (W_plus : Matrix (Fin n) (Fin n) ℝ),
      PrimalOrthogonal D_ex D_h →
      IsSpectralSubInverse (wFlux D_tilde) W_plus →
      loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex)) := by
  sorry

end NyxMath.Tests
