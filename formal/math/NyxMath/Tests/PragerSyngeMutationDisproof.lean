-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.PragerSynge

/-!
# Track C3 Mutation Disproof (`NyxMath.Tests.PragerSyngeMutationDisproof`)

Disproves the mutated lower-bound conjecture with `PragerSyngeOrthogonal` dropped.
-/

namespace NyxMath.Tests

open Matrix NyxMath.Specs.PragerSynge

theorem prager_synge_orthogonality_mutation_disproof :
    ¬ (∀ {n : ℕ} (D_ex D_h D_tilde : Fin n → ℝ) (W_plus : Matrix (Fin n) (Fin n) ℝ),
      PrimalOrthogonal D_ex D_h →
      IsSpectralSubInverse (wFlux D_tilde) W_plus →
      loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex)) := by
  intro h
  let D_ex : Fin 1 → ℝ := fun _ => 0
  let D_h : Fin 1 → ℝ := fun _ => 1
  let D_tilde : Fin 1 → ℝ := fun _ => 1
  let W_plus : Matrix (Fin 1) (Fin 1) ℝ := 1
  have hprim : PrimalOrthogonal D_ex D_h := by
    intro i j
    simp [D_ex]
  have hwFlux : wFlux D_tilde = 1 := by
    ext i j
    fin_cases i; fin_cases j
    simp [wFlux, gramMatrix, D_tilde]
  have hW_psd : W_plus.PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨Matrix.isHermitian_one, fun c => ?_⟩
    simp only [W_plus, star_trivial, one_mulVec, dotProduct, Finset.univ_unique,
      Fin.default_eq_zero, Finset.sum_singleton]
    exact mul_self_nonneg (c 0)
  have hspec : IsSpectralSubInverse (wFlux D_tilde) W_plus := by
    refine ⟨hW_psd, ?_⟩
    rw [loewnerLe, hwFlux]
    simp only [W_plus, mul_one, sub_self]
    exact Matrix.PosSemidef.zero
  have hle := h D_ex D_h D_tilde W_plus hprim hspec
  have hq : qPairing D_h D_tilde = 1 := by
    ext i j
    fin_cases i; fin_cases j
    simp [qPairing, gramMatrix, D_h, D_tilde]
  have hclow : cLower (qPairing D_h D_tilde) W_plus = 1 := by
    rw [cLower, hq]
    simp [W_plus]
  have hcex : cExact D_ex = 0 := by
    ext i j
    simp [cExact, gramMatrix, D_ex]
  have hbad := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hle).2 (fun _ => 1)
  rw [hclow, hcex] at hbad
  simp only [star_trivial, zero_sub, neg_mulVec, one_mulVec, Pi.neg_apply,
    dotProduct, Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton] at hbad
  linarith

end NyxMath.Tests
