-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.CraigBampton

/-!
# Craig–Bampton Missing-Schur Mutation Disproof (`NyxMath.Tests.CraigBamptonMutationDisproof`)

Proves (`std3` axioms only) that dropping the Schur compensation term `+ cScale⁻¹ C_pc C_pcᵀ`
in `cbBlockNoSchur` violates positive definiteness even when `Cport.PosDef` and `0 < cScale`:
witness `Cport = !![1]`, `Cpc = !![3]`, `cScale = 5`, `v = Sum.elim ![3] ![-1]` yields
quadratic form `9 - 18 + 5 = -4 < 0`.
-/

namespace NyxMath.Tests

open Matrix
open NyxMath.Specs.CraigBampton

theorem cb_missing_schur_mutation_disproof :
    ¬ (∀ (Cport : Matrix (Fin 1) (Fin 1) ℝ) (Cpc : Matrix (Fin 1) (Fin 1) ℝ) (cScale : ℝ),
      Cport.PosDef → 0 < cScale → (cbBlockNoSchur Cport Cpc cScale).PosDef) := by
  intro h
  have hCp : (!![(1 : ℝ)] : Matrix (Fin 1) (Fin 1) ℝ).PosDef := by
    refine Matrix.PosDef.of_dotProduct_mulVec_pos ?_ ?_
    · ext i j; fin_cases i; fin_cases j; rfl
    · intro x hx
      have hx0 : x 0 ≠ 0 := by
        intro hz
        apply hx
        ext i; fin_cases i; exact hz
      have hquad : star x ⬝ᵥ ((!![(1 : ℝ)] : Matrix (Fin 1) (Fin 1) ℝ) *ᵥ x) = (x 0) ^ 2 := by
        simp [dotProduct, mulVec]
        ring
      rw [hquad]
      positivity
  have hpd := h !![1] !![3] 5 hCp (by norm_num)
  let v : Fin 1 ⊕ Fin 1 → ℝ := Sum.elim ![3] ![-1]
  have hv : v ≠ 0 := by
    intro h0
    have h00 := congrFun h0 (Sum.inl 0)
    simp [v] at h00
  have hpos := hpd.dotProduct_mulVec_pos hv
  have hval : star v ⬝ᵥ ((cbBlockNoSchur !![1] !![3] 5) *ᵥ v) = -4 := by
    simp [v, cbBlockNoSchur, dotProduct, mulVec, Fintype.sum_sum_type]
    norm_num
  linarith

end NyxMath.Tests
