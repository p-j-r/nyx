-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.CraigBampton
import NyxMath.Theorems.CraigBampton

/-!
# Craig–Bampton Non-Vacuity Witness (`NyxMath.Tests.CraigBamptonNonVacuity`)

Concrete `J = Fin 1`, `M = Fin 1` witness (`cScale = 5`, `Cport = !![4]`, `Cpc = !![2]`)
demonstrating joint satisfiability of `Cport.PosDef`, `0 < cScale`,
`(cbBlock Cport Cpc cScale).PosDef`, and exact top-left inverse block recovery
`(cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ 0 0 = 1 / 4`.
-/

namespace NyxMath.Tests

open Matrix
open NyxMath.Specs.CraigBampton
open NyxMath.Theorems

theorem cb_non_vacuity :
    ∃ (Cport : Matrix (Fin 1) (Fin 1) ℝ) (Cpc : Matrix (Fin 1) (Fin 1) ℝ) (cScale : ℝ),
      Cport = !![4] ∧ Cpc = !![2] ∧ cScale = 5 ∧
      Cport.PosDef ∧ 0 < cScale ∧
      (cbBlock Cport Cpc cScale).PosDef ∧
      (cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ 0 0 = (1 / 4 : ℝ) := by
  let Cport : Matrix (Fin 1) (Fin 1) ℝ := !![4]
  let Cpc : Matrix (Fin 1) (Fin 1) ℝ := !![2]
  let cScale : ℝ := 5
  have hCp : Cport.PosDef := by
    refine Matrix.PosDef.of_dotProduct_mulVec_pos ?_ ?_
    · ext i j; fin_cases i; fin_cases j; rfl
    · intro x hx
      have hx0 : x 0 ≠ 0 := by
        intro hz
        apply hx
        ext i; fin_cases i; exact hz
      have hquad : star x ⬝ᵥ (Cport *ᵥ x) = 4 * (x 0) ^ 2 := by
        simp [Cport, dotProduct, mulVec]
        ring
      rw [hquad]
      positivity
  have hc : (0 : ℝ) < cScale := by norm_num [cScale]
  have hblock : (cbBlock Cport Cpc cScale).PosDef :=
    cb_schur_augmented_spd Cport Cpc cScale hCp hc
  have hrec := cb_schur_complement_recovers_c_port Cport Cpc cScale hCp hc
  have hinvCp : Cport⁻¹ = !![(1 / 4 : ℝ)] := by
    refine Matrix.inv_eq_right_inv ?_
    ext i j; fin_cases i; fin_cases j
    simp [Cport]
  refine ⟨Cport, Cpc, cScale, rfl, rfl, rfl, hCp, hc, hblock, ?_⟩
  rw [hrec, hinvCp]
  simp

end NyxMath.Tests
