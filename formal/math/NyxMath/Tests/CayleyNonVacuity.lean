-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Cayley
import NyxMath.Theorems.Cayley

/-!
# Track C4a Non-Vacuity Witness (`NyxMath.Tests.CayleyNonVacuity`)

Explicit `2×2` lossless reciprocal witness `(Z, z0)` (`Fin 2`) proving joint
satisfiability of `0 < z0`, `IsPassiveZ`, `IsLosslessZ`, `Zᵀ = Z`,
`IsUnitaryS (cayleyTransform Z z0)`, and `(cayleyTransform Z z0)ᵀ = cayleyTransform Z z0`.
-/

namespace NyxMath.Tests

open NyxMath.Specs.Cayley Matrix
open scoped ComplexOrder

theorem cayley_non_vacuity :
    ∃ (Z : Matrix (Fin 2) (Fin 2) ℂ) (z0 : Fin 2 → ℝ),
      (∀ i, 0 < z0 i) ∧
      IsPassiveZ Z ∧
      IsLosslessZ Z ∧
      Zᵀ = Z ∧
      IsUnitaryS (cayleyTransform Z z0) ∧
      (cayleyTransform Z z0)ᵀ = cayleyTransform Z z0 := by
  let Z : Matrix (Fin 2) (Fin 2) ℂ := !![0, Complex.I; Complex.I, 0]
  let z0 : Fin 2 → ℝ := ![1, 4]
  have hz0 : ∀ i, 0 < z0 i := by
    intro i
    fin_cases i <;> norm_num [z0]
  have hL : IsLosslessZ Z := by
    unfold IsLosslessZ
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Z]
  have hP : IsPassiveZ Z := by
    unfold IsPassiveZ
    rw [hL, add_neg_cancel]
    exact Matrix.PosSemidef.zero
  have hT : Zᵀ = Z := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Z]
  exact ⟨Z, z0, hz0, hP, hL, hT,
    NyxMath.Theorems.cayley_lossless_unitary Z z0 hz0 hL,
    NyxMath.Theorems.cayley_reciprocal_symmetric Z z0 hz0 hP hT⟩

end NyxMath.Tests