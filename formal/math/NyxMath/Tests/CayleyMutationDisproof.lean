-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Cayley

/-!
# Track C4a Synthetic Mutation Disproof (`NyxMath.Tests.CayleyMutationDisproof`)

Proves with `std3` axioms only that flipping the sign of the Cayley transform
to `cayleyTransformMutated Z z0 = (Zn + 1)(Zn - 1)⁻¹` violates scattering passivity
`IsPassiveS` on a passive `1×1` witness (`Z = !![2]`, `z0 = fun _ => 1`).
-/

namespace NyxMath.Tests

open NyxMath.Specs.Cayley Matrix
open scoped ComplexOrder

theorem cayley_sign_mutation_disproof :
    ¬ (∀ {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ),
      (∀ i, 0 < z0 i) → IsPassiveZ Z → IsPassiveS (cayleyTransformMutated Z z0)) := by
  intro h
  let Z : Matrix (Fin 1) (Fin 1) ℂ := !![(2 : ℂ)]
  let z0 : Fin 1 → ℝ := fun _ => 1
  have hz0 : ∀ i, 0 < z0 i := by
    intro _
    norm_num [z0]
  have hZ2 : Z = (2 : Matrix (Fin 1) (Fin 1) ℂ) := by
    rw [show (2 : Matrix (Fin 1) (Fin 1) ℂ) = 1 + 1 by norm_num]
    ext i j
    fin_cases i
    fin_cases j
    simp [Z]
    norm_num
  have hP : IsPassiveZ Z := by
    unfold IsPassiveZ
    have hZ : Z + Zᴴ = (4 : Matrix (Fin 1) (Fin 1) ℂ) := by
      rw [hZ2]
      have h2H : (2 : Matrix (Fin 1) (Fin 1) ℂ)ᴴ = 2 := by
        rw [show (2 : Matrix (Fin 1) (Fin 1) ℂ) = 1 + 1 by norm_num,
          conjTranspose_add, conjTranspose_one]
      rw [h2H]
      norm_num
    rw [hZ]
    exact Matrix.PosSemidef.natCast 4
  have hS : IsPassiveS (cayleyTransformMutated Z z0) := h Z z0 hz0 hP
  have hD : diagInvSqrt z0 = 1 := by
    ext i j
    fin_cases i
    fin_cases j
    simp [diagInvSqrt, z0]
  have hZn : normalizeImpedance Z z0 = 2 := by
    unfold normalizeImpedance
    rw [hD, Matrix.one_mul, Matrix.mul_one, hZ2]
  have hmut : cayleyTransformMutated Z z0 = 3 := by
    unfold cayleyTransformMutated
    dsimp only
    rw [hZn]
    have h21 : (2 - 1 : Matrix (Fin 1) (Fin 1) ℂ) = 1 := by norm_num
    rw [h21, inv_one, Matrix.mul_one]
    norm_num
  have h3H : (3 : Matrix (Fin 1) (Fin 1) ℂ)ᴴ = 3 := by
    rw [show (3 : Matrix (Fin 1) (Fin 1) ℂ) = 1 + 1 + 1 by norm_num,
      conjTranspose_add, conjTranspose_add, conjTranspose_one]
  have hneg8 : ((-8 : ℤ) : Matrix (Fin 1) (Fin 1) ℂ).PosSemidef := by
    have heq : (1 - (cayleyTransformMutated Z z0)ᴴ * cayleyTransformMutated Z z0) =
        ((-8 : ℤ) : Matrix (Fin 1) (Fin 1) ℂ) := by
      rw [hmut, h3H]
      norm_num
    rw [← heq]
    exact hS
  have hle : (0 : ℤ) ≤ -8 := (Matrix.posSemidef_intCast_iff (-8)).mp hneg8
  omega

end NyxMath.Tests