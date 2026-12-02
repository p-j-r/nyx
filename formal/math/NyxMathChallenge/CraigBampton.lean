-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.CraigBampton

/-!
# Craig–Bampton SPD & Schur Complement Challenge (`NyxMathChallenge.CraigBampton`)

Imports ONLY `NyxMath.Specs.CraigBampton` and restates all 7 Track C4b theorems/tests with `:= by sorry`.
-/

open Matrix
open NyxMath.Specs.CraigBampton

namespace NyxMath.Theorems

theorem cb_congruence_spd {r k : Type} [Fintype r] [Fintype k]
    (Ctot : Matrix r r ℝ) (T : Matrix r k ℝ)
    (hCtot : Ctot.PosDef) (hT : Function.Injective T.mulVec) :
    (cbCongruent Ctot T).PosDef := by
  sorry

theorem cb_port_basis_full_rank {r J M : Type} [Fintype r] [Fintype J] [Fintype M]
    [DecidableEq J]
    (B : Matrix r J ℝ) (Tp : Matrix r J ℝ) (Tc : Matrix r M ℝ)
    (hBTp : Bᵀ * Tp = 1) (hBTc : Bᵀ * Tc = 0)
    (hTc : Function.Injective Tc.mulVec) :
    Function.Injective
      (Matrix.of (fun i (jk : J ⊕ M) => Sum.elim (Tp i) (Tc i) jk)).mulVec := by
  sorry

theorem cb_schur_augmented_spd {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    (cbBlock Cport Cpc cScale).PosDef := by
  sorry

theorem cb_schur_block_inverse_exact {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    cbBlock Cport Cpc cScale * cbBlockInv Cport Cpc cScale = 1 ∧
      cbBlockInv Cport Cpc cScale * cbBlock Cport Cpc cScale = 1 := by
  sorry

theorem cb_schur_complement_recovers_c_port {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    (cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ = Cport⁻¹ := by
  sorry

end NyxMath.Theorems

namespace NyxMath.Tests

theorem cb_non_vacuity :
    ∃ (Cport : Matrix (Fin 1) (Fin 1) ℝ) (Cpc : Matrix (Fin 1) (Fin 1) ℝ) (cScale : ℝ),
      Cport = !![4] ∧ Cpc = !![2] ∧ cScale = 5 ∧
      Cport.PosDef ∧ 0 < cScale ∧
      (cbBlock Cport Cpc cScale).PosDef ∧
      (cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ 0 0 = (1 / 4 : ℝ) := by
  sorry

theorem cb_missing_schur_mutation_disproof :
    ¬ (∀ (Cport : Matrix (Fin 1) (Fin 1) ℝ) (Cpc : Matrix (Fin 1) (Fin 1) ℝ) (cScale : ℝ),
      Cport.PosDef → 0 < cScale → (cbBlockNoSchur Cport Cpc cScale).PosDef) := by
  sorry

end NyxMath.Tests
