-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Bernstein3

/-!
# Comparator Challenge for Tetrahedral Cubic Bernstein-Bézier (`NyxCoreChallenge.Bernstein3`)

Imports ONLY `NyxCore.Specs.Bernstein3` and restates all 8 target theorems with
identical fully-qualified names and types using `sorry`.
-/

open NyxCore.Specs.Bernstein3

namespace NyxCore.Theorems

theorem bernstein3_partition_of_unity (l : Bary) (hl : l.inSimplex) :
    sumBasis20 l = 1 := by
  sorry

theorem bernstein3_basis_nonneg (l : Bary) (hl : l.inSimplex) (m : Fin 20) :
    0 ≤ basis20 m l := by
  sorry

theorem bernstein3_convex_hull_lb
    (b : Fin 20 → Rat) (τ : Rat) (l : Bary) (hl : l.inSimplex)
    (hb : ∀ m : Fin 20, τ < b m) : τ < evalBernstein b l := by
  sorry

theorem bernstein3_lagrange_inversion_exact (b : Fin 20 → Rat) (m : Fin 20) :
    recoverBernstein (evalBernstein b) m = b m := by
  sorry

theorem bernstein3_subdivision_covers (l : Bary) (hl : l.inSimplex) :
    ∃ c : Fin 8, ∃ mu : Bary, mu.inSimplex ∧
      let (a0, a1, a2, a3) :=
        subtetChildren (Bary.refVert 0) (Bary.refVert 1) (Bary.refVert 2) (Bary.refVert 3) c
      Bary.mix a0 a1 a2 a3 mu = l := by
  sorry

theorem bernstein3_subdivision_step_covers
    (v0 v1 v2 v3 alpha : Bary) (ha : alpha.inSimplex) :
    ∃ c : Fin 8, ∃ mu : Bary, mu.inSimplex ∧
      let (a0, a1, a2, a3) := subtetChildren v0 v1 v2 v3 c
      Bary.mix a0 a1 a2 a3 mu = Bary.mix v0 v1 v2 v3 alpha := by
  sorry

theorem bernstein3_convex_hull_fp_margin
    (b b_hat : Fin 20 → Rat) (τ ε : Rat) (l : Bary) (hl : l.inSimplex)
    (hdiff : ∀ m : Fin 20, b_hat m - ε ≤ b m)
    (hguard : ∀ m : Fin 20, τ + ε < b_hat m) : τ < evalBernstein b l := by
  sorry

theorem bernstein3_lagrange_inversion_error_bound
    (y y_hat : Bary → Rat) (delta : Rat) (hdelta : 0 ≤ delta)
    (hd : ∀ k : Fin 20,
      -delta ≤ y_hat (lagrangeNode k) - y (lagrangeNode k) ∧
        y_hat (lagrangeNode k) - y (lagrangeNode k) ≤ delta)
    (m : Fin 20) :
    -(10 * delta) ≤ recoverBernstein y_hat m - recoverBernstein y m ∧
      recoverBernstein y_hat m - recoverBernstein y m ≤ 10 * delta := by
  sorry

end NyxCore.Theorems

namespace NyxCore.Tests

theorem bernstein3_non_vacuity :
    ∃ (l : Bary) (b : Fin 20 → Rat),
      l.inSimplex ∧ (∀ m : Fin 20, (1 / 10 : Rat) < b m) ∧ (1 / 10 : Rat) < evalBernstein b l := by
  sorry

theorem bernstein3_mutation_disproof :
    ¬ (∀ (b : Fin 20 → Rat) (m : Fin 20), recoverBernsteinMutated (evalBernstein b) m = b m) := by
  sorry

end NyxCore.Tests
