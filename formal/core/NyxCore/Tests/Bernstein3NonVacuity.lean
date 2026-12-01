-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Bernstein3
import NyxCore.Theorems.Bernstein3

/-!
# Non-Vacuity Witness for `NyxCore.Theorems.bernstein3_convex_hull_lb`
-/

open NyxCore.Specs.Bernstein3
open NyxCore.Theorems

namespace NyxCore.Tests

theorem bernstein3_non_vacuity :
    ∃ (l : Bary) (b : Fin 20 → Rat),
      l.inSimplex ∧ (∀ m : Fin 20, (1 / 10 : Rat) < b m) ∧ (1 / 10 : Rat) < evalBernstein b l := by
  have hl : (⟨1 / 4, 1 / 4, 1 / 4, 1 / 4⟩ : Bary).inSimplex := by
    unfold Bary.inSimplex
    dsimp only
    refine ⟨by grind, by grind, by grind, by grind, by grind⟩
  have hb : ∀ m : Fin 20, (1 / 10 : Rat) < witnessCoeffs m := by
    intro m
    unfold witnessCoeffs
    have hn : (0 : Rat) ≤ (m.val : Rat) := Rat.natCast_nonneg
    generalize (m.val : Rat) = x at hn ⊢
    have hdiv : (0 : Rat) ≤ x / 100 := by
      have h100 : (100 : Rat) * (x / 100) = x := by grind
      grind
    grind
  exact ⟨⟨1 / 4, 1 / 4, 1 / 4, 1 / 4⟩, witnessCoeffs, hl, hb,
    bernstein3_convex_hull_lb witnessCoeffs (1 / 10 : Rat) ⟨1 / 4, 1 / 4, 1 / 4, 1 / 4⟩ hl hb⟩

end NyxCore.Tests
