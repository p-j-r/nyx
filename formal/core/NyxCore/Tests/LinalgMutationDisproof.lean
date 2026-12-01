-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Linalg

/-!
# Unbounded Linear Algebra Synthetic Mutation Disproofs (`NyxCore.Tests.LinalgMutationDisproof`)

Proves with `std3` axioms only:
1. Weakening `RawCols` tile disjointness to allow a 1-row overlap violates index disjointness.
2. Weakening `Csr::try_new`'s column check from `< ncols` to `≤ ncols` violates `x.length` safety.
-/

namespace NyxCore.Tests

open NyxCore.Specs.Linalg

theorem rawCols_mutation_disproof : ¬ RawColsMutatedDisjoint := by
  intro h
  let rc : RawColsSpec := { n := 10, ncols := 1, bufLen := 10, wf := by decide }
  let t1 : Tile := ⟨0, 0, 5⟩
  let t2 : Tile := ⟨0, 4, 9⟩
  have hne := h rc t1 t2 4 4
    ⟨by decide, by decide, by decide⟩
    ⟨by decide, by decide, by decide⟩
    (Or.inr (Or.inl (by decide)))
    (by decide) (by decide) (by decide) (by decide)
  exact hne rfl

theorem csr_mutation_disproof : ¬ CsrMutatedBoundsSafe := by
  intro h
  let c : CsrSpec :=
    { nrows := 1, ncols := 2, indptr := [0, 1], indices := [2], values := [(1 : Rat)] }
  let x : List Rat := [10, 20]
  have hvalid : CsrValidMutated c := by
    refine ⟨rfl, rfl, ?_, rfl, rfl, ?_⟩
    · intro i hi
      have hz : i = 0 := by dsimp only [c] at hi; omega
      subst hz
      decide
    · intro row hrow p hp1 hp2
      have hrow0 : row = 0 := by dsimp only [c] at hrow; omega
      subst hrow0
      have hp0 : p = 0 := by
        change natAt [0, 1] 0 ≤ p at hp1
        change p < natAt [0, 1] 1 at hp2
        simp only [natAt] at hp1 hp2
        omega
      subst hp0
      decide
  have hlt := h c x hvalid rfl 0 (by decide) 0 (by decide) (by decide)
  have hnot : ¬ (natAt c.indices 0 < x.length) := by decide
  exact hnot hlt

end NyxCore.Tests
