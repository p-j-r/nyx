-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Linalg
import NyxCore.Theorems.Linalg

/-!
# Unbounded Linear Algebra Non-Vacuity Witnesses (`NyxCore.Tests.LinalgNonVacuity`)

Inhabited concrete witnesses demonstrating joint satisfiability of:
1. `RawColsSpec` (`n = 100, ncols = 7`) with a disjoint chunk partition and `< 2^64` bound, and
2. `csrFromTriplets` (`3 × 4`) merging duplicate triplets while preserving `CsrValid`,
   `hasSortedUniqueRows`, and exact SpMV row sums.
-/

namespace NyxCore.Tests

open NyxCore.Specs.Linalg

theorem linalg_non_vacuity :
    ∃ (rc : RawColsSpec) (t1 t2 : Tile) (ts : List Triplet) (x : List Rat),
      rc.n = 100 ∧ rc.ncols = 7 ∧
      TileInBounds rc t1 ∧ TileInBounds rc t2 ∧ TilesDisjoint t1 t2 ∧
      (rc.n * rc.ncols < 2 ^ 64) ∧
      TripletsInRange 3 4 ts ∧ x.length = 4 ∧
      (let c := csrFromTriplets 3 4 ts
       CsrValid c ∧ hasSortedUniqueRows c ∧
         csrChunkedSpmv c 2 x = csrSpmv c x ∧
         (∀ r : Nat, r < 3 → csrRowSpmv c x r = tripletRowDot r ts x)) := by
  let rc : RawColsSpec := { n := 100, ncols := 7, bufLen := 700, wf := by decide }
  let t1 : Tile := ⟨2, 0, 64⟩
  let t2 : Tile := ⟨2, 64, 100⟩
  let ts : List Triplet :=
    [ ⟨0, 2, (3 / 2 : Rat)⟩, ⟨0, 0, 2⟩, ⟨0, 2, (-1 / 2 : Rat)⟩,
      ⟨1, 3, 5⟩, ⟨2, 1, -4⟩, ⟨2, 1, 7⟩ ]
  let x : List Rat := [1, 2, 4, -1]
  have ht : TripletsInRange 3 4 ts := by
    intro t htmem
    simp only [ts, List.mem_cons, List.not_mem_nil, or_false] at htmem
    rcases htmem with rfl | rfl | rfl | rfl | rfl | rfl <;> exact ⟨by decide, by decide⟩
  have hcsr := NyxCore.Theorems.csr_from_triplets_valid_and_sorted 3 4 ts ht
  refine ⟨rc, t1, t2, ts, x, rfl, rfl,
    ⟨by decide, by decide, by decide⟩,
    ⟨by decide, by decide, by decide⟩,
    Or.inr (Or.inl (by decide)),
    by decide,
    ht, rfl,
    hcsr.1, hcsr.2.1,
    NyxCore.Theorems.csr_spmv_chunk_partition_exact (csrFromTriplets 3 4 ts) 2 (by decide) x,
    hcsr.2.2 x⟩

end NyxCore.Tests
