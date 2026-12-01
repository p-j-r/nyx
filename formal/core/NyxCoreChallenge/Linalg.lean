-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Linalg

/-!
# Unbounded Linear Algebra Challenge (`NyxCoreChallenge.Linalg`)

Imports ONLY `NyxCore.Specs.Linalg` and restates all 11 Track B1 theorems/tests with `:= by sorry`.
-/

open NyxCore.Specs.Linalg

namespace NyxCore.Theorems

theorem rawCols_tile_in_bounds (rc : RawColsSpec) (t : Tile)
    (hb : TileInBounds rc t) (r : Nat) (hr1 : t.start ≤ r) (hr2 : r < t.stop) :
    tileIdx rc.n t.col r < rc.n * rc.ncols ∧ tileIdx rc.n t.col r < rc.bufLen := by
  sorry

theorem rawCols_disjoint_tiles (rc : RawColsSpec) (t1 t2 : Tile)
    (hb1 : TileInBounds rc t1) (hb2 : TileInBounds rc t2)
    (hd : TilesDisjoint t1 t2)
    (r1 r2 : Nat) (h1a : t1.start ≤ r1) (h1b : r1 < t1.stop)
    (h2a : t2.start ≤ r2) (h2b : r2 < t2.stop) :
    tileIdx rc.n t1.col r1 ≠ tileIdx rc.n t2.col r2 := by
  sorry

theorem rawCols_tile_u64_no_overflow (rc : RawColsSpec) (t : Tile)
    (hb : TileInBounds rc t) (h64 : rc.n * rc.ncols < 2 ^ 64) :
    t.col * rc.n + t.stop < 2 ^ 64 := by
  sorry

theorem rawCols_row_chunk_partition_disjoint_and_covers
    (rc : RawColsSpec) (chunk : Nat) (hchunk : 0 < chunk) :
    (∀ col k, col < rc.ncols → k < chunkCount rc.n chunk →
      TileInBounds rc (chunkTile rc.n chunk col k)) ∧
    (∀ col1 k1 col2 k2, (col1, k1) ≠ (col2, k2) →
      TilesDisjoint (chunkTile rc.n chunk col1 k1) (chunkTile rc.n chunk col2 k2)) ∧
    (∀ c r, c < rc.ncols → r < rc.n →
      ∃ col k, col < rc.ncols ∧ k < chunkCount rc.n chunk ∧
        c = (chunkTile rc.n chunk col k).col ∧
        (chunkTile rc.n chunk col k).start ≤ r ∧
        r < (chunkTile rc.n chunk col k).stop ∧
        (∀ col' k', col' < rc.ncols → k' < chunkCount rc.n chunk →
          c = (chunkTile rc.n chunk col' k').col →
          (chunkTile rc.n chunk col' k').start ≤ r →
          r < (chunkTile rc.n chunk col' k').stop →
          col' = col ∧ k' = k)) := by
  sorry

theorem csr_indptr_monotone_le_nnz (c : CsrSpec) (hv : CsrValid c) :
    ∀ i j : Nat, i ≤ j → j ≤ c.nrows →
      natAt c.indptr i ≤ natAt c.indptr j ∧ natAt c.indptr j ≤ c.indices.length := by
  sorry

theorem csr_rows_into_get_unchecked_safe (c : CsrSpec) (hv : CsrValid c)
    (start ycLen : Nat) (x : List Rat)
    (hend : start + ycLen ≤ c.nrows) (hx : x.length = c.ncols)
    (k : Nat) (hk : k < ycLen)
    (p : Nat) (hp1 : natAt c.indptr (start + k) ≤ p) (hp2 : p < natAt c.indptr (start + k + 1)) :
    p < c.values.length ∧ p < c.indices.length ∧ natAt c.indices p < x.length := by
  sorry

theorem csr_spmv_chunk_partition_exact (c : CsrSpec) (chunk : Nat)
    (hchunk : 0 < chunk) (x : List Rat) :
    csrChunkedSpmv c chunk x = csrSpmv c x := by
  sorry

theorem csr_from_triplets_valid_and_sorted
    (nrows ncols : Nat) (ts : List Triplet) (ht : TripletsInRange nrows ncols ts) :
    let c := csrFromTriplets nrows ncols ts
    CsrValid c ∧
    hasSortedUniqueRows c ∧
    (∀ x : List Rat, ∀ r : Nat, r < nrows → csrRowSpmv c x r = tripletRowDot r ts x) := by
  sorry

end NyxCore.Theorems

namespace NyxCore.Tests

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
  sorry

theorem rawCols_mutation_disproof : ¬ RawColsMutatedDisjoint := by
  sorry

theorem csr_mutation_disproof : ¬ CsrMutatedBoundsSafe := by
  sorry

end NyxCore.Tests
