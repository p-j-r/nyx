-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Linalg
import NyxCore.Proofs.Linalg

/-!
# Unbounded Linear Algebra Theorems (`NyxCore.Theorems.Linalg`)

Thin public entrypoint exposing 8 unbounded (`∀`-quantified) Track B1 theorems for
`femcore::linalg::par::RawCols` and `femcore::linalg::csr::{Csr, Triplets}` backed by
`NyxCore.Proofs.Linalg` (`std3` axioms only).
-/

namespace NyxCore.Theorems

open NyxCore.Specs.Linalg
open NyxCore.Proofs.Linalg

/--
1. **Target & Provenance:** `femcore::linalg::par::RawCols::chunk_mut` (`par.rs:117-128`).
2. **Quantified Statement:** Unbounded `∀ rc t r`, `TileInBounds rc t` and `r ∈ [t.start, t.stop)`
   implies `tileIdx rc.n t.col r < rc.n * rc.ncols ≤ rc.bufLen`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity` (`n = 100, ncols = 7`).
5. **Mutation Disproof Pair:** `NyxCore.Tests.rawCols_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem rawCols_tile_in_bounds (rc : RawColsSpec) (t : Tile)
    (hb : TileInBounds rc t) (r : Nat) (hr1 : t.start ≤ r) (hr2 : r < t.stop) :
    tileIdx rc.n t.col r < rc.n * rc.ncols ∧ tileIdx rc.n t.col r < rc.bufLen :=
  rawCols_tile_in_bounds_proof rc t hb r hr1 hr2

/--
1. **Target & Provenance:** `femcore::linalg::par::RawCols` disjoint tile contract (`par.rs:95-115`).
2. **Quantified Statement:** Disjoint `TilesDisjoint t1 t2` yield pairwise-distinct linear buffer indices.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.rawCols_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem rawCols_disjoint_tiles (rc : RawColsSpec) (t1 t2 : Tile)
    (hb1 : TileInBounds rc t1) (hb2 : TileInBounds rc t2)
    (hd : TilesDisjoint t1 t2)
    (r1 r2 : Nat) (h1a : t1.start ≤ r1) (h1b : r1 < t1.stop)
    (h2a : t2.start ≤ r2) (h2b : r2 < t2.stop) :
    tileIdx rc.n t1.col r1 ≠ tileIdx rc.n t2.col r2 :=
  rawCols_disjoint_tiles_proof rc t1 t2 hb1 hb2 hd r1 r2 h1a h1b h2a h2b

/--
1. **Target & Provenance:** `femcore::linalg::par::RawCols::new` checked product (`par.rs:102`).
2. **Quantified Statement:** `n * ncols < 2^64 → t.col * n + t.stop < 2^64` for every in-bounds tile.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.rawCols_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem rawCols_tile_u64_no_overflow (rc : RawColsSpec) (t : Tile)
    (hb : TileInBounds rc t) (h64 : rc.n * rc.ncols < 2 ^ 64) :
    t.col * rc.n + t.stop < 2 ^ 64 :=
  rawCols_tile_u64_no_overflow_proof rc t hb h64

/--
1. **Target & Provenance:** Fixed-size row-chunk partitioning over `RawCols` (`par.rs:1-7, 80-87`).
2. **Quantified Statement:** Every `chunk > 0` induces pairwise-disjoint in-bounds tiles that
   bijectively cover `[0, rc.ncols) × [0, rc.n)`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.rawCols_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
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
          col' = col ∧ k' = k)) :=
  rawCols_row_chunk_partition_disjoint_and_covers_proof rc chunk hchunk

/--
1. **Target & Provenance:** `femcore::linalg::csr::Csr::try_new` monotone `indptr` (`csr.rs:71-76`).
2. **Quantified Statement:** For any `CsrValid c` and `i ≤ j ≤ c.nrows`, `indptr[i] ≤ indptr[j] ≤ nnz`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.csr_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem csr_indptr_monotone_le_nnz (c : CsrSpec) (hv : CsrValid c) :
    ∀ i j : Nat, i ≤ j → j ≤ c.nrows →
      natAt c.indptr i ≤ natAt c.indptr j ∧ natAt c.indptr j ≤ c.indices.length :=
  csr_indptr_monotone_le_nnz_proof c hv

/--
1. **Target & Provenance:** `femcore::linalg::csr::Csr::rows_into` unchecked indexing (`csr.rs:324-339`).
2. **Quantified Statement:** Unbounded `∀` `CsrValid c`, valid row slice `start + ycLen ≤ nrows` and
   `x.length = ncols`, every `p ∈ [indptr[start+k], indptr[start+k+1])` satisfies
   `p < values.length ∧ p < indices.length ∧ indices[p] < x.length`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.csr_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem csr_rows_into_get_unchecked_safe (c : CsrSpec) (hv : CsrValid c)
    (start ycLen : Nat) (x : List Rat)
    (hend : start + ycLen ≤ c.nrows) (hx : x.length = c.ncols)
    (k : Nat) (hk : k < ycLen)
    (p : Nat) (hp1 : natAt c.indptr (start + k) ≤ p) (hp2 : p < natAt c.indptr (start + k + 1)) :
    p < c.values.length ∧ p < c.indices.length ∧ natAt c.indices p < x.length :=
  csr_rows_into_get_unchecked_safe_proof c hv start ycLen x hend hx k hk p hp1 hp2

/--
1. **Target & Provenance:** `femcore::linalg::csr::Csr::spmv` chunked reduction (`csr.rs:343-348`).
2. **Quantified Statement:** For any `chunk > 0`, chunked `csrChunkedSpmv c chunk x` equals serial `csrSpmv c x`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxCore.Tests.csr_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem csr_spmv_chunk_partition_exact (c : CsrSpec) (chunk : Nat)
    (hchunk : 0 < chunk) (x : List Rat) :
    csrChunkedSpmv c chunk x = csrSpmv c x :=
  csr_spmv_chunk_partition_exact_proof c chunk hchunk x

/--
1. **Target & Provenance:** `femcore::linalg::csr::assembly::Triplets::to_csr` (`assembly.rs:97-130`).
2. **Quantified Statement:** On any in-range triplet list, `csrFromTriplets` yields `CsrValid`,
   `hasSortedUniqueRows`, and exact row dot product equal to `tripletRowDot`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxCore.Tests.linalg_non_vacuity` (`3 × 4` with duplicate merging).
5. **Mutation Disproof Pair:** `NyxCore.Tests.csr_mutation_disproof`.
6. **TCB Ledger:** Audited in `formal/core/TrustedClosure.lean`.
-/
theorem csr_from_triplets_valid_and_sorted
    (nrows ncols : Nat) (ts : List Triplet) (ht : TripletsInRange nrows ncols ts) :
    let c := csrFromTriplets nrows ncols ts
    CsrValid c ∧
    hasSortedUniqueRows c ∧
    (∀ x : List Rat, ∀ r : Nat, r < nrows → csrRowSpmv c x r = tripletRowDot r ts x) :=
  csr_from_triplets_valid_and_sorted_proof nrows ncols ts ht

end NyxCore.Theorems
