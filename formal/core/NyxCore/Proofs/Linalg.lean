-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Linalg

/-!
# Unbounded Linear Algebra Proofs (`NyxCore.Proofs.Linalg`)

Mathlib-free core Lean 4 proofs for `NyxCore.Specs.Linalg` (`std3` axioms only).
-/

namespace NyxCore.Proofs.Linalg

open NyxCore.Specs.Linalg

/-! ## RawCols Proofs -/

theorem rawCols_tile_in_bounds_proof (rc : RawColsSpec) (t : Tile)
    (hb : TileInBounds rc t) (r : Nat) (_hr1 : t.start ≤ r) (hr2 : r < t.stop) :
    tileIdx rc.n t.col r < rc.n * rc.ncols ∧ tileIdx rc.n t.col r < rc.bufLen := by
  have hrn : r < rc.n := Nat.lt_of_lt_of_le hr2 hb.2.2
  have h1 : t.col * rc.n + r < (t.col + 1) * rc.n := by
    rw [Nat.add_mul, Nat.one_mul]
    exact Nat.add_lt_add_left hrn (t.col * rc.n)
  have h2 : (t.col + 1) * rc.n ≤ rc.ncols * rc.n :=
    Nat.mul_le_mul_right rc.n hb.1
  have h3 : rc.ncols * rc.n = rc.n * rc.ncols := Nat.mul_comm rc.ncols rc.n
  have hlt : tileIdx rc.n t.col r < rc.n * rc.ncols := by
    change t.col * rc.n + r < rc.n * rc.ncols
    omega
  exact ⟨hlt, Nat.lt_of_lt_of_le hlt rc.wf⟩

private theorem tileIdx_lt_of_col_lt {n c1 c2 r1 r2 : Nat}
    (hc : c1 < c2) (hr1 : r1 < n) : c1 * n + r1 < c2 * n + r2 := by
  have h1 : c1 * n + r1 < (c1 + 1) * n := by
    rw [Nat.add_mul, Nat.one_mul]
    exact Nat.add_lt_add_left hr1 (c1 * n)
  have h2 : (c1 + 1) * n ≤ c2 * n := Nat.mul_le_mul_right n hc
  omega

theorem rawCols_disjoint_tiles_proof (rc : RawColsSpec) (t1 t2 : Tile)
    (hb1 : TileInBounds rc t1) (hb2 : TileInBounds rc t2)
    (hd : TilesDisjoint t1 t2)
    (r1 r2 : Nat) (h1a : t1.start ≤ r1) (h1b : r1 < t1.stop)
    (h2a : t2.start ≤ r2) (h2b : r2 < t2.stop) :
    tileIdx rc.n t1.col r1 ≠ tileIdx rc.n t2.col r2 := by
  have hr1n : r1 < rc.n := Nat.lt_of_lt_of_le h1b hb1.2.2
  have hr2n : r2 < rc.n := Nat.lt_of_lt_of_le h2b hb2.2.2
  by_cases hc : t1.col = t2.col
  · rcases hd with hneq | hs1 | hs2
    · exact False.elim (hneq hc)
    · have hrlt : r1 < r2 := by omega
      change t1.col * rc.n + r1 ≠ t2.col * rc.n + r2
      rw [hc]
      omega
    · have hrlt : r2 < r1 := by omega
      change t1.col * rc.n + r1 ≠ t2.col * rc.n + r2
      rw [hc]
      omega
  · rcases Nat.lt_or_gt_of_ne hc with hlt | hgt
    · exact Nat.ne_of_lt (tileIdx_lt_of_col_lt hlt hr1n)
    · exact Ne.symm (Nat.ne_of_lt (tileIdx_lt_of_col_lt hgt hr2n))

theorem rawCols_tile_u64_no_overflow_proof (rc : RawColsSpec) (t : Tile)
    (hb : TileInBounds rc t) (h64 : rc.n * rc.ncols < 2 ^ 64) :
    t.col * rc.n + t.stop < 2 ^ 64 := by
  have h1 : t.col * rc.n + t.stop ≤ (t.col + 1) * rc.n := by
    rw [Nat.add_mul, Nat.one_mul]
    exact Nat.add_le_add_left hb.2.2 (t.col * rc.n)
  have h2 : (t.col + 1) * rc.n ≤ rc.ncols * rc.n := Nat.mul_le_mul_right rc.n hb.1
  have h3 : rc.ncols * rc.n = rc.n * rc.ncols := Nat.mul_comm rc.ncols rc.n
  omega

private theorem chunk_mul_lt_of_lt_chunkCount {n chunk k : Nat}
    (hchunk : 0 < chunk) (hk : k < chunkCount n chunk) : k * chunk < n := by
  unfold chunkCount at hk
  have h1 : (k + 1) * chunk ≤ ((n + chunk - 1) / chunk) * chunk :=
    Nat.mul_le_mul_right chunk hk
  have h2 : ((n + chunk - 1) / chunk) * chunk ≤ n + chunk - 1 :=
    Nat.div_mul_le_self (n + chunk - 1) chunk
  have h3 : k * chunk + chunk = (k + 1) * chunk := by
    rw [Nat.add_mul, Nat.one_mul]
  omega

private theorem div_lt_chunkCount {n chunk r : Nat}
    (hchunk : 0 < chunk) (hr : r < n) : r / chunk < chunkCount n chunk := by
  unfold chunkCount
  apply Nat.lt_of_not_le
  intro hle
  have h1 : ((n + chunk - 1) / chunk) * chunk ≤ (r / chunk) * chunk :=
    Nat.mul_le_mul_right chunk hle
  have h2 : (r / chunk) * chunk ≤ r := Nat.div_mul_le_self r chunk
  have hmod : (n + chunk - 1) % chunk < chunk := Nat.mod_lt _ hchunk
  have hdiv : ((n + chunk - 1) / chunk) * chunk + (n + chunk - 1) % chunk = n + chunk - 1 := by
    rw [Nat.mul_comm]
    exact Nat.div_add_mod (n + chunk - 1) chunk
  omega

theorem rawCols_row_chunk_partition_disjoint_and_covers_proof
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
  refine ⟨?_, ?_, ?_⟩
  · intro col k hcol hk
    have hmul : k * chunk < rc.n := chunk_mul_lt_of_lt_chunkCount hchunk hk
    have hstop : k * chunk ≤ Nat.min rc.n ((k + 1) * chunk) := by
      have h1 : k * chunk ≤ (k + 1) * chunk := by rw [Nat.add_mul, Nat.one_mul]; omega
      exact Nat.le_min.mpr ⟨Nat.le_of_lt hmul, h1⟩
    exact ⟨hcol, hstop, Nat.min_le_left _ _⟩
  · intro col1 k1 col2 k2 hne
    by_cases hcol : col1 = col2
    · have hk : k1 ≠ k2 := fun h => hne (Prod.ext hcol h)
      rcases Nat.lt_or_gt_of_ne hk with hlt | hgt
      · right; left
        have hmul : (k1 + 1) * chunk ≤ k2 * chunk := Nat.mul_le_mul_right chunk hlt
        exact Nat.le_trans (Nat.min_le_right _ _) hmul
      · right; right
        have hmul : (k2 + 1) * chunk ≤ k1 * chunk := Nat.mul_le_mul_right chunk hgt
        exact Nat.le_trans (Nat.min_le_right _ _) hmul
    · left; exact hcol
  · intro c r hc hr
    refine ⟨c, r / chunk, hc, div_lt_chunkCount hchunk hr, rfl, Nat.div_mul_le_self r chunk, ?_, ?_⟩
    · have hmod : r % chunk < chunk := Nat.mod_lt r hchunk
      have hdiv : (r / chunk) * chunk + r % chunk = r := by
        rw [Nat.mul_comm]
        exact Nat.div_add_mod r chunk
      have hbound : r < (r / chunk + 1) * chunk := by
        rw [Nat.add_mul, Nat.one_mul]
        omega
      dsimp only [chunkTile]
      exact Nat.lt_min.mpr ⟨hr, hbound⟩
    · intro col' k' _ _ hc' hs' ht'
      dsimp only [chunkTile] at hc' hs' ht'
      have hcol_eq : col' = c := hc'.symm
      have hr_upper : r < (k' + 1) * chunk := Nat.lt_of_lt_of_le ht' (Nat.min_le_right _ _)
      have hdiv_le : (r / chunk) * chunk ≤ r := Nat.div_mul_le_self r chunk
      have hmod : r % chunk < chunk := Nat.mod_lt r hchunk
      have hdiv : (r / chunk) * chunk + r % chunk = r := by
        rw [Nat.mul_comm]
        exact Nat.div_add_mod r chunk
      have hk_eq : k' = r / chunk := by
        apply Nat.le_antisymm
        · apply Nat.le_of_not_lt
          intro hgt
          have hm : (r / chunk + 1) * chunk ≤ k' * chunk := Nat.mul_le_mul_right chunk hgt
          rw [Nat.add_mul, Nat.one_mul] at hm
          omega
        · apply Nat.le_of_not_lt
          intro hlt
          have hm : (k' + 1) * chunk ≤ (r / chunk) * chunk := Nat.mul_le_mul_right chunk hlt
          omega
      exact ⟨hcol_eq, hk_eq⟩

/-! ## `Csr` Monotonicity & Unchecked Bounds Safety -/

private theorem csr_indptr_step_le (c : CsrSpec)
    (hmono : ∀ i : Nat, i < c.nrows → natAt c.indptr i ≤ natAt c.indptr (i + 1)) :
    ∀ d i : Nat, i + d ≤ c.nrows → natAt c.indptr i ≤ natAt c.indptr (i + d)
  | 0, _, _ => Nat.le_refl _
  | d + 1, i, hle => by
    have h1 : i + d ≤ c.nrows := by omega
    have h2 : i + d < c.nrows := by omega
    have ih := csr_indptr_step_le c hmono d i h1
    have hstep := hmono (i + d) h2
    rw [show i + (d + 1) = (i + d) + 1 from by omega]
    exact Nat.le_trans ih hstep

theorem csr_indptr_monotone_le_nnz_proof (c : CsrSpec) (hv : CsrValid c) :
    ∀ i j : Nat, i ≤ j → j ≤ c.nrows →
      natAt c.indptr i ≤ natAt c.indptr j ∧ natAt c.indptr j ≤ c.indices.length := by
  intro i j hij hj
  have h1 : natAt c.indptr i ≤ natAt c.indptr j := by
    have h := csr_indptr_step_le c hv.2.2.1 (j - i) i (by omega)
    simpa [show i + (j - i) = j from by omega] using h
  have h2 : natAt c.indptr j ≤ natAt c.indptr c.nrows := by
    have h := csr_indptr_step_le c hv.2.2.1 (c.nrows - j) j (by omega)
    simpa [show j + (c.nrows - j) = c.nrows from by omega] using h
  rw [hv.2.2.2.1] at h2
  exact ⟨h1, h2⟩

theorem csr_rows_into_get_unchecked_safe_proof (c : CsrSpec) (hv : CsrValid c)
    (start ycLen : Nat) (x : List Rat)
    (hend : start + ycLen ≤ c.nrows) (hx : x.length = c.ncols)
    (k : Nat) (hk : k < ycLen)
    (p : Nat) (hp1 : natAt c.indptr (start + k) ≤ p) (hp2 : p < natAt c.indptr (start + k + 1)) :
    p < c.values.length ∧ p < c.indices.length ∧ natAt c.indices p < x.length := by
  have hrow_lt : start + k < c.nrows := by omega
  have hnext_le : start + k + 1 ≤ c.nrows := by omega
  have htop := (csr_indptr_monotone_le_nnz_proof c hv (start + k + 1) c.nrows hnext_le (Nat.le_refl _)).1
  rw [hv.2.2.2.1] at htop
  have hp_idx : p < c.indices.length := Nat.lt_of_lt_of_le hp2 htop
  have hp_val : p < c.values.length := by rw [← hv.2.2.2.2.1]; exact hp_idx
  have hcol : natAt c.indices p < c.ncols := hv.2.2.2.2.2 (start + k) hrow_lt p hp1 hp2
  rw [← hx] at hcol
  exact ⟨hp_val, hp_idx, hcol⟩

/-! ## Chunked `Csr::spmv` Determinism -/

private def mapRangeOffset {α : Type} (f : Nat → α) (base : Nat) (len : Nat) : List α :=
  (List.range len).map (fun k => f (base + k))

private theorem range_add (a b : Nat) :
    List.range (a + b) = List.range a ++ (List.range b).map (fun k => a + k) := by
  induction b with
  | zero =>
    simp [Nat.add_zero]
  | succ b ih =>
    rw [show a + (b + 1) = (a + b) + 1 from by omega]
    rw [List.range_succ, ih, List.range_succ, List.map_append, List.map_singleton, List.append_assoc]

private theorem mapRangeOffset_add {α : Type} (f : Nat → α) (base a b : Nat) :
    mapRangeOffset f base (a + b) = mapRangeOffset f base a ++ mapRangeOffset f (base + a) b := by
  unfold mapRangeOffset
  rw [range_add, List.map_append, List.map_map]
  congr 1
  apply List.map_congr_left
  intro k _
  dsimp only [Function.comp]
  rw [Nat.add_assoc]

private theorem range_succ_shift : ∀ n : Nat,
    List.range (n + 1) = 0 :: (List.range n).map (· + 1)
  | 0 => rfl
  | n + 1 => by
    have ih := range_succ_shift n
    have h1 : List.range (n + 1 + 1) = List.range (n + 1) ++ [n + 1] := List.range_succ
    have h2 : 0 :: (List.range (n + 1)).map (· + 1) =
        0 :: ((List.range n).map (· + 1) ++ [n + 1]) := by
      rw [List.range_succ, List.map_append, List.map_singleton]
    rw [h1, h2, ih]
    rfl

private theorem flatten_chunk_eq {α : Type} (f : Nat → α) (chunk nChunks : Nat)
    (_hchunk : 0 < chunk) :
    ∀ base rem : Nat, rem ≤ nChunks * chunk →
      flattenLists ((List.range nChunks).map fun ch =>
        mapRangeOffset f (base + ch * chunk) (Nat.min chunk (rem - ch * chunk))) =
      mapRangeOffset f base rem := by
  induction nChunks with
  | zero =>
    intro base rem hle
    have hz : rem = 0 := by omega
    subst hz
    rfl
  | succ m ih =>
    intro base rem hle
    rw [range_succ_shift, List.map_cons, flattenLists, List.map_map]
    simp only [Nat.zero_mul, Nat.add_zero, Nat.sub_zero]
    change mapRangeOffset f base (Nat.min chunk rem) ++
        flattenLists ((List.range m).map (fun x =>
          mapRangeOffset f (base + (x + 1) * chunk) (Nat.min chunk (rem - (x + 1) * chunk)))) =
      mapRangeOffset f base rem
    have hshift :
        (List.range m).map (fun x =>
          mapRangeOffset f (base + (x + 1) * chunk) (Nat.min chunk (rem - (x + 1) * chunk))) =
        (List.range m).map (fun ch =>
          mapRangeOffset f ((base + chunk) + ch * chunk) (Nat.min chunk ((rem - chunk) - ch * chunk))) := by
      apply List.map_congr_left
      intro ch _
      have h1 : base + (ch + 1) * chunk = (base + chunk) + ch * chunk := by
        rw [Nat.add_mul, Nat.one_mul]; omega
      have h2 : rem - (ch + 1) * chunk = (rem - chunk) - ch * chunk := by
        rw [Nat.add_mul, Nat.one_mul]; omega
      rw [h1, h2]
    rw [hshift]
    have hrem : rem - chunk ≤ m * chunk := by
      rw [Nat.add_mul, Nat.one_mul] at hle
      omega
    have ihm := ih (base + chunk) (rem - chunk) hrem
    rw [ihm]
    by_cases hc : chunk ≤ rem
    · have hmin : Nat.min chunk rem = chunk := by unfold Nat.min; simp [hc]
      rw [hmin]
      have hsplit : mapRangeOffset f base rem =
          mapRangeOffset f base chunk ++ mapRangeOffset f (base + chunk) (rem - chunk) := by
        rw [← mapRangeOffset_add, Nat.add_sub_of_le hc]
      exact hsplit.symm
    · have hlt : rem ≤ chunk := by omega
      have hmin : Nat.min chunk rem = rem := Nat.min_eq_right hlt
      rw [hmin, show rem - chunk = 0 from by omega]
      simp [mapRangeOffset]

theorem csr_spmv_chunk_partition_exact_proof (c : CsrSpec) (chunk : Nat)
    (hchunk : 0 < chunk) (x : List Rat) :
    csrChunkedSpmv c chunk x = csrSpmv c x := by
  unfold csrChunkedSpmv csrSpmv csrRowsInto
  have hmod : c.nrows % chunk < chunk := Nat.mod_lt _ hchunk
  have hdiv : (c.nrows / chunk) * chunk + c.nrows % chunk = c.nrows := by
    rw [Nat.mul_comm]
    exact Nat.div_add_mod c.nrows chunk
  have hcover : c.nrows ≤ chunkCount c.nrows chunk * chunk := by
    unfold chunkCount
    by_cases hz : c.nrows = 0
    · simp [hz]
    · have hlt : c.nrows - 1 < c.nrows := by omega
      have hdiv2 : ((c.nrows + chunk - 1) / chunk) * chunk + (c.nrows + chunk - 1) % chunk = c.nrows + chunk - 1 := by
        rw [Nat.mul_comm]
        exact Nat.div_add_mod (c.nrows + chunk - 1) chunk
      have hmod2 : (c.nrows + chunk - 1) % chunk < chunk := Nat.mod_lt _ hchunk
      omega
  have hgoal := flatten_chunk_eq (csrRowSpmv c x) chunk (chunkCount c.nrows chunk) hchunk 0 c.nrows hcover
  simpa [mapRangeOffset] using hgoal

/-! ## `Triplets::to_csr` Correctness & Exact Row Sums -/

private theorem natAt_append_left {xs ys : List Nat} {i : Nat} (hi : i < xs.length) :
    natAt (xs ++ ys) i = natAt xs i := by
  induction xs generalizing i with
  | nil => simp at hi
  | cons x xs ih =>
    cases i with
    | zero => rfl
    | succ i =>
      simp only [List.length_cons] at hi
      exact ih (by omega)

private theorem natAt_append_right {xs ys : List Nat} {i : Nat} (hi : xs.length ≤ i) :
    natAt (xs ++ ys) i = natAt ys (i - xs.length) := by
  induction xs generalizing i with
  | nil => simp [Nat.sub_zero]
  | cons x xs ih =>
    cases i with
    | zero => simp at hi
    | succ i =>
      simp only [List.length_cons] at hi
      change natAt (xs ++ ys) i = natAt ys ((i + 1) - (xs.length + 1))
      rw [Nat.succ_sub_succ]
      exact ih (by omega)

private theorem ratAt_append_left {xs ys : List Rat} {i : Nat} (hi : i < xs.length) :
    ratAt (xs ++ ys) i = ratAt xs i := by
  induction xs generalizing i with
  | nil => simp at hi
  | cons x xs ih =>
    cases i with
    | zero => rfl
    | succ i =>
      simp only [List.length_cons] at hi
      exact ih (by omega)

private theorem ratAt_append_right {xs ys : List Rat} {i : Nat} (hi : xs.length ≤ i) :
    ratAt (xs ++ ys) i = ratAt ys (i - xs.length) := by
  induction xs generalizing i with
  | nil => simp [Nat.sub_zero]
  | cons x xs ih =>
    cases i with
    | zero => simp at hi
    | succ i =>
      simp only [List.length_cons] at hi
      change ratAt (xs ++ ys) i = ratAt ys ((i + 1) - (xs.length + 1))
      rw [Nat.succ_sub_succ]
      exact ih (by omega)

private theorem flattenLists_map_fst {α β : Type} (ls : List (List (α × β))) :
    (flattenLists ls).map Prod.fst = flattenLists (ls.map (List.map Prod.fst)) := by
  induction ls with
  | nil => rfl
  | cons l ls ih => simp [flattenLists, List.map_append, ih]

private theorem flattenLists_map_snd {α β : Type} (ls : List (List (α × β))) :
    (flattenLists ls).map Prod.snd = flattenLists (ls.map (List.map Prod.snd)) := by
  induction ls with
  | nil => rfl
  | cons l ls ih => simp [flattenLists, List.map_append, ih]

private def strictSortedLb (lb : Nat) : List Nat → Prop
  | [] => True
  | c :: cs => lb < c ∧ strictSortedLb c cs

private theorem strictSorted_iff_cons (c : Nat) (cs : List Nat) :
    strictSorted (c :: cs) ↔ strictSortedLb c cs := by
  induction cs generalizing c with
  | nil => simp [strictSorted, strictSortedLb]
  | cons d ds ih =>
    simp only [strictSorted, strictSortedLb]
    exact and_congr Iff.rfl (ih d)

private theorem mergeCol_strictSortedLb (lb col : Nat) (val : Rat) (hlb : lb < col)
    (ps : List (Nat × Rat)) (hs : strictSortedLb lb (ps.map Prod.fst)) :
    strictSortedLb lb ((mergeCol col val ps).map Prod.fst) := by
  induction ps generalizing lb with
  | nil =>
    simp [mergeCol, strictSortedLb, hlb]
  | cons p ps ih =>
    rcases p with ⟨c, v⟩
    simp only [List.map_cons, strictSortedLb] at hs
    dsimp only [mergeCol]
    split
    · rename_i hlt
      simp only [List.map_cons, strictSortedLb]
      exact ⟨hlb, hlt, hs.2⟩
    · split
      · simp only [List.map_cons, strictSortedLb]
        exact ⟨hs.1, hs.2⟩
      · rename_i hlt hne
        have hgt : c < col := by
          have : col ≠ c := fun heq => hne (beq_iff_eq.mpr heq)
          omega
        simp only [List.map_cons, strictSortedLb]
        exact ⟨hs.1, ih c hgt hs.2⟩

private theorem mergeCol_strictSorted (col : Nat) (val : Rat) (ps : List (Nat × Rat))
    (hs : strictSorted (ps.map Prod.fst)) :
    strictSorted ((mergeCol col val ps).map Prod.fst) := by
  cases ps with
  | nil => simp [mergeCol, strictSorted]
  | cons p ps =>
    rcases p with ⟨c, v⟩
    dsimp only [mergeCol]
    split
    · rename_i hlt
      rw [List.map_cons, List.map_cons, strictSorted]
      exact ⟨hlt, hs⟩
    · split
      · simpa [List.map_cons] using hs
      · rename_i hlt hne
        have hgt : c < col := by
          have : col ≠ c := fun heq => hne (beq_iff_eq.mpr heq)
          omega
        rw [List.map_cons, strictSorted_iff_cons] at hs ⊢
        exact mergeCol_strictSortedLb c col val hgt ps hs

private theorem buildRowPairs_strictSorted (r : Nat) (ts : List Triplet) :
    strictSorted ((buildRowPairs r ts).map Prod.fst) := by
  induction ts with
  | nil => simp [buildRowPairs, strictSorted]
  | cons t ts ih =>
    dsimp only [buildRowPairs]
    split
    · exact mergeCol_strictSorted t.col t.val (buildRowPairs r ts) ih
    · exact ih

private theorem mergeCol_col_lt (ncols col : Nat) (val : Rat) (hcol : col < ncols)
    (ps : List (Nat × Rat)) (hps : ∀ p ∈ ps, p.1 < ncols) :
    ∀ p ∈ mergeCol col val ps, p.1 < ncols := by
  induction ps with
  | nil =>
    intro p hp
    simp only [mergeCol, List.mem_singleton] at hp
    subst hp
    exact hcol
  | cons hd tl ih =>
    rcases hd with ⟨c, v⟩
    have hhd : c < ncols := hps (c, v) (List.mem_cons_self ..)
    have htl : ∀ p ∈ tl, p.1 < ncols := fun p hp => hps p (List.mem_cons_of_mem _ hp)
    dsimp only [mergeCol]
    split
    · intro p hp
      rcases List.mem_cons.mp hp with rfl | hp'
      · exact hcol
      · rcases List.mem_cons.mp hp' with rfl | hp''
        · exact hhd
        · exact htl p hp''
    · split
      · intro p hp
        rcases List.mem_cons.mp hp with rfl | hp'
        · exact hhd
        · exact htl p hp'
      · intro p hp
        rcases List.mem_cons.mp hp with rfl | hp'
        · exact hhd
        · exact ih htl p hp'

private theorem buildRowPairs_col_lt (nrows ncols r : Nat) (ts : List Triplet)
    (ht : TripletsInRange nrows ncols ts) :
    ∀ p ∈ buildRowPairs r ts, p.1 < ncols := by
  induction ts with
  | nil =>
    intro p hp
    simp [buildRowPairs] at hp
  | cons t ts ih =>
    have ht_hd : t.row < nrows ∧ t.col < ncols := ht t (List.mem_cons_self ..)
    have ht_tl : TripletsInRange nrows ncols ts := fun u hu => ht u (List.mem_cons_of_mem _ hu)
    dsimp only [buildRowPairs]
    split
    · exact mergeCol_col_lt ncols t.col t.val ht_hd.2 _ (ih ht_tl)
    · exact ih ht_tl

private def pairsDot (x : List Rat) : List (Nat × Rat) → Rat
  | [] => 0
  | (c, v) :: ps => pairsDot x ps + v * ratAt x c

private theorem pairsDot_mergeCol (col : Nat) (val : Rat) (x : List Rat) (ps : List (Nat × Rat)) :
    pairsDot x (mergeCol col val ps) = pairsDot x ps + val * ratAt x col := by
  induction ps with
  | nil =>
    simp [mergeCol, pairsDot]
  | cons hd tl ih =>
    rcases hd with ⟨c, v⟩
    dsimp only [mergeCol]
    split
    · simp only [pairsDot]
    · split
      · rename_i _ hceq
        have heq : col = c := beq_iff_eq.mp hceq
        subst heq
        simp only [pairsDot]
        grind
      · simp only [pairsDot]
        rw [ih]
        grind

private theorem buildRowPairs_dot (r : Nat) (ts : List Triplet) (x : List Rat) :
    pairsDot x (buildRowPairs r ts) = tripletRowDot r ts x := by
  induction ts with
  | nil =>
    simp [buildRowPairs, pairsDot, tripletRowDot]
  | cons t ts ih =>
    dsimp only [buildRowPairs, tripletRowDot]
    by_cases hr : t.row = r
    · have hbeq : (t.row == r) = true := beq_iff_eq.mpr hr
      simp [hbeq, pairsDot_mergeCol, ih]
    · have hbeq : (t.row == r) = false := beq_false_of_ne hr
      simp [hbeq, ih]
      grind

private theorem prefixSumsAux_length (acc : Nat) (ls : List Nat) :
    (prefixSumsAux acc ls).length = ls.length + 1 := by
  induction ls generalizing acc with
  | nil => rfl
  | cons l ls ih =>
    simp only [prefixSumsAux, List.length_cons]
    rw [ih (acc + l)]

private theorem prefixSumsAux_zero_eq (acc : Nat) (ls : List Nat) :
    natAt (prefixSumsAux acc ls) 0 = acc := by
  cases ls <;> rfl

private theorem prefixSumsAux_mono_step (ls : List Nat) :
    ∀ acc i : Nat, i < ls.length →
      natAt (prefixSumsAux acc ls) i ≤ natAt (prefixSumsAux acc ls) (i + 1) ∧
      natAt (prefixSumsAux acc ls) (i + 1) - natAt (prefixSumsAux acc ls) i = natAt ls i := by
  induction ls with
  | nil =>
    intro acc i hi
    simp at hi
  | cons l ls ih =>
    intro acc i hi
    cases i with
    | zero =>
      simp only [prefixSumsAux, natAt, prefixSumsAux_zero_eq]
      omega
    | succ i =>
      simp only [List.length_cons] at hi
      exact ih (acc + l) i (by omega)

private theorem prefixSumsAux_last (rowLists : List (List (Nat × Rat))) :
    ∀ acc : Nat,
      natAt (prefixSumsAux acc (rowLists.map List.length)) rowLists.length =
        acc + (flattenLists rowLists).length := by
  induction rowLists with
  | nil =>
    intro acc
    rfl
  | cons xs rest ih =>
    intro acc
    simp only [List.map_cons, List.length_cons, prefixSumsAux, natAt, flattenLists, List.length_append]
    rw [ih (acc + xs.length)]
    omega

private theorem prefixSumsAux_ge (ls : List Nat) :
    ∀ acc i : Nat, i ≤ ls.length → acc ≤ natAt (prefixSumsAux acc ls) i := by
  induction ls with
  | nil =>
    intro acc i hi
    simp only [List.length_nil] at hi
    have hz : i = 0 := by omega
    subst hz
    simp [prefixSumsAux, natAt]
  | cons l ls ih =>
    intro acc i hi
    cases i with
    | zero =>
      simp [prefixSumsAux, natAt]
    | succ i =>
      simp only [List.length_cons] at hi
      have h1 := ih (acc + l) i (by omega)
      simp only [prefixSumsAux, natAt]
      omega

private def rowAt {α : Type} : List (List α) → Nat → List α
  | [], _ => []
  | xs :: _, 0 => xs
  | _ :: rest, i + 1 => rowAt rest i

private theorem drop_append_add {α : Type} (xs ys : List α) (d : Nat) :
    (xs ++ ys).drop (xs.length + d) = ys.drop d := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.length_cons, List.cons_append]
    rw [show xs.length + 1 + d = (xs.length + d) + 1 from by omega]
    exact ih

private theorem take_append_exact {α : Type} (xs ys : List α) :
    (xs ++ ys).take xs.length = xs := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih]

private theorem row_slice_at_eq (rowLists : List (List Nat)) :
    ∀ acc i : Nat, i < rowLists.length →
      sliceList (flattenLists rowLists)
        (natAt (prefixSumsAux acc (rowLists.map List.length)) i - acc)
        (natAt (prefixSumsAux acc (rowLists.map List.length)) (i + 1) - acc) =
      rowAt rowLists i := by
  induction rowLists with
  | nil =>
    intro acc i hi
    simp at hi
  | cons xs rest ih =>
    intro acc i hi
    cases i with
    | zero =>
      simp only [rowAt, sliceList, List.map_cons, prefixSumsAux, natAt, prefixSumsAux_zero_eq]
      rw [Nat.sub_self, show acc + xs.length - acc = xs.length from by omega, Nat.sub_zero,
        List.drop_zero, flattenLists, take_append_exact]
    | succ i =>
      simp only [List.length_cons] at hi
      have hi' : i < rest.length := by omega
      have hge1 : acc + xs.length ≤
          natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i :=
        prefixSumsAux_ge (rest.map List.length) (acc + xs.length) i (by simp; omega)
      have hge2 : acc + xs.length ≤
          natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) (i + 1) :=
        prefixSumsAux_ge (rest.map List.length) (acc + xs.length) (i + 1) (by simp; omega)
      have hmono := (prefixSumsAux_mono_step (rest.map List.length) (acc + xs.length) i
        (by simp; exact hi')).1
      have hsub :
          (natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) (i + 1) - acc) -
          (natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i - acc) =
          natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) (i + 1) -
          natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i := by omega
      have hdrop :
          natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i - acc =
          xs.length + (natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i -
            (acc + xs.length)) := by omega
      simp only [rowAt, sliceList, List.map_cons, prefixSumsAux, natAt, flattenLists]
      rw [hsub, hdrop, drop_append_add]
      have ih_eq := ih (acc + xs.length) i hi'
      simp only [sliceList] at ih_eq
      rw [show natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) (i + 1) -
            (acc + xs.length) -
            (natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i -
            (acc + xs.length)) =
            natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) (i + 1) -
            natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i from by omega] at ih_eq
      exact ih_eq

private theorem flatten_row_elem_eq (rowLists : List (List (Nat × Rat))) :
    ∀ acc i k : Nat, i < rowLists.length → k < (rowAt rowLists i).length →
      let lo := natAt (prefixSumsAux acc (rowLists.map List.length)) i - acc
      natAt ((flattenLists rowLists).map Prod.fst) (lo + k) =
        natAt ((rowAt rowLists i).map Prod.fst) k ∧
      ratAt ((flattenLists rowLists).map Prod.snd) (lo + k) =
        ratAt ((rowAt rowLists i).map Prod.snd) k := by
  induction rowLists with
  | nil =>
    intro acc i _ hi _
    simp at hi
  | cons xs rest ih =>
    intro acc i k hi hk
    cases i with
    | zero =>
      simp only [rowAt, List.map_cons, prefixSumsAux, natAt, Nat.sub_self, Nat.zero_add,
        flattenLists, List.map_append] at hk ⊢
      have hkf : k < (xs.map Prod.fst).length := by simp [hk]
      have hks : k < (xs.map Prod.snd).length := by simp [hk]
      exact ⟨natAt_append_left hkf, ratAt_append_left hks⟩
    | succ i =>
      simp only [List.length_cons] at hi
      have hi' : i < rest.length := by omega
      have hk' : k < (rowAt rest i).length := by simpa [rowAt] using hk
      have hge := prefixSumsAux_ge (rest.map List.length) (acc + xs.length) i (by simp; omega)
      have hlo :
          (natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i - acc) + k =
          xs.length + ((natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i -
            (acc + xs.length)) + k) := by omega
      have hih := ih (acc + xs.length) i k hi' hk'
      simp only [rowAt, List.map_cons, prefixSumsAux, natAt, flattenLists, List.map_append]
      rw [hlo]
      have hf_ge : (xs.map Prod.fst).length ≤
          xs.length + ((natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i -
            (acc + xs.length)) + k) := by simp
      have hs_ge : (xs.map Prod.snd).length ≤
          xs.length + ((natAt (prefixSumsAux (acc + xs.length) (rest.map List.length)) i -
            (acc + xs.length)) + k) := by simp
      rw [natAt_append_right hf_ge, ratAt_append_right hs_ge]
      simp only [List.length_map, show ∀ m, xs.length + m - xs.length = m from fun m => by omega]
      exact hih

private theorem pair_at_mem (ps : List (Nat × Rat)) :
    ∀ k : Nat, k < ps.length →
      (natAt (ps.map Prod.fst) k, ratAt (ps.map Prod.snd) k) ∈ ps := by
  induction ps with
  | nil =>
    intro k hk
    simp at hk
  | cons p ps ih =>
    intro k hk
    cases k with
    | zero =>
      simp only [natAt, ratAt, List.map_cons]
      rcases p with ⟨a, b⟩
      exact List.mem_cons_self ..
    | succ k =>
      simp only [List.length_cons] at hk
      exact List.mem_cons_of_mem _ (ih k (by omega))

private theorem dotRange_congr (i1 i2 : List Nat) (v1 v2 x : List Rat) (lo1 lo2 n : Nat)
    (hi : ∀ k : Nat, k < n → natAt i1 (lo1 + k) = natAt i2 (lo2 + k))
    (hv : ∀ k : Nat, k < n → ratAt v1 (lo1 + k) = ratAt v2 (lo2 + k)) :
    dotRange i1 v1 x lo1 n = dotRange i2 v2 x lo2 n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [dotRange]
    have hprev := ih (fun k hk => hi k (by omega)) (fun k hk => hv k (by omega))
    rw [hprev, hi n (Nat.lt_succ_self _), hv n (Nat.lt_succ_self _)]

private theorem dotRange_cons_zero (c : Nat) (cs : List Nat) (v : Rat) (vs x : List Rat) (k : Nat) :
    dotRange (c :: cs) (v :: vs) x 0 (k + 1) =
      dotRange cs vs x 0 k + v * ratAt x c := by
  induction k with
  | zero =>
    simp [dotRange, natAt, ratAt]
  | succ k ih =>
    simp only [dotRange, Nat.zero_add] at ih ⊢
    rw [ih]
    have hc : natAt (c :: cs) (k + 1) = natAt cs k := rfl
    have hv : ratAt (v :: vs) (k + 1) = ratAt vs k := rfl
    rw [hc, hv]
    grind

private theorem dotRange_eq_pairsDot (x : List Rat) (ps : List (Nat × Rat)) :
    dotRange (ps.map Prod.fst) (ps.map Prod.snd) x 0 ps.length = pairsDot x ps := by
  induction ps with
  | nil => rfl
  | cons p ps ih =>
    rcases p with ⟨c, v⟩
    simp only [List.map_cons, List.length_cons, pairsDot]
    rw [dotRange_cons_zero, ih]

private theorem rowAt_range_map {α : Type} (f : Nat → List α) (n : Nat) :
    ∀ r : Nat, r < n → rowAt ((List.range n).map f) r = f r := by
  intro r hr
  induction n generalizing r f with
  | zero => simp at hr
  | succ n ih =>
    rw [range_succ_shift, List.map_cons]
    cases r with
    | zero => rfl
    | succ r =>
      simp only [rowAt, List.map_map]
      exact ih (fun x => f (x + 1)) r (by omega)

private theorem rowAt_map_fst (rowLists : List (List (Nat × Rat))) (r : Nat) :
    rowAt (rowLists.map (List.map Prod.fst)) r = (rowAt rowLists r).map Prod.fst := by
  induction rowLists generalizing r with
  | nil => rfl
  | cons _ _ ih =>
    cases r with
    | zero => rfl
    | succ r => exact ih r

theorem csr_from_triplets_valid_and_sorted_proof
    (nrows ncols : Nat) (ts : List Triplet) (ht : TripletsInRange nrows ncols ts) :
    let c := csrFromTriplets nrows ncols ts
    CsrValid c ∧
    hasSortedUniqueRows c ∧
    (∀ x : List Rat, ∀ r : Nat, r < nrows → csrRowSpmv c x r = tripletRowDot r ts x) := by
  dsimp only
  let rowLists := (List.range nrows).map (fun r => buildRowPairs r ts)
  let c := csrFromTriplets nrows ncols ts
  have hlen_rl : rowLists.length = nrows := by simp [rowLists]
  have h_len_indptr : c.indptr.length = nrows + 1 := by
    change (prefixSumsAux 0 (rowLists.map List.length)).length = nrows + 1
    rw [prefixSumsAux_length, List.length_map, hlen_rl]
  have h_zero_indptr : natAt c.indptr 0 = 0 := by
    change natAt (prefixSumsAux 0 (rowLists.map List.length)) 0 = 0
    exact prefixSumsAux_zero_eq 0 _
  have h_mono_indptr : ∀ i : Nat, i < nrows → natAt c.indptr i ≤ natAt c.indptr (i + 1) := by
    intro i hi
    exact (prefixSumsAux_mono_step (rowLists.map List.length) 0 i (by simp [hlen_rl, hi])).1
  have h_last_indptr : natAt c.indptr nrows = c.indices.length := by
    change natAt (prefixSumsAux 0 (rowLists.map List.length)) nrows =
      ((flattenLists rowLists).map Prod.fst).length
    rw [List.length_map, ← hlen_rl, prefixSumsAux_last rowLists 0, Nat.zero_add]
  have h_eq_iv : c.indices.length = c.values.length := by
    change ((flattenLists rowLists).map Prod.fst).length = ((flattenLists rowLists).map Prod.snd).length
    simp only [List.length_map]
  have h_row_step : ∀ row : Nat, row < nrows →
      natAt c.indptr (row + 1) - natAt c.indptr row = (rowAt rowLists row).length := by
    intro row hrow
    have hs := (prefixSumsAux_mono_step (rowLists.map List.length) 0 row
      (by simp [hlen_rl, hrow])).2
    have hm : natAt (rowLists.map List.length) row = (rowAt rowLists row).length := by
      clear hs
      induction rowLists generalizing row with
      | nil => simp [rowAt, natAt]
      | cons xs rest ih =>
        cases row with
        | zero => rfl
        | succ row => exact ih row (by omega)
    change natAt (prefixSumsAux 0 (rowLists.map List.length)) (row + 1) -
      natAt (prefixSumsAux 0 (rowLists.map List.length)) row = (rowAt rowLists row).length
    rw [hs, hm]
  have h_cols_lt : ∀ row : Nat, row < nrows → ∀ p : Nat,
      natAt c.indptr row ≤ p → p < natAt c.indptr (row + 1) →
      natAt c.indices p < ncols := by
    intro row hrow p hp1 hp2
    have hrlen : row < rowLists.length := by simpa [hlen_rl] using hrow
    have hdiff : p - natAt c.indptr row < (rowAt rowLists row).length := by
      rw [← h_row_step row hrow]; omega
    have hidx_eq : p = (natAt (prefixSumsAux 0 (rowLists.map List.length)) row - 0) +
        (p - natAt c.indptr row) := by
      change p = (natAt c.indptr row - 0) + (p - natAt c.indptr row)
      omega
    have hel := (flatten_row_elem_eq rowLists 0 row (p - natAt c.indptr row) hrlen hdiff).1
    change natAt ((flattenLists rowLists).map Prod.fst) p < ncols
    rw [hidx_eq, hel, rowAt_range_map _ nrows row hrow]
    have hmem := pair_at_mem (rowAt rowLists row) (p - natAt c.indptr row) hdiff
    have hrl_eq : rowAt rowLists row = buildRowPairs row ts := rowAt_range_map _ nrows row hrow
    rw [hrl_eq] at hmem
    exact buildRowPairs_col_lt nrows ncols row ts ht _ hmem
  refine ⟨⟨h_len_indptr, h_zero_indptr, h_mono_indptr, h_last_indptr, h_eq_iv, h_cols_lt⟩, ?_, ?_⟩
  · intro row hrow
    have hrow' : row < nrows := hrow
    have hrlen : row < rowLists.length := by simpa [hlen_rl] using hrow'
    have hsl : rowIndices c row = (rowAt rowLists row).map Prod.fst := by
      unfold rowIndices
      have hmap_len : (rowLists.map (List.map Prod.fst)).map List.length = rowLists.map List.length := by
        simp [List.map_map, Function.comp]
      have hrl_fst : row < (rowLists.map (List.map Prod.fst)).length := by simp [hrlen]
      have heq := row_slice_at_eq (rowLists.map (List.map Prod.fst)) 0 row hrl_fst
      simp only [hmap_len, Nat.sub_zero] at heq
      change sliceList ((flattenLists rowLists).map Prod.fst)
          (natAt (prefixSumsAux 0 (rowLists.map List.length)) row)
          (natAt (prefixSumsAux 0 (rowLists.map List.length)) (row + 1)) =
        (rowAt rowLists row).map Prod.fst
      rw [flattenLists_map_fst, heq, rowAt_map_fst]
    rw [hsl, rowAt_range_map (fun r => buildRowPairs r ts) nrows row hrow']
    exact buildRowPairs_strictSorted row ts
  · intro x r hr
    have hrlen : r < rowLists.length := by simpa [hlen_rl] using hr
    unfold csrRowSpmv
    have hdiff : natAt c.indptr (r + 1) - natAt c.indptr r = (rowAt rowLists r).length :=
      h_row_step r hr
    rw [hdiff]
    have hcongr :
        dotRange c.indices c.values x (natAt c.indptr r) (rowAt rowLists r).length =
          dotRange ((rowAt rowLists r).map Prod.fst) ((rowAt rowLists r).map Prod.snd) x 0
            (rowAt rowLists r).length := by
      apply dotRange_congr
      · intro k hk
        have hel := (flatten_row_elem_eq rowLists 0 r k hrlen hk).1
        simpa [c, csrFromTriplets, rowLists, Nat.sub_zero, Nat.zero_add] using hel
      · intro k hk
        have hel := (flatten_row_elem_eq rowLists 0 r k hrlen hk).2
        simpa [c, csrFromTriplets, rowLists, Nat.sub_zero, Nat.zero_add] using hel
    rw [hcongr, dotRange_eq_pairsDot,
      rowAt_range_map (fun r => buildRowPairs r ts) nrows r hr,
      buildRowPairs_dot]

end NyxCore.Proofs.Linalg
