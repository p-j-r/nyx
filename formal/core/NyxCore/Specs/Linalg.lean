-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

/-!
# Unbounded Linear Algebra Specification (`NyxCore.Specs.Linalg`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero Mathlib,
zero `Arm64`/`ProofLib`).
Models unbounded `femcore::linalg::par::RawCols` disjoint column-tile indexing and
`femcore::linalg::csr::{Csr, Triplets}` validity, unchecked indexing safety, chunked SpMV
determinism, and triplet-to-CSR assembly (`csr.rs`, `assembly.rs`, `par.rs`).
-/

namespace NyxCore.Specs.Linalg

/-! ## Total List Helpers -/

def natAt : List Nat → Nat → Nat
  | [], _ => 0
  | x :: _, 0 => x
  | _ :: xs, i + 1 => natAt xs i

def ratAt : List Rat → Nat → Rat
  | [], _ => 0
  | x :: _, 0 => x
  | _ :: xs, i + 1 => ratAt xs i

def sliceList {α : Type} (xs : List α) (lo hi : Nat) : List α :=
  (xs.drop lo).take (hi - lo)

def flattenLists {α : Type} : List (List α) → List α
  | [] => []
  | xs :: xss => xs ++ flattenLists xss

/-! ## `RawCols` Disjoint Column-Major Tiling -/

structure RawColsSpec where
  n      : Nat
  ncols  : Nat
  bufLen : Nat
  wf     : n * ncols ≤ bufLen

structure Tile where
  col   : Nat
  start : Nat
  stop  : Nat
  deriving DecidableEq, Repr

@[inline] def tileIdx (n c r : Nat) : Nat :=
  c * n + r

def TileInBounds (rc : RawColsSpec) (t : Tile) : Prop :=
  t.col < rc.ncols ∧ t.start ≤ t.stop ∧ t.stop ≤ rc.n

def TilesDisjoint (t1 t2 : Tile) : Prop :=
  t1.col ≠ t2.col ∨ t1.stop ≤ t2.start ∨ t2.stop ≤ t1.start

/-- Synthetic mutation allowing a 1-row overlap when columns match (`stop <= start + 1`). -/
def TilesDisjointMutated (t1 t2 : Tile) : Prop :=
  t1.col ≠ t2.col ∨ t1.stop ≤ t2.start + 1 ∨ t2.stop ≤ t1.start + 1

def RawColsMutatedDisjoint : Prop :=
  ∀ (rc : RawColsSpec) (t1 t2 : Tile) (r1 r2 : Nat),
    TileInBounds rc t1 → TileInBounds rc t2 → TilesDisjointMutated t1 t2 →
    t1.start ≤ r1 → r1 < t1.stop → t2.start ≤ r2 → r2 < t2.stop →
    tileIdx rc.n t1.col r1 ≠ tileIdx rc.n t2.col r2

def chunkCount (n chunk : Nat) : Nat :=
  (n + chunk - 1) / chunk

def chunkTile (n chunk col k : Nat) : Tile :=
  ⟨col, k * chunk, Nat.min n ((k + 1) * chunk)⟩

/-! ## `Csr` & `Triplets` Specification -/

structure CsrSpec where
  nrows   : Nat
  ncols   : Nat
  indptr  : List Nat
  indices : List Nat
  values  : List Rat
  deriving DecidableEq, Repr

/-- Exact structural invariant enforced by `Csr::try_new` (`csr.rs:58-85`). -/
def CsrValid (c : CsrSpec) : Prop :=
  c.indptr.length = c.nrows + 1 ∧
  natAt c.indptr 0 = 0 ∧
  (∀ i : Nat, i < c.nrows → natAt c.indptr i ≤ natAt c.indptr (i + 1)) ∧
  natAt c.indptr c.nrows = c.indices.length ∧
  c.indices.length = c.values.length ∧
  (∀ row : Nat, row < c.nrows → ∀ p : Nat,
    natAt c.indptr row ≤ p → p < natAt c.indptr (row + 1) →
    natAt c.indices p < c.ncols)

/-- Synthetic mutation weakening `try_new`'s column check from `< ncols` to `≤ ncols`. -/
def CsrValidMutated (c : CsrSpec) : Prop :=
  c.indptr.length = c.nrows + 1 ∧
  natAt c.indptr 0 = 0 ∧
  (∀ i : Nat, i < c.nrows → natAt c.indptr i ≤ natAt c.indptr (i + 1)) ∧
  natAt c.indptr c.nrows = c.indices.length ∧
  c.indices.length = c.values.length ∧
  (∀ row : Nat, row < c.nrows → ∀ p : Nat,
    natAt c.indptr row ≤ p → p < natAt c.indptr (row + 1) →
    natAt c.indices p ≤ c.ncols)

def CsrMutatedBoundsSafe : Prop :=
  ∀ (c : CsrSpec) (x : List Rat),
    CsrValidMutated c → x.length = c.ncols →
    ∀ row : Nat, row < c.nrows → ∀ p : Nat,
      natAt c.indptr row ≤ p → p < natAt c.indptr (row + 1) →
      natAt c.indices p < x.length

def strictSorted : List Nat → Prop
  | [] => True
  | [_] => True
  | a :: b :: rest => a < b ∧ strictSorted (b :: rest)

def rowIndices (c : CsrSpec) (row : Nat) : List Nat :=
  sliceList c.indices (natAt c.indptr row) (natAt c.indptr (row + 1))

def hasSortedUniqueRows (c : CsrSpec) : Prop :=
  ∀ row : Nat, row < c.nrows → strictSorted (rowIndices c row)

def dotRange (indices : List Nat) (values x : List Rat) (lo : Nat) : Nat → Rat
  | 0 => 0
  | k + 1 =>
    dotRange indices values x lo k +
      ratAt values (lo + k) * ratAt x (natAt indices (lo + k))

def csrRowSpmv (c : CsrSpec) (x : List Rat) (row : Nat) : Rat :=
  dotRange c.indices c.values x (natAt c.indptr row)
    (natAt c.indptr (row + 1) - natAt c.indptr row)

def csrSpmv (c : CsrSpec) (x : List Rat) : List Rat :=
  (List.range c.nrows).map (csrRowSpmv c x)

def csrRowsInto (c : CsrSpec) (start len : Nat) (x : List Rat) : List Rat :=
  (List.range len).map (fun k => csrRowSpmv c x (start + k))

def csrChunkedSpmv (c : CsrSpec) (chunk : Nat) (x : List Rat) : List Rat :=
  flattenLists ((List.range (chunkCount c.nrows chunk)).map fun ch =>
    let start := ch * chunk
    csrRowsInto c start (Nat.min chunk (c.nrows - start)) x)

structure Triplet where
  row : Nat
  col : Nat
  val : Rat
  deriving DecidableEq, Repr

def TripletsInRange (nrows ncols : Nat) (ts : List Triplet) : Prop :=
  ∀ t ∈ ts, t.row < nrows ∧ t.col < ncols

def mergeCol (col : Nat) (val : Rat) : List (Nat × Rat) → List (Nat × Rat)
  | [] => [(col, val)]
  | (c, v) :: rest =>
    if col < c then (col, val) :: (c, v) :: rest
    else if col == c then (c, v + val) :: rest
    else (c, v) :: mergeCol col val rest

def buildRowPairs (r : Nat) : List Triplet → List (Nat × Rat)
  | [] => []
  | t :: ts =>
    let tail := buildRowPairs r ts
    if t.row == r then mergeCol t.col t.val tail else tail

def prefixSumsAux (acc : Nat) : List Nat → List Nat
  | [] => [acc]
  | l :: ls => acc :: prefixSumsAux (acc + l) ls

/-- Pure functional reference model of `Triplets::to_csr` (`assembly.rs:97-130`). -/
def csrFromTriplets (nrows ncols : Nat) (ts : List Triplet) : CsrSpec :=
  let rowLists := (List.range nrows).map (fun r => buildRowPairs r ts)
  let pairs := flattenLists rowLists
  { nrows := nrows
  , ncols := ncols
  , indptr := prefixSumsAux 0 (rowLists.map List.length)
  , indices := pairs.map Prod.fst
  , values := pairs.map Prod.snd }

def tripletRowDot (r : Nat) : List Triplet → List Rat → Rat
  | [], _ => 0
  | t :: ts, x =>
    tripletRowDot r ts x + (if t.row == r then t.val * ratAt x t.col else 0)

end NyxCore.Specs.Linalg
