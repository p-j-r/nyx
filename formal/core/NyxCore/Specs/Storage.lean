-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

/-!
# Track A1-pure Storage Budget Core Specification (`NyxCore.Specs.Storage`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero Mathlib,
zero `Arm64`/`ProofLib`).
Matches `crates/nyx-storage/src/budget_core.rs` (`BudgetErr` codes `1..6`, checked
64-bit arithmetic, permutation-invariant zero-dim handling, and negative-tail rejection).
-/

namespace NyxCore.Specs.Storage

abbrev errOk                : BitVec 8 := 0#8
abbrev errOverflow          : BitVec 8 := 1#8
abbrev errExceedsBudget     : BitVec 8 := 2#8
abbrev errNegativeDimension : BitVec 8 := 3#8
abbrev errInvalidRank       : BitVec 8 := 4#8
abbrev errModeOutOfBounds   : BitVec 8 := 5#8
abbrev errOverflowUsize     : BitVec 8 := 6#8

abbrev u64Mod  : Nat := 2 ^ 64
abbrev i64Sign : Nat := 2 ^ 63

@[inline] def i64IsNeg (x : BitVec 64) : Bool :=
  decide (i64Sign ≤ x.toNat)

@[inline] def clampNonNegI64 (x : BitVec 64) : BitVec 64 :=
  if i64IsNeg x then 0#64 else x

@[inline] def checkedAddU64 (a b : BitVec 64) : Option (BitVec 64) :=
  if a.toNat + b.toNat < u64Mod then some (BitVec.ofNat 64 (a.toNat + b.toNat)) else none

@[inline] def checkedMulU64 (a b : BitVec 64) : Option (BitVec 64) :=
  if a.toNat * b.toNat < u64Mod then some (BitVec.ofNat 64 (a.toNat * b.toNat)) else none

@[inline] def satMulU64 (a b : BitVec 64) : BitVec 64 :=
  if a.toNat * b.toNat < u64Mod then BitVec.ofNat 64 (a.toNat * b.toNat) else 0xFFFFFFFFFFFFFFFF#64

@[inline] def u64Min (a b : BitVec 64) : BitVec 64 :=
  if a.toNat ≤ b.toNat then a else b

@[inline] def u64Div (a b : BitVec 64) : BitVec 64 :=
  BitVec.ofNat 64 (a.toNat / b.toNat)

def shapeHasZero : List (BitVec 64) → Bool
  | [] => false
  | d :: ds => (d == 0#64) || shapeHasZero ds

def listProdNat : List (BitVec 64) → Nat
  | [] => 1
  | d :: ds => d.toNat * listProdNat ds

def shapeProdOpt (acc : BitVec 64) : List (BitVec 64) → Option (BitVec 64)
  | [] => some acc
  | d :: ds =>
    match checkedMulU64 acc d with
    | none => none
    | some next => shapeProdOpt next ds

/-- Pure spec for `budget_core::check_shape_budget_core`. -/
def checkShapeBudget (shape : List (BitVec 64)) (elemBytes maxDs : BitVec 64) :
    BitVec 8 × BitVec 64 :=
  if shapeHasZero shape then
    (errOk, 0#64)
  else
    match shapeProdOpt 1#64 shape with
    | none => (errOverflow, 0#64)
    | some elems =>
      match checkedMulU64 elems elemBytes with
      | none => (errOverflow, 0#64)
      | some bytes =>
        if maxDs.toNat < bytes.toNat then (errExceedsBudget, 0#64) else (errOk, elems)

/-- Pure spec for `budget_core::account_budget_bytes_core`. -/
def accountBudgetBytes (total add maxTotal : BitVec 64) : BitVec 8 × BitVec 64 :=
  match checkedAddU64 total add with
  | none => (errOverflow, 0#64)
  | some next =>
    if maxTotal.toNat < next.toNat then (errExceedsBudget, 0#64) else (errOk, next)

/-- Pure spec for `budget_core::validate_solution_count_core`. -/
def validateSolutionCount (rawN minBps maxSol fileBytes : BitVec 64) : BitVec 8 × BitVec 64 :=
  if i64IsNeg rawN then
    (errNegativeDimension, 0#64)
  else if maxSol.toNat < rawN.toNat then
    (errExceedsBudget, 0#64)
  else if 0 < minBps.toNat ∧ fileBytes.toNat < (satMulU64 rawN minBps).toNat then
    (errExceedsBudget, 0#64)
  else
    (errOk, rawN)

/-- Pure spec for `budget_core::capped_solution_capacity_core`. -/
def cappedSolutionCapacity (nSol maxSol fileBytes : BitVec 64) : BitVec 64 :=
  let fileCap := BitVec.ofNat 64 (fileBytes.toNat / 16)
  u64Min (u64Min (u64Min nSol maxSol) 4096#64) fileCap

/-- Pure spec for `budget_core::packed_5d_slice_bytes_core`. -/
def packed5dSliceBytes (s0 s1 s2 s3 s4 modeIdx maxDs : BitVec 64) :
    BitVec 8 × BitVec 64 × BitVec 64 :=
  if s0.toNat ≤ modeIdx.toNat then
    (errModeOutOfBounds, 0#64, 0#64)
  else if s1 == 0#64 || s2 == 0#64 || s3 == 0#64 || s4 == 0#64 then
    (errOk, 0#64, 0#64)
  else
    match checkedMulU64 s1 s2 with
    | none => (errOverflow, 0#64, 0#64)
    | some p12 =>
      match checkedMulU64 p12 s3 with
      | none => (errOverflow, 0#64, 0#64)
      | some p123 =>
        match checkedMulU64 p123 s4 with
        | none => (errOverflow, 0#64, 0#64)
        | some rowElems =>
          match checkedMulU64 rowElems 8#64 with
          | none => (errOverflow, 0#64, 0#64)
          | some rowBytes =>
            if maxDs.toNat < rowBytes.toNat then (errExceedsBudget, 0#64, 0#64)
            else (errOk, rowElems, rowBytes)

/-- Pure spec for `budget_core::packed_1d_slice_range_core`. -/
def packed1dSliceRange (flatLen t0 t1 t2 t3 modeIdx maxDs : BitVec 64) :
    BitVec 8 × BitVec 64 × BitVec 64 × BitVec 64 :=
  if i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3 then
    (errNegativeDimension, 0#64, 0#64, 0#64)
  else if t0 == 0#64 || t1 == 0#64 || t2 == 0#64 || t3 == 0#64 then
    (errOk, 0#64, 0#64, 0#64)
  else
    match checkedMulU64 t0 t1 with
    | none => (errOverflow, 0#64, 0#64, 0#64)
    | some p01 =>
      match checkedMulU64 p01 t2 with
      | none => (errOverflow, 0#64, 0#64, 0#64)
      | some p012 =>
        match checkedMulU64 p012 t3 with
        | none => (errOverflow, 0#64, 0#64, 0#64)
        | some modeElems =>
          match checkedMulU64 modeElems 8#64 with
          | none => (errOverflow, 0#64, 0#64, 0#64)
          | some modeBytes =>
            if maxDs.toNat < modeBytes.toNat then
              (errExceedsBudget, 0#64, 0#64, 0#64)
            else
              match checkedMulU64 modeIdx modeElems with
              | none => (errOverflow, 0#64, 0#64, 0#64)
              | some start =>
                match checkedAddU64 start modeElems with
                | none => (errOverflow, 0#64, 0#64, 0#64)
                | some sliceEnd =>
                  if flatLen.toNat < sliceEnd.toNat then
                    (errModeOutOfBounds, 0#64, 0#64, 0#64)
                  else
                    (errOk, modeElems, modeBytes, start)

/-- Synthetic buggy mutation: legacy `.max(0)` negative-tail clamp on `packed_1d_slice_range`. -/
def packed1dSliceRangeClamped (flatLen t0 t1 t2 t3 modeIdx maxDs : BitVec 64) :
    BitVec 8 × BitVec 64 × BitVec 64 × BitVec 64 :=
  packed1dSliceRange flatLen
    (clampNonNegI64 t0) (clampNonNegI64 t1) (clampNonNegI64 t2) (clampNonNegI64 t3)
    modeIdx maxDs

/-- Negative-tail rejection invariant violated by legacy `.max(0)` clamping. -/
def StorageNegTailRejectSpec
    (impl : BitVec 64 → BitVec 64 → BitVec 64 → BitVec 64 → BitVec 64 → BitVec 64 → BitVec 64 →
      BitVec 8 × BitVec 64 × BitVec 64 × BitVec 64) : Prop :=
  ∀ flatLen t0 t1 t2 t3 modeIdx maxDs : BitVec 64,
    (i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) = true →
    (impl flatLen t0 t1 t2 t3 modeIdx maxDs).1 = errNegativeDimension

/-- Pure spec for `budget_core::packed_shape_from_tail_core`. -/
def packedShapeFromTail (flatLen t0 t1 t2 t3 : BitVec 64) :
    BitVec 8 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 8 :=
  if i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3 then
    (errNegativeDimension, 0#64, 0#64, 0#64, 0#64, 0#64, 0#8)
  else
    match checkedMulU64 t0 t1 with
    | none => (errOverflow, 0#64, 0#64, 0#64, 0#64, 0#64, 0#8)
    | some p01 =>
      match checkedMulU64 p01 t2 with
      | none => (errOverflow, 0#64, 0#64, 0#64, 0#64, 0#64, 0#8)
      | some p012 =>
        match checkedMulU64 p012 t3 with
        | none => (errOverflow, 0#64, 0#64, 0#64, 0#64, 0#64, 0#8)
        | some modeElems =>
          if modeElems == 0#64 then
            (errOk, 0#64, t0, t1, t2, t3, 1#8)
          else
            (errOk, u64Div flatLen modeElems, t0, t1, t2, t3, 0#8)

end NyxCore.Specs.Storage
