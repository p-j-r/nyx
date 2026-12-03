-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxCore.Specs.Storage
import NyxBinary.GeneratedStorage.NyxFvStoragePlacedObj
import NyxBinary.GeneratedStorage.NyxFvStorageElfObj

/-!
# Track A1-pure Binary Specification for `nyx-fv-storage` (`NyxBinary.Specs.Storage`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero `ProofLib`,
zero `Mathlib`).
Defines layout-generic AArch64 ABI specifications (`MultiPlacedLib.subroutineOk`) for all 7
exported `nyx_fv_*` wrappers plus internal blocks `check_shape_budget_core` (Block 7) and
`packed_1d_slice_range_core` (Block 8) in `nyxFvStorageLib` (`../../Elf/nyx_fv_storage_cli.elf`).
-/

namespace NyxBinary.Specs.Storage

open Arm64 Arm64.Obj NyxCore.Specs.Storage

/-- Two contiguous little-endian `u64` words at `[p, p + 16)`. -/
@[inline] def u64PairAt (p : BitVec 64) (q : BitVec 64 × BitVec 64) : SepProp :=
  (p ↦₆₄ q.1) ∗ ((p + 8#64) ↦₆₄ q.2)

/-- Three contiguous little-endian `u64` words at `[p, p + 24)`. -/
@[inline] def u64TripleAt (p : BitVec 64) (t : BitVec 64 × BitVec 64 × BitVec 64) : SepProp :=
  (p ↦₆₄ t.1) ∗ ((p + 8#64) ↦₆₄ t.2.1) ∗ ((p + 16#64) ↦₆₄ t.2.2)

/-- Four contiguous little-endian `u64` words at `[p, p + 32)`. -/
@[inline] def u64QuadAt (p : BitVec 64) (q : BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64) : SepProp :=
  (p ↦₆₄ q.1) ∗ ((p + 8#64) ↦₆₄ q.2.1) ∗
    ((p + 16#64) ↦₆₄ q.2.2.1) ∗ ((p + 24#64) ↦₆₄ q.2.2.2)

/-- Five contiguous little-endian `u64` words at `[p, p + 40)`. -/
@[inline] def u64FiveAt (p : BitVec 64)
    (f : BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64) : SepProp :=
  (p ↦₆₄ f.1) ∗ ((p + 8#64) ↦₆₄ f.2.1) ∗ ((p + 16#64) ↦₆₄ f.2.2.1) ∗
    ((p + 24#64) ↦₆₄ f.2.2.2.1) ∗ ((p + 32#64) ↦₆₄ f.2.2.2.2)

/-- `Result<u64, BudgetErr>` (`16`-byte `sret`) layout written by `check_shape_budget_core`. -/
@[inline] def sretU64ResultAt (sretOut : BitVec 64) (res : BitVec 8 × BitVec 64) : SepProp :=
  if res.1 == errOk then
    (sretOut ↦₈ 0#8) ∗ memRegion (sretOut + 1#64) 7 ∗ ((sretOut + 8#64) ↦₆₄ res.2)
  else
    (sretOut ↦₈ 1#8) ∗ ((sretOut + 1#64) ↦₈ res.1) ∗ memRegion (sretOut + 2#64) 14

/-- `Result<(u64, u64, u64), BudgetErr>` (`32`-byte `sret`) layout written by `packed_1d_slice_range_core`. -/
@[inline] def sretTripleResultAt (sretOut : BitVec 64)
    (res : BitVec 8 × BitVec 64 × BitVec 64 × BitVec 64) : SepProp :=
  if res.1 == errOk then
    (sretOut ↦₈ 0#8) ∗ memRegion (sretOut + 1#64) 7 ∗
      u64TripleAt (sretOut + 8#64) (res.2.1, res.2.2.1, res.2.2.2)
  else
    (sretOut ↦₈ 1#8) ∗ ((sretOut + 1#64) ↦₈ res.1) ∗ memRegion (sretOut + 2#64) 30

/-- ABI contract for `nyx_fv_account_budget_bytes(total, add, max_total, out) -> u8`. -/
rust_spec accountBudgetBytesSpec
    (total add maxTotal : u64) (out : ptr) (ghost oldOut : u64) : u8
  requires (out ↦₆₄ oldOut)
  returns  (accountBudgetBytes total add maxTotal).1
  ensures  (out ↦₆₄ (if (accountBudgetBytes total add maxTotal).1 == errOk then
              (accountBudgetBytes total add maxTotal).2 else oldOut))

/-- ABI contract for `nyx_fv_capped_solution_capacity(n_sol, max_sol, file_bytes) -> u64`. -/
rust_spec cappedSolutionCapacitySpec (nSol maxSol fileBytes : u64) : u64
  returns cappedSolutionCapacity nSol maxSol fileBytes

/-- ABI contract for `nyx_fv_validate_solution_count(raw_n, min_bps, max_sol, file_bytes, out) -> u8`. -/
rust_spec validateSolutionCountSpec
    (rawN : i64) (minBps maxSol fileBytes : u64) (out : ptr) (ghost oldOut : u64) : u8
  requires (out ↦₆₄ oldOut)
  returns  (validateSolutionCount rawN minBps maxSol fileBytes).1
  ensures  (out ↦₆₄ (if (validateSolutionCount rawN minBps maxSol fileBytes).1 == errOk then
              (validateSolutionCount rawN minBps maxSol fileBytes).2 else oldOut))

/-- ABI contract for `nyx_fv_packed_5d_slice_bytes(s0..s4, mode_idx, max_ds, out) -> u8`. -/
rust_spec packed5dSliceBytesSpec
    (d0 d1 d2 d3 d4 modeIdx maxDs : u64) (out : ptr) (ghost old0 old1 : u64) : u8
  requires u64PairAt out (old0, old1)
  returns  (packed5dSliceBytes d0 d1 d2 d3 d4 modeIdx maxDs).1
  ensures  (let res := packed5dSliceBytes d0 d1 d2 d3 d4 modeIdx maxDs
            u64PairAt out (if res.1 == errOk then (res.2.1, res.2.2) else (old0, old1)))

/-- ABI contract for `nyx_fv_packed_shape_from_tail(flat_len, t0..t3, out_dims, out_needs_nsol) -> u8`. -/
rust_spec packedShapeFromTailSpec
    (flatLen : u64) (t0 t1 t2 t3 : i64) (outDims outNeeds : ptr)
    (ghost old0 old1 old2 old3 old4 : u64) (ghost oldNeeds : u8) : u8
  requires u64FiveAt outDims (old0, old1, old2, old3, old4) ∗ (outNeeds ↦₈ oldNeeds)
  returns  (packedShapeFromTail flatLen t0 t1 t2 t3).1
  ensures  (let res := packedShapeFromTail flatLen t0 t1 t2 t3
            u64FiveAt outDims (if res.1 == errOk then
              (res.2.1, res.2.2.1, res.2.2.2.1, res.2.2.2.2.1, res.2.2.2.2.2.1)
              else (old0, old1, old2, old3, old4)) ∗
            (outNeeds ↦₈ (if res.1 == errOk then res.2.2.2.2.2.2 else oldNeeds)))

/-- Internal ABI contract for Block 8 `nyx_storage::budget_core::packed_1d_slice_range_core`. -/
rust_spec packed1dSliceRangeCoreSpec
    (flatLen : u64) (tailPtr : ptr) (modeIdx maxDs : u64) (sretOut : sret)
    (ghost t0 t1 t2 t3 : u64)
  preserves u64QuadAt tailPtr (t0, t1, t2, t3)
  requires  memRegion sretOut 32
  ensures   sretTripleResultAt sretOut (packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs)

/-- ABI contract for `nyx_fv_packed_1d_slice_range(flat_len, t0..t3, mode_idx, max_ds, out) -> u8`. -/
rust_spec packed1dSliceRangeSpec
    (flatLen : u64) (t0 t1 t2 t3 : i64) (modeIdx maxDs : u64) (out : ptr) (sp : sp)
    (ghost old0 old1 old2 : u64) : u8
  preserves stackFrameAt sp 96
  requires  u64TripleAt out (old0, old1, old2)
  returns   (packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs).1
  ensures   (let res := packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs
             u64TripleAt out (if res.1 == errOk then (res.2.1, res.2.2.1, res.2.2.2)
               else (old0, old1, old2)))

/-- Mutated legacy `.max(0)` negative-tail-clamped contract (disproof target). -/
rust_spec packed1dSliceRangeClampedSpec
    (flatLen : u64) (t0 t1 t2 t3 : i64) (modeIdx maxDs : u64) (out : ptr) (sp : sp)
    (ghost old0 old1 old2 : u64) : u8
  preserves stackFrameAt sp 96
  requires  u64TripleAt out (old0, old1, old2)
  returns   (packed1dSliceRangeClamped flatLen t0 t1 t2 t3 modeIdx maxDs).1
  ensures   (let res := packed1dSliceRangeClamped flatLen t0 t1 t2 t3 modeIdx maxDs
             u64TripleAt out (if res.1 == errOk then (res.2.1, res.2.2.1, res.2.2.2)
               else (old0, old1, old2)))

/-- Internal ABI contract for Block 7 `nyx_storage::budget_core::check_shape_budget_core`. -/
rust_spec checkShapeBudgetCoreSpec
    (arrPtr : ptr) (len : usize) (elemBytes maxDs : u64) (sretOut : sret)
    (ghost shape : List (BitVec 64))
  guard     len.toNat = shape.length ∧ (0 < shape.length → arrPtr.toNat + shape.length * 8 < u64Mod)
  preserves (arrPtr ↦₆₄ᵣ* shape)
  requires  memRegion sretOut 16
  ensures   sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)

/-- ABI contract for `nyx_fv_check_shape_budget(ptr, len, elem_bytes, max_ds, out) -> u8`. -/
rust_spec checkShapeBudgetSpec
    (arrPtr : ptr) (len : usize) (elemBytes maxDs : u64) (out : ptr) (sp : sp)
    (ghost shape : List (BitVec 64)) (ghost oldOut : u64) : u8
  guard     len.toNat = shape.length ∧ (0 < shape.length → arrPtr.toNat + shape.length * 8 < u64Mod)
  preserves (arrPtr ↦₆₄ᵣ* shape) ∗ stackFrameAt sp 48
  requires  (out ↦₆₄ oldOut)
  returns   (checkShapeBudget shape elemBytes maxDs).1
  ensures   (out ↦₆₄ (if (checkShapeBudget shape elemBytes maxDs).1 == errOk then
              (checkShapeBudget shape elemBytes maxDs).2 else oldOut))

/-! ## Top-Level Statement Predicates (`Prop` targets) -/

abbrev NyxFvStorageLinkedInStmt : Prop :=
  nyxFvStorageLib.LinkedIn nyxFvStorageElfBytes

abbrev AccountBudgetBytesStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_account_budget_bytes" (fun _ => accountBudgetBytesSpec)

abbrev CappedSolutionCapacityStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_capped_solution_capacity" (fun _ => cappedSolutionCapacitySpec)

abbrev ValidateSolutionCountStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_validate_solution_count" (fun _ => validateSolutionCountSpec)

abbrev Packed5dSliceBytesStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_packed_5d_slice_bytes" (fun _ => packed5dSliceBytesSpec)

abbrev PackedShapeFromTailStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_packed_shape_from_tail" (fun _ => packedShapeFromTailSpec)

abbrev Packed1dSliceRangeCoreStmt : Prop :=
  ∀ mpl : MultiPlacement, nyxFvStorageLib.Placeable mpl →
    subroutine_ok (nyxFvStorageLib.blockProgram mpl 8) (mpl.base 8)
      (nyxFvStorageLib.withCodeLoaded mpl packed1dSliceRangeCoreSpec)

abbrev Packed1dSliceRangeStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_packed_1d_slice_range" (fun _ => packed1dSliceRangeSpec)

abbrev Packed1dSliceRangeClampedStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_packed_1d_slice_range" (fun _ => packed1dSliceRangeClampedSpec)

abbrev CheckShapeBudgetCoreStmt : Prop :=
  ∀ mpl : MultiPlacement, nyxFvStorageLib.Placeable mpl →
    subroutine_ok (nyxFvStorageLib.blockProgram mpl 7) (mpl.base 7)
      (nyxFvStorageLib.withCodeLoaded mpl checkShapeBudgetCoreSpec)

abbrev CheckShapeBudgetStmt : Prop :=
  nyxFvStorageLib.subroutineOk "nyx_fv_check_shape_budget" (fun _ => checkShapeBudgetSpec)

end NyxBinary.Specs.Storage
