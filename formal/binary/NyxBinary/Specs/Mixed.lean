-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxCore.Specs.Mixed
import NyxBinary.Generated.NyxFvMixedPlacedObj
import NyxBinary.Generated.NyxFvMixedElfObj

/-!
# Track A4 Binary Specification for `nyx-fv-mixed` (`NyxBinary.Specs.Mixed`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero `ProofLib`,
zero `Mathlib`).
Defines layout-generic AArch64 ABI specifications (`MultiPlacedLib.subroutineOk`) for all 7
exported `nyx_fv_*` wrappers plus internal block `femcore::mesh::cells::canonical_quad_face`
in `nyxFvMixedLib` (`../../Elf/nyx_fv_mixed_cli.elf`).
-/

namespace NyxBinary.Specs.Mixed

open Arm64 Arm64.Obj

/-- Three contiguous little-endian `u32` elements stored at `[p, p + 12)`. -/
@[inline] def u32TriAt (p : BitVec 64) (t : UInt32 × UInt32 × UInt32) : SepProp :=
  (p ↦₃₂ t.1.toBitVec) ∗ ((p + 4#64) ↦₃₂ t.2.1.toBitVec) ∗
    ((p + 8#64) ↦₃₂ t.2.2.toBitVec)

/-- Four contiguous little-endian `u32` elements stored at `[p, p + 16)`. -/
@[inline] def u32QuadAt (p : BitVec 64) (q : UInt32 × UInt32 × UInt32 × UInt32) : SepProp :=
  (p ↦₃₂ q.1.toBitVec) ∗ ((p + 4#64) ↦₃₂ q.2.1.toBitVec) ∗
    ((p + 8#64) ↦₃₂ q.2.2.1.toBitVec) ∗ ((p + 12#64) ↦₃₂ q.2.2.2.toBitVec)

/-- Read-only symbol for the `D3_PERMS` lookup table (`nyxFvMixedPlacedData1`). -/
abbrev d3PermsDataSym : String := "nyx_fv_mixed:.rodata..Lanon.0"

/-- Read-only separation-logic assertion for `nyx_fv_mixed:.rodata..Lanon.0`. -/
@[inline] def nyxD3TableRO (mpl : MultiPlacement) : SepProp :=
  mpl.ρ d3PermsDataSym ↦ᵣ nyxFvMixedPlacedData1

/-- External bounds-check panic symbol referenced by `nyx_fv_d3_apply_u32` when `perm ≥ 6`. -/
abbrev panicBoundsCheckSym : String :=
  "_RNvNtCs8l20omZJ7ql_4core9panicking18panic_bounds_check"

/-- Panic extern model used for `d3_apply` bounds-check refutation when `perm ≥ 6`. -/
def d3ApplyPanicExterns : String → Option (State → State) :=
  fun s => if s == panicBoundsCheckSym then some Arm64.Rust.panicked else none

/-- ABI contract for `nyx_fv_sorted_tri_face(a, b, c, out)`. -/
rust_spec sortedTriFaceSpec (a b c : u32) (out : ptr)
  requires memRegion out 12
  ensures  u32TriAt out (NyxCore.Specs.Mixed.sortedTriFace ⟨a⟩ ⟨b⟩ ⟨c⟩)

/-- ABI contract for `nyx_fv_d3_perm_u32(k0, k1, k2) -> u8`. -/
rust_spec d3PermSpec (k0 k1 k2 : u32) : u8
  returns (NyxCore.Specs.Mixed.d3PermForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩).toBitVec

/-- Guarded ABI contract for `nyx_fv_d3_apply_u32(perm, v0, v1, v2, out)` (`perm < 6`). -/
rust_spec d3ApplySpec (ctx tbl : ptr) (perm : u8) (v0 v1 v2 : u32) (out : ptr) (sp : sp)
  guard     BitVec.ult perm 6#8
  preserves (tbl ↦ᵣ nyxFvMixedPlacedData1) ∗ stackFrameAt sp 32
  requires  memRegion out 12
  ensures   u32TriAt out (NyxCore.Specs.Mixed.d3Apply ⟨perm⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩)

/-- Intentionally unguarded `d3_apply` contract omitting `perm < 6` (panic disproof target). -/
rust_spec d3ApplyUnguardedSpec (ctx tbl : ptr) (perm : u8) (v0 v1 v2 : u32) (out : ptr) (sp : sp)
  preserves (tbl ↦ᵣ nyxFvMixedPlacedData1) ∗ stackFrameAt sp 32
  requires  memRegion out 12
  ensures   u32TriAt out (NyxCore.Specs.Mixed.d3Apply ⟨perm⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩)

/-- ABI contract for `nyx_fv_d4_dihedral_u32(k0, k1, k2, k3) -> u8`. -/
rust_spec d4DihedralSpec (k0 k1 k2 k3 : u32) (sp : sp) : u8
  preserves stackFrameAt sp 16
  returns   (NyxCore.Specs.Mixed.d4DihedralForKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩).toBitVec

/-- ABI contract for `nyx_fv_d4_apply_u32(d, v0, v1, v2, v3, out)`. -/
rust_spec d4ApplySpec (d : u8) (v0 v1 v2 v3 : u32) (out : ptr) (sp : sp)
  preserves stackFrameAt sp 16
  requires  memRegion out 16
  ensures   u32QuadAt out (NyxCore.Specs.Mixed.d4Apply ⟨d⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩ ⟨v3⟩)

/-- ABI contract for 9-argument `nyx_fv_canonical_quad_by_keys_u32` (`out` at `[sp]`). -/
rust_spec canonicalQuadByKeysSpec
    (k0 k1 k2 k3 v0 v1 v2 v3 : u32) (sp : sp) (ghost out : ptr) : u8
  preserves stackFrameAt sp 32 ∗ (sp ↦₆₄ out)
  requires  memRegion out 16
  returns   (NyxCore.Specs.Mixed.canonicalQuadByKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩ ⟨v3⟩).1.toBitVec
  ensures   u32QuadAt out
    (NyxCore.Specs.Mixed.canonicalQuadByKeys ⟨k0⟩ ⟨k1⟩ ⟨k2⟩ ⟨k3⟩ ⟨v0⟩ ⟨v1⟩ ⟨v2⟩ ⟨v3⟩).2

/-- Internal ABI contract for Block 7 `femcore::mesh::cells::canonical_quad_face(&[u32; 4]) -> [u32; 4]`
    (`x0 = inp`, `x8 = sret out`). -/
rust_spec canonicalQuadFaceCoreSpec
    (inp : ptr) (out : sret) (ghost q0 q1 q2 q3 : u32)
  preserves u32QuadAt inp (⟨q0⟩, ⟨q1⟩, ⟨q2⟩, ⟨q3⟩)
  requires  memRegion out 16
  ensures   u32QuadAt out (NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩)

/-- ABI contract for `nyx_fv_canonical_quad_face(q0, q1, q2, q3, out)`. -/
rust_spec canonicalQuadFaceSpec (q0 q1 q2 q3 : u32) (out : ptr) (sp : sp)
  preserves stackFrameAt sp 64
  requires  memRegion out 16
  ensures   u32QuadAt out (NyxCore.Specs.Mixed.canonicalQuadFace ⟨q0⟩ ⟨q1⟩ ⟨q2⟩ ⟨q3⟩)

/-! ## Top-Level Statement Predicates (`Prop` targets) -/

abbrev SortedTriFaceStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_sorted_tri_face" (fun _ => sortedTriFaceSpec)

abbrev D3PermStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_d3_perm_u32" (fun _ => d3PermSpec)

abbrev D3ApplyStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_d3_apply_u32" (fun mpl => d3ApplySpec (mpl.ρ d3PermsDataSym))

abbrev D3ApplyUnguardedStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_d3_apply_u32"
    (fun mpl => d3ApplyUnguardedSpec (mpl.ρ d3PermsDataSym)) d3ApplyPanicExterns

abbrev D4DihedralStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_d4_dihedral_u32" (fun _ => d4DihedralSpec)

abbrev D4ApplyStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_d4_apply_u32" (fun _ => d4ApplySpec)

abbrev CanonicalQuadByKeysStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_canonical_quad_by_keys_u32" (fun _ => canonicalQuadByKeysSpec)

abbrev CanonicalQuadFaceCoreStmt : Prop :=
  ∀ mpl : MultiPlacement, nyxFvMixedLib.Placeable mpl →
    subroutine_ok (nyxFvMixedLib.blockProgram mpl 7) (mpl.base 7)
      (nyxFvMixedLib.withCodeLoaded mpl canonicalQuadFaceCoreSpec)

abbrev CanonicalQuadFaceStmt : Prop :=
  nyxFvMixedLib.subroutineOk "nyx_fv_canonical_quad_face" (fun _ => canonicalQuadFaceSpec)

end NyxBinary.Specs.Mixed
