-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxCore.Specs.Mixed
import NyxCore.Theorems.Mixed
import NyxBinary.Specs.Mixed
import NyxBinary.Generated.NyxFvMixedPlacedWitness
import NyxBinary.Proofs.Tri
import NyxBinary.Proofs.Quad

/-!
# Public Track A4 Theorems for `nyx-fv-mixed` (`NyxBinary.Theorems.Mixed`)

Thin public entrypoint exporting:
1. Stock-linked ELF witness (`nyxFvMixed_linkedIn`),
2. Layout-generic `MultiPlacedLib.subroutineOk` proofs for all 7 exported C-ABI wrappers
   plus internal `femcore::mesh::cells::canonical_quad_face` (Block 7), and
3. Algebraic `S_3` / `D_4` canonicalization invariants on those verified specifications.
-/

namespace NyxBinary.Theorems

open Arm64 Arm64.Obj Arm64.Process
open NyxCore.Specs.Mixed NyxBinary.Specs.Mixed

theorem nyxFvMixed_linkedIn :
    nyxFvMixedLib.LinkedIn nyxFvMixedElfBytes :=
  NyxBinary.nyxFvMixedLib_linkedIn

theorem sorted_tri_face_subroutineOk : SortedTriFaceStmt :=
  NyxBinary.Proofs.sortedTriFace_subroutineOk

theorem d3_perm_subroutineOk : D3PermStmt :=
  NyxBinary.Proofs.d3Perm_subroutineOk

theorem d3_apply_subroutineOk : D3ApplyStmt :=
  NyxBinary.Proofs.d3Apply_subroutineOk

theorem d4_dihedral_subroutineOk : D4DihedralStmt :=
  NyxBinary.Proofs.d4Dihedral_subroutineOk

theorem d4_apply_subroutineOk : D4ApplyStmt :=
  NyxBinary.Proofs.d4Apply_subroutineOk

theorem canonical_quad_by_keys_subroutineOk : CanonicalQuadByKeysStmt :=
  NyxBinary.Proofs.canonicalQuadByKeys_subroutineOk

theorem canonical_quad_face_core_ok : CanonicalQuadFaceCoreStmt :=
  NyxBinary.Proofs.canonicalQuadFaceCore_ok

theorem canonical_quad_face_subroutineOk : CanonicalQuadFaceStmt :=
  NyxBinary.Proofs.canonicalQuadFace_subroutineOk

theorem mixed_binary_spec_invariants :
    (∀ k0 k1 k2 : UInt32, d3PermForKeys k0 k1 k2 < 6) ∧
    (∀ k0 k1 k2 k3 : UInt32, d4DihedralForKeys k0 k1 k2 k3 < 8) ∧
    (∀ k0 k1 k2 : UInt32, d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2 = sortedTriFace k0 k1 k2) ∧
    (∀ (k0 k1 k2 : UInt32), distinct3 k0 k1 k2 → ∀ p : UInt8, p < 6 →
      let (a, b, c) := d3Apply p k0 k1 k2
      d3Apply (d3PermForKeys a b c) a b c = d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2) ∧
    (∀ (k0 k1 k2 k3 v0 v1 v2 v3 : UInt32), distinct4 k0 k1 k2 k3 → ∀ d : UInt8,
      let (ka, kb, kc, kd) := d4Apply d k0 k1 k2 k3
      let (va, vb, vc, vd) := d4Apply d v0 v1 v2 v3
      d4Apply (d4DihedralForKeys ka kb kc kd) va vb vc vd =
        d4Apply (d4DihedralForKeys k0 k1 k2 k3) v0 v1 v2 v3) ∧
    (∀ q0 q1 q2 q3 : UInt32, d4Apply (d4DihedralForKeys q0 q1 q2 q3) q0 q1 q2 q3 =
      canonicalQuadFace q0 q1 q2 q3) :=
  ⟨NyxCore.Theorems.d3_perm_lt_six,
   NyxCore.Theorems.d4_dihedral_lt_eight,
   NyxCore.Theorems.d3_eq_sorted_tri_face,
   NyxCore.Theorems.d3_orbit_invariant_of_distinct,
   NyxCore.Theorems.d4_orbit_invariant_of_distinct,
   NyxCore.Theorems.d4_apply_dihedral_eq_canonical_quad_face⟩

end NyxBinary.Theorems
