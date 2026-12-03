-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxCore.Specs.Mixed
import NyxBinary.Specs.Mixed

/-!
# Track A4 Comparator Challenge Declarations (`NyxBinaryChallenge.Mixed`)

Independent challenge declarations importing ONLY trusted specifications
(`NyxCore.Specs.Mixed`, `NyxBinary.Specs.Mixed`, `Arm64.*`, zero `ProofLib`,
zero `Proofs/`, zero `Tests/`, zero `PlacedWitness`/`ElfFacts`).
-/

namespace NyxBinary.Theorems

open Arm64 Arm64.Obj Arm64.Process
open NyxCore.Specs.Mixed NyxBinary.Specs.Mixed

theorem nyxFvMixed_linkedIn :
    nyxFvMixedLib.LinkedIn nyxFvMixedElfBytes := by sorry

theorem sorted_tri_face_subroutineOk : SortedTriFaceStmt := by sorry

theorem d3_perm_subroutineOk : D3PermStmt := by sorry

theorem d3_apply_subroutineOk : D3ApplyStmt := by sorry

theorem d4_dihedral_subroutineOk : D4DihedralStmt := by sorry

theorem d4_apply_subroutineOk : D4ApplyStmt := by sorry

theorem canonical_quad_by_keys_subroutineOk : CanonicalQuadByKeysStmt := by sorry

theorem canonical_quad_face_core_ok : CanonicalQuadFaceCoreStmt := by sorry

theorem canonical_quad_face_subroutineOk : CanonicalQuadFaceStmt := by sorry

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
      canonicalQuadFace q0 q1 q2 q3) := by sorry

end NyxBinary.Theorems

namespace NyxBinary.Tests

open Arm64 Arm64.Obj Arm64.Process
open NyxBinary.Specs.Mixed

theorem nyxFvMixed_non_vacuity :
    Nonempty (nyxFvMixedLib.LinkedIn nyxFvMixedElfBytes) ∧
      ∃ (mpl : Obj.MultiPlacement),
        nyxFvMixedLib.Placeable mpl ∧
        ∃ (s0 : State) (a b c : BitVec 32) (out : BitVec 64),
          AapcsEntry s0 (nyxFvMixedLib.fnAddr mpl "nyx_fv_sorted_tri_face") ∧
          (s0.mem ⊨ (nyxFvMixedLib.withCodeLoaded mpl sortedTriFaceSpec).pre (a, b, c, out) s0) := by
  sorry

theorem d3_apply_perm6_panic_disproof : ¬ D3ApplyUnguardedStmt := by sorry

end NyxBinary.Tests
