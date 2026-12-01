-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Mixed

/-!
# Mixed-Cell Formal Verification Challenge (`NyxCoreChallenge.Mixed`)

Imports ONLY `NyxCore.Specs.Mixed` and restates all 9 target theorems with `:= by sorry`.
-/

open NyxCore.Specs.Mixed

namespace NyxCore.Theorems

theorem d3_perm_lt_six (k0 k1 k2 : UInt32) : d3PermForKeys k0 k1 k2 < 6 := by
  sorry

theorem d4_dihedral_lt_eight (k0 k1 k2 k3 : UInt32) : d4DihedralForKeys k0 k1 k2 k3 < 8 := by
  sorry

theorem sorted_tri_face_sorted (a b c : UInt32) :
    let (x, y, z) := sortedTriFace a b c
    x ≤ y ∧ y ≤ z := by
  sorry

theorem d3_eq_sorted_tri_face (k0 k1 k2 : UInt32) :
    d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2 = sortedTriFace k0 k1 k2 := by
  sorry

theorem d3_orbit_invariant_of_distinct
    (k0 k1 k2 : UInt32) (hd : distinct3 k0 k1 k2) (p : UInt8) (hp : p < 6) :
    let (a, b, c) := d3Apply p k0 k1 k2
    d3Apply (d3PermForKeys a b c) a b c = d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2 := by
  sorry

theorem d4_orbit_invariant_of_distinct
    (k0 k1 k2 k3 v0 v1 v2 v3 : UInt32) (hd : distinct4 k0 k1 k2 k3) (d : UInt8) :
    let (ka, kb, kc, kd) := d4Apply d k0 k1 k2 k3
    let (va, vb, vc, vd) := d4Apply d v0 v1 v2 v3
    d4Apply (d4DihedralForKeys ka kb kc kd) va vb vc vd =
      d4Apply (d4DihedralForKeys k0 k1 k2 k3) v0 v1 v2 v3 := by
  sorry

theorem d4_apply_dihedral_eq_canonical_quad_face (q0 q1 q2 q3 : UInt32) :
    d4Apply (d4DihedralForKeys q0 q1 q2 q3) q0 q1 q2 q3 = canonicalQuadFace q0 q1 q2 q3 := by
  sorry

end NyxCore.Theorems

namespace NyxCore.Tests

theorem mixed_non_vacuity :
    ∃ k0 k1 k2 k3 : UInt32,
      distinct4 k0 k1 k2 k3 ∧
      (canonicalQuadByKeys k0 k1 k2 k3 k0 k1 k2 k3).2 = canonicalQuadFace k0 k1 k2 k3 ∧
      d4DihedralForKeys k0 k1 k2 k3 < 8 := by
  sorry

theorem mixed_mutation_disproof :
    ¬ (∀ k0 k1 k2 k3 v0 v1 v2 v3 : UInt32,
      d4Apply (d4DihedralForKeysMutated k0 k1 k2 k3) v0 v1 v2 v3 =
        d4Apply (d4DihedralForKeys k0 k1 k2 k3) v0 v1 v2 v3) := by
  sorry

end NyxCore.Tests
