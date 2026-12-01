-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Mixed
import NyxCore.Theorems.Mixed

/-!
# Mixed-Cell Non-Vacuity Witness (`NyxCore.Tests.MixedNonVacuity`)
-/

namespace NyxCore.Tests

open NyxCore.Specs.Mixed

theorem mixed_non_vacuity :
    ∃ k0 k1 k2 k3 : UInt32,
      distinct4 k0 k1 k2 k3 ∧
      (canonicalQuadByKeys k0 k1 k2 k3 k0 k1 k2 k3).2 = canonicalQuadFace k0 k1 k2 k3 ∧
      d4DihedralForKeys k0 k1 k2 k3 < 8 := by
  refine ⟨0, 1, 2, 3, ⟨by decide, by decide, by decide, by decide, by decide, by decide⟩, ?_, ?_⟩
  · dsimp only [canonicalQuadByKeys]
    exact NyxCore.Theorems.d4_apply_dihedral_eq_canonical_quad_face 0 1 2 3
  · exact NyxCore.Theorems.d4_dihedral_lt_eight 0 1 2 3

end NyxCore.Tests
