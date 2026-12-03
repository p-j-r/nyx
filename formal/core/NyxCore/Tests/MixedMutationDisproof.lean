-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Mixed

/-!
# Mixed-Cell Synthetic Mutation Disproof (`NyxCore.Tests.MixedMutationDisproof`)
-/

namespace NyxCore.Tests

open NyxCore.Specs.Mixed

theorem mixed_mutation_disproof :
    ¬ (∀ k0 k1 k2 k3 v0 v1 v2 v3 : UInt32,
      d4Apply (d4DihedralForKeysMutated k0 k1 k2 k3) v0 v1 v2 v3 =
        d4Apply (d4DihedralForKeys k0 k1 k2 k3) v0 v1 v2 v3) := by
  intro h
  have heq := h 1 2 4 2 10 20 30 40
  have hne :
      d4Apply (d4DihedralForKeysMutated 1 2 4 2) 10 20 30 40 ≠
        d4Apply (d4DihedralForKeys 1 2 4 2) 10 20 30 40 := by
    decide +kernel
  exact hne heq

end NyxCore.Tests
