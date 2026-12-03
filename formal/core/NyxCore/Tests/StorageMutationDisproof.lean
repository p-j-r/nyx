-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Storage

/-!
# Storage Budget Core Mutation Disproof (`NyxCore.Tests.StorageMutationDisproof`)

Proves (`std3` axioms only) that legacy `.max(0)` negative-tail clamping (`packed1dSliceRangeClamped`)
silently returns `errOk` instead of `errNegativeDimension` on `tail = [-1, 10, 10, 2]`.
-/

namespace NyxCore.Tests

open NyxCore.Specs.Storage

theorem storage_neg_tail_mutation_disproof :
    ¬ StorageNegTailRejectSpec packed1dSliceRangeClamped := by
  intro h
  have hneg :
      (i64IsNeg 0xFFFFFFFFFFFFFFFF#64 || i64IsNeg 10#64 || i64IsNeg 10#64 || i64IsNeg 2#64) = true := by
    decide
  have herr := h 400#64 0xFFFFFFFFFFFFFFFF#64 10#64 10#64 2#64 999#64 1000000#64 hneg
  have hok :
      (packed1dSliceRangeClamped 400#64 0xFFFFFFFFFFFFFFFF#64 10#64 10#64 2#64 999#64 1000000#64).1 ≠
        errNegativeDimension := by
    decide
  exact hok herr

end NyxCore.Tests
