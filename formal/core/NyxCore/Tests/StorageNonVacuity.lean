-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Storage
import NyxCore.Theorems.Storage

/-!
# Storage Budget Core Non-Vacuity Witness (`NyxCore.Tests.StorageNonVacuity`)
-/

namespace NyxCore.Tests

open NyxCore.Specs.Storage

theorem storage_non_vacuity :
    ∃ (total add maxTotal flatLen t0 t1 t2 t3 modeIdx maxDs : BitVec 64)
      (shape : List (BitVec 64)),
      (accountBudgetBytes total add maxTotal).1 = errOk ∧
      (packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs).1 = errOk ∧
      (packedShapeFromTail flatLen t0 t1 t2 t3).1 = errOk ∧
      0#64 ∈ shape ∧
      checkShapeBudget shape 8#64 maxDs = (errOk, 0#64) := by
  refine ⟨100#64, 50#64, 150#64, 400#64, 2#64, 10#64, 5#64, 2#64, 1#64, 1600#64,
    [0xFFFFFFFFFFFFFFFF#64, 2#64, 0#64],
    by decide, by decide, by decide, ?_, ?_⟩
  · exact List.mem_cons_of_mem _ (List.mem_cons_of_mem _ (List.mem_cons_self ..))
  · exact ((NyxCore.Theorems.storage_check_shape_budget_zero_and_safe
      [0xFFFFFFFFFFFFFFFF#64, 2#64, 0#64] 8#64 1600#64).1
      (List.mem_cons_of_mem _ (List.mem_cons_of_mem _ (List.mem_cons_self ..)))).1

end NyxCore.Tests
