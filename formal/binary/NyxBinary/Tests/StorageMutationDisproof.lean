-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Storage
import NyxBinary.Proofs.StoragePacked

/-!
# Track A1-pure Clamped Negative-Tail Disproof (`NyxBinary.Tests.StorageMutationDisproof`)

Proves that replacing `packed1dSliceRange` with legacy `.max(0)` negative-tail clamping
(`packed1dSliceRangeClamped`) violates the compiled AArch64 `nyx_fv_packed_1d_slice_range`
machine code on `tail = [-1, 10, 10, 2]`, refuting `Packed1dSliceRangeClampedStmt`.
-/

namespace NyxBinary.Tests

open NyxBinary.Specs.Storage

theorem packed_1d_clamped_mutation_disproof : ¬ Packed1dSliceRangeClampedStmt :=
  NyxBinary.Proofs.packed1dSliceRangeClamped_not_subroutineOk

end NyxBinary.Tests
