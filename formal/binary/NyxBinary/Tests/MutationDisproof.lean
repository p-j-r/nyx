-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Mixed
import NyxBinary.Proofs.Tri

/-!
# Track A4 Machine-Code Bounds-Check Panic Disproof (`NyxBinary.Tests.MutationDisproof`)

Proves that omitting the `BitVec.ult perm 6#8` guard from `nyx_fv_d3_apply_u32`
allows concrete AArch64 execution (`perm = 6#8`) to branch into
`_RNvNtCs8l20omZJ7ql_4core9panicking18panic_bounds_check` and panic,
refuting `MultiPlacedLib.subroutineOk`.
-/

namespace NyxBinary.Tests

open NyxBinary.Specs.Mixed

theorem d3_apply_perm6_panic_disproof : ¬ D3ApplyUnguardedStmt :=
  NyxBinary.Proofs.d3ApplyUnguarded_not_subroutineOk

end NyxBinary.Tests
