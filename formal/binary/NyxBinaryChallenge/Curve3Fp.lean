-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.Specs.Curve3Fp

/-!
# Challenge Stubs for `nyx-fv-curve3fp` (`NyxBinaryChallenge.Curve3Fp`)

Mirrors the 8 verification and negative-test theorem signatures from
`NyxBinary.Theorems.Curve3Fp`, `NyxBinary.Tests.Curve3FpNonVacuity`, and
`NyxBinary.Tests.Curve3FpMutationDisproof` with `sorry` proofs.
-/

set_option autoImplicit false

open Arm64 Arm64.Obj NyxBinary NyxBinary.Specs.Curve3Fp

namespace NyxBinary.Theorems

theorem nyxFvCurve3Fp_linkedIn : NyxFvCurve3FpLinkedStmt := by
  sorry

theorem bernstein_is_finite_pos_det_subroutineOk : IsFinitePosDetStmt := by
  sorry

theorem bernstein_margin_f64_subroutineOk : BernsteinMarginStmt := by
  sorry

theorem bernstein_scalar_guard_subroutineOk : ScalarGuardStmt := by
  sorry

theorem curve3fp_nan_inf_never_certifies :
    ∀ bMin bMaxAbs sampleMin threshold : BitVec 64,
      (!isFiniteF64 bMin || !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin || !isFiniteF64 threshold) = true →
      bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold = (0#8, 0#64) := by
  sorry

theorem curve3fp_certify_implies_strict_margin :
    ∀ bMin bMaxAbs sampleMin threshold : BitVec 64,
      (bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold).1 = 1#8 →
      isFiniteF64 bMin = true ∧ isFiniteF64 bMaxAbs = true ∧
      isFiniteF64 sampleMin = true ∧ isFiniteF64 threshold = true ∧
      fpLt64 threshold sampleMin = true ∧
      fpLt64 threshold (safeLbF64 bMin bMaxAbs) = true ∧
      (bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold).2 = safeLbF64 bMin bMaxAbs := by
  sorry

end NyxBinary.Theorems

namespace NyxBinary.Tests

theorem nyxFvCurve3Fp_non_vacuity :
    ∃ mpl : Obj.MultiPlacement,
      nyxFvCurve3FpLib.LinkedIn nyxFvCurve3FpElfBytes ∧
      nyxFvCurve3FpLib.Placeable mpl ∧
      ∃ s0 : Arm64.State,
        AapcsEntry s0 (nyxFvCurve3FpLib.fnAddr mpl "fv_bernstein_scalar_guard") ∧
        (nyxFvCurve3FpLib.blockProgram mpl 2).CodeLoaded s0.mem ∧
        ∃ R : SepProp,
          (s0.mem ⊨ scalarGuardSpec.pre
            (0x3fe0000000000000#64, 0x3ff0000000000000#64,
             0x3fe3333333333333#64, 0x3fb999999999999a#64,
             0x500000#64, 0#64) s0 ∗ R) := by
  sorry

theorem curve3fp_nan_mutation_disproof : ¬ ScalarGuardNoThreshCheckStmt := by
  sorry

end NyxBinary.Tests
