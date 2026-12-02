-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.Specs.Curve3Fp
import NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedWitness
import NyxBinary.Proofs.Curve3Fp

/-!
# Exported Scalar IEEE-754 Verification Theorems for `nyx-fv-curve3fp` (`NyxBinary.Theorems.Curve3Fp`)

Exports the six machine-code and IEEE-754 safety theorems for `nyxFvCurve3FpLib`:
- `nyxFvCurve3Fp_linkedIn`
- `bernstein_is_finite_pos_det_subroutineOk`
- `bernstein_margin_f64_subroutineOk`
- `bernstein_scalar_guard_subroutineOk`
- `curve3fp_nan_inf_never_certifies`
- `curve3fp_certify_implies_strict_margin`
-/

set_option autoImplicit false

namespace NyxBinary.Theorems

open Arm64 Arm64.Obj NyxBinary NyxBinary.Specs.Curve3Fp

theorem nyxFvCurve3Fp_linkedIn : NyxFvCurve3FpLinkedStmt :=
  nyxFvCurve3FpLib_linkedIn

theorem bernstein_is_finite_pos_det_subroutineOk : IsFinitePosDetStmt :=
  NyxBinary.Proofs.isFinitePosDet_subroutineOk

theorem bernstein_margin_f64_subroutineOk : BernsteinMarginStmt :=
  NyxBinary.Proofs.bernsteinMargin_subroutineOk

theorem bernstein_scalar_guard_subroutineOk : ScalarGuardStmt :=
  NyxBinary.Proofs.scalarGuard_subroutineOk

theorem curve3fp_nan_inf_never_certifies :
    ∀ bMin bMaxAbs sampleMin threshold : BitVec 64,
      (!isFiniteF64 bMin || !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin || !isFiniteF64 threshold) = true →
      bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold = (0#8, 0#64) :=
  NyxBinary.Proofs.curve3fp_nan_inf_never_certifies

theorem curve3fp_certify_implies_strict_margin :
    ∀ bMin bMaxAbs sampleMin threshold : BitVec 64,
      (bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold).1 = 1#8 →
      isFiniteF64 bMin = true ∧ isFiniteF64 bMaxAbs = true ∧
      isFiniteF64 sampleMin = true ∧ isFiniteF64 threshold = true ∧
      fpLt64 threshold sampleMin = true ∧
      fpLt64 threshold (safeLbF64 bMin bMaxAbs) = true ∧
      (bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold).2 = safeLbF64 bMin bMaxAbs :=
  NyxBinary.Proofs.curve3fp_certify_implies_strict_margin

end NyxBinary.Theorems
