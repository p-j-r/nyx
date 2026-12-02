-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedObj
import NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpElfObj

/-!
# Track C1-FP Binary Specification for `nyx-fv-curve3fp` (`NyxBinary.Specs.Curve3Fp`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero `ProofLib`,
zero `Mathlib`).
Defines IEEE-754 `binary64` (`BitVec 64`) specifications using `Arm64.Trusted.ISA.Float` and
layout-generic `MultiPlacedLib.subroutineOk` ABI contracts for all 3 exported scalar guards in
`nyxFvCurve3FpLib` (`../../Elf/nyx_fv_curve3fp_cli.elf`).
-/

namespace NyxBinary.Specs.Curve3Fp

open Arm64 Arm64.Obj

/-- IEEE-754 binary64 `+1.0`. -/
abbrev oneF64 : BitVec 64 := 0x3ff0000000000000#64

/-- IEEE-754 binary64 `32.0 * f64::EPSILON = 2^-47`. -/
abbrev marginScaleF64 : BitVec 64 := 0x3d00000000000000#64

/-- IEEE-754 binary64 `-32.0 * f64::EPSILON = -2^-47`. -/
abbrev negMarginScaleF64 : BitVec 64 := 0xbd00000000000000#64

/-- True iff binary64 `x` is finite (`!x.is_nan() && !x.is_infinite()`). -/
@[inline] def isFiniteF64 (x : BitVec 64) : Bool :=
  !fpIsNaN64 x && !fpIsInf64 x

/-- Reference spec for `fv_bernstein_is_finite_pos_det(det_s : f64) -> u8`:
    returns `true` iff `det_s` is finite and strictly positive (`det_s > 0.0`). -/
@[inline] def isFinitePosDetF64 (detS : BitVec 64) : Bool :=
  isFiniteF64 detS && fpLt64 0#64 detS

/-- `fmaxnm` after quiet-canonicalization matching `fv_bernstein_margin_f64`. -/
@[inline] def fpClampOne64 (bMaxAbs : BitVec 64) : BitVec 64 :=
  fpMaxNm64 (fpMinNm64 bMaxAbs bMaxAbs) oneF64

/-- Reference spec for `fv_bernstein_margin_f64(b_max_abs : f64) -> f64`. -/
@[inline] def bernsteinMarginSpecF64 (bMaxAbs : BitVec 64) : BitVec 64 :=
  fpMul64 (fpClampOne64 bMaxAbs) marginScaleF64

/-- Conservative IEEE-754 shifted lower bound `b_min + (-2^-47) * max(b_max_abs, 1.0)`. -/
@[inline] def safeLbF64 (bMin bMaxAbs : BitVec 64) : BitVec 64 :=
  fpAdd64 bMin (fpMul64 (fpMaxNm64 bMaxAbs oneF64) negMarginScaleF64)

/-- Numeric minimum `fminnm` over finite inputs (`b_min.min(sample_min)`). -/
@[inline] def fpMinFinite64 (bMin sampleMin : BitVec 64) : BitVec 64 :=
  fpMinNm64 (fpMinNm64 bMin bMin) (fpMinNm64 sampleMin sampleMin)

/-- Pure IEEE-754 spec for `bernstein_scalar_guard(b_min, b_max_abs, sample_min, threshold)`.
    Verdict encoding matches `BernsteinGuardVerdict`: `0 = Reject`, `1 = Certify`, `2 = Subdivide`. -/
@[inline] def bernsteinScalarGuardF64 (bMin bMaxAbs sampleMin threshold : BitVec 64) :
    BitVec 8 × BitVec 64 :=
  if !isFiniteF64 threshold || !isFiniteF64 bMin ||
     !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin then
    (0#8, 0#64)
  else if fpLt64 sampleMin threshold || fpEq64 sampleMin threshold then
    (0#8, sampleMin)
  else
    let safeLb := safeLbF64 bMin bMaxAbs
    if fpLt64 threshold safeLb then
      (1#8, safeLb)
    else
      (2#8, fpMinFinite64 bMin sampleMin)

/-- Mutated spec omitting the `!threshold.is_finite()` check (accepts fallback branch on `qNaN`). -/
@[inline] def bernsteinScalarGuardNoThreshCheck (bMin bMaxAbs sampleMin threshold : BitVec 64) :
    BitVec 8 × BitVec 64 :=
  let safeLb := safeLbF64 bMin bMaxAbs
  if fpLt64 sampleMin threshold || fpEq64 sampleMin threshold then
    (0#8, sampleMin)
  else if fpLt64 threshold safeLb then
    (1#8, safeLb)
  else
    (2#8, fpMinFinite64 bMin sampleMin)

/-- AAPCS64 scalar-FP ABI spec for `fv_bernstein_is_finite_pos_det(d0 : f64) -> w0[7:0]`. -/
def isFinitePosDetSpec : Spec (BitVec 64) where
  pre detS s0 :=
    ⌜s0.readVReg64 0#5 = detS⌝
  post detS _s0 sf :=
    ⌜(sf.readReg32 .x0).truncate 8 = if isFinitePosDetF64 detS then 1#8 else 0#8⌝

/-- AAPCS64 scalar-FP ABI spec for `fv_bernstein_margin_f64(d0 : f64) -> d0`. -/
def bernsteinMarginSpec : Spec (BitVec 64) where
  pre bMaxAbs s0 :=
    ⌜s0.readVReg64 0#5 = bMaxAbs⌝
  post bMaxAbs _s0 sf :=
    ⌜sf.readVReg64 0#5 = bernsteinMarginSpecF64 bMaxAbs⌝

/-- AAPCS64 scalar-FP ABI spec for `fv_bernstein_scalar_guard(d0..d3, x0 : &mut f64) -> w0[7:0]`. -/
def scalarGuardSpec :
    Spec (BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64) where
  pre x s0 :=
    let (bMin, bMaxAbs, sampleMin, threshold, outPtr, oldLb) := x
    ⌜s0.readVReg64 0#5 = bMin ∧ s0.readVReg64 1#5 = bMaxAbs ∧
      s0.readVReg64 2#5 = sampleMin ∧ s0.readVReg64 3#5 = threshold ∧
      s0.readReg64 .x0 = outPtr⌝ ∗
      (outPtr ↦₆₄ oldLb)
  post x _s0 sf :=
    let (bMin, bMaxAbs, sampleMin, threshold, outPtr, _oldLb) := x
    let res := bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold
    ⌜(sf.readReg32 .x0).truncate 8 = res.1⌝ ∗
      (outPtr ↦₆₄ res.2)

/-- Mutated ABI contract omitting `!threshold.is_finite()` (refuted in `Curve3FpMutationDisproof`). -/
def scalarGuardNoThreshCheckSpec :
    Spec (BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64) where
  pre x s0 :=
    let (bMin, bMaxAbs, sampleMin, threshold, outPtr, oldLb) := x
    ⌜s0.readVReg64 0#5 = bMin ∧ s0.readVReg64 1#5 = bMaxAbs ∧
      s0.readVReg64 2#5 = sampleMin ∧ s0.readVReg64 3#5 = threshold ∧
      s0.readReg64 .x0 = outPtr⌝ ∗
      (outPtr ↦₆₄ oldLb)
  post x _s0 sf :=
    let (bMin, bMaxAbs, sampleMin, threshold, outPtr, _oldLb) := x
    let res := bernsteinScalarGuardNoThreshCheck bMin bMaxAbs sampleMin threshold
    ⌜(sf.readReg32 .x0).truncate 8 = res.1⌝ ∗
      (outPtr ↦₆₄ res.2)

/-- Target proposition for `nyxFvCurve3Fp_linkedIn`. -/
abbrev NyxFvCurve3FpLinkedStmt : Prop :=
  nyxFvCurve3FpLib.LinkedIn nyxFvCurve3FpElfBytes

/-- Target proposition for `fv_bernstein_is_finite_pos_det`. -/
abbrev IsFinitePosDetStmt : Prop :=
  nyxFvCurve3FpLib.subroutineOk "fv_bernstein_is_finite_pos_det" (fun _ => isFinitePosDetSpec)

/-- Target proposition for `fv_bernstein_margin_f64`. -/
abbrev BernsteinMarginStmt : Prop :=
  nyxFvCurve3FpLib.subroutineOk "fv_bernstein_margin_f64" (fun _ => bernsteinMarginSpec)

/-- Target proposition for `fv_bernstein_scalar_guard`. -/
abbrev ScalarGuardStmt : Prop :=
  nyxFvCurve3FpLib.subroutineOk "fv_bernstein_scalar_guard" (fun _ => scalarGuardSpec)

/-- Refuted unguarded threshold specification (`¬ ScalarGuardNoThreshCheckStmt`). -/
abbrev ScalarGuardNoThreshCheckStmt : Prop :=
  nyxFvCurve3FpLib.subroutineOk "fv_bernstein_scalar_guard"
    (fun _ => scalarGuardNoThreshCheckSpec)

end NyxBinary.Specs.Curve3Fp
