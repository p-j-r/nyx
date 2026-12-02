-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.Specs.Curve3Fp
import NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedWitness
import ProofLib
import ProofLib.Disproof

/-!
# Non-Vacuity Witness for `fv_bernstein_scalar_guard` (`NyxBinary.Tests.Curve3FpNonVacuity`)

Constructs an explicit concrete multi-block placement `mpl` and machine state `s0`
satisfying `LinkedIn`, `Placeable`, `AapcsEntry`, `CodeLoaded`, and `scalarGuardSpec.pre`.
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Tests

open Arm64 Arm64.Obj ProofLib ProofLib.Disproof NyxBinary NyxBinary.Specs.Curve3Fp

private def c3fpWitMpl : Obj.MultiPlacement :=
  nyxFvCurve3FpLy.toMultiPlacement nyxFvCurve3FpL.names

private def c3fpWitProg2 : Program :=
  nyxFvCurve3FpLib.blockProgram c3fpWitMpl 2

private def c3fpWitEntry : BitVec 64 :=
  nyxFvCurve3FpLib.fnAddr c3fpWitMpl "fv_bernstein_scalar_guard"

private def c3fpWitRs : List DisproofRegion :=
  [DisproofRegion.rw64 0x500000#64 0#64]

private def c3fpNonVacBase : Arm64.State :=
  mkDisproofState c3fpWitProg2 c3fpWitEntry
    (regs := [(.x0, 0x500000#64)])
    (rs := c3fpWitRs)

private def c3fpNonVacS0 : Arm64.State :=
  (((c3fpNonVacBase.writeVReg64 0#5 0x3fe0000000000000#64).writeVReg64
    1#5 0x3ff0000000000000#64).writeVReg64
    2#5 0x3fe3333333333333#64).writeVReg64
    3#5 0x3fb999999999999a#64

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
  refine ⟨c3fpWitMpl, nyxFvCurve3FpLib_linkedIn, nyxFvCurve3FpLib_ok.1, c3fpNonVacS0, ?_, ?_, emp, ?_⟩
  · refine ⟨rfl, rfl, ?_⟩
    decide
  · exact buildDisproofMem_codeLoaded c3fpWitProg2 (List.map DisproofRegion.toSpec c3fpWitRs)
      (codeBase := 2246968#64) (codeLen := 152) (by decide) (by decide) (by decide) (by decide)
  · have hsat := buildDisproofMem_satisfies c3fpWitProg2 c3fpWitRs
      (codeBase := 2246968#64) (codeLen := 152) (by decide) (by decide) (by decide)
    dsimp only [DisproofRegion.listToSepProp, DisproofRegion.toSepProp, c3fpWitRs, scalarGuardSpec] at hsat ⊢
    have hmem : c3fpNonVacS0.mem =
        buildDisproofMem c3fpWitProg2 (List.map DisproofRegion.toSpec [DisproofRegion.rw64 0x500000#64 0#64]) := rfl
    change c3fpNonVacS0.mem ⊨ _
    rw [hmem, sepConj_assoc, pure_sepConj_of_true]
    · rw [sepConj_emp]
      exact hsat
    · decide

end NyxBinary.Tests
