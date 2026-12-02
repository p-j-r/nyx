-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.Specs.Curve3Fp
import NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedWitness
import NyxBinary.Proofs.Curve3Fp
import ProofLib
import ProofLib.Disproof

/-!
# NaN Threshold Mutation Disproof (`NyxBinary.Tests.Curve3FpMutationDisproof`)

Refutes `ScalarGuardNoThreshCheckStmt` (`scalarGuardNoThreshCheckSpec`) using Block 2 execution
on `threshold = 0x7ff8000000000000#64` (quiet NaN) and `bMin = bMaxAbs = sampleMin = 1.0`,
where the real binary returns `(0#8, 0#64)` while the mutated spec claims `(2#8, 1.0)`.
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Tests

open Arm64 Arm64.Obj ProofLib ProofLib.Disproof NyxBinary NyxBinary.Specs.Curve3Fp

private def c3fpMutMpl : Obj.MultiPlacement :=
  nyxFvCurve3FpLy.toMultiPlacement nyxFvCurve3FpL.names

private def c3fpMutProg0 : Program := nyxFvCurve3FpLib.blockProgram c3fpMutMpl 0
private def c3fpMutProg1 : Program := nyxFvCurve3FpLib.blockProgram c3fpMutMpl 1
private def c3fpMutProg2 : Program := nyxFvCurve3FpLib.blockProgram c3fpMutMpl 2

private def c3fpMutProgAll : Program :=
  { base := 2246892#64
    code := c3fpMutProg0.code ++ c3fpMutProg1.code ++ c3fpMutProg2.code
    externs := fun _ => none
    overrides := fun _ => none }

private def c3fpMutEntry : BitVec 64 :=
  nyxFvCurve3FpLib.fnAddr c3fpMutMpl "fv_bernstein_scalar_guard"

private def c3fpMutRs : List DisproofRegion :=
  [DisproofRegion.rw64 0x500000#64 0#64]

private def c3fpMutBase : Arm64.State :=
  mkDisproofState c3fpMutProgAll c3fpMutEntry
    (regs := [(.x0, 0x500000#64)])
    (rs := c3fpMutRs)

private def c3fpMutS0 : Arm64.State :=
  (((c3fpMutBase.writeVReg64 0#5 0x3ff0000000000000#64).writeVReg64
    1#5 0x3ff0000000000000#64).writeVReg64
    2#5 0x3ff0000000000000#64).writeVReg64
    3#5 0x7ff8000000000000#64

private theorem c3fpMut_codeLoaded_of_all {m : Arm64.Memory} (h : c3fpMutProgAll.CodeLoaded m) :
    nyxFvCurve3FpLib.CodeLoaded c3fpMutMpl m := by
  unfold MultiPlacedLib.CodeLoaded
  rw [Program.CodeLoaded] at h
  rcases h with ⟨_, _, hbyte⟩
  have hlen : nyxFvCurve3FpLib.blocks.length = 3 := by decide
  have hc0 : c3fpMutProg0.code.length = 48 := by decide
  have hc1 : c3fpMutProg1.code.length = 28 := by decide
  have hc2 : c3fpMutProg2.code.length = 152 := by decide
  have hca : c3fpMutProgAll.code.length = 228 := by decide
  have hbase0 : c3fpMutProg0.base = c3fpMutProgAll.base := by decide
  have hbase1 : c3fpMutProg1.base = c3fpMutProgAll.base + 48#64 := by decide
  have hbase2 : c3fpMutProg2.base = c3fpMutProgAll.base + 76#64 := by decide
  intro i hi
  rw [hlen] at hi
  rcases (by omega : i = 0 ∨ i = 1 ∨ i = 2) with rfl | rfl | rfl
  · change c3fpMutProg0.CodeLoaded m
    rw [Program.CodeLoaded]
    refine ⟨by decide, by decide, fun j hj => ?_⟩
    have hj0 : j < c3fpMutProg0.code.length := hj
    have hj' : j < c3fpMutProgAll.code.length := by rw [hca]; omega
    have h1 := hbyte j hj'
    rw [← hbase0] at h1
    have hget : c3fpMutProgAll.code[j]'hj' = c3fpMutProg0.code[j]'hj0 := by
      simp only [c3fpMutProgAll]
      rw [List.getElem_append_left (by simp [hc0]; omega), List.getElem_append_left hj0]
    rwa [hget] at h1
  · change c3fpMutProg1.CodeLoaded m
    rw [Program.CodeLoaded]
    refine ⟨by decide, by decide, fun j hj => ?_⟩
    have hj1 : j < c3fpMutProg1.code.length := hj
    have hj' : 48 + j < c3fpMutProgAll.code.length := by rw [hca]; omega
    have h1 := hbyte (48 + j) hj'
    have haddr : c3fpMutProgAll.base + BitVec.ofNat 64 (48 + j) = c3fpMutProg1.base + BitVec.ofNat 64 j := by
      rw [hbase1]; bv_omega
    rw [haddr] at h1
    have hget : c3fpMutProgAll.code[48 + j]'hj' = c3fpMutProg1.code[j]'hj1 := by
      simp only [c3fpMutProgAll]
      rw [List.getElem_append_left (by simp [hc0, hc1]; omega),
          List.getElem_append_right (by simp [hc0])]
      simp [hc0]
    rwa [hget] at h1
  · change c3fpMutProg2.CodeLoaded m
    rw [Program.CodeLoaded]
    refine ⟨by decide, by decide, fun j hj => ?_⟩
    have hj2 : j < c3fpMutProg2.code.length := hj
    have hj' : 76 + j < c3fpMutProgAll.code.length := by rw [hca]; omega
    have h1 := hbyte (76 + j) hj'
    have haddr : c3fpMutProgAll.base + BitVec.ofNat 64 (76 + j) = c3fpMutProg2.base + BitVec.ofNat 64 j := by
      rw [hbase2]; bv_omega
    rw [haddr] at h1
    have hget : c3fpMutProgAll.code[76 + j]'hj' = c3fpMutProg2.code[j]'hj2 := by
      simp only [c3fpMutProgAll]
      rw [List.getElem_append_right (by simp [hc0, hc1])]
      simp [hc0, hc1]
    rwa [hget] at h1

theorem curve3fp_nan_mutation_disproof : ¬ ScalarGuardNoThreshCheckStmt := by
  intro hBad
  rcases hBad with ⟨_, i, off, hlookup, hSubBad⟩
  have hlkp : lookupBlockSym "fv_bernstein_scalar_guard" nyxFvCurve3FpLib.blocks = some (2, 0) := by decide
  rw [hlkp] at hlookup
  injection hlookup with hp
  injection hp with hi _
  subst hi
  have hSubBadMpl := hSubBad c3fpMutMpl nyxFvCurve3FpLib_ok.1
  have hSafeBad : safe_subroutine_ok c3fpMutProg2 c3fpMutEntry
      (nyxFvCurve3FpLib.withCodeLoaded c3fpMutMpl scalarGuardNoThreshCheckSpec) :=
    fun x R s0 hentry hpre hcode =>
      Or.inl (hSubBadMpl x R s0 hentry.1 hentry.2.1 hpre hentry.2.2 hcode)
  let xMut : BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 × BitVec 64 :=
    (0x3ff0000000000000#64, 0x3ff0000000000000#64,
     0x3ff0000000000000#64, 0x7ff8000000000000#64,
     0x500000#64, 0#64)
  have hCodeAll : c3fpMutProgAll.CodeLoaded c3fpMutS0.mem :=
    buildDisproofMem_codeLoaded c3fpMutProgAll (List.map DisproofRegion.toSpec c3fpMutRs)
      (codeBase := 2246892#64) (codeLen := 228) (by decide) (by decide) (by decide) (by decide)
  have hCodeLib : nyxFvCurve3FpLib.CodeLoaded c3fpMutMpl c3fpMutS0.mem :=
    c3fpMut_codeLoaded_of_all hCodeAll
  have hCode2 : c3fpMutProg2.CodeLoaded c3fpMutS0.mem := hCodeLib 2 (by decide)
  have hEntry : AapcsEntry c3fpMutS0 c3fpMutEntry := ⟨rfl, rfl, by decide⟩
  have hSat : c3fpMutS0.mem ⊨ 0x500000#64 ↦₆₄ 0#64 := by
    have h := buildDisproofMem_satisfies c3fpMutProgAll c3fpMutRs
      (codeBase := 2246892#64) (codeLen := 228) (by decide) (by decide) (by decide)
    dsimp only [DisproofRegion.listToSepProp, DisproofRegion.toSepProp, c3fpMutRs] at h
    exact h
  have hPreGood : c3fpMutS0.mem ⊨
      (nyxFvCurve3FpLib.withCodeLoaded c3fpMutMpl scalarGuardSpec).pre xMut c3fpMutS0 ∗ emp := by
    dsimp only [MultiPlacedLib.withCodeLoaded, scalarGuardSpec]
    rw [sepConj_assoc, sepConj_emp, sepConj_comm _ ⌜_⌝, pure_sepConj_of_true hCodeLib,
      pure_sepConj_of_true (by decide)]
    exact hSat
  have hPreBad : c3fpMutS0.mem ⊨
      (nyxFvCurve3FpLib.withCodeLoaded c3fpMutMpl scalarGuardNoThreshCheckSpec).pre xMut c3fpMutS0 ∗ emp := by
    dsimp only [MultiPlacedLib.withCodeLoaded, scalarGuardNoThreshCheckSpec]
    rw [sepConj_assoc, sepConj_emp, sepConj_comm _ ⌜_⌝, pure_sepConj_of_true hCodeLib,
      pure_sepConj_of_true (by decide)]
    exact hSat
  have hGood := NyxBinary.Proofs.scalarGuard_subroutineOk
  rcases hGood with ⟨_, ig, _, hlkpG, hSubGood⟩
  rw [hlkp] at hlkpG
  injection hlkpG with hpg
  injection hpg with hig _
  subst hig
  have hGoodMpl := hSubGood c3fpMutMpl nyxFvCurve3FpLib_ok.1
  obtain ⟨sf, hSteps, hOut⟩ :=
    hGoodMpl xMut emp c3fpMutS0 hEntry.1 hEntry.2.1 hPreGood hEntry.2.2 hCode2
  rcases hOut with ⟨hRet, _, hPostGood⟩ | ⟨_, hFalse⟩ | ⟨_, _, hFalse⟩ | ⟨_, hFalse⟩
  · have hResGood : bernsteinScalarGuardF64
        0x3ff0000000000000#64 0x3ff0000000000000#64
        0x3ff0000000000000#64 0x7ff8000000000000#64 = (0#8, 0#64) := by decide
    have hResBad : bernsteinScalarGuardNoThreshCheck
        0x3ff0000000000000#64 0x3ff0000000000000#64
        0x3ff0000000000000#64 0x7ff8000000000000#64 = (2#8, 0x3ff0000000000000#64) := by decide
    dsimp only [MultiPlacedLib.withCodeLoaded, scalarGuardSpec] at hPostGood
    rw [hResGood, sepConj_emp] at hPostGood
    have hx0Good : (sf.readReg32 .x0).truncate 8 = 0#8 :=
      (satisfies_pure_sepConj _ _ _ |>.mp hPostGood).1
    have hPostFalse : ¬ (sf.mem ⊨
        (nyxFvCurve3FpLib.withCodeLoaded c3fpMutMpl scalarGuardNoThreshCheckSpec).post xMut c3fpMutS0 sf ∗ emp) := by
      intro hPostBad
      dsimp only [MultiPlacedLib.withCodeLoaded, scalarGuardNoThreshCheckSpec] at hPostBad
      rw [hResBad, sepConj_emp] at hPostBad
      have hx0Bad : (sf.readReg32 .x0).truncate 8 = 2#8 :=
        (satisfies_pure_sepConj _ _ _ |>.mp hPostBad).1
      rw [hx0Good] at hx0Bad
      cases hx0Bad
    exact not_safe_subroutine_ok_of_post_false xMut emp hEntry hCode2 hPreBad hSteps hRet hPostFalse
      (HaltsAtReturn.of_unaligned rfl (by decide)) hSafeBad
  · exact absurd ((satisfies_pure_sepConj _ _ _ |>.mp hFalse).1) False.elim
  · exact absurd ((satisfies_pure_sepConj _ _ _ |>.mp hFalse).1) False.elim
  · exact absurd ((satisfies_pure_sepConj _ _ _ |>.mp hFalse).1) False.elim

end NyxBinary.Tests
