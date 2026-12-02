-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Lean

/-!
# Trusted Closure & Rule 5 Audit for `NyxMath` (`TrustedClosure.lean`)

Verifies for all 32 `NyxMath` headline theorems across Tracks C4a (`Cayley`), C2 (`Redheffer`),
C4b (`CraigBampton`), and C3 (`PragerSynge`):
1. Axiom cone uses only `std3` (`propext`, `Quot.sound`, `Classical.choice`).
2. Zero `arm64-semantics` (`Arm64.*`, `ProofLib.*`) modules loaded.
3. Rule 5: zero proof-tree (`NyxMath.Proofs.*`, `NyxMath.Tests.*`) constants unfolded in any
   headline type closure, every `NyxMath.Specs.*` module imports only allowed foundations
   (`Specs`/`Mathlib`/`Init`/`Std`), and every public `NyxMath.Theorems.*` theorem is audited.
4. Measures repo TCB code line counts per track.
-/

open Lean Meta System

namespace NyxMathTrustedClosure

structure Headline where
  label  : String
  name   : Name
  module : Name
  group  : String
  deriving Inhabited

def headlines : Array Headline := #[
  ⟨"C4a-1", `NyxMath.Theorems.cayley_zn_plus_one_invertible_of_passive, `NyxMath.Theorems.Cayley, "Cayley"⟩,
  ⟨"C4a-2", `NyxMath.Theorems.cayley_commutes, `NyxMath.Theorems.Cayley, "Cayley"⟩,
  ⟨"C4a-3", `NyxMath.Theorems.cayley_passive_contraction, `NyxMath.Theorems.Cayley, "Cayley"⟩,
  ⟨"C4a-4", `NyxMath.Theorems.cayley_lossless_unitary, `NyxMath.Theorems.Cayley, "Cayley"⟩,
  ⟨"C4a-5", `NyxMath.Theorems.cayley_reciprocal_symmetric, `NyxMath.Theorems.Cayley, "Cayley"⟩,
  ⟨"C4a-W", `NyxMath.Tests.cayley_non_vacuity, `NyxMath.Tests.CayleyNonVacuity, "Cayley"⟩,
  ⟨"C4a-M", `NyxMath.Tests.cayley_sign_mutation_disproof, `NyxMath.Tests.CayleyMutationDisproof, "Cayley"⟩,
  ⟨"C2-1",  `NyxMath.Theorems.redheffer_push_through_invertible, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-2",  `NyxMath.Theorems.redheffer_star_id_left, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-3",  `NyxMath.Theorems.redheffer_star_id_right, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-4",  `NyxMath.Theorems.redheffer_star_wave_semantics, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-5",  `NyxMath.Theorems.redheffer_star_preserves_passivity, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-6",  `NyxMath.Theorems.redheffer_star_preserves_unitarity, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-7",  `NyxMath.Theorems.redheffer_star_assoc, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-8",  `NyxMath.Theorems.redheffer_propagation_passive, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-9",  `NyxMath.Theorems.redheffer_pow_binary_eq_linear, `NyxMath.Theorems.Redheffer, "Redheffer"⟩,
  ⟨"C2-W",  `NyxMath.Tests.redheffer_non_vacuity, `NyxMath.Tests.RedhefferNonVacuity, "Redheffer"⟩,
  ⟨"C2-M",  `NyxMath.Tests.redheffer_sign_mutation_disproof, `NyxMath.Tests.RedhefferMutationDisproof, "Redheffer"⟩,
  ⟨"C4b-1", `NyxMath.Theorems.cb_congruence_spd, `NyxMath.Theorems.CraigBampton, "CraigBampton"⟩,
  ⟨"C4b-2", `NyxMath.Theorems.cb_port_basis_full_rank, `NyxMath.Theorems.CraigBampton, "CraigBampton"⟩,
  ⟨"C4b-3", `NyxMath.Theorems.cb_schur_augmented_spd, `NyxMath.Theorems.CraigBampton, "CraigBampton"⟩,
  ⟨"C4b-4", `NyxMath.Theorems.cb_schur_block_inverse_exact, `NyxMath.Theorems.CraigBampton, "CraigBampton"⟩,
  ⟨"C4b-5", `NyxMath.Theorems.cb_schur_complement_recovers_c_port, `NyxMath.Theorems.CraigBampton, "CraigBampton"⟩,
  ⟨"C4b-W", `NyxMath.Tests.cb_non_vacuity, `NyxMath.Tests.CraigBamptonNonVacuity, "CraigBampton"⟩,
  ⟨"C4b-M", `NyxMath.Tests.cb_missing_schur_mutation_disproof, `NyxMath.Tests.CraigBamptonMutationDisproof, "CraigBampton"⟩,
  ⟨"C3-1",  `NyxMath.Theorems.prager_synge_hypercircle, `NyxMath.Theorems.PragerSynge, "PragerSynge"⟩,
  ⟨"C3-2",  `NyxMath.Theorems.primal_capacitance_loewner_upper, `NyxMath.Theorems.PragerSynge, "PragerSynge"⟩,
  ⟨"C3-3",  `NyxMath.Theorems.dual_capacitance_loewner_lower, `NyxMath.Theorems.PragerSynge, "PragerSynge"⟩,
  ⟨"C3-4",  `NyxMath.Theorems.capacitance_sandwich_loewner, `NyxMath.Theorems.PragerSynge, "PragerSynge"⟩,
  ⟨"C3-5",  `NyxMath.Theorems.capacitance_midpoint_entrywise_error_bound, `NyxMath.Theorems.PragerSynge, "PragerSynge"⟩,
  ⟨"C3-W",  `NyxMath.Tests.prager_synge_non_vacuity, `NyxMath.Tests.PragerSyngeNonVacuity, "PragerSynge"⟩,
  ⟨"C3-M",  `NyxMath.Tests.prager_synge_orthogonality_mutation_disproof, `NyxMath.Tests.PragerSyngeMutationDisproof, "PragerSynge"⟩
]

def std3 : Array Name := #[``propext, ``Quot.sound, ``Classical.choice]

def isProofOrTestMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "NyxMath.Proofs." || s.startsWith "NyxMath.Tests." ||
    s.startsWith "NyxMathChallenge." || s.startsWith "NyxMathSolution"

def isForbiddenExternalMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "Arm64." || s.startsWith "ProofLib." || s == "Arm64" || s == "ProofLib"

def isSpecMod (m : Name) : Bool :=
  m.toString.startsWith "NyxMath.Specs."

def isAllowedSpecImport (m : Name) : Bool :=
  let s := m.toString
  isSpecMod m || s.startsWith "Init" || s.startsWith "Std" || s == "Lean" ||
    s.startsWith "Mathlib." || s == "Mathlib" ||
    s.startsWith "Batteries." || s == "Batteries" ||
    s.startsWith "Aesop" || s.startsWith "Qq"

def isCodeLine (line : String) : Bool :=
  let t := line.trimAscii.toString
  !t.isEmpty && !t.startsWith "--" && !t.startsWith "/-" && !t.startsWith "-/"

def countCodeLines (path : FilePath) : IO Nat := do
  if !(← path.pathExists) then return 0
  let lines ← IO.FS.lines path
  return lines.foldl (fun n l => if isCodeLine l then n + 1 else n) 0

def modToRelLean (m : Name) : FilePath :=
  let parts := m.components.map toString
  FilePath.mk ("/".intercalate parts ++ ".lean")

def collectClosure (env : Environment) (start : Name) : MetaM NameSet := do
  let mut visited : NameSet := {}
  let some info := env.find? start | throwError "missing constant {start}"
  let mut queue : Array Name := info.type.getUsedConstantsAsSet.toArray
  while !queue.isEmpty do
    let c := queue.back!
    queue := queue.pop
    if visited.contains c then continue
    visited := visited.insert c
    let some ci := env.find? c | continue
    let extra : NameSet ← match ci with
      | .thmInfo _ => pure {}
      | .defnInfo v =>
        if ← Meta.isProp v.type then pure {}
        else pure (v.type.getUsedConstantsAsSet ++ v.value.getUsedConstantsAsSet)
      | .opaqueInfo v =>
        if ← Meta.isProp v.type then pure {} else pure v.type.getUsedConstantsAsSet
      | .inductInfo v =>
        let mut s := v.type.getUsedConstantsAsSet
        for ct in v.ctors do s := s.insert ct
        pure s
      | .ctorInfo v => pure v.type.getUsedConstantsAsSet
      | .recInfo v => pure v.type.getUsedConstantsAsSet
      | .axiomInfo v => pure v.type.getUsedConstantsAsSet
      | .quotInfo v => pure v.type.getUsedConstantsAsSet
    for d in extra do
      if !visited.contains d then queue := queue.push d
  return visited

def runAudit : MetaM UInt32 := do
  let env ← getEnv
  let modOf (c : Name) : Name :=
    match env.getModuleIdxFor? c with
    | some i => env.header.moduleNames[i.toNat]!
    | none => `«(current)»

  let mut violations : Array String := #[]

  let badExt := env.header.moduleNames.filter isForbiddenExternalMod
  for m in badExt do
    violations := violations.push s!"FORBIDDEN-MODULE: {m}"

  for h : i in [:env.header.moduleNames.size] do
    let m := env.header.moduleNames[i]
    if isSpecMod m then
      for imp in env.header.moduleData[i]!.imports do
        if !isAllowedSpecImport imp.module then
          violations := violations.push s!"SPEC-IMPORT-VIOLATION: {m} imports {imp.module}"

  let headlineSet : NameSet := headlines.foldl (fun s h => s.insert h.name) {}
  for (c, ci) in env.constants.toList do
    if let .thmInfo _ := ci then
      let m := modOf c
      if m.toString.startsWith "NyxMath.Theorems." && !c.isInternal && !isPrivateName c then
        if c.toString.startsWith "NyxMath.Theorems." && !headlineSet.contains c then
          violations := violations.push s!"UNREGISTERED-THEOREM: {c} in {m}"

  let mut cayleyMods : NameSet := {}
  let mut redhefferMods : NameSet := {}
  let mut cbMods : NameSet := {}
  let mut psMods : NameSet := {}
  let mut armCount : Nat := 0
  for h in headlines do
    let axs ← collectAxioms h.name
    let badAx := axs.filter (!std3.contains ·)
    if !badAx.isEmpty then
      violations := violations.push s!"BAD-AXIOM in {h.name}: {badAx.toList}"
    let cl ← collectClosure env h.name
    for c in cl do
      let m := modOf c
      if isForbiddenExternalMod m then
        armCount := armCount + 1
        violations := violations.push s!"EXTERNAL-IN-CLOSURE: {c} ({m}) in {h.name}"
      if isProofOrTestMod m then
        violations := violations.push s!"RULE5-PROOF-IN-CLOSURE: {c} ({m}) in {h.name}"
      if m.toString.startsWith "NyxMath." then
        if h.group == "Cayley" then cayleyMods := cayleyMods.insert m
        else if h.group == "Redheffer" then redhefferMods := redhefferMods.insert m
        else if h.group == "CraigBampton" then cbMods := cbMods.insert m
        else psMods := psMods.insert m

  let mut cayleyLines : Nat := 0
  let mut redhefferLines : Nat := 0
  let mut cbLines : Nat := 0
  let mut psLines : Nat := 0
  let mut md := "# NyxMath Trusted Closure Report\n\n"
  md := md ++ s!"- Headlines audited: {headlines.size}\n"
  md := md ++ s!"- Forbidden external modules (`Arm64`/`ProofLib`): {badExt.size}\n"
  md := md ++ s!"- Arm64/ProofLib symbols in closure: {armCount}\n\n"
  md := md ++ "| Group | Unfolded Module | Code Lines |\n|---|---|---:|\n"
  for m in cayleyMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    cayleyLines := cayleyLines + k
    md := md ++ s!"| Cayley (C4a) | `{m}` | {k} |\n"
  for m in redhefferMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    redhefferLines := redhefferLines + k
    md := md ++ s!"| Redheffer (C2) | `{m}` | {k} |\n"
  for m in cbMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    cbLines := cbLines + k
    md := md ++ s!"| CraigBampton (C4b) | `{m}` | {k} |\n"
  for m in psMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    psLines := psLines + k
    md := md ++ s!"| PragerSynge (C3) | `{m}` | {k} |\n"
  md := md ++ s!"\n- C4a Cayley repo TCB code lines: {cayleyLines}\n"
  md := md ++ s!"- C2 Redheffer repo TCB code lines: {redhefferLines}\n"
  md := md ++ s!"- C4b Craig-Bampton repo TCB code lines: {cbLines}\n"
  md := md ++ s!"- C3 Prager-Synge repo TCB code lines: {psLines}\n"
  md := md ++ s!"- Rule 5 / axiom / hygiene violations: {violations.size}\n"
  for v in violations do md := md ++ s!"  - {v}\n"

  IO.FS.createDirAll ".lake/trusted_closure"
  IO.FS.writeFile ".lake/trusted_closure/trusted_closure.md" md
  IO.println md
  return if violations.isEmpty then 0 else 1

end NyxMathTrustedClosure

unsafe def main : IO UInt32 := do
  let sysroot ← findSysroot
  initSearchPath sysroot
  enableInitializersExecution
  let env ← importModules #[{ module := `NyxMath }, { module := `NyxMathSolution }] {} (trustLevel := 1024)
  let ctx : Core.Context := {
    fileName := "<trusted-closure>", fileMap := default, maxHeartbeats := 0, options := {} }
  let (rc, _, _) ← NyxMathTrustedClosure.runAudit.toIO ctx { env }
  return rc
