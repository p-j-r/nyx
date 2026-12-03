-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Lean

/-!
# Trusted Closure & Rule 5 Audit for `NyxBinary` (`TrustedClosure.lean`)

Verifies for all 12 `NyxBinary` headline theorems:
1. Axiom cone uses only `std3` (`propext`, `Quot.sound`, `Classical.choice`).
2. Zero `Mathlib.*` or `Arm64.Testing.*` modules loaded.
3. Spec import hygiene: `NyxBinary.Specs.*` and `NyxCore.Specs.*` import only trusted modules
   (`Arm64`, `Arm64.Trusted.*`, `NyxCore.Specs.*`, `NyxBinary.Specs.*`, `NyxBinary.Generated.NyxFvMixedPlacedObj`,
   `NyxBinary.Generated.NyxFvMixedElfObj`, `Init*`, `Std*`, `Lean`).
4. Rule 5: zero `ProofLib.*`, `Arm64.Testing.*`, `NyxBinary.Proofs.*`, `NyxBinary.Tests.*`,
   `NyxCore.Proofs.*`, `NyxCore.Tests.*`, `PlacedWitness`, `ElfFacts`, or `Mathlib.*` constants
   unfolded in any headline type/spec closure; every public `NyxBinary.Theorems.*` theorem audited.
5. Enforces A4 repo TCB code-line budget (`NyxBinary.Specs.*` + `NyxBinary.Theorems.*` <= 500 code lines).
-/

open Lean Meta System

namespace NyxBinaryTrustedClosure

structure Headline where
  label  : String
  name   : Name
  module : Name
  deriving Inhabited

def headlines : Array Headline := #[
  ⟨"A4-0",  `NyxBinary.Theorems.nyxFvMixed_linkedIn, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-1",  `NyxBinary.Theorems.sorted_tri_face_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-2",  `NyxBinary.Theorems.d3_perm_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-3",  `NyxBinary.Theorems.d3_apply_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-4",  `NyxBinary.Theorems.d4_dihedral_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-5",  `NyxBinary.Theorems.d4_apply_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-6",  `NyxBinary.Theorems.canonical_quad_by_keys_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-7",  `NyxBinary.Theorems.canonical_quad_face_core_ok, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-8",  `NyxBinary.Theorems.canonical_quad_face_subroutineOk, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-9",  `NyxBinary.Theorems.mixed_binary_spec_invariants, `NyxBinary.Theorems.Mixed⟩,
  ⟨"A4-W",  `NyxBinary.Tests.nyxFvMixed_non_vacuity, `NyxBinary.Tests.NonVacuity⟩,
  ⟨"A4-M",  `NyxBinary.Tests.d3_apply_perm6_panic_disproof, `NyxBinary.Tests.MutationDisproof⟩,
  ⟨"A1-0",  `NyxBinary.Theorems.nyxFvStorage_linkedIn, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-1",  `NyxBinary.Theorems.account_budget_bytes_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-2",  `NyxBinary.Theorems.capped_solution_capacity_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-3",  `NyxBinary.Theorems.validate_solution_count_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-4",  `NyxBinary.Theorems.packed_5d_slice_bytes_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-5",  `NyxBinary.Theorems.packed_shape_from_tail_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-6",  `NyxBinary.Theorems.packed_1d_slice_range_core_ok, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-7",  `NyxBinary.Theorems.packed_1d_slice_range_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-8",  `NyxBinary.Theorems.check_shape_budget_core_ok, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-9",  `NyxBinary.Theorems.check_shape_budget_subroutineOk, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-10", `NyxBinary.Theorems.storage_binary_spec_invariants, `NyxBinary.Theorems.Storage⟩,
  ⟨"A1-W",  `NyxBinary.Tests.nyxFvStorage_non_vacuity, `NyxBinary.Tests.StorageNonVacuity⟩,
  ⟨"A1-M",  `NyxBinary.Tests.packed_1d_clamped_mutation_disproof, `NyxBinary.Tests.StorageMutationDisproof⟩,
  ⟨"C1FP-0", `NyxBinary.Theorems.nyxFvCurve3Fp_linkedIn, `NyxBinary.Theorems.Curve3Fp⟩,
  ⟨"C1FP-1", `NyxBinary.Theorems.bernstein_is_finite_pos_det_subroutineOk, `NyxBinary.Theorems.Curve3Fp⟩,
  ⟨"C1FP-2", `NyxBinary.Theorems.bernstein_margin_f64_subroutineOk, `NyxBinary.Theorems.Curve3Fp⟩,
  ⟨"C1FP-3", `NyxBinary.Theorems.bernstein_scalar_guard_subroutineOk, `NyxBinary.Theorems.Curve3Fp⟩,
  ⟨"C1FP-4", `NyxBinary.Theorems.curve3fp_nan_inf_never_certifies, `NyxBinary.Theorems.Curve3Fp⟩,
  ⟨"C1FP-5", `NyxBinary.Theorems.curve3fp_certify_implies_strict_margin, `NyxBinary.Theorems.Curve3Fp⟩,
  ⟨"C1FP-W", `NyxBinary.Tests.nyxFvCurve3Fp_non_vacuity, `NyxBinary.Tests.Curve3FpNonVacuity⟩,
  ⟨"C1FP-M", `NyxBinary.Tests.curve3fp_nan_mutation_disproof, `NyxBinary.Tests.Curve3FpMutationDisproof⟩
]

def std3 : Array Name := #[``propext, ``Quot.sound, ``Classical.choice]

def isForbiddenProofOrUntrustedMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "ProofLib" || s.startsWith "Arm64.Testing" ||
    s.startsWith "NyxBinary.Proofs." || s.startsWith "NyxBinary.Tests." ||
    s.startsWith "NyxBinaryChallenge" || s.startsWith "NyxBinarySolution" ||
    s.startsWith "NyxCore.Proofs." || s.startsWith "NyxCore.Tests." ||
    s.startsWith "Mathlib" ||
    s == "NyxBinary.Generated.NyxFvMixedPlacedWitness" ||
    s == "NyxBinary.Generated.NyxFvMixedElfFacts" ||
    s == "NyxBinary.GeneratedStorage.NyxFvStoragePlacedWitness" ||
    s == "NyxBinary.GeneratedStorage.NyxFvStorageElfFacts" ||
    s == "NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedWitness" ||
    s == "NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpElfFacts"

def isForbiddenGlobalMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "Mathlib" || s.startsWith "Arm64.Testing"

def isSpecMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "NyxBinary.Specs." || s.startsWith "NyxCore.Specs."

def isAllowedSpecImport (m : Name) : Bool :=
  let s := m.toString
  isSpecMod m ||
    s == "Arm64" || s.startsWith "Arm64.Trusted." ||
    s == "NyxBinary.Generated.NyxFvMixedPlacedObj" ||
    s == "NyxBinary.Generated.NyxFvMixedElfObj" ||
    s == "NyxBinary.GeneratedStorage.NyxFvStoragePlacedObj" ||
    s == "NyxBinary.GeneratedStorage.NyxFvStorageElfObj" ||
    s == "NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedObj" ||
    s == "NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpElfObj" ||
    s.startsWith "Init" || s.startsWith "Std" || s == "Lean"

def isCodeLine (line : String) : Bool :=
  let t := line.trimAscii.toString
  !t.isEmpty && !t.startsWith "--" && !t.startsWith "/-" && !t.startsWith "-/"

def countCodeLines (path : FilePath) : IO Nat := do
  if !(← path.pathExists) then return 0
  let lines ← IO.FS.lines path
  return lines.foldl (fun n l => if isCodeLine l then n + 1 else n) 0

def modToRepoPath (m : Name) : FilePath :=
  let parts := m.components.map toString
  let rel := "/".intercalate parts ++ ".lean"
  if m.toString.startsWith "NyxCore." then FilePath.mk ("../core/" ++ rel)
  else FilePath.mk rel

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

  -- 1. Zero Mathlib / Arm64.Testing modules loaded
  let badGlob := env.header.moduleNames.filter isForbiddenGlobalMod
  for m in badGlob do
    violations := violations.push s!"FORBIDDEN-MODULE: {m}"

  -- 2. Spec import hygiene
  for h : i in [:env.header.moduleNames.size] do
    let m := env.header.moduleNames[i]
    if isSpecMod m then
      for imp in env.header.moduleData[i]!.imports do
        if !isAllowedSpecImport imp.module then
          violations := violations.push s!"SPEC-IMPORT-VIOLATION: {m} imports {imp.module}"

  -- 3. Every public theorem in NyxBinary.Theorems.* must be audited
  let headlineSet : NameSet := headlines.foldl (fun s h => s.insert h.name) {}
  for (c, ci) in env.constants.toList do
    if let .thmInfo _ := ci then
      let m := modOf c
      if m.toString.startsWith "NyxBinary.Theorems." && !c.isInternal && !isPrivateName c then
        if c.toString.startsWith "NyxBinary.Theorems." && !headlineSet.contains c then
          violations := violations.push s!"UNREGISTERED-THEOREM: {c} in {m}"

  -- 4. Per-headline axioms + Rule 5 type closure audit
  let mut nyxBinTcbMods : NameSet := {}
  let mut armTrustedSet : NameSet := {}
  let mut proofLibInClosure : Nat := 0
  for h in headlines do
    let axs ← collectAxioms h.name
    let badAx := axs.filter (!std3.contains ·)
    if !badAx.isEmpty then
      violations := violations.push s!"BAD-AXIOM in {h.name}: {badAx.toList}"
    let cl ← collectClosure env h.name
    for c in cl do
      let m := modOf c
      if isForbiddenProofOrUntrustedMod m then
        proofLibInClosure := proofLibInClosure + 1
        violations := violations.push s!"RULE5-UNTRUSTED-IN-CLOSURE: {c} ({m}) in {h.name}"
      if m.toString.startsWith "Arm64.Trusted." || m.toString == "Arm64" then
        armTrustedSet := armTrustedSet.insert m
      if m.toString.startsWith "NyxBinary.Specs." || m.toString.startsWith "NyxBinary.Theorems." ||
          m.toString.startsWith "NyxCore.Specs." then
        nyxBinTcbMods := nyxBinTcbMods.insert m

  let mut a4OnlyLines : Nat := 0
  let mut a4TransLines : Nat := 0
  let mut md := "# NyxBinary Trusted Closure Report\n\n"
  md := md ++ s!"- Headlines audited: {headlines.size}\n"
  md := md ++ s!"- Forbidden external modules (`Mathlib`/`Arm64.Testing`): {badGlob.size}\n"
  md := md ++ s!"- Untrusted/`ProofLib` symbols in spec closure: {proofLibInClosure}\n"
  md := md ++ s!"- `Arm64.Trusted.*` modules in spec closure: {armTrustedSet.size}\n\n"
  md := md ++ "| Layer | Hand-Authored TCB Module | Code Lines |\n|---|---|---:|\n"
  for m in nyxBinTcbMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRepoPath m)
    a4TransLines := a4TransLines + k
    if m.toString.startsWith "NyxBinary." then
      a4OnlyLines := a4OnlyLines + k
      md := md ++ s!"| Binary | `{m}` | {k} |\n"
    else
      md := md ++ s!"| Core-Spec (transitive) | `{m}` | {k} |\n"
  let specPkgLines ← countCodeLines "NyxBinary/Specs/Mixed.lean"
  let thmPkgLines ← countCodeLines "NyxBinary/Theorems/Mixed.lean"
  let stgSpecLines ← countCodeLines "NyxBinary/Specs/Storage.lean"
  let stgThmLines ← countCodeLines "NyxBinary/Theorems/Storage.lean"
  let c3fpSpecLines ← countCodeLines "NyxBinary/Specs/Curve3Fp.lean"
  let c3fpThmLines ← countCodeLines "NyxBinary/Theorems/Curve3Fp.lean"
  md := md ++ s!"\n- A4 Mixed hand-authored repo TCB (`NyxBinary/Specs/Mixed.lean` {specPkgLines} + `NyxBinary/Theorems/Mixed.lean` {thmPkgLines}): {specPkgLines + thmPkgLines} code lines (budget <= 500)\n"
  md := md ++ s!"- A1-pure Storage hand-authored repo TCB (`NyxBinary/Specs/Storage.lean` {stgSpecLines} + `NyxBinary/Theorems/Storage.lean` {stgThmLines}): {stgSpecLines + stgThmLines} code lines (budget <= 500)\n"
  md := md ++ s!"- C1-FP Curve3Fp hand-authored repo TCB (`NyxBinary/Specs/Curve3Fp.lean` {c3fpSpecLines} + `NyxBinary/Theorems/Curve3Fp.lean` {c3fpThmLines}): {c3fpSpecLines + c3fpThmLines} code lines (budget <= 500)\n"
  md := md ++ s!"- Transitive hand-authored TCB (incl. `NyxCore.Specs.*`): {a4TransLines} code lines\n"
  md := md ++ s!"- Rule 5 / axiom / hygiene violations: {violations.size}\n"
  for v in violations do md := md ++ s!"  - {v}\n"

  IO.FS.createDirAll ".lake/trusted_closure"
  IO.FS.writeFile ".lake/trusted_closure/trusted_closure.md" md
  IO.println md
  if specPkgLines + thmPkgLines > 500 then
    IO.eprintln s!"FAIL: A4 repo TCB {specPkgLines + thmPkgLines} > 500"
    return 1
  if stgSpecLines + stgThmLines > 500 then
    IO.eprintln s!"FAIL: A1-pure repo TCB {stgSpecLines + stgThmLines} > 500"
    return 1
  if c3fpSpecLines + c3fpThmLines > 500 then
    IO.eprintln s!"FAIL: C1-FP repo TCB {c3fpSpecLines + c3fpThmLines} > 500"
    return 1
  return if violations.isEmpty then 0 else 1

end NyxBinaryTrustedClosure

unsafe def main : IO UInt32 := do
  let sysroot ← findSysroot
  initSearchPath sysroot
  enableInitializersExecution
  let env ← importModules #[{ module := `NyxBinary }, { module := `NyxBinarySolution }] {} (trustLevel := 1024)
  let ctx : Core.Context := {
    fileName := "<trusted-closure>", fileMap := default, maxHeartbeats := 0, options := {} }
  let (rc, _, _) ← NyxBinaryTrustedClosure.runAudit.toIO ctx { env }
  return rc
