-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Lean

/-!
# Trusted Closure & Rule 5 Audit for `NyxCore` (`TrustedClosure.lean`)

Verifies for all 17 `NyxCore` headline theorems:
1. Axiom cone uses only `std3` (`propext`, `Quot.sound`, `Classical.choice`).
2. Zero `arm64-semantics` (`Arm64.*`, `ProofLib.*`) or `Mathlib.*` modules loaded.
3. Rule 5: zero proof-tree (`NyxCore.Proofs.*`, `NyxCore.Tests.*`) constants unfolded in any
   headline type closure, every `NyxCore.Specs.*` module imports only `Specs`/`Init`/`Std`, and
   every public `NyxCore.Theorems.*` theorem is audited.
4. Measures repo TCB code line counts (C1 Bernstein3 vs Mixed).
-/

open Lean Meta System

namespace NyxTrustedClosure

structure Headline where
  label  : String
  name   : Name
  module : Name
  group  : String
  deriving Inhabited

def headlines : Array Headline := #[
  ⟨"C1-1", `NyxCore.Theorems.bernstein3_partition_of_unity, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-2", `NyxCore.Theorems.bernstein3_basis_nonneg, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-3", `NyxCore.Theorems.bernstein3_convex_hull_lb, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-4", `NyxCore.Theorems.bernstein3_lagrange_inversion_exact, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-5", `NyxCore.Theorems.bernstein3_subdivision_covers, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-6", `NyxCore.Theorems.bernstein3_subdivision_step_covers, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-7", `NyxCore.Theorems.bernstein3_convex_hull_fp_margin, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-8", `NyxCore.Theorems.bernstein3_lagrange_inversion_error_bound, `NyxCore.Theorems.Bernstein3, "C1"⟩,
  ⟨"C1-W", `NyxCore.Tests.bernstein3_non_vacuity, `NyxCore.Tests.Bernstein3NonVacuity, "C1"⟩,
  ⟨"C1-M", `NyxCore.Tests.bernstein3_mutation_disproof, `NyxCore.Tests.Bernstein3MutationDisproof, "C1"⟩,
  ⟨"M-1",  `NyxCore.Theorems.d3_perm_lt_six, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-2",  `NyxCore.Theorems.d4_dihedral_lt_eight, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-3",  `NyxCore.Theorems.sorted_tri_face_sorted, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-4",  `NyxCore.Theorems.d3_eq_sorted_tri_face, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-5",  `NyxCore.Theorems.d3_orbit_invariant_of_distinct, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-6",  `NyxCore.Theorems.d4_orbit_invariant_of_distinct, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-7",  `NyxCore.Theorems.d4_apply_dihedral_eq_canonical_quad_face, `NyxCore.Theorems.Mixed, "Mixed"⟩,
  ⟨"M-W",  `NyxCore.Tests.mixed_non_vacuity, `NyxCore.Tests.MixedNonVacuity, "Mixed"⟩,
  ⟨"M-M",  `NyxCore.Tests.mixed_mutation_disproof, `NyxCore.Tests.MixedMutationDisproof, "Mixed"⟩,
  ⟨"B1-1", `NyxCore.Theorems.rawCols_tile_in_bounds, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-2", `NyxCore.Theorems.rawCols_disjoint_tiles, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-3", `NyxCore.Theorems.rawCols_tile_u64_no_overflow, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-4", `NyxCore.Theorems.rawCols_row_chunk_partition_disjoint_and_covers, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-5", `NyxCore.Theorems.csr_indptr_monotone_le_nnz, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-6", `NyxCore.Theorems.csr_rows_into_get_unchecked_safe, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-7", `NyxCore.Theorems.csr_spmv_chunk_partition_exact, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-8", `NyxCore.Theorems.csr_from_triplets_valid_and_sorted, `NyxCore.Theorems.Linalg, "Linalg"⟩,
  ⟨"B1-W", `NyxCore.Tests.linalg_non_vacuity, `NyxCore.Tests.LinalgNonVacuity, "Linalg"⟩,
  ⟨"B1-M1", `NyxCore.Tests.rawCols_mutation_disproof, `NyxCore.Tests.LinalgMutationDisproof, "Linalg"⟩,
  ⟨"B1-M2", `NyxCore.Tests.csr_mutation_disproof, `NyxCore.Tests.LinalgMutationDisproof, "Linalg"⟩,
  ⟨"S-1",  `NyxCore.Theorems.storage_account_budget_safe, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-2",  `NyxCore.Theorems.storage_validate_solution_count_safe, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-3",  `NyxCore.Theorems.storage_capped_solution_capacity_bounded, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-4",  `NyxCore.Theorems.storage_packed_5d_slice_safe, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-5",  `NyxCore.Theorems.storage_packed_1d_slice_range_safe, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-6",  `NyxCore.Theorems.storage_packed_shape_from_tail_safe, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-7",  `NyxCore.Theorems.storage_check_shape_budget_zero_and_safe, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-8",  `NyxCore.Theorems.storage_packed_1d_rejects_neg_tail, `NyxCore.Theorems.Storage, "Storage"⟩,
  ⟨"S-W",  `NyxCore.Tests.storage_non_vacuity, `NyxCore.Tests.StorageNonVacuity, "Storage"⟩,
  ⟨"S-M",  `NyxCore.Tests.storage_neg_tail_mutation_disproof, `NyxCore.Tests.StorageMutationDisproof, "Storage"⟩
]

def std3 : Array Name := #[``propext, ``Quot.sound, ``Classical.choice]

def isProofOrTestMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "NyxCore.Proofs." || s.startsWith "NyxCore.Tests." ||
    s.startsWith "NyxCoreChallenge." || s.startsWith "NyxCoreSolution"

def isForbiddenExternalMod (m : Name) : Bool :=
  let s := m.toString
  s.startsWith "Arm64." || s.startsWith "ProofLib." || s.startsWith "Mathlib." || s == "Mathlib"

def isSpecMod (m : Name) : Bool :=
  m.toString.startsWith "NyxCore.Specs."

def isAllowedSpecImport (m : Name) : Bool :=
  let s := m.toString
  isSpecMod m || s.startsWith "Init" || s.startsWith "Std" || s == "Lean"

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

  -- 1. Zero Arm64 / ProofLib / Mathlib modules loaded
  let badExt := env.header.moduleNames.filter isForbiddenExternalMod
  for m in badExt do
    violations := violations.push s!"FORBIDDEN-MODULE: {m}"

  -- 2. Spec import hygiene
  for h : i in [:env.header.moduleNames.size] do
    let m := env.header.moduleNames[i]
    if isSpecMod m then
      for imp in env.header.moduleData[i]!.imports do
        if !isAllowedSpecImport imp.module then
          violations := violations.push s!"SPEC-IMPORT-VIOLATION: {m} imports {imp.module}"

  -- 3. Every theorem declared in NyxCore.Theorems.* must be in headlines
  let headlineSet : NameSet := headlines.foldl (fun s h => s.insert h.name) {}
  for (c, ci) in env.constants.toList do
    if let .thmInfo _ := ci then
      let m := modOf c
      if m.toString.startsWith "NyxCore.Theorems." && !c.isInternal && !isPrivateName c then
        if c.toString.startsWith "NyxCore.Theorems." && !headlineSet.contains c then
          violations := violations.push s!"UNREGISTERED-THEOREM: {c} in {m}"

  -- 4. Per-headline axioms + Rule 5 closure + unfolded repo modules
  let mut c1RepoMods : NameSet := {}
  let mut mixedRepoMods : NameSet := {}
  let mut linalgRepoMods : NameSet := {}
  let mut storageRepoMods : NameSet := {}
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
      if m.toString.startsWith "NyxCore." then
        if h.group == "C1" then c1RepoMods := c1RepoMods.insert m
        else if h.group == "Mixed" then mixedRepoMods := mixedRepoMods.insert m
        else if h.group == "Linalg" then linalgRepoMods := linalgRepoMods.insert m
        else storageRepoMods := storageRepoMods.insert m

  let mut c1CodeLines : Nat := 0
  let mut mixedCodeLines : Nat := 0
  let mut linalgCodeLines : Nat := 0
  let mut storageCodeLines : Nat := 0
  let mut md := "# NyxCore Trusted Closure Report\n\n"
  md := md ++ s!"- Headlines audited: {headlines.size}\n"
  md := md ++ s!"- Forbidden external modules (`Arm64`/`ProofLib`/`Mathlib`): {badExt.size}\n"
  md := md ++ s!"- Arm64 symbols in closure: {armCount}\n\n"
  md := md ++ "| Group | Unfolded Module | Code Lines |\n|---|---|---:|\n"
  for m in c1RepoMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    c1CodeLines := c1CodeLines + k
    md := md ++ s!"| C1 | `{m}` | {k} |\n"
  for m in mixedRepoMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    mixedCodeLines := mixedCodeLines + k
    md := md ++ s!"| Mixed | `{m}` | {k} |\n"
  for m in linalgRepoMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    linalgCodeLines := linalgCodeLines + k
    md := md ++ s!"| Linalg | `{m}` | {k} |\n"
  for m in storageRepoMods.toArray.qsort Name.lt do
    let k ← countCodeLines (modToRelLean m)
    storageCodeLines := storageCodeLines + k
    md := md ++ s!"| Storage | `{m}` | {k} |\n"
  md := md ++ s!"\n- C1 repo TCB code lines: {c1CodeLines} (budget <= 300)\n"
  md := md ++ s!"- Mixed repo TCB code lines: {mixedCodeLines}\n"
  md := md ++ s!"- Linalg (Track B1) repo TCB code lines: {linalgCodeLines}\n"
  md := md ++ s!"- Storage (Track A1-pure math) repo TCB code lines: {storageCodeLines}\n"
  md := md ++ s!"- Rule 5 / axiom / hygiene violations: {violations.size}\n"
  for v in violations do md := md ++ s!"  - {v}\n"

  IO.FS.createDirAll ".lake/trusted_closure"
  IO.FS.writeFile ".lake/trusted_closure/trusted_closure.md" md
  IO.println md
  if c1CodeLines > 300 then
    IO.eprintln s!"FAIL: C1 repo TCB {c1CodeLines} > 300"
    return 1
  return if violations.isEmpty then 0 else 1

end NyxTrustedClosure

unsafe def main : IO UInt32 := do
  let sysroot ← findSysroot
  initSearchPath sysroot
  enableInitializersExecution
  let env ← importModules #[{ module := `NyxCore }, { module := `NyxCoreSolution }] {} (trustLevel := 1024)
  let ctx : Core.Context := {
    fileName := "<trusted-closure>", fileMap := default, maxHeartbeats := 0, options := {} }
  let (rc, _, _) ← NyxTrustedClosure.runAudit.toIO ctx { env }
  return rc
