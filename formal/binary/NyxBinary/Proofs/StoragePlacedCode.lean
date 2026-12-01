-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Storage
import NyxBinary.GeneratedStorage.NyxFvStoragePlacedObj
import ProofLib
import ProofLib.GenPlacedFetches
import ProofLib.ProgramReflection
import ProofLib.ProgramReflection.SortedFresh
import ProofLib.Placed.Transfer
import ProofLib.Placed.Multi
import ProofLib.SepLogic
import ProofLib.Sep.Interval

/-!
# Multi-Block Placed Code Helpers for `nyx-fv-storage` (`NyxBinary.Proofs.StoragePlacedCode`)

Defines the `NyxStoragePlaced` placement bundle across all 10 blocks (`0..9`) of
`nyxFvStorageLib`, `WordTree`-backed instruction fetch and `fnOff` reflection via
`gen_placed_fetches` / `gen_placed_fnOffs`, and multi-block relocation resolution lemmas.
-/

set_option autoImplicit false
set_option maxRecDepth 200000
set_option linter.literalFetch false

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib ProofLib.ProgramReflection ProofLib.GenPlacedFetches
open NyxBinary NyxBinary.Specs.Storage

/-! ## Placed Program Bundle across Blocks 0..9 -/

def nyxStgLib0 : Obj.PlacedLib := nyxFvStorageLib.blockLib 0
def nyxStgLib1 : Obj.PlacedLib := nyxFvStorageLib.blockLib 1
def nyxStgLib2 : Obj.PlacedLib := nyxFvStorageLib.blockLib 2
def nyxStgLib3 : Obj.PlacedLib := nyxFvStorageLib.blockLib 3
def nyxStgLib4 : Obj.PlacedLib := nyxFvStorageLib.blockLib 4
def nyxStgLib5 : Obj.PlacedLib := nyxFvStorageLib.blockLib 5
def nyxStgLib6 : Obj.PlacedLib := nyxFvStorageLib.blockLib 6
def nyxStgLib7 : Obj.PlacedLib := nyxFvStorageLib.blockLib 7
def nyxStgLib8 : Obj.PlacedLib := nyxFvStorageLib.blockLib 8
def nyxStgLib9 : Obj.PlacedLib := nyxFvStorageLib.blockLib 9

@[simp] theorem nyxFvStorageLib_blocks_length : nyxFvStorageLib.blocks.length = 10 := rfl

structure NyxStoragePlaced where
  mpl : Obj.MultiPlacement
  mplPlaceable : nyxFvStorageLib.Placeable mpl

def NyxStoragePlaced.pl0 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 0
def NyxStoragePlaced.pl1 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 1
def NyxStoragePlaced.pl2 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 2
def NyxStoragePlaced.pl3 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 3
def NyxStoragePlaced.pl4 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 4
def NyxStoragePlaced.pl5 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 5
def NyxStoragePlaced.pl6 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 6
def NyxStoragePlaced.pl7 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 7
def NyxStoragePlaced.pl8 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 8
def NyxStoragePlaced.pl9 (P : NyxStoragePlaced) : Obj.Placement := nyxFvStorageLib.blockPlacement P.mpl 9

@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl1_ρ (P : NyxStoragePlaced) : P.pl1.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl2_ρ (P : NyxStoragePlaced) : P.pl2.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl3_ρ (P : NyxStoragePlaced) : P.pl3.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl4_ρ (P : NyxStoragePlaced) : P.pl4.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl5_ρ (P : NyxStoragePlaced) : P.pl5.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl6_ρ (P : NyxStoragePlaced) : P.pl6.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl7_ρ (P : NyxStoragePlaced) : P.pl7.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl8_ρ (P : NyxStoragePlaced) : P.pl8.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl9_ρ (P : NyxStoragePlaced) : P.pl9.ρ = P.pl0.ρ := rfl

@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl_ρ_checkShape (P : NyxStoragePlaced) :
    P.pl0.ρ "nyx_storage::budget_core::check_shape_budget_core" = P.pl7.base := by
  have h : Obj.lookupBlockSym "nyx_storage::budget_core::check_shape_budget_core"
      nyxFvStorageLib.blocks = some (7, 0) := by decide
  simp [NyxStoragePlaced.pl0, NyxStoragePlaced.pl7, MultiPlacedLib.blockPlacement, MultiPlacedLib.resolve, h]

@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl_ρ_packed1d (P : NyxStoragePlaced) :
    P.pl0.ρ "nyx_storage::budget_core::packed_1d_slice_range_core" = P.pl8.base := by
  have h : Obj.lookupBlockSym "nyx_storage::budget_core::packed_1d_slice_range_core"
      nyxFvStorageLib.blocks = some (8, 0) := by decide
  simp [NyxStoragePlaced.pl0, NyxStoragePlaced.pl8, MultiPlacedLib.blockPlacement, MultiPlacedLib.resolve, h]

@[simp, arm64_norm, wp_norm] theorem NyxStoragePlaced.pl_ρ_cappedCap (P : NyxStoragePlaced) :
    P.pl0.ρ "nyx_storage::budget_core::capped_solution_capacity_core" = P.pl9.base := by
  have h : Obj.lookupBlockSym "nyx_storage::budget_core::capped_solution_capacity_core"
      nyxFvStorageLib.blocks = some (9, 0) := by decide
  simp [NyxStoragePlaced.pl0, NyxStoragePlaced.pl9, MultiPlacedLib.blockPlacement, MultiPlacedLib.resolve, h]

theorem NyxStoragePlaced.placeable0 (P : NyxStoragePlaced) : nyxStgLib0.Placeable P.pl0 :=
  nyxFvStorageLib.placeable_blockLib (i := 0) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable1 (P : NyxStoragePlaced) : nyxStgLib1.Placeable P.pl1 :=
  nyxFvStorageLib.placeable_blockLib (i := 1) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable2 (P : NyxStoragePlaced) : nyxStgLib2.Placeable P.pl2 :=
  nyxFvStorageLib.placeable_blockLib (i := 2) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable3 (P : NyxStoragePlaced) : nyxStgLib3.Placeable P.pl3 :=
  nyxFvStorageLib.placeable_blockLib (i := 3) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable4 (P : NyxStoragePlaced) : nyxStgLib4.Placeable P.pl4 :=
  nyxFvStorageLib.placeable_blockLib (i := 4) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable5 (P : NyxStoragePlaced) : nyxStgLib5.Placeable P.pl5 :=
  nyxFvStorageLib.placeable_blockLib (i := 5) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable6 (P : NyxStoragePlaced) : nyxStgLib6.Placeable P.pl6 :=
  nyxFvStorageLib.placeable_blockLib (i := 6) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable7 (P : NyxStoragePlaced) : nyxStgLib7.Placeable P.pl7 :=
  nyxFvStorageLib.placeable_blockLib (i := 7) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable8 (P : NyxStoragePlaced) : nyxStgLib8.Placeable P.pl8 :=
  nyxFvStorageLib.placeable_blockLib (i := 8) (by decide) P.mplPlaceable
theorem NyxStoragePlaced.placeable9 (P : NyxStoragePlaced) : nyxStgLib9.Placeable P.pl9 :=
  nyxFvStorageLib.placeable_blockLib (i := 9) (by decide) P.mplPlaceable

noncomputable def nyxStgProg0 (P : NyxStoragePlaced) : Program := nyxStgLib0.program P.pl0
noncomputable def nyxStgProg1 (P : NyxStoragePlaced) : Program := nyxStgLib1.program P.pl1
noncomputable def nyxStgProg2 (P : NyxStoragePlaced) : Program := nyxStgLib2.program P.pl2
noncomputable def nyxStgProg3 (P : NyxStoragePlaced) : Program := nyxStgLib3.program P.pl3
noncomputable def nyxStgProg4 (P : NyxStoragePlaced) : Program := nyxStgLib4.program P.pl4
noncomputable def nyxStgProg5 (P : NyxStoragePlaced) : Program := nyxStgLib5.program P.pl5
noncomputable def nyxStgProg6 (P : NyxStoragePlaced) : Program := nyxStgLib6.program P.pl6
noncomputable def nyxStgProg7 (P : NyxStoragePlaced) : Program := nyxStgLib7.program P.pl7
noncomputable def nyxStgProg8 (P : NyxStoragePlaced) : Program := nyxStgLib8.program P.pl8
noncomputable def nyxStgProg9 (P : NyxStoragePlaced) : Program := nyxStgLib9.program P.pl9

private theorem program_stg_rebase_aux (b : BitVec 64) (c : List (BitVec 8))
    (syms st : List (String × Nat))
    (X O : String → Option (State → State)) :
    Program.rebase { base := b, code := c, symbols := syms, stubs := st } b X O =
      { base := b, code := c, symbols := syms, stubs := st, externs := X, overrides := O } := rfl

theorem nyxStgBlockProg_rebase (P : NyxStoragePlaced) (i : Nat)
    (X : String → Option (State → State) := fun _ => none)
    (O : String → Option (State → State) := fun _ => none) :
    ((nyxFvStorageLib.blockLib i).program (nyxFvStorageLib.blockPlacement P.mpl i)).rebase
        (nyxFvStorageLib.blockPlacement P.mpl i).base X O =
      nyxFvStorageLib.blockProgram P.mpl i X O :=
  let lib := nyxFvStorageLib.blockLib i
  let pl := nyxFvStorageLib.blockPlacement P.mpl i
  program_stg_rebase_aux pl.base (lib.text.patched pl) lib.text.symbols
    (lib.text.externs.map fun e => (e, (pl.ρ e - pl.base).toNat)) X O

theorem nyxStgProg0_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg0 P).rebase P.pl0.base X O = nyxFvStorageLib.blockProgram P.mpl 0 X O := nyxStgBlockProg_rebase P 0 X O
theorem nyxStgProg1_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg1 P).rebase P.pl1.base X O = nyxFvStorageLib.blockProgram P.mpl 1 X O := nyxStgBlockProg_rebase P 1 X O
theorem nyxStgProg2_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg2 P).rebase P.pl2.base X O = nyxFvStorageLib.blockProgram P.mpl 2 X O := nyxStgBlockProg_rebase P 2 X O
theorem nyxStgProg3_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg3 P).rebase P.pl3.base X O = nyxFvStorageLib.blockProgram P.mpl 3 X O := nyxStgBlockProg_rebase P 3 X O
theorem nyxStgProg4_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg4 P).rebase P.pl4.base X O = nyxFvStorageLib.blockProgram P.mpl 4 X O := nyxStgBlockProg_rebase P 4 X O
theorem nyxStgProg5_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg5 P).rebase P.pl5.base X O = nyxFvStorageLib.blockProgram P.mpl 5 X O := nyxStgBlockProg_rebase P 5 X O
theorem nyxStgProg6_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg6 P).rebase P.pl6.base X O = nyxFvStorageLib.blockProgram P.mpl 6 X O := nyxStgBlockProg_rebase P 6 X O
theorem nyxStgProg7_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg7 P).rebase P.pl7.base X O = nyxFvStorageLib.blockProgram P.mpl 7 X O := nyxStgBlockProg_rebase P 7 X O
theorem nyxStgProg8_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg8 P).rebase P.pl8.base X O = nyxFvStorageLib.blockProgram P.mpl 8 X O := nyxStgBlockProg_rebase P 8 X O
theorem nyxStgProg9_rebase (P : NyxStoragePlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxStgProg9 P).rebase P.pl9.base X O = nyxFvStorageLib.blockProgram P.mpl 9 X O := nyxStgBlockProg_rebase P 9 X O

@[simp] theorem nyxStgProg0_base (P : NyxStoragePlaced) : (nyxStgProg0 P).base = P.pl0.base := rfl
@[simp] theorem nyxStgProg1_base (P : NyxStoragePlaced) : (nyxStgProg1 P).base = P.pl1.base := rfl
@[simp] theorem nyxStgProg2_base (P : NyxStoragePlaced) : (nyxStgProg2 P).base = P.pl2.base := rfl
@[simp] theorem nyxStgProg3_base (P : NyxStoragePlaced) : (nyxStgProg3 P).base = P.pl3.base := rfl
@[simp] theorem nyxStgProg4_base (P : NyxStoragePlaced) : (nyxStgProg4 P).base = P.pl4.base := rfl
@[simp] theorem nyxStgProg5_base (P : NyxStoragePlaced) : (nyxStgProg5 P).base = P.pl5.base := rfl
@[simp] theorem nyxStgProg6_base (P : NyxStoragePlaced) : (nyxStgProg6 P).base = P.pl6.base := rfl
@[simp] theorem nyxStgProg7_base (P : NyxStoragePlaced) : (nyxStgProg7 P).base = P.pl7.base := rfl
@[simp] theorem nyxStgProg8_base (P : NyxStoragePlaced) : (nyxStgProg8 P).base = P.pl8.base := rfl
@[simp] theorem nyxStgProg9_base (P : NyxStoragePlaced) : (nyxStgProg9 P).base = P.pl9.base := rfl

theorem nyxStgMultiSubroutineOk_of_withCL {α : Type} (fnName : String) (i : Nat) {off : Nat}
    {progOf : NyxStoragePlaced → Program} {plOf : NyxStoragePlaced → Obj.Placement}
    (hreb : ∀ P : NyxStoragePlaced, ∀ X, (progOf P).rebase (plOf P).base X = nyxFvStorageLib.blockProgram P.mpl i X)
    (spec : Obj.MultiPlacement → Spec α)
    (X : String → Option (State → State) := fun _ => none)
    (hexp : fnName ∈ nyxFvStorageLib.exports := by decide)
    (hlookMulti : Obj.lookupBlockSym fnName nyxFvStorageLib.blocks = some (i, off) := by decide)
    (hlookBlk : Obj.lookup fnName (nyxFvStorageLib.blockLib i).text.symbols = some off := by decide)
    (hok : ∀ P : NyxStoragePlaced,
      let prog := (progOf P).rebase (plOf P).base X
      subroutine_ok prog (prog.fnAddr fnName)
        (nyxFvStorageLib.withCodeLoaded P.mpl (spec P.mpl))) :
    nyxFvStorageLib.subroutineOk fnName spec X := by
  refine ⟨hexp, i, off, hlookMulti, fun mpl hMpl => ?_⟩
  have h := hok ⟨mpl, hMpl⟩
  dsimp only at h
  rw [hreb ⟨mpl, hMpl⟩ X] at h
  have hfn : (nyxFvStorageLib.blockProgram mpl i X).fnAddr fnName =
      nyxFvStorageLib.fnAddr mpl fnName := by
    unfold MultiPlacedLib.blockProgram
    rw [(PlacedLib.fnAddr_program (lib := nyxFvStorageLib.blockLib i)
      (pl := nyxFvStorageLib.blockPlacement mpl i) (X := X) hlookBlk).1]
    simp [PlacedLib.fnAddr, MultiPlacedLib.fnAddr, MultiPlacedLib.blockPlacement, hlookBlk, hlookMulti]
  rwa [hfn] at h

theorem nyxStgMultiSubroutineOk_of_plain {α : Type} (fnName : String) (i : Nat) {off : Nat}
    {progOf : NyxStoragePlaced → Program} {plOf : NyxStoragePlaced → Obj.Placement}
    (hreb : ∀ P : NyxStoragePlaced, ∀ X, (progOf P).rebase (plOf P).base X = nyxFvStorageLib.blockProgram P.mpl i X)
    (spec : Obj.MultiPlacement → Spec α)
    (X : String → Option (State → State) := fun _ => none)
    (hexp : fnName ∈ nyxFvStorageLib.exports := by decide)
    (hlookMulti : Obj.lookupBlockSym fnName nyxFvStorageLib.blocks = some (i, off) := by decide)
    (hlookBlk : Obj.lookup fnName (nyxFvStorageLib.blockLib i).text.symbols = some off := by decide)
    (hok : ∀ P : NyxStoragePlaced,
      let prog := (progOf P).rebase (plOf P).base X
      subroutine_ok prog (prog.fnAddr fnName) (spec P.mpl)) :
    nyxFvStorageLib.subroutineOk fnName spec X := by
  refine nyxStgMultiSubroutineOk_of_withCL fnName i hreb spec X hexp hlookMulti hlookBlk fun P => ?_
  refine subroutine_ok_mono_entails (hok P) (fun _ _ => ?_) (fun _ _ _ => Entails.refl _)
  dsimp only [MultiPlacedLib.withCodeLoaded]
  rw [sepConj_comm]
  exact Entails.pure_left fun _ => Entails.refl _

/-! ## `WordTree` Reflected Fetches & `fnOff` for Blocks 0..9 -/

section Reflection

-- Block 0: `nyx_fv_account_budget_bytes` (44 B = 11 words)
def nyxStgRawProg0 : Program := { code := nyxFvStoragePlacedCode0, symbols := nyxStgLib0.text.symbols }
def nyxStgTree0 : WordTree := word_tree_of% nyxStgRawProg0
theorem nyxStgCode0_eq : nyxStgLib0.text.code = nyxStgTree0.toBytes := rfl
theorem nyxStgTree0_size : nyxStgTree0.checkSize? = some 11 := rfl
def nyxStgCharSyms0 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg0
theorem nyxStgSyms0_eq : nyxStgLib0.text.symbols = toStringSymbols nyxStgCharSyms0 := rfl
theorem nyxStgSyms0_fresh : allFreshCharSymbols nyxStgCharSyms0 = true := by decide

gen_placed_fetches nyxStgProg0 nyxStgLib0 nyxStgTree0 nyxStgCode0_eq nyxStgTree0_size
  via_placement NyxStoragePlaced.pl0 NyxStoragePlaced.placeable0 [0 → 0x28]
gen_placed_fnOffs nyxStgProg0 nyxStgLib0 nyxStgCharSyms0 nyxStgSyms0_eq nyxStgSyms0_fresh

-- Block 1: `nyx_fv_capped_solution_capacity` (4 B = 1 word)
def nyxStgRawProg1 : Program := { code := nyxFvStoragePlacedCode1, symbols := nyxStgLib1.text.symbols }
def nyxStgTree1 : WordTree := word_tree_of% nyxStgRawProg1
theorem nyxStgCode1_eq : nyxStgLib1.text.code = nyxStgTree1.toBytes := rfl
theorem nyxStgTree1_size : nyxStgTree1.checkSize? = some 1 := rfl
def nyxStgCharSyms1 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg1
theorem nyxStgSyms1_eq : nyxStgLib1.text.symbols = toStringSymbols nyxStgCharSyms1 := rfl
theorem nyxStgSyms1_fresh : allFreshCharSymbols nyxStgCharSyms1 = true := by decide

gen_placed_fetches nyxStgProg1 nyxStgLib1 nyxStgTree1 nyxStgCode1_eq nyxStgTree1_size
  via_placement NyxStoragePlaced.pl1 NyxStoragePlaced.placeable1 [0 → 0x0]
gen_placed_fnOffs nyxStgProg1 nyxStgLib1 nyxStgCharSyms1 nyxStgSyms1_eq nyxStgSyms1_fresh

-- Block 2: `nyx_fv_check_shape_budget` (84 B = 21 words)
def nyxStgRawProg2 : Program := { code := nyxFvStoragePlacedCode2, symbols := nyxStgLib2.text.symbols }
def nyxStgTree2 : WordTree := word_tree_of% nyxStgRawProg2
theorem nyxStgCode2_eq : nyxStgLib2.text.code = nyxStgTree2.toBytes := rfl
theorem nyxStgTree2_size : nyxStgTree2.checkSize? = some 21 := rfl
def nyxStgCharSyms2 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg2
theorem nyxStgSyms2_eq : nyxStgLib2.text.symbols = toStringSymbols nyxStgCharSyms2 := rfl
theorem nyxStgSyms2_fresh : allFreshCharSymbols nyxStgCharSyms2 = true := by decide

gen_placed_fetches nyxStgProg2 nyxStgLib2 nyxStgTree2 nyxStgCode2_eq nyxStgTree2_size
  via_placement NyxStoragePlaced.pl2 NyxStoragePlaced.placeable2 [0 → 0x50]
gen_placed_fnOffs nyxStgProg2 nyxStgLib2 nyxStgCharSyms2 nyxStgSyms2_eq nyxStgSyms2_fresh

-- Block 3: `nyx_fv_packed_1d_slice_range` (100 B = 25 words)
def nyxStgRawProg3 : Program := { code := nyxFvStoragePlacedCode3, symbols := nyxStgLib3.text.symbols }
def nyxStgTree3 : WordTree := word_tree_of% nyxStgRawProg3
theorem nyxStgCode3_eq : nyxStgLib3.text.code = nyxStgTree3.toBytes := rfl
theorem nyxStgTree3_size : nyxStgTree3.checkSize? = some 25 := rfl
def nyxStgCharSyms3 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg3
theorem nyxStgSyms3_eq : nyxStgLib3.text.symbols = toStringSymbols nyxStgCharSyms3 := rfl
theorem nyxStgSyms3_fresh : allFreshCharSymbols nyxStgCharSyms3 = true := by decide

gen_placed_fetches nyxStgProg3 nyxStgLib3 nyxStgTree3 nyxStgCode3_eq nyxStgTree3_size
  via_placement NyxStoragePlaced.pl3 NyxStoragePlaced.placeable3 [0 → 0x60]
gen_placed_fnOffs nyxStgProg3 nyxStgLib3 nyxStgCharSyms3 nyxStgSyms3_eq nyxStgSyms3_fresh

-- Block 4: `nyx_fv_packed_5d_slice_bytes` (148 B = 37 words)
def nyxStgRawProg4 : Program := { code := nyxFvStoragePlacedCode4, symbols := nyxStgLib4.text.symbols }
def nyxStgTree4 : WordTree := word_tree_of% nyxStgRawProg4
theorem nyxStgCode4_eq : nyxStgLib4.text.code = nyxStgTree4.toBytes := rfl
theorem nyxStgTree4_size : nyxStgTree4.checkSize? = some 37 := rfl
def nyxStgCharSyms4 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg4
theorem nyxStgSyms4_eq : nyxStgLib4.text.symbols = toStringSymbols nyxStgCharSyms4 := rfl
theorem nyxStgSyms4_fresh : allFreshCharSymbols nyxStgCharSyms4 = true := by decide

gen_placed_fetches nyxStgProg4 nyxStgLib4 nyxStgTree4 nyxStgCode4_eq nyxStgTree4_size
  via_placement NyxStoragePlaced.pl4 NyxStoragePlaced.placeable4 [0 → 0x90]
gen_placed_fnOffs nyxStgProg4 nyxStgLib4 nyxStgCharSyms4 nyxStgSyms4_eq nyxStgSyms4_fresh

-- Block 5: `nyx_fv_packed_shape_from_tail` (128 B = 32 words)
def nyxStgRawProg5 : Program := { code := nyxFvStoragePlacedCode5, symbols := nyxStgLib5.text.symbols }
def nyxStgTree5 : WordTree := word_tree_of% nyxStgRawProg5
theorem nyxStgCode5_eq : nyxStgLib5.text.code = nyxStgTree5.toBytes := rfl
theorem nyxStgTree5_size : nyxStgTree5.checkSize? = some 32 := rfl
def nyxStgCharSyms5 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg5
theorem nyxStgSyms5_eq : nyxStgLib5.text.symbols = toStringSymbols nyxStgCharSyms5 := rfl
theorem nyxStgSyms5_fresh : allFreshCharSymbols nyxStgCharSyms5 = true := by decide

gen_placed_fetches nyxStgProg5 nyxStgLib5 nyxStgTree5 nyxStgCode5_eq nyxStgTree5_size
  via_placement NyxStoragePlaced.pl5 NyxStoragePlaced.placeable5 [0 → 0x7c]
gen_placed_fnOffs nyxStgProg5 nyxStgLib5 nyxStgCharSyms5 nyxStgSyms5_eq nyxStgSyms5_fresh

-- Block 6: `nyx_fv_validate_solution_count` (76 B = 19 words)
def nyxStgRawProg6 : Program := { code := nyxFvStoragePlacedCode6, symbols := nyxStgLib6.text.symbols }
def nyxStgTree6 : WordTree := word_tree_of% nyxStgRawProg6
theorem nyxStgCode6_eq : nyxStgLib6.text.code = nyxStgTree6.toBytes := rfl
theorem nyxStgTree6_size : nyxStgTree6.checkSize? = some 19 := rfl
def nyxStgCharSyms6 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg6
theorem nyxStgSyms6_eq : nyxStgLib6.text.symbols = toStringSymbols nyxStgCharSyms6 := rfl
theorem nyxStgSyms6_fresh : allFreshCharSymbols nyxStgCharSyms6 = true := by decide

gen_placed_fetches nyxStgProg6 nyxStgLib6 nyxStgTree6 nyxStgCode6_eq nyxStgTree6_size
  via_placement NyxStoragePlaced.pl6 NyxStoragePlaced.placeable6 [0 → 0x48]
gen_placed_fnOffs nyxStgProg6 nyxStgLib6 nyxStgCharSyms6 nyxStgSyms6_eq nyxStgSyms6_fresh

-- Block 7: `nyx_storage::budget_core::check_shape_budget_core` (240 B = 60 words)
def nyxStgRawProg7 : Program := { code := nyxFvStoragePlacedCode7, symbols := nyxStgLib7.text.symbols }
def nyxStgTree7 : WordTree := word_tree_of% nyxStgRawProg7
theorem nyxStgCode7_eq : nyxStgLib7.text.code = nyxStgTree7.toBytes := rfl
theorem nyxStgTree7_size : nyxStgTree7.checkSize? = some 60 := rfl
def nyxStgCharSyms7 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg7
theorem nyxStgSyms7_eq : nyxStgLib7.text.symbols = toStringSymbols nyxStgCharSyms7 := rfl
theorem nyxStgSyms7_fresh : allFreshCharSymbols nyxStgCharSyms7 = true := by decide

gen_placed_fetches nyxStgProg7 nyxStgLib7 nyxStgTree7 nyxStgCode7_eq nyxStgTree7_size
  via_placement NyxStoragePlaced.pl7 NyxStoragePlaced.placeable7 [0 → 0xec]
gen_placed_fnOffs nyxStgProg7 nyxStgLib7 nyxStgCharSyms7 nyxStgSyms7_eq nyxStgSyms7_fresh

-- Block 8: `nyx_storage::budget_core::packed_1d_slice_range_core` (232 B = 58 words)
def nyxStgRawProg8 : Program := { code := nyxFvStoragePlacedCode8, symbols := nyxStgLib8.text.symbols }
def nyxStgTree8 : WordTree := word_tree_of% nyxStgRawProg8
theorem nyxStgCode8_eq : nyxStgLib8.text.code = nyxStgTree8.toBytes := rfl
theorem nyxStgTree8_size : nyxStgTree8.checkSize? = some 58 := rfl
def nyxStgCharSyms8 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg8
theorem nyxStgSyms8_eq : nyxStgLib8.text.symbols = toStringSymbols nyxStgCharSyms8 := rfl
theorem nyxStgSyms8_fresh : allFreshCharSymbols nyxStgCharSyms8 = true := by decide

gen_placed_fetches nyxStgProg8 nyxStgLib8 nyxStgTree8 nyxStgCode8_eq nyxStgTree8_size
  via_placement NyxStoragePlaced.pl8 NyxStoragePlaced.placeable8 [0 → 0xe4]
gen_placed_fnOffs nyxStgProg8 nyxStgLib8 nyxStgCharSyms8 nyxStgSyms8_eq nyxStgSyms8_fresh

-- Block 9: `nyx_storage::budget_core::capped_solution_capacity_core` (36 B = 9 words)
def nyxStgRawProg9 : Program := { code := nyxFvStoragePlacedCode9, symbols := nyxStgLib9.text.symbols }
def nyxStgTree9 : WordTree := word_tree_of% nyxStgRawProg9
theorem nyxStgCode9_eq : nyxStgLib9.text.code = nyxStgTree9.toBytes := rfl
theorem nyxStgTree9_size : nyxStgTree9.checkSize? = some 9 := rfl
def nyxStgCharSyms9 : List (List Char × Nat) := sym_chars_of% nyxStgRawProg9
theorem nyxStgSyms9_eq : nyxStgLib9.text.symbols = toStringSymbols nyxStgCharSyms9 := rfl
theorem nyxStgSyms9_fresh : allFreshCharSymbols nyxStgCharSyms9 = true := by decide

gen_placed_fetches nyxStgProg9 nyxStgLib9 nyxStgTree9 nyxStgCode9_eq nyxStgTree9_size
  via_placement NyxStoragePlaced.pl9 NyxStoragePlaced.placeable9 [0 → 0x20]
gen_placed_fnOffs nyxStgProg9 nyxStgLib9 nyxStgCharSyms9 nyxStgSyms9_eq nyxStgSyms9_fresh

end Reflection

attribute [irreducible]
  nyxStgLib0 nyxStgLib1 nyxStgLib2 nyxStgLib3 nyxStgLib4
  nyxStgLib5 nyxStgLib6 nyxStgLib7 nyxStgLib8 nyxStgLib9
  NyxStoragePlaced.pl0 NyxStoragePlaced.pl1 NyxStoragePlaced.pl2 NyxStoragePlaced.pl3 NyxStoragePlaced.pl4
  NyxStoragePlaced.pl5 NyxStoragePlaced.pl6 NyxStoragePlaced.pl7 NyxStoragePlaced.pl8 NyxStoragePlaced.pl9

end NyxBinary.Proofs
