-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Mixed
import NyxBinary.Generated.NyxFvMixedPlacedObj
import ProofLib
import ProofLib.GenPlacedFetches
import ProofLib.ProgramReflection
import ProofLib.ProgramReflection.SortedFresh
import ProofLib.Placed.Transfer
import ProofLib.Placed.Multi
import ProofLib.SepLogic
import ProofLib.Sep.Interval

/-!
# Multi-Block Placed Code & Read-Only Table Helpers (`NyxBinary.Proofs.PlacedCode`)

Defines the `NyxPlaced` placement bundle across all 8 blocks of `nyxFvMixedLib`, `WordTree`-backed
instruction fetch and `fnOff` reflection via `gen_placed_fetches` / `gen_placed_fnOffs`, and
`D3_PERMS` read-only data unpacking lemmas.
-/

set_option autoImplicit false
set_option maxRecDepth 200000
set_option linter.literalFetch false

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib ProofLib.ProgramReflection ProofLib.GenPlacedFetches
open NyxBinary NyxBinary.Specs.Mixed

/-! ## Placed Program Bundle across Blocks 0..7 -/

def nyxLib0 : Obj.PlacedLib := nyxFvMixedLib.blockLib 0
def nyxLib1 : Obj.PlacedLib := nyxFvMixedLib.blockLib 1
def nyxLib2 : Obj.PlacedLib := nyxFvMixedLib.blockLib 2
def nyxLib3 : Obj.PlacedLib := nyxFvMixedLib.blockLib 3
def nyxLib4 : Obj.PlacedLib := nyxFvMixedLib.blockLib 4
def nyxLib5 : Obj.PlacedLib := nyxFvMixedLib.blockLib 5
def nyxLib6 : Obj.PlacedLib := nyxFvMixedLib.blockLib 6
def nyxLib7 : Obj.PlacedLib := nyxFvMixedLib.blockLib 7

@[simp] theorem nyxFvMixedLib_blocks_length : nyxFvMixedLib.blocks.length = 8 := rfl

structure NyxPlaced where
  mpl : Obj.MultiPlacement
  mplPlaceable : nyxFvMixedLib.Placeable mpl

def NyxPlaced.pl0 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 0
def NyxPlaced.pl1 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 1
def NyxPlaced.pl2 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 2
def NyxPlaced.pl3 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 3
def NyxPlaced.pl4 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 4
def NyxPlaced.pl5 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 5
def NyxPlaced.pl6 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 6
def NyxPlaced.pl7 (P : NyxPlaced) : Obj.Placement := nyxFvMixedLib.blockPlacement P.mpl 7

@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl1_ρ (P : NyxPlaced) : P.pl1.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl2_ρ (P : NyxPlaced) : P.pl2.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl3_ρ (P : NyxPlaced) : P.pl3.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl4_ρ (P : NyxPlaced) : P.pl4.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl5_ρ (P : NyxPlaced) : P.pl5.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl6_ρ (P : NyxPlaced) : P.pl6.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl7_ρ (P : NyxPlaced) : P.pl7.ρ = P.pl0.ρ := rfl

@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl_ρ_core (P : NyxPlaced) :
    P.pl0.ρ "femcore::mesh::cells::canonical_quad_face" = P.pl7.base := by
  have h : Obj.lookupBlockSym "femcore::mesh::cells::canonical_quad_face"
      nyxFvMixedLib.blocks = some (7, 0) := by decide
  simp [NyxPlaced.pl0, NyxPlaced.pl7, MultiPlacedLib.blockPlacement, MultiPlacedLib.resolve, h]

@[simp, arm64_norm, wp_norm] theorem NyxPlaced.pl_ρ_d3Table (P : NyxPlaced) :
    P.pl0.ρ d3PermsDataSym = P.mpl.ρ d3PermsDataSym := by
  have h : Obj.lookupBlockSym d3PermsDataSym nyxFvMixedLib.blocks = none := by decide
  simp [NyxPlaced.pl0, MultiPlacedLib.blockPlacement, MultiPlacedLib.resolve, h]

theorem NyxPlaced.placeable0 (P : NyxPlaced) : nyxLib0.Placeable P.pl0 :=
  nyxFvMixedLib.placeable_blockLib (i := 0) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable1 (P : NyxPlaced) : nyxLib1.Placeable P.pl1 :=
  nyxFvMixedLib.placeable_blockLib (i := 1) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable2 (P : NyxPlaced) : nyxLib2.Placeable P.pl2 :=
  nyxFvMixedLib.placeable_blockLib (i := 2) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable3 (P : NyxPlaced) : nyxLib3.Placeable P.pl3 :=
  nyxFvMixedLib.placeable_blockLib (i := 3) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable4 (P : NyxPlaced) : nyxLib4.Placeable P.pl4 :=
  nyxFvMixedLib.placeable_blockLib (i := 4) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable5 (P : NyxPlaced) : nyxLib5.Placeable P.pl5 :=
  nyxFvMixedLib.placeable_blockLib (i := 5) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable6 (P : NyxPlaced) : nyxLib6.Placeable P.pl6 :=
  nyxFvMixedLib.placeable_blockLib (i := 6) (by decide) P.mplPlaceable
theorem NyxPlaced.placeable7 (P : NyxPlaced) : nyxLib7.Placeable P.pl7 :=
  nyxFvMixedLib.placeable_blockLib (i := 7) (by decide) P.mplPlaceable

noncomputable def nyxProg0 (P : NyxPlaced) : Program := nyxLib0.program P.pl0
noncomputable def nyxProg1 (P : NyxPlaced) : Program := nyxLib1.program P.pl1
noncomputable def nyxProg2 (P : NyxPlaced) : Program := nyxLib2.program P.pl2
noncomputable def nyxProg3 (P : NyxPlaced) : Program := nyxLib3.program P.pl3
noncomputable def nyxProg4 (P : NyxPlaced) : Program := nyxLib4.program P.pl4
noncomputable def nyxProg5 (P : NyxPlaced) : Program := nyxLib5.program P.pl5
noncomputable def nyxProg6 (P : NyxPlaced) : Program := nyxLib6.program P.pl6
noncomputable def nyxProg7 (P : NyxPlaced) : Program := nyxLib7.program P.pl7

private theorem program_rebase_aux (b : BitVec 64) (c : List (BitVec 8))
    (syms st : List (String × Nat))
    (X O : String → Option (State → State)) :
    Program.rebase { base := b, code := c, symbols := syms, stubs := st } b X O =
      { base := b, code := c, symbols := syms, stubs := st, externs := X, overrides := O } := rfl

theorem nyxBlockProg_rebase (P : NyxPlaced) (i : Nat)
    (X : String → Option (State → State) := fun _ => none)
    (O : String → Option (State → State) := fun _ => none) :
    ((nyxFvMixedLib.blockLib i).program (nyxFvMixedLib.blockPlacement P.mpl i)).rebase
        (nyxFvMixedLib.blockPlacement P.mpl i).base X O =
      nyxFvMixedLib.blockProgram P.mpl i X O :=
  let lib := nyxFvMixedLib.blockLib i
  let pl := nyxFvMixedLib.blockPlacement P.mpl i
  program_rebase_aux pl.base (lib.text.patched pl) lib.text.symbols
    (lib.text.externs.map fun e => (e, (pl.ρ e - pl.base).toNat)) X O

theorem nyxProg0_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg0 P).rebase P.pl0.base X O = nyxFvMixedLib.blockProgram P.mpl 0 X O := nyxBlockProg_rebase P 0 X O
theorem nyxProg1_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg1 P).rebase P.pl1.base X O = nyxFvMixedLib.blockProgram P.mpl 1 X O := nyxBlockProg_rebase P 1 X O
theorem nyxProg2_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg2 P).rebase P.pl2.base X O = nyxFvMixedLib.blockProgram P.mpl 2 X O := nyxBlockProg_rebase P 2 X O
theorem nyxProg3_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg3 P).rebase P.pl3.base X O = nyxFvMixedLib.blockProgram P.mpl 3 X O := nyxBlockProg_rebase P 3 X O
theorem nyxProg4_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg4 P).rebase P.pl4.base X O = nyxFvMixedLib.blockProgram P.mpl 4 X O := nyxBlockProg_rebase P 4 X O
theorem nyxProg5_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg5 P).rebase P.pl5.base X O = nyxFvMixedLib.blockProgram P.mpl 5 X O := nyxBlockProg_rebase P 5 X O
theorem nyxProg6_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg6 P).rebase P.pl6.base X O = nyxFvMixedLib.blockProgram P.mpl 6 X O := nyxBlockProg_rebase P 6 X O
theorem nyxProg7_rebase (P : NyxPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxProg7 P).rebase P.pl7.base X O = nyxFvMixedLib.blockProgram P.mpl 7 X O := nyxBlockProg_rebase P 7 X O

@[simp] theorem nyxProg0_base (P : NyxPlaced) : (nyxProg0 P).base = P.pl0.base := rfl
@[simp] theorem nyxProg1_base (P : NyxPlaced) : (nyxProg1 P).base = P.pl1.base := rfl
@[simp] theorem nyxProg2_base (P : NyxPlaced) : (nyxProg2 P).base = P.pl2.base := rfl
@[simp] theorem nyxProg3_base (P : NyxPlaced) : (nyxProg3 P).base = P.pl3.base := rfl
@[simp] theorem nyxProg4_base (P : NyxPlaced) : (nyxProg4 P).base = P.pl4.base := rfl
@[simp] theorem nyxProg5_base (P : NyxPlaced) : (nyxProg5 P).base = P.pl5.base := rfl
@[simp] theorem nyxProg6_base (P : NyxPlaced) : (nyxProg6 P).base = P.pl6.base := rfl
@[simp] theorem nyxProg7_base (P : NyxPlaced) : (nyxProg7 P).base = P.pl7.base := rfl

theorem nyxMultiSubroutineOk_of_withCL {α : Type} (fnName : String) (i : Nat) {off : Nat}
    {progOf : NyxPlaced → Program} {plOf : NyxPlaced → Obj.Placement}
    (hreb : ∀ P : NyxPlaced, ∀ X, (progOf P).rebase (plOf P).base X = nyxFvMixedLib.blockProgram P.mpl i X)
    (spec : Obj.MultiPlacement → Spec α)
    (X : String → Option (State → State) := fun _ => none)
    (hexp : fnName ∈ nyxFvMixedLib.exports := by decide)
    (hlookMulti : Obj.lookupBlockSym fnName nyxFvMixedLib.blocks = some (i, off) := by decide)
    (hlookBlk : Obj.lookup fnName (nyxFvMixedLib.blockLib i).text.symbols = some off := by decide)
    (hok : ∀ P : NyxPlaced,
      let prog := (progOf P).rebase (plOf P).base X
      subroutine_ok prog (prog.fnAddr fnName)
        (nyxFvMixedLib.withCodeLoaded P.mpl (spec P.mpl))) :
    nyxFvMixedLib.subroutineOk fnName spec X := by
  refine ⟨hexp, i, off, hlookMulti, fun mpl hMpl => ?_⟩
  have h := hok ⟨mpl, hMpl⟩
  dsimp only at h
  rw [hreb ⟨mpl, hMpl⟩ X] at h
  have hfn : (nyxFvMixedLib.blockProgram mpl i X).fnAddr fnName =
      nyxFvMixedLib.fnAddr mpl fnName := by
    unfold MultiPlacedLib.blockProgram
    rw [(PlacedLib.fnAddr_program (lib := nyxFvMixedLib.blockLib i)
      (pl := nyxFvMixedLib.blockPlacement mpl i) (X := X) hlookBlk).1]
    simp [PlacedLib.fnAddr, MultiPlacedLib.fnAddr, MultiPlacedLib.blockPlacement, hlookBlk, hlookMulti]
  rwa [hfn] at h

theorem nyxMultiSubroutineOk_of_plain {α : Type} (fnName : String) (i : Nat) {off : Nat}
    {progOf : NyxPlaced → Program} {plOf : NyxPlaced → Obj.Placement}
    (hreb : ∀ P : NyxPlaced, ∀ X, (progOf P).rebase (plOf P).base X = nyxFvMixedLib.blockProgram P.mpl i X)
    (spec : Obj.MultiPlacement → Spec α)
    (X : String → Option (State → State) := fun _ => none)
    (hexp : fnName ∈ nyxFvMixedLib.exports := by decide)
    (hlookMulti : Obj.lookupBlockSym fnName nyxFvMixedLib.blocks = some (i, off) := by decide)
    (hlookBlk : Obj.lookup fnName (nyxFvMixedLib.blockLib i).text.symbols = some off := by decide)
    (hok : ∀ P : NyxPlaced,
      let prog := (progOf P).rebase (plOf P).base X
      subroutine_ok prog (prog.fnAddr fnName) (spec P.mpl)) :
    nyxFvMixedLib.subroutineOk fnName spec X := by
  refine nyxMultiSubroutineOk_of_withCL fnName i hreb spec X hexp hlookMulti hlookBlk fun P => ?_
  refine subroutine_ok_mono_entails (hok P) (fun _ _ => ?_) (fun _ _ _ => Entails.refl _)
  dsimp only [MultiPlacedLib.withCodeLoaded]
  rw [sepConj_comm]
  exact Entails.pure_left fun _ => Entails.refl _

/-! ## `WordTree` Reflected Fetches & `fnOff` for Blocks 0..7 -/

section Reflection

-- Block 0: `nyx_fv_canonical_quad_by_keys_u32` (164 B = 41 words)
def nyxRawProg0 : Program := { code := nyxFvMixedPlacedCode0, symbols := nyxLib0.text.symbols }
def nyxTree0 : WordTree := word_tree_of% nyxRawProg0
theorem nyxCode0_eq : nyxLib0.text.code = nyxTree0.toBytes := rfl
theorem nyxTree0_size : nyxTree0.checkSize? = some 41 := rfl
def nyxCharSyms0 : List (List Char × Nat) := sym_chars_of% nyxRawProg0
theorem nyxSyms0_eq : nyxLib0.text.symbols = toStringSymbols nyxCharSyms0 := rfl
theorem nyxSyms0_fresh : allFreshCharSymbols nyxCharSyms0 = true := by decide

gen_placed_fetches nyxProg0 nyxLib0 nyxTree0 nyxCode0_eq nyxTree0_size
  via_placement NyxPlaced.pl0 NyxPlaced.placeable0 [0 → 0xa0]
gen_placed_fnOffs nyxProg0 nyxLib0 nyxCharSyms0 nyxSyms0_eq nyxSyms0_fresh

-- Block 1: `nyx_fv_canonical_quad_face` (68 B = 17 words)
def nyxRawProg1 : Program := { code := nyxFvMixedPlacedCode1, symbols := nyxLib1.text.symbols }
def nyxTree1 : WordTree := word_tree_of% nyxRawProg1
theorem nyxCode1_eq : nyxLib1.text.code = nyxTree1.toBytes := rfl
theorem nyxTree1_size : nyxTree1.checkSize? = some 17 := rfl
def nyxCharSyms1 : List (List Char × Nat) := sym_chars_of% nyxRawProg1
theorem nyxSyms1_eq : nyxLib1.text.symbols = toStringSymbols nyxCharSyms1 := rfl
theorem nyxSyms1_fresh : allFreshCharSymbols nyxCharSyms1 = true := by decide

gen_placed_fetches nyxProg1 nyxLib1 nyxTree1 nyxCode1_eq nyxTree1_size
  via_placement NyxPlaced.pl1 NyxPlaced.placeable1 [0 → 0x40]
gen_placed_fnOffs nyxProg1 nyxLib1 nyxCharSyms1 nyxSyms1_eq nyxSyms1_fresh

-- Block 2: `nyx_fv_d3_apply_u32` (112 B = 28 words)
def nyxRawProg2 : Program := { code := nyxFvMixedPlacedCode2, symbols := nyxLib2.text.symbols }
def nyxTree2 : WordTree := word_tree_of% nyxRawProg2
theorem nyxCode2_eq : nyxLib2.text.code = nyxTree2.toBytes := rfl
theorem nyxTree2_size : nyxTree2.checkSize? = some 28 := rfl
def nyxCharSyms2 : List (List Char × Nat) := sym_chars_of% nyxRawProg2
theorem nyxSyms2_eq : nyxLib2.text.symbols = toStringSymbols nyxCharSyms2 := rfl
theorem nyxSyms2_fresh : allFreshCharSymbols nyxCharSyms2 = true := by decide

gen_placed_fetches nyxProg2 nyxLib2 nyxTree2 nyxCode2_eq nyxTree2_size
  via_placement NyxPlaced.pl2 NyxPlaced.placeable2 [0 → 0x6c]
gen_placed_fnOffs nyxProg2 nyxLib2 nyxCharSyms2 nyxSyms2_eq nyxSyms2_fresh

-- Block 3: `nyx_fv_d3_perm_u32` (132 B = 33 words)
def nyxRawProg3 : Program := { code := nyxFvMixedPlacedCode3, symbols := nyxLib3.text.symbols }
def nyxTree3 : WordTree := word_tree_of% nyxRawProg3
theorem nyxCode3_eq : nyxLib3.text.code = nyxTree3.toBytes := rfl
theorem nyxTree3_size : nyxTree3.checkSize? = some 33 := rfl
def nyxCharSyms3 : List (List Char × Nat) := sym_chars_of% nyxRawProg3
theorem nyxSyms3_eq : nyxLib3.text.symbols = toStringSymbols nyxCharSyms3 := rfl
theorem nyxSyms3_fresh : allFreshCharSymbols nyxCharSyms3 = true := by decide

gen_placed_fetches nyxProg3 nyxLib3 nyxTree3 nyxCode3_eq nyxTree3_size
  via_placement NyxPlaced.pl3 NyxPlaced.placeable3 [0 → 0x80]
gen_placed_fnOffs nyxProg3 nyxLib3 nyxCharSyms3 nyxSyms3_eq nyxSyms3_fresh

-- Block 4: `nyx_fv_d4_apply_u32` (76 B = 19 words)
def nyxRawProg4 : Program := { code := nyxFvMixedPlacedCode4, symbols := nyxLib4.text.symbols }
def nyxTree4 : WordTree := word_tree_of% nyxRawProg4
theorem nyxCode4_eq : nyxLib4.text.code = nyxTree4.toBytes := rfl
theorem nyxTree4_size : nyxTree4.checkSize? = some 19 := rfl
def nyxCharSyms4 : List (List Char × Nat) := sym_chars_of% nyxRawProg4
theorem nyxSyms4_eq : nyxLib4.text.symbols = toStringSymbols nyxCharSyms4 := rfl
theorem nyxSyms4_fresh : allFreshCharSymbols nyxCharSyms4 = true := by decide

gen_placed_fetches nyxProg4 nyxLib4 nyxTree4 nyxCode4_eq nyxTree4_size
  via_placement NyxPlaced.pl4 NyxPlaced.placeable4 [0 → 0x48]
gen_placed_fnOffs nyxProg4 nyxLib4 nyxCharSyms4 nyxSyms4_eq nyxSyms4_fresh

-- Block 5: `nyx_fv_d4_dihedral_u32` (100 B = 25 words)
def nyxRawProg5 : Program := { code := nyxFvMixedPlacedCode5, symbols := nyxLib5.text.symbols }
def nyxTree5 : WordTree := word_tree_of% nyxRawProg5
theorem nyxCode5_eq : nyxLib5.text.code = nyxTree5.toBytes := rfl
theorem nyxTree5_size : nyxTree5.checkSize? = some 25 := rfl
def nyxCharSyms5 : List (List Char × Nat) := sym_chars_of% nyxRawProg5
theorem nyxSyms5_eq : nyxLib5.text.symbols = toStringSymbols nyxCharSyms5 := rfl
theorem nyxSyms5_fresh : allFreshCharSymbols nyxCharSyms5 = true := by decide

gen_placed_fetches nyxProg5 nyxLib5 nyxTree5 nyxCode5_eq nyxTree5_size
  via_placement NyxPlaced.pl5 NyxPlaced.placeable5 [0 → 0x60]
gen_placed_fnOffs nyxProg5 nyxLib5 nyxCharSyms5 nyxSyms5_eq nyxSyms5_fresh

-- Block 6: `nyx_fv_sorted_tri_face` (52 B = 13 words)
def nyxRawProg6 : Program := { code := nyxFvMixedPlacedCode6, symbols := nyxLib6.text.symbols }
def nyxTree6 : WordTree := word_tree_of% nyxRawProg6
theorem nyxCode6_eq : nyxLib6.text.code = nyxTree6.toBytes := rfl
theorem nyxTree6_size : nyxTree6.checkSize? = some 13 := rfl
def nyxCharSyms6 : List (List Char × Nat) := sym_chars_of% nyxRawProg6
theorem nyxSyms6_eq : nyxLib6.text.symbols = toStringSymbols nyxCharSyms6 := rfl
theorem nyxSyms6_fresh : allFreshCharSymbols nyxCharSyms6 = true := by decide

gen_placed_fetches nyxProg6 nyxLib6 nyxTree6 nyxCode6_eq nyxTree6_size
  via_placement NyxPlaced.pl6 NyxPlaced.placeable6 [0 → 0x30]
gen_placed_fnOffs nyxProg6 nyxLib6 nyxCharSyms6 nyxSyms6_eq nyxSyms6_fresh

-- Block 7: `femcore::mesh::cells::canonical_quad_face` (108 B = 27 words)
def nyxRawProg7 : Program := { code := nyxFvMixedPlacedCode7, symbols := nyxLib7.text.symbols }
def nyxTree7 : WordTree := word_tree_of% nyxRawProg7
theorem nyxCode7_eq : nyxLib7.text.code = nyxTree7.toBytes := rfl
theorem nyxTree7_size : nyxTree7.checkSize? = some 27 := rfl
def nyxCharSyms7 : List (List Char × Nat) := sym_chars_of% nyxRawProg7
theorem nyxSyms7_eq : nyxLib7.text.symbols = toStringSymbols nyxCharSyms7 := rfl
theorem nyxSyms7_fresh : allFreshCharSymbols nyxCharSyms7 = true := by decide

gen_placed_fetches nyxProg7 nyxLib7 nyxTree7 nyxCode7_eq nyxTree7_size
  via_placement NyxPlaced.pl7 NyxPlaced.placeable7 [0 → 0x68]
gen_placed_fnOffs nyxProg7 nyxLib7 nyxCharSyms7 nyxSyms7_eq nyxSyms7_fresh

end Reflection

/-! ## Read-Only `D3_PERMS` Data Unpacking (`nyxFvMixedPlacedData1`) -/

/-- Exact 18 `u64` words of `nyx_fv_mixed:.rodata..Lanon.0` (`[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]]`). -/
def nyxD3TableWords : List (BitVec 64) :=
  [ 0#64, 1#64, 2#64
  , 0#64, 2#64, 1#64
  , 1#64, 0#64, 2#64
  , 1#64, 2#64, 0#64
  , 2#64, 0#64, 1#64
  , 2#64, 1#64, 0#64 ]

theorem nyxFvMixedPlacedData1_eq_bytesLE :
    nyxFvMixedPlacedData1 = nyxD3TableWords.flatMap (Obj.bytesLE 8) := by
  decide

theorem pointsToBytesRO_flatMap_bytesLE (a : BitVec 64) (ws : List (BitVec 64)) :
    (a ↦ᵣ (ws.flatMap (Obj.bytesLE 8))) = (a ↦₆₄ᵣ* ws) := by
  induction ws generalizing a with
  | nil => rw [List.flatMap_nil, pointsToBytesRO_nil, pointsToWords64RO_nil]
  | cons w ws ih =>
    rw [List.flatMap_cons, bytesLE_eight_eq_unpack64, pointsToBytesRO_append, unpack64_length,
        ← pointsTo64RO_eq_pointsToBytesRO, ih (a + 8#64), pointsToWords64RO_cons]

theorem pointsToBytesRO_nyxD3Table_eq (tbl : BitVec 64) :
    (tbl ↦ᵣ nyxFvMixedPlacedData1) = (tbl ↦₆₄ᵣ* nyxD3TableWords) := by
  rw [nyxFvMixedPlacedData1_eq_bytesLE, pointsToBytesRO_flatMap_bytesLE]

attribute [irreducible]
  nyxLib0 nyxLib1 nyxLib2 nyxLib3 nyxLib4 nyxLib5 nyxLib6 nyxLib7
  NyxPlaced.pl0 NyxPlaced.pl1 NyxPlaced.pl2 NyxPlaced.pl3
  NyxPlaced.pl4 NyxPlaced.pl5 NyxPlaced.pl6 NyxPlaced.pl7

end NyxBinary.Proofs
