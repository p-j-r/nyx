-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Curve3Fp
import NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpPlacedObj
import ProofLib
import ProofLib.GenPlacedFetches
import ProofLib.ProgramReflection
import ProofLib.ProgramReflection.SortedFresh
import ProofLib.Placed.Transfer
import ProofLib.Placed.Multi
import ProofLib.SepLogic
import ProofLib.Sep.Interval

/-!
# Multi-Block Placed Code Helpers for `nyx-fv-curve3fp` (`NyxBinary.Proofs.Curve3FpPlacedCode`)

Defines the `NyxCurve3FpPlaced` placement bundle across all 3 blocks (`0..2`) of
`nyxFvCurve3FpLib`, together with `WordTree`-backed instruction fetch and `fnOff` reflection
via `gen_placed_fetches` / `gen_placed_fnOffs` and `MultiPlacedLib.subroutineOk` wrappers.
-/

set_option autoImplicit false
set_option maxRecDepth 200000
set_option linter.literalFetch false

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib ProofLib.ProgramReflection ProofLib.GenPlacedFetches
open NyxBinary NyxBinary.Specs.Curve3Fp

/-! ## Placed Program Bundle across Blocks 0..2 -/

def nyxC3FpLib0 : Obj.PlacedLib := nyxFvCurve3FpLib.blockLib 0
def nyxC3FpLib1 : Obj.PlacedLib := nyxFvCurve3FpLib.blockLib 1
def nyxC3FpLib2 : Obj.PlacedLib := nyxFvCurve3FpLib.blockLib 2

@[simp] theorem nyxFvCurve3FpLib_blocks_length : nyxFvCurve3FpLib.blocks.length = 3 := rfl

structure NyxCurve3FpPlaced where
  mpl : Obj.MultiPlacement
  mplPlaceable : nyxFvCurve3FpLib.Placeable mpl

def NyxCurve3FpPlaced.pl0 (P : NyxCurve3FpPlaced) : Obj.Placement := nyxFvCurve3FpLib.blockPlacement P.mpl 0
def NyxCurve3FpPlaced.pl1 (P : NyxCurve3FpPlaced) : Obj.Placement := nyxFvCurve3FpLib.blockPlacement P.mpl 1
def NyxCurve3FpPlaced.pl2 (P : NyxCurve3FpPlaced) : Obj.Placement := nyxFvCurve3FpLib.blockPlacement P.mpl 2

@[simp, arm64_norm, wp_norm] theorem NyxCurve3FpPlaced.pl1_ρ (P : NyxCurve3FpPlaced) : P.pl1.ρ = P.pl0.ρ := rfl
@[simp, arm64_norm, wp_norm] theorem NyxCurve3FpPlaced.pl2_ρ (P : NyxCurve3FpPlaced) : P.pl2.ρ = P.pl0.ρ := rfl

theorem NyxCurve3FpPlaced.placeable0 (P : NyxCurve3FpPlaced) : nyxC3FpLib0.Placeable P.pl0 :=
  nyxFvCurve3FpLib.placeable_blockLib (i := 0) (by decide) P.mplPlaceable
theorem NyxCurve3FpPlaced.placeable1 (P : NyxCurve3FpPlaced) : nyxC3FpLib1.Placeable P.pl1 :=
  nyxFvCurve3FpLib.placeable_blockLib (i := 1) (by decide) P.mplPlaceable
theorem NyxCurve3FpPlaced.placeable2 (P : NyxCurve3FpPlaced) : nyxC3FpLib2.Placeable P.pl2 :=
  nyxFvCurve3FpLib.placeable_blockLib (i := 2) (by decide) P.mplPlaceable

noncomputable def nyxC3FpProg0 (P : NyxCurve3FpPlaced) : Program := nyxC3FpLib0.program P.pl0
noncomputable def nyxC3FpProg1 (P : NyxCurve3FpPlaced) : Program := nyxC3FpLib1.program P.pl1
noncomputable def nyxC3FpProg2 (P : NyxCurve3FpPlaced) : Program := nyxC3FpLib2.program P.pl2

private theorem program_c3fp_rebase_aux (b : BitVec 64) (c : List (BitVec 8))
    (syms st : List (String × Nat))
    (X O : String → Option (State → State)) :
    Program.rebase { base := b, code := c, symbols := syms, stubs := st } b X O =
      { base := b, code := c, symbols := syms, stubs := st, externs := X, overrides := O } := rfl

theorem nyxC3FpBlockProg_rebase (P : NyxCurve3FpPlaced) (i : Nat)
    (X : String → Option (State → State) := fun _ => none)
    (O : String → Option (State → State) := fun _ => none) :
    ((nyxFvCurve3FpLib.blockLib i).program (nyxFvCurve3FpLib.blockPlacement P.mpl i)).rebase
        (nyxFvCurve3FpLib.blockPlacement P.mpl i).base X O =
      nyxFvCurve3FpLib.blockProgram P.mpl i X O :=
  let lib := nyxFvCurve3FpLib.blockLib i
  let pl := nyxFvCurve3FpLib.blockPlacement P.mpl i
  program_c3fp_rebase_aux pl.base (lib.text.patched pl) lib.text.symbols
    (lib.text.externs.map fun e => (e, (pl.ρ e - pl.base).toNat)) X O

theorem nyxC3FpProg0_rebase (P : NyxCurve3FpPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxC3FpProg0 P).rebase P.pl0.base X O = nyxFvCurve3FpLib.blockProgram P.mpl 0 X O := nyxC3FpBlockProg_rebase P 0 X O
theorem nyxC3FpProg1_rebase (P : NyxCurve3FpPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxC3FpProg1 P).rebase P.pl1.base X O = nyxFvCurve3FpLib.blockProgram P.mpl 1 X O := nyxC3FpBlockProg_rebase P 1 X O
theorem nyxC3FpProg2_rebase (P : NyxCurve3FpPlaced) (X O : String → Option (State → State) := fun _ => none) :
    (nyxC3FpProg2 P).rebase P.pl2.base X O = nyxFvCurve3FpLib.blockProgram P.mpl 2 X O := nyxC3FpBlockProg_rebase P 2 X O

@[simp] theorem nyxC3FpProg0_base (P : NyxCurve3FpPlaced) : (nyxC3FpProg0 P).base = P.pl0.base := rfl
@[simp] theorem nyxC3FpProg1_base (P : NyxCurve3FpPlaced) : (nyxC3FpProg1 P).base = P.pl1.base := rfl
@[simp] theorem nyxC3FpProg2_base (P : NyxCurve3FpPlaced) : (nyxC3FpProg2 P).base = P.pl2.base := rfl

theorem nyxC3FpMultiSubroutineOk_of_withCL {α : Type} (fnName : String) (i : Nat) {off : Nat}
    {progOf : NyxCurve3FpPlaced → Program} {plOf : NyxCurve3FpPlaced → Obj.Placement}
    (hreb : ∀ P : NyxCurve3FpPlaced, ∀ X, (progOf P).rebase (plOf P).base X = nyxFvCurve3FpLib.blockProgram P.mpl i X)
    (spec : Obj.MultiPlacement → Spec α)
    (X : String → Option (State → State) := fun _ => none)
    (hexp : fnName ∈ nyxFvCurve3FpLib.exports := by decide)
    (hlookMulti : Obj.lookupBlockSym fnName nyxFvCurve3FpLib.blocks = some (i, off) := by decide)
    (hlookBlk : Obj.lookup fnName (nyxFvCurve3FpLib.blockLib i).text.symbols = some off := by decide)
    (hok : ∀ P : NyxCurve3FpPlaced,
      let prog := (progOf P).rebase (plOf P).base X
      subroutine_ok prog (prog.fnAddr fnName)
        (nyxFvCurve3FpLib.withCodeLoaded P.mpl (spec P.mpl))) :
    nyxFvCurve3FpLib.subroutineOk fnName spec X := by
  refine ⟨hexp, i, off, hlookMulti, fun mpl hMpl => ?_⟩
  have h := hok ⟨mpl, hMpl⟩
  dsimp only at h
  rw [hreb ⟨mpl, hMpl⟩ X] at h
  have hfn : (nyxFvCurve3FpLib.blockProgram mpl i X).fnAddr fnName =
      nyxFvCurve3FpLib.fnAddr mpl fnName := by
    unfold MultiPlacedLib.blockProgram
    rw [(PlacedLib.fnAddr_program (lib := nyxFvCurve3FpLib.blockLib i)
      (pl := nyxFvCurve3FpLib.blockPlacement mpl i) (X := X) hlookBlk).1]
    simp [PlacedLib.fnAddr, MultiPlacedLib.fnAddr, MultiPlacedLib.blockPlacement, hlookBlk, hlookMulti]
  rwa [hfn] at h

theorem nyxC3FpMultiSubroutineOk_of_plain {α : Type} (fnName : String) (i : Nat) {off : Nat}
    {progOf : NyxCurve3FpPlaced → Program} {plOf : NyxCurve3FpPlaced → Obj.Placement}
    (hreb : ∀ P : NyxCurve3FpPlaced, ∀ X, (progOf P).rebase (plOf P).base X = nyxFvCurve3FpLib.blockProgram P.mpl i X)
    (spec : Obj.MultiPlacement → Spec α)
    (X : String → Option (State → State) := fun _ => none)
    (hexp : fnName ∈ nyxFvCurve3FpLib.exports := by decide)
    (hlookMulti : Obj.lookupBlockSym fnName nyxFvCurve3FpLib.blocks = some (i, off) := by decide)
    (hlookBlk : Obj.lookup fnName (nyxFvCurve3FpLib.blockLib i).text.symbols = some off := by decide)
    (hok : ∀ P : NyxCurve3FpPlaced,
      let prog := (progOf P).rebase (plOf P).base X
      subroutine_ok prog (prog.fnAddr fnName) (spec P.mpl)) :
    nyxFvCurve3FpLib.subroutineOk fnName spec X := by
  refine nyxC3FpMultiSubroutineOk_of_withCL fnName i hreb spec X hexp hlookMulti hlookBlk fun P => ?_
  refine subroutine_ok_mono_entails (hok P) (fun _ _ => ?_) (fun _ _ _ => Entails.refl _)
  dsimp only [MultiPlacedLib.withCodeLoaded]
  rw [sepConj_comm]
  exact Entails.pure_left fun _ => Entails.refl _

/-! ## `WordTree` Reflected Fetches & `fnOff` for Blocks 0..2 -/

section Reflection

-- Block 0: `fv_bernstein_is_finite_pos_det` (48 B = 12 words)
def nyxC3FpRawProg0 : Program := { code := nyxFvCurve3FpPlacedCode0, symbols := nyxC3FpLib0.text.symbols }
def nyxC3FpTree0 : WordTree := word_tree_of% nyxC3FpRawProg0
theorem nyxC3FpCode0_eq : nyxC3FpLib0.text.code = nyxC3FpTree0.toBytes := rfl
theorem nyxC3FpTree0_size : nyxC3FpTree0.checkSize? = some 12 := rfl
def nyxC3FpCharSyms0 : List (List Char × Nat) := sym_chars_of% nyxC3FpRawProg0
theorem nyxC3FpSyms0_eq : nyxC3FpLib0.text.symbols = toStringSymbols nyxC3FpCharSyms0 := rfl
theorem nyxC3FpSyms0_fresh : allFreshCharSymbols nyxC3FpCharSyms0 = true := by decide

gen_placed_fetches nyxC3FpProg0 nyxC3FpLib0 nyxC3FpTree0 nyxC3FpCode0_eq nyxC3FpTree0_size
  via_placement NyxCurve3FpPlaced.pl0 NyxCurve3FpPlaced.placeable0 [0 → 0x2c]
gen_placed_fnOffs nyxC3FpProg0 nyxC3FpLib0 nyxC3FpCharSyms0 nyxC3FpSyms0_eq nyxC3FpSyms0_fresh

-- Block 1: `fv_bernstein_margin_f64` (28 B = 7 words)
def nyxC3FpRawProg1 : Program := { code := nyxFvCurve3FpPlacedCode1, symbols := nyxC3FpLib1.text.symbols }
def nyxC3FpTree1 : WordTree := word_tree_of% nyxC3FpRawProg1
theorem nyxC3FpCode1_eq : nyxC3FpLib1.text.code = nyxC3FpTree1.toBytes := rfl
theorem nyxC3FpTree1_size : nyxC3FpTree1.checkSize? = some 7 := rfl
def nyxC3FpCharSyms1 : List (List Char × Nat) := sym_chars_of% nyxC3FpRawProg1
theorem nyxC3FpSyms1_eq : nyxC3FpLib1.text.symbols = toStringSymbols nyxC3FpCharSyms1 := rfl
theorem nyxC3FpSyms1_fresh : allFreshCharSymbols nyxC3FpCharSyms1 = true := by decide

gen_placed_fetches nyxC3FpProg1 nyxC3FpLib1 nyxC3FpTree1 nyxC3FpCode1_eq nyxC3FpTree1_size
  via_placement NyxCurve3FpPlaced.pl1 NyxCurve3FpPlaced.placeable1 [0 → 0x18]
gen_placed_fnOffs nyxC3FpProg1 nyxC3FpLib1 nyxC3FpCharSyms1 nyxC3FpSyms1_eq nyxC3FpSyms1_fresh

-- Block 2: `fv_bernstein_scalar_guard` (152 B = 38 words)
def nyxC3FpRawProg2 : Program := { code := nyxFvCurve3FpPlacedCode2, symbols := nyxC3FpLib2.text.symbols }
def nyxC3FpTree2 : WordTree := word_tree_of% nyxC3FpRawProg2
theorem nyxC3FpCode2_eq : nyxC3FpLib2.text.code = nyxC3FpTree2.toBytes := rfl
theorem nyxC3FpTree2_size : nyxC3FpTree2.checkSize? = some 38 := rfl
def nyxC3FpCharSyms2 : List (List Char × Nat) := sym_chars_of% nyxC3FpRawProg2
theorem nyxC3FpSyms2_eq : nyxC3FpLib2.text.symbols = toStringSymbols nyxC3FpCharSyms2 := rfl
theorem nyxC3FpSyms2_fresh : allFreshCharSymbols nyxC3FpCharSyms2 = true := by decide

gen_placed_fetches nyxC3FpProg2 nyxC3FpLib2 nyxC3FpTree2 nyxC3FpCode2_eq nyxC3FpTree2_size
  via_placement NyxCurve3FpPlaced.pl2 NyxCurve3FpPlaced.placeable2 [0 → 0x94]
gen_placed_fnOffs nyxC3FpProg2 nyxC3FpLib2 nyxC3FpCharSyms2 nyxC3FpSyms2_eq nyxC3FpSyms2_fresh

end Reflection

attribute [irreducible]
  nyxC3FpLib0 nyxC3FpLib1 nyxC3FpLib2
  NyxCurve3FpPlaced.pl0 NyxCurve3FpPlaced.pl1 NyxCurve3FpPlaced.pl2

end NyxBinary.Proofs
