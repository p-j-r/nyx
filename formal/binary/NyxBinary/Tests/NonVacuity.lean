-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.Specs.Mixed
import NyxBinary.Generated.NyxFvMixedPlacedWitness
import ProofLib
import ProofLib.Disproof
import ProofLib.SepLogic

/-!
# Track A4 Non-Vacuity Witness (`NyxBinary.Tests.NonVacuity`)

Constructs an explicit inhabited witness of `nyxFvMixedLib.LinkedIn nyxFvMixedElfBytes`
together with the concrete ELF placement (`nyxFvMixedPlacement`) and an executable initial
`State` satisfying `AapcsEntry`, `nyxFvMixedLib.CodeLoaded`, and `sortedTriFaceSpec`'s
precondition.
-/

namespace NyxBinary.Tests

open Arm64 Arm64.Obj Arm64.Process ProofLib ProofLib.Disproof
open NyxBinary NyxBinary.Specs.Mixed

private def witMpl : MultiPlacement :=
  nyxFvMixedPlacement

private theorem witMpl_placeable : nyxFvMixedLib.Placeable witMpl :=
  nyxFvMixedLib.placeable_of_checkPlaceable (by decide +kernel)

private def witEntry : BitVec 64 :=
  nyxFvMixedLib.fnAddr witMpl "nyx_fv_sorted_tri_face"

private abbrev witOut   : BitVec 64 := 0x500000#64
private abbrev witSp0   : BitVec 64 := 0x0000_7fff_ffff_0000#64

private def witRegions : List DisproofRegion :=
  [.rwRegion witOut 12]

private def witProgs : List Program :=
  (List.range 8).map (fun i => nyxFvMixedLib.blockProgram witMpl i)

private def loadProgList (m : Memory) : List Program → Memory
  | [] => m
  | p :: ps => loadProgList (loadCodeMem p m) ps

private def witS0 : State :=
  { mkDisproofState (nyxFvMixedLib.blockProgram witMpl 6) witEntry
      (sp0 := witSp0)
      (regs := [(.x0, 3#64), (.x1, 1#64), (.x2, 2#64), (.x3, witOut)])
      (rs := witRegions) with
    mem := loadProgList (buildRegionsMem (witRegions.map DisproofRegion.toSpec)) witProgs }

private def progSpec (p : Program) : MemRegionSpec :=
  { base := p.base, len := p.code.length, perm := Perm.rx, bytes := p.code }

private def progAlignB (p : Program) : Bool :=
  decide (p.base.toNat % 4 = 0 ∧ p.base.toNat + p.code.length ≤ 2 ^ 64)

private def progPairwiseDisjointB : List Program → Bool
  | [] => true
  | p :: ps => ps.all (fun q => (progSpec p).disjointB (progSpec q)) && progPairwiseDisjointB ps

private def progDisjointRegionsB (ps : List Program) (rs : List MemRegionSpec) : Bool :=
  ps.all fun p => rs.all fun r => (progSpec p).disjointB r

private theorem wit_align : witProgs.all progAlignB = true := by decide +kernel
private theorem wit_pw : progPairwiseDisjointB witProgs = true := by decide +kernel
private theorem wit_disj_r :
    progDisjointRegionsB witProgs (witRegions.map DisproofRegion.toSpec) = true := by
  decide +kernel
private theorem wit_rs_pw :
    RegionsPairwiseDisjointB (witRegions.map DisproofRegion.toSpec) = true := by
  decide +kernel

private theorem codeLoaded_pres_loadCodeMem {p q : Program} {m : Memory}
    (hq : q.CodeLoaded m)
    (hdisj : (progSpec p).disjointB (progSpec q) = true) :
    q.CodeLoaded (loadCodeMem p m) := by
  have hdisj' := (MemRegionSpec.disjointB_iff (progSpec p) (progSpec q)).mp hdisj
  dsimp only [progSpec] at hdisj'
  obtain ⟨hal, hnw, hcell⟩ := Program.codeLoaded_iff.1 hq
  refine Program.CodeLoaded.intro hal hnw fun i hi => ?_
  have hlen_q : q.code.length ≤ 2 ^ 64 := Nat.le_trans (Nat.le_add_left _ _) hnw
  have ha_in : InRegion q.base q.code.length (q.base + BitVec.ofNat 64 i) := by
    change ((q.base + BitVec.ofNat 64 i) - q.base).toNat < q.code.length
    have hlt : i < 2 ^ 64 := Nat.lt_of_lt_of_le hi hlen_q
    rw [show (q.base + BitVec.ofNat 64 i) - q.base = BitVec.ofNat 64 i from by
      rw [BitVec.add_comm, BitVec.add_sub_cancel]]
    simpa [BitVec.toNat_ofNat, Nat.mod_eq_of_lt hlt] using hi
  have hnot_p : ¬ InRegion p.base p.code.length (q.base + BitVec.ofNat 64 i) :=
    (outsideRegion_iff_not_inRegion _ _ _).mp (hdisj'.outside ha_in hlen_q)
  obtain ⟨hr, hp, hl⟩ := hcell i hi
  rw [loadCodeMem_read8_out hnot_p, loadCodeMem_perm_out hnot_p, loadCodeMem_isLazyFree_out hnot_p]
  exact ⟨hr, hp, hl⟩

private theorem loadProgList_codeLoaded (ps : List Program) (m : Memory)
    (hal : ps.all progAlignB = true)
    (hpw : progPairwiseDisjointB ps = true) :
    ∀ q ∈ ps, q.CodeLoaded (loadProgList m ps) := by
  induction ps generalizing m with
  | nil => intro q hq; simp at hq
  | cons p ps ih =>
    simp only [List.all_cons, Bool.and_eq_true, progAlignB, decide_eq_true_eq] at hal
    simp only [progPairwiseDisjointB, Bool.and_eq_true, List.all_eq_true] at hpw
    have hp_cl : p.CodeLoaded (loadCodeMem p m) :=
      codeLoaded_loadCodeMem m hal.1.1 hal.1.2
    have hrest := ih (loadCodeMem p m) hal.2 hpw.2
    intro q hq
    rcases List.mem_cons.mp hq with rfl | hmem
    · clear hrest ih
      suffices hpres : ∀ (qs : List Program) (m' : Memory),
          q.CodeLoaded m' →
          (∀ r ∈ qs, (progSpec r).disjointB (progSpec q) = true) →
          q.CodeLoaded (loadProgList m' qs) by
        refine hpres ps (loadCodeMem q m) hp_cl fun r hr => ?_
        have hd := (MemRegionSpec.disjointB_iff (progSpec q) (progSpec r)).mp (hpw.1 r hr)
        exact (MemRegionSpec.disjointB_iff (progSpec r) (progSpec q)).mpr hd.symm
      intro qs
      induction qs with
      | nil => intro m' hm' _; exact hm'
      | cons r rs ihr =>
        intro m' hm' hdisj
        refine ihr (loadCodeMem r m') ?_ (fun x hx => hdisj x (List.mem_cons_of_mem _ hx))
        exact codeLoaded_pres_loadCodeMem hm' (hdisj r List.mem_cons_self)
    · exact hrest q hmem

private theorem loadProgList_satisfies (ps : List Program) (m : Memory) (Q : SepProp)
    (hal : ps.all progAlignB = true)
    (hpw : progPairwiseDisjointB ps = true)
    (hm : m ⊨ Q)
    (hfresh : ∀ p ∈ ps, ∀ a, InRegion p.base p.code.length a → m.perm a = none) :
    loadProgList m ps ⊨ Q := by
  induction ps generalizing m with
  | nil => exact hm
  | cons p ps ih =>
    simp only [List.all_cons, Bool.and_eq_true] at hal
    simp only [progPairwiseDisjointB, Bool.and_eq_true, List.all_eq_true] at hpw
    refine ih (loadCodeMem p m) hal.2 hpw.2
      (satisfies_loadCodeMem_of_perm_none (hfresh p List.mem_cons_self) hm) ?_
    intro q hq a ha
    have hd := (MemRegionSpec.disjointB_iff (progSpec p) (progSpec q)).mp (hpw.1 q hq)
    dsimp only [progSpec] at hd
    have hlen_q : q.code.length ≤ 2 ^ 64 := by
      have hqa := List.all_eq_true.mp hal.2 q hq
      simp only [progAlignB, decide_eq_true_eq] at hqa
      exact Nat.le_trans (Nat.le_add_left _ _) hqa.2
    have hnot_p : ¬ InRegion p.base p.code.length a :=
      (outsideRegion_iff_not_inRegion _ _ _).mp (hd.outside ha hlen_q)
    rw [loadCodeMem_perm_out hnot_p]
    exact hfresh q (List.mem_cons_of_mem _ hq) a ha

theorem nyxFvMixed_non_vacuity :
    Nonempty (nyxFvMixedLib.LinkedIn nyxFvMixedElfBytes) ∧
      ∃ (mpl : Obj.MultiPlacement),
        nyxFvMixedLib.Placeable mpl ∧
        ∃ (s0 : State) (a b c : BitVec 32) (out : BitVec 64),
          AapcsEntry s0 (nyxFvMixedLib.fnAddr mpl "nyx_fv_sorted_tri_face") ∧
          (s0.mem ⊨ (nyxFvMixedLib.withCodeLoaded mpl sortedTriFaceSpec).pre (a, b, c, out) s0) := by
  refine ⟨⟨nyxFvMixedLib_linkedIn⟩, witMpl, witMpl_placeable, witS0, 3#32, 1#32, 2#32, witOut, ?_, ?_⟩
  · exact ⟨rfl, rfl, by decide⟩
  · have hcl_mem : ∀ q ∈ witProgs, q.CodeLoaded witS0.mem :=
      loadProgList_codeLoaded witProgs _ wit_align wit_pw
    have hcl_all : nyxFvMixedLib.CodeLoaded witMpl witS0.mem := by
      intro i hi
      change i < 8 at hi
      exact hcl_mem _ (List.mem_map.mpr ⟨i, List.mem_range.mpr hi, rfl⟩)
    have hsat_rs : buildRegionsMem (witRegions.map DisproofRegion.toSpec) ⊨
        DisproofRegion.listToSepProp witRegions :=
      buildRegionsMem_satisfies witRegions wit_rs_pw
    have hsat : witS0.mem ⊨ DisproofRegion.listToSepProp witRegions := by
      refine loadProgList_satisfies witProgs _ _ wit_align wit_pw hsat_rs ?_
      intro p hp a ha
      refine buildRegionsMem_perm_none _ a fun r hr => ?_
      have hdisj := List.all_eq_true.mp (List.all_eq_true.mp wit_disj_r p hp) r hr
      have hd := (MemRegionSpec.disjointB_iff (progSpec p) r).mp hdisj
      dsimp only [progSpec] at hd
      have hlen_p : p.code.length ≤ 2 ^ 64 := by
        have := List.all_eq_true.mp wit_align p hp
        simp only [progAlignB, decide_eq_true_eq] at this
        exact Nat.le_trans (Nat.le_add_left _ _) this.2
      exact (outsideRegion_iff_not_inRegion _ _ _).mp (hd.symm.outside ha hlen_p)
    dsimp only [MultiPlacedLib.withCodeLoaded, sortedTriFaceSpec]
    rw [sepConj_comm _ ⌜nyxFvMixedLib.CodeLoaded witMpl witS0.mem⌝, satisfies_pure_sepConj]
    refine ⟨hcl_all, ?_⟩
    rw [satisfies_pure_sepConj]
    refine ⟨⟨by decide, by decide, by decide, rfl⟩, ?_⟩
    exact hsat

end NyxBinary.Tests
