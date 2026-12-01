-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Arm64
import Arm64.Trusted.Process.Placed
import NyxBinary.Specs.Storage
import NyxBinary.GeneratedStorage.NyxFvStoragePlacedWitness
import ProofLib
import ProofLib.Disproof
import ProofLib.SepLogic
import ProofLib.Sep.Interval

/-!
# Track A1-pure Non-Vacuity Witness (`NyxBinary.Tests.StorageNonVacuity`)

Constructs an explicit inhabited witness of `nyxFvStorageLib.LinkedIn nyxFvStorageElfBytes`
together with the concrete ELF placement (`nyxFvStoragePlacement`) and an executable initial
`State` satisfying `AapcsEntry`, `nyxFvStorageLib.CodeLoaded`, and `accountBudgetBytesSpec`'s
precondition.
-/

namespace NyxBinary.Tests

open Arm64 Arm64.Obj Arm64.Process ProofLib ProofLib.Disproof
open NyxBinary NyxBinary.Specs.Storage

private def witStgMpl : MultiPlacement :=
  nyxFvStoragePlacement

private theorem witStgMpl_placeable : nyxFvStorageLib.Placeable witStgMpl :=
  nyxFvStorageLib.placeable_of_checkPlaceable (by decide +kernel)

private def witStgEntry : BitVec 64 :=
  nyxFvStorageLib.fnAddr witStgMpl "nyx_fv_account_budget_bytes"

private abbrev witStgOut : BitVec 64 := 0x500000#64
private abbrev witStgSp0 : BitVec 64 := 0x0000_7fff_ffff_0000#64

private def witStgRegions : List DisproofRegion :=
  [.rwRegion witStgOut 8]

private def witStgProgs : List Program :=
  (List.range 10).map (fun i => nyxFvStorageLib.blockProgram witStgMpl i)

private def loadStgProgList (m : Memory) : List Program → Memory
  | [] => m
  | p :: ps => loadStgProgList (loadCodeMem p m) ps

private def witStgS0 : State :=
  { mkDisproofState (nyxFvStorageLib.blockProgram witStgMpl 0) witStgEntry
      (sp0 := witStgSp0)
      (regs := [(.x0, 100#64), (.x1, 50#64), (.x2, 150#64), (.x3, witStgOut)])
      (rs := witStgRegions) with
    mem := loadStgProgList (buildRegionsMem (witStgRegions.map DisproofRegion.toSpec)) witStgProgs }

private def stgProgSpec (p : Program) : MemRegionSpec :=
  { base := p.base, len := p.code.length, perm := Perm.rx, bytes := p.code }

private def stgProgAlignB (p : Program) : Bool :=
  decide (p.base.toNat % 4 = 0 ∧ p.base.toNat + p.code.length ≤ 2 ^ 64)

private def stgProgPairwiseDisjointB : List Program → Bool
  | [] => true
  | p :: ps => ps.all (fun q => (stgProgSpec p).disjointB (stgProgSpec q)) && stgProgPairwiseDisjointB ps

private def stgProgDisjointRegionsB (ps : List Program) (rs : List MemRegionSpec) : Bool :=
  ps.all fun p => rs.all fun r => (stgProgSpec p).disjointB r

private theorem witStg_align : witStgProgs.all stgProgAlignB = true := by decide +kernel
private theorem witStg_pw : stgProgPairwiseDisjointB witStgProgs = true := by decide +kernel
private theorem witStg_disj_r :
    stgProgDisjointRegionsB witStgProgs (witStgRegions.map DisproofRegion.toSpec) = true := by
  decide +kernel
private theorem witStg_rs_pw :
    RegionsPairwiseDisjointB (witStgRegions.map DisproofRegion.toSpec) = true := by
  decide +kernel

private theorem stgCodeLoaded_pres_loadCodeMem {p q : Program} {m : Memory}
    (hq : q.CodeLoaded m)
    (hdisj : (stgProgSpec p).disjointB (stgProgSpec q) = true) :
    q.CodeLoaded (loadCodeMem p m) := by
  have hdisj' := (MemRegionSpec.disjointB_iff (stgProgSpec p) (stgProgSpec q)).mp hdisj
  dsimp only [stgProgSpec] at hdisj'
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

private theorem loadStgProgList_codeLoaded (ps : List Program) (m : Memory)
    (hal : ps.all stgProgAlignB = true)
    (hpw : stgProgPairwiseDisjointB ps = true) :
    ∀ q ∈ ps, q.CodeLoaded (loadStgProgList m ps) := by
  induction ps generalizing m with
  | nil => intro q hq; simp at hq
  | cons p ps ih =>
    simp only [List.all_cons, Bool.and_eq_true, stgProgAlignB, decide_eq_true_eq] at hal
    simp only [stgProgPairwiseDisjointB, Bool.and_eq_true, List.all_eq_true] at hpw
    have hp_cl : p.CodeLoaded (loadCodeMem p m) :=
      codeLoaded_loadCodeMem m hal.1.1 hal.1.2
    have hrest := ih (loadCodeMem p m) hal.2 hpw.2
    intro q hq
    rcases List.mem_cons.mp hq with rfl | hmem
    · clear hrest ih
      suffices hpres : ∀ (qs : List Program) (m' : Memory),
          q.CodeLoaded m' →
          (∀ r ∈ qs, (stgProgSpec r).disjointB (stgProgSpec q) = true) →
          q.CodeLoaded (loadStgProgList m' qs) by
        refine hpres ps (loadCodeMem q m) hp_cl fun r hr => ?_
        have hd := (MemRegionSpec.disjointB_iff (stgProgSpec q) (stgProgSpec r)).mp (hpw.1 r hr)
        exact (MemRegionSpec.disjointB_iff (stgProgSpec r) (stgProgSpec q)).mpr hd.symm
      intro qs
      induction qs with
      | nil => intro m' hm' _; exact hm'
      | cons r rs ihr =>
        intro m' hm' hdisj
        refine ihr (loadCodeMem r m') ?_ (fun x hx => hdisj x (List.mem_cons_of_mem _ hx))
        exact stgCodeLoaded_pres_loadCodeMem hm' (hdisj r List.mem_cons_self)
    · exact hrest q hmem

private theorem loadStgProgList_satisfies (ps : List Program) (m : Memory) (Q : SepProp)
    (hal : ps.all stgProgAlignB = true)
    (hpw : stgProgPairwiseDisjointB ps = true)
    (hm : m ⊨ Q)
    (hfresh : ∀ p ∈ ps, ∀ a, InRegion p.base p.code.length a → m.perm a = none) :
    loadStgProgList m ps ⊨ Q := by
  induction ps generalizing m with
  | nil => exact hm
  | cons p ps ih =>
    simp only [List.all_cons, Bool.and_eq_true] at hal
    simp only [stgProgPairwiseDisjointB, Bool.and_eq_true, List.all_eq_true] at hpw
    refine ih (loadCodeMem p m) hal.2 hpw.2
      (satisfies_loadCodeMem_of_perm_none (hfresh p List.mem_cons_self) hm) ?_
    intro q hq a ha
    have hd := (MemRegionSpec.disjointB_iff (stgProgSpec p) (stgProgSpec q)).mp (hpw.1 q hq)
    dsimp only [stgProgSpec] at hd
    have hlen_q : q.code.length ≤ 2 ^ 64 := by
      have hqa := List.all_eq_true.mp hal.2 q hq
      simp only [stgProgAlignB, decide_eq_true_eq] at hqa
      exact Nat.le_trans (Nat.le_add_left _ _) hqa.2
    have hnot_p : ¬ InRegion p.base p.code.length a :=
      (outsideRegion_iff_not_inRegion _ _ _).mp (hd.outside ha hlen_q)
    rw [loadCodeMem_perm_out hnot_p]
    exact hfresh q (List.mem_cons_of_mem _ hq) a ha

private theorem memRegion8_entails_u64 (a : BitVec 64) :
    memRegion a 8 ⊢ (∃∗ w : BitVec 64, a ↦₆₄ w) := by
  sep_interval

theorem nyxFvStorage_non_vacuity :
    Nonempty (nyxFvStorageLib.LinkedIn nyxFvStorageElfBytes) ∧
      ∃ (mpl : Obj.MultiPlacement),
        nyxFvStorageLib.Placeable mpl ∧
        ∃ (s0 : State) (total add maxTotal out oldOut : BitVec 64),
          AapcsEntry s0 (nyxFvStorageLib.fnAddr mpl "nyx_fv_account_budget_bytes") ∧
          (s0.mem ⊨ (nyxFvStorageLib.withCodeLoaded mpl accountBudgetBytesSpec).pre
            (total, add, maxTotal, out, oldOut) s0) := by
  have hcl_mem : ∀ q ∈ witStgProgs, q.CodeLoaded witStgS0.mem :=
    loadStgProgList_codeLoaded witStgProgs _ witStg_align witStg_pw
  have hcl_all : nyxFvStorageLib.CodeLoaded witStgMpl witStgS0.mem := by
    intro i hi
    change i < 10 at hi
    exact hcl_mem _ (List.mem_map.mpr ⟨i, List.mem_range.mpr hi, rfl⟩)
  have hsat_rs : buildRegionsMem (witStgRegions.map DisproofRegion.toSpec) ⊨
      DisproofRegion.listToSepProp witStgRegions :=
    buildRegionsMem_satisfies witStgRegions witStg_rs_pw
  have hsat : witStgS0.mem ⊨ DisproofRegion.listToSepProp witStgRegions := by
    refine loadStgProgList_satisfies witStgProgs _ _ witStg_align witStg_pw hsat_rs ?_
    intro p hp a ha
    refine buildRegionsMem_perm_none _ a fun r hr => ?_
    have hdisj := List.all_eq_true.mp (List.all_eq_true.mp witStg_disj_r p hp) r hr
    have hd := (MemRegionSpec.disjointB_iff (stgProgSpec p) r).mp hdisj
    dsimp only [stgProgSpec] at hd
    have hlen_p : p.code.length ≤ 2 ^ 64 := by
      have := List.all_eq_true.mp witStg_align p hp
      simp only [stgProgAlignB, decide_eq_true_eq] at this
      exact Nat.le_trans (Nat.le_add_left _ _) this.2
    exact (outsideRegion_iff_not_inRegion _ _ _).mp (hd.symm.outside ha hlen_p)
  have hsat_reg : witStgS0.mem ⊨ memRegion witStgOut 8 := by
    simpa [witStgRegions, DisproofRegion.listToSepProp, DisproofRegion.toSepProp] using hsat
  have hsat_u64 : witStgS0.mem ⊨ (∃∗ w : BitVec 64, witStgOut ↦₆₄ w) :=
    Satisfies.mono (memRegion8_entails_u64 witStgOut) hsat_reg
  obtain ⟨oldOut, holdOut⟩ := (satisfies_sepExists _ witStgS0.mem).mp hsat_u64
  refine ⟨⟨nyxFvStorageLib_linkedIn⟩, witStgMpl, witStgMpl_placeable,
    witStgS0, 100#64, 50#64, 150#64, witStgOut, oldOut, ⟨rfl, rfl, by decide⟩, ?_⟩
  dsimp only [MultiPlacedLib.withCodeLoaded, accountBudgetBytesSpec]
  rw [sepConj_comm _ ⌜nyxFvStorageLib.CodeLoaded witStgMpl witStgS0.mem⌝, satisfies_pure_sepConj]
  refine ⟨hcl_all, ?_⟩
  rw [satisfies_pure_sepConj]
  refine ⟨⟨by decide, by decide, by decide, rfl⟩, holdOut⟩

end NyxBinary.Tests
