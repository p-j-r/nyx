-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Storage

/-!
# Track A1-pure Storage Budget Core Proofs (`NyxCore.Proofs.Storage`)

Mathlib-free core Lean 4 proofs for `NyxCore.Specs.Storage` (`std3` axioms only).
-/

namespace NyxCore.Proofs.Storage

open NyxCore.Specs.Storage

private theorem ifT {α : Sort _} {c : Prop} [Decidable c] (hc : c) (t e : α) :
    (if c then t else e) = t := by
  split
  · rfl
  · contradiction

private theorem ifF {α : Sort _} {c : Prop} [Decidable c] (hc : ¬ c) (t e : α) :
    (if c then t else e) = e := by
  split
  · contradiction
  · rfl

private theorem ofNat64_toNat_lt {n : Nat} (hn : n < u64Mod) :
    (BitVec.ofNat 64 n).toNat = n := by
  simp only [BitVec.toNat_ofNat]
  exact Nat.mod_eq_of_lt hn

private theorem checkedAddU64_eq_some {a b r : BitVec 64}
    (h : checkedAddU64 a b = some r) :
    a.toNat + b.toNat < u64Mod ∧ r.toNat = a.toNat + b.toNat := by
  unfold checkedAddU64 at h
  split at h
  · rename_i hlt
    injection h with hr
    subst hr
    exact ⟨hlt, ofNat64_toNat_lt hlt⟩
  · cases h

private theorem checkedMulU64_eq_some {a b r : BitVec 64}
    (h : checkedMulU64 a b = some r) :
    a.toNat * b.toNat < u64Mod ∧ r.toNat = a.toNat * b.toNat := by
  unfold checkedMulU64 at h
  split at h
  · rename_i hlt
    injection h with hr
    subst hr
    exact ⟨hlt, ofNat64_toNat_lt hlt⟩
  · cases h

theorem accountBudgetBytes_safe_proof (total add maxTotal : BitVec 64)
    (hok : (accountBudgetBytes total add maxTotal).1 = errOk) :
    (accountBudgetBytes total add maxTotal).2.toNat = total.toNat + add.toNat ∧
    total.toNat + add.toNat ≤ maxTotal.toNat ∧
    total.toNat + add.toNat < u64Mod := by
  unfold accountBudgetBytes at hok ⊢
  cases hc : checkedAddU64 total add with
  | none =>
    rw [hc] at hok
    cases hok
  | some next =>
    rw [hc] at hok
    dsimp only at hok ⊢
    obtain ⟨hlt, hnext⟩ := checkedAddU64_eq_some hc
    by_cases hgt : maxTotal.toNat < next.toNat
    · rw [ifT hgt] at hok
      cases hok
    · have hmax : total.toNat + add.toNat ≤ maxTotal.toNat := by omega
      rw [ifF hgt]
      exact ⟨hnext, hmax, hlt⟩

theorem validateSolutionCount_safe_proof (rawN minBps maxSol fileBytes : BitVec 64) :
    (i64IsNeg rawN = true → (validateSolutionCount rawN minBps maxSol fileBytes).1 = errNegativeDimension) ∧
    ((validateSolutionCount rawN minBps maxSol fileBytes).1 = errOk →
      rawN.toNat < i64Sign ∧
      (validateSolutionCount rawN minBps maxSol fileBytes).2 = rawN ∧
      rawN.toNat ≤ maxSol.toNat ∧
      (0 < minBps.toNat → (satMulU64 rawN minBps).toNat ≤ fileBytes.toNat) ∧
      (0 < minBps.toNat → fileBytes.toNat + 1 < u64Mod →
        rawN.toNat * minBps.toNat ≤ fileBytes.toNat ∧ rawN.toNat * minBps.toNat < u64Mod)) := by
  unfold validateSolutionCount
  refine ⟨fun hneg => by simp [hneg], fun hok => ?_⟩
  split at hok
  · cases hok
  · rename_i hpos
    have hrlt : rawN.toNat < i64Sign := by
      unfold i64IsNeg at hpos
      exact Nat.lt_of_not_le fun hle => by simp [hle] at hpos
    split at hok
    · cases hok
    · rename_i hsol
      have hsol' : rawN.toNat ≤ maxSol.toNat := by omega
      split at hok
      · cases hok
      · rename_i hmin_not
        have hsat : 0 < minBps.toNat → (satMulU64 rawN minBps).toNat ≤ fileBytes.toNat := by
          intro hmb
          apply Nat.le_of_not_lt
          intro hlt
          exact hmin_not ⟨hmb, hlt⟩
        have hfile : 0 < minBps.toNat → fileBytes.toNat + 1 < u64Mod →
            rawN.toNat * minBps.toNat ≤ fileBytes.toNat ∧ rawN.toNat * minBps.toNat < u64Mod := by
          intro hmb hfb_lt
          have hs := hsat hmb
          unfold satMulU64 at hs
          split at hs
          · rename_i hlt64
            rw [ofNat64_toNat_lt hlt64] at hs
            exact ⟨hs, hlt64⟩
          · have hff : (0xFFFFFFFFFFFFFFFF#64 : BitVec 64).toNat = u64Mod - 1 := by decide
            rw [hff] at hs
            omega
        rw [ifF hpos, ifF hsol, ifF hmin_not]
        exact ⟨hrlt, rfl, hsol', hsat, hfile⟩

theorem cappedSolutionCapacity_bounded_proof (nSol maxSol fileBytes : BitVec 64) :
    let cap := cappedSolutionCapacity nSol maxSol fileBytes
    cap.toNat ≤ nSol.toNat ∧ cap.toNat ≤ maxSol.toNat ∧ cap.toNat ≤ 4096 ∧
      cap.toNat ≤ fileBytes.toNat / 16 := by
  dsimp only [cappedSolutionCapacity, u64Min]
  have h4096 : (4096#64 : BitVec 64).toNat = 4096 := by decide
  have hfc : (BitVec.ofNat 64 (fileBytes.toNat / 16)).toNat = fileBytes.toNat / 16 := by
    apply ofNat64_toNat_lt
    have hfb : fileBytes.toNat < u64Mod := fileBytes.isLt
    omega
  split <;> split <;> split <;> simp only [h4096, hfc] at * <;> omega

theorem packed5dSliceBytes_safe_proof (s0 s1 s2 s3 s4 modeIdx maxDs : BitVec 64) :
    let res := packed5dSliceBytes s0 s1 s2 s3 s4 modeIdx maxDs
    ((s1 = 0#64 ∨ s2 = 0#64 ∨ s3 = 0#64 ∨ s4 = 0#64) → modeIdx.toNat < s0.toNat →
      res = (errOk, 0#64, 0#64)) ∧
    (res.1 = errOk →
      modeIdx.toNat < s0.toNat ∧
      res.2.1.toNat = s1.toNat * s2.toNat * s3.toNat * s4.toNat ∧
      res.2.2.toNat = res.2.1.toNat * 8 ∧
      res.2.2.toNat ≤ maxDs.toNat ∧
      res.2.2.toNat < u64Mod) := by
  refine ⟨?_, ?_⟩
  · intro hz hm
    unfold packed5dSliceBytes
    have hnot : ¬ s0.toNat ≤ modeIdx.toNat := by omega
    have hbz : (s1 == 0#64 || s2 == 0#64 || s3 == 0#64 || s4 == 0#64) = true := by
      rcases hz with rfl | rfl | rfl | rfl <;> simp
    rw [ifF hnot, ifT hbz]
  · intro hok
    have hok' := hok
    unfold packed5dSliceBytes at hok'
    split at hok'
    · cases hok'
    · rename_i hm
      have hm' : modeIdx.toNat < s0.toNat := by omega
      split at hok'
      · rename_i hz
        have hzero_prod : s1.toNat * s2.toNat * s3.toNat * s4.toNat = 0 := by
          simp only [Bool.or_eq_true, beq_iff_eq] at hz
          rcases hz with ((rfl | rfl) | rfl) | rfl <;> simp
        have hres : packed5dSliceBytes s0 s1 s2 s3 s4 modeIdx maxDs = (errOk, 0#64, 0#64) := by
          unfold packed5dSliceBytes
          rw [ifF hm, ifT hz]
        rw [hres]
        refine ⟨hm', ?_, ?_, Nat.zero_le _, by decide⟩
        · simp [hzero_prod]
        · decide
      · rename_i hnz
        cases h12 : checkedMulU64 s1 s2 with
        | none => rw [h12] at hok'; cases hok'
        | some p12 =>
          rw [h12] at hok'; dsimp only at hok'
          cases h123 : checkedMulU64 p12 s3 with
          | none => rw [h123] at hok'; cases hok'
          | some p123 =>
            rw [h123] at hok'; dsimp only at hok'
            cases h1234 : checkedMulU64 p123 s4 with
            | none => rw [h1234] at hok'; cases hok'
            | some rowElems =>
              rw [h1234] at hok'; dsimp only at hok'
              cases hb : checkedMulU64 rowElems 8#64 with
              | none => rw [hb] at hok'; cases hok'
              | some rowBytes =>
                rw [hb] at hok'; dsimp only at hok'
                obtain ⟨_, hp12⟩ := checkedMulU64_eq_some h12
                obtain ⟨_, hp123⟩ := checkedMulU64_eq_some h123
                obtain ⟨_, hp1234⟩ := checkedMulU64_eq_some h1234
                obtain ⟨hb_lt, hrb⟩ := checkedMulU64_eq_some hb
                have h8 : (8#64 : BitVec 64).toNat = 8 := by decide
                rw [h8] at hrb hb_lt
                split at hok'
                · cases hok'
                · rename_i hmax
                  have hmax' : rowBytes.toNat ≤ maxDs.toNat := by omega
                  have hres : packed5dSliceBytes s0 s1 s2 s3 s4 modeIdx maxDs =
                      (errOk, rowElems, rowBytes) := by
                    unfold packed5dSliceBytes
                    rw [ifF hm, ifF hnz, h12]; dsimp only
                    rw [h123]; dsimp only
                    rw [h1234]; dsimp only
                    rw [hb]; dsimp only
                    rw [ifF hmax]
                  rw [hres]
                  dsimp only
                  refine ⟨hm', ?_, hrb, hmax', by omega⟩
                  rw [hp1234, hp123, hp12]

theorem packed1dSliceRange_safe_proof (flatLen t0 t1 t2 t3 modeIdx maxDs : BitVec 64) :
    let res := packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs
    ((i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) = true →
      res.1 = errNegativeDimension) ∧
    (res.1 = errOk →
      i64IsNeg t0 = false ∧ i64IsNeg t1 = false ∧ i64IsNeg t2 = false ∧ i64IsNeg t3 = false ∧
      res.2.1.toNat = t0.toNat * t1.toNat * t2.toNat * t3.toNat ∧
      res.2.2.1.toNat = res.2.1.toNat * 8 ∧
      res.2.2.1.toNat ≤ maxDs.toNat ∧
      res.2.2.1.toNat < u64Mod ∧
      (0 < res.2.1.toNat →
        res.2.2.2.toNat = modeIdx.toNat * res.2.1.toNat ∧
        res.2.2.2.toNat + res.2.1.toNat ≤ flatLen.toNat ∧
        res.2.2.2.toNat + res.2.1.toNat < u64Mod)) := by
  refine ⟨fun hneg => by unfold packed1dSliceRange; rw [ifT hneg], fun hok => ?_⟩
  have hok' := hok
  unfold packed1dSliceRange at hok'
  split at hok'
  · cases hok'
  · rename_i hnn
    have hnn4 : i64IsNeg t0 = false ∧ i64IsNeg t1 = false ∧ i64IsNeg t2 = false ∧ i64IsNeg t3 = false := by
      cases b0 : i64IsNeg t0 <;> cases b1 : i64IsNeg t1 <;>
        cases b2 : i64IsNeg t2 <;> cases b3 : i64IsNeg t3 <;>
        simp_all
    split at hok'
    · rename_i hz
      have hzero_prod : t0.toNat * t1.toNat * t2.toNat * t3.toNat = 0 := by
        simp only [Bool.or_eq_true, beq_iff_eq] at hz
        rcases hz with ((rfl | rfl) | rfl) | rfl <;> simp
      have hres : packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs =
          (errOk, 0#64, 0#64, 0#64) := by
        unfold packed1dSliceRange
        rw [ifF hnn, ifT hz]
      rw [hres]
      refine ⟨hnn4.1, hnn4.2.1, hnn4.2.2.1, hnn4.2.2.2, ?_, ?_, Nat.zero_le _, by decide, fun hp => by simp at hp⟩
      · simp [hzero_prod]
      · decide
    · rename_i hnz
      cases h01 : checkedMulU64 t0 t1 with
      | none => rw [h01] at hok'; cases hok'
      | some p01 =>
        rw [h01] at hok'; dsimp only at hok'
        cases h012 : checkedMulU64 p01 t2 with
        | none => rw [h012] at hok'; cases hok'
        | some p012 =>
          rw [h012] at hok'; dsimp only at hok'
          cases h0123 : checkedMulU64 p012 t3 with
          | none => rw [h0123] at hok'; cases hok'
          | some modeElems =>
            rw [h0123] at hok'; dsimp only at hok'
            cases hb : checkedMulU64 modeElems 8#64 with
            | none => rw [hb] at hok'; cases hok'
            | some modeBytes =>
              rw [hb] at hok'; dsimp only at hok'
              split at hok'
              · cases hok'
              · rename_i hmax
                cases hs : checkedMulU64 modeIdx modeElems with
                | none => rw [hs] at hok'; cases hok'
                | some start =>
                  rw [hs] at hok'; dsimp only at hok'
                  cases he : checkedAddU64 start modeElems with
                  | none => rw [he] at hok'; cases hok'
                  | some sliceEnd =>
                    rw [he] at hok'; dsimp only at hok'
                    split at hok'
                    · cases hok'
                    · rename_i hfl
                      obtain ⟨_, hp01⟩ := checkedMulU64_eq_some h01
                      obtain ⟨_, hp012⟩ := checkedMulU64_eq_some h012
                      obtain ⟨_, hme⟩ := checkedMulU64_eq_some h0123
                      obtain ⟨hmb_lt, hmb⟩ := checkedMulU64_eq_some hb
                      obtain ⟨_, hst⟩ := checkedMulU64_eq_some hs
                      obtain ⟨hed_lt, hed⟩ := checkedAddU64_eq_some he
                      have h8 : (8#64 : BitVec 64).toNat = 8 := by decide
                      rw [h8] at hmb hmb_lt
                      have hres : packed1dSliceRange flatLen t0 t1 t2 t3 modeIdx maxDs =
                          (errOk, modeElems, modeBytes, start) := by
                        unfold packed1dSliceRange
                        rw [ifF hnn, ifF hnz, h01]; dsimp only
                        rw [h012]; dsimp only
                        rw [h0123]; dsimp only
                        rw [hb]; dsimp only
                        rw [ifF hmax, hs]; dsimp only
                        rw [he]; dsimp only
                        rw [ifF hfl]
                      rw [hres]
                      dsimp only
                      refine ⟨hnn4.1, hnn4.2.1, hnn4.2.2.1, hnn4.2.2.2, ?_, hmb, ?_, by omega, fun _ => ⟨hst, ?_, by omega⟩⟩
                      · rw [hme, hp012, hp01]
                      · omega
                      · omega

theorem packedShapeFromTail_safe_proof (flatLen t0 t1 t2 t3 : BitVec 64) :
    let res := packedShapeFromTail flatLen t0 t1 t2 t3
    ((i64IsNeg t0 || i64IsNeg t1 || i64IsNeg t2 || i64IsNeg t3) = true →
      res.1 = errNegativeDimension) ∧
    (res.1 = errOk →
      i64IsNeg t0 = false ∧ i64IsNeg t1 = false ∧ i64IsNeg t2 = false ∧ i64IsNeg t3 = false ∧
      t0.toNat * t1.toNat * t2.toNat * t3.toNat < u64Mod ∧
      (let pm := t0.toNat * t1.toNat * t2.toNat * t3.toNat
       if pm = 0 then
         res.2.2.2.2.2.2 = 1#8
       else
         res.2.2.2.2.2.2 = 0#8 ∧
         res.2.1.toNat = flatLen.toNat / pm ∧
         res.2.1.toNat * pm ≤ flatLen.toNat)) := by
  refine ⟨fun hneg => by unfold packedShapeFromTail; rw [ifT hneg], fun hok => ?_⟩
  have hok' := hok
  unfold packedShapeFromTail at hok'
  split at hok'
  · cases hok'
  · rename_i hnn
    have hnn4 : i64IsNeg t0 = false ∧ i64IsNeg t1 = false ∧ i64IsNeg t2 = false ∧ i64IsNeg t3 = false := by
      cases b0 : i64IsNeg t0 <;> cases b1 : i64IsNeg t1 <;>
        cases b2 : i64IsNeg t2 <;> cases b3 : i64IsNeg t3 <;>
        simp_all
    cases h01 : checkedMulU64 t0 t1 with
    | none => rw [h01] at hok'; cases hok'
    | some p01 =>
      rw [h01] at hok'; dsimp only at hok'
      cases h012 : checkedMulU64 p01 t2 with
      | none => rw [h012] at hok'; cases hok'
      | some p012 =>
        rw [h012] at hok'; dsimp only at hok'
        cases h0123 : checkedMulU64 p012 t3 with
        | none => rw [h0123] at hok'; cases hok'
        | some modeElems =>
          obtain ⟨_, hp01⟩ := checkedMulU64_eq_some h01
          obtain ⟨_, hp012⟩ := checkedMulU64_eq_some h012
          obtain ⟨hme_lt, hme⟩ := checkedMulU64_eq_some h0123
          have hpm : t0.toNat * t1.toNat * t2.toNat * t3.toNat = modeElems.toNat := by
            rw [hme, hp012, hp01]
          have hpm_lt : t0.toNat * t1.toNat * t2.toNat * t3.toNat < u64Mod := by
            rw [hpm]; exact modeElems.isLt
          have hmid : packedShapeFromTail flatLen t0 t1 t2 t3 =
              (if (modeElems == 0#64) = true then (errOk, 0#64, t0, t1, t2, t3, 1#8)
               else (errOk, u64Div flatLen modeElems, t0, t1, t2, t3, 0#8)) := by
            unfold packedShapeFromTail
            rw [ifF hnn, h01]; dsimp only
            rw [h012]; dsimp only
            rw [h0123]
          dsimp only
          rw [hmid]
          refine ⟨hnn4.1, hnn4.2.1, hnn4.2.2.1, hnn4.2.2.2, hpm_lt, ?_⟩
          by_cases hpm0 : modeElems.toNat = 0
          · have hbv0 : (modeElems == 0#64) = true := beq_iff_eq.mpr (BitVec.eq_of_toNat_eq hpm0)
            have hpmz : t0.toNat * t1.toNat * t2.toNat * t3.toNat = 0 := by omega
            rw [ifT hpmz, ifT hbv0]
          · have hne0 : modeElems ≠ 0#64 := fun h => hpm0 (by rw [h]; decide)
            have hbv0 : ¬ ((modeElems == 0#64) = true) := fun h => hne0 (beq_iff_eq.mp h)
            have hpm_nz : ¬ (t0.toNat * t1.toNat * t2.toNat * t3.toNat = 0) := by omega
            have hdiv_lt : flatLen.toNat / modeElems.toNat < u64Mod :=
              Nat.lt_of_le_of_lt (Nat.div_le_self _ _) flatLen.isLt
            have hdiv_toNat : (u64Div flatLen modeElems).toNat = flatLen.toNat / modeElems.toNat := by
              unfold u64Div
              exact ofNat64_toNat_lt hdiv_lt
            rw [ifF hpm_nz, ifF hbv0]
            refine ⟨rfl, ?_, ?_⟩
            · dsimp only; rw [hpm, hdiv_toNat]
            · dsimp only; rw [hpm, hdiv_toNat]
              exact Nat.div_mul_le_self _ _

private theorem mem_iff_shapeHasZero (shape : List (BitVec 64)) :
    0#64 ∈ shape ↔ shapeHasZero shape = true := by
  induction shape with
  | nil => simp [shapeHasZero]
  | cons d ds ih =>
    simp only [List.mem_cons, shapeHasZero, Bool.or_eq_true, beq_iff_eq]
    constructor
    · intro h
      rcases h with rfl | hmem
      · exact Or.inl rfl
      · exact Or.inr (ih.mp hmem)
    · intro h
      rcases h with heq | hs
      · exact Or.inl heq.symm
      · exact Or.inr (ih.mpr hs)

private theorem zero_mem_listProdNat_eq_zero {shape : List (BitVec 64)} (h : 0#64 ∈ shape) :
    listProdNat shape = 0 := by
  induction shape with
  | nil => simp at h
  | cons d ds ih =>
    rcases List.mem_cons.mp h with rfl | hds
    · simp [listProdNat]
    · simp [listProdNat, ih hds]

private theorem shapeProdOpt_eq_some :
    ∀ (shape : List (BitVec 64)) (acc elems : BitVec 64),
      shapeProdOpt acc shape = some elems →
      acc.toNat * listProdNat shape = elems.toNat ∧ elems.toNat < u64Mod := by
  intro shape
  induction shape with
  | nil =>
    intro acc elems h
    simp only [shapeProdOpt] at h
    injection h with heq
    subst heq
    simp [listProdNat, acc.isLt]
  | cons d ds ih =>
    intro acc elems h
    simp only [shapeProdOpt] at h
    cases hc : checkedMulU64 acc d with
    | none => rw [hc] at h; cases h
    | some next =>
      rw [hc] at h
      obtain ⟨_, hnext⟩ := checkedMulU64_eq_some hc
      obtain ⟨hprod, hlt⟩ := ih next elems h
      have hmul : acc.toNat * (d.toNat * listProdNat ds) = elems.toNat := by
        rw [← hprod, hnext, Nat.mul_assoc]
      exact ⟨hmul, hlt⟩

theorem checkShapeBudget_zero_and_safe_proof
    (shape : List (BitVec 64)) (elemBytes maxDs : BitVec 64) :
    (0#64 ∈ shape → checkShapeBudget shape elemBytes maxDs = (errOk, 0#64) ∧ listProdNat shape * elemBytes.toNat = 0) ∧
    ((checkShapeBudget shape elemBytes maxDs).1 = errOk →
      (checkShapeBudget shape elemBytes maxDs).2.toNat = listProdNat shape ∧
      listProdNat shape * elemBytes.toNat ≤ maxDs.toNat ∧
      listProdNat shape * elemBytes.toNat < u64Mod) := by
  refine ⟨fun hmem => ?_, fun hok => ?_⟩
  · unfold checkShapeBudget
    have hsz : shapeHasZero shape = true := (mem_iff_shapeHasZero shape).mp hmem
    have hzp := zero_mem_listProdNat_eq_zero hmem
    rw [ifT hsz]
    simp [hzp]
  · have hok' := hok
    unfold checkShapeBudget at hok'
    split at hok'
    · rename_i hsz
      have hmem : 0#64 ∈ shape := (mem_iff_shapeHasZero shape).mpr hsz
      have hzp := zero_mem_listProdNat_eq_zero hmem
      have hres : checkShapeBudget shape elemBytes maxDs = (errOk, 0#64) := by
        unfold checkShapeBudget
        rw [ifT hsz]
      rw [hres]
      have hu : 0 < u64Mod := by decide
      refine ⟨?_, ?_, ?_⟩
      · simp [hzp]
      · simp [hzp]
      · simp [hzp, hu]
    · rename_i hnz
      cases hp : shapeProdOpt 1#64 shape with
      | none => rw [hp] at hok'; cases hok'
      | some elems =>
        rw [hp] at hok'; dsimp only at hok'
        cases hb : checkedMulU64 elems elemBytes with
        | none => rw [hb] at hok'; cases hok'
        | some bytes =>
          rw [hb] at hok'; dsimp only at hok'
          obtain ⟨hprod, _⟩ := shapeProdOpt_eq_some shape 1#64 elems hp
          have h1 : (1#64 : BitVec 64).toNat = 1 := by decide
          rw [h1, Nat.one_mul] at hprod
          obtain ⟨hblt, hbytes⟩ := checkedMulU64_eq_some hb
          split at hok'
          · cases hok'
          · rename_i hmax
            have hres : checkShapeBudget shape elemBytes maxDs = (errOk, elems) := by
              unfold checkShapeBudget
              rw [ifF hnz, hp]; dsimp only
              rw [hb]; dsimp only
              rw [ifF hmax]
            rw [hres]
            have hmax' : bytes.toNat ≤ maxDs.toNat := by omega
            have hpl : listProdNat shape = elems.toNat := hprod
            rw [← hpl] at hbytes hblt
            exact ⟨hpl.symm, by omega, hblt⟩

end NyxCore.Proofs.Storage
