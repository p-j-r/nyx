-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Storage
import NyxBinary.Proofs.StoragePlacedCode
import ProofLib
import ProofLib.SepLogic
import ProofLib.Sep.Interval

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib NyxCore.Specs.Storage NyxBinary NyxBinary.Specs.Storage

section
arm64_proof_prelude

local macro "wp_ite_t" tac:tacticSeq : tactic =>
  `(tactic| (apply SepWP.ite_true; (wp_focus_close wp_norm_lhs); · $tac))
local macro "wp_ite_f" tac:tacticSeq : tactic =>
  `(tactic| (apply SepWP.ite_false; (wp_focus_close wp_norm_lhs); · $tac))

/-! ## Pure `checkShapeBudget` & Arithmetic Helpers -/

private def checkBudgetFromProd (acc : BitVec 64) (rem : List (BitVec 64))
    (elemBytes maxDs : BitVec 64) : BitVec 8 × BitVec 64 :=
  match shapeProdOpt acc rem with
  | none => (errOverflow, 0#64)
  | some elems =>
    match checkedMulU64 elems elemBytes with
    | none => (errOverflow, 0#64)
    | some bytes =>
      if maxDs.toNat < bytes.toNat then (errExceedsBudget, 0#64) else (errOk, elems)

private theorem shapeHasZero_append (xs ys : List (BitVec 64)) :
    shapeHasZero (xs ++ ys) = (shapeHasZero xs || shapeHasZero ys) := by
  induction xs with
  | nil => simp [shapeHasZero]
  | cons x xs ih => simp [shapeHasZero, ih, Bool.or_assoc]

private theorem checkShapeBudget_of_mem_zero {shape : List (BitVec 64)}
    (elemBytes maxDs : BitVec 64) (pfx rest : List (BitVec 64))
    (h : pfx ++ 0#64 :: rest = shape) :
    checkShapeBudget shape elemBytes maxDs = (errOk, 0#64) := by
  have hz : shapeHasZero shape = true := by
    rw [← h, shapeHasZero_append]
    simp [shapeHasZero]
  unfold checkShapeBudget
  simp [hz]

private theorem checkShapeBudget_eq_fromProd {shape : List (BitVec 64)}
    (elemBytes maxDs : BitVec 64) (hnz : shapeHasZero shape = false) :
    checkShapeBudget shape elemBytes maxDs = checkBudgetFromProd 1#64 shape elemBytes maxDs := by
  unfold checkShapeBudget checkBudgetFromProd
  simp [hnz]
  rfl

private theorem checkBudgetFromProd_cons_none {acc d : BitVec 64} {rest : List (BitVec 64)}
    {elemBytes maxDs : BitVec 64} (hmul : checkedMulU64 acc d = none) :
    checkBudgetFromProd acc (d :: rest) elemBytes maxDs = (errOverflow, 0#64) := by
  simp [checkBudgetFromProd, shapeProdOpt, hmul]

private theorem checkBudgetFromProd_cons_some {acc d next : BitVec 64} {rest : List (BitVec 64)}
    {elemBytes maxDs : BitVec 64} (hmul : checkedMulU64 acc d = some next) :
    checkBudgetFromProd acc (d :: rest) elemBytes maxDs =
      checkBudgetFromProd next rest elemBytes maxDs := by
  simp [checkBudgetFromProd, shapeProdOpt, hmul]

private theorem umulh_eq_zero_iff (a b : BitVec 64) :
    BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64) = 0#64 ↔
      a.toNat * b.toNat < u64Mod := by
  have ha : a.toNat < u64Mod := a.isLt
  have hb : b.toNat < u64Mod := b.isLt
  have hprod : a.toNat * b.toNat < 2 ^ 128 := by
    calc a.toNat * b.toNat < 2 ^ 64 * 2 ^ 64 := Nat.mul_lt_mul'' ha hb
      _ = 2 ^ 128 := by decide
  have h128 : (BitVec.setWidth 128 a * BitVec.setWidth 128 b).toNat = a.toNat * b.toNat := by
    simp only [BitVec.toNat_mul, BitVec.toNat_setWidth,
      Nat.mod_eq_of_lt (by omega : a.toNat < 2 ^ 128),
      Nat.mod_eq_of_lt (by omega : b.toNat < 2 ^ 128), Nat.mod_eq_of_lt hprod]
  have hdiv_lt : (a.toNat * b.toNat) / u64Mod < u64Mod := by
    rw [Nat.div_lt_iff_lt_mul (by decide)]; exact hprod
  have htrunc : (BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64)).toNat =
      (a.toNat * b.toNat) / u64Mod := by
    simp only [BitVec.toNat_setWidth, BitVec.toNat_ushiftRight, h128, Nat.shiftRight_eq_div_pow]
    exact Nat.mod_eq_of_lt hdiv_lt
  constructor
  · intro h0
    have ht : (BitVec.setWidth 64 ((BitVec.setWidth 128 a * BitVec.setWidth 128 b) >>> 64)).toNat = 0 := by
      rw [h0]; rfl
    rw [htrunc] at ht
    exact Nat.lt_of_div_eq_zero (by decide) ht
  · intro hlt
    apply BitVec.eq_of_toNat_eq
    rw [htrunc]
    exact Nat.div_eq_of_lt hlt

private theorem checkedMulU64_of_lt {a b : BitVec 64} (hlt : a.toNat * b.toNat < u64Mod) :
    checkedMulU64 a b = some (a * b) := by
  unfold checkedMulU64
  have hmul : BitVec.ofNat 64 (a.toNat * b.toNat) = a * b := by
    apply BitVec.eq_of_toNat_eq
    simp [BitVec.toNat_mul, Nat.mod_eq_of_lt hlt]
  simp [hlt, hmul]

private theorem checkedMulU64_of_ge {a b : BitVec 64} (hge : ¬ a.toNat * b.toNat < u64Mod) :
    checkedMulU64 a b = none := by
  unfold checkedMulU64
  simp [hge]

private theorem setWidth32_zext64_ushiftRight (x : BitVec 32) (k : Nat) :
    BitVec.setWidth 32 (BitVec.setWidth 64 x >>> k) = x >>> k := by
  apply BitVec.eq_of_toNat_eq
  have hx : x.toNat < 2 ^ 32 := x.isLt
  have h64 : x.toNat < 2 ^ 64 := by omega
  have hdiv : x.toNat / 2 ^ k < 2 ^ 32 := Nat.lt_of_le_of_lt (Nat.div_le_self _ _) hx
  simp [BitVec.toNat_setWidth, BitVec.toNat_ushiftRight, Nat.shiftRight_eq_div_pow,
    Nat.mod_eq_of_lt h64, Nat.mod_eq_of_lt hdiv]

private theorem len_mod4_bitvec (len : BitVec 64) (h0 : len ≠ 0#64) (h8 : 8 * len.toNat < u64Mod) :
    (BitVec.setWidth 64
      (BitVec.setWidth 32 (BitVec.setWidth 64 (BitVec.setWidth 32 ((len <<< 3) - 8#64)) >>> 3) + 1#32) &&&
     3#64) = BitVec.ofNat 64 (len.toNat % 4) := by
  rw [setWidth32_zext64_ushiftRight]
  have hpos : 0 < len.toNat := Nat.pos_of_ne_zero fun h => h0 (BitVec.eq_of_toNat_eq h)
  have h8' : 8 * len.toNat < 2 ^ 64 := h8
  let k := len.toNat - 1
  have hk_eq : len.toNat = k + 1 := by omega
  have hshl : (len <<< 3) = BitVec.ofNat 64 (8 * (k + 1)) := by
    apply BitVec.eq_of_toNat_eq
    simp only [BitVec.toNat_shiftLeft, Nat.shiftLeft_eq, BitVec.toNat_ofNat, hk_eq]
    rw [Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)]
    omega
  have hsub : ((len <<< 3) - 8#64) = BitVec.ofNat 64 (8 * k) := by
    rw [hshl, show 8 * (k + 1) = 8 * k + 8 by omega, BitVec.ofNat_add]
    exact BitVec.add_sub_cancel (BitVec.ofNat 64 (8 * k)) 8#64
  rw [hsub]
  apply BitVec.eq_of_toNat_eq
  have hlt64 : 8 * k < 2 ^ 64 := by omega
  have hlt_mod : (k + 1) % 4 < 2 ^ 64 := by omega
  rw [BitVec.toNat_and, show (3#64 : BitVec 64).toNat = 2 ^ 2 - 1 from rfl,
      Nat.and_two_pow_sub_one_eq_mod]
  simp only [BitVec.toNat_setWidth, BitVec.toNat_add, BitVec.toNat_ushiftRight,
      BitVec.toNat_ofNat, Nat.shiftRight_eq_div_pow,
      Nat.mod_eq_of_lt hlt64, Nat.mod_eq_of_lt hlt_mod, hk_eq]
  omega

private theorem add_ofNat_inj_lt {a : BitVec 64} {m n : Nat}
    (hm : m < 2 ^ 64) (hn : n < 2 ^ 64) (h : a + BitVec.ofNat 64 m = a + BitVec.ofNat 64 n) :
    m = n := by
  have hsub : BitVec.ofNat 64 m = BitVec.ofNat 64 n := by bv_omega
  have hto := congrArg BitVec.toNat hsub
  simpa [BitVec.toNat_ofNat, Nat.mod_eq_of_lt hm, Nat.mod_eq_of_lt hn] using hto

/-! ## Spatial `.ro` Slice & `sret` Helpers -/

private theorem memRegion16_to_ok (a : BitVec 64) :
    memRegion a 16 ⊢
      ∃∗ b0 : BitVec 8, ∃∗ w8 : BitVec 64,
        (a ↦₈ b0) ∗ memRegion (a + 1#64) 7 ∗ ((a + 8#64) ↦₆₄ w8) := by
  sep_interval

private theorem memRegion16_to_err (a : BitVec 64) :
    memRegion a 16 ⊢
      ∃∗ b0 : BitVec 8, ∃∗ b1 : BitVec 8,
        (a ↦₈ b0) ∗ ((a + 1#64) ↦₈ b1) ∗ memRegion (a + 2#64) 14 := by
  sep_interval

private theorem pointsToWords64RO_append (a : BitVec 64) (xs ys : List (BitVec 64)) :
    (a ↦₆₄ᵣ* (xs ++ ys)) = ((a ↦₆₄ᵣ* xs) ∗ ((a + BitVec.ofNat 64 (8 * xs.length)) ↦₆₄ᵣ* ys)) := by
  induction xs generalizing a with
  | nil => simp [pointsToWords64RO_nil, emp_sepConj]
  | cons x xs ih =>
    rw [List.cons_append, pointsToWords64RO_cons, ih (a + 8#64), pointsToWords64RO_cons,
        sepConj_assoc]
    have ha : a + 8#64 + BitVec.ofNat 64 (8 * xs.length) =
        a + BitVec.ofNat 64 (8 * (x :: xs).length) := by
      rw [List.length_cons, show 8 * (xs.length + 1) = 8 * xs.length + 8 by omega,
          BitVec.ofNat_add, BitVec.add_assoc, BitVec.add_comm 8#64]
    rw [ha]

private theorem pointsToWords64RO_dup_elem (arrPtr : BitVec 64) {shape : List (BitVec 64)}
    (pfx : List (BitVec 64)) (d : BitVec 64) (rest : List (BitVec 64))
    (h : pfx ++ d :: rest = shape) :
    (arrPtr ↦₆₄ᵣ* shape) =
      (((arrPtr + BitVec.ofNat 64 (8 * pfx.length)) ↦₆₄ᵣ d) ∗ (arrPtr ↦₆₄ᵣ* shape)) := by
  let cur := arrPtr + BitVec.ofNat 64 (8 * pfx.length)
  calc (arrPtr ↦₆₄ᵣ* shape)
      = (arrPtr ↦₆₄ᵣ* (pfx ++ d :: rest)) := by rw [h]
    _ = ((arrPtr ↦₆₄ᵣ* pfx) ∗ ((cur ↦₆₄ᵣ d) ∗ ((cur + 8#64) ↦₆₄ᵣ* rest))) := by
        rw [pointsToWords64RO_append, pointsToWords64RO_cons]
    _ = ((arrPtr ↦₆₄ᵣ* pfx) ∗ (((cur ↦₆₄ᵣ d) ∗ (cur ↦₆₄ᵣ d)) ∗ ((cur + 8#64) ↦₆₄ᵣ* rest))) := by
        rw [pointsTo64RO_dup]
    _ = ((cur ↦₆₄ᵣ d) ∗ ((arrPtr ↦₆₄ᵣ* pfx) ∗ ((cur ↦₆₄ᵣ d) ∗ ((cur + 8#64) ↦₆₄ᵣ* rest)))) := by
        ac_rfl
    _ = ((cur ↦₆₄ᵣ d) ∗ (arrPtr ↦₆₄ᵣ* shape)) := by
        rw [← pointsToWords64RO_cons, ← pointsToWords64RO_append, h]

private theorem pointsToWords64RO_dup_quad (arrPtr : BitVec 64) {shape : List (BitVec 64)}
    (pfx : List (BitVec 64)) (d0 d1 d2 d3 : BitVec 64) (rest : List (BitVec 64))
    (h : pfx ++ d0 :: d1 :: d2 :: d3 :: rest = shape) :
    (arrPtr ↦₆₄ᵣ* shape) =
      (((arrPtr + BitVec.ofNat 64 (8 * pfx.length)) ↦₆₄ᵣ d0) ∗
       ((arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64) ↦₆₄ᵣ d1) ∗
       ((arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 16#64) ↦₆₄ᵣ d2) ∗
       ((arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 24#64) ↦₆₄ᵣ d3) ∗
       (arrPtr ↦₆₄ᵣ* shape)) := by
  have h0 : pfx ++ d0 :: (d1 :: d2 :: d3 :: rest) = shape := h
  have h1 : (pfx ++ [d0]) ++ d1 :: (d2 :: d3 :: rest) = shape := by simpa [List.append_assoc] using h
  have h2 : (pfx ++ [d0, d1]) ++ d2 :: (d3 :: rest) = shape := by simpa [List.append_assoc] using h
  have h3 : (pfx ++ [d0, d1, d2]) ++ d3 :: rest = shape := by simpa [List.append_assoc] using h
  have e0 := pointsToWords64RO_dup_elem arrPtr pfx d0 _ h0
  have e1 := pointsToWords64RO_dup_elem arrPtr (pfx ++ [d0]) d1 _ h1
  have e2 := pointsToWords64RO_dup_elem arrPtr (pfx ++ [d0, d1]) d2 _ h2
  have e3 := pointsToWords64RO_dup_elem arrPtr (pfx ++ [d0, d1, d2]) d3 rest h3
  have ha1 : arrPtr + BitVec.ofNat 64 (8 * (pfx ++ [d0]).length) =
      arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64 := by
    rw [List.length_append, List.length_singleton,
        show 8 * (pfx.length + 1) = 8 * pfx.length + 8 by omega,
        BitVec.ofNat_add, ← BitVec.add_assoc]
  have ha2 : arrPtr + BitVec.ofNat 64 (8 * (pfx ++ [d0, d1]).length) =
      arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 16#64 := by
    rw [List.length_append, List.length_cons, List.length_singleton,
        show 8 * (pfx.length + (1 + 1)) = 8 * pfx.length + 16 by omega,
        BitVec.ofNat_add, ← BitVec.add_assoc]
  have ha3 : arrPtr + BitVec.ofNat 64 (8 * (pfx ++ [d0, d1, d2]).length) =
      arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 24#64 := by
    rw [List.length_append, List.length_cons, List.length_cons, List.length_singleton,
        show 8 * (pfx.length + (1 + 1 + 1)) = 8 * pfx.length + 24 by omega,
        BitVec.ofNat_add, ← BitVec.add_assoc]
  rw [ha1] at e1; rw [ha2] at e2; rw [ha3] at e3
  calc (arrPtr ↦₆₄ᵣ* shape)
      = ((arrPtr + BitVec.ofNat 64 (8 * pfx.length)) ↦₆₄ᵣ d0) ∗ (arrPtr ↦₆₄ᵣ* shape) := e0
    _ = ((arrPtr + BitVec.ofNat 64 (8 * pfx.length)) ↦₆₄ᵣ d0) ∗
          (((arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64) ↦₆₄ᵣ d1) ∗ (arrPtr ↦₆₄ᵣ* shape)) := by
        rw [← e1]
    _ = ((arrPtr + BitVec.ofNat 64 (8 * pfx.length)) ↦₆₄ᵣ d0) ∗
          (((arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64) ↦₆₄ᵣ d1) ∗
           (((arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 16#64) ↦₆₄ᵣ d2) ∗ (arrPtr ↦₆₄ᵣ* shape))) := by
        rw [← e2]
    _ = _ := by rw [← e3]

/-! ## Block 7 Exit & Loop Proofs -/

private theorem block7_ret_zero (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 st : State) (arrPtr elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hpc : st.pc = P.pl7.base + 0xd4#64)
    (hrun : st.status = .Running)
    (hx8 : st.readReg64 .x8 = sretOut)
    (hsp : st.sp = s0.sp)
    (hlr : st.readReg64 .lr = s0.readReg64 .lr)
    (hcs : CalleeSavedPreserved s0 st)
    (hz : checkShapeBudget shape elemBytes maxDs = (errOk, 0#64)) :
    SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
      (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
      (fun sf P_f =>
        (sf.mem ⊨ P_f ∗ R →
          sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
        sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  refine SepWP.weaken_pre
    (sepConj_mono_right (memRegion16_to_ok sretOut)) ?_
  wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
  refine SepWP.exists_elim fun b0 => SepWP.exists_elim fun w8 => ?_
  wp_conv_pre => simp only [sepConj_assoc]
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
  refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm, hsp], ?_⟩
  · rw [hz]
    dsimp only [sretU64ResultAt]
    simp only [beq_self_eq_true, ↓reduceIte]
    exact Satisfies.mono (by sep_interval) hm
  · rw [CalleeSavedPreserved.iff_regs] at hcs ⊢
    simp [wp_norm, arm64_norm, hcs]

private theorem block7_ret_overflow (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 st : State) (arrPtr elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hpc : st.pc = P.pl7.base + 0xe0#64)
    (hrun : st.status = .Running)
    (hx8 : st.readReg64 .x8 = sretOut)
    (hsp : st.sp = s0.sp)
    (hlr : st.readReg64 .lr = s0.readReg64 .lr)
    (hcs : CalleeSavedPreserved s0 st)
    (hov : checkShapeBudget shape elemBytes maxDs = (errOverflow, 0#64)) :
    SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
      (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
      (fun sf P_f =>
        (sf.mem ⊨ P_f ∗ R →
          sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
        sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  refine SepWP.weaken_pre
    (sepConj_mono_right (memRegion16_to_err sretOut)) ?_
  wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
  refine SepWP.exists_elim fun b0 => SepWP.exists_elim fun b1 => ?_
  wp_conv_pre => simp only [sepConj_assoc]
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
  refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm, hsp], ?_⟩
  · rw [hov]
    dsimp only [sretU64ResultAt]
    simp only [show (errOverflow == errOk) = false by decide, Bool.false_eq_true, ↓reduceIte]
    exact Satisfies.mono (by sep_interval) hm
  · rw [CalleeSavedPreserved.iff_regs] at hcs ⊢
    simp [wp_norm, arm64_norm, hcs]

private theorem block7_ret_final (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 st : State) (arrPtr elems elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hpc : st.pc = P.pl7.base + 0x68#64)
    (hrun : st.status = .Running)
    (hx2 : st.readReg64 .x2 = elemBytes)
    (hx3 : st.readReg64 .x3 = maxDs)
    (hx8 : st.readReg64 .x8 = sretOut)
    (hx10 : st.readReg64 .x10 = elems)
    (hsp : st.sp = s0.sp)
    (hlr : st.readReg64 .lr = s0.readReg64 .lr)
    (hcs : CalleeSavedPreserved s0 st)
    (heq : checkShapeBudget shape elemBytes maxDs = checkBudgetFromProd elems [] elemBytes maxDs) :
    SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
      (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
      (fun sf P_f =>
        (sf.mem ⊨ P_f ∗ R →
          sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
        sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  wp_sym_steps 3
  by_cases hov : elems.toNat * elemBytes.toNat < u64Mod
  · have hhi : BitVec.setWidth 64 ((BitVec.setWidth 128 elems * BitVec.setWidth 128 elemBytes) >>> 64) = 0#64 :=
      (umulh_eq_zero_iff elems elemBytes).mpr hov
    have hcond : (0#64 != BitVec.setWidth 64 ((BitVec.setWidth 128 elems * BitVec.setWidth 128 elemBytes) >>> 64)) = false := by
      simp [hhi]
    wp_ite_f simp [hcond]
    wp_sym_steps 3
    have hmul : checkedMulU64 elems elemBytes = some (elems * elemBytes) := checkedMulU64_of_lt hov
    have hbudget : checkShapeBudget shape elemBytes maxDs =
        (if maxDs.toNat < (elems * elemBytes).toNat then (errExceedsBudget, 0#64) else (errOk, elems)) := by
      rw [heq]
      simp [checkBudgetFromProd, shapeProdOpt, hmul]
    have hmul_toNat : (elems * elemBytes).toNat = elems.toNat * elemBytes.toNat := by
      rw [BitVec.toNat_mul, Nat.mod_eq_of_lt hov]
    by_cases hgt : maxDs.toNat < (elems * elemBytes).toNat
    · have hule : (elems * elemBytes).ule maxDs = false := by
        simp [BitVec.ule, hmul_toNat]; omega
      wp_ite_f simp [hule]
      refine SepWP.weaken_pre (sepConj_mono_right (memRegion16_to_err sretOut)) ?_
      wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
      refine SepWP.exists_elim fun b0 => SepWP.exists_elim fun b1 => ?_
      wp_conv_pre => simp only [sepConj_assoc]
      wp_sym_steps
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
      refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm, hsp], ?_⟩
      · rw [hbudget]
        simp only [hgt, ↓reduceIte]
        dsimp only [sretU64ResultAt]
        simp only [show (errExceedsBudget == errOk) = false by decide, Bool.false_eq_true, ↓reduceIte]
        exact Satisfies.mono (by sep_interval) hm
      · rw [CalleeSavedPreserved.iff_regs] at hcs ⊢
        simp [wp_norm, arm64_norm, hcs]
    · have hule : (elems * elemBytes).ule maxDs = true := by
        simp [BitVec.ule, hmul_toNat]; omega
      wp_ite_t simp [hule]
      refine SepWP.weaken_pre (sepConj_mono_right (memRegion16_to_ok sretOut)) ?_
      wp_conv_pre => simp only [sepExists_sepConj_right, sepExists_sepConj_left]
      refine SepWP.exists_elim fun b0 => SepWP.exists_elim fun w8 => ?_
      wp_conv_pre => simp only [sepConj_assoc]
      wp_sym_steps
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
      refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm, hsp], ?_⟩
      · rw [hbudget]
        simp only [hgt, ↓reduceIte]
        dsimp only [sretU64ResultAt]
        simp only [beq_self_eq_true, ↓reduceIte]
        exact Satisfies.mono (by sep_interval) hm
      · rw [CalleeSavedPreserved.iff_regs] at hcs ⊢
        simp [wp_norm, arm64_norm, hcs]
  · have hhi : BitVec.setWidth 64 ((BitVec.setWidth 128 elems * BitVec.setWidth 128 elemBytes) >>> 64) ≠ 0#64 := by
      intro h0
      exact hov ((umulh_eq_zero_iff elems elemBytes).mp h0)
    have hcond : (0#64 != BitVec.setWidth 64 ((BitVec.setWidth 128 elems * BitVec.setWidth 128 elemBytes) >>> 64)) = true := by
      simp [bne, hhi.symm]
    wp_ite_t simp [hcond]
    have hmul : checkedMulU64 elems elemBytes = none := checkedMulU64_of_ge hov
    have hovf : checkShapeBudget shape elemBytes maxDs = (errOverflow, 0#64) := by
      rw [heq]
      simp [checkBudgetFromProd, shapeProdOpt, hmul]
    refine block7_ret_overflow P X s0 _ arrPtr elemBytes maxDs sretOut shape R
      (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
      (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
      (by simp [wp_norm, arm64_norm, hlr])
      (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
      hovf

private theorem block7_loop3 (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 : State) (arrPtr elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hbnd : arrPtr.toNat + shape.length * 8 < u64Mod) :
    ∀ (rem pfx : List (BitVec 64)) (acc : BitVec 64) (st : State),
      rem ≠ [] →
      pfx ++ rem = shape →
      st.pc = P.pl7.base + 0x44#64 →
      st.status = .Running →
      st.readReg64 .x0 = arrPtr + BitVec.ofNat 64 (8 * pfx.length) →
      st.readReg64 .x2 = elemBytes →
      st.readReg64 .x3 = maxDs →
      st.readReg64 .x8 = sretOut →
      st.readReg64 .x9 = BitVec.ofNat 64 (8 * rem.length) →
      st.readReg64 .x10 = acc →
      st.sp = s0.sp →
      st.readReg64 .lr = s0.readReg64 .lr →
      CalleeSavedPreserved s0 st →
      checkShapeBudget shape elemBytes maxDs = checkBudgetFromProd acc rem elemBytes maxDs →
      SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
        (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
        (fun sf P_f =>
          (sf.mem ⊨ P_f ∗ R →
            sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
          sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  intro rem
  induction rem with
  | nil =>
    intro _ _ _ hne; exact absurd rfl hne
  | cons d rest ih =>
    intro pfx acc st _ hsplit hpc hrun hx0 hx2 hx3 hx8 hx9 hx10 hsp hlr hcs hbudget
    have hdup := pointsToWords64RO_dup_elem arrPtr pfx d rest hsplit
    wp_conv_pre => rw [hdup, sepConj_assoc]
    wp_sym_steps 4
    by_cases hov : acc.toNat * d.toNat < u64Mod
    · have hhi : BitVec.setWidth 64 ((BitVec.setWidth 128 acc * BitVec.setWidth 128 d) >>> 64) = 0#64 :=
        (umulh_eq_zero_iff acc d).mpr hov
      have hcond : (0#64 != BitVec.setWidth 64 ((BitVec.setWidth 128 acc * BitVec.setWidth 128 d) >>> 64)) = false := by
        simp [hhi]
      wp_ite_f simp [hcond]
      wp_sym_steps 3
      have hmul : checkedMulU64 acc d = some (acc * d) := checkedMulU64_of_lt hov
      have hbudget' : checkShapeBudget shape elemBytes maxDs =
          checkBudgetFromProd (acc * d) rest elemBytes maxDs := by
        rw [hbudget, checkBudgetFromProd_cons_some hmul]
      have hx9_lt : 8 * (d :: rest).length < 2 ^ 64 := by
        have hlen : pfx.length + (d :: rest).length = shape.length := by
          rw [← hsplit, List.length_append]
        have hb : arrPtr.toNat + shape.length * 8 < 2 ^ 64 := hbnd
        omega
      have hx9_sub : BitVec.ofNat 64 (8 * (d :: rest).length) - 8#64 = BitVec.ofNat 64 (8 * rest.length) := by
        rw [List.length_cons, show 8 * (rest.length + 1) = 8 * rest.length + 8 by omega, BitVec.ofNat_add]
        exact BitVec.add_sub_cancel (BitVec.ofNat 64 (8 * rest.length)) 8#64
      cases rest with
      | nil =>
        wp_ite_f simp
        wp_sym_steps 1
        wp_conv_pre => rw [← sepConj_assoc, ← hdup]
        refine block7_ret_final P X s0 _ arrPtr (acc * d) elemBytes maxDs sretOut shape R
          (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
          (by simp [wp_norm, arm64_norm, hx2]) (by simp [wp_norm, arm64_norm, hx3])
          (by simp [wp_norm, arm64_norm, hx8])
          (by simp [wp_norm, arm64_norm])
          (by simp [wp_norm, arm64_norm, hsp])
          (by simp [wp_norm, arm64_norm, hlr])
          (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
          hbudget'
      | cons d' rest' =>
        have hne_8 : BitVec.ofNat 64 (8 * (d :: d' :: rest').length) ≠ 8#64 := by
          intro heq
          have ht := congrArg BitVec.toNat heq
          rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt hx9_lt] at ht
          simp only [List.length_cons] at ht
          have h8 : (8#64 : BitVec 64).toNat = 8 := rfl
          omega
        wp_ite_t simpa [List.length_cons] using hne_8
        wp_conv_pre => rw [← sepConj_assoc, ← hdup]
        have hx0' : arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64 =
            arrPtr + BitVec.ofNat 64 (8 * (pfx ++ [d]).length) := by
          rw [List.length_append, List.length_singleton,
              show 8 * (pfx.length + 1) = 8 * pfx.length + 8 by omega,
              BitVec.ofNat_add, ← BitVec.add_assoc]
        refine ih (pfx ++ [d]) (acc * d) _ (by simp)
          (by simpa [List.append_assoc] using hsplit)
          (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
          (by simp [wp_norm, arm64_norm, hx0'])
          (by simp [wp_norm, arm64_norm, hx2])
          (by simp [wp_norm, arm64_norm, hx3])
          (by simp [wp_norm, arm64_norm, hx8])
          (by simpa [wp_norm, arm64_norm] using hx9_sub)
          (by simp [wp_norm, arm64_norm, BitVec.mul_comm])
          (by simp [wp_norm, arm64_norm, hsp])
          (by simp [wp_norm, arm64_norm, hlr])
          (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
          hbudget'
    · have hhi : BitVec.setWidth 64 ((BitVec.setWidth 128 acc * BitVec.setWidth 128 d) >>> 64) ≠ 0#64 := by
        intro h0
        exact hov ((umulh_eq_zero_iff acc d).mp h0)
      have hcond : (0#64 != BitVec.setWidth 64 ((BitVec.setWidth 128 acc * BitVec.setWidth 128 d) >>> 64)) = true := by
        simp [bne, hhi.symm]
      wp_ite_t simp [hcond]
      wp_conv_pre => rw [← sepConj_assoc, ← hdup]
      have hmul : checkedMulU64 acc d = none := checkedMulU64_of_ge hov
      have hovf : checkShapeBudget shape elemBytes maxDs = (errOverflow, 0#64) := by
        rw [hbudget, checkBudgetFromProd_cons_none hmul]
      refine block7_ret_overflow P X s0 _ arrPtr elemBytes maxDs sretOut shape R
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
        (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
        (by simp [wp_norm, arm64_norm, hlr])
        (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
        hovf

private theorem block7_loop2 (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 : State) (arrPtr elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hbnd : arrPtr.toNat + shape.length * 8 < u64Mod)
    (pfx rem : List (BitVec 64)) (st : State)
    (hsplit : pfx ++ rem = shape)
    (hmod : rem.length % 4 = 0)
    (hpos : 0 < rem.length)
    (hpfx_nz : shapeHasZero pfx = false)
    (hpc : st.pc = P.pl7.base + 0xa4#64)
    (hrun : st.status = .Running)
    (hx0 : st.readReg64 .x0 = arrPtr)
    (hx2 : st.readReg64 .x2 = elemBytes)
    (hx3 : st.readReg64 .x3 = maxDs)
    (hx8 : st.readReg64 .x8 = sretOut)
    (hx9 : st.readReg64 .x9 = BitVec.ofNat 64 (8 * shape.length))
    (hx10 : st.readReg64 .x10 = arrPtr + BitVec.ofNat 64 (8 * pfx.length))
    (hx11 : st.readReg64 .x11 = arrPtr + BitVec.ofNat 64 (8 * shape.length))
    (hsp : st.sp = s0.sp)
    (hlr : st.readReg64 .lr = s0.readReg64 .lr)
    (hcs : CalleeSavedPreserved s0 st) :
    SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
      (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
      (fun sf P_f =>
        (sf.mem ⊨ P_f ∗ R →
          sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
        sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  match rem with
  | [] => exact absurd hpos (by simp)
  | [_] => simp at hmod
  | [_, _] => simp at hmod
  | [_, _, _] => simp at hmod
  | d0 :: d1 :: d2 :: d3 :: rest =>
    have hdup := pointsToWords64RO_dup_quad arrPtr pfx d0 d1 d2 d3 rest hsplit
    have hdup' : (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16) =
        ((arrPtr + BitVec.ofNat 64 (8 * pfx.length)) ↦₆₄ᵣ d0 ∗
         (arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64) ↦₆₄ᵣ d1 ∗
         (arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 16#64) ↦₆₄ᵣ d2 ∗
         (arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 24#64) ↦₆₄ᵣ d3 ∗
         arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16) := by
      have hc := congrArg (· ∗ memRegion sretOut 16) hdup
      simpa only [sepConj_assoc] using hc
    wp_conv_pre => rw [hdup']
    wp_sym_steps 2
    by_cases h0 : d0 = 0#64
    · subst h0
      wp_ite_t decide
      wp_conv_pre => rw [← hdup']
      refine block7_ret_zero P X s0 _ arrPtr elemBytes maxDs sretOut shape R
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
        (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
        (by simp [wp_norm, arm64_norm, hlr])
        (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
        (checkShapeBudget_of_mem_zero elemBytes maxDs pfx _ hsplit)
    · wp_ite_f simp [h0]
      wp_sym_steps 2
      by_cases h1 : d1 = 0#64
      · subst h1
        wp_ite_t decide
        wp_conv_pre => rw [← hdup']
        refine block7_ret_zero P X s0 _ arrPtr elemBytes maxDs sretOut shape R
          (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
          (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
          (by simp [wp_norm, arm64_norm, hlr])
          (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
          (checkShapeBudget_of_mem_zero elemBytes maxDs (pfx ++ [d0]) _ (by simpa [List.append_assoc] using hsplit))
      · wp_ite_f simp [h1]
        wp_sym_steps 2
        by_cases h2 : d2 = 0#64
        · subst h2
          wp_ite_t decide
          wp_conv_pre => rw [← hdup']
          refine block7_ret_zero P X s0 _ arrPtr elemBytes maxDs sretOut shape R
            (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
            (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
            (by simp [wp_norm, arm64_norm, hlr])
            (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
            (checkShapeBudget_of_mem_zero elemBytes maxDs (pfx ++ [d0, d1]) _ (by simpa [List.append_assoc] using hsplit))
        · wp_ite_f simp [h2]
          wp_sym_steps 2
          by_cases h3 : d3 = 0#64
          · subst h3
            wp_ite_t decide
            wp_conv_pre => rw [← hdup']
            refine block7_ret_zero P X s0 _ arrPtr elemBytes maxDs sretOut shape R
              (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
              (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
              (by simp [wp_norm, arm64_norm, hlr])
              (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
              (checkShapeBudget_of_mem_zero elemBytes maxDs (pfx ++ [d0, d1, d2]) _ (by simpa [List.append_assoc] using hsplit))
          · wp_ite_f simp [h3]
            wp_sym_steps 3
            have hpfx4_nz : shapeHasZero (pfx ++ [d0, d1, d2, d3]) = false := by
              rw [shapeHasZero_append]
              simp [hpfx_nz, shapeHasZero, h0, h1, h2, h3]
            have hnext_addr : arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 32#64 =
                arrPtr + BitVec.ofNat 64 (8 * (pfx ++ [d0, d1, d2, d3]).length) := by
              rw [List.length_append, List.length_cons, List.length_cons, List.length_cons, List.length_singleton,
                  show 8 * (pfx.length + (1 + 1 + 1 + 1)) = 8 * pfx.length + 32 by omega,
                  BitVec.ofNat_add, ← BitVec.add_assoc]
            cases rest with
            | nil =>
              have hlen_eq : (pfx ++ [d0, d1, d2, d3]).length = shape.length := by
                have := congrArg List.length hsplit
                simpa [List.length_append] using this
              have heq_end : arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 32#64 =
                  arrPtr + BitVec.ofNat 64 (8 * shape.length) := by
                rw [hnext_addr, hlen_eq]
              wp_ite_f simp [heq_end]
              wp_sym_steps 2
              wp_conv_pre => rw [← hdup']
              have hshape_nz : shapeHasZero shape = false := by
                have hs : pfx ++ [d0, d1, d2, d3] = shape := by simpa using hsplit
                rw [← hs]
                exact hpfx4_nz
              have hshape_ne : shape ≠ [] := by
                intro hz; rw [hz] at hsplit; simp at hsplit
              refine block7_loop3 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd
                shape [] 1#64 _ hshape_ne (by simp)
                (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
                (by simp [wp_norm, arm64_norm, hx0]) (by simp [wp_norm, arm64_norm, hx2])
                (by simp [wp_norm, arm64_norm, hx3]) (by simp [wp_norm, arm64_norm, hx8])
                (by simp [wp_norm, arm64_norm, hx9]) (by simp [wp_norm, arm64_norm])
                (by simp [wp_norm, arm64_norm, hsp]) (by simp [wp_norm, arm64_norm, hlr])
                (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
                (checkShapeBudget_eq_fromProd elemBytes maxDs hshape_nz)
            | cons d4 rest' =>
              have hlen_shape : pfx.length + (rest'.length + 5) = shape.length := by
                have hlen := congrArg List.length hsplit
                simp only [List.length_append, List.length_cons] at hlen
                omega
              have hbnd' : arrPtr.toNat + shape.length * 8 < 2 ^ 64 := hbnd
              have hlen_lt : (pfx ++ [d0, d1, d2, d3]).length < shape.length := by
                simp only [List.length_append, List.length_cons, List.length_nil]
                omega
              have hne_end : arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 32#64 ≠
                  arrPtr + BitVec.ofNat 64 (8 * shape.length) := by
                rw [hnext_addr]
                intro heq
                have h1lt : 8 * (pfx ++ [d0, d1, d2, d3]).length < 2 ^ 64 := by omega
                have h2lt : 8 * shape.length < 2 ^ 64 := by omega
                have := add_ofNat_inj_lt h1lt h2lt heq
                omega
              wp_ite_t simp [hne_end]
              wp_conv_pre => rw [← hdup']
              refine block7_loop2 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd
                (pfx ++ [d0, d1, d2, d3]) (d4 :: rest') _
                (by simpa [List.append_assoc] using hsplit)
                (by simp only [List.length_cons] at hmod ⊢; omega)
                (by simp)
                hpfx4_nz
                (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
                (by simp [wp_norm, arm64_norm, hx0]) (by simp [wp_norm, arm64_norm, hx2])
                (by simp [wp_norm, arm64_norm, hx3]) (by simp [wp_norm, arm64_norm, hx8])
                (by simp [wp_norm, arm64_norm, hx9])
                (by simp [wp_norm, arm64_norm, hnext_addr])
                (by simp [wp_norm, arm64_norm, hx11])
                (by simp [wp_norm, arm64_norm, hsp]) (by simp [wp_norm, arm64_norm, hlr])
                (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
termination_by rem.length

private theorem block7_at_0x38 (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 : State) (arrPtr elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hbnd : arrPtr.toNat + shape.length * 8 < u64Mod)
    (hpos : 0 < shape.length)
    (pfx rem : List (BitVec 64)) (st : State)
    (hsplit : pfx ++ rem = shape)
    (hpfx_lt : pfx.length < 4)
    (hmod : rem.length % 4 = 0)
    (hpfx_nz : shapeHasZero pfx = false)
    (hpc : st.pc = P.pl7.base + 0x38#64)
    (hrun : st.status = .Running)
    (hx0 : st.readReg64 .x0 = arrPtr)
    (hx2 : st.readReg64 .x2 = elemBytes)
    (hx3 : st.readReg64 .x3 = maxDs)
    (hx8 : st.readReg64 .x8 = sretOut)
    (hx9 : st.readReg64 .x9 = BitVec.ofNat 64 (8 * shape.length))
    (hx10 : st.readReg64 .x10 = arrPtr + BitVec.ofNat 64 (8 * pfx.length))
    (hx11 : st.readReg64 .x11 = BitVec.ofNat 64 (8 * (shape.length - 1)))
    (hsp : st.sp = s0.sp)
    (hlr : st.readReg64 .lr = s0.readReg64 .lr)
    (hcs : CalleeSavedPreserved s0 st) :
    SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
      (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
      (fun sf P_f =>
        (sf.mem ⊨ P_f ∗ R →
          sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
        sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  wp_sym_steps 2
  have hbnd' : arrPtr.toNat + shape.length * 8 < 2 ^ 64 := hbnd
  have hx11_toNat : (BitVec.ofNat 64 (8 * (shape.length - 1))).toNat = 8 * (shape.length - 1) := by
    rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt (by omega)]
  by_cases hge4 : 4 ≤ shape.length
  · have hule : (24#64 : BitVec 64).ule (BitVec.ofNat 64 (8 * (shape.length - 1))) = true := by
      simp [BitVec.ule, hx11_toNat]
      omega
    wp_ite_t simp [hule]
    wp_sym_steps 1
    have hrem_pos : 0 < rem.length := by
      have hlen : pfx.length + rem.length = shape.length := by
        rw [← hsplit, List.length_append]
      omega
    refine block7_loop2 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd
      pfx rem _ hsplit hmod hrem_pos hpfx_nz
      (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
      (by simp [wp_norm, arm64_norm, hx0]) (by simp [wp_norm, arm64_norm, hx2])
      (by simp [wp_norm, arm64_norm, hx3]) (by simp [wp_norm, arm64_norm, hx8])
      (by simp [wp_norm, arm64_norm, hx9]) (by simp [wp_norm, arm64_norm, hx10])
      (by simp [wp_norm, arm64_norm])
      (by simp [wp_norm, arm64_norm, hsp]) (by simp [wp_norm, arm64_norm, hlr])
      (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
  · have hule : (24#64 : BitVec 64).ule (BitVec.ofNat 64 (8 * (shape.length - 1))) = false := by
      simp [BitVec.ule, hx11_toNat]
      omega
    wp_ite_f simp [hule]
    wp_sym_steps 1
    have hrem_nil : rem = [] := by
      have hlen : pfx.length + rem.length = shape.length := by
        rw [← hsplit, List.length_append]
      apply List.eq_nil_of_length_eq_zero
      omega
    have hshape_nz : shapeHasZero shape = false := by
      rw [← hsplit, hrem_nil, List.append_nil]
      exact hpfx_nz
    have hshape_ne : shape ≠ [] := by
      intro hz; rw [hz] at hpos; simp at hpos
    refine block7_loop3 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd
      shape [] 1#64 _ hshape_ne (by simp)
      (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
      (by simp [wp_norm, arm64_norm, hx0]) (by simp [wp_norm, arm64_norm, hx2])
      (by simp [wp_norm, arm64_norm, hx3]) (by simp [wp_norm, arm64_norm, hx8])
      (by simp [wp_norm, arm64_norm, hx9]) (by simp [wp_norm, arm64_norm])
      (by simp [wp_norm, arm64_norm, hsp]) (by simp [wp_norm, arm64_norm, hlr])
      (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
      (checkShapeBudget_eq_fromProd elemBytes maxDs hshape_nz)

private theorem block7_loop1 (P : NyxStoragePlaced)
    (X : String → Option (State → State))
    (s0 : State) (arrPtr elemBytes maxDs sretOut : BitVec 64)
    (shape : List (BitVec 64)) (R : SepProp)
    (hbnd : arrPtr.toNat + shape.length * 8 < u64Mod)
    (hpos : 0 < shape.length) :
    ∀ (rem1 pfx tail : List (BitVec 64)) (st : State),
      rem1 ≠ [] →
      pfx ++ rem1 ++ tail = shape →
      pfx.length + rem1.length < 4 →
      tail.length % 4 = 0 →
      shapeHasZero pfx = false →
      st.pc = P.pl7.base + 0x28#64 →
      st.status = .Running →
      st.readReg64 .x0 = arrPtr →
      st.readReg64 .x2 = elemBytes →
      st.readReg64 .x3 = maxDs →
      st.readReg64 .x8 = sretOut →
      st.readReg64 .x9 = BitVec.ofNat 64 (8 * shape.length) →
      st.readReg64 .x10 = arrPtr + BitVec.ofNat 64 (8 * pfx.length) →
      st.readReg64 .x11 = BitVec.ofNat 64 (8 * (shape.length - 1)) →
      st.readReg64 .x12 = BitVec.ofNat 64 (8 * rem1.length) →
      st.sp = s0.sp →
      st.readReg64 .lr = s0.readReg64 .lr →
      CalleeSavedPreserved s0 st →
      SepWP ((nyxStgProg7 P).rebase P.pl7.base X) (s0.readReg64 Reg.lr) st
        (arrPtr ↦₆₄ᵣ* shape ∗ memRegion sretOut 16)
        (fun sf P_f =>
          (sf.mem ⊨ P_f ∗ R →
            sf.mem ⊨ (arrPtr ↦₆₄ᵣ* shape ∗ sretU64ResultAt sretOut (checkShapeBudget shape elemBytes maxDs)) ∗ R) ∧
          sf.sp = s0.sp ∧ CalleeSavedPreserved s0 sf) := by
  intro rem1
  induction rem1 with
  | nil =>
    intro _ _ _ hne; exact absurd rfl hne
  | cons d ds ih =>
    intro pfx tail st _ hsplit hlt4 htail hpfx_nz hpc hrun hx0 hx2 hx3 hx8 hx9 hx10 hx11 hx12 hsp hlr hcs
    have hsplit' : pfx ++ d :: (ds ++ tail) = shape := by
      simpa [List.append_assoc] using hsplit
    have hdup := pointsToWords64RO_dup_elem arrPtr pfx d (ds ++ tail) hsplit'
    wp_conv_pre => rw [hdup, sepConj_assoc]
    wp_sym_steps 2
    by_cases hd0 : d = 0#64
    · subst hd0
      wp_ite_t decide
      wp_conv_pre => rw [← sepConj_assoc, ← hdup]
      refine block7_ret_zero P X s0 _ arrPtr elemBytes maxDs sretOut shape R
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
        (by simp [wp_norm, arm64_norm, hx8]) (by simp [wp_norm, arm64_norm, hsp])
        (by simp [wp_norm, arm64_norm, hlr])
        (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
        (checkShapeBudget_of_mem_zero elemBytes maxDs pfx (ds ++ tail) hsplit')
    · wp_ite_f simp [hd0]
      wp_sym_steps 2
      have hpfx1_nz : shapeHasZero (pfx ++ [d]) = false := by
        rw [shapeHasZero_append]; simp [hpfx_nz, shapeHasZero, hd0]
      have hx10' : arrPtr + BitVec.ofNat 64 (8 * pfx.length) + 8#64 =
          arrPtr + BitVec.ofNat 64 (8 * (pfx ++ [d]).length) := by
        rw [List.length_append, List.length_singleton,
            show 8 * (pfx.length + 1) = 8 * pfx.length + 8 by omega,
            BitVec.ofNat_add, ← BitVec.add_assoc]
      have hx12_sub : BitVec.ofNat 64 (8 * (d :: ds).length) - 8#64 = BitVec.ofNat 64 (8 * ds.length) := by
        rw [List.length_cons, show 8 * (ds.length + 1) = 8 * ds.length + 8 by omega, BitVec.ofNat_add]
        exact BitVec.add_sub_cancel (BitVec.ofNat 64 (8 * ds.length)) 8#64
      cases ds with
      | nil =>
        wp_ite_f simp
        wp_conv_pre => rw [← sepConj_assoc, ← hdup]
        refine block7_at_0x38 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd hpos
          (pfx ++ [d]) tail _
          (by simpa [List.append_assoc] using hsplit)
          (by simp only [List.length_append, List.length_singleton]; simp only [List.length_cons, List.length_nil] at hlt4; omega)
          htail hpfx1_nz
          (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
          (by simp [wp_norm, arm64_norm, hx0]) (by simp [wp_norm, arm64_norm, hx2])
          (by simp [wp_norm, arm64_norm, hx3]) (by simp [wp_norm, arm64_norm, hx8])
          (by simp [wp_norm, arm64_norm, hx9])
          (by simp [wp_norm, arm64_norm, hx10'])
          (by simp [wp_norm, arm64_norm, hx11])
          (by simp [wp_norm, arm64_norm, hsp]) (by simp [wp_norm, arm64_norm, hlr])
          (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])
      | cons d' ds' =>
        have hx12_nz : BitVec.ofNat 64 (8 * (d :: d' :: ds').length) ≠ 8#64 := by
          intro heq
          have ht := congrArg BitVec.toNat heq
          have h1 : 8 * (d :: d' :: ds').length < 2 ^ 64 := by
            simp only [List.length_cons] at hlt4 ⊢; omega
          rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt h1] at ht
          simp only [List.length_cons] at ht
          have h8 : (8#64 : BitVec 64).toNat = 8 := rfl
          omega
        wp_ite_t simpa [List.length_cons] using hx12_nz
        wp_conv_pre => rw [← sepConj_assoc, ← hdup]
        refine ih (pfx ++ [d]) tail _ (by simp)
          (by simpa [List.append_assoc] using hsplit)
          (by simp only [List.length_append, List.length_cons, List.length_nil] at hlt4 ⊢; omega)
          htail hpfx1_nz
          (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
          (by simp [wp_norm, arm64_norm, hx0]) (by simp [wp_norm, arm64_norm, hx2])
          (by simp [wp_norm, arm64_norm, hx3]) (by simp [wp_norm, arm64_norm, hx8])
          (by simp [wp_norm, arm64_norm, hx9])
          (by simp [wp_norm, arm64_norm, hx10'])
          (by simp [wp_norm, arm64_norm, hx11])
          (by simpa [wp_norm, arm64_norm] using hx12_sub)
          (by simp [wp_norm, arm64_norm, hsp]) (by simp [wp_norm, arm64_norm, hlr])
          (by rw [CalleeSavedPreserved.iff_regs] at hcs ⊢; simp [wp_norm, arm64_norm, hcs])

/-- Block-level `subroutine_ok` for Block 7 (`nyx_storage::budget_core::check_shape_budget_core`),
    parameterized by `X` for `subroutine_ok_of_block` / `wp_call`. -/
theorem checkShapeBudgetCore_block_ok (P : NyxStoragePlaced)
    (X : String → Option (State → State) := fun _ => none) :
    subroutine_ok (nyxFvStorageLib.blockProgram P.mpl 7 X) P.pl7.base
      (nyxFvStorageLib.withCodeLoaded P.mpl checkShapeBudgetCoreSpec) := by
  rw [← nyxStgProg7_rebase P X]
  dsimp only [MultiPlacedLib.withCodeLoaded, checkShapeBudgetCoreSpec]
  wp_entry "nyx_storage::budget_core::check_shape_budget_core" args s0
  rcases args with ⟨arrPtr, len, elemBytes, maxDs, sretOut, shape⟩
  dsimp only at h_1 h_2 h_3 h_4 h_5 h_6 h_7 ⊢
  have hpc0 : s0.pc = P.pl7.base + 0#64 := by simp [hpc]
  wp_sym_steps 1
  by_cases hlen0 : len = 0#64
  · wp_ite_t simp [hlen0]
    wp_sym_steps 1
    have hshape_nil : shape = [] := by
      apply List.eq_nil_of_length_eq_zero
      rw [← h_2, hlen0]
      rfl
    refine block7_ret_final P X s0 _ arrPtr 1#64 elemBytes maxDs sretOut shape R
      (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
      (by simp [wp_norm, arm64_norm, h_6]) (by simp [wp_norm, arm64_norm, h_7])
      (by simp [wp_norm, arm64_norm, h_1]) (by simp [wp_norm, arm64_norm])
      (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm])
      (by simp [CalleeSavedPreserved.iff_regs, wp_norm, arm64_norm])
      (by subst hshape_nil; exact checkShapeBudget_eq_fromProd elemBytes maxDs (by simp [shapeHasZero]))
  · wp_ite_f simp [hlen0]
    have hpos : 0 < shape.length := by
      rw [← h_2]
      exact Nat.pos_of_ne_zero fun h0 => hlen0 (BitVec.eq_of_toNat_eq h0)
    have hbnd : arrPtr.toNat + shape.length * 8 < u64Mod := h_3 hpos
    have hbnd' : arrPtr.toNat + shape.length * 8 < 2 ^ 64 := hbnd
    wp_sym_steps 7
    have h8lt : 8 * len.toNat < u64Mod := by
      have : 8 * len.toNat < 2 ^ 64 := by omega
      exact this
    have hmod4 := len_mod4_bitvec len hlen0 h8lt
    have hx9_eq : len <<< 3 = BitVec.ofNat 64 (8 * shape.length) := by
      apply BitVec.eq_of_toNat_eq
      simp only [BitVec.toNat_shiftLeft, Nat.shiftLeft_eq, BitVec.toNat_ofNat, h_2]
      rw [Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)]
      omega
    have hx11_eq : (len <<< 3) - 8#64 = BitVec.ofNat 64 (8 * (shape.length - 1)) := by
      rw [hx9_eq, show 8 * shape.length = 8 * (shape.length - 1) + 8 by omega, BitVec.ofNat_add]
      exact BitVec.add_sub_cancel (BitVec.ofNat 64 (8 * (shape.length - 1))) 8#64
    by_cases hm4 : shape.length % 4 = 0
    · have hm4_bv : BitVec.ofNat 64 (len.toNat % 4) = 0#64 := by
        rw [h_2, hm4]
      have hcond : (BitVec.setWidth 64
          (BitVec.setWidth 32 (BitVec.setWidth 64 (BitVec.setWidth 32 ((len <<< 3) - 8#64)) >>> 3) + 1#32) &&&
          3#64 == 0#64) = true := by
        rw [hmod4, hm4_bv]; rfl
      wp_ite_t simpa using hcond
      refine block7_at_0x38 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd hpos
        [] shape _ (by simp) (by decide) hm4 (by simp [shapeHasZero])
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
        (by simp [wp_norm, arm64_norm, h_4]) (by simp [wp_norm, arm64_norm, h_6])
        (by simp [wp_norm, arm64_norm, h_7]) (by simp [wp_norm, arm64_norm, h_1])
        (by simp [wp_norm, arm64_norm, hx9_eq]) (by simp [wp_norm, arm64_norm])
        (by simp [wp_norm, arm64_norm, hx11_eq])
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm])
        (by simp [CalleeSavedPreserved.iff_regs, wp_norm, arm64_norm])
    · have hm4_bv : BitVec.ofNat 64 (len.toNat % 4) ≠ 0#64 := by
        intro hz
        have ht := congrArg BitVec.toNat hz
        rw [BitVec.toNat_ofNat, BitVec.toNat_zero, Nat.mod_eq_of_lt (by omega)] at ht
        exact hm4 (by omega)
      have hcond : (BitVec.setWidth 64
          (BitVec.setWidth 32 (BitVec.setWidth 64 (BitVec.setWidth 32 ((len <<< 3) - 8#64)) >>> 3) + 1#32) &&&
          3#64 == 0#64) = false := by
        rw [hmod4]; simp [hm4_bv]
      wp_ite_f simpa using hcond
      wp_sym_steps 2
      let r := shape.length % 4
      let rem1 := shape.take r
      let tail := shape.drop r
      have hr_pos : 0 < r := Nat.pos_of_ne_zero hm4
      have hr_lt : r < 4 := Nat.mod_lt _ (by decide)
      have hr_le : r ≤ shape.length := Nat.mod_le _ _
      have hrem1_len : rem1.length = r := List.length_take_of_le hr_le
      have hrem1_ne : rem1 ≠ [] := by
        intro hz; rw [hz] at hrem1_len; simp at hrem1_len; omega
      have htail_mod : tail.length % 4 = 0 := by
        simp only [tail, List.length_drop, r]
        omega
      have hx12_eq : BitVec.ofNat 64 (shape.length % 4) <<< 3 = BitVec.ofNat 64 (8 * rem1.length) := by
        rw [hrem1_len]
        apply BitVec.eq_of_toNat_eq
        simp only [BitVec.toNat_shiftLeft, Nat.shiftLeft_eq, BitVec.toNat_ofNat]
        have hr_lt64 : r < 2 ^ 64 := by omega
        have h8r_lt64 : 8 * r < 2 ^ 64 := by omega
        rw [Nat.mod_eq_of_lt hr_lt64, Nat.mod_eq_of_lt (by omega : r * 2 ^ 3 < 2 ^ 64), Nat.mod_eq_of_lt h8r_lt64]
        omega
      refine block7_loop1 P X s0 arrPtr elemBytes maxDs sretOut shape R hbnd hpos
        rem1 [] tail _ hrem1_ne (by simp [rem1, tail]) (by simp [hrem1_len, hr_lt]) htail_mod
        (by simp [shapeHasZero])
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun])
        (by simp [wp_norm, arm64_norm, h_4]) (by simp [wp_norm, arm64_norm, h_6])
        (by simp [wp_norm, arm64_norm, h_7]) (by simp [wp_norm, arm64_norm, h_1])
        (by simp [wp_norm, arm64_norm, hx9_eq]) (by simp [wp_norm, arm64_norm])
        (by simp [wp_norm, arm64_norm, hx11_eq])
        (by simp [wp_norm, arm64_norm, hx12_eq])
        (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm])
        (by simp [CalleeSavedPreserved.iff_regs, wp_norm, arm64_norm])

/-- Layout-generic `CheckShapeBudgetCoreStmt` for Block 7
    (`nyx_storage::budget_core::check_shape_budget_core`). -/
theorem checkShapeBudgetCore_ok : CheckShapeBudgetCoreStmt := by
  intro mpl hmpl
  have h := checkShapeBudgetCore_block_ok ⟨mpl, hmpl⟩
  unfold NyxStoragePlaced.pl7 at h
  exact h

/-- Layout-generic `CheckShapeBudgetStmt` for Block 2 (`nyx_fv_check_shape_budget`). -/
theorem checkShapeBudget_subroutineOk : CheckShapeBudgetStmt := by
  refine nyxStgMultiSubroutineOk_of_withCL "nyx_fv_check_shape_budget" 2 (off := 0)
    (fun P X => nyxStgProg2_rebase P X) (fun _ => checkShapeBudgetSpec) (hok := fun P => ?_)
  dsimp only [MultiPlacedLib.withCodeLoaded, checkShapeBudgetSpec]
  wp_entry "nyx_fv_check_shape_budget" args s0
  rcases args with ⟨arrPtr, len, elemBytes, maxDs, out, sp, shape, oldOut⟩
  dsimp only at h_1 h_2 h_3 h_4 h_5 h_6 h_7 ⊢
  subst sp
  have hpc0 : s0.pc = P.pl2.base + 0#64 := by simp [hpc]
  refine SepWP.weaken_pre (P' :=
    (arrPtr ↦₆₄ᵣ* shape) ∗
      memRegion (s0.sp - 48#64) 16 ∗
      (s0.sp - 32#64) ↦₆₄ v_stk_2 ∗
      (s0.sp - 24#64) ↦₆₄ v_stk_3 ∗
      (s0.sp - 16#64) ↦₆₄ v_stk_4 ∗
      (s0.sp - 8#64) ↦₆₄ v_stk_5 ∗
      (out ↦₆₄ oldOut)) (by sep_interval) ?_
  apply Arm64.Obj.MultiPlacedLib.seq_codeLoaded (mid := P.pl2.base + 36#64) ‹_›
  wp_sym_steps 9
  apply SepWP.done
  · simp
  · simp [hrun]
  intro hcl_call
  have hcall_blk := Arm64.Obj.MultiPlacedLib.subroutine_ok_of_block
    (P := (nyxStgProg2 P).rebase P.pl2.base) (j := 7) (by decide)
    (checkShapeBudgetCore_block_ok P)
    (by intro pc; simp only [nyxStgProg2, Arm64.Obj.PlacedLib.externAt?_program_rebase_none])
    (by simp [nyxStgProg2, Arm64.Obj.PlacedLib.program, Arm64.Program.rebase])
  let cselPtr := if (len == 0#64) = true then 8#64 else arrPtr
  have harr_eq : (arrPtr ↦₆₄ᵣ* shape) = (cselPtr ↦₆₄ᵣ* shape) := by
    by_cases hlen : (len == 0#64) = true
    · have h0 : len = 0#64 := eq_of_beq hlen
      have hnil : shape = [] := List.length_eq_zero_iff.mp (by rw [← h_2, h0]; rfl)
      subst hnil
      simp only [pointsToWords64RO_nil]
    · simp only [cselPtr, hlen, Bool.false_eq_true, ↓reduceIte]
  have hgc1 : len.toNat = shape.length := h_2
  have hgc2 : 0 < shape.length → cselPtr.toNat + shape.length * 8 < u64Mod := by
    intro hpos
    have hnz : (len == 0#64) = false := by
      rw [Bool.eq_false_iff]; intro heq
      have h0 : len = 0#64 := eq_of_beq heq
      have hlen0 : len.toNat = 0 := by rw [h0]; rfl
      omega
    simpa [cselPtr, hnz] using h_3 hpos
  wp_conv_pre => rw [harr_eq]
  wp_call hcall_blk (cselPtr, len, elemBytes, maxDs, s0.sp - 48#64, shape)
  wp_conv_pre => rw [← harr_eq]
  have hsp_sf_al : sf.spAligned = true := by
    simp only [State.spAligned, hsp_sf, beq_iff_eq] at hsp_align ⊢
    bv_bits
  by_cases hok : (checkShapeBudget shape elemBytes maxDs).1 = errOk
  · wp_conv_pre =>
      dsimp only [sretU64ResultAt]
      simp only [hok, beq_self_eq_true, ↓reduceIte, sepConj_assoc]
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun_sf]) ?_
    refine ⟨fun hm_f => ?_, by simp [wp_norm, arm64_norm], ?_⟩
    · simp only [hok, beq_self_eq_true, ↓reduceIte]
      rw [sepConj_assoc, satisfies_pure_sepConj]
      refine ⟨by simp [wp_norm, arm64_norm], ?_⟩
      simp only [State.mem_setMem, sepConj_assoc]
      have hm_f' := by simpa [wp_norm, arm64_norm] using hm_f
      refine Satisfies.mono (sepConj_mono_right ?_) hm_f'
      sep_interval
    · rw [CalleeSavedPreserved.iff_regs]
      refine ⟨by simp [wp_norm, arm64_norm],
        by simpa [wp_norm, arm64_norm] using h_9,
        by simpa [wp_norm, arm64_norm] using h_10,
        by simpa [wp_norm, arm64_norm] using h_11,
        by simpa [wp_norm, arm64_norm] using h_12,
        by simpa [wp_norm, arm64_norm] using h_13,
        by simpa [wp_norm, arm64_norm] using h_14,
        by simpa [wp_norm, arm64_norm] using h_15,
        by simpa [wp_norm, arm64_norm] using h_16,
        by simpa [wp_norm, arm64_norm] using h_17,
        by simp [wp_norm, arm64_norm],
        by simpa [calleeSavedVRegs, wp_norm, arm64_norm] using hvregs⟩
  · have hbeq : ((checkShapeBudget shape elemBytes maxDs).1 == errOk) = false := beq_false_of_ne hok
    wp_conv_pre =>
      dsimp only [sretU64ResultAt]
      simp only [hbeq, Bool.false_eq_true, ↓reduceIte, sepConj_assoc]
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun_sf]) ?_
    refine ⟨fun hm_f => ?_, by simp [wp_norm, arm64_norm], ?_⟩
    · simp only [hbeq, Bool.false_eq_true, ↓reduceIte]
      rw [sepConj_assoc, satisfies_pure_sepConj]
      refine ⟨by simp [wp_norm, arm64_norm], ?_⟩
      simp only [State.mem_setPC, State.mem_writeReg64, sepConj_assoc]
      have hm_f' := by simpa [wp_norm, arm64_norm] using hm_f
      refine Satisfies.mono (sepConj_mono_right ?_) hm_f'
      sep_interval
    · rw [CalleeSavedPreserved.iff_regs]
      refine ⟨by simp [wp_norm, arm64_norm],
        by simpa [wp_norm, arm64_norm] using h_9,
        by simpa [wp_norm, arm64_norm] using h_10,
        by simpa [wp_norm, arm64_norm] using h_11,
        by simpa [wp_norm, arm64_norm] using h_12,
        by simpa [wp_norm, arm64_norm] using h_13,
        by simpa [wp_norm, arm64_norm] using h_14,
        by simpa [wp_norm, arm64_norm] using h_15,
        by simpa [wp_norm, arm64_norm] using h_16,
        by simpa [wp_norm, arm64_norm] using h_17,
        by simp [wp_norm, arm64_norm],
        by simpa [calleeSavedVRegs, wp_norm, arm64_norm] using hvregs⟩

end

end NyxBinary.Proofs
