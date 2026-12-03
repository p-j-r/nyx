-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxBinary.Specs.Curve3Fp
import NyxBinary.Proofs.Curve3FpPlacedCode
import ProofLib

/-!
# Scalar IEEE-754 Machine-Code Proofs for `nyx-fv-curve3fp` (`NyxBinary.Proofs.Curve3Fp`)

Verifies all 3 exported IEEE-754 scalar guard routines in `nyxFvCurve3FpLib` across blocks `0..2`:
- `isFinitePosDet_subroutineOk`: `fv_bernstein_is_finite_pos_det` (block 0)
- `bernsteinMargin_subroutineOk`: `fv_bernstein_margin_f64` (block 1)
- `scalarGuard_subroutineOk`: `fv_bernstein_scalar_guard` (block 2)

Also establishes the pure IEEE-754 safety properties `curve3fp_nan_inf_never_certifies` and
`curve3fp_certify_implies_strict_margin` on `bernsteinScalarGuardF64`.
-/

set_option autoImplicit false
set_option maxRecDepth 200000

namespace NyxBinary.Proofs

open Arm64 Arm64.Obj ProofLib NyxBinary NyxBinary.Specs.Curve3Fp

section
arm64_proof_prelude

/-! ## IEEE-754 Bit-Level and NaN-Free Rounding Helpers -/

private theorem bv64_toNat_msb (x : BitVec 64) :
    (if x.msb then (2^63 : Nat) else 0) + x.toNat % 2^63 = x.toNat := by
  have hlt := x.isLt
  rw [BitVec.msb_eq_decide]
  by_cases h : 2^63 ≤ x.toNat <;> simp [h] <;> omega

private theorem bv64_and_mask63_toNat (x : BitVec 64) :
    (x &&& 0x7fffffffffffffff#64).toNat = x.toNat % 2^63 := by
  rw [BitVec.toNat_and]
  have hm : (0x7fffffffffffffff#64).toNat = 2^63 - 1 := by decide
  rw [hm, Nat.and_two_pow_sub_one_eq_mod]

private theorem bv64_shr52_and_2047_toNat (x : BitVec 64) :
    (x >>> 52 &&& 2047#64).toNat = (x.toNat / 2^52) % 2048 := by
  rw [BitVec.toNat_and, BitVec.toNat_ushiftRight]
  have hm : (2047#64).toNat = 2^11 - 1 := by decide
  rw [hm, Nat.and_two_pow_sub_one_eq_mod, Nat.shiftRight_eq_div_pow]

private theorem bv64_and_mask52_toNat (x : BitVec 64) :
    (x &&& 0x000fffffffffffff#64).toNat = x.toNat % 2^52 := by
  rw [BitVec.toNat_and]
  have hm : (0x000fffffffffffff#64).toNat = 2^52 - 1 := by decide
  rw [hm, Nat.and_two_pow_sub_one_eq_mod]

private theorem bv64_signExtend65_toNat (x : BitVec 64) :
    (x.signExtend 65).toNat = x.toNat + if x.msb then 2^64 else 0 := by
  rw [BitVec.toNat_signExtend]
  simp only [BitVec.toNat_setWidth, Nat.mod_eq_of_lt (by have := x.isLt; omega : x.toNat < 2^65)]

private theorem fpIsNaN64_eq_ult (x : BitVec 64) :
    fpIsNaN64 x = (0x7ff0000000000000#64).ult (x &&& 0x7fffffffffffffff#64) := by
  have h : fpIsNaN64 x = decide (0x7ff0000000000000#64 < (x &&& 0x7fffffffffffffff#64)) := rfl
  rw [h, Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt]

private theorem fpIsInf64_eq_beq (x : BitVec 64) :
    fpIsInf64 x = ((x &&& 0x7fffffffffffffff#64) == 0x7ff0000000000000#64) := rfl

private theorem fpEq64_eq_bv (a b : BitVec 64) :
    fpEq64 a b =
      (!fpIsNaN64 a && !fpIsNaN64 b &&
        ((((a &&& 0x7fffffffffffffff#64) == 0#64) && ((b &&& 0x7fffffffffffffff#64) == 0#64)) || a == b)) := rfl

private theorem fpLt64_eq_bv (a b : BitVec 64) :
    fpLt64 a b =
      (!fpIsNaN64 a && !fpIsNaN64 b &&
        !(((a &&& 0x7fffffffffffffff#64) == 0#64) && ((b &&& 0x7fffffffffffffff#64) == 0#64)) &&
        (if a.msb != b.msb then a.msb
         else if a.msb then (b &&& 0x7fffffffffffffff#64).ult (a &&& 0x7fffffffffffffff#64)
         else (a &&& 0x7fffffffffffffff#64).ult (b &&& 0x7fffffffffffffff#64))) := by
  have h : fpLt64 a b =
      (!fpIsNaN64 a && !fpIsNaN64 b &&
        !(((a &&& 0x7fffffffffffffff#64) == 0#64) && ((b &&& 0x7fffffffffffffff#64) == 0#64)) &&
        (if a.msb != b.msb then a.msb
         else if a.msb then decide ((b &&& 0x7fffffffffffffff#64) < (a &&& 0x7fffffffffffffff#64))
         else decide ((a &&& 0x7fffffffffffffff#64) < (b &&& 0x7fffffffffffffff#64)))) := rfl
  have h1 (x y : BitVec 64) : decide (x < y) = x.ult y := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt]
  rw [h]
  simp only [h1]

private theorem fpIsNaN64_ofNat_packNat (sign : Bool) (exp frac : Nat) (hexp : exp < 2047) :
    fpIsNaN64 (BitVec.ofNat 64 (fpFormat64.packNat sign exp frac)) = false := by
  dsimp only [FpFormat.packNat, fpFormat64]
  simp only [Nat.reduceAdd, Nat.reduceShiftLeft]
  rw [Nat.mod_eq_of_lt (by omega : exp < 2048)]
  rw [fpIsNaN64_eq_ult, Bool.eq_false_iff, ne_eq, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat]
  simp only [BitVec.toNat_ofNat]
  have h1 : (9218868437227405312 % 2^64 : Nat) = 2047 * 2^52 := by decide
  rw [h1, Nat.mod_mod_of_dvd _ (by decide : 2^63 ∣ 2^64)]
  let z := ((if sign = true then 9223372036854775808 else 0) ||| exp <<< 52 |||
      frac % 4503599627370496) % 2^63
  have hdiv : z / 2^52 = exp := by
    change (((if sign = true then 9223372036854775808 else 0) ||| exp <<< 52 |||
        frac % 4503599627370496) % 2^63) / 2^52 = exp
    rw [← Nat.shiftRight_eq_div_pow]
    apply Nat.eq_of_testBit_eq
    intro i
    simp only [Nat.testBit_shiftRight, Nat.testBit_mod_two_pow, Nat.testBit_or, Nat.testBit_shiftLeft]
    by_cases hi : 52 + i < 63
    · have hs : (if sign = true then (9223372036854775808 : Nat) else 0).testBit (52 + i) = false := by
        cases sign
        · simp
        · simp only [↓reduceIte, show (9223372036854775808 : Nat) = 2^63 from rfl,
            Nat.testBit_two_pow, decide_eq_false_iff_not]
          omega
      have hf : (frac % 4503599627370496).testBit (52 + i) = false := by
        rw [show (4503599627370496 : Nat) = 2^52 from rfl, Nat.testBit_mod_two_pow]
        simp [show ¬ (52 + i < 52) by omega]
      simp [hi, hs, hf]
    · have he : exp.testBit i = false := by
        have hm : exp % 2^11 = exp := Nat.mod_eq_of_lt (by omega)
        rw [← hm, Nat.testBit_mod_two_pow]
        simp [show ¬ (i < 11) by omega]
      simp [hi, he]
  have hdm := Nat.div_add_mod z (2^52)
  have hrm : z % 2^52 < 2^52 := Nat.mod_lt z (by decide)
  omega

private theorem fpIsNaN64_packZero (sign : Bool) :
    fpIsNaN64 (BitVec.ofNat 64 (fpFormat64.packZero sign)) = false :=
  fpIsNaN64_ofNat_packNat sign 0 0 (by decide)

private theorem fpIsNaN64_packMaxFinite (sign : Bool) :
    fpIsNaN64 (BitVec.ofNat 64 (fpFormat64.packMaxFinite sign)) = false := by
  dsimp only [FpFormat.packMaxFinite, FpFormat.maxExp, fpFormat64]
  exact fpIsNaN64_ofNat_packNat sign _ _ (by decide)

private theorem fpIsNaN64_packInf (sign : Bool) :
    fpIsNaN64 (BitVec.ofNat 64 (fpFormat64.packInf sign)) = false := by
  cases sign <;> rw [fpIsNaN64_eq_ult] <;> decide

private theorem fpIsNaN64_roundDyadic_tail (rm : FpRoundMode) (sign : Bool) (isTiny inexact : Bool)
    (qFinal : Nat) (ulpExp2Final : Int) (hge : fpFormat64.minExp2 ≤ ulpExp2Final) :
    fpIsNaN64 (BitVec.ofNat 64 (
      if ulpExp2Final > fpFormat64.maxExp2 then
        let val := match rm with
          | .RNE | .RNA => fpFormat64.packInf sign
          | .RTZ => fpFormat64.packMaxFinite sign
          | .RTP => if sign then fpFormat64.packMaxFinite true else fpFormat64.packInf false
          | .RTN => if sign then fpFormat64.packInf true else fpFormat64.packMaxFinite false
        (val, fpsrOFC ||| fpsrIXC)
      else
        let flags : BitVec 32 :=
          (if isTiny && inexact then fpsrUFC else 0#32) ||| (if inexact then fpsrIXC else 0#32)
        if qFinal < (1 <<< fpFormat64.fracBits) then
          (fpFormat64.packNat sign 0 qFinal, flags)
        else
          let biasedExp := (ulpExp2Final - fpFormat64.minExp2 + 1).toNat
          let frac := qFinal - (1 <<< fpFormat64.fracBits)
          (fpFormat64.packNat sign biasedExp frac, flags)).1) = false := by
  by_cases hovf : ulpExp2Final > fpFormat64.maxExp2
  · simp only [hovf, ↓reduceIte]
    cases rm
    · exact fpIsNaN64_packInf sign
    · cases sign
      · exact fpIsNaN64_packInf false
      · exact fpIsNaN64_packMaxFinite true
    · cases sign
      · exact fpIsNaN64_packMaxFinite false
      · exact fpIsNaN64_packInf true
    · exact fpIsNaN64_packMaxFinite sign
    · exact fpIsNaN64_packInf sign
  · simp only [hovf, ↓reduceIte]
    by_cases hsub : qFinal < (1 <<< fpFormat64.fracBits)
    · simp only [hsub, ↓reduceIte]; exact fpIsNaN64_ofNat_packNat sign 0 _ (by decide)
    · simp only [hsub, ↓reduceIte]
      apply fpIsNaN64_ofNat_packNat
      have hmin : fpFormat64.minExp2 = -1074 := rfl
      have hmax : fpFormat64.maxExp2 = 971 := rfl
      rw [hmin] at hge ⊢
      rw [hmax] at hovf
      omega

private theorem fpIsNaN64_roundDyadic (rm : FpRoundMode) (sign : Bool) (sig : Nat) (exp2 : Int)
    (stickyIn : Bool) :
    fpIsNaN64 (BitVec.ofNat 64 (roundDyadic fpFormat64 rm sign sig exp2 stickyIn).1) = false := by
  let bits : Nat := if sig == 0 then 0 else Nat.log2 sig + 1
  let targetBits : Nat := fpFormat64.fracBits + 1
  let exp2Norm : Int := exp2 + Int.ofNat bits - Int.ofNat targetBits
  let isTiny : Bool := decide (exp2Norm < fpFormat64.minExp2)
  let ulpExp2 : Int := if isTiny then fpFormat64.minExp2 else exp2Norm
  let shift : Int := exp2 - ulpExp2
  let p1 := if shift ≥ 0 then (sig <<< shift.toNat, false, stickyIn)
            else rshiftWithRoundSticky (bits + 1) sig (-shift).toNat stickyIn
  let quot := p1.1
  let roundBit := p1.2.1
  let stickyBit := p1.2.2
  let inexact := roundBit || stickyBit
  let inc := fpRoundIncrement sign rm ((quot &&& 1) != 0) roundBit stickyBit
  let qRounded := if inc then quot + 1 else quot
  let p2 : Nat × Int :=
    if qRounded ≥ (1 <<< (fpFormat64.fracBits + 1)) then (qRounded >>> 1, ulpExp2 + 1)
    else (qRounded, ulpExp2)
  have hulp_ge : fpFormat64.minExp2 ≤ ulpExp2 := by
    by_cases ht : exp2Norm < fpFormat64.minExp2
    · simp [ulpExp2, isTiny, ht]
    · simp [ulpExp2, isTiny, ht]; omega
  have hulp2_ge : fpFormat64.minExp2 ≤ p2.2 := by
    by_cases hq : qRounded ≥ (1 <<< (fpFormat64.fracBits + 1))
    · simp only [p2, hq, ↓reduceIte]; omega
    · simp only [p2, hq, ↓reduceIte]; exact hulp_ge
  by_cases hzero : (sig == 0 && !stickyIn) = true
  · have hr : (roundDyadic fpFormat64 rm sign sig exp2 stickyIn).1 = fpFormat64.packZero sign := by
      unfold roundDyadic
      simp [hzero]
    rw [hr]; exact fpIsNaN64_packZero sign
  · have hr : roundDyadic fpFormat64 rm sign sig exp2 stickyIn =
        if p2.2 > fpFormat64.maxExp2 then
          let val := match rm with
            | .RNE | .RNA => fpFormat64.packInf sign
            | .RTZ => fpFormat64.packMaxFinite sign
            | .RTP => if sign then fpFormat64.packMaxFinite true else fpFormat64.packInf false
            | .RTN => if sign then fpFormat64.packInf true else fpFormat64.packMaxFinite false
          (val, fpsrOFC ||| fpsrIXC)
        else
          let flags : BitVec 32 :=
            (if isTiny && inexact then fpsrUFC else 0#32) ||| (if inexact then fpsrIXC else 0#32)
          if p2.1 < (1 <<< fpFormat64.fracBits) then
            (fpFormat64.packNat sign 0 p2.1, flags)
          else
            let biasedExp := (p2.2 - fpFormat64.minExp2 + 1).toNat
            let frac := p2.1 - (1 <<< fpFormat64.fracBits)
            (fpFormat64.packNat sign biasedExp frac, flags) := by
      unfold roundDyadic
      rw [ite_eq_right (fun h => absurd h hzero)]
      rfl
    rw [hr]
    exact fpIsNaN64_roundDyadic_tail rm sign isTiny inexact p2.1 p2.2 hulp2_ge

private theorem fpIsNaN64_addFiniteDyadic (rm : FpRoundMode) (sA : Bool) (sigA : Nat) (expA : Int)
    (sB : Bool) (sigB : Nat) (expB : Int) :
    fpIsNaN64 (BitVec.ofNat 64 (addFiniteDyadic fpFormat64 rm sA sigA expA sB sigB expB).1) = false := by
  let p1 := if expA ≥ expB then (sA, sigA, expA, sB, sigB, expB) else (sB, sigB, expB, sA, sigA, expA)
  let s1 := p1.1; let m1 := p1.2.1; let e1 := p1.2.2.1
  let s2 := p1.2.2.2.1; let m2 := p1.2.2.2.2.1; let e2 := p1.2.2.2.2.2
  let diff := (e1 - e2).toNat
  let maxShift := 2 * fpFormat64.fracBits + 6
  let p2 := if diff ≤ maxShift then (m1 <<< diff, m2, e2, false)
            else let rshift := diff - maxShift
                 let m2Shifted := if rshift > 256 then 0 else m2 >>> rshift
                 let st := if rshift > 256 then (m2 != 0) else (m2 &&& ((1 <<< rshift) - 1)) != 0
                 (m1 <<< maxShift, m2Shifted, e1 - Int.ofNat maxShift, st)
  let m1A := p2.1; let m2A := p2.2.1; let expA' := p2.2.2.1; let st := p2.2.2.2
  have h : addFiniteDyadic fpFormat64 rm sA sigA expA sB sigB expB =
      if s1 == s2 then roundDyadic fpFormat64 rm s1 (m1A + m2A) expA' st
      else if !st then
        if m1A == m2A then (fpFormat64.packZero (rm == .RTN), 0#32)
        else if m1A > m2A then roundDyadic fpFormat64 rm s1 (m1A - m2A) expA' false
        else roundDyadic fpFormat64 rm s2 (m2A - m1A) expA' false
      else roundDyadic fpFormat64 rm s1 (m1A - m2A - 1) expA' true := rfl
  rw [h]
  cases hs : s1 == s2
  · simp only [Bool.false_eq_true, ↓reduceIte]
    cases hst : st
    · simp only [Bool.not_false, ↓reduceIte]
      cases heq : m1A == m2A
      · simp only [Bool.false_eq_true, ↓reduceIte]
        by_cases hgt : m1A > m2A
        · simp only [hgt, ↓reduceIte]; exact fpIsNaN64_roundDyadic rm _ _ _ _
        · simp only [hgt, ↓reduceIte]; exact fpIsNaN64_roundDyadic rm _ _ _ _
      · simp only [↓reduceIte]; exact fpIsNaN64_packZero _
    · simp only [Bool.not_true, Bool.false_eq_true, ↓reduceIte]; exact fpIsNaN64_roundDyadic rm _ _ _ _
  · simp only [↓reduceIte]; exact fpIsNaN64_roundDyadic rm _ _ _ _

private theorem fpFormat64_unpackRaw_eq (x : BitVec 64) :
    fpFormat64.unpackRaw x.toNat =
      (x.msb, (x >>> 52 &&& 2047#64).toNat, (x &&& 0x000fffffffffffff#64).toNat) := by
  dsimp only [FpFormat.unpackRaw, fpFormat64]
  simp only [Nat.reduceAdd, Nat.reduceSub, Nat.reduceShiftLeft]
  refine Prod.ext ?_ (Prod.ext ?_ ?_)
  · rw [BitVec.msb_eq_getLsbD_last]
    simp [BitVec.getLsbD, Nat.testBit_eq_decide_div_mod_eq, Nat.shiftRight_eq_div_pow, BEq.beq]
  · rw [BitVec.toNat_and, BitVec.toNat_ushiftRight]
    simp [Nat.shiftRight_eq_div_pow]
  · rw [BitVec.toNat_and]; rfl

private theorem fpFormat64_unpackFp_not_nan {x : BitVec 64} (h : fpIsNaN64 x = false) :
    ∀ sig, fpFormat64.unpackFp x ≠ .nan sig := by
  rw [fpIsNaN64_eq_ult] at h
  have hexp : fpFormat64.maxExp = 2047 := rfl
  have hbv : ((x >>> 52 &&& 2047#64 == 2047#64) && (x &&& 0x000fffffffffffff#64 != 0#64)) =
      (0x7ff0000000000000#64).ult (x &&& 0x7fffffffffffffff#64) := by
    rw [Bool.eq_iff_iff]
    simp only [Bool.and_eq_true, beq_iff_eq, bne_iff_ne, ne_eq, BitVec.ult_iff_lt,
      BitVec.lt_def, ← BitVec.toNat_inj]
    rw [bv64_shr52_and_2047_toNat, bv64_and_mask52_toNat, bv64_and_mask63_toNat]
    have h2047 : (2047#64).toNat = 2047 := rfl
    have h0 : (0#64).toNat = 0 := rfl
    have hinf : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
    rw [h2047, h0, hinf]
    omega
  have hraw : fpFormat64.unpackRaw (BitVec.toNat x) =
      (x.msb, (x >>> 52 &&& 2047#64).toNat, (x &&& 0x000fffffffffffff#64).toNat) :=
    fpFormat64_unpackRaw_eq x
  unfold FpFormat.unpackFp
  dsimp only
  erw [hraw]
  dsimp only
  rw [hexp]
  intro sig hnan
  by_cases he : (x >>> 52 &&& 2047#64) = 2047#64
  · by_cases hf : (x &&& 0x000fffffffffffff#64) = 0#64
    · have hf0 : (x &&& 0x000fffffffffffff#64).toNat = 0 := by rw [hf]; rfl
      have he0 : (x >>> 52 &&& 2047#64).toNat = 2047 := by rw [he]; rfl
      simp [he0, hf0] at hnan
    · have hf1 : (x &&& 0x000fffffffffffff#64 != 0#64) = true := bne_iff_ne.mpr hf
      have he1 : (x >>> 52 &&& 2047#64 == 2047#64) = true := beq_iff_eq.mpr he
      rw [he1, hf1] at hbv
      rw [← hbv] at h; cases h
  · have he0 : (x >>> 52 &&& 2047#64).toNat ≠ 2047 := fun hk => he (BitVec.eq_of_toNat_eq (by simpa using hk))
    simp only [he0, beq_iff_eq, ↓reduceIte] at hnan
    split at hnan <;> cases hnan

private theorem fpFormat64_unpackFp_not_inf {x : BitVec 64} (h : fpIsInf64 x = false) :
    ∀ s, fpFormat64.unpackFp x ≠ .inf s := by
  rw [fpIsInf64_eq_beq] at h
  have hexp : fpFormat64.maxExp = 2047 := rfl
  have hbv : ((x >>> 52 &&& 2047#64 == 2047#64) && (x &&& 0x000fffffffffffff#64 == 0#64)) =
      ((x &&& 0x7fffffffffffffff#64) == 0x7ff0000000000000#64) := by
    rw [Bool.eq_iff_iff]
    simp only [Bool.and_eq_true, beq_iff_eq, ← BitVec.toNat_inj]
    rw [bv64_shr52_and_2047_toNat, bv64_and_mask52_toNat, bv64_and_mask63_toNat]
    have h2047 : (2047#64).toNat = 2047 := rfl
    have h0 : (0#64).toNat = 0 := rfl
    have hinf : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
    rw [h2047, h0, hinf]
    omega
  have hraw : fpFormat64.unpackRaw (BitVec.toNat x) =
      (x.msb, (x >>> 52 &&& 2047#64).toNat, (x &&& 0x000fffffffffffff#64).toNat) :=
    fpFormat64_unpackRaw_eq x
  unfold FpFormat.unpackFp
  dsimp only
  erw [hraw]
  dsimp only
  rw [hexp]
  intro s hinf
  by_cases he : (x >>> 52 &&& 2047#64) = 2047#64
  · by_cases hf : (x &&& 0x000fffffffffffff#64) = 0#64
    · have he1 : (x >>> 52 &&& 2047#64 == 2047#64) = true := beq_iff_eq.mpr he
      have hf1 : (x &&& 0x000fffffffffffff#64 == 0#64) = true := beq_iff_eq.mpr hf
      rw [he1, hf1] at hbv
      rw [← hbv] at h; cases h
    · have hf0 : (x &&& 0x000fffffffffffff#64).toNat ≠ 0 :=
        fun hk => hf (BitVec.eq_of_toNat_eq (by simpa using hk))
      have he0 : (x >>> 52 &&& 2047#64).toNat = 2047 := by rw [he]; rfl
      simp only [he0, hf0, beq_iff_eq, ↓reduceIte] at hinf
      cases hinf
  · have he0 : (x >>> 52 &&& 2047#64).toNat ≠ 2047 := fun hk => he (BitVec.eq_of_toNat_eq (by simpa using hk))
    simp only [he0, beq_iff_eq, ↓reduceIte] at hinf
    split at hinf <;> cases hinf

private theorem processNaNs2_64_none {a b : BitVec 64}
    (ha : fpIsNaN64 a = false) (hb : fpIsNaN64 b = false) :
    processNaNs2 fpFormat64 a b = none := by
  unfold processNaNs2
  have hua := fpFormat64_unpackFp_not_nan ha
  have hub := fpFormat64_unpackFp_not_nan hb
  dsimp only
  cases hpa : fpFormat64.unpackFp a <;> cases hpb : fpFormat64.unpackFp b <;>
    first | rfl | exact absurd hpa (hua _) | exact absurd hpb (hub _)

private theorem isFiniteF64_fpMaxNm64 {a b : BitVec 64}
    (ha : isFiniteF64 a = true) (hb : isFiniteF64 b = true) :
    isFiniteF64 (fpMaxNm64 a b) = true := by
  have hna : fpIsNaN64 a = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ha; exact ha.1
  have hnb : fpIsNaN64 b = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at hb; exact hb.1
  let a' : BitVec fpFormat64.width := a
  let b' : BitVec fpFormat64.width := b
  have hsn_a : fpIsSignalingNaN fpFormat64 a' = false := by
    unfold fpIsSignalingNaN; rw [show fpIsNaN fpFormat64 a' = false from hna]; rfl
  have hsn_b : fpIsSignalingNaN fpFormat64 b' = false := by
    unfold fpIsSignalingNaN; rw [show fpIsNaN fpFormat64 b' = false from hnb]; rfl
  have hproc : processNaNs2 fpFormat64 a' b' = none := processNaNs2_64_none hna hnb
  have hmin : fpMinMaxVal fpFormat64 true true a' b' =
      if fpIsZero fpFormat64 a' && fpIsZero fpFormat64 b' then
        BitVec.ofNat fpFormat64.width (fpFormat64.packZero (a'.msb && b'.msb))
      else if fpLt fpFormat64 b' a' then a' else b' := by
    unfold fpMinMaxVal
    rw [hsn_a, hsn_b, show fpIsNaN fpFormat64 a' = false from hna, show fpIsNaN fpFormat64 b' = false from hnb]
    simp only [Bool.not_false, Bool.and_true, Bool.false_eq_true, ↓reduceIte]
    rw [hproc]
  change isFiniteF64 (fpMinMaxVal fpFormat64 true true a' b') = true
  rw [hmin]
  cases hz : fpIsZero fpFormat64 a' && fpIsZero fpFormat64 b'
  · simp only [Bool.false_eq_true, ↓reduceIte]
    cases hlt : fpLt fpFormat64 b' a'
    · simp only [Bool.false_eq_true, ↓reduceIte]; exact hb
    · simp only [↓reduceIte]; exact ha
  · simp only [↓reduceIte]
    cases (a'.msb && b'.msb) <;> decide

private theorem fpIsNaN64_fpMul64 {a b : BitVec 64}
    (ha : isFiniteF64 a = true) (hb : isFiniteF64 b = true) :
    fpIsNaN64 (fpMul64 a b) = false := by
  have hna : fpIsNaN64 a = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ha; exact ha.1
  have hnb : fpIsNaN64 b = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at hb; exact hb.1
  have hia : fpIsInf64 a = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ha; exact ha.2
  have hib : fpIsInf64 b = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at hb; exact hb.2
  change fpIsNaN64 (fpMul fpFormat64 .RNE a b).1 = false
  unfold fpMul
  rw [processNaNs2_64_none hna hnb]
  dsimp only
  cases hpa : fpFormat64.unpackFp a <;> cases hpb : fpFormat64.unpackFp b <;>
    first
    | exact absurd hpa (fpFormat64_unpackFp_not_nan hna _)
    | exact absurd hpa (fpFormat64_unpackFp_not_inf hia _)
    | exact absurd hpb (fpFormat64_unpackFp_not_nan hnb _)
    | exact absurd hpb (fpFormat64_unpackFp_not_inf hib _)
    | exact fpIsNaN64_packZero _
    | exact fpIsNaN64_roundDyadic .RNE _ _ _ _

private theorem fpIsNaN64_fpAdd64 {a b : BitVec 64}
    (ha : isFiniteF64 a = true) (hnb : fpIsNaN64 b = false) :
    fpIsNaN64 (fpAdd64 a b) = false := by
  have hna : fpIsNaN64 a = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ha; exact ha.1
  have hia : fpIsInf64 a = false := by simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ha; exact ha.2
  change fpIsNaN64 (fpAdd fpFormat64 .RNE a b).1 = false
  unfold fpAdd
  rw [processNaNs2_64_none hna hnb]
  dsimp only
  cases hpa : fpFormat64.unpackFp a <;> cases hpb : fpFormat64.unpackFp b
  · exact absurd hpa (fpFormat64_unpackFp_not_nan hna _)
  · exact absurd hpa (fpFormat64_unpackFp_not_nan hna _)
  · exact absurd hpa (fpFormat64_unpackFp_not_nan hna _)
  · exact absurd hpa (fpFormat64_unpackFp_not_nan hna _)
  · exact absurd hpa (fpFormat64_unpackFp_not_inf hia _)
  · exact absurd hpa (fpFormat64_unpackFp_not_inf hia _)
  · exact absurd hpa (fpFormat64_unpackFp_not_inf hia _)
  · exact absurd hpa (fpFormat64_unpackFp_not_inf hia _)
  · exact absurd hpb (fpFormat64_unpackFp_not_nan hnb _)
  · exact hnb
  · exact fpIsNaN64_packZero _
  · exact hnb
  · exact absurd hpb (fpFormat64_unpackFp_not_nan hnb _)
  · exact hnb
  · exact hna
  · exact fpIsNaN64_addFiniteDyadic .RNE _ _ _ _ _ _

private theorem fpIsNaN64_safeLbF64 {bMin bMaxAbs : BitVec 64}
    (hmin : isFiniteF64 bMin = true) (hmax : isFiniteF64 bMaxAbs = true) :
    fpIsNaN64 (safeLbF64 bMin bMaxAbs) = false := by
  apply fpIsNaN64_fpAdd64 hmin
  apply fpIsNaN64_fpMul64
  · exact isFiniteF64_fpMaxNm64 hmax (by decide)
  · decide

/-! ## GPR Bit-Twiddling & Comparison Bridges -/

private theorem conditionHolds_le_addsPState64_bv (x y : BitVec 64) :
    ConditionHolds .LE (addsPState64 x y) =
      ((x + y == 0#64) || ((x + y).msb != ((x.msb == y.msb) && (x.msb != (x + y).msb)))) := by
  unfold addsPState64
  dsimp only [AddWithCarry64, ConditionHolds]
  have hx := x.isLt; have hy := y.isLt
  have hmx := bv64_toNat_msb x; have hmy := bv64_toNat_msb y
  have htr : BitVec.truncate 64 (0#65 + (BitVec.zeroExtend 65 y + BitVec.zeroExtend 65 x)) = x + y := by
    apply BitVec.eq_of_toNat_eq
    simp only [BitVec.truncate, BitVec.toNat_setWidth, BitVec.toNat_add, BitVec.zeroExtend]
    have h0 : (0#65).toNat = 0 := rfl
    rw [h0, Nat.zero_add, Nat.mod_eq_of_lt (by omega : x.toNat < 2^65),
      Nat.mod_eq_of_lt (by omega : y.toNat < 2^65),
      Nat.mod_eq_of_lt (by omega : y.toNat + x.toNat < 2^65),
      Nat.mod_mod_of_dvd _ (by decide : 2^64 ∣ 2^65), Nat.add_comm]
  have hif : (if false = true then 1#65 else 0#65) = 0#65 := rfl
  rw [hif, htr]
  have hrm : (x + y).msb = decide (2^63 ≤ (x.toNat + y.toNat) % 2^64) := by
    rw [BitVec.msb_eq_decide, BitVec.toNat_add]
  have hsmsb : (0#65 + (BitVec.signExtend 65 y + BitVec.signExtend 65 x)).msb =
      decide (2^64 ≤ ((x.signExtend 65).toNat + (y.signExtend 65).toNat) % 2^65) := by
    rw [BitVec.msb_eq_decide, BitVec.toNat_add, BitVec.toNat_add]
    have h0 : (0#65).toNat = 0 := rfl
    rw [h0, Nat.zero_add, Nat.mod_mod, Nat.add_comm (y.signExtend 65).toNat]
  have hv : ((0#65 + (BitVec.signExtend 65 y + BitVec.signExtend 65 x)).msb != (x + y).msb) =
      ((x.msb == y.msb) && (x.msb != (x + y).msb)) := by
    rw [hsmsb, bv64_signExtend65_toNat, bv64_signExtend65_toNat, hrm]
    cases hx_m : x.msb <;> cases hy_m : y.msb <;>
      simp only [hx_m, hy_m, Bool.false_eq_true, ↓reduceIte, Nat.add_zero, Nat.zero_add] at hmx hmy ⊢
    all_goals
      rw [Bool.eq_iff_iff]
      by_cases hsum : 2^63 ≤ (x.toNat + y.toNat) % 2^64 <;> simp [hsum] <;> omega
  rw [hv]
  cases (x + y == 0#64) <;> cases (x + y).msb <;> cases x.msb <;> cases y.msb <;> rfl

private theorem isFiniteF64_iff_bv (x : BitVec 64) :
    isFiniteF64 x = (x &&& 0x7fffffffffffffff#64).ult 0x7ff0000000000000#64 := by
  dsimp only [isFiniteF64]
  rw [fpIsNaN64_eq_ult, fpIsInf64_eq_beq, Bool.eq_iff_iff]
  simp only [Bool.and_eq_true, Bool.not_eq_true', Bool.eq_false_iff, ne_eq, beq_iff_eq,
    BitVec.ult_iff_lt, BitVec.lt_def, ← BitVec.toNat_inj, bv64_and_mask63_toNat]
  have hinf : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
  rw [hinf]
  omega

private theorem exp_ule_2046_eq_isFiniteF64 (x : BitVec 64) :
    (x >>> 52 &&& 2047#64).ule 2046#64 = isFiniteF64 x := by
  rw [isFiniteF64_iff_bv, Bool.eq_iff_iff]
  simp only [BitVec.ule_iff_le, BitVec.ult_iff_lt, BitVec.le_def, BitVec.lt_def]
  rw [bv64_shr52_and_2047_toNat, bv64_and_mask63_toNat]
  have h2046 : (2046#64).toNat = 2046 := rfl
  have hinf : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
  rw [h2046, hinf]
  omega

private theorem ult_2046_exp_eq_not_isFiniteF64 (x : BitVec 64) :
    (2046#64).ult (x >>> 52 &&& 2047#64) = !isFiniteF64 x := by
  rw [isFiniteF64_iff_bv, Bool.eq_iff_iff, Bool.not_eq_true', Bool.eq_false_iff, ne_eq,
    BitVec.ult_iff_lt, BitVec.ult_iff_lt, BitVec.lt_def, BitVec.lt_def,
    bv64_shr52_and_2047_toNat, bv64_and_mask63_toNat]
  have h2046 : (2046#64).toNat = 2046 := rfl
  have hinf : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
  rw [h2046, hinf]
  omega

private theorem isFinitePosDetF64_iff_bv (detS : BitVec 64) :
    isFinitePosDetF64 detS = ((0#64).ult detS && detS.ult 0x7ff0000000000000#64) := by
  have hm := bv64_toNat_msb detS
  have hdet := detS.isLt
  have hinf : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
  have h0 : (0#64).toNat = 0 := rfl
  have hfin : isFiniteF64 detS = decide (detS.toNat % 2^63 < 2047 * 2^52) := by
    dsimp only [isFiniteF64]
    rw [fpIsNaN64_eq_ult, fpIsInf64_eq_beq, Bool.eq_iff_iff]
    simp only [Bool.and_eq_true, Bool.not_eq_true', Bool.eq_false_iff, ne_eq, beq_iff_eq,
      BitVec.ult_iff_lt, BitVec.lt_def, ← BitVec.toNat_inj, bv64_and_mask63_toNat, hinf, decide_eq_true_eq]
    omega
  dsimp only [isFinitePosDetF64]
  rw [hfin, fpLt64_eq_bv, fpIsNaN64_eq_ult, fpIsNaN64_eq_ult]
  have hz : (0#64).msb = false := rfl
  have hzabs : (0#64 &&& 0x7fffffffffffffff#64) = 0#64 := rfl
  have hzult : (0x7ff0000000000000#64).ult 0#64 = false := rfl
  have h00 : ((0#64 : BitVec 64) == 0#64) = true := rfl
  rw [hz, hzabs, hzult, h00]
  have hd0 : ((detS &&& 0x7fffffffffffffff#64) == 0#64) = decide (detS.toNat % 2^63 = 0) := by
    rw [Bool.eq_iff_iff, beq_iff_eq, decide_eq_true_iff, ← BitVec.toNat_inj, bv64_and_mask63_toNat, h0]
  have hdnan : (0x7ff0000000000000#64).ult (detS &&& 0x7fffffffffffffff#64) =
      decide (2047 * 2^52 < detS.toNat % 2^63) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat, hinf]
  have hdlt : (0#64 : BitVec 64).ult (detS &&& 0x7fffffffffffffff#64) = decide (0 < detS.toNat % 2^63) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat, h0]
  have hlt1 : (0#64 : BitVec 64).ult detS = decide (0 < detS.toNat) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, h0]
  have hlt2 : detS.ult 0x7ff0000000000000#64 = decide (detS.toNat < 2047 * 2^52) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, hinf]
  rw [hd0, hdnan, hdlt, hlt1, hlt2]
  cases hmsb : detS.msb <;> simp only [hmsb, Bool.false_eq_true, ↓reduceIte, Nat.zero_add] at hm ⊢
  · rw [Bool.eq_iff_iff]
    by_cases ha0 : detS.toNat % 2^63 = 0 <;>
      by_cases hfin1 : detS.toNat % 2^63 < 2047 * 2^52 <;>
      by_cases hnan : 2047 * 2^52 < detS.toNat % 2^63 <;>
      simp [ha0, hfin1, hnan] <;> omega
  · rw [Bool.eq_iff_iff]
    simp [show ¬ (detS.toNat < 2047 * 2^52) by omega]

private theorem block0_hw_eq_spec (detS : BitVec 64) :
    (if (if (if (((detS &&& 9223372036854775807#64) + 18442240474082181120#64) >>> 53).ult 1023#64 = true
             then ConditionHolds CondCode.LE (addsPState64 detS 1#64)
             else true) = true
         then (4503599627370495#64).ule (detS - 1#64)
         else false) = true
     then 0#8
     else 1#8) =
    if isFinitePosDetF64 detS then 1#8 else 0#8 := by
  rw [conditionHolds_le_addsPState64_bv, isFinitePosDetF64_iff_bv]
  have hdet := detS.isLt
  have hc1 : (9223372036854775807#64).toNat = 2^63 - 1 := by decide
  have hc2 : (18442240474082181120#64).toNat = 2^64 - 2^52 := by decide
  have hc3 : (4503599627370495#64).toNat = 2^52 - 1 := by decide
  have hc4 : (0x7ff0000000000000#64).toNat = 2047 * 2^52 := by decide
  have hult1 : ((((detS &&& 9223372036854775807#64) + 18442240474082181120#64) >>> 53).ult 1023#64) =
      decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def]
    rw [BitVec.toNat_ushiftRight, Nat.shiftRight_eq_div_pow, BitVec.toNat_add, BitVec.toNat_and, hc1, hc2]
    rw [Nat.and_two_pow_sub_one_eq_mod]; rfl
  have hule : (4503599627370495#64).ule (detS - 1#64) = decide (2^52 - 1 ≤ (detS.toNat + (2^64 - 1)) % 2^64) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ule_iff_le, BitVec.le_def, BitVec.toNat_sub, hc3]
    have h1 : (1#64).toNat = 1 := rfl
    rw [h1, Nat.add_comm (2^64 - 1)]
  have hadd1_msb : (detS + 1#64).msb = decide (2^63 ≤ (detS.toNat + 1) % 2^64) := by
    rw [BitVec.msb_eq_decide, BitVec.toNat_add]
    rfl
  have hadd1_eq : ((detS + 1#64) == 0#64) = decide ((detS.toNat + 1) % 2^64 = 0) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, beq_iff_eq, ← BitVec.toNat_inj, BitVec.toNat_add]; rfl
  have hdet_msb : detS.msb = decide (2^63 ≤ detS.toNat) := BitVec.msb_eq_decide detS
  have h1_msb : (1#64).msb = false := rfl
  have hpos_ult : ((0#64).ult detS && detS.ult 0x7ff0000000000000#64) =
      decide (0 < detS.toNat ∧ detS.toNat < 2047 * 2^52) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff]
    simp only [Bool.and_eq_true, BitVec.ult_iff_lt, BitVec.lt_def, hc4]; rfl
  rw [hult1, hule, hadd1_msb, hadd1_eq, hdet_msb, h1_msb, hpos_ult]
  by_cases h0 : detS.toNat = 0
  · have d1 : decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) = false := decide_eq_false (by omega)
    have d2 : decide (2^52 - 1 ≤ (detS.toNat + (2^64 - 1)) % 2^64) = true := decide_eq_true (by omega)
    have d6 : decide (0 < detS.toNat ∧ detS.toNat < 2047 * 2^52) = false := decide_eq_false (by omega)
    rw [d1, d2, d6]; rfl
  · by_cases hlt_exp : detS.toNat < 2^52
    · have d1 : decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) = false := decide_eq_false (by omega)
      have d2 : decide (2^52 - 1 ≤ (detS.toNat + (2^64 - 1)) % 2^64) = false := decide_eq_false (by omega)
      have d6 : decide (0 < detS.toNat ∧ detS.toNat < 2047 * 2^52) = true := decide_eq_true (by omega)
      rw [d1, d2, d6]; rfl
    · by_cases hfin : detS.toNat < 2047 * 2^52
      · have d1 : decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) = true := decide_eq_true (by omega)
        have d2 : decide (2^52 - 1 ≤ (detS.toNat + (2^64 - 1)) % 2^64) = true := decide_eq_true (by omega)
        have d3 : decide (2^63 ≤ (detS.toNat + 1) % 2^64) = false := decide_eq_false (by omega)
        have d4 : decide ((detS.toNat + 1) % 2^64 = 0) = false := decide_eq_false (by omega)
        have d5 : decide (2^63 ≤ detS.toNat) = false := decide_eq_false (by omega)
        have d6 : decide (0 < detS.toNat ∧ detS.toNat < 2047 * 2^52) = true := decide_eq_true (by omega)
        rw [d1, d2, d3, d4, d5, d6]; rfl
      · by_cases hneg : detS.toNat < 2^63
        · have d1 : decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) = false := decide_eq_false (by omega)
          have d2 : decide (2^52 - 1 ≤ (detS.toNat + (2^64 - 1)) % 2^64) = true := decide_eq_true (by omega)
          have d6 : decide (0 < detS.toNat ∧ detS.toNat < 2047 * 2^52) = false := decide_eq_false (by omega)
          rw [d1, d2, d6]; rfl
        · have d2 : decide (2^52 - 1 ≤ (detS.toNat + (2^64 - 1)) % 2^64) = true := decide_eq_true (by omega)
          have d5 : decide (2^63 ≤ detS.toNat) = true := decide_eq_true (by omega)
          have d6 : decide (0 < detS.toNat ∧ detS.toNat < 2047 * 2^52) = false := decide_eq_false (by omega)
          by_cases hneg1 : detS.toNat = 2^64 - 1
          · have d1 : decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) = false := decide_eq_false (by omega)
            have d4 : decide ((detS.toNat + 1) % 2^64 = 0) = true := decide_eq_true (by omega)
            rw [d1, d2, d4, d6]; rfl
          · have d3 : decide (2^63 ≤ (detS.toNat + 1) % 2^64) = true := decide_eq_true (by omega)
            have d4 : decide ((detS.toNat + 1) % 2^64 = 0) = false := decide_eq_false (by omega)
            rw [d2, d3, d4, d5, d6]
            cases decide ((detS.toNat % 2^63 + (2^64 - 2^52)) % 2^64 / 2^53 < 1023) <;> rfl

private theorem fpGt64_iff_fpLt64_rev {a b : BitVec 64}
    (ha : fpIsNaN64 a = false) (hb : fpIsNaN64 b = false) :
    fpGt64 a b = fpLt64 b a := by
  dsimp only [fpGt64]
  rw [fpEq64_eq_bv, fpLt64_eq_bv, fpLt64_eq_bv, ha, hb]
  have hal := a.isLt; have hbl := b.isLt
  have hma := bv64_toNat_msb a; have hmb := bv64_toNat_msb b
  have hae : (a == b) = (decide (a.msb = b.msb) && decide (a.toNat % 2^63 = b.toNat % 2^63)) := by
    rw [Bool.eq_iff_iff, beq_iff_eq, Bool.and_eq_true, decide_eq_true_iff, decide_eq_true_iff, ← BitVec.toNat_inj]
    cases ha_m : a.msb <;> cases hb_m : b.msb <;> simp [ha_m, hb_m] at hma hmb ⊢ <;> omega
  have h0a : ((a &&& 0x7fffffffffffffff#64) == 0#64) = decide (a.toNat % 2^63 = 0) := by
    rw [Bool.eq_iff_iff, beq_iff_eq, decide_eq_true_iff, ← BitVec.toNat_inj, bv64_and_mask63_toNat]; rfl
  have h0b : ((b &&& 0x7fffffffffffffff#64) == 0#64) = decide (b.toNat % 2^63 = 0) := by
    rw [Bool.eq_iff_iff, beq_iff_eq, decide_eq_true_iff, ← BitVec.toNat_inj, bv64_and_mask63_toNat]; rfl
  have hlt_ab : (a &&& 0x7fffffffffffffff#64).ult (b &&& 0x7fffffffffffffff#64) =
      decide (a.toNat % 2^63 < b.toNat % 2^63) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat, bv64_and_mask63_toNat]
  have hlt_ba : (b &&& 0x7fffffffffffffff#64).ult (a &&& 0x7fffffffffffffff#64) =
      decide (b.toNat % 2^63 < a.toNat % 2^63) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat, bv64_and_mask63_toNat]
  rw [hae, h0a, h0b, hlt_ab, hlt_ba, Bool.eq_iff_iff]
  cases ha_m : a.msb <;> cases hb_m : b.msb <;>
    by_cases hlt : a.toNat % 2^63 < b.toNat % 2^63 <;>
    by_cases hgt : b.toNat % 2^63 < a.toNat % 2^63 <;>
    by_cases heq : a.toNat % 2^63 = b.toNat % 2^63 <;>
    by_cases ha0 : a.toNat % 2^63 = 0 <;>
    by_cases hb0 : b.toNat % 2^63 = 0 <;>
    simp [*] <;> omega

private theorem fpLe64_eq_false_iff {a b : BitVec 64}
    (ha : fpIsNaN64 a = false) (hb : fpIsNaN64 b = false) :
    fpLe64 a b = false → fpLt64 b a = true := by
  intro h
  dsimp only [fpLe64] at h
  rw [fpEq64_eq_bv, fpLt64_eq_bv, ha, hb] at h
  rw [fpLt64_eq_bv, ha, hb]
  have hae : (a == b) = (decide (a.msb = b.msb) && decide (a.toNat % 2^63 = b.toNat % 2^63)) := by
    have hal := a.isLt; have hbl := b.isLt
    have hma := bv64_toNat_msb a; have hmb := bv64_toNat_msb b
    rw [Bool.eq_iff_iff, beq_iff_eq, Bool.and_eq_true, decide_eq_true_iff, decide_eq_true_iff, ← BitVec.toNat_inj]
    cases ha_m : a.msb <;> cases hb_m : b.msb <;> simp [ha_m, hb_m] at hma hmb ⊢ <;> omega
  have h0a : ((a &&& 0x7fffffffffffffff#64) == 0#64) = decide (a.toNat % 2^63 = 0) := by
    rw [Bool.eq_iff_iff, beq_iff_eq, decide_eq_true_iff, ← BitVec.toNat_inj, bv64_and_mask63_toNat]; rfl
  have h0b : ((b &&& 0x7fffffffffffffff#64) == 0#64) = decide (b.toNat % 2^63 = 0) := by
    rw [Bool.eq_iff_iff, beq_iff_eq, decide_eq_true_iff, ← BitVec.toNat_inj, bv64_and_mask63_toNat]; rfl
  have hlt_ab : (a &&& 0x7fffffffffffffff#64).ult (b &&& 0x7fffffffffffffff#64) =
      decide (a.toNat % 2^63 < b.toNat % 2^63) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat, bv64_and_mask63_toNat]
  have hlt_ba : (b &&& 0x7fffffffffffffff#64).ult (a &&& 0x7fffffffffffffff#64) =
      decide (b.toNat % 2^63 < a.toNat % 2^63) := by
    rw [Bool.eq_iff_iff, decide_eq_true_iff, BitVec.ult_iff_lt, BitVec.lt_def, bv64_and_mask63_toNat, bv64_and_mask63_toNat]
  rw [hae] at h
  rw [h0a, h0b, hlt_ab, hlt_ba] at h ⊢
  cases ha_m : a.msb <;> cases hb_m : b.msb <;>
    by_cases hlt : a.toNat % 2^63 < b.toNat % 2^63 <;>
    by_cases hgt : b.toNat % 2^63 < a.toNat % 2^63 <;>
    by_cases heq : a.toNat % 2^63 = b.toNat % 2^63 <;>
    by_cases ha0 : a.toNat % 2^63 = 0 <;>
    by_cases hb0 : b.toNat % 2^63 = 0 <;>
    simp [ha_m, hb_m, hlt, hgt, heq, ha0, hb0] at h ⊢ <;> omega

private theorem nonfin_chain_eq (threshold bMin bMaxAbs sampleMin : BitVec 64) :
    (if (if (if (threshold >>> 52 &&& 2047#64).ule 2046#64 = true then (bMin >>> 52 &&& 2047#64).ule 2046#64 else false) = true
          then (bMaxAbs >>> 52 &&& 2047#64).ule 2046#64 else false) = true
      then (2046#64).ult (sampleMin >>> 52 &&& 2047#64)
      else ConditionHolds CondCode.HI { c := true }) =
    (!isFiniteF64 threshold || !isFiniteF64 bMin || !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin) := by
  rw [exp_ule_2046_eq_isFiniteF64, exp_ule_2046_eq_isFiniteF64, exp_ule_2046_eq_isFiniteF64,
    ult_2046_exp_eq_not_isFiniteF64]
  have hhi : ConditionHolds CondCode.HI { c := true } = true := rfl
  rw [hhi]
  cases isFiniteF64 threshold <;> cases isFiniteF64 bMin <;>
    cases isFiniteF64 bMaxAbs <;> cases isFiniteF64 sampleMin <;> rfl

/-! ## Multi-Block Machine-Code Subroutine Correctness Proofs -/

theorem isFinitePosDet_subroutineOk : IsFinitePosDetStmt := by
  refine nyxC3FpMultiSubroutineOk_of_plain "fv_bernstein_is_finite_pos_det" 0 (off := 0)
    (fun P X => nyxC3FpProg0_rebase P X) (fun _ => isFinitePosDetSpec)
    (fun _ => none) (by decide) (by decide) (by decide) fun P => ?_
  dsimp only [isFinitePosDetSpec]
  wp_entry "fv_bernstein_is_finite_pos_det" detS s0
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
  refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
    by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
  rw [pure_sepConj_of_true (by simp only [wp_norm, arm64_norm]; exact block0_hw_eq_spec detS)]
  simpa [emp_sepConj] using hm

theorem bernsteinMargin_subroutineOk : BernsteinMarginStmt := by
  refine nyxC3FpMultiSubroutineOk_of_plain "fv_bernstein_margin_f64" 1 (off := 0)
    (fun P X => nyxC3FpProg1_rebase P X) (fun _ => bernsteinMarginSpec)
    (fun _ => none) (by decide) (by decide) (by decide) fun P => ?_
  dsimp only [bernsteinMarginSpec]
  wp_entry "fv_bernstein_margin_f64" bMaxAbs s0
  wp_sym_steps
  refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
  refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
    by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
  rw [pure_sepConj_of_true (by
    simp only [wp_norm, arm64_norm, bernsteinMarginSpecF64, fpClampOne64, oneF64, marginScaleF64])]
  simpa [emp_sepConj] using hm

theorem scalarGuard_subroutineOk : ScalarGuardStmt := by
  refine nyxC3FpMultiSubroutineOk_of_plain "fv_bernstein_scalar_guard" 2 (off := 0)
    (fun P X => nyxC3FpProg2_rebase P X) (fun _ => scalarGuardSpec)
    (fun _ => none) (by decide) (by decide) (by decide) fun P => ?_
  dsimp only [scalarGuardSpec]
  wp_entry "fv_bernstein_scalar_guard" args s0
  rcases args with ⟨bMin, bMaxAbs, sampleMin, threshold, outPtr, oldLb⟩
  dsimp only at *
  wp_sym_steps
  wp_if hnonfin
  · rw [nonfin_chain_eq] at hnonfin
    have hres : bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold = (0#8, 0#64) := by
      simp [bernsteinScalarGuardF64, hnonfin]
    wp_sym_steps
    refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
    refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
      by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
    rw [pure_sepConj_of_true (by simp [hres, wp_norm, arm64_norm])]
    simpa [hres, wp_norm, arm64_norm] using hm
  · rw [nonfin_chain_eq] at hnonfin
    simp only [Bool.or_eq_true, Bool.not_eq_true', not_or, Bool.not_eq_false] at hnonfin
    rcases hnonfin with ⟨⟨⟨ht_fin, hbmin_fin⟩, hbmax_fin⟩, hsmp_fin⟩
    wp_sym_steps
    wp_if hle
    · have hle' : (fpLt64 sampleMin threshold || fpEq64 sampleMin threshold) = true := by
        simpa [fpLe64, Bool.or_comm] using hle
      have hres : bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold = (0#8, sampleMin) := by
        simp [bernsteinScalarGuardF64, ht_fin, hbmin_fin, hbmax_fin, hsmp_fin, hle']
      wp_sym_steps
      refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
      refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
        by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
      rw [pure_sepConj_of_true (by simp [hres, wp_norm, arm64_norm])]
      simpa [hres, wp_norm, arm64_norm] using hm
    · simp only [Bool.not_eq_true] at hle
      have hle' : (fpLt64 sampleMin threshold || fpEq64 sampleMin threshold) = false := by
        rw [Bool.or_comm]; exact hle
      wp_sym_steps
      wp_if hsub
      · have hsub' : fpGt64 (safeLbF64 bMin bMaxAbs) threshold = false := by
          simpa [safeLbF64, oneF64, negMarginScaleF64] using hsub
        have hslb_nn : fpIsNaN64 (safeLbF64 bMin bMaxAbs) = false :=
          fpIsNaN64_safeLbF64 hbmin_fin hbmax_fin
        have ht_nn : fpIsNaN64 threshold = false := by
          simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ht_fin; exact ht_fin.1
        have hlt : fpLt64 threshold (safeLbF64 bMin bMaxAbs) = false := by
          rw [← fpGt64_iff_fpLt64_rev hslb_nn ht_nn]
          exact hsub'
        have hres : bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold =
            (2#8, fpMinFinite64 bMin sampleMin) := by
          simp [bernsteinScalarGuardF64, ht_fin, hbmin_fin, hbmax_fin, hsmp_fin, hle', hlt]
        wp_sym_steps
        refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
        refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
          by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
        rw [pure_sepConj_of_true (by simp [hres, wp_norm, arm64_norm])]
        simpa [hres, wp_norm, arm64_norm, fpMinFinite64] using hm
      · have hsub' : fpGt64 (safeLbF64 bMin bMaxAbs) threshold = true := by
          simpa [safeLbF64, oneF64, negMarginScaleF64] using hsub
        have hslb_nn : fpIsNaN64 (safeLbF64 bMin bMaxAbs) = false :=
          fpIsNaN64_safeLbF64 hbmin_fin hbmax_fin
        have ht_nn : fpIsNaN64 threshold = false := by
          simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ht_fin; exact ht_fin.1
        have hlt : fpLt64 threshold (safeLbF64 bMin bMaxAbs) = true := by
          rw [← fpGt64_iff_fpLt64_rev hslb_nn ht_nn]
          exact hsub'
        have hres : bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold =
            (1#8, safeLbF64 bMin bMaxAbs) := by
          simp [bernsteinScalarGuardF64, ht_fin, hbmin_fin, hbmax_fin, hsmp_fin, hle', hlt]
        wp_sym_steps
        refine SepWP.done (by simp [wp_norm, arm64_norm]) (by simp [wp_norm, arm64_norm, hrun]) ?_
        refine ⟨fun hm => ?_, by simp [wp_norm, arm64_norm],
          by simp [CalleeSavedPreserved, calleeSavedVRegs, wp_norm, arm64_norm]⟩
        rw [pure_sepConj_of_true (by simp [hres, wp_norm, arm64_norm])]
        simpa [hres, wp_norm, arm64_norm, safeLbF64, oneF64, negMarginScaleF64] using hm

/-! ## Pure IEEE-754 Safety Properties -/

theorem curve3fp_nan_inf_never_certifies :
    ∀ bMin bMaxAbs sampleMin threshold : BitVec 64,
      (!isFiniteF64 bMin || !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin || !isFiniteF64 threshold) = true →
      bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold = (0#8, 0#64) := by
  intro bMin bMaxAbs sampleMin threshold h
  have h' : (!isFiniteF64 threshold || !isFiniteF64 bMin || !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin) = true := by
    cases h1 : isFiniteF64 bMin <;> cases h2 : isFiniteF64 bMaxAbs <;>
      cases h3 : isFiniteF64 sampleMin <;> cases h4 : isFiniteF64 threshold <;> simp_all
  simp [bernsteinScalarGuardF64, h']

theorem curve3fp_certify_implies_strict_margin :
    ∀ bMin bMaxAbs sampleMin threshold : BitVec 64,
      (bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold).1 = 1#8 →
      isFiniteF64 bMin = true ∧ isFiniteF64 bMaxAbs = true ∧
      isFiniteF64 sampleMin = true ∧ isFiniteF64 threshold = true ∧
      fpLt64 threshold sampleMin = true ∧
      fpLt64 threshold (safeLbF64 bMin bMaxAbs) = true ∧
      (bernsteinScalarGuardF64 bMin bMaxAbs sampleMin threshold).2 = safeLbF64 bMin bMaxAbs := by
  intro bMin bMaxAbs sampleMin threshold hcert
  dsimp only [bernsteinScalarGuardF64] at hcert ⊢
  by_cases hnf : (!isFiniteF64 threshold || !isFiniteF64 bMin || !isFiniteF64 bMaxAbs || !isFiniteF64 sampleMin) = true
  · simp [hnf] at hcert
  · simp only [hnf, Bool.false_eq_true, ↓reduceIte] at hcert ⊢
    simp only [Bool.or_eq_true, Bool.not_eq_true', not_or, Bool.not_eq_false] at hnf
    rcases hnf with ⟨⟨⟨ht_fin, hbmin_fin⟩, hbmax_fin⟩, hsmp_fin⟩
    by_cases hle : (fpLt64 sampleMin threshold || fpEq64 sampleMin threshold) = true
    · simp [hle] at hcert
    · simp only [hle, Bool.false_eq_true, ↓reduceIte] at hcert ⊢
      by_cases hlt : fpLt64 threshold (safeLbF64 bMin bMaxAbs) = true
      · have hval : (if fpLt64 threshold (safeLbF64 bMin bMaxAbs) = true then (1#8, safeLbF64 bMin bMaxAbs)
            else (2#8, fpMinFinite64 bMin sampleMin)).2 = safeLbF64 bMin bMaxAbs := by
          simp [hlt]
        have hsmp_nn : fpIsNaN64 sampleMin = false := by
          simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at hsmp_fin; exact hsmp_fin.1
        have ht_nn : fpIsNaN64 threshold = false := by
          simp only [isFiniteF64, Bool.and_eq_true, Bool.not_eq_true'] at ht_fin; exact ht_fin.1
        have hle' : fpLe64 sampleMin threshold = false := by
          dsimp only [fpLe64]; rw [Bool.or_comm]; exact Bool.eq_false_iff.mpr hle
        exact ⟨hbmin_fin, hbmax_fin, hsmp_fin, ht_fin, fpLe64_eq_false_iff hsmp_nn ht_nn hle', hlt, hval⟩
      · simp [hlt] at hcert

end
end NyxBinary.Proofs
