-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Redheffer

/-!
# Track C2 Proofs: Redheffer Star Product & `redheffer_pow` (`NyxMath.Proofs.Redheffer`)

Proof backing for all 9 `NyxMath.Theorems.*` Track C2 theorems using `std3` axioms only.
-/

namespace NyxMath.Proofs.Redheffer

open NyxMath.Specs.Redheffer
open Matrix
open scoped ComplexOrder

private lemma push_through_step
    {m2 : Type} [Fintype m2] [DecidableEq m2] (X Y : Matrix m2 m2 ℂ)
    (hXY : IsUnit (1 - X * Y)) :
    IsUnit (1 - Y * X) ∧
      X * (1 - Y * X)⁻¹ = (1 - X * Y)⁻¹ * X ∧
      Y * (1 - X * Y)⁻¹ = (1 - Y * X)⁻¹ * Y := by
  have hdetXY : IsUnit (1 - X * Y).det := (Matrix.isUnit_iff_isUnit_det _).mp hXY
  have hmul : (1 - X * Y) * (1 - X * Y)⁻¹ = 1 := Matrix.mul_nonsing_inv _ hdetXY
  have hmul_left : (1 - X * Y)⁻¹ * (1 - X * Y) = 1 := Matrix.nonsing_inv_mul _ hdetXY
  set D : Matrix m2 m2 ℂ := (1 - X * Y)⁻¹
  set E : Matrix m2 m2 ℂ := 1 + Y * D * X
  have hsub : D - X * Y * D = 1 := by
    simpa [sub_mul, one_mul, mul_assoc] using hmul
  have hright : (1 - Y * X) * E = 1 := by
    calc
      (1 - Y * X) * (1 + Y * D * X)
          = 1 + Y * (D - X * Y * D - 1) * X := by
            simp only [sub_mul, mul_sub, mul_add, one_mul, mul_one, mul_assoc]
            abel
      _ = 1 := by rw [hsub, sub_self, mul_zero, zero_mul, add_zero]
  have hleft : E * (1 - Y * X) = 1 := mul_eq_one_comm.mp hright
  have hYX : IsUnit (1 - Y * X) := ⟨⟨1 - Y * X, E, hright, hleft⟩, rfl⟩
  have hdetYX : IsUnit (1 - Y * X).det := (Matrix.isUnit_iff_isUnit_det _).mp hYX
  have hX : X * (1 - Y * X)⁻¹ = D * X := by
    calc
      X * (1 - Y * X)⁻¹
          = (D * (1 - X * Y)) * (X * (1 - Y * X)⁻¹) := by rw [hmul_left, one_mul]
      _ = D * (X * ((1 - Y * X) * (1 - Y * X)⁻¹)) := by
            simp only [mul_sub, sub_mul, mul_one, one_mul, mul_assoc]
      _ = D * X := by rw [Matrix.mul_nonsing_inv _ hdetYX, mul_one]
  have hY : Y * D = (1 - Y * X)⁻¹ * Y := by
    calc
      Y * D
          = ((1 - Y * X)⁻¹ * (1 - Y * X)) * (Y * D) := by
            rw [Matrix.nonsing_inv_mul _ hdetYX, one_mul]
      _ = (1 - Y * X)⁻¹ * (Y * ((1 - X * Y) * D)) := by
            simp only [mul_sub, sub_mul, mul_one, one_mul, mul_assoc]
      _ = (1 - Y * X)⁻¹ * Y := by rw [hmul, mul_one]
  exact ⟨hYX, hX, hY⟩

theorem redheffer_push_through_invertible_proof
    {m2 : Type} [Fintype m2] [DecidableEq m2] (X Y : Matrix m2 m2 ℂ) :
    (IsUnit (1 - X * Y) ↔ IsUnit (1 - Y * X)) ∧
    (IsUnit (1 - X * Y) →
      X * (1 - Y * X)⁻¹ = (1 - X * Y)⁻¹ * X ∧
      Y * (1 - X * Y)⁻¹ = (1 - Y * X)⁻¹ * Y) := by
  refine ⟨⟨fun h => (push_through_step X Y h).1, fun h => (push_through_step Y X h).1⟩, ?_⟩
  intro h
  exact (push_through_step X Y h).2

theorem redheffer_star_id_left_proof
    {m1 m2 : Type} [Fintype m1] [Fintype m2] [DecidableEq m1] [DecidableEq m2]
    (B : ScatterBlock m1 m2) :
    (ScatterBlock.idBlock m1).Admissible B ∧ redhefferStar (ScatterBlock.idBlock m1) B = B := by
  refine ⟨?_, ?_⟩
  · simp [ScatterBlock.Admissible, ScatterBlock.idBlock, isUnit_one]
  · cases B
    simp [redhefferStar, ScatterBlock.idBlock]

theorem redheffer_star_id_right_proof
    {m1 m2 : Type} [Fintype m1] [Fintype m2] [DecidableEq m1] [DecidableEq m2]
    (A : ScatterBlock m1 m2) :
    A.Admissible (ScatterBlock.idBlock m2) ∧ redhefferStar A (ScatterBlock.idBlock m2) = A := by
  refine ⟨?_, ?_⟩
  · simp [ScatterBlock.Admissible, ScatterBlock.idBlock, isUnit_one]
  · cases A
    simp [redhefferStar, ScatterBlock.idBlock]

theorem redheffer_star_wave_semantics_proof
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3] [DecidableEq m2]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) (hadm : A.Admissible B)
    (a1 : m1 → ℂ) (b2 : m3 → ℂ) (b1 : m1 → ℂ) (a2 : m3 → ℂ) (c d : m2 → ℂ)
    (hw : WaveSystem A B a1 b2 b1 a2 c d) :
    b1 = (redhefferStar A B).s11 *ᵥ a1 + (redhefferStar A B).s12 *ᵥ b2 ∧
    a2 = (redhefferStar A B).s21 *ᵥ a1 + (redhefferStar A B).s22 *ᵥ b2 := by
  rcases hw with ⟨hb1, hc, hd, ha2⟩
  have hdet1 : IsUnit (1 - A.s22 * B.s11).det := (Matrix.isUnit_iff_isUnit_det _).mp hadm.1
  have hdet2 : IsUnit (1 - B.s11 * A.s22).det := (Matrix.isUnit_iff_isUnit_det _).mp hadm.2
  set d1 : Matrix m2 m2 ℂ := (1 - A.s22 * B.s11)⁻¹
  set d2 : Matrix m2 m2 ℂ := (1 - B.s11 * A.s22)⁻¹
  have hd1_mul : d1 * (1 - A.s22 * B.s11) = 1 := Matrix.nonsing_inv_mul _ hdet1
  have hd2_mul : d2 * (1 - B.s11 * A.s22) = 1 := Matrix.nonsing_inv_mul _ hdet2
  have hc_eq : (1 - A.s22 * B.s11) *ᵥ c = A.s21 *ᵥ a1 + (A.s22 * B.s12) *ᵥ b2 := by
    rw [sub_mulVec, one_mulVec, ← mulVec_mulVec]
    calc
      c - A.s22 *ᵥ (B.s11 *ᵥ c)
          = (A.s21 *ᵥ a1 + A.s22 *ᵥ (B.s11 *ᵥ c + B.s12 *ᵥ b2)) - A.s22 *ᵥ (B.s11 *ᵥ c) := by
            rw [← hd, ← hc]
      _ = A.s21 *ᵥ a1 + (A.s22 * B.s12) *ᵥ b2 := by
            rw [mulVec_add, mulVec_mulVec, mulVec_mulVec]
            abel
  have hc_sol : c = (d1 * A.s21) *ᵥ a1 + (d1 * A.s22 * B.s12) *ᵥ b2 := by
    have h := congr_arg (d1 *ᵥ ·) hc_eq
    rw [mulVec_mulVec, hd1_mul, one_mulVec, mulVec_add, mulVec_mulVec, mulVec_mulVec,
      ← Matrix.mul_assoc d1 A.s22 B.s12] at h
    exact h
  have hd_eq : (1 - B.s11 * A.s22) *ᵥ d = (B.s11 * A.s21) *ᵥ a1 + B.s12 *ᵥ b2 := by
    rw [sub_mulVec, one_mulVec, ← mulVec_mulVec]
    calc
      d - B.s11 *ᵥ (A.s22 *ᵥ d)
          = (B.s11 *ᵥ (A.s21 *ᵥ a1 + A.s22 *ᵥ d) + B.s12 *ᵥ b2) - B.s11 *ᵥ (A.s22 *ᵥ d) := by
            rw [← hc, ← hd]
      _ = (B.s11 * A.s21) *ᵥ a1 + B.s12 *ᵥ b2 := by
            rw [mulVec_add, mulVec_mulVec]
            abel
  have hd_sol : d = (d2 * B.s11 * A.s21) *ᵥ a1 + (d2 * B.s12) *ᵥ b2 := by
    have h := congr_arg (d2 *ᵥ ·) hd_eq
    rw [mulVec_mulVec, hd2_mul, one_mulVec, mulVec_add, mulVec_mulVec, mulVec_mulVec,
      ← Matrix.mul_assoc d2 B.s11 A.s21] at h
    exact h
  constructor
  · rw [hb1, hd_sol, mulVec_add, mulVec_mulVec, mulVec_mulVec]
    simp only [redhefferStar, add_mulVec, Matrix.mul_assoc]
    abel
  · rw [ha2, hc_sol, mulVec_add, mulVec_mulVec, mulVec_mulVec]
    simp only [redhefferStar, add_mulVec, Matrix.mul_assoc]
    abel

lemma wave_system_exists
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3] [DecidableEq m2]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) (hadm : A.Admissible B)
    (a1 : m1 → ℂ) (b2 : m3 → ℂ) :
    ∃ (b1 : m1 → ℂ) (a2 : m3 → ℂ) (c d : m2 → ℂ),
      WaveSystem A B a1 b2 b1 a2 c d := by
  have hdet1 : IsUnit (1 - A.s22 * B.s11).det := (Matrix.isUnit_iff_isUnit_det _).mp hadm.1
  have hdet2 : IsUnit (1 - B.s11 * A.s22).det := (Matrix.isUnit_iff_isUnit_det _).mp hadm.2
  set d1 : Matrix m2 m2 ℂ := (1 - A.s22 * B.s11)⁻¹
  set d2 : Matrix m2 m2 ℂ := (1 - B.s11 * A.s22)⁻¹
  have hd1_mul : d1 * (1 - A.s22 * B.s11) = 1 := Matrix.nonsing_inv_mul _ hdet1
  have hd2_mul : d2 * (1 - B.s11 * A.s22) = 1 := Matrix.nonsing_inv_mul _ hdet2
  have hpush := (redheffer_push_through_invertible_proof A.s22 B.s11).2 hadm.1
  have hA22_d2 : A.s22 * d2 = d1 * A.s22 := hpush.1
  have hB11_d1 : B.s11 * d1 = d2 * B.s11 := hpush.2
  have hd1_id : 1 + d1 * A.s22 * B.s11 = d1 := by
    have h : d1 - d1 * A.s22 * B.s11 = 1 := by
      simpa [mul_sub, mul_one, mul_assoc] using hd1_mul
    calc
      1 + d1 * A.s22 * B.s11 = (d1 - d1 * A.s22 * B.s11) + d1 * A.s22 * B.s11 := by rw [h]
      _ = d1 := by abel
  have hd2_id : 1 + d2 * B.s11 * A.s22 = d2 := by
    have h : d2 - d2 * B.s11 * A.s22 = 1 := by
      simpa [mul_sub, mul_one, mul_assoc] using hd2_mul
    calc
      1 + d2 * B.s11 * A.s22 = (d2 - d2 * B.s11 * A.s22) + d2 * B.s11 * A.s22 := by rw [h]
      _ = d2 := by abel
  let c : m2 → ℂ := (d1 * A.s21) *ᵥ a1 + (d1 * A.s22 * B.s12) *ᵥ b2
  let d : m2 → ℂ := (d2 * B.s11 * A.s21) *ᵥ a1 + (d2 * B.s12) *ᵥ b2
  let b1 : m1 → ℂ := A.s11 *ᵥ a1 + A.s12 *ᵥ d
  let a2 : m3 → ℂ := B.s21 *ᵥ c + B.s22 *ᵥ b2
  refine ⟨b1, a2, c, d, rfl, ?_, ?_, rfl⟩
  · show c = A.s21 *ᵥ a1 + A.s22 *ᵥ d
    dsimp only [c, d]
    rw [mulVec_add, mulVec_mulVec, mulVec_mulVec]
    have h1 : A.s22 * (d2 * B.s11 * A.s21) = d1 * A.s22 * B.s11 * A.s21 := by
      calc
        A.s22 * (d2 * B.s11 * A.s21) = (A.s22 * d2) * B.s11 * A.s21 := by
          simp only [Matrix.mul_assoc]
        _ = (d1 * A.s22) * B.s11 * A.s21 := by rw [hA22_d2]
        _ = d1 * A.s22 * B.s11 * A.s21 := rfl
    have h2 : A.s22 * (d2 * B.s12) = d1 * A.s22 * B.s12 := by
      calc
        A.s22 * (d2 * B.s12) = (A.s22 * d2) * B.s12 := by simp only [Matrix.mul_assoc]
        _ = (d1 * A.s22) * B.s12 := by rw [hA22_d2]
    rw [h1, h2, ← add_assoc, ← add_mulVec]
    have h3 : A.s21 + d1 * A.s22 * B.s11 * A.s21 = d1 * A.s21 := by
      calc
        A.s21 + d1 * A.s22 * B.s11 * A.s21
            = (1 : Matrix m2 m2 ℂ) * A.s21 + (d1 * A.s22 * B.s11) * A.s21 := by
              rw [Matrix.one_mul]
        _ = (1 + d1 * A.s22 * B.s11) * A.s21 := by rw [← Matrix.add_mul]
        _ = d1 * A.s21 := by rw [hd1_id]
    rw [h3]
  · show d = B.s11 *ᵥ c + B.s12 *ᵥ b2
    dsimp only [c, d]
    rw [mulVec_add, mulVec_mulVec, mulVec_mulVec]
    have h1 : B.s11 * (d1 * A.s21) = d2 * B.s11 * A.s21 := by
      calc
        B.s11 * (d1 * A.s21) = (B.s11 * d1) * A.s21 := by simp only [Matrix.mul_assoc]
        _ = (d2 * B.s11) * A.s21 := by rw [hB11_d1]
    have h2 : B.s11 * (d1 * A.s22 * B.s12) = d2 * B.s11 * A.s22 * B.s12 := by
      calc
        B.s11 * (d1 * A.s22 * B.s12) = (B.s11 * d1) * A.s22 * B.s12 := by
          simp only [Matrix.mul_assoc]
        _ = (d2 * B.s11) * A.s22 * B.s12 := by rw [hB11_d1]
        _ = d2 * B.s11 * A.s22 * B.s12 := rfl
    rw [h1, h2, add_assoc, ← add_mulVec]
    have h3 : d2 * B.s11 * A.s22 * B.s12 + B.s12 = d2 * B.s12 := by
      calc
        d2 * B.s11 * A.s22 * B.s12 + B.s12
            = (d2 * B.s11 * A.s22) * B.s12 + (1 : Matrix m2 m2 ℂ) * B.s12 := by
              rw [Matrix.one_mul]
        _ = (1 + d2 * B.s11 * A.s22) * B.s12 := by rw [← Matrix.add_mul, add_comm]
        _ = d2 * B.s12 := by rw [hd2_id]
    rw [h3]

private lemma dotProduct_star_self_sub_mulVec
    {n : Type*} [Fintype n] [DecidableEq n] (M : Matrix n n ℂ) (x : n → ℂ) :
    star x ⬝ᵥ ((1 - Mᴴ * M) *ᵥ x) = star x ⬝ᵥ x - star (M *ᵥ x) ⬝ᵥ (M *ᵥ x) := by
  rw [sub_mulVec, one_mulVec, dotProduct_sub, ← mulVec_mulVec, dotProduct_mulVec,
    ← star_mulVec]

private lemma dotProduct_star_sumElim
    {mL mR : Type*} [Fintype mL] [Fintype mR] (u : mL → ℂ) (v : mR → ℂ) :
    star (Sum.elim u v) ⬝ᵥ Sum.elim u v = star u ⬝ᵥ u + star v ⬝ᵥ v := by
  simp [dotProduct, Fintype.sum_sum_type]

private lemma scatterBlock_toMatrix_mulVec
    {mL mR : Type*} [Fintype mL] [Fintype mR] (M : ScatterBlock mL mR)
    (u : mL → ℂ) (v : mR → ℂ) :
    M.toMatrix *ᵥ Sum.elim u v = Sum.elim (M.s11 *ᵥ u + M.s12 *ᵥ v) (M.s21 *ᵥ u + M.s22 *ᵥ v) := by
  dsimp only [ScatterBlock.toMatrix]
  rw [Matrix.fromBlocks_mulVec]
  rfl

private lemma sumElim_decomp
    {mL mR : Type*} (x : mL ⊕ mR → ℂ) :
    Sum.elim (x ∘ Sum.inl) (x ∘ Sum.inr) = x := by
  ext i
  rcases i with i | i <;> rfl

private lemma isPassive_ineq
    {mL mR : Type} [Fintype mL] [Fintype mR] [DecidableEq mL] [DecidableEq mR]
    (M : ScatterBlock mL mR) (hM : M.IsPassive) (u : mL → ℂ) (v : mR → ℂ) :
    star (M.s11 *ᵥ u + M.s12 *ᵥ v) ⬝ᵥ (M.s11 *ᵥ u + M.s12 *ᵥ v) +
      star (M.s21 *ᵥ u + M.s22 *ᵥ v) ⬝ᵥ (M.s21 *ᵥ u + M.s22 *ᵥ v) ≤
    star u ⬝ᵥ u + star v ⬝ᵥ v := by
  have h := hM.dotProduct_mulVec_nonneg (Sum.elim u v)
  rw [dotProduct_star_self_sub_mulVec, scatterBlock_toMatrix_mulVec,
    dotProduct_star_sumElim, dotProduct_star_sumElim] at h
  exact sub_nonneg.mp h

private lemma isPassive_of_ineq
    {mL mR : Type} [Fintype mL] [Fintype mR] [DecidableEq mL] [DecidableEq mR]
    (M : ScatterBlock mL mR)
    (hineq : ∀ (u : mL → ℂ) (v : mR → ℂ),
      star (M.s11 *ᵥ u + M.s12 *ᵥ v) ⬝ᵥ (M.s11 *ᵥ u + M.s12 *ᵥ v) +
        star (M.s21 *ᵥ u + M.s22 *ᵥ v) ⬝ᵥ (M.s21 *ᵥ u + M.s22 *ᵥ v) ≤
      star u ⬝ᵥ u + star v ⬝ᵥ v) :
    M.IsPassive := by
  have hHerm : (1 - M.toMatrixᴴ * M.toMatrix).IsHermitian :=
    isHermitian_one.sub (isHermitian_conjTranspose_mul_self M.toMatrix)
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg hHerm fun x => ?_
  rw [← sumElim_decomp x, dotProduct_star_self_sub_mulVec, scatterBlock_toMatrix_mulVec,
    dotProduct_star_sumElim, dotProduct_star_sumElim]
  exact sub_nonneg.mpr (hineq (x ∘ Sum.inl) (x ∘ Sum.inr))

theorem redheffer_star_preserves_passivity_proof
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3]
    [DecidableEq m1] [DecidableEq m2] [DecidableEq m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3)
    (hadm : A.Admissible B) (hA : A.IsPassive) (hB : B.IsPassive) :
    (redhefferStar A B).IsPassive := by
  refine isPassive_of_ineq (redhefferStar A B) fun a1 b2 => ?_
  obtain ⟨b1, a2, c, d, hw⟩ := wave_system_exists A B hadm a1 b2
  obtain ⟨hb1_star, ha2_star⟩ :=
    redheffer_star_wave_semantics_proof A B hadm a1 b2 b1 a2 c d hw
  rcases hw with ⟨hb1, hc, hd, ha2⟩
  have hAin := isPassive_ineq A hA a1 d
  rw [← hb1, ← hc] at hAin
  have hBin := isPassive_ineq B hB c b2
  rw [← hd, ← ha2] at hBin
  have hsum :
      (star b1 ⬝ᵥ b1 + star a2 ⬝ᵥ a2) + (star c ⬝ᵥ c + star d ⬝ᵥ d) ≤
        (star a1 ⬝ᵥ a1 + star b2 ⬝ᵥ b2) + (star c ⬝ᵥ c + star d ⬝ᵥ d) := by
    calc
      (star b1 ⬝ᵥ b1 + star a2 ⬝ᵥ a2) + (star c ⬝ᵥ c + star d ⬝ᵥ d)
          = (star b1 ⬝ᵥ b1 + star c ⬝ᵥ c) + (star d ⬝ᵥ d + star a2 ⬝ᵥ a2) := by abel
      _ ≤ (star a1 ⬝ᵥ a1 + star d ⬝ᵥ d) + (star c ⬝ᵥ c + star b2 ⬝ᵥ b2) :=
            add_le_add hAin hBin
      _ = (star a1 ⬝ᵥ a1 + star b2 ⬝ᵥ b2) + (star c ⬝ᵥ c + star d ⬝ᵥ d) := by abel
  rw [← hb1_star, ← ha2_star]
  exact le_of_add_le_add_right hsum

private lemma isUnitary_eq
    {mL mR : Type} [Fintype mL] [Fintype mR] [DecidableEq mL] [DecidableEq mR]
    (M : ScatterBlock mL mR) (hM : M.IsUnitary) (u : mL → ℂ) (v : mR → ℂ) :
    star (M.s11 *ᵥ u + M.s12 *ᵥ v) ⬝ᵥ (M.s11 *ᵥ u + M.s12 *ᵥ v) +
      star (M.s21 *ᵥ u + M.s22 *ᵥ v) ⬝ᵥ (M.s21 *ᵥ u + M.s22 *ᵥ v) =
    star u ⬝ᵥ u + star v ⬝ᵥ v := by
  have h0 : star (Sum.elim u v) ⬝ᵥ ((1 - M.toMatrixᴴ * M.toMatrix) *ᵥ Sum.elim u v) = 0 := by
    rw [hM.1, sub_self, zero_mulVec, dotProduct_zero]
  rw [dotProduct_star_self_sub_mulVec, scatterBlock_toMatrix_mulVec,
    dotProduct_star_sumElim, dotProduct_star_sumElim] at h0
  exact (sub_eq_zero.mp h0).symm

theorem redheffer_star_preserves_unitarity_proof
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3]
    [DecidableEq m1] [DecidableEq m2] [DecidableEq m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3)
    (hadm : A.Admissible B) (hA : A.IsUnitary) (hB : B.IsUnitary) :
    (redhefferStar A B).IsUnitary := by
  set S : Matrix (m1 ⊕ m3) (m1 ⊕ m3) ℂ := (redhefferStar A B).toMatrix
  have hquad : ∀ x : m1 ⊕ m3 → ℂ, star x ⬝ᵥ ((1 - Sᴴ * S) *ᵥ x) = 0 := by
    intro x
    set a1 := x ∘ Sum.inl
    set b2 := x ∘ Sum.inr
    obtain ⟨b1, a2, c, d, hw⟩ := wave_system_exists A B hadm a1 b2
    obtain ⟨hb1_star, ha2_star⟩ :=
      redheffer_star_wave_semantics_proof A B hadm a1 b2 b1 a2 c d hw
    rcases hw with ⟨hb1, hc, hd, ha2⟩
    have hAeq := isUnitary_eq A hA a1 d
    rw [← hb1, ← hc] at hAeq
    have hBeq := isUnitary_eq B hB c b2
    rw [← hd, ← ha2] at hBeq
    have hsum :
        (star b1 ⬝ᵥ b1 + star a2 ⬝ᵥ a2) + (star c ⬝ᵥ c + star d ⬝ᵥ d) =
          (star a1 ⬝ᵥ a1 + star b2 ⬝ᵥ b2) + (star c ⬝ᵥ c + star d ⬝ᵥ d) := by
      calc
        (star b1 ⬝ᵥ b1 + star a2 ⬝ᵥ a2) + (star c ⬝ᵥ c + star d ⬝ᵥ d)
            = (star b1 ⬝ᵥ b1 + star c ⬝ᵥ c) + (star d ⬝ᵥ d + star a2 ⬝ᵥ a2) := by abel
        _ = (star a1 ⬝ᵥ a1 + star d ⬝ᵥ d) + (star c ⬝ᵥ c + star b2 ⬝ᵥ b2) := by
              rw [hAeq, hBeq]
        _ = (star a1 ⬝ᵥ a1 + star b2 ⬝ᵥ b2) + (star c ⬝ᵥ c + star d ⬝ᵥ d) := by abel
    have hnorm : star b1 ⬝ᵥ b1 + star a2 ⬝ᵥ a2 = star a1 ⬝ᵥ a1 + star b2 ⬝ᵥ b2 :=
      add_right_cancel hsum
    have hmul : S *ᵥ Sum.elim a1 b2 = Sum.elim b1 a2 := by
      dsimp only [S]
      rw [scatterBlock_toMatrix_mulVec, ← hb1_star, ← ha2_star]
    conv_lhs => rw [← sumElim_decomp x]
    rw [dotProduct_star_self_sub_mulVec, hmul,
      dotProduct_star_sumElim, dotProduct_star_sumElim, hnorm, sub_self]
  have hHerm : (1 - Sᴴ * S).IsHermitian :=
    isHermitian_one.sub (isHermitian_conjTranspose_mul_self S)
  have hPos : (1 - Sᴴ * S).PosSemidef :=
    Matrix.PosSemidef.of_dotProduct_mulVec_nonneg hHerm fun x => by rw [hquad x]
  have hmulVec0 : ∀ x, (1 - Sᴴ * S) *ᵥ x = 0 := fun x =>
    hPos.dotProduct_mulVec_zero_iff.mp (hquad x)
  have hzero : 1 - Sᴴ * S = 0 := by
    ext i j
    have := congr_fun (hmulVec0 (Pi.single j 1)) i
    simpa using this
  have hleft : Sᴴ * S = 1 := (sub_eq_zero.mp hzero).symm
  exact ⟨hleft, mul_eq_one_comm.mp hleft⟩

theorem redheffer_star_assoc_proof
    {m1 m2 m3 m4 : Type} [Fintype m1] [Fintype m2] [Fintype m3] [Fintype m4]
    [DecidableEq m2] [DecidableEq m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) (C : ScatterBlock m3 m4)
    (hAB : A.Admissible B) (hBC : B.Admissible C)
    (hAB_C : (redhefferStar A B).Admissible C) (hA_BC : A.Admissible (redhefferStar B C)) :
    redhefferStar (redhefferStar A B) C = redhefferStar A (redhefferStar B C) := by
  let L := redhefferStar (redhefferStar A B) C
  let R := redhefferStar A (redhefferStar B C)
  have hvec : ∀ (a1 : m1 → ℂ) (b3 : m4 → ℂ),
      L.s11 *ᵥ a1 + L.s12 *ᵥ b3 = R.s11 *ᵥ a1 + R.s12 *ᵥ b3 ∧
      L.s21 *ᵥ a1 + L.s22 *ᵥ b3 = R.s21 *ᵥ a1 + R.s22 *ᵥ b3 := by
    intro a1 b3
    obtain ⟨b1, a3, c2, d2, hwAB_C⟩ := wave_system_exists (redhefferStar A B) C hAB_C a1 b3
    obtain ⟨hb1_L, ha3_L⟩ :=
      redheffer_star_wave_semantics_proof (redhefferStar A B) C hAB_C a1 b3 b1 a3 c2 d2 hwAB_C
    rcases hwAB_C with ⟨hb1_AB, hc2_AB, hd2_C, ha3_C⟩
    obtain ⟨b1_ab, c2_ab, c1, d1, hwAB⟩ := wave_system_exists A B hAB a1 d2
    obtain ⟨hb1_ab_eq, hc2_ab_eq⟩ :=
      redheffer_star_wave_semantics_proof A B hAB a1 d2 b1_ab c2_ab c1 d1 hwAB
    rcases hwAB with ⟨hb1_A, hc1_A, hd1_B, hc2_B⟩
    have hb1_eq : b1_ab = b1 := hb1_ab_eq.trans hb1_AB.symm
    have hc2_eq : c2_ab = c2 := hc2_ab_eq.trans hc2_AB.symm
    rw [hb1_eq] at hb1_A
    rw [hc2_eq] at hc2_B
    have hwBC : WaveSystem B C c1 b3 d1 a3 c2 d2 := ⟨hd1_B, hc2_B, hd2_C, ha3_C⟩
    obtain ⟨hd1_BC, ha3_BC⟩ :=
      redheffer_star_wave_semantics_proof B C hBC c1 b3 d1 a3 c2 d2 hwBC
    have hwA_BC : WaveSystem A (redhefferStar B C) a1 b3 b1 a3 c1 d1 :=
      ⟨hb1_A, hc1_A, hd1_BC, ha3_BC⟩
    obtain ⟨hb1_R, ha3_R⟩ :=
      redheffer_star_wave_semantics_proof A (redhefferStar B C) hA_BC a1 b3 b1 a3 c1 d1 hwA_BC
    exact ⟨hb1_L.symm.trans hb1_R, ha3_L.symm.trans ha3_R⟩
  have hs11 : L.s11 = R.s11 := by
    classical
    ext i j
    have h := congr_fun (hvec (Pi.single j 1) 0).1 i
    simpa [mulVec_zero, add_zero] using h
  have hs12 : L.s12 = R.s12 := by
    classical
    ext i j
    have h := congr_fun (hvec 0 (Pi.single j 1)).1 i
    simpa [mulVec_zero, zero_add] using h
  have hs21 : L.s21 = R.s21 := by
    classical
    ext i j
    have h := congr_fun (hvec (Pi.single j 1) 0).2 i
    simpa [mulVec_zero, add_zero] using h
  have hs22 : L.s22 = R.s22 := by
    classical
    ext i j
    have h := congr_fun (hvec 0 (Pi.single j 1)).2 i
    simpa [mulVec_zero, zero_add] using h
  show ScatterBlock.mk L.s11 L.s12 L.s21 L.s22 = ScatterBlock.mk R.s11 R.s12 R.s21 R.s22
  rw [hs11, hs12, hs21, hs22]

private lemma conj_mul_self_eq_normSq (z : ℂ) :
    (starRingEnd ℂ) z * z = (Complex.normSq z : ℂ) := by
  rw [mul_comm, Complex.mul_conj]

theorem redheffer_propagation_passive_proof
    {m : Type} [Fintype m] [DecidableEq m] (pFwd pBwd : m → ℂ)
    (hp : ∀ i, Complex.normSq (pFwd i) ≤ 1 ∧ Complex.normSq (pBwd i) ≤ 1) :
    (propagationBlock pFwd pBwd).IsPassive ∧
    ((∀ i, Complex.normSq (pFwd i) = 1 ∧ Complex.normSq (pBwd i) = 1) →
      (propagationBlock pFwd pBwd).IsUnitary) := by
  have hdiag :
      1 - (propagationBlock pFwd pBwd).toMatrixᴴ * (propagationBlock pFwd pBwd).toMatrix =
        Matrix.diagonal (Sum.elim (fun i => ((1 - Complex.normSq (pFwd i) : ℝ) : ℂ))
          (fun i => ((1 - Complex.normSq (pBwd i) : ℝ) : ℂ))) := by
    dsimp only [propagationBlock, ScatterBlock.toMatrix]
    rw [Matrix.fromBlocks_conjTranspose, Matrix.fromBlocks_multiply]
    simp only [conjTranspose_zero, zero_mul, mul_zero, add_zero, zero_add,
      Matrix.diagonal_conjTranspose, Matrix.diagonal_mul_diagonal]
    rw [← Matrix.fromBlocks_one]
    ext i j
    rcases i with i | i <;> rcases j with j | j
    · by_cases hij : i = j <;> simp [hij, conj_mul_self_eq_normSq]
    · simp
    · simp
    · by_cases hij : i = j <;> simp [hij, conj_mul_self_eq_normSq]
  constructor
  · dsimp only [ScatterBlock.IsPassive]
    rw [hdiag, Matrix.posSemidef_diagonal_iff]
    rintro (i | i)
    · exact Complex.zero_le_real.mpr (sub_nonneg.mpr (hp i).1)
    · exact Complex.zero_le_real.mpr (sub_nonneg.mpr (hp i).2)
  · intro hun
    have hzero :
        1 - (propagationBlock pFwd pBwd).toMatrixᴴ * (propagationBlock pFwd pBwd).toMatrix = 0 := by
      rw [hdiag]
      ext (i | i) (j | j) <;> simp [(hun _).1, (hun _).2]
    have hleft :
        (propagationBlock pFwd pBwd).toMatrixᴴ * (propagationBlock pFwd pBwd).toMatrix = 1 :=
      (sub_eq_zero.mp hzero).symm
    exact ⟨hleft, mul_eq_one_comm.mp hleft⟩

private lemma redhefferPowLinear_add
    {m : Type} [Fintype m] [DecidableEq m]
    (B : ScatterBlock m m) (hpow : PowerAdmissible B) :
    ∀ a b : ℕ, 1 ≤ a → 1 ≤ b →
      redhefferPowLinear B (a + b) =
        redhefferStar (redhefferPowLinear B a) (redhefferPowLinear B b) := by
  intro a b ha hb
  induction b, hb using Nat.le_induction with
  | base =>
    obtain ⟨a_pred, rfl⟩ : ∃ a_pred, a = a_pred + 1 := ⟨a - 1, by omega⟩
    rfl
  | succ b hb ih =>
    have hab : a + (b + 1) = (a + b) + 1 := by omega
    have h1ab : ∃ k, a + b = k + 1 := ⟨a + b - 1, by omega⟩
    obtain ⟨k, hk⟩ := h1ab
    have hstep : redhefferPowLinear B ((a + b) + 1) =
        redhefferStar (redhefferPowLinear B (a + b)) B := by
      rw [hk]
      rfl
    have hb1 : redhefferPowLinear B (b + 1) =
        redhefferStar (redhefferPowLinear B b) B := by
      obtain ⟨b_pred, rfl⟩ : ∃ b_pred, b = b_pred + 1 := ⟨b - 1, by omega⟩
      rfl
    rw [hab, hstep, ih, hb1]
    refine redheffer_star_assoc_proof
      (redhefferPowLinear B a) (redhefferPowLinear B b) B
      (hpow a b ha hb)
      (hpow b 1 hb le_rfl)
      ?_ ?_
    · rw [← ih]
      exact hpow (a + b) 1 (by omega) le_rfl
    · rw [← hb1]
      exact hpow a (b + 1) ha (by omega)

private lemma redhefferPowBinary_invariant
    {m : Type} [Fintype m] [DecidableEq m]
    (B : ScatterBlock m m) (hpow : PowerAdmissible B) :
    ∀ (k : ℕ), 1 ≤ k → ∀ (s a : ℕ) (acc : Option (ScatterBlock m m)),
      1 ≤ s →
      (a = 0 → acc = none) →
      (1 ≤ a → acc = some (redhefferPowLinear B a)) →
      redhefferPowBinary (redhefferPowLinear B s) k acc =
        some (redhefferPowLinear B (a + k * s)) := by
  intro k
  induction k using Nat.strongRecOn with
  | ind k ih =>
    intro hk s a acc hs ha0 ha1
    obtain ⟨n, rfl⟩ : ∃ n, k = n + 1 := ⟨k - 1, by omega⟩
    have hlt : (n + 1) / 2 < n + 1 := Nat.div_lt_self (Nat.succ_pos n) (by decide)
    have hsq : redhefferStar (redhefferPowLinear B s) (redhefferPowLinear B s) =
        redhefferPowLinear B (2 * s) := by
      rw [← redhefferPowLinear_add B hpow s s hs hs, two_mul]
    by_cases hmod : (n + 1) % 2 = 1
    · by_cases ha_zero : a = 0
      · subst ha_zero
        rw [ha0 rfl]
        rw [redhefferPowBinary.eq_def]
        dsimp only
        simp only [hmod, ite_true]
        by_cases hdiv : (n + 1) / 2 = 0
        · have hn0 : n = 0 := by omega
          simp only [ite_true, hn0]
          simp
        · have hdiv_pos : 1 ≤ (n + 1) / 2 := by omega
          simp only [hdiv, ite_false, hsq]
          have hrec := ih ((n + 1) / 2) hlt hdiv_pos (2 * s) s (some (redhefferPowLinear B s))
            (by omega) (fun h => by omega) (fun _ => rfl)
          have harith : s + (n + 1) / 2 * (2 * s) = 0 + (n + 1) * s := by
            have hk_eq : n + 1 = 2 * ((n + 1) / 2) + 1 := by omega
            calc
              s + (n + 1) / 2 * (2 * s) = (2 * ((n + 1) / 2) + 1) * s := by ring
              _ = 0 + (n + 1) * s := by rw [← hk_eq, zero_add]
          rw [harith] at hrec
          exact hrec
      · have ha_pos : 1 ≤ a := by omega
        rw [ha1 ha_pos]
        rw [redhefferPowBinary.eq_def]
        dsimp only
        simp only [hmod, ite_true, ← redhefferPowLinear_add B hpow a s ha_pos hs]
        by_cases hdiv : (n + 1) / 2 = 0
        · have hn0 : n = 0 := by omega
          simp only [ite_true, hn0]
          simp
        · have hdiv_pos : 1 ≤ (n + 1) / 2 := by omega
          simp only [hdiv, ite_false, hsq]
          have hrec := ih ((n + 1) / 2) hlt hdiv_pos (2 * s) (a + s)
            (some (redhefferPowLinear B (a + s))) (by omega)
            (fun h => by omega) (fun _ => rfl)
          have harith : a + s + (n + 1) / 2 * (2 * s) = a + (n + 1) * s := by
            have hk_eq : n + 1 = 2 * ((n + 1) / 2) + 1 := by omega
            calc
              a + s + (n + 1) / 2 * (2 * s) = a + (2 * ((n + 1) / 2) + 1) * s := by ring
              _ = a + (n + 1) * s := by rw [← hk_eq]
          rw [harith] at hrec
          exact hrec
    · have hdiv : (n + 1) / 2 ≠ 0 := by omega
      have hdiv_pos : 1 ≤ (n + 1) / 2 := by omega
      rw [redhefferPowBinary.eq_def]
      dsimp only
      simp only [hmod, ite_false, hdiv, hsq]
      have hrec := ih ((n + 1) / 2) hlt hdiv_pos (2 * s) a acc (by omega) ha0 ha1
      have harith : a + (n + 1) / 2 * (2 * s) = a + (n + 1) * s := by
        have hk_eq : n + 1 = 2 * ((n + 1) / 2) := by omega
        calc
          a + (n + 1) / 2 * (2 * s) = a + (2 * ((n + 1) / 2)) * s := by ring
          _ = a + (n + 1) * s := by rw [← hk_eq]
      rw [harith] at hrec
      exact hrec

theorem redheffer_pow_binary_eq_linear_proof
    {m : Type} [Fintype m] [DecidableEq m]
    (B : ScatterBlock m m) (exp : ℕ) (hexp : 1 ≤ exp) (hpow : PowerAdmissible B) :
    redhefferPowBinary B exp none = some (redhefferPowLinear B exp) := by
  have h := redhefferPowBinary_invariant B hpow exp hexp 1 0 none le_rfl
    (fun _ => rfl) (fun h1 => by omega)
  simpa [redhefferPowLinear] using h

end NyxMath.Proofs.Redheffer
