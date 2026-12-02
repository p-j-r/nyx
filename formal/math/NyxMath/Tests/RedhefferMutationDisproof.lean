-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Redheffer

/-!
# Track C2 Mutation Disproof (`NyxMath.Tests.RedhefferMutationDisproof`)

Disproves passivity of `redhefferStarMutated` (wrong denominator sign `1 + S22 S11`)
using a lossless 1-mode (`Fin 1`) symmetric mirror `A = B` with `r = (3 / 5) i`, `t = 4 / 5`.
-/

open NyxMath.Specs.Redheffer
open Matrix
open scoped ComplexOrder

namespace NyxMath.Tests

private noncomputable def mutatedWitnessBlock : ScatterBlock (Fin 1) (Fin 1) where
  s11 := Matrix.of fun _ _ => (3 / 5 : ℂ) * Complex.I
  s12 := Matrix.of fun _ _ => (4 / 5 : ℂ)
  s21 := Matrix.of fun _ _ => (4 / 5 : ℂ)
  s22 := Matrix.of fun _ _ => (3 / 5 : ℂ) * Complex.I

theorem redheffer_sign_mutation_disproof :
    ¬ (∀ {m : Type} [Fintype m] [DecidableEq m] (A B : ScatterBlock m m),
      A.IsUnitary → B.IsUnitary → A.Admissible B →
      IsUnit (1 + A.s22 * B.s11) → (redhefferStarMutated A B).IsPassive) := by
  intro hmut
  let A := mutatedWitnessBlock
  have hA_unitary : A.IsUnitary := by
    have hleft : A.toMatrixᴴ * A.toMatrix = 1 := by
      ext (i | i) (j | j) <;> fin_cases i <;> fin_cases j <;>
        simp [A, mutatedWitnessBlock, ScatterBlock.toMatrix, Matrix.fromBlocks_conjTranspose,
          Matrix.mul_apply]
      · ring_nf
        norm_num [Complex.I_sq]
      · ring
      · ring
      · ring_nf
        norm_num [Complex.I_sq]
    exact ⟨hleft, mul_eq_one_comm.mp hleft⟩
  have h1m : (1 - A.s22 * A.s11) 0 0 = (34 / 25 : ℂ) := by
    simp [A, mutatedWitnessBlock, Matrix.mul_apply]
    ring_nf
    norm_num [Complex.I_sq]
  have h1p : (1 + A.s22 * A.s11) 0 0 = (16 / 25 : ℂ) := by
    simp [A, mutatedWitnessBlock, Matrix.mul_apply]
    ring_nf
    norm_num [Complex.I_sq]
  have h1m_unit : IsUnit (1 - A.s22 * A.s11) := by
    rw [Matrix.isUnit_iff_isUnit_det, Matrix.det_fin_one, h1m]
    exact isUnit_iff_ne_zero.mpr (by norm_num)
  have h1p_unit : IsUnit (1 + A.s22 * A.s11) := by
    rw [Matrix.isUnit_iff_isUnit_det, Matrix.det_fin_one, h1p]
    exact isUnit_iff_ne_zero.mpr (by norm_num)
  have hadm : A.Admissible A := ⟨h1m_unit, h1m_unit⟩
  have hpass : (redhefferStarMutated A A).IsPassive :=
    hmut A A hA_unitary hA_unitary hadm h1p_unit
  have hdet_p : IsUnit (1 + A.s22 * A.s11).det := (Matrix.isUnit_iff_isUnit_det _).mp h1p_unit
  have hmul_p : ((1 + A.s22 * A.s11) * (1 + A.s22 * A.s11)⁻¹) 0 0 = 1 := by
    rw [Matrix.mul_nonsing_inv _ hdet_p, Matrix.one_apply_eq]
  have hd_val : (1 + A.s22 * A.s11)⁻¹ 0 0 = (25 / 16 : ℂ) := by
    have hmul' : (1 + A.s22 * A.s11) 0 0 * (1 + A.s22 * A.s11)⁻¹ 0 0 = 1 := by
      simpa [Matrix.mul_apply] using hmul_p
    rw [h1p] at hmul'
    linear_combination (25 / 16 : ℂ) * hmul'
  have hs11 : (redhefferStarMutated A A).s11 0 0 = (6 / 5 : ℂ) * Complex.I := by
    dsimp only [redhefferStarMutated]
    simp only [Matrix.add_apply, Matrix.mul_apply,
      Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton]
    have hs_eq : A.s11 * A.s22 = A.s22 * A.s11 := by simp [A, mutatedWitnessBlock]
    rw [hs_eq, hd_val]
    simp only [A, mutatedWitnessBlock, Matrix.of_apply]
    ring
  have hs21 : (redhefferStarMutated A A).s21 0 0 = (1 : ℂ) := by
    dsimp only [redhefferStarMutated]
    simp only [Matrix.mul_apply,
      Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton]
    rw [hd_val]
    simp only [A, mutatedWitnessBlock, Matrix.of_apply]
    norm_num
  have hdiag := hpass.diag_nonneg (i := Sum.inl 0)
  have hdiag_val :
      (1 - (redhefferStarMutated A A).toMatrixᴴ * (redhefferStarMutated A A).toMatrix)
        (Sum.inl 0) (Sum.inl 0) = ((-36 / 25 : ℝ) : ℂ) := by
    dsimp only [ScatterBlock.toMatrix]
    rw [Matrix.fromBlocks_conjTranspose, Matrix.fromBlocks_multiply]
    simp only [Matrix.sub_apply, Matrix.one_apply_eq, Matrix.fromBlocks_apply₁₁,
      Matrix.add_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, hs11, hs21]
    simp only [Complex.star_def, map_mul, map_div₀, map_ofNat, Complex.conj_I]
    ring_nf
    norm_num [Complex.I_sq]
  rw [hdiag_val, Complex.zero_le_real] at hdiag
  norm_num at hdiag

end NyxMath.Tests
