-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Redheffer
import NyxMath.Proofs.Redheffer

/-!
# Track C2 Theorems: Redheffer Star Product & `redheffer_pow` (`NyxMath.Theorems.Redheffer`)

Thin public entrypoint exposing the 9 formally verified Track C2 theorems
backed by `NyxMath.Proofs.Redheffer` (`std3` axioms only).
-/

open NyxMath.Specs.Redheffer
open NyxMath.Proofs.Redheffer
open Matrix

namespace NyxMath.Theorems

theorem redheffer_push_through_invertible
    {m2 : Type} [Fintype m2] [DecidableEq m2] (X Y : Matrix m2 m2 ℂ) :
    (IsUnit (1 - X * Y) ↔ IsUnit (1 - Y * X)) ∧
    (IsUnit (1 - X * Y) →
      X * (1 - Y * X)⁻¹ = (1 - X * Y)⁻¹ * X ∧
      Y * (1 - X * Y)⁻¹ = (1 - Y * X)⁻¹ * Y) :=
  redheffer_push_through_invertible_proof X Y

theorem redheffer_star_id_left
    {m1 m2 : Type} [Fintype m1] [Fintype m2] [DecidableEq m1] [DecidableEq m2]
    (B : ScatterBlock m1 m2) :
    (ScatterBlock.idBlock m1).Admissible B ∧ redhefferStar (ScatterBlock.idBlock m1) B = B :=
  redheffer_star_id_left_proof B

theorem redheffer_star_id_right
    {m1 m2 : Type} [Fintype m1] [Fintype m2] [DecidableEq m1] [DecidableEq m2]
    (A : ScatterBlock m1 m2) :
    A.Admissible (ScatterBlock.idBlock m2) ∧ redhefferStar A (ScatterBlock.idBlock m2) = A :=
  redheffer_star_id_right_proof A

theorem redheffer_star_wave_semantics
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3] [DecidableEq m2]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) (hadm : A.Admissible B)
    (a1 : m1 → ℂ) (b2 : m3 → ℂ) (b1 : m1 → ℂ) (a2 : m3 → ℂ) (c d : m2 → ℂ)
    (hw : WaveSystem A B a1 b2 b1 a2 c d) :
    b1 = (redhefferStar A B).s11 *ᵥ a1 + (redhefferStar A B).s12 *ᵥ b2 ∧
    a2 = (redhefferStar A B).s21 *ᵥ a1 + (redhefferStar A B).s22 *ᵥ b2 :=
  redheffer_star_wave_semantics_proof A B hadm a1 b2 b1 a2 c d hw

theorem redheffer_star_preserves_passivity
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3]
    [DecidableEq m1] [DecidableEq m2] [DecidableEq m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3)
    (hadm : A.Admissible B) (hA : A.IsPassive) (hB : B.IsPassive) :
    (redhefferStar A B).IsPassive :=
  redheffer_star_preserves_passivity_proof A B hadm hA hB

theorem redheffer_star_preserves_unitarity
    {m1 m2 m3 : Type} [Fintype m1] [Fintype m2] [Fintype m3]
    [DecidableEq m1] [DecidableEq m2] [DecidableEq m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3)
    (hadm : A.Admissible B) (hA : A.IsUnitary) (hB : B.IsUnitary) :
    (redhefferStar A B).IsUnitary :=
  redheffer_star_preserves_unitarity_proof A B hadm hA hB

theorem redheffer_star_assoc
    {m1 m2 m3 m4 : Type} [Fintype m1] [Fintype m2] [Fintype m3] [Fintype m4]
    [DecidableEq m2] [DecidableEq m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) (C : ScatterBlock m3 m4)
    (hAB : A.Admissible B) (hBC : B.Admissible C)
    (hAB_C : (redhefferStar A B).Admissible C) (hA_BC : A.Admissible (redhefferStar B C)) :
    redhefferStar (redhefferStar A B) C = redhefferStar A (redhefferStar B C) :=
  redheffer_star_assoc_proof A B C hAB hBC hAB_C hA_BC

theorem redheffer_propagation_passive
    {m : Type} [Fintype m] [DecidableEq m] (pFwd pBwd : m → ℂ)
    (hp : ∀ i, Complex.normSq (pFwd i) ≤ 1 ∧ Complex.normSq (pBwd i) ≤ 1) :
    (propagationBlock pFwd pBwd).IsPassive ∧
    ((∀ i, Complex.normSq (pFwd i) = 1 ∧ Complex.normSq (pBwd i) = 1) →
      (propagationBlock pFwd pBwd).IsUnitary) :=
  redheffer_propagation_passive_proof pFwd pBwd hp

theorem redheffer_pow_binary_eq_linear
    {m : Type} [Fintype m] [DecidableEq m]
    (B : ScatterBlock m m) (exp : ℕ) (hexp : 1 ≤ exp) (hpow : PowerAdmissible B) :
    redhefferPowBinary B exp none = some (redhefferPowLinear B exp) :=
  redheffer_pow_binary_eq_linear_proof B exp hexp hpow

end NyxMath.Theorems
