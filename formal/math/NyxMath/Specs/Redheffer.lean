-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Mathlib.Analysis.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Basic.Complex.Basic

/-!
# Track C2 Specification: Redheffer Star Product & `redheffer_pow` (`NyxMath.Specs.Redheffer`)

Role: Trusted specification (`NyxMath.Specs.*`, zero proofs/tests).
Matches `crates/nyx-ems/src/eme.rs:4097-4266` (`ScatterBlock`, `propagation_block`,
`redheffer_star`, `redheffer_pow`) over exact unregularized complex blocks.
-/

namespace NyxMath.Specs.Redheffer

open Matrix
open scoped ComplexOrder

/-- Scattering block partitioned as `[S11, S12; S21, S22]` matching `eme.rs:4097-4102`. -/
structure ScatterBlock (mL mR : Type*) where
  s11 : Matrix mL mL ℂ
  s12 : Matrix mL mR ℂ
  s21 : Matrix mR mL ℂ
  s22 : Matrix mR mR ℂ

/-- Full `(mL ⊕ mR) × (mL ⊕ mR)` block scattering matrix. -/
def ScatterBlock.toMatrix {mL mR : Type*} (B : ScatterBlock mL mR) :
    Matrix (mL ⊕ mR) (mL ⊕ mR) ℂ :=
  Matrix.fromBlocks B.s11 B.s12 B.s21 B.s22

/-- Scattering passivity: `I - Bᴴ B` is Hermitian positive semidefinite. -/
def ScatterBlock.IsPassive {mL mR : Type*} [Fintype mL] [Fintype mR] [DecidableEq mL] [DecidableEq mR]
    (B : ScatterBlock mL mR) : Prop :=
  (1 - B.toMatrixᴴ * B.toMatrix).PosSemidef

/-- Scattering unitarity (lossless block): `Bᴴ B = I` and `B Bᴴ = I`. -/
def ScatterBlock.IsUnitary {mL mR : Type*} [Fintype mL] [Fintype mR] [DecidableEq mL] [DecidableEq mR]
    (B : ScatterBlock mL mR) : Prop :=
  B.toMatrixᴴ * B.toMatrix = 1 ∧ B.toMatrix * B.toMatrixᴴ = 1

/-- Internal loop well-posedness (`I - S22^A S11^B` and `I - S11^B S22^A` invertible). -/
def ScatterBlock.Admissible {m1 m2 m3 : Type*} [Fintype m2] [DecidableEq m2]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) : Prop :=
  IsUnit (1 - A.s22 * B.s11) ∧ IsUnit (1 - B.s11 * A.s22)

/-- Zero-length through-connection identity block (`S12 = S21 = I`, `S11 = S22 = 0`). -/
def ScatterBlock.idBlock (m : Type*) [DecidableEq m] : ScatterBlock m m where
  s11 := 0
  s12 := 1
  s21 := 1
  s22 := 0

/-- Diagonal modal propagation block (`eme.rs:4115-4125`): `S21 = diag(pFwd)`, `S12 = diag(pBwd)`. -/
def propagationBlock {m : Type*} [DecidableEq m] (pFwd pBwd : m → ℂ) : ScatterBlock m m where
  s11 := 0
  s12 := Matrix.diagonal pBwd
  s21 := Matrix.diagonal pFwd
  s22 := 0

/-- Exact Redheffer star product `A ⋆ B` matching `eme.rs:4141-4231` when internal loops invert. -/
noncomputable def redhefferStar {m1 m2 m3 : Type*} [Fintype m1] [Fintype m2] [Fintype m3]
    [DecidableEq m2] (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) :
    ScatterBlock m1 m3 :=
  let d1 := (1 - A.s22 * B.s11)⁻¹
  let d2 := (1 - B.s11 * A.s22)⁻¹
  { s11 := A.s11 + A.s12 * d2 * B.s11 * A.s21
    s12 := A.s12 * d2 * B.s12
    s21 := B.s21 * d1 * A.s21
    s22 := B.s22 + B.s21 * d1 * A.s22 * B.s12 }

/-- Coupled-wave relation `(b1, a2)` determined by incident `(a1, b2)` via internal waves `(c, d)`:
    `(b1, c) = A (a1, d)` and `(d, a2) = B (c, b2)`. -/
def WaveSystem {m1 m2 m3 : Type*} [Fintype m1] [Fintype m2] [Fintype m3]
    (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3)
    (a1 : m1 → ℂ) (b2 : m3 → ℂ) (b1 : m1 → ℂ) (a2 : m3 → ℂ) (c d : m2 → ℂ) : Prop :=
  b1 = A.s11 *ᵥ a1 + A.s12 *ᵥ d ∧
  c  = A.s21 *ᵥ a1 + A.s22 *ᵥ d ∧
  d  = B.s11 *ᵥ c  + B.s12 *ᵥ b2 ∧
  a2 = B.s21 *ᵥ c  + B.s22 *ᵥ b2

/-- Binary-exponentiation `while exp > 0` loop matching `eme.rs:4247-4266` (`exp ≥ 1`). -/
noncomputable def redhefferPowBinary {m : Type*} [Fintype m] [DecidableEq m]
    (base : ScatterBlock m m) : ℕ → Option (ScatterBlock m m) → Option (ScatterBlock m m)
  | 0, acc => acc
  | n + 1, acc =>
      let exp := n + 1
      let nextAcc :=
        if exp % 2 = 1 then
          match acc with
          | none => some base
          | some cur => some (redhefferStar cur base)
        else
          acc
      let expNext := exp / 2
      if expNext = 0 then nextAcc
      else redhefferPowBinary (redhefferStar base base) expNext nextAcc
termination_by exp => exp
decreasing_by
  have h1 : (n + 1) / 2 < n + 1 := Nat.div_lt_self (Nat.succ_pos n) (by decide)
  exact h1

/-- Linear `k`-fold Redheffer power (`k ≥ 1`). -/
noncomputable def redhefferPowLinear {m : Type*} [Fintype m] [DecidableEq m]
    (B : ScatterBlock m m) : ℕ → ScatterBlock m m
  | 0 => ScatterBlock.idBlock m
  | 1 => B
  | k + 1 => redhefferStar (redhefferPowLinear B k) B

/-- Admissibility for every power exponent (`∀ i j, (redhefferPowLinear B i).Admissible (redhefferPowLinear B j)`). -/
def PowerAdmissible {m : Type*} [Fintype m] [DecidableEq m] (B : ScatterBlock m m) : Prop :=
  ∀ i j : ℕ, 1 ≤ i → 1 ≤ j →
    (redhefferPowLinear B i).Admissible (redhefferPowLinear B j)

/-- Mutated Redheffer star using wrong denominator sign `1 + S22 S11` for disproof. -/
noncomputable def redhefferStarMutated {m1 m2 m3 : Type*} [Fintype m1] [Fintype m2] [Fintype m3]
    [DecidableEq m2] (A : ScatterBlock m1 m2) (B : ScatterBlock m2 m3) :
    ScatterBlock m1 m3 :=
  let d1 := (1 + A.s22 * B.s11)⁻¹
  let d2 := (1 + B.s11 * A.s22)⁻¹
  { s11 := A.s11 + A.s12 * d2 * B.s11 * A.s21
    s12 := A.s12 * d2 * B.s12
    s21 := B.s21 * d1 * A.s21
    s22 := B.s22 + B.s21 * d1 * A.s22 * B.s12 }

end NyxMath.Specs.Redheffer
