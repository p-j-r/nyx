-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Mathlib.Analysis.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Basic.Complex.Basic

/-!
# Track C4a Specification: Cayley Transform `Z → S` (`NyxMath.Specs.Cayley`)

Role: Trusted specification (`NyxMath.Specs.*`, zero proofs/tests).
Matches `crates/nyx-analysis/src/network.rs:547` (`z_to_s_matrix`):
given a `P × P` complex open-circuit impedance matrix `Z` and positive reference port
impedances `z0 : n → ℝ` (`∀ i, 0 < z0 i`), `Z_n = D^{-1/2} Z D^{-1/2}` and
`S = (Z_n - I)(Z_n + I)^{-1}`.
-/

namespace NyxMath.Specs.Cayley

open Matrix
open scoped ComplexOrder

/-- Diagonal reference normalization matrix `D^{-1/2}_{ii} = 1 / sqrt(z0_i)` as a complex matrix. -/
noncomputable def diagInvSqrt {n : Type*} [DecidableEq n] (z0 : n → ℝ) : Matrix n n ℂ :=
  Matrix.diagonal fun i => ((1 / Real.sqrt (z0 i) : ℝ) : ℂ)

/-- Port-normalized impedance matrix `Z_n = D^{-1/2} Z D^{-1/2}` (`network.rs:557`). -/
noncomputable def normalizeImpedance {n : Type*} [Fintype n] [DecidableEq n]
    (Z : Matrix n n ℂ) (z0 : n → ℝ) : Matrix n n ℂ :=
  diagInvSqrt z0 * Z * diagInvSqrt z0

/-- Linear network passivity in impedance form: `Z + Zᴴ` is Hermitian positive semidefinite. -/
def IsPassiveZ {n : Type*} [Fintype n] (Z : Matrix n n ℂ) : Prop :=
  (Z + Zᴴ).PosSemidef

/-- Lossless network in impedance form: `Zᴴ = -Z` (skew-Hermitian). -/
def IsLosslessZ {n : Type*} [Fintype n] (Z : Matrix n n ℂ) : Prop :=
  Zᴴ = -Z

/-- Scattering-matrix passivity: `I - Sᴴ S` is Hermitian positive semidefinite. -/
def IsPassiveS {n : Type*} [Fintype n] [DecidableEq n] (S : Matrix n n ℂ) : Prop :=
  (1 - Sᴴ * S).PosSemidef

/-- Scattering-matrix unitarity (lossless network): `Sᴴ S = I` and `S Sᴴ = I`. -/
def IsUnitaryS {n : Type*} [Fintype n] [DecidableEq n] (S : Matrix n n ℂ) : Prop :=
  Sᴴ * S = 1 ∧ S * Sᴴ = 1

/-- Cayley transform `S = (Z_n - I)(Z_n + I)⁻¹` matching `network.rs:559-564`. -/
noncomputable def cayleyTransform {n : Type*} [Fintype n] [DecidableEq n]
    (Z : Matrix n n ℂ) (z0 : n → ℝ) : Matrix n n ℂ :=
  let Zn := normalizeImpedance Z z0
  (Zn - 1) * (Zn + 1)⁻¹

/-- Mutated sign-flipped Cayley transform `(Z_n + I)(Z_n - I)⁻¹` for mutation disproof. -/
noncomputable def cayleyTransformMutated {n : Type*} [Fintype n] [DecidableEq n]
    (Z : Matrix n n ℂ) (z0 : n → ℝ) : Matrix n n ℂ :=
  let Zn := normalizeImpedance Z z0
  (Zn + 1) * (Zn - 1)⁻¹

end NyxMath.Specs.Cayley
