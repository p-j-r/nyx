-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Mathlib.Analysis.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.SchurComplement
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
# Track C4b Specification: Craig–Bampton SPD & Schur Complement (`NyxMath.Specs.CraigBampton`)

Role: Trusted specification (`NyxMath.Specs.*`, zero proofs/tests).
Matches `crates/nyx-analysis/src/hamiltonian.rs:652-953` (`build_linear_cb_decomposition`):
congruent capacitance reduction `Tᵀ C_tot T` and Schur-augmented port/cavity matrix
`C_tilde = [[C_port + cScale⁻¹ C_pc C_pcᵀ, C_pc], [C_pcᵀ, cScale I]]`.
-/

namespace NyxMath.Specs.CraigBampton

open Matrix

/-- Congruent reduction matrix `Tᵀ * C_tot * T` (`hamiltonian.rs:899-903`). -/
def cbCongruent {r k : Type*} [Fintype r] (Ctot : Matrix r r ℝ) (T : Matrix r k ℝ) :
    Matrix k k ℝ :=
  Tᵀ * Ctot * T

/-- Schur-augmented Craig–Bampton capacitance matrix `C_tilde` (`hamiltonian.rs:900-950`):
    top-left block adds `cScale⁻¹ * C_pc * C_pcᵀ` to `C_port` so Schur elimination recovers `C_port`. -/
noncomputable def cbBlock {J M : Type*} [Fintype J] [Fintype M] [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ) :
    Matrix (J ⊕ M) (J ⊕ M) ℝ :=
  Matrix.fromBlocks
    (Cport + (1 / cScale) • (Cpc * Cpcᵀ))
    Cpc
    Cpcᵀ
    (cScale • (1 : Matrix M M ℝ))

/-- Closed-form inverse of `cbBlock` parameterized by `Cport⁻¹`. -/
noncomputable def cbBlockInv {J M : Type*} [Fintype J] [Fintype M] [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ) :
    Matrix (J ⊕ M) (J ⊕ M) ℝ :=
  let invCp := Cport⁻¹
  let d12 := -((1 / cScale) • (invCp * Cpc))
  let d21 := -((1 / cScale) • (Cpcᵀ * invCp))
  let d22 := (1 / cScale) • (1 : Matrix M M ℝ) +
    ((1 / (cScale * cScale)) • (Cpcᵀ * invCp * Cpc))
  Matrix.fromBlocks invCp d12 d21 d22

/-- Mutated Craig–Bampton block dropping Schur compensation `+ cScale⁻¹ C_pc C_pcᵀ`. -/
noncomputable def cbBlockNoSchur {J M : Type*} [Fintype J] [Fintype M] [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ) :
    Matrix (J ⊕ M) (J ⊕ M) ℝ :=
  Matrix.fromBlocks Cport Cpc Cpcᵀ (cScale • (1 : Matrix M M ℝ))

end NyxMath.Specs.CraigBampton
