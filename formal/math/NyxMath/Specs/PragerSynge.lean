-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Real.Sqrt

/-!
# Track C3 Specification: Prager–Synge Hypercircle & Loewner Bounds (`NyxMath.Specs.PragerSynge`)

Role: Trusted specification (`NyxMath.Specs.*`, zero proofs/tests).
Matches `crates/femcore/src/rt.rs:57-68, 1944-1990`:
multi-terminal `C_exact`, primal upper `C_up`, flux matrix `W_flux`, mixed pairing `Q`,
and eigenthresholded generalized inverse lower bound `C_low = Q W_plus Qᵀ ⪯ C_exact ⪯ C_up`,
together with entrywise midpoint error bound `delta_C_{ij}`.
-/

namespace NyxMath.Specs.PragerSynge

open Matrix

/-- Real Loewner positive-semidefinite ordering `A ⪯ B` iff `(B - A).PosSemidef`. -/
def loewnerLe {n : Type*} [Fintype n] (A B : Matrix n n ℝ) : Prop :=
  (B - A).PosSemidef

/-- Primal Galerkin orthogonality across terminals: `⟪D_h i - D_ex i, D_ex j⟫ = 0`. -/
def PrimalOrthogonal {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h : Fin n → H) : Prop :=
  ∀ i j : Fin n, inner ℝ (D_h i - D_ex i) (D_ex j) = 0

/-- Prager–Synge orthogonality of primal error to equilibrated flux error `⟪D_h i - D_ex i, D_tilde j - D_ex j⟫ = 0`. -/
def PragerSyngeOrthogonal {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) : Prop :=
  ∀ i j : Fin n, inner ℝ (D_h i - D_ex i) (D_tilde j - D_ex j) = 0

/-- Gram / energy matrix `G_{ij} = ⟪f i, g j⟫`. -/
noncomputable def gramMatrix {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (f g : Fin n → H) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun i j => inner ℝ (f i) (g j)

/-- Exact energy capacitance matrix `C_exact_{ij} = ⟪D_ex i, D_ex j⟫`. -/
noncomputable def cExact {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex : Fin n → H) : Matrix (Fin n) (Fin n) ℝ :=
  gramMatrix D_ex D_ex

/-- Primal upper bound capacitance matrix `C_up_{ij} = ⟪D_h i, D_h j⟫`. -/
noncomputable def cUpper {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_h : Fin n → H) : Matrix (Fin n) (Fin n) ℝ :=
  gramMatrix D_h D_h

/-- Dual complementary flux energy matrix `W_flux_{ij} = ⟪D_tilde i, D_tilde j⟫`. -/
noncomputable def wFlux {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_tilde : Fin n → H) : Matrix (Fin n) (Fin n) ℝ :=
  gramMatrix D_tilde D_tilde

/-- Mixed potential–flux pairing matrix `Q_{ij} = ⟪D_h i, D_tilde j⟫`. -/
noncomputable def qPairing {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_h D_tilde : Fin n → H) : Matrix (Fin n) (Fin n) ℝ :=
  gramMatrix D_h D_tilde

/-- Truncated spectral generalized inverse condition matching `rt.rs:1952-1960`:
    `W_plus` is symmetric PSD (`0 ⪯ W_plus`) and sub-idempotent under `W_flux` (`W_plus W_flux W_plus ⪯ W_plus`). -/
def IsSpectralSubInverse {n : ℕ} (W_flux W_plus : Matrix (Fin n) (Fin n) ℝ) : Prop :=
  W_plus.PosSemidef ∧ loewnerLe (W_plus * W_flux * W_plus) W_plus

/-- Lower capacitance bound `C_low = Q * W_plus * Qᵀ` (`rt.rs:1944-1966`). -/
def cLower {n : ℕ} (Q W_plus : Matrix (Fin n) (Fin n) ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  Q * W_plus * Qᵀ

/-- Complementary midpoint estimate `C_mid = (1 / 2) • (C_up + C_low)` (`rt.rs:65`). -/
noncomputable def cMid {n : ℕ} (C_up C_low : Matrix (Fin n) (Fin n) ℝ) :
    Matrix (Fin n) (Fin n) ℝ :=
  (1 / 2 : ℝ) • (C_up + C_low)

/-- Rigorous entrywise error bound `delta_C_{ij}` (`rt.rs:67`). -/
noncomputable def cErrorBound {n : ℕ} (C_up C_low : Matrix (Fin n) (Fin n) ℝ) (i j : Fin n) : ℝ :=
  (1 / 2 : ℝ) * Real.sqrt ((C_up i i - C_low i i) * (C_up j j - C_low j j))

end NyxMath.Specs.PragerSynge
