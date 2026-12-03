-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.PragerSynge
import NyxMath.Proofs.PragerSynge

/-!
# Track C3 Theorems: Prager–Synge Hypercircle & Loewner Bounds (`NyxMath.Theorems.PragerSynge`)

Thin Rule-5 public theorem entrypoint delegating to `NyxMath.Proofs.PragerSynge`.
-/

namespace NyxMath.Theorems

open NyxMath.Specs.PragerSynge

theorem prager_synge_hypercircle
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (u_ex u_h u_tilde : H)
    (h : inner ℝ (u_h - u_ex) (u_tilde - u_ex) = 0) :
    ‖u_h - u_ex‖ ^ 2 + ‖u_tilde - u_ex‖ ^ 2 = ‖u_h - u_tilde‖ ^ 2 ∧
      ‖u_ex - (1 / 2 : ℝ) • (u_h + u_tilde)‖ ^ 2 = (1 / 4 : ℝ) * ‖u_h - u_tilde‖ ^ 2 :=
  NyxMath.Proofs.PragerSynge.prager_synge_hypercircle_proof u_ex u_h u_tilde h

theorem primal_capacitance_loewner_upper
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h : Fin n → H)
    (h_prim : PrimalOrthogonal D_ex D_h) :
    loewnerLe (cExact D_ex) (cUpper D_h) :=
  NyxMath.Proofs.PragerSynge.primal_capacitance_loewner_upper_proof D_ex D_h h_prim

theorem dual_capacitance_loewner_lower
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) (W_plus : Matrix (Fin n) (Fin n) ℝ)
    (h_prim : PrimalOrthogonal D_ex D_h)
    (h_ps : PragerSyngeOrthogonal D_ex D_h D_tilde)
    (h_w : IsSpectralSubInverse (wFlux D_tilde) W_plus) :
    (cLower (qPairing D_h D_tilde) W_plus).PosSemidef ∧
      loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex) :=
  NyxMath.Proofs.PragerSynge.dual_capacitance_loewner_lower_proof D_ex D_h D_tilde W_plus h_prim h_ps h_w

theorem capacitance_sandwich_loewner
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {n : ℕ} (D_ex D_h D_tilde : Fin n → H) (W_plus : Matrix (Fin n) (Fin n) ℝ)
    (h_prim : PrimalOrthogonal D_ex D_h)
    (h_ps : PragerSyngeOrthogonal D_ex D_h D_tilde)
    (h_w : IsSpectralSubInverse (wFlux D_tilde) W_plus) :
    loewnerLe (cLower (qPairing D_h D_tilde) W_plus) (cExact D_ex) ∧
      loewnerLe (cExact D_ex) (cUpper D_h) :=
  NyxMath.Proofs.PragerSynge.capacitance_sandwich_loewner_proof D_ex D_h D_tilde W_plus h_prim h_ps h_w

theorem capacitance_midpoint_entrywise_error_bound
    {n : ℕ} (C_low C_exact C_up : Matrix (Fin n) (Fin n) ℝ)
    (h_low : loewnerLe C_low C_exact)
    (h_up : loewnerLe C_exact C_up) :
    ∀ i j : Fin n, |cMid C_up C_low i j - C_exact i j| ≤ cErrorBound C_up C_low i j :=
  NyxMath.Proofs.PragerSynge.capacitance_midpoint_entrywise_error_bound_proof C_low C_exact C_up h_low h_up

end NyxMath.Theorems
