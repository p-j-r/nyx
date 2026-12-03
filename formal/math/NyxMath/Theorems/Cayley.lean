-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.Cayley
import NyxMath.Proofs.Cayley

/-!
# Track C4a Theorems: Cayley Transform `Z → S` (`NyxMath.Theorems.Cayley`)

Thin public entrypoint exposing the 5 Track C4a Cayley transform theorems
matching `crates/nyx-analysis/src/network.rs:547` (`z_to_s_matrix`), backed by
`NyxMath.Proofs.Cayley` (`std3` axioms only).
-/

namespace NyxMath.Theorems

open NyxMath.Specs.Cayley Matrix

/-- Normalized passive impedance satisfies `IsUnit (Zn + 1)`. -/
theorem cayley_zn_plus_one_invertible_of_passive :
    ∀ {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ),
      (∀ i, 0 < z0 i) → IsPassiveZ Z → IsUnit (normalizeImpedance Z z0 + 1) :=
  NyxMath.Proofs.Cayley.cayley_zn_plus_one_invertible_of_passive_proof

/-- Cayley factors commute whenever `A + 1` is a unit. -/
theorem cayley_commutes :
    ∀ {n : Type} [Fintype n] [DecidableEq n] (A : Matrix n n ℂ),
      IsUnit (A + 1) → (A - 1) * (A + 1)⁻¹ = (A + 1)⁻¹ * (A - 1) :=
  NyxMath.Proofs.Cayley.cayley_commutes_proof

/-- Passive impedance transforms to a passive scattering contraction `I - Sᴴ S ⪰ 0`. -/
theorem cayley_passive_contraction :
    ∀ {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ),
      (∀ i, 0 < z0 i) → IsPassiveZ Z → IsPassiveS (cayleyTransform Z z0) :=
  NyxMath.Proofs.Cayley.cayley_passive_contraction_proof

/-- Lossless impedance (`Zᴴ = -Z`) transforms to a unitary scattering matrix. -/
theorem cayley_lossless_unitary :
    ∀ {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ),
      (∀ i, 0 < z0 i) → IsLosslessZ Z → IsUnitaryS (cayleyTransform Z z0) :=
  NyxMath.Proofs.Cayley.cayley_lossless_unitary_proof

/-- Reciprocal passive impedance (`Zᵀ = Z`) transforms to a symmetric scattering matrix. -/
theorem cayley_reciprocal_symmetric :
    ∀ {n : Type} [Fintype n] [DecidableEq n] (Z : Matrix n n ℂ) (z0 : n → ℝ),
      (∀ i, 0 < z0 i) → IsPassiveZ Z → Zᵀ = Z →
        (cayleyTransform Z z0)ᵀ = cayleyTransform Z z0 :=
  NyxMath.Proofs.Cayley.cayley_reciprocal_symmetric_proof

end NyxMath.Theorems