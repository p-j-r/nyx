-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxMath.Specs.CraigBampton
import NyxMath.Proofs.CraigBampton

/-!
# Craig–Bampton SPD & Schur Complement Theorems (`NyxMath.Theorems.CraigBampton`)

Thin public entrypoint exposing 5 unbounded (`∀`-quantified) Track C4b theorems for
`crates/nyx-analysis/src/hamiltonian.rs:652-953` (`build_linear_cb_decomposition`) backed by
`NyxMath.Proofs.CraigBampton` (`std3` axioms only).
-/

namespace NyxMath.Theorems

open Matrix
open NyxMath.Specs.CraigBampton
open NyxMath.Proofs.CraigBampton

/--
1. **Target & Provenance:** `hamiltonian.rs:899-903` congruent capacitance reduction `Tᵀ C_tot T`.
2. **Quantified Statement:** Unbounded `∀ {r k : Type} Ctot T`, `Ctot.PosDef` and injective
   `T.mulVec` imply `(cbCongruent Ctot T).PosDef`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxMath.Tests.cb_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxMath.Tests.cb_missing_schur_mutation_disproof`.
6. **Rule 5 Status:** Signature uses only `NyxMath.Specs.CraigBampton` + Mathlib/Std/Init.
-/
theorem cb_congruence_spd {r k : Type} [Fintype r] [Fintype k]
    (Ctot : Matrix r r ℝ) (T : Matrix r k ℝ)
    (hCtot : Ctot.PosDef) (hT : Function.Injective T.mulVec) :
    (cbCongruent Ctot T).PosDef :=
  cb_congruence_spd_proof Ctot T hCtot hT

/--
1. **Target & Provenance:** `hamiltonian.rs:700-898` Craig–Bampton port/cavity basis `[T_p | T_c]`.
2. **Quantified Statement:** Unbounded `∀ {r J M : Type} B Tp Tc`, biorthogonality `Bᵀ * Tp = 1`,
   `Bᵀ * Tc = 0`, and injective `Tc.mulVec` imply injective `[Tp | Tc].mulVec`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxMath.Tests.cb_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxMath.Tests.cb_missing_schur_mutation_disproof`.
6. **Rule 5 Status:** Signature uses only `NyxMath.Specs.CraigBampton` + Mathlib/Std/Init.
-/
theorem cb_port_basis_full_rank {r J M : Type} [Fintype r] [Fintype J] [Fintype M]
    [DecidableEq J]
    (B : Matrix r J ℝ) (Tp : Matrix r J ℝ) (Tc : Matrix r M ℝ)
    (hBTp : Bᵀ * Tp = 1) (hBTc : Bᵀ * Tc = 0)
    (hTc : Function.Injective Tc.mulVec) :
    Function.Injective
      (Matrix.of (fun i (jk : J ⊕ M) => Sum.elim (Tp i) (Tc i) jk)).mulVec :=
  cb_port_basis_full_rank_proof B Tp Tc hBTp hBTc hTc

/--
1. **Target & Provenance:** `hamiltonian.rs:900-950` Schur-augmented `C_tilde` SPD property.
2. **Quantified Statement:** Unbounded `∀ {J M : Type} Cport Cpc cScale`, `Cport.PosDef` and
   `0 < cScale` imply `(cbBlock Cport Cpc cScale).PosDef`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxMath.Tests.cb_non_vacuity` (`Cport = !![4], Cpc = !![2], cScale = 5`).
5. **Mutation Disproof Pair:** `NyxMath.Tests.cb_missing_schur_mutation_disproof`.
6. **Rule 5 Status:** Signature uses only `NyxMath.Specs.CraigBampton` + Mathlib/Std/Init.
-/
theorem cb_schur_augmented_spd {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    (cbBlock Cport Cpc cScale).PosDef :=
  cb_schur_augmented_spd_proof Cport Cpc cScale hCport hcScale

/--
1. **Target & Provenance:** `hamiltonian.rs:953` exact block inverse of `C_tilde`.
2. **Quantified Statement:** Unbounded `∀ {J M : Type} Cport Cpc cScale`, `Cport.PosDef` and
   `0 < cScale` imply `cbBlock * cbBlockInv = 1 ∧ cbBlockInv * cbBlock = 1`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxMath.Tests.cb_non_vacuity`.
5. **Mutation Disproof Pair:** `NyxMath.Tests.cb_missing_schur_mutation_disproof`.
6. **Rule 5 Status:** Signature uses only `NyxMath.Specs.CraigBampton` + Mathlib/Std/Init.
-/
theorem cb_schur_block_inverse_exact {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    cbBlock Cport Cpc cScale * cbBlockInv Cport Cpc cScale = 1 ∧
      cbBlockInv Cport Cpc cScale * cbBlock Cport Cpc cScale = 1 :=
  cb_schur_block_inverse_exact_proof Cport Cpc cScale hCport hcScale

/--
1. **Target & Provenance:** `hamiltonian.rs:942-953` Schur complement port capacitance recovery.
2. **Quantified Statement:** Unbounded `∀ {J M : Type} Cport Cpc cScale`, `Cport.PosDef` and
   `0 < cScale` imply `(cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ = Cport⁻¹`.
3. **Axiom Cone:** `std3`.
4. **Non-Vacuity Witness:** `NyxMath.Tests.cb_non_vacuity` (`(cbBlock ...)⁻¹.toBlocks₁₁ 0 0 = 1/4`).
5. **Mutation Disproof Pair:** `NyxMath.Tests.cb_missing_schur_mutation_disproof`.
6. **Rule 5 Status:** Signature uses only `NyxMath.Specs.CraigBampton` + Mathlib/Std/Init.
-/
theorem cb_schur_complement_recovers_c_port {J M : Type} [Fintype J] [Fintype M]
    [DecidableEq J] [DecidableEq M]
    (Cport : Matrix J J ℝ) (Cpc : Matrix J M ℝ) (cScale : ℝ)
    (hCport : Cport.PosDef) (hcScale : 0 < cScale) :
    (cbBlock Cport Cpc cScale)⁻¹.toBlocks₁₁ = Cport⁻¹ :=
  cb_schur_complement_recovers_c_port_proof Cport Cpc cScale hCport hcScale

end NyxMath.Theorems
