-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Bernstein3

/-!
# Synthetic Mutation Disproof for `recoverBernsteinMutated`
-/

open NyxCore.Specs.Bernstein3

namespace NyxCore.Tests

theorem bernstein3_mutation_disproof :
    ¬ (∀ (b : Fin 20 → Rat) (m : Fin 20), recoverBernsteinMutated (evalBernstein b) m = b m) := by
  intro h
  let b : Fin 20 → Rat := fun m => if m.val = 0 then (1 : Rat) else 0
  have hb_zero : ∀ k : Fin 20, k.val ≠ 0 → b k = 0 := by
    intro k hk
    dsimp only [b]
    split
    · next h => exact False.elim (hk h)
    · rfl
  have hb_pos : b 0 = 1 := by
    dsimp only [b]
    split
    · rfl
    · next h => exact False.elim (h rfl)
  have hb4 : b 4 = 0 := hb_zero 4 (by decide)
  have h4 : recoverBernsteinMutated (evalBernstein b) 4 = b 4 := h b 4
  have hmut : recoverBernsteinMutated (evalBernstein b) 4 =
      3 * evalBernstein b (lagrangeNode 4) - (3 / 2) * evalBernstein b (lagrangeNode 5) -
        (1 / 2) * evalBernstein b (lagrangeNode 0) + (1 / 3) * evalBernstein b (lagrangeNode 1) := rfl
  have heval (l : Bary) : evalBernstein b l = l.l0 * l.l0 * l.l0 := by
    have h_1  : b 1  = 0 := hb_zero 1  (by decide)
    have h_2  : b 2  = 0 := hb_zero 2  (by decide)
    have h_3  : b 3  = 0 := hb_zero 3  (by decide)
    have h_4  : b 4  = 0 := hb_zero 4  (by decide)
    have h_5  : b 5  = 0 := hb_zero 5  (by decide)
    have h_6  : b 6  = 0 := hb_zero 6  (by decide)
    have h_7  : b 7  = 0 := hb_zero 7  (by decide)
    have h_8  : b 8  = 0 := hb_zero 8  (by decide)
    have h_9  : b 9  = 0 := hb_zero 9  (by decide)
    have h_10 : b 10 = 0 := hb_zero 10 (by decide)
    have h_11 : b 11 = 0 := hb_zero 11 (by decide)
    have h_12 : b 12 = 0 := hb_zero 12 (by decide)
    have h_13 : b 13 = 0 := hb_zero 13 (by decide)
    have h_14 : b 14 = 0 := hb_zero 14 (by decide)
    have h_15 : b 15 = 0 := hb_zero 15 (by decide)
    have h_16 : b 16 = 0 := hb_zero 16 (by decide)
    have h_17 : b 17 = 0 := hb_zero 17 (by decide)
    have h_18 : b 18 = 0 := hb_zero 18 (by decide)
    have h_19 : b 19 = 0 := hb_zero 19 (by decide)
    have hbas0 : basis20 0 l = l.l0 * l.l0 * l.l0 := rfl
    dsimp only [evalBernstein]
    rw [hb_pos, h_1, h_2, h_3, h_4, h_5, h_6, h_7, h_8, h_9,
      h_10, h_11, h_12, h_13, h_14, h_15, h_16, h_17, h_18, h_19, hbas0]
    grind
  have hln0 : lagrangeNode 0 = ⟨1, 0, 0, 0⟩ := rfl
  have hln1 : lagrangeNode 1 = ⟨0, 1, 0, 0⟩ := rfl
  have hln4 : lagrangeNode 4 = ⟨2 / 3, 1 / 3, 0, 0⟩ := rfl
  have hln5 : lagrangeNode 5 = ⟨1 / 3, 2 / 3, 0, 0⟩ := rfl
  rw [hmut, heval, heval, heval, heval, hln4, hln5, hln0, hln1, hb4] at h4
  dsimp only at h4
  grind

end NyxCore.Tests
