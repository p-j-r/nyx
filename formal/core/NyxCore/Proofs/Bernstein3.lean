-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Bernstein3

/-!
# Proofs for Tetrahedral Cubic Bernstein-Bézier (`NyxCore.Proofs.Bernstein3`)

Proves partition of unity, basis non-negativity, strict convex-hull lower bound,
exact 20-coefficient Lagrange-to-Bernstein inversion, and 1->8 sub-tetrahedron
simplicial covering over `Rat` with zero `sorry` and standard Lean 4 axioms only.
-/

open NyxCore.Specs.Bernstein3

namespace NyxCore.Proofs.Bernstein3

/-! ## Structural & Finite-Index Helpers -/

private theorem bary_ext {a b : Bary}
    (h0 : a.l0 = b.l0) (h1 : a.l1 = b.l1) (h2 : a.l2 = b.l2) (h3 : a.l3 = b.l3) :
    a = b := by
  cases a
  cases b
  dsimp only at h0 h1 h2 h3
  cases h0
  cases h1
  cases h2
  cases h3
  rfl

private theorem fin8_cases {P : Fin 8 → Prop}
    (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3)
    (h4 : P 4) (h5 : P 5) (h6 : P 6) (h7 : P 7)
    (c : Fin 8) : P c := by
  have hc : c.val < 8 := c.isLt
  by_cases c0 : c.val = 0
  · have hc0 : c = 0 := Fin.ext (by change c.val = _; rw [c0]; decide); rw [hc0]; exact h0
  by_cases c1 : c.val = 1
  · have hc1 : c = 1 := Fin.ext (by change c.val = _; rw [c1]; decide); rw [hc1]; exact h1
  by_cases c2 : c.val = 2
  · have hc2 : c = 2 := Fin.ext (by change c.val = _; rw [c2]; decide); rw [hc2]; exact h2
  by_cases c3 : c.val = 3
  · have hc3 : c = 3 := Fin.ext (by change c.val = _; rw [c3]; decide); rw [hc3]; exact h3
  by_cases c4 : c.val = 4
  · have hc4 : c = 4 := Fin.ext (by change c.val = _; rw [c4]; decide); rw [hc4]; exact h4
  by_cases c5 : c.val = 5
  · have hc5 : c = 5 := Fin.ext (by change c.val = _; rw [c5]; decide); rw [hc5]; exact h5
  by_cases c6 : c.val = 6
  · have hc6 : c = 6 := Fin.ext (by change c.val = _; rw [c6]; decide); rw [hc6]; exact h6
  have c7 : c.val = 7 := by omega
  have hc7 : c = 7 := Fin.ext (by change c.val = _; rw [c7]; decide); rw [hc7]; exact h7

private theorem fin20_cases {P : Fin 20 → Prop}
    (h0  : P 0)  (h1  : P 1)  (h2  : P 2)  (h3  : P 3)
    (h4  : P 4)  (h5  : P 5)  (h6  : P 6)  (h7  : P 7)
    (h8  : P 8)  (h9  : P 9)  (h10 : P 10) (h11 : P 11)
    (h12 : P 12) (h13 : P 13) (h14 : P 14) (h15 : P 15)
    (h16 : P 16) (h17 : P 17) (h18 : P 18) (h19 : P 19)
    (m : Fin 20) : P m := by
  have hm : m.val < 20 := m.isLt
  by_cases c0 : m.val = 0
  · have hm0 : m = 0 := Fin.ext (by change m.val = _; rw [c0]; decide); rw [hm0]; exact h0
  by_cases c1 : m.val = 1
  · have hm1 : m = 1 := Fin.ext (by change m.val = _; rw [c1]; decide); rw [hm1]; exact h1
  by_cases c2 : m.val = 2
  · have hm2 : m = 2 := Fin.ext (by change m.val = _; rw [c2]; decide); rw [hm2]; exact h2
  by_cases c3 : m.val = 3
  · have hm3 : m = 3 := Fin.ext (by change m.val = _; rw [c3]; decide); rw [hm3]; exact h3
  by_cases c4 : m.val = 4
  · have hm4 : m = 4 := Fin.ext (by change m.val = _; rw [c4]; decide); rw [hm4]; exact h4
  by_cases c5 : m.val = 5
  · have hm5 : m = 5 := Fin.ext (by change m.val = _; rw [c5]; decide); rw [hm5]; exact h5
  by_cases c6 : m.val = 6
  · have hm6 : m = 6 := Fin.ext (by change m.val = _; rw [c6]; decide); rw [hm6]; exact h6
  by_cases c7 : m.val = 7
  · have hm7 : m = 7 := Fin.ext (by change m.val = _; rw [c7]; decide); rw [hm7]; exact h7
  by_cases c8 : m.val = 8
  · have hm8 : m = 8 := Fin.ext (by change m.val = _; rw [c8]; decide); rw [hm8]; exact h8
  by_cases c9 : m.val = 9
  · have hm9 : m = 9 := Fin.ext (by change m.val = _; rw [c9]; decide); rw [hm9]; exact h9
  by_cases c10 : m.val = 10
  · have hm10 : m = 10 := Fin.ext (by change m.val = _; rw [c10]; decide); rw [hm10]; exact h10
  by_cases c11 : m.val = 11
  · have hm11 : m = 11 := Fin.ext (by change m.val = _; rw [c11]; decide); rw [hm11]; exact h11
  by_cases c12 : m.val = 12
  · have hm12 : m = 12 := Fin.ext (by change m.val = _; rw [c12]; decide); rw [hm12]; exact h12
  by_cases c13 : m.val = 13
  · have hm13 : m = 13 := Fin.ext (by change m.val = _; rw [c13]; decide); rw [hm13]; exact h13
  by_cases c14 : m.val = 14
  · have hm14 : m = 14 := Fin.ext (by change m.val = _; rw [c14]; decide); rw [hm14]; exact h14
  by_cases c15 : m.val = 15
  · have hm15 : m = 15 := Fin.ext (by change m.val = _; rw [c15]; decide); rw [hm15]; exact h15
  by_cases c16 : m.val = 16
  · have hm16 : m = 16 := Fin.ext (by change m.val = _; rw [c16]; decide); rw [hm16]; exact h16
  by_cases c17 : m.val = 17
  · have hm17 : m = 17 := Fin.ext (by change m.val = _; rw [c17]; decide); rw [hm17]; exact h17
  by_cases c18 : m.val = 18
  · have hm18 : m = 18 := Fin.ext (by change m.val = _; rw [c18]; decide); rw [hm18]; exact h18
  have c19 : m.val = 19 := by omega
  have hm19 : m = 19 := Fin.ext (by change m.val = _; rw [c19]; decide); rw [hm19]; exact h19

private theorem fin8_disj (c : Fin 8) :
    c = 0 ∨ c = 1 ∨ c = 2 ∨ c = 3 ∨ c = 4 ∨ c = 5 ∨ c = 6 ∨ c = 7 :=
  fin8_cases (P := fun k => k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 ∨ k = 7)
    (Or.inl rfl)
    (Or.inr (Or.inl rfl))
    (Or.inr (Or.inr (Or.inl rfl)))
    (Or.inr (Or.inr (Or.inr (Or.inl rfl))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr rfl)))))))
    c

private theorem fin20_disj (m : Fin 20) :
    m = 0 ∨ m = 1 ∨ m = 2 ∨ m = 3 ∨
    m = 4 ∨ m = 5 ∨ m = 6 ∨ m = 7 ∨
    m = 8 ∨ m = 9 ∨ m = 10 ∨ m = 11 ∨
    m = 12 ∨ m = 13 ∨ m = 14 ∨ m = 15 ∨
    m = 16 ∨ m = 17 ∨ m = 18 ∨ m = 19 :=
  fin20_cases (P := fun k =>
    k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 ∨
    k = 4 ∨ k = 5 ∨ k = 6 ∨ k = 7 ∨
    k = 8 ∨ k = 9 ∨ k = 10 ∨ k = 11 ∨
    k = 12 ∨ k = 13 ∨ k = 14 ∨ k = 15 ∨
    k = 16 ∨ k = 17 ∨ k = 18 ∨ k = 19)
    (Or.inl rfl)
    (Or.inr (Or.inl rfl))
    (Or.inr (Or.inr (Or.inl rfl)))
    (Or.inr (Or.inr (Or.inr (Or.inl rfl))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))))))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))))))))))))))))
    (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr rfl)))))))))))))))))))
    m

/-! ## Definitional Unfoldings (`rfl`) -/

private theorem basis20_0  (l : Bary) : basis20 0  l = l.l0 * l.l0 * l.l0 := rfl
private theorem basis20_1  (l : Bary) : basis20 1  l = l.l1 * l.l1 * l.l1 := rfl
private theorem basis20_2  (l : Bary) : basis20 2  l = l.l2 * l.l2 * l.l2 := rfl
private theorem basis20_3  (l : Bary) : basis20 3  l = l.l3 * l.l3 * l.l3 := rfl
private theorem basis20_4  (l : Bary) : basis20 4  l = 3 * l.l0 * l.l0 * l.l1 := rfl
private theorem basis20_5  (l : Bary) : basis20 5  l = 3 * l.l0 * l.l1 * l.l1 := rfl
private theorem basis20_6  (l : Bary) : basis20 6  l = 3 * l.l0 * l.l0 * l.l2 := rfl
private theorem basis20_7  (l : Bary) : basis20 7  l = 3 * l.l0 * l.l2 * l.l2 := rfl
private theorem basis20_8  (l : Bary) : basis20 8  l = 3 * l.l0 * l.l0 * l.l3 := rfl
private theorem basis20_9  (l : Bary) : basis20 9  l = 3 * l.l0 * l.l3 * l.l3 := rfl
private theorem basis20_10 (l : Bary) : basis20 10 l = 3 * l.l1 * l.l1 * l.l2 := rfl
private theorem basis20_11 (l : Bary) : basis20 11 l = 3 * l.l1 * l.l2 * l.l2 := rfl
private theorem basis20_12 (l : Bary) : basis20 12 l = 3 * l.l1 * l.l1 * l.l3 := rfl
private theorem basis20_13 (l : Bary) : basis20 13 l = 3 * l.l1 * l.l3 * l.l3 := rfl
private theorem basis20_14 (l : Bary) : basis20 14 l = 3 * l.l2 * l.l2 * l.l3 := rfl
private theorem basis20_15 (l : Bary) : basis20 15 l = 3 * l.l2 * l.l3 * l.l3 := rfl
private theorem basis20_16 (l : Bary) : basis20 16 l = 6 * l.l0 * l.l1 * l.l2 := rfl
private theorem basis20_17 (l : Bary) : basis20 17 l = 6 * l.l0 * l.l1 * l.l3 := rfl
private theorem basis20_18 (l : Bary) : basis20 18 l = 6 * l.l0 * l.l2 * l.l3 := rfl
private theorem basis20_19 (l : Bary) : basis20 19 l = 6 * l.l1 * l.l2 * l.l3 := rfl

private theorem lagrangeNode_0  : lagrangeNode 0  = ⟨1, 0, 0, 0⟩ := rfl
private theorem lagrangeNode_1  : lagrangeNode 1  = ⟨0, 1, 0, 0⟩ := rfl
private theorem lagrangeNode_2  : lagrangeNode 2  = ⟨0, 0, 1, 0⟩ := rfl
private theorem lagrangeNode_3  : lagrangeNode 3  = ⟨0, 0, 0, 1⟩ := rfl
private theorem lagrangeNode_4  : lagrangeNode 4  = ⟨2/3, 1/3, 0, 0⟩ := rfl
private theorem lagrangeNode_5  : lagrangeNode 5  = ⟨1/3, 2/3, 0, 0⟩ := rfl
private theorem lagrangeNode_6  : lagrangeNode 6  = ⟨2/3, 0, 1/3, 0⟩ := rfl
private theorem lagrangeNode_7  : lagrangeNode 7  = ⟨1/3, 0, 2/3, 0⟩ := rfl
private theorem lagrangeNode_8  : lagrangeNode 8  = ⟨2/3, 0, 0, 1/3⟩ := rfl
private theorem lagrangeNode_9  : lagrangeNode 9  = ⟨1/3, 0, 0, 2/3⟩ := rfl
private theorem lagrangeNode_10 : lagrangeNode 10 = ⟨0, 2/3, 1/3, 0⟩ := rfl
private theorem lagrangeNode_11 : lagrangeNode 11 = ⟨0, 1/3, 2/3, 0⟩ := rfl
private theorem lagrangeNode_12 : lagrangeNode 12 = ⟨0, 2/3, 0, 1/3⟩ := rfl
private theorem lagrangeNode_13 : lagrangeNode 13 = ⟨0, 1/3, 0, 2/3⟩ := rfl
private theorem lagrangeNode_14 : lagrangeNode 14 = ⟨0, 0, 2/3, 1/3⟩ := rfl
private theorem lagrangeNode_15 : lagrangeNode 15 = ⟨0, 0, 1/3, 2/3⟩ := rfl
private theorem lagrangeNode_16 : lagrangeNode 16 = ⟨1/3, 1/3, 1/3, 0⟩ := rfl
private theorem lagrangeNode_17 : lagrangeNode 17 = ⟨1/3, 1/3, 0, 1/3⟩ := rfl
private theorem lagrangeNode_18 : lagrangeNode 18 = ⟨1/3, 0, 1/3, 1/3⟩ := rfl
private theorem lagrangeNode_19 : lagrangeNode 19 = ⟨0, 1/3, 1/3, 1/3⟩ := rfl

private theorem refVert_0 : Bary.refVert 0 = ⟨1, 0, 0, 0⟩ := rfl
private theorem refVert_1 : Bary.refVert 1 = ⟨0, 1, 0, 0⟩ := rfl
private theorem refVert_2 : Bary.refVert 2 = ⟨0, 0, 1, 0⟩ := rfl
private theorem refVert_3 : Bary.refVert 3 = ⟨0, 0, 0, 1⟩ := rfl

private theorem subtetChildren_0 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 0 = (v0, Bary.mid v0 v1, Bary.mid v0 v2, Bary.mid v0 v3) := rfl
private theorem subtetChildren_1 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 1 = (Bary.mid v0 v1, v1, Bary.mid v1 v2, Bary.mid v1 v3) := rfl
private theorem subtetChildren_2 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 2 = (Bary.mid v0 v2, Bary.mid v1 v2, v2, Bary.mid v2 v3) := rfl
private theorem subtetChildren_3 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 3 = (Bary.mid v0 v3, Bary.mid v1 v3, Bary.mid v2 v3, v3) := rfl
private theorem subtetChildren_4 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 4 = (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v0 v2, Bary.mid v1 v2) := rfl
private theorem subtetChildren_5 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 5 = (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v1 v2, Bary.mid v1 v3) := rfl
private theorem subtetChildren_6 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 6 = (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v1 v3, Bary.mid v0 v3) := rfl
private theorem subtetChildren_7 (v0 v1 v2 v3 : Bary) :
    subtetChildren v0 v1 v2 v3 7 = (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v0 v3, Bary.mid v0 v2) := rfl

/-! ## 1. Partition of Unity -/

private theorem sumBasis20_eq_cube (l : Bary) :
    sumBasis20 l =
      (l.l0 + l.l1 + l.l2 + l.l3) * (l.l0 + l.l1 + l.l2 + l.l3) * (l.l0 + l.l1 + l.l2 + l.l3) := by
  simp only [sumBasis20, evalBernstein,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

theorem bernstein3_partition_of_unity_proof (l : Bary) (hl : l.inSimplex) :
    sumBasis20 l = 1 := by
  have hsum : l.l0 + l.l1 + l.l2 + l.l3 = 1 := hl.2.2.2.2
  rw [sumBasis20_eq_cube, hsum]
  grind

/-! ## 2. Basis Non-Negativity -/

private theorem nonneg_cube {a : Rat} (ha : 0 ≤ a) : 0 ≤ a * a * a :=
  Rat.mul_nonneg (Rat.mul_nonneg ha ha) ha

private theorem nonneg_three {a b c : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    0 ≤ 3 * a * b * c :=
  Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg (by grind : (0 : Rat) ≤ 3) ha) hb) hc

private theorem nonneg_six {a b c : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    0 ≤ 6 * a * b * c :=
  Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg (by grind : (0 : Rat) ≤ 6) ha) hb) hc

theorem bernstein3_basis_nonneg_proof (l : Bary) (hl : l.inSimplex) (m : Fin 20) :
    0 ≤ basis20 m l := by
  have h0 : 0 ≤ l.l0 := hl.1
  have h1 : 0 ≤ l.l1 := hl.2.1
  have h2 : 0 ≤ l.l2 := hl.2.2.1
  have h3 : 0 ≤ l.l3 := hl.2.2.2.1
  rcases fin20_disj m with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · rw [basis20_0];  exact nonneg_cube h0
  · rw [basis20_1];  exact nonneg_cube h1
  · rw [basis20_2];  exact nonneg_cube h2
  · rw [basis20_3];  exact nonneg_cube h3
  · rw [basis20_4];  exact nonneg_three h0 h0 h1
  · rw [basis20_5];  exact nonneg_three h0 h1 h1
  · rw [basis20_6];  exact nonneg_three h0 h0 h2
  · rw [basis20_7];  exact nonneg_three h0 h2 h2
  · rw [basis20_8];  exact nonneg_three h0 h0 h3
  · rw [basis20_9];  exact nonneg_three h0 h3 h3
  · rw [basis20_10]; exact nonneg_three h1 h1 h2
  · rw [basis20_11]; exact nonneg_three h1 h2 h2
  · rw [basis20_12]; exact nonneg_three h1 h1 h3
  · rw [basis20_13]; exact nonneg_three h1 h3 h3
  · rw [basis20_14]; exact nonneg_three h2 h2 h3
  · rw [basis20_15]; exact nonneg_three h2 h3 h3
  · rw [basis20_16]; exact nonneg_six h0 h1 h2
  · rw [basis20_17]; exact nonneg_six h0 h1 h3
  · rw [basis20_18]; exact nonneg_six h0 h2 h3
  · rw [basis20_19]; exact nonneg_six h1 h2 h3

/-! ## 3. Convex-Hull Lower Bound -/

private theorem evalBernstein_sub_const (b : Fin 20 → Rat) (τ : Rat) (l : Bary) :
    evalBernstein b l - τ * sumBasis20 l = evalBernstein (fun m => b m - τ) l := by
  simp only [evalBernstein, sumBasis20]
  grind

private theorem eq_zero_of_pos_mul_nonneg_le_zero {a w : Rat}
    (ha : 0 < a) (hw : 0 ≤ w) (haw : a * w ≤ 0) : w = 0 := by
  by_cases hzero : w = 0
  · exact hzero
  · have hwpos : 0 < w := by grind
    have hpos : 0 < a * w := Rat.mul_pos ha hwpos
    grind

private theorem term_le_zero_of_sum_le_zero
    (t : Fin 20 → Rat) (ht : ∀ m : Fin 20, 0 ≤ t m)
    (hs : t 0 + t 1 + t 2 + t 3 + t 4 + t 5 + t 6 + t 7 + t 8 + t 9 +
          t 10 + t 11 + t 12 + t 13 + t 14 + t 15 + t 16 + t 17 + t 18 + t 19 ≤ 0)
    (m : Fin 20) : t m ≤ 0 := by
  have h0  := ht 0;  have h1  := ht 1;  have h2  := ht 2;  have h3  := ht 3
  have h4  := ht 4;  have h5  := ht 5;  have h6  := ht 6;  have h7  := ht 7
  have h8  := ht 8;  have h9  := ht 9;  have h10 := ht 10; have h11 := ht 11
  have h12 := ht 12; have h13 := ht 13; have h14 := ht 14; have h15 := ht 15
  have h16 := ht 16; have h17 := ht 17; have h18 := ht 18; have h19 := ht 19
  rcases fin20_disj m with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> grind

theorem bernstein3_convex_hull_lb_proof
    (b : Fin 20 → Rat) (τ : Rat) (l : Bary) (hl : l.inSimplex)
    (hb : ∀ m : Fin 20, τ < b m) : τ < evalBernstein b l := by
  by_cases hlt : τ < evalBernstein b l
  · exact hlt
  have hsum : sumBasis20 l = 1 := bernstein3_partition_of_unity_proof l hl
  have hdiff : evalBernstein b l - τ = evalBernstein (fun m => b m - τ) l := by
    have hsub := evalBernstein_sub_const b τ l
    rw [hsum] at hsub
    grind
  have hle : evalBernstein (fun m => b m - τ) l ≤ 0 := by grind
  have hnonneg : ∀ m : Fin 20, 0 ≤ (b m - τ) * basis20 m l := fun m =>
    Rat.mul_nonneg (by have hbm : τ < b m := hb m; grind)
      (bernstein3_basis_nonneg_proof l hl m)
  have hterm_le : ∀ m : Fin 20, (b m - τ) * basis20 m l ≤ 0 := fun m =>
    term_le_zero_of_sum_le_zero (fun k => (b k - τ) * basis20 k l) hnonneg
      (by dsimp only [evalBernstein] at hle; exact hle) m
  have hzero : ∀ m : Fin 20, basis20 m l = 0 := fun m =>
    eq_zero_of_pos_mul_nonneg_le_zero (by have hbm : τ < b m := hb m; grind)
      (bernstein3_basis_nonneg_proof l hl m) (hterm_le m)
  simp only [sumBasis20, evalBernstein, hzero] at hsum
  exfalso
  grind

/-! ## 4. Exact Lagrange Inversion -/

private theorem eval_node_0 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 0) = b 0 := by
  simp only [evalBernstein, lagrangeNode_0,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_1 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 1) = b 1 := by
  simp only [evalBernstein, lagrangeNode_1,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_2 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 2) = b 2 := by
  simp only [evalBernstein, lagrangeNode_2,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_3 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 3) = b 3 := by
  simp only [evalBernstein, lagrangeNode_3,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_4 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 4) =
      b 0 * (8 / 27 : Rat) + b 1 * (1 / 27 : Rat) + b 4 * (4 / 9 : Rat) + b 5 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_4,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_5 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 5) =
      b 0 * (1 / 27 : Rat) + b 1 * (8 / 27 : Rat) + b 4 * (2 / 9 : Rat) + b 5 * (4 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_5,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_6 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 6) =
      b 0 * (8 / 27 : Rat) + b 2 * (1 / 27 : Rat) + b 6 * (4 / 9 : Rat) + b 7 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_6,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_7 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 7) =
      b 0 * (1 / 27 : Rat) + b 2 * (8 / 27 : Rat) + b 6 * (2 / 9 : Rat) + b 7 * (4 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_7,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_8 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 8) =
      b 0 * (8 / 27 : Rat) + b 3 * (1 / 27 : Rat) + b 8 * (4 / 9 : Rat) + b 9 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_8,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_9 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 9) =
      b 0 * (1 / 27 : Rat) + b 3 * (8 / 27 : Rat) + b 8 * (2 / 9 : Rat) + b 9 * (4 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_9,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_10 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 10) =
      b 1 * (8 / 27 : Rat) + b 2 * (1 / 27 : Rat) + b 10 * (4 / 9 : Rat) + b 11 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_10,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_11 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 11) =
      b 1 * (1 / 27 : Rat) + b 2 * (8 / 27 : Rat) + b 10 * (2 / 9 : Rat) + b 11 * (4 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_11,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_12 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 12) =
      b 1 * (8 / 27 : Rat) + b 3 * (1 / 27 : Rat) + b 12 * (4 / 9 : Rat) + b 13 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_12,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_13 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 13) =
      b 1 * (1 / 27 : Rat) + b 3 * (8 / 27 : Rat) + b 12 * (2 / 9 : Rat) + b 13 * (4 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_13,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_14 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 14) =
      b 2 * (8 / 27 : Rat) + b 3 * (1 / 27 : Rat) + b 14 * (4 / 9 : Rat) + b 15 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_14,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_15 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 15) =
      b 2 * (1 / 27 : Rat) + b 3 * (8 / 27 : Rat) + b 14 * (2 / 9 : Rat) + b 15 * (4 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_15,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_16 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 16) =
      b 0 * (1 / 27 : Rat) + b 1 * (1 / 27 : Rat) + b 2 * (1 / 27 : Rat) +
      b 4 * (1 / 9 : Rat) + b 5 * (1 / 9 : Rat) + b 6 * (1 / 9 : Rat) + b 7 * (1 / 9 : Rat) +
      b 10 * (1 / 9 : Rat) + b 11 * (1 / 9 : Rat) + b 16 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_16,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_17 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 17) =
      b 0 * (1 / 27 : Rat) + b 1 * (1 / 27 : Rat) + b 3 * (1 / 27 : Rat) +
      b 4 * (1 / 9 : Rat) + b 5 * (1 / 9 : Rat) + b 8 * (1 / 9 : Rat) + b 9 * (1 / 9 : Rat) +
      b 12 * (1 / 9 : Rat) + b 13 * (1 / 9 : Rat) + b 17 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_17,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_18 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 18) =
      b 0 * (1 / 27 : Rat) + b 2 * (1 / 27 : Rat) + b 3 * (1 / 27 : Rat) +
      b 6 * (1 / 9 : Rat) + b 7 * (1 / 9 : Rat) + b 8 * (1 / 9 : Rat) + b 9 * (1 / 9 : Rat) +
      b 14 * (1 / 9 : Rat) + b 15 * (1 / 9 : Rat) + b 18 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_18,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem eval_node_19 (b : Fin 20 → Rat) :
    evalBernstein b (lagrangeNode 19) =
      b 1 * (1 / 27 : Rat) + b 2 * (1 / 27 : Rat) + b 3 * (1 / 27 : Rat) +
      b 10 * (1 / 9 : Rat) + b 11 * (1 / 9 : Rat) + b 12 * (1 / 9 : Rat) + b 13 * (1 / 9 : Rat) +
      b 14 * (1 / 9 : Rat) + b 15 * (1 / 9 : Rat) + b 19 * (2 / 9 : Rat) := by
  simp only [evalBernstein, lagrangeNode_19,
    basis20_0, basis20_1, basis20_2, basis20_3,
    basis20_4, basis20_5, basis20_6, basis20_7,
    basis20_8, basis20_9, basis20_10, basis20_11,
    basis20_12, basis20_13, basis20_14, basis20_15,
    basis20_16, basis20_17, basis20_18, basis20_19]
  grind

private theorem recover_0 (eval : Bary → Rat) :
    recoverBernstein eval 0 = eval (lagrangeNode 0) := rfl
private theorem recover_1 (eval : Bary → Rat) :
    recoverBernstein eval 1 = eval (lagrangeNode 1) := rfl
private theorem recover_2 (eval : Bary → Rat) :
    recoverBernstein eval 2 = eval (lagrangeNode 2) := rfl
private theorem recover_3 (eval : Bary → Rat) :
    recoverBernstein eval 3 = eval (lagrangeNode 3) := rfl
private theorem recover_4 (eval : Bary → Rat) :
    recoverBernstein eval 4 =
      3 * eval (lagrangeNode 4) - (3/2) * eval (lagrangeNode 5) - (5/6) * eval (lagrangeNode 0) + (1/3) * eval (lagrangeNode 1) := rfl
private theorem recover_5 (eval : Bary → Rat) :
    recoverBernstein eval 5 =
      3 * eval (lagrangeNode 5) - (3/2) * eval (lagrangeNode 4) + (1/3) * eval (lagrangeNode 0) - (5/6) * eval (lagrangeNode 1) := rfl
private theorem recover_6 (eval : Bary → Rat) :
    recoverBernstein eval 6 =
      3 * eval (lagrangeNode 6) - (3/2) * eval (lagrangeNode 7) - (5/6) * eval (lagrangeNode 0) + (1/3) * eval (lagrangeNode 2) := rfl
private theorem recover_7 (eval : Bary → Rat) :
    recoverBernstein eval 7 =
      3 * eval (lagrangeNode 7) - (3/2) * eval (lagrangeNode 6) + (1/3) * eval (lagrangeNode 0) - (5/6) * eval (lagrangeNode 2) := rfl
private theorem recover_8 (eval : Bary → Rat) :
    recoverBernstein eval 8 =
      3 * eval (lagrangeNode 8) - (3/2) * eval (lagrangeNode 9) - (5/6) * eval (lagrangeNode 0) + (1/3) * eval (lagrangeNode 3) := rfl
private theorem recover_9 (eval : Bary → Rat) :
    recoverBernstein eval 9 =
      3 * eval (lagrangeNode 9) - (3/2) * eval (lagrangeNode 8) + (1/3) * eval (lagrangeNode 0) - (5/6) * eval (lagrangeNode 3) := rfl
private theorem recover_10 (eval : Bary → Rat) :
    recoverBernstein eval 10 =
      3 * eval (lagrangeNode 10) - (3/2) * eval (lagrangeNode 11) - (5/6) * eval (lagrangeNode 1) + (1/3) * eval (lagrangeNode 2) := rfl
private theorem recover_11 (eval : Bary → Rat) :
    recoverBernstein eval 11 =
      3 * eval (lagrangeNode 11) - (3/2) * eval (lagrangeNode 10) + (1/3) * eval (lagrangeNode 1) - (5/6) * eval (lagrangeNode 2) := rfl
private theorem recover_12 (eval : Bary → Rat) :
    recoverBernstein eval 12 =
      3 * eval (lagrangeNode 12) - (3/2) * eval (lagrangeNode 13) - (5/6) * eval (lagrangeNode 1) + (1/3) * eval (lagrangeNode 3) := rfl
private theorem recover_13 (eval : Bary → Rat) :
    recoverBernstein eval 13 =
      3 * eval (lagrangeNode 13) - (3/2) * eval (lagrangeNode 12) + (1/3) * eval (lagrangeNode 1) - (5/6) * eval (lagrangeNode 3) := rfl
private theorem recover_14 (eval : Bary → Rat) :
    recoverBernstein eval 14 =
      3 * eval (lagrangeNode 14) - (3/2) * eval (lagrangeNode 15) - (5/6) * eval (lagrangeNode 2) + (1/3) * eval (lagrangeNode 3) := rfl
private theorem recover_15 (eval : Bary → Rat) :
    recoverBernstein eval 15 =
      3 * eval (lagrangeNode 15) - (3/2) * eval (lagrangeNode 14) + (1/3) * eval (lagrangeNode 2) - (5/6) * eval (lagrangeNode 3) := rfl
private theorem recover_16 (eval : Bary → Rat) :
    recoverBernstein eval 16 =
      let b0 := eval (lagrangeNode 0)
      let b1 := eval (lagrangeNode 1)
      let b2 := eval (lagrangeNode 2)
      let e0a := 3 * eval (lagrangeNode 4)  - (3/2) * eval (lagrangeNode 5)  - (5/6) * b0 + (1/3) * b1
      let e0b := 3 * eval (lagrangeNode 5)  - (3/2) * eval (lagrangeNode 4)  + (1/3) * b0 - (5/6) * b1
      let e1a := 3 * eval (lagrangeNode 6)  - (3/2) * eval (lagrangeNode 7)  - (5/6) * b0 + (1/3) * b2
      let e1b := 3 * eval (lagrangeNode 7)  - (3/2) * eval (lagrangeNode 6)  + (1/3) * b0 - (5/6) * b2
      let e3a := 3 * eval (lagrangeNode 10) - (3/2) * eval (lagrangeNode 11) - (5/6) * b1 + (1/3) * b2
      let e3b := 3 * eval (lagrangeNode 11) - (3/2) * eval (lagrangeNode 10) + (1/3) * b1 - (5/6) * b2
      (27 * eval (lagrangeNode 16) - (b0 + b1 + b2) - 3 * (e0a + e0b + e1a + e1b + e3a + e3b)) / 6 := rfl
private theorem recover_17 (eval : Bary → Rat) :
    recoverBernstein eval 17 =
      let b0 := eval (lagrangeNode 0)
      let b1 := eval (lagrangeNode 1)
      let b3 := eval (lagrangeNode 3)
      let e0a := 3 * eval (lagrangeNode 4)  - (3/2) * eval (lagrangeNode 5)  - (5/6) * b0 + (1/3) * b1
      let e0b := 3 * eval (lagrangeNode 5)  - (3/2) * eval (lagrangeNode 4)  + (1/3) * b0 - (5/6) * b1
      let e2a := 3 * eval (lagrangeNode 8)  - (3/2) * eval (lagrangeNode 9)  - (5/6) * b0 + (1/3) * b3
      let e2b := 3 * eval (lagrangeNode 9)  - (3/2) * eval (lagrangeNode 8)  + (1/3) * b0 - (5/6) * b3
      let e4a := 3 * eval (lagrangeNode 12) - (3/2) * eval (lagrangeNode 13) - (5/6) * b1 + (1/3) * b3
      let e4b := 3 * eval (lagrangeNode 13) - (3/2) * eval (lagrangeNode 12) + (1/3) * b1 - (5/6) * b3
      (27 * eval (lagrangeNode 17) - (b0 + b1 + b3) - 3 * (e0a + e0b + e2a + e2b + e4a + e4b)) / 6 := rfl
private theorem recover_18 (eval : Bary → Rat) :
    recoverBernstein eval 18 =
      let b0 := eval (lagrangeNode 0)
      let b2 := eval (lagrangeNode 2)
      let b3 := eval (lagrangeNode 3)
      let e1a := 3 * eval (lagrangeNode 6)  - (3/2) * eval (lagrangeNode 7)  - (5/6) * b0 + (1/3) * b2
      let e1b := 3 * eval (lagrangeNode 7)  - (3/2) * eval (lagrangeNode 6)  + (1/3) * b0 - (5/6) * b2
      let e2a := 3 * eval (lagrangeNode 8)  - (3/2) * eval (lagrangeNode 9)  - (5/6) * b0 + (1/3) * b3
      let e2b := 3 * eval (lagrangeNode 9)  - (3/2) * eval (lagrangeNode 8)  + (1/3) * b0 - (5/6) * b3
      let e5a := 3 * eval (lagrangeNode 14) - (3/2) * eval (lagrangeNode 15) - (5/6) * b2 + (1/3) * b3
      let e5b := 3 * eval (lagrangeNode 15) - (3/2) * eval (lagrangeNode 14) + (1/3) * b2 - (5/6) * b3
      (27 * eval (lagrangeNode 18) - (b0 + b2 + b3) - 3 * (e1a + e1b + e2a + e2b + e5a + e5b)) / 6 := rfl
private theorem recover_19 (eval : Bary → Rat) :
    recoverBernstein eval 19 =
      let b1 := eval (lagrangeNode 1)
      let b2 := eval (lagrangeNode 2)
      let b3 := eval (lagrangeNode 3)
      let e3a := 3 * eval (lagrangeNode 10) - (3/2) * eval (lagrangeNode 11) - (5/6) * b1 + (1/3) * b2
      let e3b := 3 * eval (lagrangeNode 11) - (3/2) * eval (lagrangeNode 10) + (1/3) * b1 - (5/6) * b2
      let e4a := 3 * eval (lagrangeNode 12) - (3/2) * eval (lagrangeNode 13) - (5/6) * b1 + (1/3) * b3
      let e4b := 3 * eval (lagrangeNode 13) - (3/2) * eval (lagrangeNode 12) + (1/3) * b1 - (5/6) * b3
      let e5a := 3 * eval (lagrangeNode 14) - (3/2) * eval (lagrangeNode 15) - (5/6) * b2 + (1/3) * b3
      let e5b := 3 * eval (lagrangeNode 15) - (3/2) * eval (lagrangeNode 14) + (1/3) * b2 - (5/6) * b3
      (27 * eval (lagrangeNode 19) - (b1 + b2 + b3) - 3 * (e3a + e3b + e4a + e4b + e5a + e5b)) / 6 := rfl

theorem bernstein3_lagrange_inversion_exact_proof (b : Fin 20 → Rat) (m : Fin 20) :
    recoverBernstein (evalBernstein b) m = b m := by
  rcases fin20_disj m with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · rw [recover_0, eval_node_0]
  · rw [recover_1, eval_node_1]
  · rw [recover_2, eval_node_2]
  · rw [recover_3, eval_node_3]
  · rw [recover_4, eval_node_4, eval_node_5, eval_node_0, eval_node_1]; grind
  · rw [recover_5, eval_node_5, eval_node_4, eval_node_0, eval_node_1]; grind
  · rw [recover_6, eval_node_6, eval_node_7, eval_node_0, eval_node_2]; grind
  · rw [recover_7, eval_node_7, eval_node_6, eval_node_0, eval_node_2]; grind
  · rw [recover_8, eval_node_8, eval_node_9, eval_node_0, eval_node_3]; grind
  · rw [recover_9, eval_node_9, eval_node_8, eval_node_0, eval_node_3]; grind
  · rw [recover_10, eval_node_10, eval_node_11, eval_node_1, eval_node_2]; grind
  · rw [recover_11, eval_node_11, eval_node_10, eval_node_1, eval_node_2]; grind
  · rw [recover_12, eval_node_12, eval_node_13, eval_node_1, eval_node_3]; grind
  · rw [recover_13, eval_node_13, eval_node_12, eval_node_1, eval_node_3]; grind
  · rw [recover_14, eval_node_14, eval_node_15, eval_node_2, eval_node_3]; grind
  · rw [recover_15, eval_node_15, eval_node_14, eval_node_2, eval_node_3]; grind
  · rw [recover_16]
    simp only [eval_node_0, eval_node_1, eval_node_2,
      eval_node_4, eval_node_5, eval_node_6, eval_node_7,
      eval_node_10, eval_node_11, eval_node_16]
    grind
  · rw [recover_17]
    simp only [eval_node_0, eval_node_1, eval_node_3,
      eval_node_4, eval_node_5, eval_node_8, eval_node_9,
      eval_node_12, eval_node_13, eval_node_17]
    grind
  · rw [recover_18]
    simp only [eval_node_0, eval_node_2, eval_node_3,
      eval_node_6, eval_node_7, eval_node_8, eval_node_9,
      eval_node_14, eval_node_15, eval_node_18]
    grind
  · rw [recover_19]
    simp only [eval_node_1, eval_node_2, eval_node_3,
      eval_node_10, eval_node_11, eval_node_12, eval_node_13,
      eval_node_14, eval_node_15, eval_node_19]
    grind

/-! ## 5. Reference Subdivision Coverage -/

theorem bernstein3_subdivision_covers_proof (l : Bary) (hl : l.inSimplex) :
    ∃ c : Fin 8, ∃ mu : Bary, mu.inSimplex ∧
      let (a0, a1, a2, a3) :=
        subtetChildren (Bary.refVert 0) (Bary.refVert 1) (Bary.refVert 2) (Bary.refVert 3) c
      Bary.mix a0 a1 a2 a3 mu = l := by
  have hl0 : 0 ≤ l.l0 := hl.1
  have hl1 : 0 ≤ l.l1 := hl.2.1
  have hl2 : 0 ≤ l.l2 := hl.2.2.1
  have hl3 : 0 ≤ l.l3 := hl.2.2.2.1
  have hlsum : l.l0 + l.l1 + l.l2 + l.l3 = 1 := hl.2.2.2.2
  by_cases h0 : (1 : Rat) ≤ 2 * l.l0
  · refine ⟨0, ⟨2 * l.l0 - 1, 2 * l.l1, 2 * l.l2, 2 * l.l3⟩,
      ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
    rw [subtetChildren_0, refVert_0, refVert_1, refVert_2, refVert_3]
    dsimp only
    apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
  by_cases h1 : (1 : Rat) ≤ 2 * l.l1
  · refine ⟨1, ⟨2 * l.l0, 2 * l.l1 - 1, 2 * l.l2, 2 * l.l3⟩,
      ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
    rw [subtetChildren_1, refVert_0, refVert_1, refVert_2, refVert_3]
    dsimp only
    apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
  by_cases h2 : (1 : Rat) ≤ 2 * l.l2
  · refine ⟨2, ⟨2 * l.l0, 2 * l.l1, 2 * l.l2 - 1, 2 * l.l3⟩,
      ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
    rw [subtetChildren_2, refVert_0, refVert_1, refVert_2, refVert_3]
    dsimp only
    apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
  by_cases h3 : (1 : Rat) ≤ 2 * l.l3
  · refine ⟨3, ⟨2 * l.l0, 2 * l.l1, 2 * l.l2, 2 * l.l3 - 1⟩,
      ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
    rw [subtetChildren_3, refVert_0, refVert_1, refVert_2, refVert_3]
    dsimp only
    apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
  by_cases hp : (1 : Rat) ≤ 2 * (l.l0 + l.l2)
  · by_cases hq : (1 : Rat) ≤ 2 * (l.l0 + l.l3)
    · refine ⟨7, ⟨2 * l.l1, 1 - 2 * l.l0, 2 * (l.l0 + l.l3) - 1, 2 * (l.l0 + l.l2) - 1⟩,
        ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
      rw [subtetChildren_7, refVert_0, refVert_1, refVert_2, refVert_3]
      dsimp only
      apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
    · refine ⟨4, ⟨1 - 2 * l.l2, 2 * l.l3, 2 * (l.l0 + l.l2) - 1, 2 * (l.l1 + l.l2) - 1⟩,
        ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
      rw [subtetChildren_4, refVert_0, refVert_1, refVert_2, refVert_3]
      dsimp only
      apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
  · by_cases hq : (1 : Rat) ≤ 2 * (l.l0 + l.l3)
    · refine ⟨6, ⟨1 - 2 * l.l3, 2 * l.l2, 2 * (l.l1 + l.l3) - 1, 2 * (l.l0 + l.l3) - 1⟩,
        ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
      rw [subtetChildren_6, refVert_0, refVert_1, refVert_2, refVert_3]
      dsimp only
      apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind
    · refine ⟨5, ⟨2 * l.l0, 1 - 2 * l.l1, 2 * (l.l1 + l.l2) - 1, 2 * (l.l1 + l.l3) - 1⟩,
        ⟨by grind, by grind, by grind, by grind, by grind⟩, ?_⟩
      rw [subtetChildren_5, refVert_0, refVert_1, refVert_2, refVert_3]
      dsimp only
      apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind

/-! ## 6. General Affine Subdivision Step Coverage -/

private theorem mix_assoc (v0 v1 v2 v3 a0 a1 a2 a3 mu : Bary) :
    Bary.mix (Bary.mix v0 v1 v2 v3 a0) (Bary.mix v0 v1 v2 v3 a1)
      (Bary.mix v0 v1 v2 v3 a2) (Bary.mix v0 v1 v2 v3 a3) mu =
    Bary.mix v0 v1 v2 v3 (Bary.mix a0 a1 a2 a3 mu) := by
  apply bary_ext <;> simp only [Bary.mix] <;> grind

private theorem mix_mid (v0 v1 v2 v3 a b : Bary) :
    Bary.mix v0 v1 v2 v3 (Bary.mid a b) =
      Bary.mid (Bary.mix v0 v1 v2 v3 a) (Bary.mix v0 v1 v2 v3 b) := by
  apply bary_ext <;> simp only [Bary.mix, Bary.mid] <;> grind

private theorem mix_refVert_0 (v0 v1 v2 v3 : Bary) :
    Bary.mix v0 v1 v2 v3 (Bary.refVert 0) = v0 := by
  rw [refVert_0]; apply bary_ext <;> simp only [Bary.mix] <;> grind

private theorem mix_refVert_1 (v0 v1 v2 v3 : Bary) :
    Bary.mix v0 v1 v2 v3 (Bary.refVert 1) = v1 := by
  rw [refVert_1]; apply bary_ext <;> simp only [Bary.mix] <;> grind

private theorem mix_refVert_2 (v0 v1 v2 v3 : Bary) :
    Bary.mix v0 v1 v2 v3 (Bary.refVert 2) = v2 := by
  rw [refVert_2]; apply bary_ext <;> simp only [Bary.mix] <;> grind

private theorem mix_refVert_3 (v0 v1 v2 v3 : Bary) :
    Bary.mix v0 v1 v2 v3 (Bary.refVert 3) = v3 := by
  rw [refVert_3]; apply bary_ext <;> simp only [Bary.mix] <;> grind

theorem bernstein3_subdivision_step_covers_proof
    (v0 v1 v2 v3 alpha : Bary) (ha : alpha.inSimplex) :
    ∃ c : Fin 8, ∃ mu : Bary, mu.inSimplex ∧
      let (a0, a1, a2, a3) := subtetChildren v0 v1 v2 v3 c
      Bary.mix a0 a1 a2 a3 mu = Bary.mix v0 v1 v2 v3 alpha := by
  have ⟨c, mu, hmu, hcov⟩ := bernstein3_subdivision_covers_proof alpha ha
  refine ⟨c, mu, hmu, ?_⟩
  rcases fin8_disj c with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · rw [subtetChildren_0] at hcov; rw [subtetChildren_0]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_1] at hcov; rw [subtetChildren_1]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_2] at hcov; rw [subtetChildren_2]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_3] at hcov; rw [subtetChildren_3]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_4] at hcov; rw [subtetChildren_4]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_5] at hcov; rw [subtetChildren_5]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_6] at hcov; rw [subtetChildren_6]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]
  · rw [subtetChildren_7] at hcov; rw [subtetChildren_7]; dsimp only at hcov ⊢
    rw [← hcov, ← mix_assoc]; simp only [mix_mid, mix_refVert_0, mix_refVert_1, mix_refVert_2, mix_refVert_3]

/-! ## 7. Explicit Floating-Point Margin & Operator-Norm Rounding Bounds -/

theorem bernstein3_convex_hull_fp_margin_proof
    (b b_hat : Fin 20 → Rat) (τ ε : Rat) (l : Bary) (hl : l.inSimplex)
    (hdiff : ∀ m : Fin 20, b_hat m - ε ≤ b m)
    (hguard : ∀ m : Fin 20, τ + ε < b_hat m) : τ < evalBernstein b l := by
  refine bernstein3_convex_hull_lb_proof b τ l hl fun m => ?_
  have hd := hdiff m
  have hg := hguard m
  grind

private theorem recoverBernstein_sub (y1 y2 : Bary → Rat) (m : Fin 20) :
    recoverBernstein y1 m - recoverBernstein y2 m =
      recoverBernstein (fun p => y1 p - y2 p) m := by
  unfold recoverBernstein
  rcases fin20_disj m with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> dsimp only <;> grind

theorem bernstein3_lagrange_inversion_error_bound_proof
    (y y_hat : Bary → Rat) (delta : Rat) (hdelta : 0 ≤ delta)
    (hd : ∀ k : Fin 20,
      -delta ≤ y_hat (lagrangeNode k) - y (lagrangeNode k) ∧
        y_hat (lagrangeNode k) - y (lagrangeNode k) ≤ delta)
    (m : Fin 20) :
    -(10 * delta) ≤ recoverBernstein y_hat m - recoverBernstein y m ∧
      recoverBernstein y_hat m - recoverBernstein y m ≤ 10 * delta := by
  rw [recoverBernstein_sub y_hat y m]
  have h0  := hd 0;  have h1  := hd 1;  have h2  := hd 2;  have h3  := hd 3
  have h4  := hd 4;  have h5  := hd 5;  have h6  := hd 6;  have h7  := hd 7
  have h8  := hd 8;  have h9  := hd 9;  have h10 := hd 10; have h11 := hd 11
  have h12 := hd 12; have h13 := hd 13; have h14 := hd 14; have h15 := hd 15
  have h16 := hd 16; have h17 := hd 17; have h18 := hd 18; have h19 := hd 19
  unfold recoverBernstein
  rcases fin20_disj m with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    dsimp only <;> grind

end NyxCore.Proofs.Bernstein3
