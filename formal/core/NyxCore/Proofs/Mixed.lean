-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

import NyxCore.Specs.Mixed

/-!
# Mixed-Cell $S_3$ / $D_4$ Face Canonicalization Proofs (`NyxCore.Proofs.Mixed`)

Mathlib-free core Lean 4 proofs for `NyxCore.Specs.Mixed` (`std3` axioms only).
-/

namespace NyxCore.Proofs.Mixed

open NyxCore.Specs.Mixed

private theorem ite_then_of_pos {c : Prop} [Decidable c] (hc : c) {α : Sort _} (t e : α) :
    (if c then t else e) = t := by
  split
  · rfl
  · rename_i nhc
    exact False.elim (nhc hc)

private theorem ite_else_of_neg {c : Prop} [Decidable c] (hc : ¬ c) {α : Sort _} (t e : α) :
    (if c then t else e) = e := by
  split
  · rename_i h
    exact False.elim (hc h)
  · rfl

private theorem dec_and_true {p q : Prop} [instP : Decidable p] [instQ : Decidable q]
    (h : (decide p && decide q) = true) : p ∧ q := by
  cases instP with
  | isFalse _ => cases h
  | isTrue hp =>
    cases instQ with
    | isFalse _ => cases h
    | isTrue hq => exact ⟨hp, hq⟩

private theorem not_dec_and_true {p q : Prop} [instP : Decidable p] [instQ : Decidable q]
    (h : ¬ ((decide p && decide q) = true)) : ¬ (p ∧ q) := by
  intro ⟨hp, hq⟩
  apply h
  cases instP with
  | isFalse np => exact False.elim (np hp)
  | isTrue _ =>
    cases instQ with
    | isFalse nq => exact False.elim (nq hq)
    | isTrue _ => rfl

private theorem dec_and3_true {p q r : Prop}
    [instP : Decidable p] [instQ : Decidable q] [instR : Decidable r]
    (h : (decide p && decide q && decide r) = true) : p ∧ q ∧ r := by
  cases instP with
  | isFalse _ => cases h
  | isTrue hp =>
    cases instQ with
    | isFalse _ => cases h
    | isTrue hq =>
      cases instR with
      | isFalse _ => cases h
      | isTrue hr => exact ⟨hp, hq, hr⟩

private theorem not_dec_and3_true {p q r : Prop}
    [instP : Decidable p] [instQ : Decidable q] [instR : Decidable r]
    (h : ¬ ((decide p && decide q && decide r) = true)) : ¬ (p ∧ q ∧ r) := by
  intro ⟨hp, hq, hr⟩
  apply h
  cases instP with
  | isFalse np => exact False.elim (np hp)
  | isTrue _ =>
    cases instQ with
    | isFalse nq => exact False.elim (nq hq)
    | isTrue _ =>
      cases instR with
      | isFalse nr => exact False.elim (nr hr)
      | isTrue _ => rfl

private theorem ui32_eq_of_toNat_eq {a b : UInt32} (h : a.toNat = b.toNat) : a = b := by
  cases a with | ofBitVec ab =>
  cases ab with | ofFin af =>
  cases af with | mk av _ =>
  cases b with | ofBitVec bb =>
  cases bb with | ofFin bf =>
  cases bf with | mk bv _ =>
  have heq : av = bv := h
  subst heq
  rfl

private theorem ui8_eq_of_toNat_eq {a b : UInt8} (h : a.toNat = b.toNat) : a = b := by
  cases a with | ofBitVec ab =>
  cases ab with | ofFin af =>
  cases af with | mk av _ =>
  cases b with | ofBitVec bb =>
  cases bb with | ofFin bf =>
  cases bf with | mk bv _ =>
  have heq : av = bv := h
  subst heq
  rfl

private theorem ui8_lt_six_cases (p : UInt8) (hp : p < 6) :
    p = 0 ∨ p = 1 ∨ p = 2 ∨ p = 3 ∨ p = 4 ∨ p = 5 := by
  have hpNat : p.toNat < (6 : UInt8).toNat := UInt8.lt_iff_toNat_lt.mp hp
  have h_six : (6 : UInt8).toNat = 6 := rfl
  rw [h_six] at hpNat
  have hcases :
      p.toNat = 0 ∨ p.toNat = 1 ∨ p.toNat = 2 ∨ p.toNat = 3 ∨ p.toNat = 4 ∨ p.toNat = 5 := by
    omega
  rcases hcases with h | h | h | h | h | h
  · exact Or.inl (ui8_eq_of_toNat_eq h)
  · exact Or.inr (Or.inl (ui8_eq_of_toNat_eq h))
  · exact Or.inr (Or.inr (Or.inl (ui8_eq_of_toNat_eq h)))
  · exact Or.inr (Or.inr (Or.inr (Or.inl (ui8_eq_of_toNat_eq h))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl (ui8_eq_of_toNat_eq h)))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (ui8_eq_of_toNat_eq h)))))

private theorem ui8_and_three_lt_four (d : UInt8) : (d &&& (3 : UInt8)).toNat < 4 := by
  have h : (d &&& (3 : UInt8)).toNat = d.toBitVec.toNat &&& (3 : UInt8).toBitVec.toNat := by
    change (d.toBitVec &&& (3 : UInt8).toBitVec).toNat = _
    exact BitVec.toNat_and d.toBitVec (3 : UInt8).toBitVec
  rw [h]
  exact Nat.and_lt_two_pow d.toBitVec.toNat (n := 2) (by decide +kernel)

private theorem d3Apply_0 (v0 v1 v2 : UInt32) : d3Apply 0 v0 v1 v2 = (v0, v1, v2) := rfl
private theorem d3Apply_1 (v0 v1 v2 : UInt32) : d3Apply 1 v0 v1 v2 = (v0, v2, v1) := rfl
private theorem d3Apply_2 (v0 v1 v2 : UInt32) : d3Apply 2 v0 v1 v2 = (v1, v0, v2) := rfl
private theorem d3Apply_3 (v0 v1 v2 : UInt32) : d3Apply 3 v0 v1 v2 = (v1, v2, v0) := rfl
private theorem d3Apply_4 (v0 v1 v2 : UInt32) : d3Apply 4 v0 v1 v2 = (v2, v0, v1) := rfl
private theorem d3Apply_5 (v0 v1 v2 : UInt32) : d3Apply 5 v0 v1 v2 = (v2, v1, v0) := rfl

private theorem d4_code_0 : (UInt8.ofNat 0 ||| ((0 : UInt8) <<< 2)) = 0 := by decide +kernel
private theorem d4_code_1 : (UInt8.ofNat 1 ||| ((0 : UInt8) <<< 2)) = 1 := by decide +kernel
private theorem d4_code_2 : (UInt8.ofNat 2 ||| ((0 : UInt8) <<< 2)) = 2 := by decide +kernel
private theorem d4_code_3 : (UInt8.ofNat 3 ||| ((0 : UInt8) <<< 2)) = 3 := by decide +kernel
private theorem d4_code_4 : (UInt8.ofNat 0 ||| ((1 : UInt8) <<< 2)) = 4 := by decide +kernel
private theorem d4_code_5 : (UInt8.ofNat 1 ||| ((1 : UInt8) <<< 2)) = 5 := by decide +kernel
private theorem d4_code_6 : (UInt8.ofNat 2 ||| ((1 : UInt8) <<< 2)) = 6 := by decide +kernel
private theorem d4_code_7 : (UInt8.ofNat 3 ||| ((1 : UInt8) <<< 2)) = 7 := by decide +kernel

private theorem d4Apply_0 (w0 w1 w2 w3 : UInt32) : d4Apply 0 w0 w1 w2 w3 = (w0, w1, w2, w3) := rfl
private theorem d4Apply_1 (w0 w1 w2 w3 : UInt32) : d4Apply 1 w0 w1 w2 w3 = (w1, w2, w3, w0) := rfl
private theorem d4Apply_2 (w0 w1 w2 w3 : UInt32) : d4Apply 2 w0 w1 w2 w3 = (w2, w3, w0, w1) := rfl
private theorem d4Apply_3 (w0 w1 w2 w3 : UInt32) : d4Apply 3 w0 w1 w2 w3 = (w3, w0, w1, w2) := rfl
private theorem d4Apply_4 (w0 w1 w2 w3 : UInt32) : d4Apply 4 w0 w1 w2 w3 = (w0, w3, w2, w1) := rfl
private theorem d4Apply_5 (w0 w1 w2 w3 : UInt32) : d4Apply 5 w0 w1 w2 w3 = (w1, w0, w3, w2) := rfl
private theorem d4Apply_6 (w0 w1 w2 w3 : UInt32) : d4Apply 6 w0 w1 w2 w3 = (w2, w1, w0, w3) := rfl
private theorem d4Apply_7 (w0 w1 w2 w3 : UInt32) : d4Apply 7 w0 w1 w2 w3 = (w3, w2, w1, w0) := rfl

theorem d3_perm_lt_six_proof (k0 k1 k2 : UInt32) : d3PermForKeys k0 k1 k2 < 6 := by
  unfold d3PermForKeys
  split
  · decide +kernel
  · split
    · decide +kernel
    · split
      · decide +kernel
      · split
        · decide +kernel
        · split
          · decide +kernel
          · split <;> decide +kernel

theorem d4_dihedral_lt_eight_proof (k0 k1 k2 k3 : UInt32) : d4DihedralForKeys k0 k1 k2 k3 < 8 := by
  unfold d4DihedralForKeys
  dsimp only
  split
  · split <;> decide +kernel
  · split
    · split <;> decide +kernel
    · split
      · split <;> decide +kernel
      · split <;> decide +kernel

theorem sorted_tri_face_sorted_proof (a b c : UInt32) :
    let (x, y, z) := sortedTriFace a b c
    x ≤ y ∧ y ≤ z := by
  dsimp only [sortedTriFace]
  by_cases h1 : a > b
  · rw [ite_then_of_pos h1]; dsimp only
    by_cases h2 : a > c
    · rw [ite_then_of_pos h2]; dsimp only
      by_cases h3 : b > c
      · rw [ite_then_of_pos h3]; dsimp only
        simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
        omega
      · rw [ite_else_of_neg h3]; dsimp only
        simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
        omega
    · rw [ite_else_of_neg h2]; dsimp only
      by_cases h3 : b > a
      · rw [ite_then_of_pos h3]; dsimp only
        simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
        omega
      · rw [ite_else_of_neg h3]; dsimp only
        simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
        omega
  · rw [ite_else_of_neg h1]; dsimp only
    by_cases h2 : b > c
    · rw [ite_then_of_pos h2]; dsimp only
      by_cases h3 : a > c
      · rw [ite_then_of_pos h3]; dsimp only
        simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
        omega
      · rw [ite_else_of_neg h3]; dsimp only
        simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
        omega
    · rw [ite_else_of_neg h2]; dsimp only
      rw [ite_else_of_neg h1]; dsimp only
      simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
      omega

private theorem sortedTriFace_of_le (x y z : UInt32) (hxy : x ≤ y) (hyz : y ≤ z) :
    sortedTriFace x y z = (x, y, z) := by
  have nh1 : ¬ (x > y) := by
    simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
    omega
  have nh2 : ¬ (y > z) := by
    simp only [gt_iff_lt, UInt32.le_iff_toNat_le, UInt32.lt_iff_toNat_lt] at *
    omega
  dsimp only [sortedTriFace]
  rw [ite_else_of_neg nh1]; dsimp only
  rw [ite_else_of_neg nh2]; dsimp only
  rw [ite_else_of_neg nh1]

theorem sorted_tri_face_idempotent_proof (a b c : UInt32) :
    let (x, y, z) := sortedTriFace a b c
    sortedTriFace x y z = (x, y, z) := by
  have h := sorted_tri_face_sorted_proof a b c
  generalize sortedTriFace a b c = p at h ⊢
  rcases p with ⟨x, y, z⟩
  dsimp only at h ⊢
  exact sortedTriFace_of_le x y z h.1 h.2

private theorem d3_perm_spec (k0 k1 k2 : UInt32) :
    (d3PermForKeys k0 k1 k2 = 0 ∧ k0.toNat ≤ k1.toNat ∧ k1.toNat ≤ k2.toNat) ∨
    (d3PermForKeys k0 k1 k2 = 1 ∧ k0.toNat ≤ k2.toNat ∧ k2.toNat < k1.toNat) ∨
    (d3PermForKeys k0 k1 k2 = 2 ∧ k1.toNat < k0.toNat ∧ k0.toNat ≤ k2.toNat) ∨
    (d3PermForKeys k0 k1 k2 = 3 ∧ k1.toNat ≤ k2.toNat ∧ k2.toNat < k0.toNat) ∨
    (d3PermForKeys k0 k1 k2 = 4 ∧ k2.toNat < k1.toNat ∧ k2.toNat ≤ k0.toNat ∧ k0.toNat ≤ k1.toNat) ∨
    (d3PermForKeys k0 k1 k2 = 5 ∧ k2.toNat ≤ k1.toNat ∧ k1.toNat < k0.toNat) := by
  unfold d3PermForKeys
  split
  · rename_i h0
    have ⟨a, b⟩ := dec_and_true (p := k0 ≤ k1) (q := k1 ≤ k2) h0
    simp only [UInt32.le_iff_toNat_le] at a b
    exact Or.inl ⟨rfl, a, b⟩
  · rename_i nh0
    have ha0 := not_dec_and_true (p := k0 ≤ k1) (q := k1 ≤ k2) nh0
    simp only [UInt32.le_iff_toNat_le] at ha0
    split
    · rename_i h1
      have ⟨a, b⟩ := dec_and_true (p := k0 ≤ k2) (q := k2 ≤ k1) h1
      simp only [UInt32.le_iff_toNat_le] at a b
      exact Or.inr (Or.inl ⟨rfl, a, by omega⟩)
    · rename_i nh1
      have ha1 := not_dec_and_true (p := k0 ≤ k2) (q := k2 ≤ k1) nh1
      simp only [UInt32.le_iff_toNat_le] at ha1
      split
      · rename_i h2
        have ⟨a, b⟩ := dec_and_true (p := k1 ≤ k0) (q := k0 ≤ k2) h2
        simp only [UInt32.le_iff_toNat_le] at a b
        exact Or.inr (Or.inr (Or.inl ⟨rfl, by omega, b⟩))
      · rename_i nh2
        have ha2 := not_dec_and_true (p := k1 ≤ k0) (q := k0 ≤ k2) nh2
        simp only [UInt32.le_iff_toNat_le] at ha2
        split
        · rename_i h3
          have ⟨a, b⟩ := dec_and_true (p := k1 ≤ k2) (q := k2 ≤ k0) h3
          simp only [UInt32.le_iff_toNat_le] at a b
          exact Or.inr (Or.inr (Or.inr (Or.inl ⟨rfl, a, by omega⟩)))
        · rename_i nh3
          have ha3 := not_dec_and_true (p := k1 ≤ k2) (q := k2 ≤ k0) nh3
          simp only [UInt32.le_iff_toNat_le] at ha3
          split
          · rename_i h4
            have ⟨a, b⟩ := dec_and_true (p := k2 ≤ k0) (q := k0 ≤ k1) h4
            simp only [UInt32.le_iff_toNat_le] at a b
            exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl ⟨rfl, by omega, a, b⟩))))
          · rename_i nh4
            have ha4 := not_dec_and_true (p := k2 ≤ k0) (q := k0 ≤ k1) nh4
            simp only [UInt32.le_iff_toNat_le] at ha4
            split
            · rename_i h5
              have ⟨a, b⟩ := dec_and_true (p := k2 ≤ k1) (q := k1 ≤ k0) h5
              simp only [UInt32.le_iff_toNat_le] at a b
              exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr ⟨rfl, a, by omega⟩))))
            · rename_i nh5
              have ha5 := not_dec_and_true (p := k2 ≤ k1) (q := k1 ≤ k0) nh5
              simp only [UInt32.le_iff_toNat_le] at ha5
              omega

theorem d3_eq_sorted_tri_face_proof (k0 k1 k2 : UInt32) :
    d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2 = sortedTriFace k0 k1 k2 := by
  rcases d3_perm_spec k0 k1 k2 with
    ⟨hp, h1, h2⟩ | ⟨hp, h1, h2⟩ | ⟨hp, h1, h2⟩ |
    ⟨hp, h1, h2⟩ | ⟨hp, h1, h2, h3⟩ | ⟨hp, h1, h2⟩
  · rw [hp, d3Apply_0]
    have h01 : k0 ≤ k1 := UInt32.le_iff_toNat_le.mpr h1
    have h12 : k1 ≤ k2 := UInt32.le_iff_toNat_le.mpr h2
    exact (sortedTriFace_of_le k0 k1 k2 h01 h12).symm
  · rw [hp, d3Apply_1]
    dsimp only [sortedTriFace]
    have nh01 : ¬ (k0 > k1) := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have h12 : k1 > k2 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have nh02 : ¬ (k0 > k2) := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    rw [ite_else_of_neg nh01]; dsimp only
    rw [ite_then_of_pos h12]; dsimp only
    rw [ite_else_of_neg nh02]
  · rw [hp, d3Apply_2]
    dsimp only [sortedTriFace]
    have h01 : k0 > k1 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have nh02 : ¬ (k0 > k2) := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have nh10 : ¬ (k1 > k0) := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    rw [ite_then_of_pos h01]; dsimp only
    rw [ite_else_of_neg nh02]; dsimp only
    rw [ite_else_of_neg nh10]
  · rw [hp, d3Apply_3]
    dsimp only [sortedTriFace]
    have h01 : k0 > k1 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have h02 : k0 > k2 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have nh12 : ¬ (k1 > k2) := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    rw [ite_then_of_pos h01]; dsimp only
    rw [ite_then_of_pos h02]; dsimp only
    rw [ite_else_of_neg nh12]
  · rw [hp, d3Apply_4]
    dsimp only [sortedTriFace]
    have nh01 : ¬ (k0 > k1) := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have h12 : k1 > k2 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    rw [ite_else_of_neg nh01]; dsimp only
    rw [ite_then_of_pos h12]; dsimp only
    by_cases h02 : k0 > k2
    · rw [ite_then_of_pos h02]
    · rw [ite_else_of_neg h02]; dsimp only
      simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt] at h02
      have heq : k2 = k0 := ui32_eq_of_toNat_eq (by omega)
      rw [heq]
  · rw [hp, d3Apply_5]
    dsimp only [sortedTriFace]
    have h01 : k0 > k1 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    have h02 : k0 > k2 := by simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt]; omega
    rw [ite_then_of_pos h01]; dsimp only
    rw [ite_then_of_pos h02]; dsimp only
    by_cases h12 : k1 > k2
    · rw [ite_then_of_pos h12]
    · rw [ite_else_of_neg h12]; dsimp only
      simp only [gt_iff_lt, UInt32.lt_iff_toNat_lt] at h12
      have heq : k2 = k1 := ui32_eq_of_toNat_eq (by omega)
      rw [heq]

theorem d3_perm_sorts_proof (k0 k1 k2 : UInt32) :
    let (x, y, z) := d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2
    x ≤ y ∧ y ≤ z := by
  rw [d3_eq_sorted_tri_face_proof k0 k1 k2]
  exact sorted_tri_face_sorted_proof k0 k1 k2

private theorem ite_bool_and_ui8 {x y z w : UInt32} (t e : UInt8) :
    (if x ≤ y && z ≤ w then t else e) =
      (if x.toNat ≤ y.toNat ∧ z.toNat ≤ w.toNat then t else e) := by
  split
  · rename_i h
    have ⟨h1, h2⟩ := dec_and_true (p := x ≤ y) (q := z ≤ w) h
    simp only [UInt32.le_iff_toNat_le] at h1 h2
    exact (ite_then_of_pos ⟨h1, h2⟩ t e).symm
  · rename_i nh
    have hna := not_dec_and_true (p := x ≤ y) (q := z ≤ w) nh
    simp only [UInt32.le_iff_toNat_le] at hna
    exact (ite_else_of_neg hna t e).symm

private theorem d3PermForKeys_eq_if_nat (a b c : UInt32) :
    d3PermForKeys a b c =
      if a.toNat ≤ b.toNat ∧ b.toNat ≤ c.toNat then 0
      else if a.toNat ≤ c.toNat ∧ c.toNat ≤ b.toNat then 1
      else if b.toNat ≤ a.toNat ∧ a.toNat ≤ c.toNat then 2
      else if b.toNat ≤ c.toNat ∧ c.toNat ≤ a.toNat then 3
      else if c.toNat ≤ a.toNat ∧ a.toNat ≤ b.toNat then 4
      else if c.toNat ≤ b.toNat ∧ b.toNat ≤ a.toNat then 5
      else 0 := by
  unfold d3PermForKeys
  rw [ite_bool_and_ui8, ite_bool_and_ui8, ite_bool_and_ui8,
      ite_bool_and_ui8, ite_bool_and_ui8, ite_bool_and_ui8]

private theorem d3_strict_cases (k0 k1 k2 : UInt32) (hd : distinct3 k0 k1 k2) :
    (k0.toNat < k1.toNat ∧ k1.toNat < k2.toNat) ∨
    (k0.toNat < k2.toNat ∧ k2.toNat < k1.toNat) ∨
    (k1.toNat < k0.toNat ∧ k0.toNat < k2.toNat) ∨
    (k1.toNat < k2.toNat ∧ k2.toNat < k0.toNat) ∨
    (k2.toNat < k0.toNat ∧ k0.toNat < k1.toNat) ∨
    (k2.toNat < k1.toNat ∧ k1.toNat < k0.toNat) := by
  rcases hd with ⟨h01, h02, h12⟩
  have n01 : k0.toNat ≠ k1.toNat := fun h => h01 (ui32_eq_of_toNat_eq h)
  have n02 : k0.toNat ≠ k2.toNat := fun h => h02 (ui32_eq_of_toNat_eq h)
  have n12 : k1.toNat ≠ k2.toNat := fun h => h12 (ui32_eq_of_toNat_eq h)
  by_cases c01 : k0.toNat < k1.toNat <;>
  by_cases c12 : k1.toNat < k2.toNat <;>
  by_cases c02 : k0.toNat < k2.toNat <;>
  omega

/-- Key-value `S_3` equivariance when keys are pairwise distinct. -/
theorem d3_keys_vals_orbit_invariant_of_distinct_proof
    (k0 k1 k2 v0 v1 v2 : UInt32) (hd : distinct3 k0 k1 k2) (p : UInt8) (hp : p < 6) :
    let (ka, kb, kc) := d3Apply p k0 k1 k2
    let (va, vb, vc) := d3Apply p v0 v1 v2
    d3Apply (d3PermForKeys ka kb kc) va vb vc = d3Apply (d3PermForKeys k0 k1 k2) v0 v1 v2 := by
  have hp_cases := ui8_lt_six_cases p hp
  have hord := d3_strict_cases k0 k1 k2 hd
  rcases hp_cases with rfl | rfl | rfl | rfl | rfl | rfl
  · rfl
  · rw [d3Apply_1, d3Apply_1]
    dsimp only
    rw [d3PermForKeys_eq_if_nat, d3PermForKeys_eq_if_nat]
    rcases hord with h | h | h | h | h | h <;>
    · repeat (split <;> try omega)
      rfl
  · rw [d3Apply_2, d3Apply_2]
    dsimp only
    rw [d3PermForKeys_eq_if_nat, d3PermForKeys_eq_if_nat]
    rcases hord with h | h | h | h | h | h <;>
    · repeat (split <;> try omega)
      rfl
  · rw [d3Apply_3, d3Apply_3]
    dsimp only
    rw [d3PermForKeys_eq_if_nat, d3PermForKeys_eq_if_nat]
    rcases hord with h | h | h | h | h | h <;>
    · repeat (split <;> try omega)
      rfl
  · rw [d3Apply_4, d3Apply_4]
    dsimp only
    rw [d3PermForKeys_eq_if_nat, d3PermForKeys_eq_if_nat]
    rcases hord with h | h | h | h | h | h <;>
    · repeat (split <;> try omega)
      rfl
  · rw [d3Apply_5, d3Apply_5]
    dsimp only
    rw [d3PermForKeys_eq_if_nat, d3PermForKeys_eq_if_nat]
    rcases hord with h | h | h | h | h | h <;>
    · repeat (split <;> try omega)
      rfl

/-- Two-permutation `S_3` equivariance on `(keys, vals)` when keys are pairwise distinct. -/
theorem d3_keys_vals_equivariant_two_proof
    (k0 k1 k2 v0 v1 v2 : UInt32) (hd : distinct3 k0 k1 k2)
    (p0 p1 : UInt8) (hp0 : p0 < 6) (hp1 : p1 < 6) :
    let (ka0, kb0, kc0) := d3Apply p0 k0 k1 k2
    let (va0, vb0, vc0) := d3Apply p0 v0 v1 v2
    let (ka1, kb1, kc1) := d3Apply p1 k0 k1 k2
    let (va1, vb1, vc1) := d3Apply p1 v0 v1 v2
    d3Apply (d3PermForKeys ka0 kb0 kc0) va0 vb0 vc0 =
      d3Apply (d3PermForKeys ka1 kb1 kc1) va1 vb1 vc1 :=
  Eq.trans
    (d3_keys_vals_orbit_invariant_of_distinct_proof k0 k1 k2 v0 v1 v2 hd p0 hp0)
    (d3_keys_vals_orbit_invariant_of_distinct_proof k0 k1 k2 v0 v1 v2 hd p1 hp1).symm

theorem d3_orbit_invariant_of_distinct_proof
    (k0 k1 k2 : UInt32) (hd : distinct3 k0 k1 k2) (p : UInt8) (hp : p < 6) :
    let (a, b, c) := d3Apply p k0 k1 k2
    d3Apply (d3PermForKeys a b c) a b c = d3Apply (d3PermForKeys k0 k1 k2) k0 k1 k2 :=
  d3_keys_vals_orbit_invariant_of_distinct_proof k0 k1 k2 k0 k1 k2 hd p hp

private theorem d4Apply_pair_cases (d : UInt8) (k0 k1 k2 k3 v0 v1 v2 v3 : UInt32) :
    (d4Apply d k0 k1 k2 k3 = (k0, k1, k2, k3) ∧ d4Apply d v0 v1 v2 v3 = (v0, v1, v2, v3)) ∨
    (d4Apply d k0 k1 k2 k3 = (k1, k2, k3, k0) ∧ d4Apply d v0 v1 v2 v3 = (v1, v2, v3, v0)) ∨
    (d4Apply d k0 k1 k2 k3 = (k2, k3, k0, k1) ∧ d4Apply d v0 v1 v2 v3 = (v2, v3, v0, v1)) ∨
    (d4Apply d k0 k1 k2 k3 = (k3, k0, k1, k2) ∧ d4Apply d v0 v1 v2 v3 = (v3, v0, v1, v2)) ∨
    (d4Apply d k0 k1 k2 k3 = (k0, k3, k2, k1) ∧ d4Apply d v0 v1 v2 v3 = (v0, v3, v2, v1)) ∨
    (d4Apply d k0 k1 k2 k3 = (k1, k0, k3, k2) ∧ d4Apply d v0 v1 v2 v3 = (v1, v0, v3, v2)) ∨
    (d4Apply d k0 k1 k2 k3 = (k2, k1, k0, k3) ∧ d4Apply d v0 v1 v2 v3 = (v2, v1, v0, v3)) ∨
    (d4Apply d k0 k1 k2 k3 = (k3, k2, k1, k0) ∧ d4Apply d v0 v1 v2 v3 = (v3, v2, v1, v0)) := by
  have hrot_lt : (d &&& (3 : UInt8)).toNat < 4 := ui8_and_three_lt_four d
  have hrot_cases :
      (d &&& (3 : UInt8)).toNat = 0 ∨ (d &&& (3 : UInt8)).toNat = 1 ∨
      (d &&& (3 : UInt8)).toNat = 2 ∨ (d &&& (3 : UInt8)).toNat = 3 := by omega
  have h_nf : (!false) = true := by decide +kernel
  have h_nt : ¬ ((!true) = true) := by decide +kernel
  cases hf : ((d &&& (4 : UInt8)) != 0)
  · rcases hrot_cases with hr | hr | hr | hr
    · left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_then_of_pos h_nf]; rfl)
    · right; left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_then_of_pos h_nf]; rfl)
    · right; right; left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_then_of_pos h_nf]; rfl)
    · right; right; right; left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_then_of_pos h_nf]; rfl)
  · rcases hrot_cases with hr | hr | hr | hr
    · right; right; right; right; left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_else_of_neg h_nt]; rfl)
    · right; right; right; right; right; left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_else_of_neg h_nt]; rfl)
    · right; right; right; right; right; right; left; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_else_of_neg h_nt]; rfl)
    · right; right; right; right; right; right; right; refine ⟨?_, ?_⟩ <;> (unfold d4Apply; dsimp only; rw [hr, hf, ite_else_of_neg h_nt]; rfl)

private theorem distinct4_toNat {a b c e : UInt32} (hd : distinct4 a b c e) :
    a.toNat ≠ b.toNat ∧ a.toNat ≠ c.toNat ∧ a.toNat ≠ e.toNat ∧
    b.toNat ≠ c.toNat ∧ b.toNat ≠ e.toNat ∧ c.toNat ≠ e.toNat := by
  rcases hd with ⟨h01, h02, h03, h12, h13, h23⟩
  exact ⟨fun h => h01 (ui32_eq_of_toNat_eq h),
         fun h => h02 (ui32_eq_of_toNat_eq h),
         fun h => h03 (ui32_eq_of_toNat_eq h),
         fun h => h12 (ui32_eq_of_toNat_eq h),
         fun h => h13 (ui32_eq_of_toNat_eq h),
         fun h => h23 (ui32_eq_of_toNat_eq h)⟩

private theorem d4_min_cases (k0 k1 k2 k3 : UInt32) (hd : distinct4 k0 k1 k2 k3) :
    (k0.toNat < k1.toNat ∧ k0.toNat < k2.toNat ∧ k0.toNat < k3.toNat) ∨
    (k1.toNat < k0.toNat ∧ k1.toNat < k2.toNat ∧ k1.toNat < k3.toNat) ∨
    (k2.toNat < k0.toNat ∧ k2.toNat < k1.toNat ∧ k2.toNat < k3.toNat) ∨
    (k3.toNat < k0.toNat ∧ k3.toNat < k1.toNat ∧ k3.toNat < k2.toNat) := by
  have hneq := distinct4_toNat hd
  by_cases c0 : k0.toNat < k1.toNat ∧ k0.toNat < k2.toNat ∧ k0.toNat < k3.toNat
  · exact Or.inl c0
  · by_cases c1 : k1.toNat < k0.toNat ∧ k1.toNat < k2.toNat ∧ k1.toNat < k3.toNat
    · exact Or.inr (Or.inl c1)
    · by_cases c2 : k2.toNat < k0.toNat ∧ k2.toNat < k1.toNat ∧ k2.toNat < k3.toNat
      · exact Or.inr (Or.inr (Or.inl c2))
      · exact Or.inr (Or.inr (Or.inr (by omega)))

private theorem ite_lt_swap {x y : Nat} (hne : x ≠ y) {α : Sort _} (A B : α) :
    (if x < y then A else B) = (if y < x then B else A) := by
  by_cases h : x < y
  · have hyx : ¬ (y < x) := by omega
    rw [ite_then_of_pos h, ite_else_of_neg hyx]
  · have hyx : y < x := by omega
    rw [ite_else_of_neg h, ite_then_of_pos hyx]

private theorem d4_canon_0 {a b c e w0 w1 w2 w3 : UInt32}
    (h01 : a.toNat < b.toNat) (h02 : a.toNat < c.toNat) (h03 : a.toNat < e.toNat) :
    d4Apply (d4DihedralForKeys a b c e) w0 w1 w2 w3 =
      if e.toNat < b.toNat then (w0, w3, w2, w1) else (w0, w1, w2, w3) := by
  unfold d4DihedralForKeys
  dsimp only
  split
  · split
    · rename_i hpn
      have hpn' : e < b := hpn
      simp only [UInt32.lt_iff_toNat_lt] at hpn'
      rw [d4_code_4, d4Apply_4, ite_then_of_pos hpn']
    · rename_i nhpn
      have nhpn' : ¬ (e < b) := nhpn
      simp only [UInt32.lt_iff_toNat_lt] at nhpn'
      rw [d4_code_0, d4Apply_0, ite_else_of_neg nhpn']
  · rename_i nh0
    have ha0 := not_dec_and3_true (p := a ≤ b) (q := a ≤ c) (r := a ≤ e) nh0
    simp only [UInt32.le_iff_toNat_le] at ha0
    omega

private theorem d4_canon_1 {a b c e w0 w1 w2 w3 : UInt32}
    (h10 : b.toNat < a.toNat) (h12 : b.toNat < c.toNat) (h13 : b.toNat < e.toNat) :
    d4Apply (d4DihedralForKeys a b c e) w0 w1 w2 w3 =
      if a.toNat < c.toNat then (w1, w0, w3, w2) else (w1, w2, w3, w0) := by
  unfold d4DihedralForKeys
  dsimp only
  split
  · rename_i h0
    have h0' := dec_and3_true (p := a ≤ b) (q := a ≤ c) (r := a ≤ e) h0
    simp only [UInt32.le_iff_toNat_le] at h0'
    omega
  · split
    · split
      · rename_i hpn
        have hpn' : a < c := hpn
        simp only [UInt32.lt_iff_toNat_lt] at hpn'
        rw [d4_code_5, d4Apply_5, ite_then_of_pos hpn']
      · rename_i nhpn
        have nhpn' : ¬ (a < c) := nhpn
        simp only [UInt32.lt_iff_toNat_lt] at nhpn'
        rw [d4_code_1, d4Apply_1, ite_else_of_neg nhpn']
    · rename_i nh1
      have ha1 := not_dec_and_true (p := b ≤ c) (q := b ≤ e) nh1
      simp only [UInt32.le_iff_toNat_le] at ha1
      omega

private theorem d4_canon_2 {a b c e w0 w1 w2 w3 : UInt32}
    (h20 : c.toNat < a.toNat) (h21 : c.toNat < b.toNat) (h23 : c.toNat < e.toNat) :
    d4Apply (d4DihedralForKeys a b c e) w0 w1 w2 w3 =
      if b.toNat < e.toNat then (w2, w1, w0, w3) else (w2, w3, w0, w1) := by
  unfold d4DihedralForKeys
  dsimp only
  split
  · rename_i h0
    have h0' := dec_and3_true (p := a ≤ b) (q := a ≤ c) (r := a ≤ e) h0
    simp only [UInt32.le_iff_toNat_le] at h0'
    omega
  · split
    · rename_i h1
      have h1' := dec_and_true (p := b ≤ c) (q := b ≤ e) h1
      simp only [UInt32.le_iff_toNat_le] at h1'
      omega
    · split
      · split
        · rename_i hpn
          have hpn' : b < e := hpn
          simp only [UInt32.lt_iff_toNat_lt] at hpn'
          rw [d4_code_6, d4Apply_6, ite_then_of_pos hpn']
        · rename_i nhpn
          have nhpn' : ¬ (b < e) := nhpn
          simp only [UInt32.lt_iff_toNat_lt] at nhpn'
          rw [d4_code_2, d4Apply_2, ite_else_of_neg nhpn']
      · rename_i nh2
        have ha2 := nh2
        simp only [UInt32.le_iff_toNat_le] at ha2
        omega

private theorem d4_canon_3 {a b c e w0 w1 w2 w3 : UInt32}
    (h30 : e.toNat < a.toNat) (h31 : e.toNat < b.toNat) (h32 : e.toNat < c.toNat) :
    d4Apply (d4DihedralForKeys a b c e) w0 w1 w2 w3 =
      if c.toNat < a.toNat then (w3, w2, w1, w0) else (w3, w0, w1, w2) := by
  unfold d4DihedralForKeys
  dsimp only
  split
  · rename_i h0
    have h0' := dec_and3_true (p := a ≤ b) (q := a ≤ c) (r := a ≤ e) h0
    simp only [UInt32.le_iff_toNat_le] at h0'
    omega
  · split
    · rename_i h1
      have h1' := dec_and_true (p := b ≤ c) (q := b ≤ e) h1
      simp only [UInt32.le_iff_toNat_le] at h1'
      omega
    · split
      · rename_i h2
        have h2' := h2
        simp only [UInt32.le_iff_toNat_le] at h2'
        omega
      · split
        · rename_i hpn
          have hpn' : c < a := hpn
          simp only [UInt32.lt_iff_toNat_lt] at hpn'
          rw [d4_code_7, d4Apply_7, ite_then_of_pos hpn']
        · rename_i nhpn
          have nhpn' : ¬ (c < a) := nhpn
          simp only [UInt32.lt_iff_toNat_lt] at nhpn'
          rw [d4_code_3, d4Apply_3, ite_else_of_neg nhpn']

theorem d4_orbit_invariant_of_distinct_proof
    (k0 k1 k2 k3 v0 v1 v2 v3 : UInt32) (hd : distinct4 k0 k1 k2 k3) (d : UInt8) :
    let (ka, kb, kc, kd) := d4Apply d k0 k1 k2 k3
    let (va, vb, vc, vd) := d4Apply d v0 v1 v2 v3
    d4Apply (d4DihedralForKeys ka kb kc kd) va vb vc vd =
      d4Apply (d4DihedralForKeys k0 k1 k2 k3) v0 v1 v2 v3 := by
  have hneq := distinct4_toNat hd
  have hn02 : k0.toNat ≠ k2.toNat := hneq.2.1
  have hn13 : k1.toNat ≠ k3.toNat := hneq.2.2.2.2.1
  rcases d4_min_cases k0 k1 k2 k3 hd with
    ⟨h01, h02, h03⟩ | ⟨h10, h12, h13⟩ | ⟨h20, h21, h23⟩ | ⟨h30, h31, h32⟩
  · rcases d4Apply_pair_cases d k0 k1 k2 k3 v0 v1 v2 v3 with
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ |
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩
    · dsimp only; rw [hk, hv]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h01 h02 h03, d4_canon_0 h01 h02 h03]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h02 h03 h01, d4_canon_0 h01 h02 h03]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h03 h01 h02, d4_canon_0 h01 h02 h03]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h03 h02 h01, d4_canon_0 h01 h02 h03]
      exact ite_lt_swap hn13 _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h01 h03 h02, d4_canon_0 h01 h02 h03]
      exact ite_lt_swap hn13 _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h02 h01 h03, d4_canon_0 h01 h02 h03]
      exact ite_lt_swap hn13 _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h03 h02 h01, d4_canon_0 h01 h02 h03]
      exact ite_lt_swap hn13 _ _
  · rcases d4Apply_pair_cases d k0 k1 k2 k3 v0 v1 v2 v3 with
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ |
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩
    · dsimp only; rw [hk, hv]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h12 h13 h10, d4_canon_1 h10 h12 h13]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h12 h13 h10, d4_canon_1 h10 h12 h13]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h13 h10 h12, d4_canon_1 h10 h12 h13]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h10 h13 h12, d4_canon_1 h10 h12 h13]
      exact ite_lt_swap hn02.symm _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h10 h13 h12, d4_canon_1 h10 h12 h13]
      exact ite_lt_swap hn02.symm _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h12 h10 h13, d4_canon_1 h10 h12 h13]
      exact ite_lt_swap hn02.symm _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h13 h12 h10, d4_canon_1 h10 h12 h13]
      exact ite_lt_swap hn02.symm _ _
  · rcases d4Apply_pair_cases d k0 k1 k2 k3 v0 v1 v2 v3 with
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ |
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩
    · dsimp only; rw [hk, hv]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h21 h23 h20, d4_canon_2 h20 h21 h23]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h23 h20 h21, d4_canon_2 h20 h21 h23]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h23 h20 h21, d4_canon_2 h20 h21 h23]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h20 h23 h21, d4_canon_2 h20 h21 h23]
      exact ite_lt_swap hn13.symm _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h21 h20 h23, d4_canon_2 h20 h21 h23]
      exact ite_lt_swap hn13.symm _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h21 h20 h23, d4_canon_2 h20 h21 h23]
      exact ite_lt_swap hn13.symm _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h23 h21 h20, d4_canon_2 h20 h21 h23]
      exact ite_lt_swap hn13.symm _ _
  · rcases d4Apply_pair_cases d k0 k1 k2 k3 v0 v1 v2 v3 with
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ |
      ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩ | ⟨hk, hv⟩
    · dsimp only; rw [hk, hv]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h31 h32 h30, d4_canon_3 h30 h31 h32]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h32 h30 h31, d4_canon_3 h30 h31 h32]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h30 h31 h32, d4_canon_3 h30 h31 h32]
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_1 h30 h32 h31, d4_canon_3 h30 h31 h32]
      exact ite_lt_swap hn02 _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_2 h31 h30 h32, d4_canon_3 h30 h31 h32]
      exact ite_lt_swap hn02 _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_3 h32 h31 h30, d4_canon_3 h30 h31 h32]
      exact ite_lt_swap hn02 _ _
    · dsimp only; rw [hk, hv]; dsimp only; rw [d4_canon_0 h32 h31 h30, d4_canon_3 h30 h31 h32]
      exact ite_lt_swap hn02 _ _

theorem d4_apply_dihedral_eq_canonical_quad_face_proof (q0 q1 q2 q3 : UInt32) :
    d4Apply (d4DihedralForKeys q0 q1 q2 q3) q0 q1 q2 q3 = canonicalQuadFace q0 q1 q2 q3 := by
  unfold d4DihedralForKeys canonicalQuadFace
  dsimp only
  split
  · split
    · rw [d4_code_4, d4Apply_4]
      split
      · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
      · rfl
    · rw [d4_code_0, d4Apply_0]
      split
      · rfl
      · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
  · split
    · split
      · rw [d4_code_5, d4Apply_5]
        split
        · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
        · rfl
      · rw [d4_code_1, d4Apply_1]
        split
        · rfl
        · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
    · split
      · split
        · rw [d4_code_6, d4Apply_6]
          split
          · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
          · rfl
        · rw [d4_code_2, d4Apply_2]
          split
          · rfl
          · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
      · split
        · rw [d4_code_7, d4Apply_7]
          split
          · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega
          · rfl
        · rw [d4_code_3, d4Apply_3]
          split
          · rfl
          · rename_i hpn hnp; simp only [UInt32.lt_iff_toNat_lt, UInt32.le_iff_toNat_le] at hpn hnp; omega

end NyxCore.Proofs.Mixed
