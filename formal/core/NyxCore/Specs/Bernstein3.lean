-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

/-!
# Tetrahedral Cubic Bernstein-Bézier Specification (`NyxCore.Specs.Bernstein3`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero Mathlib).
Matches `crates/femcore/src/meshing/curve3.rs:52-71, 389-514` over exact `Rat` arithmetic
for **non-quarter-point** curved tetrahedra (`det_s > 0`).
-/

namespace NyxCore.Specs.Bernstein3

/-- Barycentric coordinate 4-tuple on the reference tetrahedron. -/
structure Bary where
  l0 : Rat
  l1 : Rat
  l2 : Rat
  l3 : Rat
  deriving DecidableEq, Repr

namespace Bary

/-- Membership in the closed standard 3-simplex `Δ₃`. -/
def inSimplex (l : Bary) : Prop :=
  0 ≤ l.l0 ∧ 0 ≤ l.l1 ∧ 0 ≤ l.l2 ∧ 0 ≤ l.l3 ∧ l.l0 + l.l1 + l.l2 + l.l3 = 1

/-- Affine barycentric combination (`curve3.rs:391-394`: `lam[c] = Σ_a mu[a] * verts[a][c]`). -/
def mix (v0 v1 v2 v3 mu : Bary) : Bary where
  l0 := mu.l0 * v0.l0 + mu.l1 * v1.l0 + mu.l2 * v2.l0 + mu.l3 * v3.l0
  l1 := mu.l0 * v0.l1 + mu.l1 * v1.l1 + mu.l2 * v2.l1 + mu.l3 * v3.l1
  l2 := mu.l0 * v0.l2 + mu.l1 * v1.l2 + mu.l2 * v2.l2 + mu.l3 * v3.l2
  l3 := mu.l0 * v0.l3 + mu.l1 * v1.l3 + mu.l2 * v2.l3 + mu.l3 * v3.l3

/-- Midpoint of two barycentric points (`curve3.rs:458-460`: `mid_bary`). -/
def mid (a b : Bary) : Bary where
  l0 := (1 / 2 : Rat) * (a.l0 + b.l0)
  l1 := (1 / 2 : Rat) * (a.l1 + b.l1)
  l2 := (1 / 2 : Rat) * (a.l2 + b.l2)
  l3 := (1 / 2 : Rat) * (a.l3 + b.l3)

/-- Reference simplex vertices (`curve3.rs:52-57`: `REF_SIMPLEX_VERTS`). -/
def refVert (i : Fin 4) : Bary :=
  match i.val with
  | 0 => ⟨1, 0, 0, 0⟩
  | 1 => ⟨0, 1, 0, 0⟩
  | 2 => ⟨0, 0, 1, 0⟩
  | _ => ⟨0, 0, 0, 1⟩

/-- Helper indexing `Bary` component `0..3`. -/
def coord (l : Bary) (i : Fin 4) : Rat :=
  match i.val with
  | 0 => l.l0
  | 1 => l.l1
  | 2 => l.l2
  | _ => l.l3

end Bary

/-- Exact edge table (`curve3.rs:71`: `EDGES`). -/
def edgePair (k : Fin 6) : Fin 4 × Fin 4 :=
  match k.val with
  | 0 => (0, 1)
  | 1 => (0, 2)
  | 2 => (0, 3)
  | 3 => (1, 2)
  | 4 => (1, 3)
  | _ => (2, 3)

/-- Exact face table (`curve3.rs:59`: `TET_FACES`, note order differs from `fem.rs:577`). -/
def tetFace (f : Fin 4) : Fin 4 × Fin 4 × Fin 4 :=
  match f.val with
  | 0 => (0, 1, 2)
  | 1 => (0, 1, 3)
  | 2 => (0, 2, 3)
  | _ => (1, 2, 3)

/-- The 20 tetrahedral cubic Bernstein basis polynomials `B_m³(l)` ordered as in `curve3.rs:401-444`:
    `0..3`: vertex cubics `λ_a³`;
    `4..15`: edge cubics `3 λ_i² λ_j`, `3 λ_i λ_j²` for `k = 0..5`;
    `16..19`: face-center cubics `6 λ_i λ_j λ_k` for `f = 0..3`. -/
def basis20 (m : Fin 20) (l : Bary) : Rat :=
  match m.val with
  | 0  => l.l0 * l.l0 * l.l0
  | 1  => l.l1 * l.l1 * l.l1
  | 2  => l.l2 * l.l2 * l.l2
  | 3  => l.l3 * l.l3 * l.l3
  | 4  => 3 * l.l0 * l.l0 * l.l1
  | 5  => 3 * l.l0 * l.l1 * l.l1
  | 6  => 3 * l.l0 * l.l0 * l.l2
  | 7  => 3 * l.l0 * l.l2 * l.l2
  | 8  => 3 * l.l0 * l.l0 * l.l3
  | 9  => 3 * l.l0 * l.l3 * l.l3
  | 10 => 3 * l.l1 * l.l1 * l.l2
  | 11 => 3 * l.l1 * l.l2 * l.l2
  | 12 => 3 * l.l1 * l.l1 * l.l3
  | 13 => 3 * l.l1 * l.l3 * l.l3
  | 14 => 3 * l.l2 * l.l2 * l.l3
  | 15 => 3 * l.l2 * l.l3 * l.l3
  | 16 => 6 * l.l0 * l.l1 * l.l2
  | 17 => 6 * l.l0 * l.l1 * l.l3
  | 18 => 6 * l.l0 * l.l2 * l.l3
  | _  => 6 * l.l1 * l.l2 * l.l3

/-- Evaluate a degree-3 tetrahedral Bernstein polynomial `Σ_{m=0}^{19} b_m B_m³(l)`. -/
def evalBernstein (b : Fin 20 → Rat) (l : Bary) : Rat :=
  b 0 * basis20 0 l + b 1 * basis20 1 l + b 2 * basis20 2 l + b 3 * basis20 3 l +
  b 4 * basis20 4 l + b 5 * basis20 5 l + b 6 * basis20 6 l + b 7 * basis20 7 l +
  b 8 * basis20 8 l + b 9 * basis20 9 l + b 10 * basis20 10 l + b 11 * basis20 11 l +
  b 12 * basis20 12 l + b 13 * basis20 13 l + b 14 * basis20 14 l + b 15 * basis20 15 l +
  b 16 * basis20 16 l + b 17 * basis20 17 l + b 18 * basis20 18 l + b 19 * basis20 19 l

/-- Sum of the 20 Bernstein basis polynomials at `l`. -/
def sumBasis20 (l : Bary) : Rat :=
  evalBernstein (fun _ => 1) l

/-- The 20 cubic Lagrange sample points on `Δ₃` (`curve3.rs:402-432`). -/
def lagrangeNode (m : Fin 20) : Bary :=
  match m.val with
  | 0  => ⟨1, 0, 0, 0⟩
  | 1  => ⟨0, 1, 0, 0⟩
  | 2  => ⟨0, 0, 1, 0⟩
  | 3  => ⟨0, 0, 0, 1⟩
  | 4  => ⟨2/3, 1/3, 0, 0⟩
  | 5  => ⟨1/3, 2/3, 0, 0⟩
  | 6  => ⟨2/3, 0, 1/3, 0⟩
  | 7  => ⟨1/3, 0, 2/3, 0⟩
  | 8  => ⟨2/3, 0, 0, 1/3⟩
  | 9  => ⟨1/3, 0, 0, 2/3⟩
  | 10 => ⟨0, 2/3, 1/3, 0⟩
  | 11 => ⟨0, 1/3, 2/3, 0⟩
  | 12 => ⟨0, 2/3, 0, 1/3⟩
  | 13 => ⟨0, 1/3, 0, 2/3⟩
  | 14 => ⟨0, 0, 2/3, 1/3⟩
  | 15 => ⟨0, 0, 1/3, 2/3⟩
  | 16 => ⟨1/3, 1/3, 1/3, 0⟩
  | 17 => ⟨1/3, 1/3, 0, 1/3⟩
  | 18 => ⟨1/3, 0, 1/3, 1/3⟩
  | _  => ⟨0, 1/3, 1/3, 1/3⟩

/-- Exact 20-coefficient Lagrange-to-Bernstein recovery map from `curve3.rs:402-444`. -/
def recoverBernstein (eval : Bary → Rat) : Fin 20 → Rat := fun m =>
  let b0 := eval (lagrangeNode 0)
  let b1 := eval (lagrangeNode 1)
  let b2 := eval (lagrangeNode 2)
  let b3 := eval (lagrangeNode 3)
  let e0a := 3 * eval (lagrangeNode 4)  - (3/2) * eval (lagrangeNode 5)  - (5/6) * b0 + (1/3) * b1
  let e0b := 3 * eval (lagrangeNode 5)  - (3/2) * eval (lagrangeNode 4)  + (1/3) * b0 - (5/6) * b1
  let e1a := 3 * eval (lagrangeNode 6)  - (3/2) * eval (lagrangeNode 7)  - (5/6) * b0 + (1/3) * b2
  let e1b := 3 * eval (lagrangeNode 7)  - (3/2) * eval (lagrangeNode 6)  + (1/3) * b0 - (5/6) * b2
  let e2a := 3 * eval (lagrangeNode 8)  - (3/2) * eval (lagrangeNode 9)  - (5/6) * b0 + (1/3) * b3
  let e2b := 3 * eval (lagrangeNode 9)  - (3/2) * eval (lagrangeNode 8)  + (1/3) * b0 - (5/6) * b3
  let e3a := 3 * eval (lagrangeNode 10) - (3/2) * eval (lagrangeNode 11) - (5/6) * b1 + (1/3) * b2
  let e3b := 3 * eval (lagrangeNode 11) - (3/2) * eval (lagrangeNode 10) + (1/3) * b1 - (5/6) * b2
  let e4a := 3 * eval (lagrangeNode 12) - (3/2) * eval (lagrangeNode 13) - (5/6) * b1 + (1/3) * b3
  let e4b := 3 * eval (lagrangeNode 13) - (3/2) * eval (lagrangeNode 12) + (1/3) * b1 - (5/6) * b3
  let e5a := 3 * eval (lagrangeNode 14) - (3/2) * eval (lagrangeNode 15) - (5/6) * b2 + (1/3) * b3
  let e5b := 3 * eval (lagrangeNode 15) - (3/2) * eval (lagrangeNode 14) + (1/3) * b2 - (5/6) * b3
  match m.val with
  | 0  => b0
  | 1  => b1
  | 2  => b2
  | 3  => b3
  | 4  => e0a
  | 5  => e0b
  | 6  => e1a
  | 7  => e1b
  | 8  => e2a
  | 9  => e2b
  | 10 => e3a
  | 11 => e3b
  | 12 => e4a
  | 13 => e4b
  | 14 => e5a
  | 15 => e5b
  | 16 => (27 * eval (lagrangeNode 16) - (b0 + b1 + b2) - 3 * (e0a + e0b + e1a + e1b + e3a + e3b)) / 6
  | 17 => (27 * eval (lagrangeNode 17) - (b0 + b1 + b3) - 3 * (e0a + e0b + e2a + e2b + e4a + e4b)) / 6
  | 18 => (27 * eval (lagrangeNode 18) - (b0 + b2 + b3) - 3 * (e1a + e1b + e2a + e2b + e5a + e5b)) / 6
  | _  => (27 * eval (lagrangeNode 19) - (b1 + b2 + b3) - 3 * (e3a + e3b + e4a + e4b + e5a + e5b)) / 6

/-- Synthetic mutation for mutation disproof testing: alters edge `(0,1)` `b_{2,1}` vertex weight
    from `-(5/6)` to `-(1/2)`. -/
def recoverBernsteinMutated (eval : Bary → Rat) : Fin 20 → Rat := fun m =>
  match m.val with
  | 4 => 3 * eval (lagrangeNode 4) - (3/2) * eval (lagrangeNode 5) - (1/2) * eval (lagrangeNode 0) + (1/3) * eval (lagrangeNode 1)
  | _ => recoverBernstein eval m

/-- Exact 1->8 sub-tetrahedron split matching `curve3.rs:488-504`. -/
def subtetChildren (v0 v1 v2 v3 : Bary) : Fin 8 → Bary × Bary × Bary × Bary
  | ⟨0, _⟩ => (v0,             Bary.mid v0 v1, Bary.mid v0 v2, Bary.mid v0 v3)
  | ⟨1, _⟩ => (Bary.mid v0 v1, v1,             Bary.mid v1 v2, Bary.mid v1 v3)
  | ⟨2, _⟩ => (Bary.mid v0 v2, Bary.mid v1 v2, v2,             Bary.mid v2 v3)
  | ⟨3, _⟩ => (Bary.mid v0 v3, Bary.mid v1 v3, Bary.mid v2 v3, v3)
  | ⟨4, _⟩ => (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v0 v2, Bary.mid v1 v2)
  | ⟨5, _⟩ => (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v1 v2, Bary.mid v1 v3)
  | ⟨6, _⟩ => (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v1 v3, Bary.mid v0 v3)
  | ⟨7, _⟩ => (Bary.mid v0 v1, Bary.mid v2 v3, Bary.mid v0 v3, Bary.mid v0 v2)

/-- Witness polynomial used for non-vacuity: every Bernstein coefficient `> 1/10`. -/
def witnessCoeffs : Fin 20 → Rat := fun m =>
  (1 / 5 : Rat) + (m.val : Rat) / 100

end NyxCore.Specs.Bernstein3
