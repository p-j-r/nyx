-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
-- Copyright (C) 2026 p-j-r

/-!
# Mixed-Cell $S_3$ / $D_4$ Face Canonicalization Specification (`NyxCore.Specs.Mixed`)

Role: Trusted specification (`TCB Tier 1/2`, zero theorems, zero `sorry`, zero Mathlib).
Matches `crates/femcore/src/mesh/mixed.rs:102-205` and `crates/femcore/src/mesh/cells.rs:117-126`
monomorphized at `u32`.
-/

namespace NyxCore.Specs.Mixed

/-- Sorting network on 3 `UInt32` vertex IDs (`mixed.rs:145-156`). -/
def sortedTriFace (a b c : UInt32) : UInt32 × UInt32 × UInt32 :=
  let (a, b) := if a > b then (b, a) else (a, b)
  let (b, c) := if b > c then (c, b) else (b, c)
  let (a, b) := if a > b then (b, a) else (a, b)
  (a, b, c)

/-- `D_3 / S_3` index `p < 6` into `D3_PERMS` sorting `(k0, k1, k2)` with first-match
    tie-breaking (`mixed.rs:102-109, 160-167`). -/
def d3PermForKeys (k0 k1 k2 : UInt32) : UInt8 :=
  if k0 ≤ k1 && k1 ≤ k2 then 0
  else if k0 ≤ k2 && k2 ≤ k1 then 1
  else if k1 ≤ k0 && k0 ≤ k2 then 2
  else if k1 ≤ k2 && k2 ≤ k0 then 3
  else if k2 ≤ k0 && k0 ≤ k1 then 4
  else if k2 ≤ k1 && k1 ≤ k0 then 5
  else 0

/-- Apply `D_3` permutation `perm < 6` to `(v0, v1, v2)` (`mixed.rs:171-174`). -/
def d3Apply (perm : UInt8) (v0 v1 v2 : UInt32) : UInt32 × UInt32 × UInt32 :=
  match perm.toNat with
  | 0 => (v0, v1, v2)
  | 1 => (v0, v2, v1)
  | 2 => (v1, v0, v2)
  | 3 => (v1, v2, v0)
  | 4 => (v2, v0, v1)
  | _ => (v2, v1, v0)

private def quadAt (v0 v1 v2 v3 : UInt32) (i : Nat) : UInt32 :=
  match i % 4 with
  | 0 => v0
  | 1 => v1
  | 2 => v2
  | _ => v3

/-- `D_4` dihedral index `d < 8` (`rot = d &&& 3`, `flip = (d &&& 4) != 0`) matching
    `mixed.rs:180-186` (using first-minimum tie-breaking of Rust `Iterator::min_by_key`). -/
def d4DihedralForKeys (k0 k1 k2 k3 : UInt32) : UInt8 :=
  let rot : Nat :=
    if k0 ≤ k1 && k0 ≤ k2 && k0 ≤ k3 then 0
    else if k1 ≤ k2 && k1 ≤ k3 then 1
    else if k2 ≤ k3 then 2
    else 3
  let next := quadAt k0 k1 k2 k3 (rot + 1)
  let prev := quadAt k0 k1 k2 k3 (rot + 3)
  let flip : UInt8 := if prev < next then 1 else 0
  UInt8.ofNat rot ||| (flip <<< 2)

/-- Total `D_4` dihedral action for all `d : UInt8` (`mixed.rs:190-198`). -/
def d4Apply (d : UInt8) (v0 v1 v2 v3 : UInt32) : UInt32 × UInt32 × UInt32 × UInt32 :=
  let rot := (d &&& 3).toNat
  let flip := (d &&& 4) != 0
  if !flip then
    (quadAt v0 v1 v2 v3 rot, quadAt v0 v1 v2 v3 (rot + 1), quadAt v0 v1 v2 v3 (rot + 2), quadAt v0 v1 v2 v3 (rot + 3))
  else
    (quadAt v0 v1 v2 v3 rot, quadAt v0 v1 v2 v3 (rot + 3), quadAt v0 v1 v2 v3 (rot + 2), quadAt v0 v1 v2 v3 (rot + 1))

/-- Canonical cyclic quad `(d, d4Apply d v)` (`mixed.rs:202-205`). -/
def canonicalQuadByKeys (k0 k1 k2 k3 v0 v1 v2 v3 : UInt32) :
    UInt8 × (UInt32 × UInt32 × UInt32 × UInt32) :=
  let d := d4DihedralForKeys k0 k1 k2 k3
  (d, d4Apply d v0 v1 v2 v3)

/-- `femcore::mesh::cells::canonical_quad_face` (`cells.rs:117-126`). -/
def canonicalQuadFace (q0 q1 q2 q3 : UInt32) : UInt32 × UInt32 × UInt32 × UInt32 :=
  let m : Nat :=
    if q0 ≤ q1 && q0 ≤ q2 && q0 ≤ q3 then 0
    else if q1 ≤ q2 && q1 ≤ q3 then 1
    else if q2 ≤ q3 then 2
    else 3
  let next := quadAt q0 q1 q2 q3 (m + 1)
  let prev := quadAt q0 q1 q2 q3 (m + 3)
  if next ≤ prev then
    (quadAt q0 q1 q2 q3 m, next, quadAt q0 q1 q2 q3 (m + 2), prev)
  else
    (quadAt q0 q1 q2 q3 m, prev, quadAt q0 q1 q2 q3 (m + 2), next)

/-- Pairwise distinctness predicate for 3 keys (needed for `S_3` orbit uniqueness). -/
def distinct3 (a b c : UInt32) : Prop :=
  a ≠ b ∧ a ≠ c ∧ b ≠ c

/-- Pairwise distinctness predicate for 4 keys (needed for `D_4` orbit uniqueness). -/
def distinct4 (a b c d : UInt32) : Prop :=
  a ≠ b ∧ a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d ∧ c ≠ d

/-- Synthetic mutation for `d4DihedralForKeys`: flips `prev < next` to `prev ≤ next`. -/
def d4DihedralForKeysMutated (k0 k1 k2 k3 : UInt32) : UInt8 :=
  let rot : Nat :=
    if k0 ≤ k1 && k0 ≤ k2 && k0 ≤ k3 then 0
    else if k1 ≤ k2 && k1 ≤ k3 then 1
    else if k2 ≤ k3 then 2
    else 3
  let next := quadAt k0 k1 k2 k3 (rot + 1)
  let prev := quadAt k0 k1 k2 k3 (rot + 3)
  let flip : UInt8 := if prev ≤ next then 1 else 0
  UInt8.ofNat rot ||| (flip <<< 2)

end NyxCore.Specs.Mixed
