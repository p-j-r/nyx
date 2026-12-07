// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Clean-room pure-Rust 3D Constrained Delaunay Tetrahedralizer (`cdt3d`, `F2.1`).
//!
//! Architecture (strictly from published mathematical algorithms: Shewchuk 1997 adaptive exact
//! predicates, Edelsbrunner–Mücke Simulation of Simplicity, Bowyer–Watson 3D Delaunay insertion,
//! Hang Si's encroached-subsegment / subface Steiner recovery, multi-region BFS flood-fill with
//! zero-thickness `is_sheet` preservation, and constrained interior Delaunay refinement):
//!
//! 1. **Exact Predicates**: Pure-Rust Shewchuk adaptive-precision [`orient3d`] and [`insphere`]
//!    using Dekker/Shewchuk `two_sum` / `two_diff` / `two_prod` expansion arithmetic (zero FMA
//!    dependence), plus globally consistent Simulation of Simplicity ([`insphere_sos`]).
//! 2. **Deterministic Delaunay**: Morton-ordered Bowyer–Watson with walking point location and
//!    star-shaped cavity enforcement (`0 ULP` deterministic across thread counts).
//! 3. **Boundary Recovery**: Encroached-subsegment Steiner splitting (with concentric-shell acute
//!    protection) followed by 3-2 flip & subface Steiner recovery preserving exact `face_id`,
//!    `surface_id`, `crease_id`, `corner_id`, and `is_sheet` tags.
//! 4. **Multi-Region Classification & Refinement**: BFS flood-fill blocked by non-sheet PLC walls
//!    while crossing and preserving interior `is_sheet` facets, followed by constrained interior
//!    Delaunay refinement honoring target sizing and radius-edge quality bounds.

use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::SimplexMesh;
use crate::meshing::bvh3::{Aabb3, Bvh3};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

// ============================================================================
// 1. Pure-Rust Shewchuk (1997) Exact Expansion Arithmetic & Predicates
// ============================================================================

/// IEEE-754 double precision machine epsilon (`2^-53`).
const EPS: f64 = 1.110_223_024_625_156_5e-16;
/// Dekker's splitter constant `2^27 + 1` for exact `f64` product splitting.
const SPLITTER: f64 = 134_217_729.0;
/// Shewchuk `o3derrboundA = (7 + 56 * eps) * eps`.
const O3D_ERR_BOUND_A: f64 = (7.0 + 56.0 * EPS) * EPS;
/// Shewchuk `isperrboundA = (16 + 224 * eps) * eps`.
const ISP_ERR_BOUND_A: f64 = (16.0 + 224.0 * EPS) * EPS;

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let b_virt = x - a;
    let a_virt = x - b_virt;
    let b_round = b - b_virt;
    let a_round = a - a_virt;
    (x, a_round + b_round)
}

#[inline]
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let x = a - b;
    let b_virt = a - x;
    let a_virt = x + b_virt;
    let b_round = b_virt - b;
    let a_round = a - a_virt;
    (x, a_round + b_round)
}

#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = SPLITTER * a;
    let abig = c - a;
    let a_hi = c - abig;
    let a_lo = a - a_hi;
    (a_hi, a_lo)
}

#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let x = a * b;
    let (a_hi, a_lo) = split(a);
    let (b_hi, b_lo) = split(b);
    let err1 = x - (a_hi * b_hi);
    let err2 = err1 - (a_lo * b_hi);
    let err3 = err2 - (a_hi * b_lo);
    let y = (a_lo * b_lo) - err3;
    (x, y)
}

/// Sums two non-overlapping expansions `e` and `f` via Shewchuk's exact merge-add (`fast_expansion_sum`).
fn expansion_sum(e: &[f64], f: &[f64]) -> Vec<f64> {
    if e.is_empty() {
        return f.to_vec();
    }
    if f.is_empty() {
        return e.to_vec();
    }
    // Merge both expansions by ascending magnitude, then run Shewchuk's Theorem 13 sum.
    let mut merged = Vec::with_capacity(e.len() + f.len());
    let (mut ie, mut if_) = (0usize, 0usize);
    while ie < e.len() && if_ < f.len() {
        if e[ie].abs() <= f[if_].abs() {
            merged.push(e[ie]);
            ie += 1;
        } else {
            merged.push(f[if_]);
            if_ += 1;
        }
    }
    merged.extend_from_slice(&e[ie..]);
    merged.extend_from_slice(&f[if_..]);

    let mut out = Vec::with_capacity(merged.len());
    let mut q = merged[0];
    for &x in &merged[1..] {
        let (q_new, hh) = two_sum(q, x);
        if hh != 0.0 {
            out.push(hh);
        }
        q = q_new;
    }
    if q != 0.0 {
        out.push(q);
    }
    if out.len() > 8 {
        compress_expansion(&out)
    } else {
        out
    }
}

fn expansion_neg(e: &[f64]) -> Vec<f64> {
    e.iter().map(|&x| -x).collect()
}

fn expansion_sub(e: &[f64], f: &[f64]) -> Vec<f64> {
    let nf = expansion_neg(f);
    expansion_sum(e, &nf)
}

/// Multiplies expansion `e` by scalar `b` (Shewchuk Theorem 19).
fn scale_expansion(e: &[f64], b: f64) -> Vec<f64> {
    if e.is_empty() || b == 0.0 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(e.len() * 2);
    let (mut q, hh) = two_prod(e[0], b);
    if hh != 0.0 {
        out.push(hh);
    }
    for &en in &e[1..] {
        let (p_hi, p_lo) = two_prod(en, b);
        let (sum1, h1) = two_sum(q, p_lo);
        if h1 != 0.0 {
            out.push(h1);
        }
        let (sum2, h2) = two_sum(p_hi, sum1);
        if h2 != 0.0 {
            out.push(h2);
        }
        q = sum2;
    }
    if q != 0.0 {
        out.push(q);
    }
    if out.len() > 8 {
        compress_expansion(&out)
    } else {
        out
    }
}

/// Multiplies two expansions `e` and `f` exactly.
fn expansion_mul(e: &[f64], f: &[f64]) -> Vec<f64> {
    if e.is_empty() || f.is_empty() {
        return Vec::new();
    }
    let (long, short) = if e.len() >= f.len() { (e, f) } else { (f, e) };
    let mut acc = Vec::new();
    for &b in short {
        let term = scale_expansion(long, b);
        acc = expansion_sum(&acc, &term);
        if acc.len() > 8 {
            acc = compress_expansion(&acc);
        }
    }
    acc
}

/// Exact expansion for `a - b`.
fn diff_exp(a: f64, b: f64) -> Vec<f64> {
    let (hi, lo) = two_diff(a, b);
    let mut v = Vec::with_capacity(2);
    if lo != 0.0 {
        v.push(lo);
    }
    if hi != 0.0 {
        v.push(hi);
    }
    v
}

/// Compresses an expansion (Shewchuk Theorem 23) so the last component carries the exact sign
/// and the sum is accurate to 1 ULP.
fn compress_expansion(e: &[f64]) -> Vec<f64> {
    if e.len() <= 1 {
        return e.to_vec();
    }
    let mut work = e.to_vec();
    // Top-down pass
    let mut q = work[work.len() - 1];
    let mut bottom = work.len() - 1;
    for i in (0..work.len() - 1).rev() {
        let (q_new, small) = two_sum(q, work[i]);
        if small != 0.0 {
            work[bottom] = q_new;
            bottom -= 1;
            q = small;
        } else {
            q = q_new;
        }
    }
    work[bottom] = q;
    // Bottom-up pass
    let mut top = 0usize;
    let mut q2 = work[bottom];
    for i in (bottom + 1)..work.len() {
        let (q_new, small) = two_sum(work[i], q2);
        if small != 0.0 {
            work[top] = small;
            top += 1;
        }
        q2 = q_new;
    }
    if q2 != 0.0 {
        work[top] = q2;
        top += 1;
    }
    work.truncate(top);
    work
}

/// Evaluates the exact sign-preserving `f64` value of an expansion (strictly `0.0` iff the exact sum is zero).
fn expansion_estimate(e: &[f64]) -> f64 {
    let c = compress_expansion(e);
    if c.is_empty() {
        return 0.0;
    }
    // For a compressed non-overlapping expansion, the most significant component `c[last]` has the exact sign
    // of the sum and never cancels to zero when the exact sum is non-zero.
    let s: f64 = c.iter().sum();
    if s == 0.0 {
        *c.last().unwrap()
    } else {
        s
    }
}

/// Exact expansion for 2x2 determinant `a * d - b * c`.
fn det2_exp(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Vec<f64> {
    let ad = expansion_mul(a, d);
    let bc = expansion_mul(b, c);
    expansion_sub(&ad, &bc)
}

/// Adaptive-precision exact Shewchuk (1997) `orient3d(pa, pb, pc, pd)`.
///
/// Computes the exact sign of:
/// ```text
/// det [ pa - pd ]
///     [ pb - pd ]
///     [ pc - pd ]
/// ```
/// Convention (matching Shewchuk 1997): negative when `pd` lies above the counter-clockwise plane
/// `(pa, pb, pc)` (so a right-handed tet `(v0, v1, v2, v3)` satisfies `orient3d(v0, v1, v2, v3) < 0`
/// and `tet_orient(v0, v1, v2, v3) = -orient3d(v0, v1, v2, v3) > 0`).
pub fn orient3d(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3]) -> f64 {
    let adx = pa[0] - pd[0];
    let bdx = pb[0] - pd[0];
    let cdx = pc[0] - pd[0];
    let ady = pa[1] - pd[1];
    let bdy = pb[1] - pd[1];
    let cdy = pc[1] - pd[1];
    let adz = pa[2] - pd[2];
    let bdz = pb[2] - pd[2];
    let cdz = pc[2] - pd[2];

    let bdxcdy = bdx * cdy;
    let cdxbdy = cdx * bdy;
    let cdxady = cdx * ady;
    let adxcdy = adx * cdy;
    let adxbdy = adx * bdy;
    let bdxady = bdx * ady;

    let det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * adz.abs()
        + (cdxady.abs() + adxcdy.abs()) * bdz.abs()
        + (adxbdy.abs() + bdxady.abs()) * cdz.abs();
    let errbound = O3D_ERR_BOUND_A * permanent;
    if det.abs() > errbound {
        return det;
    }
    orient3d_exact(pa, pb, pc, pd)
}

/// Exact expansion-arithmetic `orient3d` (zero rounding error).
pub fn orient3d_exact(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3]) -> f64 {
    let adx = diff_exp(pa[0], pd[0]);
    let bdx = diff_exp(pb[0], pd[0]);
    let cdx = diff_exp(pc[0], pd[0]);
    let ady = diff_exp(pa[1], pd[1]);
    let bdy = diff_exp(pb[1], pd[1]);
    let cdy = diff_exp(pc[1], pd[1]);
    let adz = diff_exp(pa[2], pd[2]);
    let bdz = diff_exp(pb[2], pd[2]);
    let cdz = diff_exp(pc[2], pd[2]);

    let m_bc = det2_exp(&bdx, &bdy, &cdx, &cdy);
    let m_ca = det2_exp(&cdx, &cdy, &adx, &ady);
    let m_ab = det2_exp(&adx, &ady, &bdx, &bdy);

    let t1 = expansion_mul(&adz, &m_bc);
    let t2 = expansion_mul(&bdz, &m_ca);
    let t3 = expansion_mul(&cdz, &m_ab);
    let s12 = expansion_sum(&t1, &t2);
    let sum = expansion_sum(&s12, &t3);
    expansion_estimate(&sum)
}

/// Signed right-handed volume measure `det(v1 - v0, v2 - v0, v3 - v0) = orient3d(v1, v2, v3, v0) = -orient3d(v0, v1, v2, v3)`.
#[inline]
pub fn tet_orient(v0: [f64; 3], v1: [f64; 3], v2: [f64; 3], v3: [f64; 3]) -> f64 {
    orient3d(v1, v2, v3, v0)
}

/// Plain `f64` triple-product `6 * signed_volume` matching `SimplexMesh::measure`.
#[inline]
fn tet_det6_f64(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let w = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
}

/// Adaptive-precision exact Shewchuk (1997) `insphere(pa, pb, pc, pd, pe)`.
///
/// Computes the exact sign of:
/// ```text
/// det [ pa - pe, ||pa - pe||^2 ]
///     [ pb - pe, ||pb - pe||^2 ]
///     [ pc - pe, ||pc - pe||^2 ]
///     [ pd - pe, ||pd - pe||^2 ]
/// ```
/// For a right-handed tet `(v0, v1, v2, v3)` (`tet_orient(v0, v1, v2, v3) > 0`, i.e., `orient3d < 0`),
/// `pe` lies strictly INSIDE the circumsphere iff `insphere(v0, v1, v2, v3, pe) < 0.0`.
pub fn insphere(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], pe: [f64; 3]) -> f64 {
    let aex = pa[0] - pe[0];
    let bex = pb[0] - pe[0];
    let cex = pc[0] - pe[0];
    let dex = pd[0] - pe[0];
    let aey = pa[1] - pe[1];
    let bey = pb[1] - pe[1];
    let cey = pc[1] - pe[1];
    let dey = pd[1] - pe[1];
    let aez = pa[2] - pe[2];
    let bez = pb[2] - pe[2];
    let cez = pc[2] - pe[2];
    let dez = pd[2] - pe[2];

    let aexbey = aex * bey;
    let bexaey = bex * aey;
    let ab = aexbey - bexaey;
    let bexcey = bex * cey;
    let cexbey = cex * bey;
    let bc = bexcey - cexbey;
    let cexdey = cex * dey;
    let dexcey = dex * cey;
    let cd = cexdey - dexcey;
    let dexaey = dex * aey;
    let aexdey = aex * dey;
    let da = dexaey - aexdey;

    let aexcey = aex * cey;
    let cexaey = cex * aey;
    let ac = aexcey - cexaey;
    let bexdey = bex * dey;
    let dexbey = dex * bey;
    let bd = bexdey - dexbey;

    let abc = aez * bc - bez * ac + cez * ab;
    let bcd = bez * cd - cez * bd + dez * bc;
    let cda = cez * da + dez * ac + aez * cd;
    let dab = dez * ab + aez * bd + bez * da;

    let alift = aex * aex + aey * aey + aez * aez;
    let blift = bex * bex + bey * bey + bez * bez;
    let clift = cex * cex + cey * cey + cez * cez;
    let dlift = dex * dex + dey * dey + dez * dez;

    let det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);

    let aezplus = aez.abs();
    let bezplus = bez.abs();
    let cezplus = cez.abs();
    let dezplus = dez.abs();
    let aexbeyplus = aexbey.abs();
    let bexaeyplus = bexaey.abs();
    let bexceyplus = bexcey.abs();
    let cexbeyplus = cexbey.abs();
    let cexdeyplus = cexdey.abs();
    let dexceyplus = dexcey.abs();
    let dexaeyplus = dexaey.abs();
    let aexdeyplus = aexdey.abs();
    let aexceyplus = aexcey.abs();
    let cexaeyplus = cexaey.abs();
    let bexdeyplus = bexdey.abs();
    let dexbeyplus = dexbey.abs();

    let permanent = ((cexdeyplus + dexceyplus) * bezplus
        + (dexbeyplus + bexdeyplus) * cezplus
        + (bexceyplus + cexbeyplus) * dezplus)
        * alift
        + ((dexaeyplus + aexdeyplus) * cezplus
            + (aexceyplus + cexaeyplus) * dezplus
            + (cexdeyplus + dexceyplus) * aezplus)
            * blift
        + ((aexbeyplus + bexaeyplus) * dezplus
            + (bexdeyplus + dexbeyplus) * aezplus
            + (dexaeyplus + aexdeyplus) * bezplus)
            * clift
        + ((bexceyplus + cexbeyplus) * aezplus
            + (cexaeyplus + aexceyplus) * bezplus
            + (aexbeyplus + bexaeyplus) * cezplus)
            * dlift;
    let errbound = ISP_ERR_BOUND_A * permanent;
    if det.abs() > errbound {
        return det;
    }
    insphere_exact(pa, pb, pc, pd, pe)
}

/// Exact expansion-arithmetic `insphere` (zero rounding error).
pub fn insphere_exact(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], pe: [f64; 3]) -> f64 {
    let aex = diff_exp(pa[0], pe[0]);
    let bex = diff_exp(pb[0], pe[0]);
    let cex = diff_exp(pc[0], pe[0]);
    let dex = diff_exp(pd[0], pe[0]);

    let aey = diff_exp(pa[1], pe[1]);
    let bey = diff_exp(pb[1], pe[1]);
    let cey = diff_exp(pc[1], pe[1]);
    let dey = diff_exp(pd[1], pe[1]);

    let aez = diff_exp(pa[2], pe[2]);
    let bez = diff_exp(pb[2], pe[2]);
    let cez = diff_exp(pc[2], pe[2]);
    let dez = diff_exp(pd[2], pe[2]);

    let ab = det2_exp(&aex, &aey, &bex, &bey);
    let bc = det2_exp(&bex, &bey, &cex, &cey);
    let cd = det2_exp(&cex, &cey, &dex, &dey);
    let da = det2_exp(&dex, &dey, &aex, &aey);
    let ac = det2_exp(&aex, &aey, &cex, &cey);
    let bd = det2_exp(&bex, &bey, &dex, &dey);

    let abc = expansion_sum(
        &expansion_sub(&expansion_mul(&aez, &bc), &expansion_mul(&bez, &ac)),
        &expansion_mul(&cez, &ab),
    );
    let bcd = expansion_sum(
        &expansion_sub(&expansion_mul(&bez, &cd), &expansion_mul(&cez, &bd)),
        &expansion_mul(&dez, &bc),
    );
    let cda = expansion_sum(
        &expansion_sum(&expansion_mul(&cez, &da), &expansion_mul(&dez, &ac)),
        &expansion_mul(&aez, &cd),
    );
    let dab = expansion_sum(
        &expansion_sum(&expansion_mul(&dez, &ab), &expansion_mul(&aez, &bd)),
        &expansion_mul(&bez, &da),
    );

    let lift = |dx: &[f64], dy: &[f64], dz: &[f64]| -> Vec<f64> {
        let sxy = expansion_sum(&expansion_mul(dx, dx), &expansion_mul(dy, dy));
        expansion_sum(&sxy, &expansion_mul(dz, dz))
    };
    let alift = lift(&aex, &aey, &aez);
    let blift = lift(&bex, &bey, &bez);
    let clift = lift(&cex, &cey, &cez);
    let dlift = lift(&dex, &dey, &dez);

    let term1 = expansion_sub(&expansion_mul(&dlift, &abc), &expansion_mul(&clift, &dab));
    let term2 = expansion_sub(&expansion_mul(&blift, &cda), &expansion_mul(&alift, &bcd));
    let det = expansion_sum(&term1, &term2);
    expansion_estimate(&det)
}

/// Deterministic Simulation of Simplicity (Edelsbrunner–Mücke) tie-breaking for `insphere` on a
/// positively oriented tetrahedron `(v0, v1, v2, v3)` (`tet_orient > 0`).
///
/// Returns `true` iff vertex `vp` lies inside the symbolically perturbed circumsphere of `tet`.
/// Because the perturbation depends solely on the global vertex indices, all tetrahedra make
/// globally consistent decisions on cospherical configurations (cubes, grids, cylinders).
pub fn in_circumsphere_sos(pts: &[[f64; 3]], tet: [u32; 4], vp: u32) -> bool {
    let val = insphere(
        pts[tet[0] as usize],
        pts[tet[1] as usize],
        pts[tet[2] as usize],
        pts[tet[3] as usize],
        pts[vp as usize],
    );
    if val != 0.0 {
        return val < 0.0;
    }
    // Sort the 5 vertex IDs ascending, tracking permutation parity.
    let mut arr = [tet[0], tet[1], tet[2], tet[3], vp];
    let mut swaps = 0usize;
    for i in 1..5 {
        let mut j = i;
        while j > 0 && arr[j - 1] > arr[j] {
            arr.swap(j - 1, j);
            swaps += 1;
            j -= 1;
        }
    }
    let perm_sign = if swaps.is_multiple_of(2) { 1.0 } else { -1.0 };
    // Symbolic lift perturbation w_k -> w_k + eps^(k+1): smallest vertex index has dominant weight.
    for drop_k in 0..5 {
        let mut q = [[0.0f64; 3]; 4];
        let mut m = 0usize;
        for (idx, &vid) in arr.iter().enumerate() {
            if idx != drop_k {
                q[m] = pts[vid as usize];
                m += 1;
            }
        }
        let o = orient3d(q[0], q[1], q[2], q[3]);
        if o != 0.0 {
            let cof_sign = if drop_k.is_multiple_of(2) { -1.0 } else { 1.0 };
            let perturbed = perm_sign * cof_sign * o;
            return perturbed < 0.0;
        }
    }
    false
}

// ============================================================================
// 2. Public PLC Input, Options, Output, and Report Structs
// ============================================================================

/// One tagged PLC surface triangle (1-to-1 mirror of `geom::surface3::PlcTri`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PlcTri3 {
    pub v: [u32; 3],
    pub face_id: u32,
    pub surface_id: u32,
    /// Region on the `+n` side of `(v1 - v0) × (v2 - v0)` (`None` = void).
    pub region_pos: Option<u32>,
    /// Region on the `-n` side (`None` = void; interior sheets satisfy `region_pos == region_neg`).
    pub region_neg: Option<u32>,
    /// True for zero-thickness interior sheets preserved conformally on both sides.
    pub is_sheet: bool,
}

/// One tagged PLC crease edge (1-to-1 mirror of `geom::surface3::PlcCreaseEdge`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PlcCrease3 {
    pub v: [u32; 2],
    pub crease_id: u32,
    pub is_periodic_twin: Option<u32>,
}

/// One tagged PLC corner vertex (1-to-1 mirror of `geom::surface3::PlcCorner`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlcCorner3 {
    pub v: u32,
    pub corner_id: u32,
    pub p_exact: [f64; 3],
}

/// Optional explicit interior point seed assigning a volumetric region ID during flood-fill.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegionSeed3 {
    pub p: [f64; 3],
    pub region_id: u32,
}

/// Box-scoped target edge length rule: `(lo, hi, optional region_ids, h)`.
pub type BoxSizeRule3 = ([f64; 3], [f64; 3], Option<Vec<u32>>, f64);

/// Self-contained 3D Piecewise Linear Complex input for [`tetrahedralize_plc`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PlcInput3 {
    pub verts: Vec<[f64; 3]>,
    pub tris: Vec<PlcTri3>,
    pub creases: Vec<PlcCrease3>,
    pub corners: Vec<PlcCorner3>,
    /// Optional target maximum edge length per region (`region_id -> h`).
    pub region_sizes: BTreeMap<u32, f64>,
    /// Optional target maximum edge length per face (`face_id -> h`).
    pub face_sizes: BTreeMap<u32, f64>,
    /// Optional explicit region seeds supplementing `PlcTri3::{region_pos, region_neg}`.
    pub region_seeds: Vec<RegionSeed3>,
    /// Optional box-scoped target edge lengths: `(lo, hi, optional region_ids, h)` (`O2-1`).
    pub box_sizes: Vec<BoxSizeRule3>,
}

impl From<&geom::surface3::TaggedPlc> for PlcInput3 {
    fn from(plc: &geom::surface3::TaggedPlc) -> Self {
        PlcInput3 {
            verts: plc.verts.clone(),
            tris: plc
                .tris
                .iter()
                .map(|t| PlcTri3 {
                    v: t.v,
                    face_id: t.face_id.0,
                    surface_id: t.surface_id.0,
                    region_pos: t.region_pos,
                    region_neg: t.region_neg,
                    is_sheet: t.is_sheet,
                })
                .collect(),
            creases: plc
                .creases
                .iter()
                .map(|c| PlcCrease3 {
                    v: c.v,
                    crease_id: c.crease_id.0,
                    is_periodic_twin: c.is_periodic_twin,
                })
                .collect(),
            corners: plc
                .corners
                .iter()
                .map(|c| PlcCorner3 {
                    v: c.v,
                    corner_id: c.corner_id.0,
                    p_exact: c.p_exact,
                })
                .collect(),
            region_sizes: BTreeMap::new(),
            face_sizes: BTreeMap::new(),
            region_seeds: Vec::new(),
            box_sizes: Vec::new(),
        }
    }
}

/// Converts a `geom::surface3::TaggedPlc` into a compacted [`PlcInput3`] honoring region skips
/// (e.g. structured PML outer shells, `RegionKind::Hole`, `RegionKind::Void`) and per-region /
/// per-face target edge lengths.
///
/// `PlcTri::{region_pos, region_neg}` are 0-based indices into `labels.domains` / `skip`. Any
/// skipped/hole/void region is mapped to `None` (exterior); triangles with `None` on both sides
/// are dropped, and unused vertices/creases/corners are compacted deterministically.
pub fn plc_input_from_tagged_filtered(
    plc: &geom::surface3::TaggedPlc,
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    region_h: &[f64],
    face_h: &BTreeMap<u32, f64>,
    skip: &[bool],
) -> PlcInput3 {
    let nr = labels.domains.len().min(ev.regions().len());
    let is_kept = |r: u32| -> bool {
        let idx = r as usize;
        idx < nr
            && !skip.get(idx).copied().unwrap_or(false)
            && !matches!(
                labels.domains[idx].kind,
                geom::model::RegionKind::Hole | geom::model::RegionKind::Void
            )
    };

    // 1. Filter triangles and track referenced vertices in deterministic order.
    let mut kept_tris: Vec<PlcTri3> = Vec::with_capacity(plc.tris.len());
    let mut used = vec![false; plc.verts.len()];
    for t in &plc.tris {
        let rp = t.region_pos.filter(|&r| is_kept(r));
        let rn = t.region_neg.filter(|&r| is_kept(r));
        if rp.is_none() && rn.is_none() {
            continue;
        }
        // Only treat a facet as a two-sided interior sheet if both sides remain in the kept interior.
        let eff_is_sheet = t.is_sheet && rp.is_some() && rn.is_some();
        for &vi in &t.v {
            if let Some(slot) = used.get_mut(vi as usize) {
                *slot = true;
            }
        }
        kept_tris.push(PlcTri3 {
            v: t.v,
            face_id: t.face_id.0,
            surface_id: t.surface_id.0,
            region_pos: rp,
            region_neg: rn,
            is_sheet: eff_is_sheet,
        });
    }

    // 2. Compact vertices and remap triangles, creases, and corners.
    let mut old_to_new = vec![u32::MAX; plc.verts.len()];
    let mut verts = Vec::with_capacity(plc.verts.len());
    for (old_i, &p) in plc.verts.iter().enumerate() {
        if used[old_i] {
            old_to_new[old_i] = verts.len() as u32;
            verts.push(p);
        }
    }
    let mut kept_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    for t in &mut kept_tris {
        t.v = [
            old_to_new[t.v[0] as usize],
            old_to_new[t.v[1] as usize],
            old_to_new[t.v[2] as usize],
        ];
        kept_edges.insert(sorted_edge(t.v[0], t.v[1]));
        kept_edges.insert(sorted_edge(t.v[1], t.v[2]));
        kept_edges.insert(sorted_edge(t.v[2], t.v[0]));
    }
    let mut creases = Vec::with_capacity(plc.creases.len());
    for c in &plc.creases {
        let a = old_to_new.get(c.v[0] as usize).copied().unwrap_or(u32::MAX);
        let b = old_to_new.get(c.v[1] as usize).copied().unwrap_or(u32::MAX);
        if a != u32::MAX && b != u32::MAX && a != b && kept_edges.contains(&sorted_edge(a, b)) {
            creases.push(PlcCrease3 {
                v: [a, b],
                crease_id: c.crease_id.0,
                is_periodic_twin: c.is_periodic_twin,
            });
        }
    }
    let mut corners = Vec::with_capacity(plc.corners.len());
    for c in &plc.corners {
        let nv = old_to_new.get(c.v as usize).copied().unwrap_or(u32::MAX);
        if nv != u32::MAX {
            corners.push(PlcCorner3 {
                v: nv,
                corner_id: c.corner_id.0,
                p_exact: c.p_exact,
            });
        }
    }

    let mut region_sizes = BTreeMap::new();
    for (r, &h) in region_h.iter().enumerate() {
        if is_kept(r as u32) && h.is_finite() && h > 0.0 {
            region_sizes.insert(r as u32, h);
        }
    }
    let mut face_sizes = BTreeMap::new();
    for (&fid, &h) in face_h {
        if h.is_finite() && h > 0.0 {
            face_sizes.insert(fid, h);
        }
    }

    PlcInput3 {
        verts,
        tris: kept_tris,
        creases,
        corners,
        region_sizes,
        face_sizes,
        region_seeds: Vec::new(),
        box_sizes: Vec::new(),
    }
}

/// Options controlling 3D CDT boundary recovery and interior Delaunay refinement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cdt3dOptions {
    /// Global maximum interior edge length (`None`: no global size refinement beyond PLC recovery).
    pub max_edge_len: Option<f64>,
    /// Maximum circumradius-to-shortest-edge ratio `B` for interior Delaunay refinement (default `2.0`).
    pub max_radius_edge_ratio: f64,
    /// Upper bound on total Steiner points inserted across recovery + refinement (default `250_000`).
    pub max_steiner_points: usize,
    /// Upper bound on interior refinement points (default `50_000`).
    pub max_refine_points: usize,
}

impl Default for Cdt3dOptions {
    fn default() -> Self {
        Self {
            max_edge_len: None,
            max_radius_edge_ratio: 2.0,
            max_steiner_points: 250_000,
            max_refine_points: 50_000,
        }
    }
}

/// One conforming boundary, interface, or interior sheet triangle emitted by [`tetrahedralize_plc`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedFacet3 {
    pub v: [u32; 3],
    pub face_id: u32,
    pub surface_id: u32,
    /// 1-based boundary label (`face_id as i32 + 1`).
    pub label: i32,
    pub is_sheet: bool,
    pub region_pos: Option<u32>,
    pub region_neg: Option<u32>,
}

/// One conforming sub-edge of a tagged crease emitted by [`tetrahedralize_plc`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedCreaseEdge3 {
    pub v: [u32; 2],
    pub crease_id: u32,
}

/// One tagged corner vertex emitted by [`tetrahedralize_plc`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedCorner3 {
    pub v: u32,
    pub corner_id: u32,
}

/// Diagnostic summary of a [`tetrahedralize_plc`] run.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cdt3dReport {
    pub input_vertices: usize,
    pub input_tris: usize,
    pub steiner_segment_points: usize,
    pub steiner_facet_points: usize,
    pub steiner_interior_points: usize,
    pub output_vertices: usize,
    pub output_tets: usize,
    pub output_facets: usize,
    pub regions: usize,
    pub refine_capped: bool,
}

/// Complete output of [`tetrahedralize_plc`] carrying exact tetrahedral connectivity, 1-based domain
/// labels, and tagged boundary/sheet/crease/corner metadata for downstream `adapt::topo3` (`F1.1`)
/// and solver ingestion.
#[derive(Clone, Debug)]
pub struct Cdt3dOutput {
    pub verts: Vec<[f64; 3]>,
    pub tets: Vec<[u32; 4]>,
    /// 1-based domain ID per tetrahedron (`region_id + 1`).
    pub domain_ids: Vec<i32>,
    pub facets: Vec<TaggedFacet3>,
    pub crease_edges: Vec<TaggedCreaseEdge3>,
    pub corners: Vec<TaggedCorner3>,
    pub report: Cdt3dReport,
}

impl Cdt3dOutput {
    /// Converts the CDT output into a native 3D [`CellMesh<3>`].
    pub fn to_cell_mesh(&self) -> CellMesh<3> {
        let mut cm = CellMesh::<3>::new();
        cm.points = self.verts.clone();
        for (t, &dom) in self.tets.iter().zip(&self.domain_ids) {
            cm.push_cell(CellType::Tet, t, dom);
        }
        for f in &self.facets {
            cm.push_facet(&f.v, f.label);
        }
        cm
    }

    /// Converts the CDT output into a checked 3D [`SimplexMesh`].
    pub fn to_simplex_mesh(&self) -> Result<SimplexMesh, String> {
        let points: Vec<f64> = self.verts.iter().flat_map(|p| p.iter().copied()).collect();
        let cells: Vec<u32> = self.tets.iter().flat_map(|t| t.iter().copied()).collect();
        let facets: Vec<u32> = self
            .facets
            .iter()
            .flat_map(|f| f.v.iter().copied())
            .collect();
        let facet_labels: Vec<i32> = self.facets.iter().map(|f| f.label).collect();
        let sm = SimplexMesh::new(
            3,
            points,
            cells,
            self.domain_ids.clone(),
            facets,
            facet_labels,
        );
        sm.check()?;
        Ok(sm)
    }

    /// Converts the CDT output into a checked solver [`SimplexMesh`] using `labels` to map
    /// 0-based region indices to 1-based `LabelMap::domains[r].id` and 0-based `face_id` to
    /// `labels.label_of_edge(face_id)`.
    pub fn to_solver_mesh_with_labels(
        &self,
        labels: &geom::labels::LabelMap,
    ) -> Result<SimplexMesh, String> {
        let points: Vec<f64> = self.verts.iter().flat_map(|p| p.iter().copied()).collect();
        let cells: Vec<u32> = self.tets.iter().flat_map(|t| t.iter().copied()).collect();
        let cell_labels: Vec<i32> = self
            .domain_ids
            .iter()
            .map(|&d| {
                if d >= 1 {
                    labels.domains.get((d - 1) as usize).map_or(d, |dom| dom.id)
                } else {
                    d
                }
            })
            .collect();
        let facets: Vec<u32> = self
            .facets
            .iter()
            .flat_map(|f| f.v.iter().copied())
            .collect();
        let facet_labels: Vec<i32> = self
            .facets
            .iter()
            .map(|f| labels.label_of_edge(f.face_id).unwrap_or(f.label))
            .collect();
        let sm = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
        sm.check()?;
        Ok(sm)
    }

    /// Converts the CDT output directly into `(adapt::work::SimplexMesh<3>, TaggedTopo3)` using
    /// `labels` for domain and boundary/interface/sheet ID translation so it can be ingested
    /// losslessly by `Work3::from_tagged_mesh` / `adapt3_with_tagged`.
    pub fn to_tagged_adapt_mesh(
        &self,
        labels: &geom::labels::LabelMap,
    ) -> Result<
        (
            crate::adapt::work::SimplexMesh<3>,
            crate::adapt::topo3::TaggedTopo3,
        ),
        String,
    > {
        let mut work = crate::adapt::work::SimplexMesh::<3> {
            points: self.verts.clone(),
            ..Default::default()
        };
        let mut cell_dom_ids: Vec<i32> = Vec::with_capacity(self.tets.len());
        let mut face_owners: BTreeMap<[u32; 3], Vec<usize>> = BTreeMap::new();
        for (ci, (t, &d)) in self.tets.iter().zip(&self.domain_ids).enumerate() {
            let dom_id = if d >= 1 {
                labels.domains.get((d - 1) as usize).map_or(d, |dom| dom.id)
            } else {
                d
            };
            work.push_cell(t, dom_id);
            cell_dom_ids.push(dom_id);
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                face_owners
                    .entry(sorted_face(t[f[0]], t[f[1]], t[f[2]]))
                    .or_default()
                    .push(ci);
            }
        }

        let mut tags = crate::adapt::topo3::TaggedTopo3::default();
        let mut surf_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
        for f in &self.facets {
            let fk = sorted_face(f.v[0], f.v[1], f.v[2]);
            let Some(owners) = face_owners.get(&fk) else {
                continue;
            };
            let bnd_lab = labels.label_of_edge(f.face_id).unwrap_or(f.label);
            match owners.len() {
                1 => {
                    work.push_facet(&f.v, bnd_lab);
                    tags.insert_face(f.v, bnd_lab, false);
                    surf_edges.insert(sorted_edge(f.v[0], f.v[1]));
                    surf_edges.insert(sorted_edge(f.v[1], f.v[2]));
                    surf_edges.insert(sorted_edge(f.v[2], f.v[0]));
                }
                2 => {
                    let (l0, l1) = (cell_dom_ids[owners[0]], cell_dom_ids[owners[1]]);
                    if f.is_sheet {
                        work.push_facet(&f.v, bnd_lab);
                        tags.insert_face(f.v, bnd_lab, true);
                        surf_edges.insert(sorted_edge(f.v[0], f.v[1]));
                        surf_edges.insert(sorted_edge(f.v[1], f.v[2]));
                        surf_edges.insert(sorted_edge(f.v[2], f.v[0]));
                    } else if l0 != l1 {
                        // Non-sheet interior interfaces live in `tags.face_tags` (not `work.facets`).
                        tags.insert_face(f.v, bnd_lab, false);
                        surf_edges.insert(sorted_edge(f.v[0], f.v[1]));
                        surf_edges.insert(sorted_edge(f.v[1], f.v[2]));
                        surf_edges.insert(sorted_edge(f.v[2], f.v[0]));
                    }
                }
                _ => {}
            }
        }
        for cr in &self.crease_edges {
            let ek = sorted_edge(cr.v[0], cr.v[1]);
            if surf_edges.contains(&ek) {
                tags.insert_crease(ek[0], ek[1], cr.crease_id);
            }
        }
        for cn in &self.corners {
            if (cn.v as usize) < self.verts.len() {
                tags.insert_corner(cn.v);
            }
        }
        work.check_with_sheets(&tags.sheet_labels())?;
        Ok((work, tags))
    }
}

// ============================================================================
// 3. Internal Bowyer–Watson 3D Delaunay Engine
// ============================================================================

const NONE: u32 = u32::MAX;

/// Outward-oriented local face opposite vertex `k` of a positively oriented tet `(v0, v1, v2, v3)`:
/// `tet_orient(f0, f1, f2, v[k]) < 0`, so coning from an interior point `p` as `[f0, f2, f1, p]`
/// produces a strictly positive tet (`tet_orient > 0`).
const OUTWARD_FACE: [[usize; 3]; 4] = [
    [1, 2, 3], // opposite v0
    [0, 3, 2], // opposite v1
    [0, 1, 3], // opposite v2
    [0, 2, 1], // opposite v3
];

const TET_EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

#[inline]
fn sorted_edge(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

#[inline]
fn sorted_face(a: u32, b: u32, c: u32) -> [u32; 3] {
    let mut f = [a, b, c];
    f.sort_unstable();
    f
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub3(a, b);
    dot3(d, d)
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    dist2(a, b).sqrt()
}

/// 30-bit 3D Morton code (10 bits per axis) for cache-friendly, deterministic vertex insertion order.
fn morton3(p: [f64; 3], lo: [f64; 3], inv_span: [f64; 3]) -> u32 {
    let expand = |mut x: u32| -> u32 {
        x &= 0x3FF;
        x = (x | (x << 16)) & 0x0300_00FF;
        x = (x | (x << 8)) & 0x0300_F00F;
        x = (x | (x << 4)) & 0x030C_30C3;
        x = (x | (x << 2)) & 0x0924_9249;
        x
    };
    let q = |k: usize| -> u32 {
        (((p[k] - lo[k]) * inv_span[k]).clamp(0.0, 1.0) * 1023.0).round() as u32
    };
    expand(q(0)) | (expand(q(1)) << 1) | (expand(q(2)) << 2)
}

#[derive(Clone, Copy, Debug)]
struct Tet {
    v: [u32; 4],
    nb: [u32; 4],
    alive: bool,
}

struct Delaunay3 {
    pts: Vec<[f64; 3]>,
    tets: Vec<Tet>,
    last_tet: u32,
}

type IncidenceMap = (Vec<Vec<u32>>, HashMap<[u32; 2], Vec<u32>>);

impl Delaunay3 {
    fn new(lo: [f64; 3], hi: [f64; 3]) -> Self {
        let cen = [
            0.5 * (lo[0] + hi[0]),
            0.5 * (lo[1] + hi[1]),
            0.5 * (lo[2] + hi[2]),
        ];
        let diag = dist3(lo, hi).max(1e-30);
        let r = 20.0 * diag;
        // Enclosing super-tetrahedron containing `cen +/- r` strictly in its interior.
        let s0 = [cen[0] - r, cen[1] - r, cen[2] - r];
        let s1 = [cen[0] + 3.0 * r, cen[1] - r, cen[2] - r];
        let s2 = [cen[0] - r, cen[1] + 3.0 * r, cen[2] - r];
        let s3 = [cen[0] - r, cen[1] - r, cen[2] + 3.0 * r];
        debug_assert!(tet_orient(s0, s1, s2, s3) > 0.0);
        Self {
            pts: vec![s0, s1, s2, s3],
            tets: vec![Tet {
                v: [0, 1, 2, 3],
                nb: [NONE; 4],
                alive: true,
            }],
            last_tet: 0,
        }
    }

    #[inline]
    fn is_super(v: u32) -> bool {
        v < 4
    }

    /// Walking point location returning an alive tet containing `p` (on boundary or strictly inside).
    fn locate(&self, p: [f64; 3]) -> Option<u32> {
        let mut cur = self.last_tet;
        if (cur as usize) >= self.tets.len() || !self.tets[cur as usize].alive {
            cur = self.tets.iter().position(|t| t.alive)? as u32;
        }
        self.locate_walk(cur, p)
    }

    /// Walking point location starting from `start_tet` (avoiding unrelated cross-domain walks).
    fn locate_from(&self, start_tet: u32, p: [f64; 3]) -> Option<u32> {
        let cur = if (start_tet as usize) < self.tets.len() && self.tets[start_tet as usize].alive {
            start_tet
        } else {
            self.last_tet
        };
        if (cur as usize) >= self.tets.len() || !self.tets[cur as usize].alive {
            let first = self.tets.iter().position(|t| t.alive)? as u32;
            return self.locate_walk(first, p);
        }
        self.locate_walk(cur, p)
    }

    fn locate_walk(&self, mut cur: u32, p: [f64; 3]) -> Option<u32> {
        let max_steps = (self.tets.len() * 2).clamp(64, 4096);
        for step in 0..max_steps {
            let t = &self.tets[cur as usize];
            let mut walked = false;
            for offset in 0..4 {
                let k = (offset + step) & 3;
                let f = OUTWARD_FACE[k];
                if tet_orient(
                    self.pts[t.v[f[0]] as usize],
                    self.pts[t.v[f[1]] as usize],
                    self.pts[t.v[f[2]] as usize],
                    p,
                ) > 0.0
                {
                    let nxt = t.nb[k];
                    if nxt != NONE && self.tets[nxt as usize].alive {
                        cur = nxt;
                        walked = true;
                        break;
                    }
                }
            }
            if !walked {
                return Some(cur);
            }
        }
        // Fallback linear scan if walk cycled due to extreme degeneracy.
        for (i, t) in self.tets.iter().enumerate() {
            if !t.alive {
                continue;
            }
            let inside = (0..4).all(|k| {
                let f = OUTWARD_FACE[k];
                tet_orient(
                    self.pts[t.v[f[0]] as usize],
                    self.pts[t.v[f[1]] as usize],
                    self.pts[t.v[f[2]] as usize],
                    p,
                ) <= 0.0
            });
            if inside {
                return Some(i as u32);
            }
        }
        None
    }

    /// Inserts existing vertex index `vid` (already pushed in `self.pts`) via Bowyer–Watson.
    /// When `blocked_faces` is `Some(set)`, cavity expansion never crosses any face in `set`
    /// (constrained Bowyer–Watson for interior Delaunay refinement). When `region_filter` is
    /// `Some((tags, reg))`, cavity initiation and expansion remain strictly inside region `reg`.
    /// Returns `true` if `vid` was inserted cleanly, `false` if skipped (duplicate or non-star-shaped).
    fn insert_vertex(
        &mut self,
        vid: u32,
        blocked_faces: Option<&BTreeSet<[u32; 3]>>,
        region_filter: Option<(&[u32], u32)>,
    ) -> bool {
        self.insert_vertex_impl(vid, blocked_faces, None, region_filter, None)
    }

    fn insert_vertex_fast(
        &mut self,
        vid: u32,
        blocked_faces: &HashSet<[u32; 3]>,
        region_filter: Option<(&[u32], u32)>,
        seed_hint: Option<u32>,
    ) -> bool {
        self.insert_vertex_impl(vid, None, Some(blocked_faces), region_filter, seed_hint)
    }

    fn insert_vertex_impl(
        &mut self,
        vid: u32,
        blocked_btree: Option<&BTreeSet<[u32; 3]>>,
        blocked_hash: Option<&HashSet<[u32; 3]>>,
        region_filter: Option<(&[u32], u32)>,
        seed_hint: Option<u32>,
    ) -> bool {
        let p = self.pts[vid as usize];
        let seed = match seed_hint
            .filter(|&s| (s as usize) < self.tets.len() && self.tets[s as usize].alive)
        {
            Some(s) => s,
            None => match self.locate(p) {
                Some(s) => s,
                None => return false,
            },
        };
        if let Some((tags, reg)) = region_filter {
            if tags.get(seed as usize).copied() != Some(reg) {
                return false;
            }
        }

        // Check for exact coincident vertex inside `seed`.
        for &ev in &self.tets[seed as usize].v {
            if self.pts[ev as usize] == p {
                return false;
            }
        }

        let is_blocked = |fk: &[u32; 3]| -> bool {
            blocked_hash.is_some_and(|h| h.contains(fk))
                || blocked_btree.is_some_and(|b| b.contains(fk))
        };

        let encloses_blocked = |cand: u32, set: &HashSet<u32>| -> bool {
            if let Some((tags, reg)) = region_filter {
                if tags.get(cand as usize).copied() != Some(reg) {
                    return true;
                }
            }
            if blocked_hash.is_none() && blocked_btree.is_none() {
                return false;
            }
            let ct = self.tets[cand as usize];
            for ck in 0..4 {
                let cnb = ct.nb[ck];
                if cnb != NONE && set.contains(&cnb) {
                    let cf = OUTWARD_FACE[ck];
                    if is_blocked(&sorted_face(ct.v[cf[0]], ct.v[cf[1]], ct.v[cf[2]])) {
                        return true;
                    }
                }
            }
            false
        };

        // Step A: Coplanar-face / edge seed closure.
        // If `p` lies on a shared face or edge of `seed` (`tet_orient == 0`), include every adjacent
        // alive tet that also contains `p` in its closed simplex so `seed_set` is strictly star-shaped.
        let mut seed_set: HashSet<u32> = HashSet::new();
        let mut seed_order: Vec<u32> = Vec::new();
        let mut sq: VecDeque<u32> = VecDeque::new();
        seed_set.insert(seed);
        seed_order.push(seed);
        sq.push_back(seed);
        while let Some(ti) = sq.pop_front() {
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                if tet_orient(
                    self.pts[t.v[f[0]] as usize],
                    self.pts[t.v[f[1]] as usize],
                    self.pts[t.v[f[2]] as usize],
                    p,
                ) != 0.0
                {
                    continue;
                }
                let nb = t.nb[k];
                if nb == NONE || !self.tets[nb as usize].alive || seed_set.contains(&nb) {
                    continue;
                }
                if encloses_blocked(nb, &seed_set) {
                    continue;
                }
                let nt = self.tets[nb as usize];
                let contains_p = (0..4).all(|nk| {
                    let nf = OUTWARD_FACE[nk];
                    tet_orient(
                        self.pts[nt.v[nf[0]] as usize],
                        self.pts[nt.v[nf[1]] as usize],
                        self.pts[nt.v[nf[2]] as usize],
                        p,
                    ) <= 0.0
                });
                if contains_p {
                    for &ev in &nt.v {
                        if self.pts[ev as usize] == p {
                            return false;
                        }
                    }
                    seed_set.insert(nb);
                    seed_order.push(nb);
                    sq.push_back(nb);
                }
            }
        }

        // Step B: BFS from `seed_set` collecting all alive tets whose circumsphere contains `vid` (under SoS).
        let mut in_cav: HashSet<u32> = seed_set.clone();
        let mut cav_order: Vec<u32> = seed_order.clone();
        let mut queue: VecDeque<u32> = seed_order.iter().copied().collect();
        while let Some(ti) = queue.pop_front() {
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !self.tets[nb as usize].alive || in_cav.contains(&nb) {
                    continue;
                }
                if encloses_blocked(nb, &in_cav) {
                    continue;
                }
                if in_circumsphere_sos(&self.pts, self.tets[nb as usize].v, vid) {
                    in_cav.insert(nb);
                    cav_order.push(nb);
                    queue.push_back(nb);
                }
            }
        }

        // Step C: Enforce strict star-shapedness: every cavity boundary face `(f0, f1, f2)` must satisfy
        // `tet_orient(f0, f2, f1, p) > 0.0`. Shrink non-seed cavity tets violating visibility.
        loop {
            let mut bad: Vec<u32> = Vec::new();
            for &ti in &cav_order {
                if seed_set.contains(&ti) {
                    continue;
                }
                let t = self.tets[ti as usize];
                let mut violates = false;
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !in_cav.contains(&nb) {
                        let f = OUTWARD_FACE[k];
                        let (pa, pb, pc) = (
                            self.pts[t.v[f[0]] as usize],
                            self.pts[t.v[f[1]] as usize],
                            self.pts[t.v[f[2]] as usize],
                        );
                        if tet_orient(pa, pc, pb, p) <= 0.0 || tet_det6_f64(pa, pc, pb, p) <= 0.0 {
                            violates = true;
                            break;
                        }
                    }
                }
                if violates {
                    bad.push(ti);
                }
            }
            if bad.is_empty() {
                break;
            }
            for ti in bad {
                in_cav.remove(&ti);
            }
            // Keep only the component connected to `seed_set` so the cavity remains a single topological ball.
            let mut reach: HashSet<u32> = seed_set.clone();
            let mut reach_order: Vec<u32> = seed_order.clone();
            let mut q2: VecDeque<u32> = seed_order.iter().copied().collect();
            while let Some(ti) = q2.pop_front() {
                let t = self.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb != NONE && in_cav.contains(&nb) && reach.insert(nb) {
                        reach_order.push(nb);
                        q2.push_back(nb);
                    }
                }
            }
            in_cav = reach;
            cav_order = reach_order;
        }

        // Step D: Expand across any unblocked coplanar or `f64`-degenerate cavity boundary face
        // (`tet_orient == 0.0` or `tet_det6_f64 <= 0.0`) so boundary-coplanar Steiner insertions
        // never create zero-measure slivers.
        for _ in 0..64 {
            let mut expand: Option<u32> = None;
            for &ti in &cav_order {
                let t = self.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !self.tets[nb as usize].alive || in_cav.contains(&nb) {
                        continue;
                    }
                    let f = OUTWARD_FACE[k];
                    let (a, b, c) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                    let (pa, pb, pc) = (
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[c as usize],
                    );
                    let o = tet_orient(pa, pc, pb, p);
                    if (o == 0.0 || (o > 0.0 && tet_det6_f64(pa, pc, pb, p) <= 0.0))
                        && !encloses_blocked(nb, &in_cav)
                    {
                        expand = Some(nb);
                        break;
                    }
                }
                if expand.is_some() {
                    break;
                }
            }
            if let Some(nb) = expand {
                seed_set.insert(nb);
                seed_order.push(nb);
                in_cav.insert(nb);
                cav_order.push(nb);
            } else {
                break;
            }
        }

        // Collect cavity boundary faces and verify strict positive volume for all new tets.
        // Entry: (f0, f1, f2, outer_nb, outer_slot)
        let mut bfaces: Vec<(u32, u32, u32, u32, usize)> = Vec::new();
        for &ti in &cav_order {
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !in_cav.contains(&nb) {
                    let f = OUTWARD_FACE[k];
                    let (a, b, c) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                    let (pa, pb, pc) = (
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[c as usize],
                    );
                    if tet_orient(pa, pc, pb, p) <= 0.0 || tet_det6_f64(pa, pc, pb, p) <= 0.0 {
                        // Point lies directly on a seed boundary face and cannot form a positive tet
                        // without expanding across a blocked face; skip cleanly.
                        return false;
                    }
                    let outer_slot = if nb != NONE {
                        let Some(slot) = self.tets[nb as usize].nb.iter().position(|&x| x == ti)
                        else {
                            return false;
                        };
                        slot
                    } else {
                        0
                    };
                    bfaces.push((a, b, c, nb, outer_slot));
                }
            }
        }
        if bfaces.is_empty() {
            return false;
        }

        // Delete cavity tets and create new star tets `[a, c, b, vid]`.
        for &ti in &cav_order {
            self.tets[ti as usize].alive = false;
        }
        let first_new = self.tets.len() as u32;
        let mut internal_faces: HashMap<[u32; 3], (u32, usize)> =
            HashMap::with_capacity(bfaces.len() * 2);
        for (a, b, c, outer_nb, outer_slot) in bfaces {
            let new_id = self.tets.len() as u32;
            let mut nt = Tet {
                v: [a, c, b, vid],
                nb: [NONE, NONE, NONE, outer_nb],
                alive: true,
            };
            if outer_nb != NONE {
                self.tets[outer_nb as usize].nb[outer_slot] = new_id;
            }
            // Match the 3 internal faces opposite vertices 0, 1, 2 of `nt`.
            for k in 0..3 {
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(nt.v[f[0]], nt.v[f[1]], nt.v[f[2]]);
                if let Some((peer, peer_k)) = internal_faces.remove(&fk) {
                    nt.nb[k] = peer;
                    self.tets[peer as usize].nb[peer_k] = new_id;
                } else {
                    internal_faces.insert(fk, (new_id, k));
                }
            }
            self.tets.push(nt);
        }
        self.last_tet = first_new;
        true
    }

    /// Collects the sorted map of all triangular faces present in alive tetrahedra -> `[tet_a, tet_b]`.
    fn collect_faces(&self) -> HashMap<[u32; 3], [u32; 2]> {
        let mut map: HashMap<[u32; 3], [u32; 2]> = HashMap::with_capacity(self.tets.len() * 2);
        for (ti, t) in self.tets.iter().enumerate() {
            if !t.alive {
                continue;
            }
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                let slot = map.entry(fk).or_insert([NONE, NONE]);
                if slot[0] == NONE {
                    slot[0] = ti as u32;
                } else {
                    slot[1] = ti as u32;
                }
            }
        }
        map
    }

    /// Builds alive vertex -> tet and sorted edge -> tet incidence maps in a single `O(T)` pass.
    fn build_incidence(&self) -> IncidenceMap {
        let mut vert_tets = vec![Vec::new(); self.pts.len()];
        let mut edge_tets: HashMap<[u32; 2], Vec<u32>> =
            HashMap::with_capacity(self.tets.len() * 3);
        for (ti, t) in self.tets.iter().enumerate() {
            if !t.alive {
                continue;
            }
            let tid = ti as u32;
            for &v in &t.v {
                vert_tets[v as usize].push(tid);
            }
            for &(i, j) in &TET_EDGES {
                edge_tets
                    .entry(sorted_edge(t.v[i], t.v[j]))
                    .or_default()
                    .push(tid);
            }
        }
        (vert_tets, edge_tets)
    }

    /// Walks the closed `nb` ring of alive tetrahedra around edge `(u, v)` starting at `seed_tet`.
    fn edge_star(&self, u: u32, v: u32, seed_tet: u32) -> Option<Vec<u32>> {
        if seed_tet == NONE || (seed_tet as usize) >= self.tets.len() {
            return None;
        }
        let st = self.tets[seed_tet as usize];
        if !st.alive || !st.v.contains(&u) || !st.v.contains(&v) {
            return None;
        }
        let mut ring = Vec::with_capacity(8);
        let mut curr = seed_tet;
        let mut prev = NONE;
        for _ in 0..32 {
            let t = self.tets[curr as usize];
            if !t.alive || !t.v.contains(&u) || !t.v.contains(&v) {
                return None;
            }
            let mut opp_slots = [0usize; 2];
            let mut cnt = 0usize;
            for (k, &vx) in t.v.iter().enumerate() {
                if vx != u && vx != v {
                    if cnt >= 2 {
                        return None;
                    }
                    opp_slots[cnt] = k;
                    cnt += 1;
                }
            }
            if cnt != 2 {
                return None;
            }
            let n0 = t.nb[opp_slots[0]];
            let n1 = t.nb[opp_slots[1]];
            let next = if prev == NONE {
                n0
            } else if n0 == prev {
                n1
            } else if n1 == prev {
                n0
            } else {
                return None;
            };
            ring.push(curr);
            if next == NONE {
                return None;
            }
            if next == seed_tet {
                return (ring.len() >= 3).then_some(ring);
            }
            if ring.contains(&next) {
                return None;
            }
            prev = curr;
            curr = next;
        }
        None
    }

    /// Replaces `old_tets` (all alive) with `new_verts` (all strictly positively oriented),
    /// rewiring external and internal face neighbor links in place. Returns `false` cleanly
    /// without mutating `self.tets` if any external neighbor back-link is out of sync.
    fn replace_submesh(&mut self, old_tets: &[u32], new_verts: &[[u32; 4]]) -> bool {
        let old_set: BTreeSet<u32> = old_tets.iter().copied().collect();
        let mut ext_nb: BTreeMap<[u32; 3], (u32, usize)> = BTreeMap::new();
        for &si in old_tets {
            let st = self.tets[si as usize];
            for k in 0..4 {
                let nb = st.nb[k];
                if nb == NONE || !old_set.contains(&nb) {
                    let f = OUTWARD_FACE[k];
                    let fk = sorted_face(st.v[f[0]], st.v[f[1]], st.v[f[2]]);
                    let oslot = if nb != NONE {
                        let Some(slot) = self.tets[nb as usize].nb.iter().position(|&x| x == si)
                        else {
                            return false;
                        };
                        slot
                    } else {
                        0
                    };
                    ext_nb.insert(fk, (nb, oslot));
                }
            }
        }
        for &si in old_tets {
            self.tets[si as usize].alive = false;
        }
        let first_new = self.tets.len() as u32;
        let mut internal_faces: BTreeMap<[u32; 3], (u32, usize)> = BTreeMap::new();
        for &nv in new_verts {
            let new_id = self.tets.len() as u32;
            let mut nt = Tet {
                v: nv,
                nb: [NONE; 4],
                alive: true,
            };
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(nt.v[f[0]], nt.v[f[1]], nt.v[f[2]]);
                if let Some(&(nb, oslot)) = ext_nb.get(&fk) {
                    nt.nb[k] = nb;
                    if nb != NONE {
                        self.tets[nb as usize].nb[oslot] = new_id;
                    }
                } else if let Some((peer, peer_k)) = internal_faces.remove(&fk) {
                    nt.nb[k] = peer;
                    self.tets[peer as usize].nb[peer_k] = new_id;
                } else {
                    internal_faces.insert(fk, (new_id, k));
                }
            }
            self.tets.push(nt);
        }
        self.last_tet = first_new;
        true
    }

    /// Attempts a 2-3 flip recovering edge `(a, b)` when a triangular face `(u, v, w)` separates
    /// `{a, u, v, w}` and `{b, u, v, w}` strictly convexly (zero Steiner points).
    fn try_recover_edge_23_flip(&mut self, a: u32, b: u32, vert_tets: &[Vec<u32>]) -> bool {
        let Some(cands) = vert_tets.get(a as usize) else {
            return false;
        };
        for &ti in cands {
            if !self.tets[ti as usize].alive {
                continue;
            }
            let t = self.tets[ti as usize];
            let Some(ka) = t.v.iter().position(|&v| v == a) else {
                continue;
            };
            let nb = t.nb[ka];
            if nb == NONE || !self.tets[nb as usize].alive {
                continue;
            }
            let t_nb = self.tets[nb as usize];
            let Some(kb) = t_nb.nb.iter().position(|&x| x == ti) else {
                continue;
            };
            if t_nb.v[kb] != b {
                continue;
            }
            let f = OUTWARD_FACE[ka];
            let (u, v, w) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            let o1 = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[u as usize],
                self.pts[v as usize],
            );
            let o2 = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[v as usize],
                self.pts[w as usize],
            );
            let o3 = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[w as usize],
                self.pts[u as usize],
            );
            let pos = o1 > 0.0 && o2 > 0.0 && o3 > 0.0;
            let neg = o1 < 0.0 && o2 < 0.0 && o3 < 0.0;
            if !pos && !neg {
                continue;
            }
            let new_tets = if pos {
                [[a, b, u, v], [a, b, v, w], [a, b, w, u]]
            } else {
                [[a, b, v, u], [a, b, w, v], [a, b, u, w]]
            };
            if new_tets.iter().any(|tv| {
                tet_det6_f64(
                    self.pts[tv[0] as usize],
                    self.pts[tv[1] as usize],
                    self.pts[tv[2] as usize],
                    self.pts[tv[3] as usize],
                ) <= 0.0
            }) {
                continue;
            }
            if self.replace_submesh(&[ti, nb], &new_tets) {
                return true;
            }
        }
        false
    }

    /// Attempts an exact coplanar 4-4 flip replacing diagonal `(u, v)` with `(a, b)` inside a
    /// 4-tet octahedral star `{u, v, a, b, p, q}` (zero Steiner points for cube/prism quads & sheets).
    fn try_recover_edge_44_flip(&mut self, a: u32, b: u32, vert_tets: &[Vec<u32>]) -> bool {
        let Some(cands) = vert_tets.get(a as usize) else {
            return false;
        };
        let mut tested: BTreeSet<[u32; 2]> = BTreeSet::new();
        for &ti in cands {
            if !self.tets[ti as usize].alive {
                continue;
            }
            let t = self.tets[ti as usize];
            let others: Vec<u32> = t.v.iter().copied().filter(|&x| x != a).collect();
            for p_idx in 0..others.len() {
                for q_idx in (p_idx + 1)..others.len() {
                    let (u, v) = (others[p_idx], others[q_idx]);
                    if u == b || v == b {
                        continue;
                    }
                    let uv_key = sorted_edge(u, v);
                    if !tested.insert(uv_key) {
                        continue;
                    }
                    if tet_orient(
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                    ) != 0.0
                    {
                        continue;
                    }
                    let Some(star) = self.edge_star(u, v, ti) else {
                        continue;
                    };
                    if star.len() != 4 {
                        continue;
                    }
                    let mut link: BTreeSet<u32> = BTreeSet::new();
                    for &si in &star {
                        for &vx in &self.tets[si as usize].v {
                            if vx != u && vx != v {
                                link.insert(vx);
                            }
                        }
                    }
                    if link.len() != 4 || !link.contains(&a) || !link.contains(&b) {
                        continue;
                    }
                    let pq: Vec<u32> = link.into_iter().filter(|&x| x != a && x != b).collect();
                    let (p, q) = (pq[0], pq[1]);
                    let op = tet_orient(
                        self.pts[a as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[p as usize],
                    );
                    let oq = tet_orient(
                        self.pts[a as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[q as usize],
                    );
                    if !(op * oq < 0.0) {
                        continue;
                    }
                    // Verify segments (a, b) and (u, v) strictly cross inside their shared plane.
                    let ca = tet_orient(
                        self.pts[p as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[a as usize],
                    );
                    let cb = tet_orient(
                        self.pts[p as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[b as usize],
                    );
                    let cu = tet_orient(
                        self.pts[p as usize],
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[u as usize],
                    );
                    let cv = tet_orient(
                        self.pts[p as usize],
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[v as usize],
                    );
                    if !(ca * cb < 0.0 && cu * cv < 0.0) {
                        continue;
                    }
                    let cand_raw = [[a, b, u, p], [a, b, v, p], [a, b, u, q], [a, b, v, q]];
                    let Some(t0) = orient_positive_tet(&self.pts, cand_raw[0]) else {
                        continue;
                    };
                    let Some(t1) = orient_positive_tet(&self.pts, cand_raw[1]) else {
                        continue;
                    };
                    let Some(t2) = orient_positive_tet(&self.pts, cand_raw[2]) else {
                        continue;
                    };
                    let Some(t3) = orient_positive_tet(&self.pts, cand_raw[3]) else {
                        continue;
                    };
                    if self.replace_submesh(&star, &[t0, t1, t2, t3]) {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// Attempts an exact `O(1)` 3-2 bistellar flip removing piercing edge `(p, q)` using live
    /// `edge_star`, strict convexity, and optional protection for already-recovered PLC faces.
    fn try_recover_face_32_flip(
        &mut self,
        a: u32,
        b: u32,
        c: u32,
        edge_tets: &HashMap<[u32; 2], Vec<u32>>,
        recovered_faces: Option<&BTreeSet<[u32; 3]>>,
    ) -> bool {
        let Some(ab_tets) = edge_tets.get(&sorted_edge(a, b)) else {
            return false;
        };
        let want: BTreeSet<u32> = [a, b, c].into_iter().collect();
        for &ti in ab_tets {
            if !self.tets[ti as usize].alive {
                continue;
            }
            let t = self.tets[ti as usize];
            if !t.v.contains(&a) || !t.v.contains(&b) {
                continue;
            }
            let mut pq = [0u32; 2];
            let mut idx = 0;
            for &v in &t.v {
                if v != a && v != b && idx < 2 {
                    pq[idx] = v;
                    idx += 1;
                }
            }
            if idx != 2 || pq[0] == c || pq[1] == c {
                continue;
            }
            let (p, q) = (pq[0], pq[1]);
            let op = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[c as usize],
                self.pts[p as usize],
            );
            let oq = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[c as usize],
                self.pts[q as usize],
            );
            if !(op * oq < 0.0) {
                continue;
            }
            let s1 = tet_orient(
                self.pts[p as usize],
                self.pts[q as usize],
                self.pts[a as usize],
                self.pts[b as usize],
            );
            let s2 = tet_orient(
                self.pts[p as usize],
                self.pts[q as usize],
                self.pts[b as usize],
                self.pts[c as usize],
            );
            let s3 = tet_orient(
                self.pts[p as usize],
                self.pts[q as usize],
                self.pts[c as usize],
                self.pts[a as usize],
            );
            if !((s1 > 0.0 && s2 > 0.0 && s3 > 0.0) || (s1 < 0.0 && s2 < 0.0 && s3 < 0.0)) {
                continue;
            }
            if let Some(rec) = recovered_faces {
                if rec.contains(&sorted_face(p, q, a))
                    || rec.contains(&sorted_face(p, q, b))
                    || rec.contains(&sorted_face(p, q, c))
                {
                    continue;
                }
            }
            let Some(star) = self.edge_star(p, q, ti) else {
                continue;
            };
            if star.len() != 3 {
                continue;
            }
            let mut link: BTreeSet<u32> = BTreeSet::new();
            for &si in &star {
                for &v in &self.tets[si as usize].v {
                    if v != p && v != q {
                        link.insert(v);
                    }
                }
            }
            if link != want {
                continue;
            }
            let Some(t_p) = orient_positive_tet(&self.pts, [a, b, c, p]) else {
                continue;
            };
            let Some(t_q) = orient_positive_tet(&self.pts, [a, b, c, q]) else {
                continue;
            };
            if self.replace_submesh(&star, &[t_p, t_q]) {
                return true;
            }
        }
        false
    }

    /// Removes all dead (`!alive`) tetrahedra and compacts neighbor indices without tags.
    fn compact(&mut self) {
        let mut dummy = vec![0u32; self.tets.len()];
        self.compact_with_tags(&mut dummy);
    }

    /// Removes all dead (`!alive`) tetrahedra and compacts neighbor indices + `tags` in `O(T)`.
    fn compact_with_tags(&mut self, tags: &mut Vec<u32>) {
        let n = self.tets.len();
        let mut remap = vec![NONE; n];
        let mut new_tets = Vec::with_capacity(n);
        let mut new_tags = Vec::with_capacity(n);
        for (i, t) in self.tets.iter().enumerate() {
            if t.alive {
                remap[i] = new_tets.len() as u32;
                new_tets.push(*t);
                new_tags.push(tags[i]);
            }
        }
        for t in &mut new_tets {
            for nb in &mut t.nb {
                if *nb != NONE {
                    *nb = remap[*nb as usize];
                }
            }
        }
        self.tets = new_tets;
        *tags = new_tags;
        self.last_tet = 0;
    }
}

fn orient_positive_tet(pts: &[[f64; 3]], mut v: [u32; 4]) -> Option<[u32; 4]> {
    let o = tet_orient(
        pts[v[0] as usize],
        pts[v[1] as usize],
        pts[v[2] as usize],
        pts[v[3] as usize],
    );
    if o == 0.0 {
        return None;
    }
    if o < 0.0 {
        v.swap(1, 2);
        if tet_orient(
            pts[v[0] as usize],
            pts[v[1] as usize],
            pts[v[2] as usize],
            pts[v[3] as usize],
        ) <= 0.0
        {
            return None;
        }
    }
    if tet_det6_f64(
        pts[v[0] as usize],
        pts[v[1] as usize],
        pts[v[2] as usize],
        pts[v[3] as usize],
    ) <= 0.0
    {
        return None;
    }
    Some(v)
}

/// Computes circumcenter and circumradius of a positively oriented tetrahedron.
fn tet_circumsphere(
    p0: [f64; 3],
    p1: [f64; 3],
    p2: [f64; 3],
    p3: [f64; 3],
) -> Option<([f64; 3], f64)> {
    let a = sub3(p1, p0);
    let b = sub3(p2, p0);
    let c = sub3(p3, p0);
    let a2 = dot3(a, a);
    let b2 = dot3(b, b);
    let c2 = dot3(c, c);
    let bc = cross3(b, c);
    let ca = cross3(c, a);
    let ab = cross3(a, b);
    let denom = 2.0 * dot3(a, bc);
    if !denom.is_finite() || denom.abs() <= 1e-300 {
        return None;
    }
    let inv = 1.0 / denom;
    let d = [
        (a2 * bc[0] + b2 * ca[0] + c2 * ab[0]) * inv,
        (a2 * bc[1] + b2 * ca[1] + c2 * ab[1]) * inv,
        (a2 * bc[2] + b2 * ca[2] + c2 * ab[2]) * inv,
    ];
    let cc = [p0[0] + d[0], p0[1] + d[1], p0[2] + d[2]];
    let r = dot3(d, d).sqrt();
    (cc.iter().all(|x| x.is_finite()) && r.is_finite()).then_some((cc, r))
}

/// Mean-ratio quality metric in `[0, 1]` for tetrahedron `tv` (`1.0` = regular, `0.0` = degenerate).
fn tet_mean_ratio(pts: &[[f64; 3]], tv: [u32; 4]) -> f64 {
    let p = [
        pts[tv[0] as usize],
        pts[tv[1] as usize],
        pts[tv[2] as usize],
        pts[tv[3] as usize],
    ];
    let det6 = tet_det6_f64(p[0], p[1], p[2], p[3]);
    if !(det6 > 0.0 && det6.is_finite()) {
        return 0.0;
    }
    let mut sum_l2 = 0.0f64;
    for &(i, j) in &TET_EDGES {
        let d = sub3(p[i], p[j]);
        sum_l2 += dot3(d, d);
    }
    if !(sum_l2 > 0.0 && sum_l2.is_finite()) {
        return 0.0;
    }
    (12.0 * (0.5 * det6).cbrt().powi(2) / sum_l2).clamp(0.0, 1.0)
}

/// Closest distance from point `p` to triangle `(a, b, c)`.
fn point_triangle_dist(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let q = crate::adapt::geom3::closest_on_triangle(p, &[a, b, c]);
    dist3(p, q)
}

/// Iteratively emits all leaf subsegments of constrained segment `(a, b)` using `children`.
fn collect_leaf_subsegments(
    a: u32,
    b: u32,
    children: &BTreeMap<[u32; 2], u32>,
    out: &mut Vec<[u32; 2]>,
) {
    let mut stack = vec![(a, b)];
    while let Some((ca, cb)) = stack.pop() {
        let key = sorted_edge(ca, cb);
        if let Some(&m) = children.get(&key) {
            stack.push((m, cb));
            stack.push((ca, m));
        } else {
            out.push(key);
        }
    }
}

/// Concentric-shell split point along segment `(pa, pb)` with acute-angle protection (Shewchuk 1998).
fn segment_split_point(pa: [f64; 3], pb: [f64; 3], a_acute: bool, b_acute: bool) -> [f64; 3] {
    let len = dist3(pa, pb);
    if len <= 0.0 || a_acute == b_acute {
        return [
            0.5 * (pa[0] + pb[0]),
            0.5 * (pa[1] + pb[1]),
            0.5 * (pa[2] + pb[2]),
        ];
    }
    // Choose a power-of-2 radius in `(0.25 * len, 0.5 * len]` centered at the acute apex.
    let exp = (0.5 * len).log2().floor();
    let r = 2.0_f64.powf(exp).clamp(0.25 * len, 0.5 * len);
    let t = if a_acute { r / len } else { 1.0 - r / len };
    [
        pa[0] + t * (pb[0] - pa[0]),
        pa[1] + t * (pb[1] - pa[1]),
        pa[2] + t * (pb[2] - pa[2]),
    ]
}

/// Appends the directed boundary vertex sequence `[a, ..., pred(b)]` along segment `(a, b)`
/// using the midpoint tree `children` (keyed by sorted endpoints).
fn collect_directed_chain_excl_end(
    a: u32,
    b: u32,
    children: &BTreeMap<[u32; 2], u32>,
    out: &mut Vec<u32>,
) {
    let mut stack = vec![(a, b)];
    while let Some((ca, cb)) = stack.pop() {
        let key = sorted_edge(ca, cb);
        if let Some(&m) = children.get(&key) {
            stack.push((m, cb));
            stack.push((ca, m));
        } else {
            out.push(ca);
        }
    }
}

/// Iteratively triangulates a weakly-convex boundary loop `poly` lying in the plane of `t_orig`
/// (with positive area vector `n_unit`), preferring chords that already exist in `dt_edges` first
/// and otherwise breaking on the shortest non-degenerate interior diagonal.
#[allow(clippy::too_many_arguments)]
fn triangulate_plc_polygon_rec(
    t_orig: PlcTri3,
    poly: &[u32],
    pts: &[[f64; 3]],
    n_unit: [f64; 3],
    area_eps: f64,
    dt_edges: &HashSet<[u32; 2]>,
    out_tris: &mut Vec<PlcTri3>,
    new_chords: &mut Vec<[u32; 2]>,
) {
    let mut work_stack: Vec<Vec<u32>> = vec![poly.to_vec()];
    while let Some(cur_poly) = work_stack.pop() {
        let k = cur_poly.len();
        if k < 3 {
            continue;
        }
        if k == 3 {
            let (p0, p1, p2) = (
                pts[cur_poly[0] as usize],
                pts[cur_poly[1] as usize],
                pts[cur_poly[2] as usize],
            );
            let area = dot3(cross3(sub3(p1, p0), sub3(p2, p0)), n_unit);
            if area.abs() > area_eps {
                out_tris.push(PlcTri3 {
                    v: [cur_poly[0], cur_poly[1], cur_poly[2]],
                    ..t_orig
                });
            }
            continue;
        }

        // Score key: (!in_dt, len2, (i, j)) so existing DT edges win cleanly with shortest length tie-break.
        let mut best: Option<(bool, f64, usize, usize)> = None;
        for i in 0..k {
            let pi = pts[cur_poly[i] as usize];
            for j in (i + 2)..k {
                if i == 0 && j + 1 == k {
                    continue;
                }
                let pj = pts[cur_poly[j] as usize];
                let d = sub3(pj, pi);
                let mut has_neg = false;
                let mut has_pos = false;
                for m in (i + 1)..j {
                    let s = dot3(cross3(d, sub3(pts[cur_poly[m] as usize], pi)), n_unit);
                    if s.abs() > area_eps {
                        has_neg = true;
                        break;
                    }
                }
                if !has_neg {
                    continue;
                }
                for m in (j + 1)..k {
                    let s = dot3(cross3(d, sub3(pts[cur_poly[m] as usize], pi)), n_unit);
                    if s.abs() > area_eps {
                        has_pos = true;
                        break;
                    }
                }
                if !has_pos {
                    for m in 0..i {
                        let s = dot3(cross3(d, sub3(pts[cur_poly[m] as usize], pi)), n_unit);
                        if s.abs() > area_eps {
                            has_pos = true;
                            break;
                        }
                    }
                }
                if !has_pos {
                    continue;
                }
                let ek = sorted_edge(cur_poly[i], cur_poly[j]);
                let not_in_dt = !dt_edges.contains(&ek);
                let l2 = dot3(d, d);
                let better = match best {
                    None => true,
                    Some((b_not, b_l2, bi, bj)) => {
                        (!not_in_dt && b_not)
                            || (not_in_dt == b_not
                                && (l2.total_cmp(&b_l2) == std::cmp::Ordering::Less
                                    || (l2 == b_l2 && (i, j) < (bi, bj))))
                    }
                };
                if better {
                    best = Some((not_in_dt, l2, i, j));
                }
            }
        }

        let Some((not_in_dt, _, i, j)) = best else {
            // Degenerate fallback: emit simple fan from cur_poly[0].
            for m in 1..(k - 1) {
                out_tris.push(PlcTri3 {
                    v: [cur_poly[0], cur_poly[m], cur_poly[m + 1]],
                    ..t_orig
                });
            }
            continue;
        };
        if not_in_dt {
            new_chords.push(sorted_edge(cur_poly[i], cur_poly[j]));
        }
        let sub1: Vec<u32> = cur_poly[i..=j].to_vec();
        let mut sub2: Vec<u32> = Vec::with_capacity(k - (j - i) + 2);
        sub2.extend_from_slice(&cur_poly[j..]);
        sub2.extend_from_slice(&cur_poly[..=i]);
        // Push sub2 first so sub1 pops first, matching the original recursive evaluation order.
        work_stack.push(sub2);
        work_stack.push(sub1);
    }
}

fn reconstruct_plc_tris_from_chains(
    orig_tris: &[PlcTri3],
    children: &BTreeMap<[u32; 2], u32>,
    pts: &[[f64; 3]],
    dt_edges: &HashSet<[u32; 2]>,
) -> (Vec<PlcTri3>, Vec<[u32; 2]>) {
    let mut out_tris = Vec::with_capacity(orig_tris.len() * 2);
    let mut new_chords = Vec::new();
    let mut poly = Vec::new();
    for &t in orig_tris {
        poly.clear();
        collect_directed_chain_excl_end(t.v[0], t.v[1], children, &mut poly);
        collect_directed_chain_excl_end(t.v[1], t.v[2], children, &mut poly);
        collect_directed_chain_excl_end(t.v[2], t.v[0], children, &mut poly);
        if poly.len() <= 3 {
            out_tris.push(t);
            continue;
        }
        let (p0, p1, p2) = (
            pts[t.v[0] as usize],
            pts[t.v[1] as usize],
            pts[t.v[2] as usize],
        );
        let n = cross3(sub3(p1, p0), sub3(p2, p0));
        let n2 = dot3(n, n);
        if n2 <= 1e-300 {
            continue;
        }
        let n_len = n2.sqrt();
        let n_unit = [n[0] / n_len, n[1] / n_len, n[2] / n_len];
        let area_eps = 1e-12 * n_len;
        triangulate_plc_polygon_rec(
            t,
            &poly,
            pts,
            n_unit,
            area_eps,
            dt_edges,
            &mut out_tris,
            &mut new_chords,
        );
    }
    (out_tris, new_chords)
}

/// Classifies true PLC feature edges (boundaries, creases, region/face/sheet seams, and
/// non-coplanar dihedral edges with `dot(n0, n1) < 1 - 1e-6`), excluding coplanar interior diagonals.
fn classify_feature_edges(
    pts: &[[f64; 3]],
    tris: &[PlcTri3],
    creases: &[PlcCrease3],
) -> BTreeSet<[u32; 2]> {
    let mut normals: Vec<[f64; 3]> = Vec::with_capacity(tris.len());
    let mut edge_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in tris.iter().enumerate() {
        let n = cross3(
            sub3(pts[t.v[1] as usize], pts[t.v[0] as usize]),
            sub3(pts[t.v[2] as usize], pts[t.v[0] as usize]),
        );
        let n2 = dot3(n, n);
        let nu = if n2 > 1e-300 {
            let inv = 1.0 / n2.sqrt();
            [n[0] * inv, n[1] * inv, n[2] * inv]
        } else {
            [0.0; 3]
        };
        normals.push(nu);
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            edge_tris.entry(ek).or_default().push(ti);
        }
    }

    let mut features: BTreeSet<[u32; 2]> = BTreeSet::new();
    for cr in creases {
        if cr.v[0] != cr.v[1] {
            features.insert(sorted_edge(cr.v[0], cr.v[1]));
        }
    }
    for (ek, inc) in edge_tris {
        if inc.len() != 2 {
            features.insert(ek);
            continue;
        }
        let t0 = tris[inc[0]];
        let t1 = tris[inc[1]];
        let same_meta = t0.face_id == t1.face_id
            && t0.surface_id == t1.surface_id
            && t0.region_pos == t1.region_pos
            && t0.region_neg == t1.region_neg
            && t0.is_sheet == t1.is_sheet;
        if !same_meta || dot3(normals[inc[0]], normals[inc[1]]) < 1.0 - 1e-6 {
            features.insert(ek);
        }
    }
    features
}

fn box_dist3(p: [f64; 3], lo: [f64; 3], hi: [f64; 3]) -> f64 {
    let dx = (lo[0] - p[0]).max(p[0] - hi[0]).max(0.0);
    let dy = (lo[1] - p[1]).max(p[1] - hi[1]).max(0.0);
    let dz = (lo[2] - p[2]).max(p[2] - hi[2]).max(0.0);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn aabb_box_dist3(alo: [f64; 3], ahi: [f64; 3], blo: [f64; 3], bhi: [f64; 3]) -> f64 {
    let gap = |a0: f64, a1: f64, b0: f64, b1: f64| -> f64 {
        if a1 < b0 {
            b0 - a1
        } else if b1 < a0 {
            a0 - b1
        } else {
            0.0
        }
    };
    let dx = gap(alo[0], ahi[0], blo[0], bhi[0]);
    let dy = gap(alo[1], ahi[1], blo[1], bhi[1]);
    let dz = gap(alo[2], ahi[2], blo[2], bhi[2]);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Conformally subdivides PLC feature edges exceeding `1.5 * local_h` (up to 5 passes).
fn subdivide_plc_long_edges(
    pts: &mut Vec<[f64; 3]>,
    tris: &mut Vec<PlcTri3>,
    creases: &mut Vec<PlcCrease3>,
    plc: &PlcInput3,
    opts: &Cdt3dOptions,
) {
    let tri_target_h = |t: &PlcTri3, pts: &[[f64; 3]]| -> f64 {
        let mut h_tri = opts.max_edge_len.unwrap_or(f64::INFINITY);
        if let Some(rp) = t.region_pos {
            if let Some(&rh) = plc.region_sizes.get(&rp) {
                if rh > 0.0 && rh.is_finite() {
                    h_tri = h_tri.min(rh);
                }
            }
        }
        if let Some(rn) = t.region_neg {
            if let Some(&rh) = plc.region_sizes.get(&rn) {
                if rh > 0.0 && rh.is_finite() {
                    h_tri = h_tri.min(rh);
                }
            }
        }
        if let Some(&fh) = plc.face_sizes.get(&t.face_id) {
            if fh > 0.0 && fh.is_finite() {
                h_tri = h_tri.min(fh);
            }
        }
        if !plc.box_sizes.is_empty() {
            let p0 = pts[t.v[0] as usize];
            let p1 = pts[t.v[1] as usize];
            let p2 = pts[t.v[2] as usize];
            let tlo = [
                p0[0].min(p1[0]).min(p2[0]),
                p0[1].min(p1[1]).min(p2[1]),
                p0[2].min(p1[2]).min(p2[2]),
            ];
            let thi = [
                p0[0].max(p1[0]).max(p2[0]),
                p0[1].max(p1[1]).max(p2[1]),
                p0[2].max(p1[2]).max(p2[2]),
            ];
            for (blo, bhi, rf, bh) in &plc.box_sizes {
                let applies = rf.as_ref().is_none_or(|rids| {
                    [t.region_pos, t.region_neg]
                        .into_iter()
                        .flatten()
                        .any(|r| rids.contains(&r))
                });
                if applies && *bh > 0.0 && bh.is_finite() {
                    let d = aabb_box_dist3(tlo, thi, *blo, *bhi);
                    h_tri = h_tri.min(*bh + 0.3 * d);
                }
            }
        }
        h_tri
    };

    let push_two_split = |out: &mut Vec<PlcTri3>,
                          base: PlcTri3,
                          a: u32,
                          b: u32,
                          c: u32,
                          mab: u32,
                          mbc: u32,
                          pts: &[[f64; 3]]| {
        out.push(PlcTri3 {
            v: [mab, b, mbc],
            ..base
        });
        let d1 = sub3(pts[a as usize], pts[mbc as usize]);
        let d2 = sub3(pts[c as usize], pts[mab as usize]);
        if dot3(d1, d1) <= dot3(d2, d2) {
            out.push(PlcTri3 {
                v: [a, mab, mbc],
                ..base
            });
            out.push(PlcTri3 {
                v: [a, mbc, c],
                ..base
            });
        } else {
            out.push(PlcTri3 {
                v: [a, mab, c],
                ..base
            });
            out.push(PlcTri3 {
                v: [mab, mbc, c],
                ..base
            });
        }
    };

    let apply_tri_splits =
        |tris: &mut Vec<PlcTri3>, pts: &[[f64; 3]], split_mid: &BTreeMap<[u32; 2], u32>| {
            let mut next_tris = Vec::with_capacity(tris.len() * 2);
            for &t in tris.iter() {
                let [v0, v1, v2] = t.v;
                let s01 = split_mid.get(&sorted_edge(v0, v1)).copied();
                let s12 = split_mid.get(&sorted_edge(v1, v2)).copied();
                let s20 = split_mid.get(&sorted_edge(v2, v0)).copied();
                match (s01, s12, s20) {
                    (None, None, None) => next_tris.push(t),
                    (Some(m), None, None) => {
                        next_tris.push(PlcTri3 {
                            v: [v0, m, v2],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m, v1, v2],
                            ..t
                        });
                    }
                    (None, Some(m), None) => {
                        next_tris.push(PlcTri3 {
                            v: [v1, m, v0],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m, v2, v0],
                            ..t
                        });
                    }
                    (None, None, Some(m)) => {
                        next_tris.push(PlcTri3 {
                            v: [v2, m, v1],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m, v0, v1],
                            ..t
                        });
                    }
                    (Some(mab), Some(mbc), None) => {
                        push_two_split(&mut next_tris, t, v0, v1, v2, mab, mbc, pts);
                    }
                    (None, Some(mab), Some(mbc)) => {
                        push_two_split(&mut next_tris, t, v1, v2, v0, mab, mbc, pts);
                    }
                    (Some(mbc), None, Some(mab)) => {
                        push_two_split(&mut next_tris, t, v2, v0, v1, mab, mbc, pts);
                    }
                    (Some(m01), Some(m12), Some(m20)) => {
                        next_tris.push(PlcTri3 {
                            v: [v0, m01, m20],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m01, v1, m12],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m20, m12, v2],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m01, m12, m20],
                            ..t
                        });
                    }
                }
            }
            *tris = next_tris;
        };

    // Passes 1..=10: split feature edges exceeding `1.5 * h_tri`.
    let max_plc_pts = (opts.max_steiner_points / 8).clamp(8_000, 64_000);
    for _pass in 0..10 {
        if pts.len() >= max_plc_pts {
            break;
        }
        let feature_edges = classify_feature_edges(pts, tris, creases);
        let mut edge_h: BTreeMap<[u32; 2], f64> = BTreeMap::new();
        for t in tris.iter() {
            let h_tri = tri_target_h(t, pts);
            if !h_tri.is_finite() {
                continue;
            }
            for ek in [
                sorted_edge(t.v[0], t.v[1]),
                sorted_edge(t.v[1], t.v[2]),
                sorted_edge(t.v[2], t.v[0]),
            ] {
                if feature_edges.contains(&ek) {
                    edge_h
                        .entry(ek)
                        .and_modify(|prev| *prev = prev.min(h_tri))
                        .or_insert(h_tri);
                }
            }
        }
        if edge_h.is_empty() {
            break;
        }
        let mut split_mid: BTreeMap<[u32; 2], u32> = BTreeMap::new();
        for (&ek, &h) in &edge_h {
            if dist3(pts[ek[0] as usize], pts[ek[1] as usize]) > 1.5 * h {
                let pa = pts[ek[0] as usize];
                let pb = pts[ek[1] as usize];
                let mv = pts.len() as u32;
                pts.push([
                    0.5 * (pa[0] + pb[0]),
                    0.5 * (pa[1] + pb[1]),
                    0.5 * (pa[2] + pb[2]),
                ]);
                split_mid.insert(ek, mv);
            }
        }
        if split_mid.is_empty() {
            break;
        }
        apply_tri_splits(tris, pts, &split_mid);
        let mut next_creases = Vec::with_capacity(creases.len() * 2);
        for &cr in creases.iter() {
            if let Some(&m) = split_mid.get(&sorted_edge(cr.v[0], cr.v[1])) {
                next_creases.push(PlcCrease3 {
                    v: [cr.v[0], m],
                    ..cr
                });
                next_creases.push(PlcCrease3 {
                    v: [m, cr.v[1]],
                    ..cr
                });
            } else {
                next_creases.push(cr);
            }
        }
        *creases = next_creases;
    }
}

#[inline]
fn point_in_tri_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let den = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    if den.abs() <= 1e-300 {
        return false;
    }
    let s0 = ((b[0] - p[0]) * (c[1] - p[1]) - (b[1] - p[1]) * (c[0] - p[0])) / den;
    let s1 = ((c[0] - p[0]) * (a[1] - p[1]) - (c[1] - p[1]) * (a[0] - p[0])) / den;
    let s2 = 1.0 - s0 - s1;
    s0 >= -1e-6 && s1 >= -1e-6 && s2 >= -1e-6
}

/// Groups `orig_tris` into connected coplanar patches across non-feature edges and harvests the
/// actual in-plane Delaunay triangles directly from `dt` when they partition a multi-triangle
/// patch cleanly. Single-triangle and unmatched patches are reconstructed along feature chains and
/// returned as `(all_active_tris, pending_cavity_patches)` without adding Stage 2b chord segments.
fn recognize_coplanar_dt_faces(
    orig_tris: &[PlcTri3],
    feature_edges: &BTreeSet<[u32; 2]>,
    seg_children: &BTreeMap<[u32; 2], u32>,
    dt: &Delaunay3,
    diag: f64,
) -> (Vec<PlcTri3>, Vec<Vec<PlcTri3>>) {
    let mut normals: Vec<[f64; 3]> = Vec::with_capacity(orig_tris.len());
    let mut areas: Vec<f64> = Vec::with_capacity(orig_tris.len());
    let mut edge_to_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in orig_tris.iter().enumerate() {
        let n = cross3(
            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
        );
        let n_len = dot3(n, n).sqrt();
        areas.push(0.5 * n_len);
        normals.push(if n_len > 1e-300 {
            [n[0] / n_len, n[1] / n_len, n[2] / n_len]
        } else {
            [0.0; 3]
        });
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            edge_to_tris.entry(ek).or_default().push(ti);
        }
    }

    let mut visited = vec![false; orig_tris.len()];
    let mut patches: Vec<Vec<usize>> = Vec::new();
    let mut q = VecDeque::new();
    for start in 0..orig_tris.len() {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        q.push_back(start);
        let mut patch = Vec::new();
        while let Some(ti) = q.pop_front() {
            patch.push(ti);
            let t = orig_tris[ti];
            for ek in [
                sorted_edge(t.v[0], t.v[1]),
                sorted_edge(t.v[1], t.v[2]),
                sorted_edge(t.v[2], t.v[0]),
            ] {
                if feature_edges.contains(&ek) {
                    continue;
                }
                let Some(inc) = edge_to_tris.get(&ek) else {
                    continue;
                };
                if inc.len() != 2 {
                    continue;
                }
                let nb = if inc[0] == ti { inc[1] } else { inc[0] };
                if visited[nb] {
                    continue;
                }
                let tn = orig_tris[nb];
                let same_meta = t.face_id == tn.face_id
                    && t.surface_id == tn.surface_id
                    && t.region_pos == tn.region_pos
                    && t.region_neg == tn.region_neg
                    && t.is_sheet == tn.is_sheet;
                if same_meta && dot3(normals[ti], normals[nb]) > 1.0 - 1e-6 {
                    visited[nb] = true;
                    q.push_back(nb);
                }
            }
        }
        patches.push(patch);
    }

    let (vert_tets, edge_tets) = dt.build_incidence();
    let face_map = dt.collect_faces();
    let dt_edges: HashSet<[u32; 2]> = edge_tets.keys().copied().collect();
    let mut rebuilt = Vec::with_capacity(orig_tris.len() * 2);
    let mut pending_patches = Vec::new();
    let plane_tol = 1e-6 * diag;

    for patch in patches {
        if patch.len() == 1 {
            let t = orig_tris[patch[0]];
            let unsplit = !seg_children.contains_key(&sorted_edge(t.v[0], t.v[1]))
                && !seg_children.contains_key(&sorted_edge(t.v[1], t.v[2]))
                && !seg_children.contains_key(&sorted_edge(t.v[2], t.v[0]));
            if unsplit {
                rebuilt.push(t);
                if !face_map.contains_key(&sorted_face(t.v[0], t.v[1], t.v[2])) {
                    pending_patches.push(vec![t]);
                }
                continue;
            }
        }

        let Some(&best_ti) = patch
            .iter()
            .max_by(|&&a, &&b| areas[a].total_cmp(&areas[b]))
        else {
            continue;
        };
        let n_unit = normals[best_ti];
        if dot3(n_unit, n_unit) <= 0.5 {
            continue;
        }
        let p0 = dt.pts[orig_tris[best_ti].v[0] as usize];
        let seed_ax = if n_unit[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u_raw = cross3(n_unit, seed_ax);
        let u_len = dot3(u_raw, u_raw).sqrt();
        let u_ax = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
        let v_ax = cross3(n_unit, u_ax);
        let proj2d = |p: [f64; 3]| -> [f64; 2] {
            let d = sub3(p, p0);
            [dot3(d, u_ax), dot3(d, v_ax)]
        };

        let mut patch_area = 0.0f64;
        let mut patch_2d: Vec<([f64; 2], [f64; 2], [f64; 2])> = Vec::with_capacity(patch.len());
        let mut patch_verts: BTreeSet<u32> = BTreeSet::new();
        let mut chain_buf = Vec::new();
        for &ti in &patch {
            let t = orig_tris[ti];
            let q0 = proj2d(dt.pts[t.v[0] as usize]);
            let q1 = proj2d(dt.pts[t.v[1] as usize]);
            let q2 = proj2d(dt.pts[t.v[2] as usize]);
            patch_area +=
                0.5 * ((q1[0] - q0[0]) * (q2[1] - q0[1]) - (q1[1] - q0[1]) * (q2[0] - q0[0])).abs();
            patch_2d.push((q0, q1, q2));
            for k in 0..3 {
                let ea = t.v[k];
                let eb = t.v[(k + 1) % 3];
                patch_verts.insert(ea);
                patch_verts.insert(eb);
                chain_buf.clear();
                collect_directed_chain_excl_end(ea, eb, seg_children, &mut chain_buf);
                for &v in &chain_buf {
                    patch_verts.insert(v);
                }
            }
        }

        let mut cand_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
        for &v in &patch_verts {
            if let Some(ts) = vert_tets.get(v as usize) {
                for &ti in ts {
                    if !dt.tets[ti as usize].alive {
                        continue;
                    }
                    let tv = dt.tets[ti as usize].v;
                    for k in 0..4 {
                        let f = OUTWARD_FACE[k];
                        let (a, b, c) = (tv[f[0]], tv[f[1]], tv[f[2]]);
                        if Delaunay3::is_super(a)
                            || Delaunay3::is_super(b)
                            || Delaunay3::is_super(c)
                        {
                            continue;
                        }
                        if patch_verts.contains(&a)
                            && patch_verts.contains(&b)
                            && patch_verts.contains(&c)
                        {
                            cand_faces.insert(sorted_face(a, b, c));
                        }
                    }
                }
            }
        }

        let in_patch = |q: [f64; 2]| -> bool {
            patch_2d
                .iter()
                .any(|&(a, b, c)| point_in_tri_2d(q, a, b, c))
        };
        let template = orig_tris[patch[0]];
        let mut matched: Vec<PlcTri3> = Vec::new();
        let mut matched_area = 0.0f64;
        for fk in cand_faces {
            let (pa, pb, pc) = (
                dt.pts[fk[0] as usize],
                dt.pts[fk[1] as usize],
                dt.pts[fk[2] as usize],
            );
            if dot3(sub3(pa, p0), n_unit).abs() > plane_tol
                || dot3(sub3(pb, p0), n_unit).abs() > plane_tol
                || dot3(sub3(pc, p0), n_unit).abs() > plane_tol
            {
                continue;
            }
            let (qa, qb, qc) = (proj2d(pa), proj2d(pb), proj2d(pc));
            let area =
                0.5 * ((qb[0] - qa[0]) * (qc[1] - qa[1]) - (qb[1] - qa[1]) * (qc[0] - qa[0])).abs();
            if area <= 1e-12 * patch_area {
                continue;
            }
            let cen = [(qa[0] + qb[0] + qc[0]) / 3.0, (qa[1] + qb[1] + qc[1]) / 3.0];
            let m01 = [0.5 * (qa[0] + qb[0]), 0.5 * (qa[1] + qb[1])];
            let m12 = [0.5 * (qb[0] + qc[0]), 0.5 * (qb[1] + qc[1])];
            let m20 = [0.5 * (qc[0] + qa[0]), 0.5 * (qc[1] + qa[1])];
            if in_patch(cen) && in_patch(m01) && in_patch(m12) && in_patch(m20) {
                let mut tv = fk;
                if dot3(cross3(sub3(pb, pa), sub3(pc, pa)), n_unit) < 0.0 {
                    tv.swap(1, 2);
                }
                matched_area += area;
                matched.push(PlcTri3 { v: tv, ..template });
            }
        }

        if !matched.is_empty()
            && patch_area > 0.0
            && (matched_area - patch_area).abs() <= 1e-3 * patch_area
        {
            rebuilt.append(&mut matched);
        } else {
            let p_orig: Vec<PlcTri3> = patch.into_iter().map(|ti| orig_tris[ti]).collect();
            let (mut p_tris, _) =
                reconstruct_plc_tris_from_chains(&p_orig, seg_children, &dt.pts, &dt_edges);
            lawson_flip_plc_tris(&mut p_tris, &dt.pts);
            let any_missing = p_tris
                .iter()
                .any(|t| !face_map.contains_key(&sorted_face(t.v[0], t.v[1], t.v[2])));
            rebuilt.extend_from_slice(&p_tris);
            if any_missing {
                pending_patches.push(p_tris);
            }
        }
    }

    (rebuilt, pending_patches)
}

#[inline]
fn orient2d_f64(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

#[inline]
fn point_strictly_in_tri_2d(p: [f64; 2], t: [[f64; 2]; 3]) -> bool {
    let den = orient2d_f64(t[0], t[1], t[2]);
    if den.abs() <= 1e-300 {
        return false;
    }
    let s0 = orient2d_f64(t[1], t[2], p) / den;
    let s1 = orient2d_f64(t[2], t[0], p) / den;
    let s2 = 1.0 - s0 - s1;
    s0 > 1e-7 && s1 > 1e-7 && s2 > 1e-7
}

fn tris_overlap_open_2d(a: [[f64; 2]; 3], b: [[f64; 2]; 3]) -> bool {
    let alo = [
        a[0][0].min(a[1][0]).min(a[2][0]),
        a[0][1].min(a[1][1]).min(a[2][1]),
    ];
    let ahi = [
        a[0][0].max(a[1][0]).max(a[2][0]),
        a[0][1].max(a[1][1]).max(a[2][1]),
    ];
    let blo = [
        b[0][0].min(b[1][0]).min(b[2][0]),
        b[0][1].min(b[1][1]).min(b[2][1]),
    ];
    let bhi = [
        b[0][0].max(b[1][0]).max(b[2][0]),
        b[0][1].max(b[1][1]).max(b[2][1]),
    ];
    if ahi[0] < blo[0] || bhi[0] < alo[0] || ahi[1] < blo[1] || bhi[1] < alo[1] {
        return false;
    }
    let aa = orient2d_f64(a[0], a[1], a[2]).abs();
    let ab = orient2d_f64(b[0], b[1], b[2]).abs();
    if aa <= 1e-300 || ab <= 1e-300 {
        return false;
    }
    let cen_a = [
        (a[0][0] + a[1][0] + a[2][0]) / 3.0,
        (a[0][1] + a[1][1] + a[2][1]) / 3.0,
    ];
    let cen_b = [
        (b[0][0] + b[1][0] + b[2][0]) / 3.0,
        (b[0][1] + b[1][1] + b[2][1]) / 3.0,
    ];
    if point_strictly_in_tri_2d(cen_a, b) || point_strictly_in_tri_2d(cen_b, a) {
        return true;
    }
    for &p in &a {
        if point_strictly_in_tri_2d(p, b) {
            return true;
        }
    }
    for &p in &b {
        if point_strictly_in_tri_2d(p, a) {
            return true;
        }
    }
    let ea_scale = aa.sqrt().max(1e-30) * ab.sqrt().max(1e-30) * 1e-7;
    for i in 0..3 {
        let (p0, p1) = (a[i], a[(i + 1) % 3]);
        for j in 0..3 {
            let (q0, q1) = (b[j], b[(j + 1) % 3]);
            let o1 = orient2d_f64(p0, p1, q0);
            let o2 = orient2d_f64(p0, p1, q1);
            let o3 = orient2d_f64(q0, q1, p0);
            let o4 = orient2d_f64(q0, q1, p1);
            if ((o1 > ea_scale && o2 < -ea_scale) || (o1 < -ea_scale && o2 > ea_scale))
                && ((o3 > ea_scale && o4 < -ea_scale) || (o3 < -ea_scale && o4 > ea_scale))
            {
                return true;
            }
        }
    }
    false
}

/// Returns `true` if closed segment `(p0, p1)` intersects closed triangle `(ta, tb, tc)`.
fn segment_hits_tri(p0: [f64; 3], p1: [f64; 3], ta: [f64; 3], tb: [f64; 3], tc: [f64; 3]) -> bool {
    let o0 = tet_orient(ta, tb, tc, p0);
    let o1 = tet_orient(ta, tb, tc, p1);
    if (o0 > 0.0 && o1 > 0.0) || (o0 < 0.0 && o1 < 0.0) {
        return false;
    }
    if o0 == 0.0 && o1 == 0.0 {
        let n = cross3(sub3(tb, ta), sub3(tc, ta));
        let ax = if n[0].abs() >= n[1].abs() && n[0].abs() >= n[2].abs() {
            0
        } else if n[1].abs() >= n[2].abs() {
            1
        } else {
            2
        };
        let drop_ax = |p: [f64; 3]| -> [f64; 2] {
            match ax {
                0 => [p[1], p[2]],
                1 => [p[0], p[2]],
                _ => [p[0], p[1]],
            }
        };
        let (q0, q1) = (drop_ax(p0), drop_ax(p1));
        let (a2, b2, c2) = (drop_ax(ta), drop_ax(tb), drop_ax(tc));
        if point_in_tri_2d_strict(q0, a2, b2, c2, -1e-9)
            || point_in_tri_2d_strict(q1, a2, b2, c2, -1e-9)
        {
            return true;
        }
        let seg2d_hit = |u0: [f64; 2], u1: [f64; 2], v0: [f64; 2], v1: [f64; 2]| -> bool {
            if u0[0].max(u1[0]) < v0[0].min(v1[0])
                || v0[0].max(v1[0]) < u0[0].min(u1[0])
                || u0[1].max(u1[1]) < v0[1].min(v1[1])
                || v0[1].max(v1[1]) < u0[1].min(u1[1])
            {
                return false;
            }
            let s1 = orient2d_f64(u0, u1, v0);
            let s2 = orient2d_f64(u0, u1, v1);
            let s3 = orient2d_f64(v0, v1, u0);
            let s4 = orient2d_f64(v0, v1, u1);
            if ((s1 > 0.0 && s2 < 0.0) || (s1 < 0.0 && s2 > 0.0))
                && ((s3 > 0.0 && s4 < 0.0) || (s3 < 0.0 && s4 > 0.0))
            {
                return true;
            }
            let on_seg = |a: [f64; 2], b: [f64; 2], p: [f64; 2]| -> bool {
                p[0] >= a[0].min(b[0]) - 1e-12
                    && p[0] <= a[0].max(b[0]) + 1e-12
                    && p[1] >= a[1].min(b[1]) - 1e-12
                    && p[1] <= a[1].max(b[1]) + 1e-12
            };
            let lu = (u1[0] - u0[0]).hypot(u1[1] - u0[1]);
            let lv = (v1[0] - v0[0]).hypot(v1[1] - v0[1]);
            let eps = 1e-12 * (lu * lv).max(1e-30);
            (s1.abs() <= eps && on_seg(u0, u1, v0))
                || (s2.abs() <= eps && on_seg(u0, u1, v1))
                || (s3.abs() <= eps && on_seg(v0, v1, u0))
                || (s4.abs() <= eps && on_seg(v0, v1, u1))
        };
        return seg2d_hit(q0, q1, a2, b2) || seg2d_hit(q0, q1, b2, c2) || seg2d_hit(q0, q1, c2, a2);
    }
    let s0 = tet_orient(p0, p1, ta, tb);
    let s1 = tet_orient(p0, p1, tb, tc);
    let s2 = tet_orient(p0, p1, tc, ta);
    (s0 >= 0.0 && s1 >= 0.0 && s2 >= 0.0) || (s0 <= 0.0 && s1 <= 0.0 && s2 <= 0.0)
}

#[inline]
fn same_cyclic_face(a: [u32; 3], b: [u32; 3]) -> bool {
    a == b || [a[1], a[2], a[0]] == b || [a[2], a[0], a[1]] == b
}

/// Möller–Trumbore ray-triangle intersection test returning `Some(t)` for `t > t_min`.
fn ray_hit_tri(
    orig: [f64; 3],
    dir: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    t_min: f64,
) -> Option<f64> {
    let e1 = sub3(b, a);
    let e2 = sub3(c, a);
    let pvec = cross3(dir, e2);
    let det = dot3(e1, pvec);
    if det.abs() <= 1e-300 || !det.is_finite() {
        return None;
    }
    let inv_det = 1.0 / det;
    let tvec = sub3(orig, a);
    let u = dot3(tvec, pvec) * inv_det;
    if u < -1e-9 || u > 1.0 + 1e-9 {
        return None;
    }
    let qvec = cross3(tvec, e1);
    let v = dot3(dir, qvec) * inv_det;
    if v < -1e-9 || u + v > 1.0 + 1e-9 {
        return None;
    }
    let t = dot3(e2, qvec) * inv_det;
    (t > t_min && t.is_finite()).then_some(t)
}

/// Tetrahedralizes a closed, outward-oriented shell `rem` locally via an isolated `Delaunay3`
/// with up to 16 strictly interior Steiner points when boundary edges/faces need protection.
fn try_local_delaunay_shell(
    pts: &mut Vec<[f64; 3]>,
    rem: &[[u32; 3]],
    steiner_fac: &mut usize,
) -> Option<Vec<[u32; 4]>> {
    if rem.len() < 4 || rem.len() > 1024 {
        return None;
    }
    let mut vset = BTreeSet::new();
    for &f in rem {
        vset.extend(f.iter().copied());
    }
    let local_verts: Vec<u32> = vset.into_iter().collect();
    if local_verts.len() < 4 {
        return None;
    }
    let mut g2l: HashMap<u32, u32> = HashMap::with_capacity(local_verts.len());
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (idx, &gv) in local_verts.iter().enumerate() {
        g2l.insert(gv, (4 + idx) as u32);
        let p = pts[gv as usize];
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let rem_diag = dist3(lo, hi);
    if !(rem_diag > 1e-30 && rem_diag.is_finite()) {
        return None;
    }
    let mut sub = Delaunay3::new(lo, hi);
    for &gv in &local_verts {
        sub.pts.push(pts[gv as usize]);
    }
    for idx in 0..local_verts.len() {
        if !sub.insert_vertex((4 + idx) as u32, None, None) {
            return None;
        }
    }
    sub.compact();

    let mut rem_local: BTreeMap<[u32; 3], [u32; 3]> = BTreeMap::new();
    for &[a, b, c] in rem {
        let la = *g2l.get(&a)?;
        let lb = *g2l.get(&b)?;
        let lc = *g2l.get(&c)?;
        if rem_local
            .insert(sorted_face(la, lb, lc), [la, lb, lc])
            .is_some()
        {
            return None;
        }
    }

    let mut rem_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    for &[la, lb, lc] in rem_local.values() {
        rem_edges.insert(sorted_edge(la, lb));
        rem_edges.insert(sorted_edge(lb, lc));
        rem_edges.insert(sorted_edge(lc, la));
    }

    let run_local_flips = |sub: &mut Delaunay3, edge_passes: usize, face_passes: usize| {
        for _ in 0..edge_passes {
            let (v_tets, e_tets) = sub.build_incidence();
            let miss_e: Vec<[u32; 2]> = rem_edges
                .iter()
                .copied()
                .filter(|e| !e_tets.contains_key(e))
                .collect();
            if miss_e.is_empty() {
                break;
            }
            let mut flipped = false;
            for [ea, eb] in miss_e {
                if sub.try_recover_edge_23_flip(ea, eb, &v_tets)
                    || sub.try_recover_edge_44_flip(ea, eb, &v_tets)
                {
                    flipped = true;
                }
            }
            if !flipped {
                break;
            }
        }
        for _ in 0..face_passes {
            let sub_faces = sub.collect_faces();
            let missing: Vec<[u32; 3]> = rem_local
                .iter()
                .filter_map(|(fk, &tri)| (!sub_faces.contains_key(fk)).then_some(tri))
                .collect();
            if missing.is_empty() {
                break;
            }
            let (_, edge_tets) = sub.build_incidence();
            let mut flipped = false;
            for [la, lb, lc] in missing {
                if sub.try_recover_face_32_flip(la, lb, lc, &edge_tets, None) {
                    flipped = true;
                }
            }
            if !flipped {
                break;
            }
        }
    };

    run_local_flips(&mut sub, 4, 2);

    let mut extra_pts: Vec<[f64; 3]> = Vec::new();
    for _step in 0..16 {
        let sub_faces = sub.collect_faces();
        let miss_f: Vec<[u32; 3]> = rem_local
            .iter()
            .filter_map(|(fk, &tri)| (!sub_faces.contains_key(fk)).then_some(tri))
            .collect();
        if miss_f.is_empty() {
            break;
        }
        let mut inserted = false;
        for [la, lb, lc] in miss_f {
            let (pa, pb, pc) = (
                sub.pts[la as usize],
                sub.pts[lb as usize],
                sub.pts[lc as usize],
            );
            let cen = [
                (pa[0] + pb[0] + pc[0]) / 3.0,
                (pa[1] + pb[1] + pc[1]) / 3.0,
                (pa[2] + pb[2] + pc[2]) / 3.0,
            ];
            let n_raw = cross3(sub3(pc, pa), sub3(pb, pa));
            let n_len = dot3(n_raw, n_raw).sqrt();
            if !(n_len > 1e-300 && n_len.is_finite()) {
                continue;
            }
            let n_in = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
            let self_fk = sorted_face(la, lb, lc);
            let mut min_t = f64::INFINITY;
            let mut hits = 0usize;
            for (fk, &[oa, ob, oc]) in &rem_local {
                if *fk == self_fk {
                    continue;
                }
                if let Some(ht) = ray_hit_tri(
                    cen,
                    n_in,
                    sub.pts[oa as usize],
                    sub.pts[ob as usize],
                    sub.pts[oc as usize],
                    1e-12 * rem_diag,
                ) {
                    hits += 1;
                    min_t = min_t.min(ht);
                }
            }
            if hits % 2 == 1 && min_t.is_finite() && min_t > 1e-8 * rem_diag {
                let lmin = dist3(pa, pb).min(dist3(pb, pc)).min(dist3(pc, pa));
                let delta = (0.25 * min_t).min(0.25 * lmin);
                let p_in = [
                    cen[0] + delta * n_in[0],
                    cen[1] + delta * n_in[1],
                    cen[2] + delta * n_in[2],
                ];
                if tet_orient(pa, pc, pb, p_in) > 0.0 && tet_det6_f64(pa, pc, pb, p_in) > 0.0 {
                    let sv = sub.pts.len() as u32;
                    sub.pts.push(p_in);
                    if sub.insert_vertex(sv, None, None) {
                        extra_pts.push(p_in);
                        inserted = true;
                        break;
                    } else {
                        sub.pts.pop();
                    }
                }
            }
        }
        if !inserted {
            break;
        }
        run_local_flips(&mut sub, 2, 2);
    }

    let sub_faces = sub.collect_faces();
    let miss_after = rem_local
        .keys()
        .filter(|fk| !sub_faces.contains_key(*fk))
        .count();
    if miss_after > 0 {
        return None;
    }

    // Classify alive tets: `0 = unset`, `1 = inside`, `2 = outside`.
    let mut cls = vec![0u8; sub.tets.len()];
    let mut q: VecDeque<u32> = VecDeque::new();
    for (ti, t) in sub.tets.iter().enumerate() {
        if t.alive && t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            cls[ti] = 2;
            q.push_back(ti as u32);
        }
    }
    for (fk, &[la, lb, lc]) in &rem_local {
        let &[ta, tb] = sub_faces.get(fk)?;
        for ti in [ta, tb] {
            if ti == NONE || !sub.tets[ti as usize].alive {
                continue;
            }
            let opp = sub.tets[ti as usize]
                .v
                .iter()
                .copied()
                .find(|v| !fk.contains(v))?;
            let o = tet_orient(
                sub.pts[la as usize],
                sub.pts[lc as usize],
                sub.pts[lb as usize],
                sub.pts[opp as usize],
            );
            if o == 0.0 {
                return None;
            }
            let want = if o > 0.0 { 1u8 } else { 2u8 };
            if cls[ti as usize] != 0 && cls[ti as usize] != want {
                return None;
            }
            if cls[ti as usize] == 0 {
                cls[ti as usize] = want;
                q.push_back(ti);
            }
        }
    }
    while let Some(ti) = q.pop_front() {
        let c = cls[ti as usize];
        let t = sub.tets[ti as usize];
        for k in 0..4 {
            let nb = t.nb[k];
            if nb == NONE || !sub.tets[nb as usize].alive {
                continue;
            }
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            if rem_local.contains_key(&fk) {
                continue;
            }
            if cls[nb as usize] == 0 {
                cls[nb as usize] = c;
                q.push_back(nb);
            } else if cls[nb as usize] != c {
                return None;
            }
        }
    }

    let base_global = pts.len();
    let n_local_base = local_verts.len();
    let map_lv = |lv: u32| -> u32 {
        let idx = (lv - 4) as usize;
        if idx < n_local_base {
            local_verts[idx]
        } else {
            (base_global + (idx - n_local_base)) as u32
        }
    };
    let get_pt = |gv: u32| -> [f64; 3] {
        let g = gv as usize;
        if g < base_global {
            pts[g]
        } else {
            extra_pts[g - base_global]
        }
    };

    let mut out_tets: Vec<[u32; 4]> = Vec::new();
    for (ti, t) in sub.tets.iter().enumerate() {
        if !t.alive || cls[ti] != 1 {
            continue;
        }
        if t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            return None;
        }
        let gv = t.v.map(map_lv);
        if tet_orient(get_pt(gv[0]), get_pt(gv[1]), get_pt(gv[2]), get_pt(gv[3])) <= 0.0
            || tet_det6_f64(get_pt(gv[0]), get_pt(gv[1]), get_pt(gv[2]), get_pt(gv[3])) <= 0.0
        {
            return None;
        }
        out_tets.push(gv);
    }
    if out_tets.is_empty() {
        return None;
    }
    pts.extend_from_slice(&extra_pts);
    *steiner_fac += extra_pts.len();
    Some(out_tets)
}

/// Tetrahedralizes a closed, outward-oriented cavity boundary shell (where each face `[a, b, c]`
/// satisfies `tet_orient(pts[a], pts[c], pts[b], q_in) > 0.0`) using:
/// 1) Zero-Steiner star fan from a visible shell vertex,
/// 2) Zero-Steiner degree-3 vertex & dihedral edge ear-peeling,
/// 3) Local Delaunay tetrahedralization (on peeled core or un-peeled shell with interior Steiner protection),
/// 4) Single interior Steiner kernel point (centroid + Agmon-Motzkin relaxation).
fn tetrahedralize_cavity_shell(
    pts: &mut Vec<[f64; 3]>,
    shell: &[[u32; 3]],
    steiner_fac: &mut usize,
) -> Option<Vec<[u32; 4]>> {
    let try_star_fan = |pts: &[[f64; 3]], faces: &[[u32; 3]]| -> Option<Vec<[u32; 4]>> {
        let mut verts = BTreeSet::new();
        for f in faces {
            verts.extend(f.iter().copied());
        }
        for apex in verts {
            let p_apex = pts[apex as usize];
            let mut out = Vec::with_capacity(faces.len());
            let mut ok = true;
            for &[a, b, c] in faces {
                if a == apex || b == apex || c == apex {
                    continue;
                }
                let tv = [a, c, b, apex];
                if tet_orient(pts[a as usize], pts[c as usize], pts[b as usize], p_apex) <= 0.0
                    || tet_det6_f64(pts[a as usize], pts[c as usize], pts[b as usize], p_apex)
                        <= 0.0
                {
                    ok = false;
                    break;
                }
                out.push(tv);
            }
            if ok && !out.is_empty() {
                return Some(out);
            }
        }
        None
    };

    if let Some(tets) = try_star_fan(pts, shell) {
        return Some(tets);
    }

    let can_toggle_face = |rem: &[[u32; 3]], f_new: [u32; 3]| -> bool {
        let key = sorted_face(f_new[0], f_new[1], f_new[2]);
        if let Some(rf) = rem
            .iter()
            .find(|&&rf| sorted_face(rf[0], rf[1], rf[2]) == key)
        {
            !same_cyclic_face(*rf, f_new)
        } else {
            true
        }
    };

    let toggle_face = |rem: &mut Vec<[u32; 3]>, f_new: [u32; 3]| {
        let key = sorted_face(f_new[0], f_new[1], f_new[2]);
        if let Some(pos) = rem
            .iter()
            .position(|&rf| sorted_face(rf[0], rf[1], rf[2]) == key)
        {
            rem.swap_remove(pos);
        } else {
            rem.push(f_new);
        }
    };

    let mut rem: Vec<[u32; 3]> = shell.to_vec();
    let mut out: Vec<[u32; 4]> = Vec::new();
    let max_steps = shell.len().saturating_mul(4);

    for _ in 0..max_steps {
        if rem.is_empty() {
            return Some(out);
        }
        if rem.len() <= 4 {
            if rem.len() == 4 {
                let mut vs = BTreeSet::new();
                for f in &rem {
                    vs.extend(f.iter().copied());
                }
                if vs.len() == 4 {
                    let v3 = vs.into_iter().find(|v| !rem[0].contains(v))?;
                    let tv = [rem[0][0], rem[0][2], rem[0][1], v3];
                    if tet_orient(
                        pts[tv[0] as usize],
                        pts[tv[1] as usize],
                        pts[tv[2] as usize],
                        pts[tv[3] as usize],
                    ) <= 0.0
                        || tet_det6_f64(
                            pts[tv[0] as usize],
                            pts[tv[1] as usize],
                            pts[tv[2] as usize],
                            pts[tv[3] as usize],
                        ) <= 0.0
                    {
                        return None;
                    }
                    out.push(tv);
                    return Some(out);
                }
            }
            return None;
        }
        if let Some(rest) = try_star_fan(pts, &rem) {
            out.extend(rest);
            return Some(out);
        }

        let mut rem_verts: BTreeSet<u32> = BTreeSet::new();
        let mut vert_faces: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        let mut dir_edge: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        let mut undir_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
        for (fi, &f) in rem.iter().enumerate() {
            for k in 0..3 {
                let a = f[k];
                let b = f[(k + 1) % 3];
                rem_verts.insert(a);
                vert_faces.entry(a).or_default().push(fi);
                dir_edge.insert((a, b), fi);
                undir_edges.insert(sorted_edge(a, b));
            }
        }

        let tet_empty = |tv: [u32; 4]| -> bool {
            let p_verts: [u32; 4] = tv;
            for &w in &rem_verts {
                if p_verts.contains(&w) {
                    continue;
                }
                let pw = pts[w as usize];
                let inside = (0..4).all(|k| {
                    let f = OUTWARD_FACE[k];
                    tet_orient(
                        pts[tv[f[0]] as usize],
                        pts[tv[f[1]] as usize],
                        pts[tv[f[2]] as usize],
                        pw,
                    ) <= 0.0
                });
                if inside {
                    return false;
                }
            }
            true
        };

        let face_clear_of_edges = |fa: u32, fb: u32, fc: u32| -> bool {
            let tri_v = [fa, fb, fc];
            for &[ep, eq] in &undir_edges {
                if tri_v.contains(&ep) || tri_v.contains(&eq) {
                    continue;
                }
                if segment_hits_tri(
                    pts[ep as usize],
                    pts[eq as usize],
                    pts[fa as usize],
                    pts[fb as usize],
                    pts[fc as usize],
                ) {
                    return false;
                }
            }
            true
        };

        // Try degree-3 vertex ear first.
        let mut peeled = false;
        for (&v, inc) in &vert_faces {
            if inc.len() != 3 {
                continue;
            }
            let mut pairs = [(0u32, 0u32); 3];
            for (idx, &fi) in inc.iter().enumerate() {
                let f = rem[fi];
                let pos = f.iter().position(|&x| x == v).unwrap();
                pairs[idx] = (f[(pos + 1) % 3], f[(pos + 2) % 3]);
            }
            let (u0, u1) = pairs[0];
            let Some(&(_, u2)) = pairs[1..].iter().find(|&&(a, _)| a == u1) else {
                continue;
            };
            if !pairs[1..].contains(&(u2, u0)) || u0 == u1 || u1 == u2 || u2 == u0 {
                continue;
            }
            let tv = [u0, u1, u2, v];
            if tet_orient(
                pts[u0 as usize],
                pts[u1 as usize],
                pts[u2 as usize],
                pts[v as usize],
            ) <= 0.0
                || tet_det6_f64(
                    pts[u0 as usize],
                    pts[u1 as usize],
                    pts[u2 as usize],
                    pts[v as usize],
                ) <= 0.0
            {
                continue;
            }
            if !tet_empty(tv)
                || !face_clear_of_edges(u0, u1, u2)
                || !can_toggle_face(&rem, [u0, u1, u2])
            {
                continue;
            }
            let mut rm = inc.clone();
            rm.sort_unstable_by(|a, b| b.cmp(a));
            for fi in rm {
                rem.swap_remove(fi);
            }
            toggle_face(&mut rem, [u0, u1, u2]);
            out.push(tv);
            peeled = true;
            break;
        }
        if peeled {
            continue;
        }

        // Try dihedral edge ear next.
        for (&(a, b), &fi1) in &dir_edge {
            if a >= b {
                continue;
            }
            let Some(&fi2) = dir_edge.get(&(b, a)) else {
                continue;
            };
            if fi1 == fi2 {
                continue;
            }
            let f1 = rem[fi1];
            let f2 = rem[fi2];
            let Some(&c) = f1.iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            let Some(&d) = f2.iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            if c == d {
                continue;
            }
            let tv = [a, c, b, d];
            if tet_orient(
                pts[a as usize],
                pts[c as usize],
                pts[b as usize],
                pts[d as usize],
            ) <= 0.0
                || tet_det6_f64(
                    pts[a as usize],
                    pts[c as usize],
                    pts[b as usize],
                    pts[d as usize],
                ) <= 0.0
            {
                continue;
            }
            if !tet_empty(tv) {
                continue;
            }
            let cd_blocked = rem.iter().any(|&[x, y, z]| {
                x != c
                    && y != c
                    && z != c
                    && x != d
                    && y != d
                    && z != d
                    && segment_hits_tri(
                        pts[c as usize],
                        pts[d as usize],
                        pts[x as usize],
                        pts[y as usize],
                        pts[z as usize],
                    )
            });
            if cd_blocked
                || !face_clear_of_edges(a, d, c)
                || !face_clear_of_edges(b, c, d)
                || !can_toggle_face(&rem, [a, d, c])
                || !can_toggle_face(&rem, [b, c, d])
            {
                continue;
            }
            let (hi, lo) = (fi1.max(fi2), fi1.min(fi2));
            rem.swap_remove(hi);
            rem.swap_remove(lo);
            toggle_face(&mut rem, [a, d, c]);
            toggle_face(&mut rem, [b, c, d]);
            out.push(tv);
            peeled = true;
            break;
        }
        if !peeled {
            break;
        }
    }

    // Strategy 4 (before 1-Steiner): local Delaunay on `rem` or un-peeled `shell`.
    if let Some(local_tets) = try_local_delaunay_shell(pts, &rem, steiner_fac) {
        out.extend(local_tets);
        return Some(out);
    }
    if !out.is_empty() {
        if let Some(full_tets) = try_local_delaunay_shell(pts, shell, steiner_fac) {
            return Some(full_tets);
        }
    }

    // Strategy 3: 1 interior Steiner kernel point (centroid + Agmon-Motzkin relaxation)
    // for remaining non-star core (e.g., Schönardt prism).
    let mut rem_verts = BTreeSet::new();
    for f in &rem {
        rem_verts.extend(f.iter().copied());
    }
    if rem_verts.is_empty() || rem.is_empty() {
        return None;
    }
    let inv_n = 1.0 / (rem_verts.len() as f64);
    let mut cen = [0.0; 3];
    for &v in &rem_verts {
        let p = pts[v as usize];
        cen[0] += p[0] * inv_n;
        cen[1] += p[1] * inv_n;
        cen[2] += p[2] * inv_n;
    }
    let scale = rem_verts
        .iter()
        .map(|&v| dist3(pts[v as usize], cen))
        .fold(0.0f64, f64::max);
    if !(scale > 1e-30 && scale.is_finite()) {
        return None;
    }
    let is_strict_kernel = |pts: &[[f64; 3]], rem_faces: &[[u32; 3]], q: [f64; 3]| -> bool {
        rem_faces.iter().all(|&[a, b, c]| {
            tet_orient(pts[a as usize], pts[c as usize], pts[b as usize], q) > 0.0
                && tet_det6_f64(pts[a as usize], pts[c as usize], pts[b as usize], q) > 0.0
        })
    };
    let mut q = cen;
    if !is_strict_kernel(pts, &rem, q) {
        let mut face_planes: Vec<([f64; 3], [f64; 3])> = Vec::with_capacity(rem.len());
        for &[a, b, c] in &rem {
            let pa = pts[a as usize];
            let pb = pts[b as usize];
            let pc = pts[c as usize];
            let n = cross3(sub3(pc, pa), sub3(pb, pa));
            let n_len = dot3(n, n).sqrt();
            if !(n_len > 1e-300 && n_len.is_finite()) {
                return None;
            }
            face_planes.push((pa, [n[0] / n_len, n[1] / n_len, n[2] / n_len]));
        }
        let margin = 1e-4 * scale;
        for _ in 0..48 {
            let mut min_d = f64::INFINITY;
            let mut min_n = [0.0; 3];
            for &(pa, n_in) in &face_planes {
                let d_in = dot3(sub3(q, pa), n_in);
                if !d_in.is_finite() {
                    return None;
                }
                if d_in < min_d {
                    min_d = d_in;
                    min_n = n_in;
                }
            }
            if min_d >= margin && is_strict_kernel(pts, &rem, q) {
                break;
            }
            let step = (margin - min_d).max(1e-6 * scale);
            q = [
                q[0] + step * min_n[0],
                q[1] + step * min_n[1],
                q[2] + step * min_n[2],
            ];
        }
    }
    if !is_strict_kernel(pts, &rem, q) {
        return None;
    }
    let sv = pts.len() as u32;
    pts.push(q);
    *steiner_fac += 1;
    for &[a, b, c] in &rem {
        out.push([a, c, b, sv]);
    }
    Some(out)
}

#[inline]
fn point_in_tri_2d_strict(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2], tol: f64) -> bool {
    let den = orient2d_f64(a, b, c);
    if den.abs() <= 1e-300 {
        return false;
    }
    let s0 = orient2d_f64(b, c, p) / den;
    let s1 = orient2d_f64(c, a, p) / den;
    let s2 = 1.0 - s0 - s1;
    s0 >= tol && s1 >= tol && s2 >= tol
}

#[inline]
fn incircle2d_ccw(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let ax = a[0] - d[0];
    let ay = a[1] - d[1];
    let bx = b[0] - d[0];
    let by = b[1] - d[1];
    let cx = c[0] - d[0];
    let cy = c[1] - d[1];
    (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay)
        + (cx * cx + cy * cy) * (ax * by - bx * ay)
}

/// Flips interior diagonals of a CCW 2D planar triangle patch `tris` via Lawson edge flipping so
/// planar multi-triangle patches match constrained 2D Delaunay triangulation prior to 3D recovery.
fn lawson_flip_2d_patch(
    tris: &mut [[u32; 3]],
    pts: &[[f64; 3]],
    proj2d: &impl Fn([f64; 3]) -> [f64; 2],
) {
    if tris.len() < 2 {
        return;
    }
    let max_flips = tris.len().saturating_mul(4);
    for _ in 0..max_flips {
        let mut dir_edge: BTreeMap<(u32, u32), (usize, u32)> = BTreeMap::new();
        for (ti, &tv) in tris.iter().enumerate() {
            for k in 0..3 {
                dir_edge.insert((tv[k], tv[(k + 1) % 3]), (ti, tv[(k + 2) % 3]));
            }
        }
        let mut flipped = false;
        for (&(a, b), &(t1, c)) in &dir_edge {
            if a >= b {
                continue;
            }
            let Some(&(t2, d)) = dir_edge.get(&(b, a)) else {
                continue;
            };
            if t1 == t2
                || c == d
                || dir_edge.contains_key(&(c, d))
                || dir_edge.contains_key(&(d, c))
            {
                continue;
            }
            let (qa, qb, qc, qd) = (
                proj2d(pts[a as usize]),
                proj2d(pts[b as usize]),
                proj2d(pts[c as usize]),
                proj2d(pts[d as usize]),
            );
            let o1 = orient2d_f64(qa, qb, qc);
            let o2 = orient2d_f64(qb, qa, qd);
            if o1 <= 0.0 || o2 <= 0.0 {
                continue;
            }
            let scale2 = o1.max(o2).max(1e-30).powi(2);
            if incircle2d_ccw(qa, qb, qc, qd) <= 1e-10 * scale2 {
                continue;
            }
            let area_eps = 1e-12 * o1.min(o2);
            if orient2d_f64(qc, qd, qb) > area_eps && orient2d_f64(qd, qc, qa) > area_eps {
                tris[t1] = [c, d, b];
                tris[t2] = [d, c, a];
                flipped = true;
                break;
            }
        }
        if !flipped {
            break;
        }
    }
}

type PlanarFrame = ([f64; 3], [f64; 3], [f64; 3], [f64; 3]);

/// Builds an orthonormal local 2D frame `(p0_ref, u_axis, v_axis, n_unit)` from the largest-area
/// triangle in `tris`.
fn planar_patch_frame(tris: &[PlcTri3], pts: &[[f64; 3]]) -> Option<PlanarFrame> {
    let mut best_tri: Option<PlcTri3> = None;
    let mut best_n = [0.0f64; 3];
    let mut best_n2 = 0.0f64;
    for &t in tris {
        let tn = cross3(
            sub3(pts[t.v[1] as usize], pts[t.v[0] as usize]),
            sub3(pts[t.v[2] as usize], pts[t.v[0] as usize]),
        );
        let n2 = dot3(tn, tn);
        if n2 > best_n2 {
            best_n2 = n2;
            best_n = tn;
            best_tri = Some(t);
        }
    }
    let best = best_tri?;
    let n_len = best_n2.sqrt();
    if n_len <= 1e-300 {
        return None;
    }
    let n_unit = [best_n[0] / n_len, best_n[1] / n_len, best_n[2] / n_len];
    let p0_ref = pts[best.v[0] as usize];
    let seed_ax = if n_unit[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = cross3(n_unit, seed_ax);
    let u_len = dot3(u_raw, u_raw).sqrt();
    if u_len <= 1e-300 {
        return None;
    }
    let u_axis = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
    let v_axis = cross3(n_unit, u_axis);
    Some((p0_ref, u_axis, v_axis, n_unit))
}

/// Applies 2D Lawson Delaunay flipping across interior chords of a coplanar [`PlcTri3`] patch.
fn lawson_flip_plc_tris(tris: &mut Vec<PlcTri3>, pts: &[[f64; 3]]) {
    if tris.len() < 2 {
        return;
    }
    let template = tris[0];
    let same_meta = tris.iter().all(|t| {
        t.face_id == template.face_id
            && t.surface_id == template.surface_id
            && t.region_pos == template.region_pos
            && t.region_neg == template.region_neg
            && t.is_sheet == template.is_sheet
    });
    if !same_meta {
        return;
    }
    let Some((p0_ref, u_axis, v_axis, n_unit)) = planar_patch_frame(tris, pts) else {
        return;
    };
    let mut oriented: Vec<[u32; 3]> = Vec::with_capacity(tris.len());
    for &t in tris.iter() {
        let mut tv = t.v;
        let tn = cross3(
            sub3(pts[tv[1] as usize], pts[tv[0] as usize]),
            sub3(pts[tv[2] as usize], pts[tv[0] as usize]),
        );
        let n_len = dot3(tn, tn).sqrt();
        if n_len > 1e-300 && dot3(tn, n_unit).abs() < 0.999 * n_len {
            return;
        }
        if dot3(tn, n_unit) < 0.0 {
            tv.swap(1, 2);
        }
        oriented.push(tv);
    }
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0_ref);
        [dot3(d, u_axis), dot3(d, v_axis)]
    };
    lawson_flip_2d_patch(&mut oriented, pts, &proj2d);
    *tris = oriented
        .into_iter()
        .map(|v| PlcTri3 { v, ..template })
        .collect();
}

/// Groups missing triangles `tris` into edge-connected planar components.
fn group_missing_components(tris: &[PlcTri3]) -> Vec<Vec<PlcTri3>> {
    let mut e2t: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (i, t) in tris.iter().enumerate() {
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            e2t.entry(ek).or_default().push(i);
        }
    }
    let mut vis = vec![false; tris.len()];
    let mut out = Vec::new();
    for start in 0..tris.len() {
        if vis[start] {
            continue;
        }
        vis[start] = true;
        let mut q = VecDeque::new();
        q.push_back(start);
        let mut comp = Vec::new();
        while let Some(i) = q.pop_front() {
            let t = tris[i];
            comp.push(t);
            for ek in [
                sorted_edge(t.v[0], t.v[1]),
                sorted_edge(t.v[1], t.v[2]),
                sorted_edge(t.v[2], t.v[0]),
            ] {
                if let Some(inc) = e2t.get(&ek) {
                    for &nb in inc {
                        if !vis[nb] {
                            vis[nb] = true;
                            q.push_back(nb);
                        }
                    }
                }
            }
        }
        out.push(comp);
    }
    out
}

/// Splits triangle `t` along edge `(a, b)` at midpoint vertex `mid` into two conformally oriented sub-triangles.
fn split_tri_along_edge(t: PlcTri3, a: u32, b: u32, mid: u32) -> Option<[PlcTri3; 2]> {
    let ek = sorted_edge(a, b);
    let [v0, v1, v2] = t.v;
    if sorted_edge(v0, v1) == ek {
        Some([
            PlcTri3 {
                v: [v0, mid, v2],
                ..t
            },
            PlcTri3 {
                v: [mid, v1, v2],
                ..t
            },
        ])
    } else if sorted_edge(v1, v2) == ek {
        Some([
            PlcTri3 {
                v: [v1, mid, v0],
                ..t
            },
            PlcTri3 {
                v: [mid, v2, v0],
                ..t
            },
        ])
    } else if sorted_edge(v2, v0) == ek {
        Some([
            PlcTri3 {
                v: [v2, mid, v1],
                ..t
            },
            PlcTri3 {
                v: [mid, v0, v1],
                ..t
            },
        ])
    } else {
        None
    }
}

#[derive(Clone, Copy)]
enum CompSteinerPick {
    Face(PlcTri3, [f64; 3]),
    Chord([u32; 2], PlcTri3, PlcTri3, [f64; 3]),
}

#[inline]
fn dist_to_seg_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let l2 = dx * dx + dy * dy;
    if l2 <= 1e-300 {
        return (p[0] - a[0]).hypot(p[1] - a[1]);
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    let qx = a[0] + t * dx;
    let qy = a[1] + t * dy;
    (p[0] - qx).hypot(p[1] - qy)
}

/// Picks well-spaced 2D circumcenter / internal-chord / centroid Steiner candidates (ordered by
/// descending triangle circumradius) for a stuck coplanar missing component `comp`.
fn pick_circumcenter_candidates_for_comp(
    dt: &Delaunay3,
    comp: &[PlcTri3],
    diag: f64,
    max_picks: usize,
) -> Vec<CompSteinerPick> {
    if comp.is_empty() || max_picks == 0 {
        return Vec::new();
    }
    let Some((p0_ref, u_axis, v_axis, _n_unit)) = planar_patch_frame(comp, &dt.pts) else {
        return Vec::new();
    };
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0_ref);
        [dot3(d, u_axis), dot3(d, v_axis)]
    };
    let lift2d = |uv: [f64; 2]| -> [f64; 3] {
        [
            p0_ref[0] + uv[0] * u_axis[0] + uv[1] * v_axis[0],
            p0_ref[1] + uv[0] * u_axis[1] + uv[1] * v_axis[1],
            p0_ref[2] + uv[0] * u_axis[2] + uv[1] * v_axis[2],
        ]
    };

    let mut edge_tris: BTreeMap<[u32; 2], Vec<PlcTri3>> = BTreeMap::new();
    for &t in comp {
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            edge_tris.entry(ek).or_default().push(t);
        }
    }

    let mut bnd_segs: Vec<([f64; 2], [f64; 2], f64)> = Vec::new();
    for (&ek, inc) in &edge_tris {
        if inc.len() == 1 {
            let a = proj2d(dt.pts[ek[0] as usize]);
            let b = proj2d(dt.pts[ek[1] as usize]);
            let seg_len = (b[0] - a[0]).hypot(b[1] - a[1]);
            if seg_len > 1e-300 && seg_len.is_finite() {
                bnd_segs.push((a, b, seg_len));
            }
        }
    }

    let mut tri_circum: Vec<(f64, PlcTri3, [f64; 2])> = Vec::with_capacity(comp.len());
    for &t in comp {
        let q0 = proj2d(dt.pts[t.v[0] as usize]);
        let q1 = proj2d(dt.pts[t.v[1] as usize]);
        let q2 = proj2d(dt.pts[t.v[2] as usize]);
        let (qa, qb, qc) = if orient2d_f64(q0, q1, q2) >= 0.0 {
            (q0, q1, q2)
        } else {
            (q0, q2, q1)
        };
        let ux = qb[0] - qa[0];
        let uy = qb[1] - qa[1];
        let vx = qc[0] - qa[0];
        let vy = qc[1] - qa[1];
        let u2 = ux * ux + uy * uy;
        let v2 = vx * vx + vy * vy;
        let d = 2.0 * (ux * vy - uy * vx);
        if d.abs() <= (1e-12 * u2.max(v2)).max(1e-300) {
            continue;
        }
        let ox = qa[0] + (vy * u2 - uy * v2) / d;
        let oy = qa[1] + (ux * v2 - vx * u2) / d;
        let r = (ox - qa[0]).hypot(oy - qa[1]);
        if r.is_finite() && r > 0.0 {
            tri_circum.push((r, t, [ox, oy]));
        }
    }
    tri_circum.sort_by(|a, b| {
        b.0.total_cmp(&a.0).then_with(|| {
            sorted_face(a.1.v[0], a.1.v[1], a.1.v[2])
                .cmp(&sorted_face(b.1.v[0], b.1.v[1], b.1.v[2]))
        })
    });

    let mut used_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut picked_pts: Vec<([f64; 2], f64)> = Vec::new();
    let mut out: Vec<CompSteinerPick> = Vec::new();
    let min_vd_tol = 1e-5 * diag;

    for (r, t, o2d) in tri_circum {
        if out.len() >= max_picks {
            break;
        }
        let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
        if used_faces.contains(&fk) {
            continue;
        }

        // 1. Prefer inserting circumcenter `o2d` inside its host triangle if clear of boundaries/vertices.
        let mut host_pick: Option<PlcTri3> = None;
        let sep_ok_circum = picked_pts
            .iter()
            .all(|&(pp, sep)| (o2d[0] - pp[0]).hypot(o2d[1] - pp[1]) >= sep);
        let clear_of_bnd_circum = bnd_segs
            .iter()
            .all(|&(a, b, seg_len)| dist_to_seg_2d(o2d, a, b) > 0.15 * seg_len);
        if sep_ok_circum && clear_of_bnd_circum {
            for &t_host in comp {
                let fk_h = sorted_face(t_host.v[0], t_host.v[1], t_host.v[2]);
                if used_faces.contains(&fk_h) {
                    continue;
                }
                let h0 = proj2d(dt.pts[t_host.v[0] as usize]);
                let h1 = proj2d(dt.pts[t_host.v[1] as usize]);
                let h2 = proj2d(dt.pts[t_host.v[2] as usize]);
                let den = orient2d_f64(h0, h1, h2);
                if den.abs() <= 1e-300 {
                    continue;
                }
                let b0 = orient2d_f64(h1, h2, o2d) / den;
                let b1 = orient2d_f64(h2, h0, o2d) / den;
                let b2 = 1.0 - b0 - b1;
                if b0 >= 0.05 && b1 >= 0.05 && b2 >= 0.05 {
                    let min_vd = [h0, h1, h2]
                        .iter()
                        .map(|&hv| (o2d[0] - hv[0]).hypot(o2d[1] - hv[1]))
                        .fold(f64::INFINITY, f64::min);
                    if min_vd > min_vd_tol {
                        host_pick = Some(t_host);
                        break;
                    }
                }
            }
        }
        if let Some(t_host) = host_pick {
            used_faces.insert(sorted_face(t_host.v[0], t_host.v[1], t_host.v[2]));
            picked_pts.push((o2d, 0.35 * r));
            out.push(CompSteinerPick::Face(t_host, lift2d(o2d)));
            continue;
        }

        // 2. Otherwise bisect an internal chord of `t` (longest first) clear of boundary segments.
        let mut chord_cands: [(f64, [u32; 2]); 3] = [
            (
                dist3(dt.pts[t.v[0] as usize], dt.pts[t.v[1] as usize]),
                sorted_edge(t.v[0], t.v[1]),
            ),
            (
                dist3(dt.pts[t.v[1] as usize], dt.pts[t.v[2] as usize]),
                sorted_edge(t.v[1], t.v[2]),
            ),
            (
                dist3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
                sorted_edge(t.v[2], t.v[0]),
            ),
        ];
        chord_cands.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        let mut picked_chord = false;
        for (elen, ek) in chord_cands {
            if elen <= min_vd_tol || !elen.is_finite() {
                continue;
            }
            let Some(inc) = edge_tris.get(&ek) else {
                continue;
            };
            if inc.len() != 2 {
                continue;
            }
            let (t1, t2) = (inc[0], inc[1]);
            let fk1 = sorted_face(t1.v[0], t1.v[1], t1.v[2]);
            let fk2 = sorted_face(t2.v[0], t2.v[1], t2.v[2]);
            if fk1 == fk2 || used_faces.contains(&fk1) || used_faces.contains(&fk2) {
                continue;
            }
            let pa = dt.pts[ek[0] as usize];
            let pb = dt.pts[ek[1] as usize];
            let mid = [
                0.5 * (pa[0] + pb[0]),
                0.5 * (pa[1] + pb[1]),
                0.5 * (pa[2] + pb[2]),
            ];
            let m2d = proj2d(mid);
            let clear_bnd = bnd_segs
                .iter()
                .all(|&(a, b, seg_len)| dist_to_seg_2d(m2d, a, b) > 0.12 * seg_len);
            let sep_ok = picked_pts
                .iter()
                .all(|&(pp, sep)| (m2d[0] - pp[0]).hypot(m2d[1] - pp[1]) >= sep);
            if clear_bnd && sep_ok {
                used_faces.insert(fk1);
                used_faces.insert(fk2);
                picked_pts.push((m2d, 0.35 * elen));
                out.push(CompSteinerPick::Chord(ek, t1, t2, mid));
                picked_chord = true;
                break;
            }
        }
        if picked_chord {
            continue;
        }

        // 3. Fallback: triangle centroid of `t`.
        let p0 = dt.pts[t.v[0] as usize];
        let p1 = dt.pts[t.v[1] as usize];
        let p2 = dt.pts[t.v[2] as usize];
        let cen = [
            (p0[0] + p1[0] + p2[0]) / 3.0,
            (p0[1] + p1[1] + p2[1]) / 3.0,
            (p0[2] + p1[2] + p2[2]) / 3.0,
        ];
        let cen2d = proj2d(cen);
        let min_vd = [p0, p1, p2]
            .iter()
            .map(|&pv| dist3(cen, pv))
            .fold(f64::INFINITY, f64::min);
        let sep_ok = picked_pts
            .iter()
            .all(|&(pp, _)| (cen2d[0] - pp[0]).hypot(cen2d[1] - pp[1]) >= 0.25 * r);
        if min_vd > min_vd_tol && sep_ok {
            used_faces.insert(fk);
            picked_pts.push((cen2d, 0.25 * r));
            out.push(CompSteinerPick::Face(t, cen));
        }
    }
    out
}

/// Checks whether a multi-triangle planar component `comp` already has a conforming coplanar
/// triangulation present in `dt` (for example after 2-3/4-4/3-2 flips or Lawson chord changes
/// during earlier recovery) and returns those existing `dt` faces oriented with `+n_unit`.
fn harvest_existing_dt_faces_for_comp(
    dt: &Delaunay3,
    vert_tets: &[Vec<u32>],
    comp: &[PlcTri3],
    diag: f64,
) -> Option<Vec<[u32; 3]>> {
    if comp.len() < 2 {
        return None;
    }
    let mut best_tri = comp[0];
    let mut best_n = [0.0f64; 3];
    let mut best_n2 = -1.0f64;
    for &t in comp {
        let tn = cross3(
            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
        );
        let n2 = dot3(tn, tn);
        if n2 > best_n2 {
            best_n2 = n2;
            best_n = tn;
            best_tri = t;
        }
    }
    if best_n2 <= 1e-60 {
        return None;
    }
    let n_len = best_n2.sqrt();
    let n_unit = [best_n[0] / n_len, best_n[1] / n_len, best_n[2] / n_len];
    let p0 = dt.pts[best_tri.v[0] as usize];
    let seed_ax = if n_unit[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = cross3(n_unit, seed_ax);
    let u_len = dot3(u_raw, u_raw).sqrt();
    if u_len <= 1e-30 {
        return None;
    }
    let u_ax = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
    let v_ax = cross3(n_unit, u_ax);
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0);
        [dot3(d, u_ax), dot3(d, v_ax)]
    };

    let mut comp_2d: Vec<([f64; 2], [f64; 2], [f64; 2])> = Vec::with_capacity(comp.len());
    let mut comp_area = 0.0f64;
    let mut comp_verts: BTreeSet<u32> = BTreeSet::new();
    let mut e_comp: BTreeSet<[u32; 2]> = BTreeSet::new();
    let plane_tol = 1e-5 * diag;

    for &t in comp {
        let mut tv = t.v;
        for &vi in &tv {
            if Delaunay3::is_super(vi) {
                return None;
            }
            if dot3(sub3(dt.pts[vi as usize], p0), n_unit).abs() > plane_tol {
                return None;
            }
            comp_verts.insert(vi);
        }
        let tn = cross3(
            sub3(dt.pts[tv[1] as usize], dt.pts[tv[0] as usize]),
            sub3(dt.pts[tv[2] as usize], dt.pts[tv[0] as usize]),
        );
        if dot3(tn, n_unit) < 0.0 {
            tv.swap(1, 2);
        }
        let q0 = proj2d(dt.pts[tv[0] as usize]);
        let q1 = proj2d(dt.pts[tv[1] as usize]);
        let q2 = proj2d(dt.pts[tv[2] as usize]);
        comp_area += 0.5 * orient2d_f64(q0, q1, q2).abs();
        comp_2d.push((q0, q1, q2));
        for ek in [
            sorted_edge(tv[0], tv[1]),
            sorted_edge(tv[1], tv[2]),
            sorted_edge(tv[2], tv[0]),
        ] {
            if !e_comp.remove(&ek) {
                e_comp.insert(ek);
            }
        }
    }
    if comp_area <= 1e-30 || e_comp.is_empty() {
        return None;
    }

    let mut seen_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut matched: Vec<[u32; 3]> = Vec::new();
    let mut matched_area = 0.0f64;
    let mut e_harv: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut used_verts: BTreeSet<u32> = BTreeSet::new();
    let min_face_area = 1e-12 * comp_area;

    for &v in &comp_verts {
        for &ti in &vert_tets[v as usize] {
            let t = dt.tets[ti as usize];
            if !t.alive {
                continue;
            }
            for f in OUTWARD_FACE {
                let mut fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                if !fv.iter().all(|u| comp_verts.contains(u)) {
                    continue;
                }
                let fk = sorted_face(fv[0], fv[1], fv[2]);
                if !seen_faces.insert(fk) {
                    continue;
                }
                let p_a = dt.pts[fv[0] as usize];
                let p_b = dt.pts[fv[1] as usize];
                let p_c = dt.pts[fv[2] as usize];
                if dot3(sub3(p_a, p0), n_unit).abs() > plane_tol
                    || dot3(sub3(p_b, p0), n_unit).abs() > plane_tol
                    || dot3(sub3(p_c, p0), n_unit).abs() > plane_tol
                {
                    continue;
                }
                if dot3(cross3(sub3(p_b, p_a), sub3(p_c, p_a)), n_unit) < 0.0 {
                    fv.swap(1, 2);
                }
                let q0 = proj2d(dt.pts[fv[0] as usize]);
                let q1 = proj2d(dt.pts[fv[1] as usize]);
                let q2 = proj2d(dt.pts[fv[2] as usize]);
                let area = 0.5 * orient2d_f64(q0, q1, q2);
                if area <= min_face_area {
                    continue;
                }
                let qc = [(q0[0] + q1[0] + q2[0]) / 3.0, (q0[1] + q1[1] + q2[1]) / 3.0];
                let m01 = [0.5 * (q0[0] + q1[0]), 0.5 * (q0[1] + q1[1])];
                let m12 = [0.5 * (q1[0] + q2[0]), 0.5 * (q1[1] + q2[1])];
                let m20 = [0.5 * (q2[0] + q0[0]), 0.5 * (q2[1] + q0[1])];
                let all_inside = [qc, m01, m12, m20].iter().all(|&pt| {
                    comp_2d
                        .iter()
                        .any(|&(a, b, c)| point_in_tri_2d(pt, a, b, c))
                });
                if !all_inside {
                    continue;
                }
                matched_area += area;
                matched.push(fv);
                for &vi in &fv {
                    used_verts.insert(vi);
                }
                for ek in [
                    sorted_edge(fv[0], fv[1]),
                    sorted_edge(fv[1], fv[2]),
                    sorted_edge(fv[2], fv[0]),
                ] {
                    if !e_harv.remove(&ek) {
                        e_harv.insert(ek);
                    }
                }
            }
        }
    }

    if !matched.is_empty()
        && (matched_area - comp_area).abs() <= 1e-3 * comp_area
        && e_harv == e_comp
        && used_verts == comp_verts
    {
        Some(matched)
    } else {
        None
    }
}

/// Recovers a planar component of missing triangles `patch_tris` directly via Hang Si's Cavity
/// Re-triangulation without splitting existing boundary edges (`0` cascading Steiner splits).
/// Returns `Some(oriented_patch)` (possibly Lawson-flipped internally when `patch_tris.len() >= 2`).
fn recover_cavity_for_patch(
    dt: &mut Delaunay3,
    vert_tets: &mut Vec<Vec<u32>>,
    patch_tris: &[PlcTri3],
    recovered_faces: &BTreeSet<[u32; 3]>,
    steiner_fac: &mut usize,
    diag: f64,
) -> Option<Vec<[u32; 3]>> {
    if patch_tris.is_empty() {
        return Some(Vec::new());
    }
    let mut best_tri = patch_tris[0];
    let mut best_n = [0.0; 3];
    let mut best_n2 = -1.0f64;
    for &t in patch_tris {
        let n = cross3(
            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
        );
        let n2 = dot3(n, n);
        if n2 > best_n2 {
            best_n2 = n2;
            best_n = n;
            best_tri = t;
        }
    }
    if best_n2 <= 1e-300 {
        return None;
    }
    let n_len = best_n2.sqrt();
    let n_unit = [best_n[0] / n_len, best_n[1] / n_len, best_n[2] / n_len];
    let p_ref = [
        dt.pts[best_tri.v[0] as usize],
        dt.pts[best_tri.v[1] as usize],
        dt.pts[best_tri.v[2] as usize],
    ];
    let p0 = p_ref[0];
    let seed_ax = if n_unit[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = cross3(n_unit, seed_ax);
    let u_len = dot3(u_raw, u_raw).sqrt();
    let u_ax = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
    let v_ax = cross3(n_unit, u_ax);
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0);
        [dot3(d, u_ax), dot3(d, v_ax)]
    };

    let mut patch_2d: Vec<[[f64; 2]; 3]> = Vec::with_capacity(patch_tris.len());
    let mut p_verts: BTreeSet<u32> = BTreeSet::new();
    let mut oriented_patch: Vec<[u32; 3]> = Vec::with_capacity(patch_tris.len());
    let mut plo = [f64::INFINITY; 2];
    let mut phi = [f64::NEG_INFINITY; 2];
    for &t in patch_tris {
        let mut tv = t.v;
        let tn = cross3(
            sub3(dt.pts[tv[1] as usize], dt.pts[tv[0] as usize]),
            sub3(dt.pts[tv[2] as usize], dt.pts[tv[0] as usize]),
        );
        if dot3(tn, n_unit) < 0.0 {
            tv.swap(1, 2);
        }
        oriented_patch.push(tv);
    }
    lawson_flip_2d_patch(&mut oriented_patch, &dt.pts, &proj2d);
    for &tv in &oriented_patch {
        p_verts.extend(tv.iter().copied());
        let q = tv.map(|v| proj2d(dt.pts[v as usize]));
        for qp in &q {
            plo[0] = plo[0].min(qp[0]);
            plo[1] = plo[1].min(qp[1]);
            phi[0] = phi[0].max(qp[0]);
            phi[1] = phi[1].max(qp[1]);
        }
        patch_2d.push(q);
    }

    let side_thresh = 1e-7 * diag;
    let vertex_side = |v: u32| -> i8 {
        if p_verts.contains(&v) {
            return 0;
        }
        let pv = dt.pts[v as usize];
        let d = dot3(sub3(pv, p0), n_unit);
        if d > side_thresh {
            return 1;
        }
        if d < -side_thresh {
            return -1;
        }
        let o = tet_orient(p_ref[0], p_ref[1], p_ref[2], pv);
        if o > 0.0 {
            1
        } else if o < 0.0 {
            -1
        } else {
            0
        }
    };

    let tet_pierces = |ti: u32| -> bool {
        let t = dt.tets[ti as usize];
        if !t.alive {
            return false;
        }
        let s = t.v.map(&vertex_side);
        let has_pos = s.iter().any(|&x| x > 0);
        let has_neg = s.iter().any(|&x| x < 0);
        if !has_pos || !has_neg {
            // Check for unrecovered coplanar DT face lying directly on the plane (`3` zero vertices).
            let zeros: Vec<u32> =
                t.v.iter()
                    .zip(s.iter())
                    .filter_map(|(&v, &sv)| (sv == 0).then_some(v))
                    .collect();
            if zeros.len() == 3 {
                let fk = sorted_face(zeros[0], zeros[1], zeros[2]);
                if !recovered_faces.contains(&fk) {
                    let tri2 = [
                        proj2d(dt.pts[zeros[0] as usize]),
                        proj2d(dt.pts[zeros[1] as usize]),
                        proj2d(dt.pts[zeros[2] as usize]),
                    ];
                    return patch_2d.iter().any(|&pt| tris_overlap_open_2d(tri2, pt));
                }
            }
            return false;
        }
        let mut poly2d: Vec<[f64; 2]> = Vec::with_capacity(4);
        for (&v, &sv) in t.v.iter().zip(s.iter()) {
            if sv == 0 {
                poly2d.push(proj2d(dt.pts[v as usize]));
            }
        }
        for &(i, j) in &TET_EDGES {
            if s[i] * s[j] < 0 {
                let pa = dt.pts[t.v[i] as usize];
                let pb = dt.pts[t.v[j] as usize];
                let da = dot3(sub3(pa, p0), n_unit);
                let db = dot3(sub3(pb, p0), n_unit);
                let u = (da / (da - db)).clamp(0.0, 1.0);
                let px = [
                    pa[0] + u * (pb[0] - pa[0]),
                    pa[1] + u * (pb[1] - pa[1]),
                    pa[2] + u * (pb[2] - pa[2]),
                ];
                poly2d.push(proj2d(px));
            }
        }
        if poly2d.len() < 3 {
            return false;
        }
        let mut slo = [f64::INFINITY; 2];
        let mut shi = [f64::NEG_INFINITY; 2];
        for &qp in &poly2d {
            slo[0] = slo[0].min(qp[0]);
            slo[1] = slo[1].min(qp[1]);
            shi[0] = shi[0].max(qp[0]);
            shi[1] = shi[1].max(qp[1]);
        }
        if shi[0] < plo[0] || phi[0] < slo[0] || shi[1] < plo[1] || phi[1] < slo[1] {
            return false;
        }
        if poly2d.len() == 4 {
            let cx = 0.25 * (poly2d[0][0] + poly2d[1][0] + poly2d[2][0] + poly2d[3][0]);
            let cy = 0.25 * (poly2d[0][1] + poly2d[1][1] + poly2d[2][1] + poly2d[3][1]);
            poly2d.sort_by(|a, b| {
                (a[1] - cy)
                    .atan2(a[0] - cx)
                    .total_cmp(&(b[1] - cy).atan2(b[0] - cx))
            });
            let t0 = [poly2d[0], poly2d[1], poly2d[2]];
            let t1 = [poly2d[0], poly2d[2], poly2d[3]];
            patch_2d
                .iter()
                .any(|&pt| tris_overlap_open_2d(t0, pt) || tris_overlap_open_2d(t1, pt))
        } else {
            let t0 = [poly2d[0], poly2d[1], poly2d[2]];
            patch_2d.iter().any(|&pt| tris_overlap_open_2d(t0, pt))
        }
    };

    let mut cav: BTreeSet<u32> = BTreeSet::new();
    let mut bfs: VecDeque<u32> = VecDeque::new();
    for &v in &p_verts {
        if let Some(ts) = vert_tets.get(v as usize) {
            for &ti in ts {
                if !cav.contains(&ti) && tet_pierces(ti) {
                    cav.insert(ti);
                    bfs.push_back(ti);
                }
            }
        }
    }
    while let Some(ti) = bfs.pop_front() {
        if cav.len() > 2048 {
            return None;
        }
        let t = dt.tets[ti as usize];
        for k in 0..4 {
            let nb = t.nb[k];
            if nb == NONE || cav.contains(&nb) || !dt.tets[nb as usize].alive {
                continue;
            }
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            if recovered_faces.contains(&fk) {
                continue;
            }
            if tet_pierces(nb) {
                cav.insert(nb);
                bfs.push_back(nb);
            }
        }
    }
    if cav.is_empty() {
        return None;
    }

    let mut b_pos: Vec<[u32; 3]> = Vec::new();
    let mut b_neg: Vec<[u32; 3]> = Vec::new();
    let mut old_vol = 0.0f64;
    let mut pinch_ok = false;

    for _pinch_iter in 0..64 {
        // Hang Si straddle expansion: absorb unrecovered neighbors across any straddling boundary face
        // until `∂cav` separates cleanly into `+` and `-` half-shells without straddling faces.
        loop {
            if cav.len() > 2048 {
                return None;
            }
            let mut to_add: Vec<u32> = Vec::new();
            let mut hit_blocked = false;
            for &ti in &cav {
                let t = dt.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb != NONE && cav.contains(&nb) {
                        continue;
                    }
                    let f = OUTWARD_FACE[k];
                    let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                    let s0 = vertex_side(fv[0]);
                    let s1 = vertex_side(fv[1]);
                    let s2 = vertex_side(fv[2]);
                    let min_s = s0.min(s1).min(s2);
                    let max_s = s0.max(s1).max(s2);
                    if min_s < 0 && max_s > 0 {
                        let fk = sorted_face(fv[0], fv[1], fv[2]);
                        if nb == NONE
                            || !dt.tets[nb as usize].alive
                            || recovered_faces.contains(&fk)
                        {
                            hit_blocked = true;
                            break;
                        }
                        to_add.push(nb);
                    } else if min_s == 0 && max_s == 0 && nb != NONE && dt.tets[nb as usize].alive {
                        let fk = sorted_face(fv[0], fv[1], fv[2]);
                        if !recovered_faces.contains(&fk) {
                            let tri2 = [
                                proj2d(dt.pts[fv[0] as usize]),
                                proj2d(dt.pts[fv[1] as usize]),
                                proj2d(dt.pts[fv[2] as usize]),
                            ];
                            if patch_2d.iter().any(|&pt| tris_overlap_open_2d(tri2, pt)) {
                                to_add.push(nb);
                            }
                        }
                    }
                }
                if hit_blocked {
                    break;
                }
            }
            if hit_blocked {
                return None;
            }
            if to_add.is_empty() {
                break;
            }
            for nb in to_add {
                cav.insert(nb);
            }
        }
        if cav.len() > 2048 {
            return None;
        }

        b_pos.clear();
        b_neg.clear();
        old_vol = 0.0f64;
        let mut bnd_pos_dir: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
        let mut bnd_neg_dir: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
        for &ti in &cav {
            let t = dt.tets[ti as usize];
            old_vol += tet_det6_f64(
                dt.pts[t.v[0] as usize],
                dt.pts[t.v[1] as usize],
                dt.pts[t.v[2] as usize],
                dt.pts[t.v[3] as usize],
            );
            for k in 0..4 {
                let nb = t.nb[k];
                let f = OUTWARD_FACE[k];
                let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                if nb != NONE && cav.contains(&nb) {
                    if recovered_faces.contains(&sorted_face(fv[0], fv[1], fv[2])) {
                        return None;
                    }
                    continue;
                }
                let s0 = vertex_side(fv[0]);
                let s1 = vertex_side(fv[1]);
                let s2 = vertex_side(fv[2]);
                let min_s = s0.min(s1).min(s2);
                let max_s = s0.max(s1).max(s2);
                if min_s < 0 && max_s > 0 {
                    return None;
                }
                let push_pos = if min_s == 0 && max_s == 0 {
                    let opp_s = vertex_side(t.v[k]);
                    if opp_s > 0 {
                        true
                    } else if opp_s < 0 {
                        false
                    } else {
                        let fn_ = cross3(
                            sub3(dt.pts[fv[1] as usize], dt.pts[fv[0] as usize]),
                            sub3(dt.pts[fv[2] as usize], dt.pts[fv[0] as usize]),
                        );
                        let d_fn = dot3(fn_, n_unit);
                        if d_fn < 0.0 {
                            true
                        } else if d_fn > 0.0 {
                            false
                        } else {
                            return None;
                        }
                    }
                } else {
                    max_s > 0
                };
                if push_pos {
                    b_pos.push(fv);
                    for m in 0..3 {
                        bnd_pos_dir
                            .entry((fv[m], fv[(m + 1) % 3]))
                            .or_default()
                            .push(ti);
                    }
                } else {
                    b_neg.push(fv);
                    for m in 0..3 {
                        bnd_neg_dir
                            .entry((fv[m], fv[(m + 1) % 3]))
                            .or_default()
                            .push(ti);
                    }
                }
            }
        }
        if b_pos.is_empty() || b_neg.is_empty() {
            return None;
        }

        let find_best_arc = |pa: u32, pb: u32, seed_ti: u32, side_req: i8| -> Option<Vec<u32>> {
            let star = dt.edge_star(pa, pb, seed_ti)?;
            let mut best_arc: Option<Vec<u32>> = None;
            let mut i = 0usize;
            while i < star.len() {
                if cav.contains(&star[i]) {
                    i += 1;
                    continue;
                }
                let start = i;
                while i < star.len() && !cav.contains(&star[i]) {
                    i += 1;
                }
                let arc = star[start..i].to_vec();
                if cav.len() + arc.len() > 2048 {
                    continue;
                }
                let arc_valid = arc.iter().all(|&ati| {
                    let at = dt.tets[ati as usize];
                    if side_req != 0
                        && !at.v.iter().all(|&v| {
                            let s = vertex_side(v);
                            (side_req > 0 && s >= 0) || (side_req < 0 && s <= 0)
                        })
                    {
                        return false;
                    }
                    (0..4).all(|ak| {
                        let anb = at.nb[ak];
                        if anb != NONE && (cav.contains(&anb) || arc.contains(&anb)) {
                            let af = OUTWARD_FACE[ak];
                            let fk = sorted_face(at.v[af[0]], at.v[af[1]], at.v[af[2]]);
                            !recovered_faces.contains(&fk)
                        } else {
                            true
                        }
                    })
                });
                if arc_valid && best_arc.as_ref().is_none_or(|prev| arc.len() < prev.len()) {
                    best_arc = Some(arc);
                }
            }
            best_arc
        };

        let chosen_arc: Option<Vec<u32>> = if let Some((&(pa, pb), inc_list)) = bnd_pos_dir
            .iter()
            .chain(bnd_neg_dir.iter())
            .find(|(_, v)| v.len() > 1)
        {
            let arc = find_best_arc(pa, pb, inc_list[0], 0)?;
            Some(arc)
        } else {
            let mut open_verts: BTreeSet<u32> = BTreeSet::new();
            for &(a, b) in bnd_pos_dir.keys() {
                if !bnd_pos_dir.contains_key(&(b, a)) {
                    open_verts.insert(a);
                    open_verts.insert(b);
                }
            }
            for &(a, b) in bnd_neg_dir.keys() {
                if !bnd_neg_dir.contains_key(&(b, a)) {
                    open_verts.insert(a);
                    open_verts.insert(b);
                }
            }
            bnd_pos_dir
                .iter()
                .filter(|(&(a, b), _)| {
                    a < b
                        && bnd_pos_dir.contains_key(&(b, a))
                        && vertex_side(a) == 0
                        && vertex_side(b) == 0
                        && ((p_verts.contains(&a) && p_verts.contains(&b))
                            || (open_verts.contains(&a) && open_verts.contains(&b)))
                })
                .map(|(&(a, b), inc_list)| (a, b, inc_list[0], 1i8))
                .chain(
                    bnd_neg_dir
                        .iter()
                        .filter(|(&(a, b), _)| {
                            a < b
                                && bnd_neg_dir.contains_key(&(b, a))
                                && vertex_side(a) == 0
                                && vertex_side(b) == 0
                                && ((p_verts.contains(&a) && p_verts.contains(&b))
                                    || (open_verts.contains(&a) && open_verts.contains(&b)))
                        })
                        .map(|(&(a, b), inc_list)| (a, b, inc_list[0], -1i8)),
                )
                .find_map(|(pa, pb, seed_ti, side_req)| find_best_arc(pa, pb, seed_ti, side_req))
        };

        let Some(arc) = chosen_arc else {
            pinch_ok = true;
            break;
        };
        for ati in arc {
            cav.insert(ati);
        }
    }
    if !pinch_ok {
        return None;
    }

    let mut bnd_faces: HashMap<[u32; 3], [u32; 3]> =
        HashMap::with_capacity(b_pos.len() + b_neg.len());
    for &bf in b_pos.iter().chain(b_neg.iter()) {
        if bnd_faces
            .insert(sorted_face(bf[0], bf[1], bf[2]), bf)
            .is_some()
        {
            return None;
        }
    }

    let open_dir_edges = |faces: &[[u32; 3]]| -> Option<BTreeSet<(u32, u32)>> {
        let mut counts: HashMap<(u32, u32), usize> = HashMap::with_capacity(faces.len() * 3);
        for &f in faces {
            for k in 0..3 {
                let c = counts.entry((f[k], f[(k + 1) % 3])).or_insert(0);
                *c += 1;
                if *c > 1 {
                    return None;
                }
            }
        }
        let open: BTreeSet<(u32, u32)> = counts
            .iter()
            .filter_map(|(&(a, b), &c)| (c == 1 && !counts.contains_key(&(b, a))).then_some((a, b)))
            .collect();
        Some(open)
    };
    let e_pos = open_dir_edges(&b_pos)?;
    let e_neg = open_dir_edges(&b_neg)?;
    if e_pos.len() != e_neg.len() || e_pos.iter().any(|&(u, v)| !e_neg.contains(&(v, u))) {
        return None;
    }

    let mut rem_dir = e_pos;
    for &tv in &oriented_patch {
        for k in 0..3 {
            let (a, b) = (tv[k], tv[(k + 1) % 3]);
            if !rem_dir.remove(&(a, b)) && !rem_dir.insert((b, a)) {
                return None;
            }
        }
    }
    let mut mid_tris = oriented_patch.clone();
    if !rem_dir.is_empty() {
        let plane_eps = 1e-5 * diag;
        let mut out_next: BTreeMap<u32, u32> = BTreeMap::new();
        let mut in_deg: HashMap<u32, usize> = HashMap::new();
        for &(a, b) in &rem_dir {
            if dot3(sub3(dt.pts[a as usize], p0), n_unit).abs() > plane_eps
                || dot3(sub3(dt.pts[b as usize], p0), n_unit).abs() > plane_eps
            {
                return None;
            }
            if out_next.insert(a, b).is_some() {
                return None;
            }
            *in_deg.entry(b).or_insert(0) += 1;
        }
        if out_next.len() != in_deg.len() || out_next.keys().any(|v| in_deg.get(v) != Some(&1)) {
            return None;
        }
        let mut vis_v: BTreeSet<u32> = BTreeSet::new();
        let area_min = 1e-20 * diag * diag;
        let mut filler_tris: Vec<[u32; 3]> = Vec::new();
        for &start in out_next.keys() {
            if vis_v.contains(&start) {
                continue;
            }
            let mut poly: Vec<u32> = Vec::new();
            let mut cur = start;
            while vis_v.insert(cur) {
                poly.push(cur);
                let nx = *out_next.get(&cur)?;
                cur = nx;
            }
            if cur != start || poly.len() < 3 {
                return None;
            }
            let p_ref2 = proj2d(dt.pts[poly[0] as usize]);
            let mut area2 = 0.0f64;
            for i in 1..(poly.len() - 1) {
                area2 += orient2d_f64(
                    p_ref2,
                    proj2d(dt.pts[poly[i] as usize]),
                    proj2d(dt.pts[poly[i + 1] as usize]),
                );
            }
            if !(area2 > area_min && area2.is_finite()) {
                return None;
            }
            while poly.len() > 3 {
                let m = poly.len();
                let mut clipped = false;
                for i in 0..m {
                    let prev = poly[(i + m - 1) % m];
                    let curr = poly[i];
                    let next = poly[(i + 1) % m];
                    let q_prev = proj2d(dt.pts[prev as usize]);
                    let q_curr = proj2d(dt.pts[curr as usize]);
                    let q_next = proj2d(dt.pts[next as usize]);
                    if orient2d_f64(q_prev, q_curr, q_next) <= 0.0 {
                        continue;
                    }
                    let has_inside = poly.iter().any(|&w| {
                        w != prev
                            && w != curr
                            && w != next
                            && point_in_tri_2d_strict(
                                proj2d(dt.pts[w as usize]),
                                q_prev,
                                q_curr,
                                q_next,
                                -1e-9,
                            )
                    });
                    if has_inside {
                        continue;
                    }
                    filler_tris.push([prev, curr, next]);
                    poly.remove(i);
                    clipped = true;
                    break;
                }
                if !clipped {
                    return None;
                }
            }
            if orient2d_f64(
                proj2d(dt.pts[poly[0] as usize]),
                proj2d(dt.pts[poly[1] as usize]),
                proj2d(dt.pts[poly[2] as usize]),
            ) <= 0.0
            {
                return None;
            }
            filler_tris.push([poly[0], poly[1], poly[2]]);
        }
        for &ft in &filler_tris {
            let f2 = ft.map(|v| proj2d(dt.pts[v as usize]));
            if patch_2d.iter().any(|&pt| tris_overlap_open_2d(f2, pt)) {
                return None;
            }
        }
        mid_tris.extend(filler_tris);
    }

    let mut shell_pos = b_pos;
    let mut shell_neg = b_neg;
    for &tv in &mid_tris {
        shell_pos.push([tv[0], tv[2], tv[1]]);
        shell_neg.push(tv);
    }

    let is_closed_manifold = |shell: &[[u32; 3]]| -> bool {
        let mut dir_counts: HashMap<(u32, u32), usize> = HashMap::with_capacity(shell.len() * 3);
        for &f in shell {
            for k in 0..3 {
                *dir_counts.entry((f[k], f[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        dir_counts
            .iter()
            .all(|(&(a, b), &c)| c == 1 && dir_counts.get(&(b, a)) == Some(&1))
    };
    if !is_closed_manifold(&shell_pos) || !is_closed_manifold(&shell_neg) {
        return None;
    }

    let pts_checkpoint = dt.pts.len();
    let steiner_checkpoint = *steiner_fac;
    let Some(mut all_new) = tetrahedralize_cavity_shell(&mut dt.pts, &shell_pos, steiner_fac)
    else {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    };
    let Some(tets_neg) = tetrahedralize_cavity_shell(&mut dt.pts, &shell_neg, steiner_fac) else {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    };
    all_new.extend(tets_neg);

    let mut new_vol = 0.0f64;
    for &tv in &all_new {
        let d6 = tet_det6_f64(
            dt.pts[tv[0] as usize],
            dt.pts[tv[1] as usize],
            dt.pts[tv[2] as usize],
            dt.pts[tv[3] as usize],
        );
        if d6 <= 0.0 {
            dt.pts.truncate(pts_checkpoint);
            *steiner_fac = steiner_checkpoint;
            return None;
        }
        new_vol += d6;
    }
    if (new_vol - old_vol).abs() > 1e-5 * old_vol.abs().max(1e-30) {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    }

    let mut face_occs: HashMap<[u32; 3], Vec<[u32; 3]>> = HashMap::with_capacity(all_new.len() * 2);
    for &tv in &all_new {
        for k in 0..4 {
            let f = OUTWARD_FACE[k];
            let fv = [tv[f[0]], tv[f[1]], tv[f[2]]];
            face_occs
                .entry(sorted_face(fv[0], fv[1], fv[2]))
                .or_default()
                .push(fv);
        }
    }
    let mut matched_bnd = 0usize;
    let mut topo_ok = true;
    for (fk, occs) in &face_occs {
        match occs.len() {
            1 => {
                if let Some(&bf) = bnd_faces.get(fk) {
                    if !same_cyclic_face(occs[0], bf) {
                        topo_ok = false;
                        break;
                    }
                    matched_bnd += 1;
                } else {
                    topo_ok = false;
                    break;
                }
            }
            2 => {
                if bnd_faces.contains_key(fk) || same_cyclic_face(occs[0], occs[1]) {
                    topo_ok = false;
                    break;
                }
            }
            _ => {
                topo_ok = false;
                break;
            }
        }
    }
    if topo_ok {
        if matched_bnd != bnd_faces.len() {
            topo_ok = false;
        } else {
            for &tv in &oriented_patch {
                let fk = sorted_face(tv[0], tv[1], tv[2]);
                if face_occs.get(&fk).is_none_or(|v| v.len() != 2) {
                    topo_ok = false;
                    break;
                }
            }
        }
    }
    if !topo_ok {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    }

    let cav_vec: Vec<u32> = cav.into_iter().collect();
    let first_new = dt.tets.len();
    if !dt.replace_submesh(&cav_vec, &all_new) {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    }
    vert_tets.resize_with(dt.pts.len(), Vec::new);
    for ti in first_new..dt.tets.len() {
        let tid = ti as u32;
        for &v in &dt.tets[ti].v {
            vert_tets[v as usize].push(tid);
        }
    }
    Some(oriented_patch)
}

// ============================================================================
// 4. Main Entry Point: `tetrahedralize_plc`
// ============================================================================

/// Tetrahedralizes a 3D Piecewise Linear Complex [`PlcInput3`] using exact-predicate Bowyer–Watson,
/// constrained segment & facet recovery, multi-region BFS flood-fill (preserving zero-thickness
/// `is_sheet` facets), and constrained interior Delaunay refinement (`F2.1`).
pub fn tetrahedralize_plc(plc: &PlcInput3, opts: &Cdt3dOptions) -> Result<Cdt3dOutput, String> {
    if plc.verts.len() < 4 || plc.tris.is_empty() {
        return Err("cdt3d: PLC requires at least 4 vertices and 1 surface triangle".into());
    }
    if !(opts.max_radius_edge_ratio >= 1.0 && opts.max_radius_edge_ratio.is_finite()) {
        return Err("cdt3d: max_radius_edge_ratio must be finite and >= 1.0".into());
    }
    if let Some(h) = opts.max_edge_len {
        if !(h > 0.0 && h.is_finite()) {
            return Err("cdt3d: max_edge_len must be finite and positive".into());
        }
    }

    let orig_n_in = plc.verts.len();
    let mut input_pts = plc.verts.clone();
    for (i, p) in input_pts.iter().enumerate() {
        if !p.iter().all(|x| x.is_finite()) {
            return Err(format!("cdt3d: non-finite coordinate at vertex {i}"));
        }
    }
    for c in &plc.corners {
        if (c.v as usize) >= orig_n_in {
            return Err(format!(
                "cdt3d: corner vertex {} out of bounds ({orig_n_in})",
                c.v
            ));
        }
        if c.p_exact.iter().all(|x| x.is_finite()) {
            input_pts[c.v as usize] = c.p_exact;
        }
    }
    for (ti, t) in plc.tris.iter().enumerate() {
        if t.v.iter().any(|&v| (v as usize) >= orig_n_in) {
            return Err(format!(
                "cdt3d: triangle {ti} vertex out of bounds ({orig_n_in})"
            ));
        }
        if t.v[0] == t.v[1] || t.v[1] == t.v[2] || t.v[2] == t.v[0] {
            return Err(format!(
                "cdt3d: triangle {ti} has duplicate vertex {:?}",
                t.v
            ));
        }
    }
    for (ci, cr) in plc.creases.iter().enumerate() {
        if (cr.v[0] as usize) >= orig_n_in || (cr.v[1] as usize) >= orig_n_in || cr.v[0] == cr.v[1]
        {
            return Err(format!("cdt3d: invalid crease edge {ci}: {:?}", cr.v));
        }
    }

    let mut work_tris = plc.tris.clone();
    let mut work_creases = plc.creases.clone();
    subdivide_plc_long_edges(&mut input_pts, &mut work_tris, &mut work_creases, plc, opts);
    let n_in = input_pts.len();

    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &input_pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let diag = dist3(lo, hi);
    if !(diag > 0.0 && diag.is_finite()) {
        return Err("cdt3d: degenerate zero-extent PLC bounding box".into());
    }
    let inv_span = [
        if hi[0] > lo[0] {
            1.0 / (hi[0] - lo[0])
        } else {
            0.0
        },
        if hi[1] > lo[1] {
            1.0 / (hi[1] - lo[1])
        } else {
            0.0
        },
        if hi[2] > lo[2] {
            1.0 / (hi[2] - lo[2])
        } else {
            0.0
        },
    ];

    // Stage 1: Deterministic Morton-ordered Bowyer–Watson over all input PLC vertices.
    let mut dt = Delaunay3::new(lo, hi);
    // Input vertex `i` sits at internal index `4 + i`.
    dt.pts.extend_from_slice(&input_pts);
    let mut order: Vec<(u32, usize)> = (0..n_in)
        .map(|i| (morton3(input_pts[i], lo, inv_span), i))
        .collect();
    order.sort_unstable();
    for (step, &(_, i)) in order.iter().enumerate() {
        if step.is_multiple_of(1024) {
            crate::progress::check()?;
        }
        dt.insert_vertex((4 + i) as u32, None, None);
    }
    dt.compact();

    // Shift PLC triangles and creases by +4 to internal vertex indices.
    let active_tris: Vec<PlcTri3> = work_tris
        .iter()
        .map(|t| PlcTri3 {
            v: [t.v[0] + 4, t.v[1] + 4, t.v[2] + 4],
            ..*t
        })
        .collect();
    let shifted_creases: Vec<PlcCrease3> = work_creases
        .iter()
        .map(|c| PlcCrease3 {
            v: [c.v[0] + 4, c.v[1] + 4],
            ..*c
        })
        .collect();

    // Collect only true PLC feature segments (creases, boundaries, seam/sheet boundaries, and
    // non-coplanar dihedral edges), leaving coplanar interior diagonals free for Delaunay choice.
    let initial_feature_edges = classify_feature_edges(&dt.pts, &active_tris, &shifted_creases);
    let mut seg_set: BTreeSet<[u32; 2]> = initial_feature_edges.clone();

    // Identify acute vertices (vertices where two constrained segments meet at < 60 deg).
    let mut acute_verts: BTreeSet<u32> = BTreeSet::new();
    {
        let mut inc: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for &[a, b] in &seg_set {
            inc.entry(a).or_default().push(b);
            inc.entry(b).or_default().push(a);
        }
        for (v, nbs) in inc {
            let pv = dt.pts[v as usize];
            'outer: for i in 0..nbs.len() {
                let da = sub3(dt.pts[nbs[i] as usize], pv);
                let la = dot3(da, da).sqrt();
                if la <= 0.0 {
                    continue;
                }
                for j in (i + 1)..nbs.len() {
                    let db = sub3(dt.pts[nbs[j] as usize], pv);
                    let lb = dot3(db, db).sqrt();
                    if lb <= 0.0 {
                        continue;
                    }
                    if dot3(da, db) > 0.5 * la * lb {
                        acute_verts.insert(v);
                        break 'outer;
                    }
                }
            }
        }
    }

    let mut seg_children: BTreeMap<[u32; 2], u32> = BTreeMap::new();
    let mut steiner_seg = 0usize;
    let mut steiner_fac = 0usize;
    let min_seg_len = 1e-6 * diag;

    // Stage 2: Constrained segment recovery (2-3 / 4-4 flips first, then encroached-subsegment Steiner splitting).
    let orig_tris = active_tris;
    {
        let mut flip_passes = 0usize;
        let mut steiner_passes = 0usize;
        loop {
            crate::progress::check()?;
            let (vert_tets, edge_tets) = dt.build_incidence();
            let missing: Vec<[u32; 2]> = seg_set
                .iter()
                .copied()
                .filter(|e| !edge_tets.contains_key(e))
                .collect();
            if missing.is_empty() {
                break;
            }
            let mut flipped_any = false;
            let mut still_missing = Vec::new();
            for [a, b] in missing {
                if dt.try_recover_edge_23_flip(a, b, &vert_tets)
                    || dt.try_recover_edge_44_flip(a, b, &vert_tets)
                {
                    flipped_any = true;
                } else {
                    still_missing.push([a, b]);
                }
            }
            if flipped_any {
                flip_passes += 1;
                if flip_passes < 8 {
                    continue;
                }
            }
            steiner_passes += 1;
            if steiner_passes > 64 {
                break;
            }
            let mut inserted_any = false;
            for [a, b] in still_missing {
                if dist3(dt.pts[a as usize], dt.pts[b as usize]) <= min_seg_len {
                    continue;
                }
                if steiner_seg + steiner_fac >= opts.max_steiner_points {
                    return Err("cdt3d: exceeded max_steiner_points during segment recovery".into());
                }
                let mid = segment_split_point(
                    dt.pts[a as usize],
                    dt.pts[b as usize],
                    acute_verts.contains(&a),
                    acute_verts.contains(&b),
                );
                let mv = dt.pts.len() as u32;
                dt.pts.push(mid);
                if dt.insert_vertex(mv, None, None) {
                    seg_set.remove(&[a, b]);
                    seg_set.insert(sorted_edge(a, mv));
                    seg_set.insert(sorted_edge(mv, b));
                    seg_children.insert([a, b], mv);
                    steiner_seg += 1;
                    inserted_any = true;
                } else {
                    dt.pts.pop();
                }
            }
            if !inserted_any {
                break;
            }
            flip_passes = 0;
        }
    }
    dt.compact();

    // Recognize coplanar DT patches directly across non-feature edges and gather missing patches
    // without introducing chord segments into `seg_set`.
    let (mut active_tris, mut pending_patches) =
        recognize_coplanar_dt_faces(&orig_tris, &initial_feature_edges, &seg_children, &dt, diag);

    // Stage 3: Constrained facet recovery (`O(1)` 3-2 flips + Hang Si Cavity Re-triangulation).
    {
        for _flip_pass in 0..4 {
            crate::progress::check()?;
            let face_map = dt.collect_faces();
            let mut recovered_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
            let mut missing_idx = Vec::new();
            for (i, t) in active_tris.iter().enumerate() {
                let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                if face_map.contains_key(&fk) {
                    recovered_faces.insert(fk);
                } else {
                    missing_idx.push(i);
                }
            }
            if missing_idx.is_empty() {
                break;
            }
            let (_, edge_tets) = dt.build_incidence();
            let mut flipped_any = false;
            for ti in missing_idx {
                let v = active_tris[ti].v;
                if dt.try_recover_face_32_flip(v[0], v[1], v[2], &edge_tets, Some(&recovered_faces))
                {
                    flipped_any = true;
                    recovered_faces.insert(sorted_face(v[0], v[1], v[2]));
                }
            }
            if !flipped_any {
                break;
            }
        }

        for steiner_round in 0..24 {
            for _cav_pass in 0..8 {
                crate::progress::check()?;
                let face_map = dt.collect_faces();
                let mut recovered_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
                let mut missing_total = 0usize;
                for t in &active_tris {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if face_map.contains_key(&fk) {
                        recovered_faces.insert(fk);
                    } else {
                        missing_total += 1;
                    }
                }
                if missing_total == 0 {
                    break;
                }
                let (_, edge_tets) = dt.build_incidence();
                for t in &active_tris {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if !recovered_faces.contains(&fk)
                        && dt.try_recover_face_32_flip(
                            t.v[0],
                            t.v[1],
                            t.v[2],
                            &edge_tets,
                            Some(&recovered_faces),
                        )
                    {
                        recovered_faces.insert(fk);
                    }
                }
                let face_map = dt.collect_faces();
                recovered_faces.clear();
                for t in &active_tris {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if face_map.contains_key(&fk) {
                        recovered_faces.insert(fk);
                    }
                }
                let (mut vert_tets, _) = dt.build_incidence();

                let mut recovered_any = false;

                let replace_flipped_comp =
                    |list: &mut Vec<PlcTri3>, old_comp: &[PlcTri3], new_faces: &[[u32; 3]]| {
                        let old_keys: BTreeSet<[u32; 3]> = old_comp
                            .iter()
                            .map(|t| sorted_face(t.v[0], t.v[1], t.v[2]))
                            .collect();
                        let new_keys: BTreeSet<[u32; 3]> = new_faces
                            .iter()
                            .map(|v| sorted_face(v[0], v[1], v[2]))
                            .collect();
                        if old_keys != new_keys && !old_comp.is_empty() {
                            let template = old_comp[0];
                            list.retain(|t| {
                                !old_keys.contains(&sorted_face(t.v[0], t.v[1], t.v[2]))
                            });
                            for &v in new_faces {
                                list.push(PlcTri3 { v, ..template });
                            }
                        }
                    };

                for p_tris in &mut pending_patches {
                    let p_miss: Vec<PlcTri3> = p_tris
                        .iter()
                        .copied()
                        .filter(|t| !recovered_faces.contains(&sorted_face(t.v[0], t.v[1], t.v[2])))
                        .collect();
                    if p_miss.is_empty() {
                        continue;
                    }
                    for comp in group_missing_components(&p_miss) {
                        if let Some(harv_faces) =
                            harvest_existing_dt_faces_for_comp(&dt, &vert_tets, &comp, diag)
                        {
                            recovered_any = true;
                            replace_flipped_comp(&mut active_tris, &comp, &harv_faces);
                            replace_flipped_comp(p_tris, &comp, &harv_faces);
                            for &fv in &harv_faces {
                                recovered_faces.insert(sorted_face(fv[0], fv[1], fv[2]));
                            }
                            continue;
                        }
                        if let Some(new_faces) = recover_cavity_for_patch(
                            &mut dt,
                            &mut vert_tets,
                            &comp,
                            &recovered_faces,
                            &mut steiner_fac,
                            diag,
                        ) {
                            recovered_any = true;
                            replace_flipped_comp(&mut active_tris, &comp, &new_faces);
                            replace_flipped_comp(p_tris, &comp, &new_faces);
                            for &fv in &new_faces {
                                recovered_faces.insert(sorted_face(fv[0], fv[1], fv[2]));
                            }
                        } else if comp.len() > 1 {
                            for &t in &comp {
                                if recover_cavity_for_patch(
                                    &mut dt,
                                    &mut vert_tets,
                                    &[t],
                                    &recovered_faces,
                                    &mut steiner_fac,
                                    diag,
                                )
                                .is_some()
                                {
                                    recovered_any = true;
                                    recovered_faces.insert(sorted_face(t.v[0], t.v[1], t.v[2]));
                                }
                            }
                        }
                    }
                }

                // Fallback per remaining missing active triangle not yet recovered.
                for &t in &active_tris {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if recovered_faces.contains(&fk) {
                        continue;
                    }
                    if recover_cavity_for_patch(
                        &mut dt,
                        &mut vert_tets,
                        &[t],
                        &recovered_faces,
                        &mut steiner_fac,
                        diag,
                    )
                    .is_some()
                    {
                        recovered_any = true;
                        recovered_faces.insert(fk);
                    }
                }

                if !recovered_any {
                    break;
                }
            }

            let face_map = dt.collect_faces();
            let mut recovered_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
            let mut rem_miss = 0usize;
            for &t in &active_tris {
                let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                if face_map.contains_key(&fk) {
                    recovered_faces.insert(fk);
                } else {
                    rem_miss += 1;
                }
            }
            if rem_miss == 0
                || steiner_round + 1 >= 24
                || steiner_seg + steiner_fac >= opts.max_steiner_points
            {
                break;
            }

            enum SteinerCand {
                Chord {
                    p_idx: Option<usize>,
                    ek: [u32; 2],
                    t1: PlcTri3,
                    t2: PlcTri3,
                    mid: [f64; 3],
                },
                Face {
                    p_idx: Option<usize>,
                    tri: PlcTri3,
                    pt: [f64; 3],
                },
            }

            let mut handled_miss: BTreeSet<[u32; 3]> = BTreeSet::new();
            let mut candidates: Vec<SteinerCand> = Vec::new();
            let push_comp_cands =
                |out: &mut Vec<SteinerCand>, p_idx: Option<usize>, comp: &[PlcTri3]| {
                    if out.len() >= 64 {
                        return;
                    }
                    let budget = (64 - out.len()).min(6);
                    for pick in pick_circumcenter_candidates_for_comp(&dt, comp, diag, budget) {
                        match pick {
                            CompSteinerPick::Face(tri, pt) => {
                                out.push(SteinerCand::Face { p_idx, tri, pt });
                            }
                            CompSteinerPick::Chord(ek, t1, t2, mid) => {
                                out.push(SteinerCand::Chord {
                                    p_idx,
                                    ek,
                                    t1,
                                    t2,
                                    mid,
                                });
                            }
                        }
                        if out.len() >= 64 {
                            break;
                        }
                    }
                };

            for (p_idx, p_tris) in pending_patches.iter().enumerate() {
                if candidates.len() >= 64 {
                    break;
                }
                let p_miss: Vec<PlcTri3> = p_tris
                    .iter()
                    .copied()
                    .filter(|t| {
                        let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                        !recovered_faces.contains(&fk) && handled_miss.insert(fk)
                    })
                    .collect();
                if p_miss.is_empty() {
                    continue;
                }
                for comp in group_missing_components(&p_miss) {
                    push_comp_cands(&mut candidates, Some(p_idx), &comp);
                    if candidates.len() >= 64 {
                        break;
                    }
                }
            }
            let mut ungrouped_pi_by_fk: BTreeMap<[u32; 3], usize> = BTreeMap::new();
            if candidates.len() < 64 {
                let mut ungrouped_miss: Vec<PlcTri3> = Vec::new();
                for &t in &active_tris {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if !recovered_faces.contains(&fk) && handled_miss.insert(fk) {
                        ungrouped_miss.push(t);
                    }
                }
                for comp in group_missing_components(&ungrouped_miss) {
                    let before = candidates.len();
                    push_comp_cands(&mut candidates, None, &comp);
                    if candidates.len() > before {
                        let new_pi = pending_patches.len();
                        pending_patches.push(comp.clone());
                        for &t in &comp {
                            ungrouped_pi_by_fk.insert(sorted_face(t.v[0], t.v[1], t.v[2]), new_pi);
                        }
                    }
                    if candidates.len() >= 64 {
                        break;
                    }
                }
            }

            let mut inserted_any = false;
            let mut modified_patches: BTreeSet<usize> = BTreeSet::new();
            for cand in candidates {
                if steiner_seg + steiner_fac >= opts.max_steiner_points {
                    break;
                }
                match cand {
                    SteinerCand::Chord {
                        p_idx,
                        ek,
                        t1,
                        t2,
                        mid,
                    } => {
                        let fk1 = sorted_face(t1.v[0], t1.v[1], t1.v[2]);
                        let fk2 = sorted_face(t2.v[0], t2.v[1], t2.v[2]);
                        let both_active = active_tris
                            .iter()
                            .any(|t| sorted_face(t.v[0], t.v[1], t.v[2]) == fk1)
                            && active_tris
                                .iter()
                                .any(|t| sorted_face(t.v[0], t.v[1], t.v[2]) == fk2);
                        if fk1 == fk2
                            || recovered_faces.contains(&fk1)
                            || recovered_faces.contains(&fk2)
                            || !both_active
                        {
                            continue;
                        }
                        let vid = dt.pts.len() as u32;
                        dt.pts.push(mid);
                        let (Some(subs1), Some(subs2)) = (
                            split_tri_along_edge(t1, ek[0], ek[1], vid),
                            split_tri_along_edge(t2, ek[0], ek[1], vid),
                        ) else {
                            dt.pts.pop();
                            continue;
                        };
                        if !dt.insert_vertex(vid, Some(&recovered_faces), None) {
                            dt.pts.pop();
                            continue;
                        }
                        steiner_fac += 1;
                        inserted_any = true;
                        let subs = [subs1[0], subs1[1], subs2[0], subs2[1]];
                        active_tris.retain(|t| {
                            let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                            fk != fk1 && fk != fk2
                        });
                        active_tris.extend_from_slice(&subs);
                        if let Some(pi) = p_idx.or_else(|| ungrouped_pi_by_fk.get(&fk1).copied()) {
                            pending_patches[pi].retain(|t| {
                                let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                                fk != fk1 && fk != fk2
                            });
                            pending_patches[pi].extend_from_slice(&subs);
                            modified_patches.insert(pi);
                        } else {
                            let pi = pending_patches.len();
                            pending_patches.push(subs.to_vec());
                            modified_patches.insert(pi);
                        }
                    }
                    SteinerCand::Face {
                        p_idx,
                        tri: t_pick,
                        pt: p_new,
                    } => {
                        let fk_pick = sorted_face(t_pick.v[0], t_pick.v[1], t_pick.v[2]);
                        if recovered_faces.contains(&fk_pick)
                            || !active_tris
                                .iter()
                                .any(|t| sorted_face(t.v[0], t.v[1], t.v[2]) == fk_pick)
                        {
                            continue;
                        }
                        let vid = dt.pts.len() as u32;
                        dt.pts.push(p_new);
                        if !dt.insert_vertex(vid, Some(&recovered_faces), None) {
                            dt.pts.pop();
                            continue;
                        }
                        steiner_fac += 1;
                        inserted_any = true;
                        let subs = [
                            PlcTri3 {
                                v: [t_pick.v[0], t_pick.v[1], vid],
                                ..t_pick
                            },
                            PlcTri3 {
                                v: [t_pick.v[1], t_pick.v[2], vid],
                                ..t_pick
                            },
                            PlcTri3 {
                                v: [t_pick.v[2], t_pick.v[0], vid],
                                ..t_pick
                            },
                        ];
                        active_tris.retain(|t| sorted_face(t.v[0], t.v[1], t.v[2]) != fk_pick);
                        active_tris.extend_from_slice(&subs);
                        if let Some(pi) =
                            p_idx.or_else(|| ungrouped_pi_by_fk.get(&fk_pick).copied())
                        {
                            pending_patches[pi]
                                .retain(|t| sorted_face(t.v[0], t.v[1], t.v[2]) != fk_pick);
                            pending_patches[pi].extend_from_slice(&subs);
                            modified_patches.insert(pi);
                        } else {
                            let pi = pending_patches.len();
                            pending_patches.push(subs.to_vec());
                            modified_patches.insert(pi);
                        }
                    }
                }
            }
            for pi in modified_patches {
                let mut kept_rec: Vec<PlcTri3> = Vec::new();
                let mut unrec: Vec<PlcTri3> = Vec::new();
                for &t in &pending_patches[pi] {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if recovered_faces.contains(&fk) {
                        kept_rec.push(t);
                    } else {
                        unrec.push(t);
                    }
                }
                if unrec.len() >= 2 {
                    let old_unrec: BTreeSet<[u32; 3]> = unrec
                        .iter()
                        .map(|t| sorted_face(t.v[0], t.v[1], t.v[2]))
                        .collect();
                    active_tris
                        .retain(|t| !old_unrec.contains(&sorted_face(t.v[0], t.v[1], t.v[2])));
                    lawson_flip_plc_tris(&mut unrec, &dt.pts);
                    active_tris.extend_from_slice(&unrec);
                    kept_rec.extend_from_slice(&unrec);
                    pending_patches[pi] = kept_rec;
                }
            }
            if !inserted_any {
                break;
            }
        }
    }

    // Build recovered PLC face lookup map and verify boundary recovery.
    let mesh_faces = dt.collect_faces();
    let mut plc_face_map: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
    for &t in &active_tris {
        let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
        if mesh_faces.contains_key(&fk) {
            plc_face_map.insert(fk, t);
        }
    }
    if plc_face_map.is_empty() {
        return Err("cdt3d: failed to recover PLC boundary faces".into());
    }

    // Stage 4: Multi-region BFS flood-fill (blocking on non-sheet walls, crossing & preserving `is_sheet`).
    const VOID_TAG: u32 = u32::MAX - 1;
    const UNSET_TAG: u32 = u32::MAX;
    let n_tets = dt.tets.len();
    let mut tet_tag: Vec<u32> = vec![UNSET_TAG; n_tets];
    let mut bfs: VecDeque<u32> = VecDeque::new();

    // Lock all tets incident to a super-vertex to exterior VOID.
    for (ti, t) in dt.tets.iter().enumerate() {
        if t.alive && t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            tet_tag[ti] = VOID_TAG;
            bfs.push_back(ti as u32);
        }
    }

    // Seed from every recovered non-interior-sheet PLC triangle using exact `+n` (`region_pos`) and `-n` (`region_neg`).
    let is_interior_sheet = |tri: &PlcTri3| tri.is_sheet && tri.region_pos == tri.region_neg;
    let mut has_explicit_region_seed = false;
    for (&fk, &tri) in &plc_face_map {
        if is_interior_sheet(&tri) {
            continue;
        }
        let Some(&[ta, tb]) = mesh_faces.get(&fk) else {
            continue;
        };
        for ti in [ta, tb] {
            if ti == NONE || !dt.tets[ti as usize].alive || tet_tag[ti as usize] == VOID_TAG {
                continue;
            }
            let tv = dt.tets[ti as usize].v;
            let opp = tv.iter().copied().find(|v| !fk.contains(v)).unwrap();
            let side = tet_orient(
                dt.pts[tri.v[0] as usize],
                dt.pts[tri.v[1] as usize],
                dt.pts[tri.v[2] as usize],
                dt.pts[opp as usize],
            );
            let want = if side > 0.0 {
                tri.region_pos
            } else if side < 0.0 {
                tri.region_neg
            } else {
                None
            };
            if let Some(reg) = want {
                if tet_tag[ti as usize] == UNSET_TAG {
                    tet_tag[ti as usize] = reg;
                    bfs.push_back(ti);
                    has_explicit_region_seed = true;
                }
            }
        }
    }

    // Apply optional explicit point region seeds.
    for seed in &plc.region_seeds {
        if let Some(ti) = dt.locate(seed.p) {
            if tet_tag[ti as usize] != VOID_TAG {
                tet_tag[ti as usize] = seed.region_id;
                bfs.push_back(ti);
                has_explicit_region_seed = true;
            }
        }
    }

    // Flood-fill across non-wall faces (crossing interior non-PLC faces AND same-domain `is_sheet` faces).
    while let Some(ti) = bfs.pop_front() {
        let tag = tet_tag[ti as usize];
        let t = dt.tets[ti as usize];
        for k in 0..4 {
            let nb = t.nb[k];
            if nb == NONE || !dt.tets[nb as usize].alive || tet_tag[nb as usize] != UNSET_TAG {
                continue;
            }
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            if let Some(tri) = plc_face_map.get(&fk) {
                if !is_interior_sheet(tri) {
                    continue;
                }
            }
            tet_tag[nb as usize] = tag;
            bfs.push_back(nb);
        }
    }

    // Parity fallback for imported meshes whose surface normals pointed inward (so every non-void
    // seed landed on the super-tet exterior): classify components by wall-crossing depth parity.
    let any_region_tet = tet_tag
        .iter()
        .enumerate()
        .any(|(i, &tag)| dt.tets[i].alive && tag != UNSET_TAG && tag != VOID_TAG);
    if !any_region_tet || !has_explicit_region_seed {
        let default_reg = plc
            .tris
            .iter()
            .filter_map(|t| t.region_pos.or(t.region_neg))
            .min()
            .unwrap_or(0);
        let mut depth: Vec<u32> = vec![u32::MAX; n_tets];
        let mut dq: VecDeque<u32> = VecDeque::new();
        for (ti, t) in dt.tets.iter().enumerate() {
            if t.alive && t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                depth[ti] = 0;
                dq.push_back(ti as u32);
            }
        }
        while let Some(ti) = dq.pop_front() {
            let d = depth[ti as usize];
            let t = dt.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !dt.tets[nb as usize].alive {
                    continue;
                }
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                let is_wall = plc_face_map
                    .get(&fk)
                    .is_some_and(|tri| !is_interior_sheet(tri));
                let nd = d + u32::from(is_wall);
                if nd < depth[nb as usize] {
                    depth[nb as usize] = nd;
                    if is_wall {
                        dq.push_back(nb);
                    } else {
                        dq.push_front(nb);
                    }
                }
            }
        }
        for (ti, t) in dt.tets.iter().enumerate() {
            if !t.alive || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                continue;
            }
            if depth[ti] != u32::MAX && depth[ti] % 2 == 1 {
                tet_tag[ti] = default_reg;
            } else {
                tet_tag[ti] = VOID_TAG;
            }
        }
    }

    // Stage 5: Constrained interior Delaunay refinement honoring sizing & radius-edge quality bound.
    dt.compact_with_tags(&mut tet_tag);
    let blocked_faces: BTreeSet<[u32; 3]> = plc_face_map.keys().copied().collect();
    let plc_face_list: Vec<[u32; 3]> = blocked_faces.iter().copied().collect();
    let face_bvh = Bvh3::build(
        plc_face_list
            .iter()
            .map(|&fk| {
                let mut b = Aabb3::from_point(dt.pts[fk[0] as usize]);
                b.grow(dt.pts[fk[1] as usize]);
                b.grow(dt.pts[fk[2] as usize]);
                b
            })
            .collect(),
    );
    let mut steiner_int = 0usize;
    let mut refine_capped = false;
    let target_h_for = |reg: u32, cen: [f64; 3]| -> f64 {
        let mut h = opts.max_edge_len.unwrap_or(f64::INFINITY);
        if let Some(&rh) = plc.region_sizes.get(&reg) {
            if rh > 0.0 && rh.is_finite() {
                h = h.min(rh);
            }
        }
        for (blo, bhi, rf, bh) in &plc.box_sizes {
            if rf.as_ref().is_none_or(|rids| rids.contains(&reg)) && *bh > 0.0 && bh.is_finite() {
                let d = box_dist3(cen, *blo, *bhi);
                h = h.min(*bh + 0.3 * d);
            }
        }
        h
    };
    let want_refine = opts.max_edge_len.is_some()
        || !plc.region_sizes.is_empty()
        || !plc.face_sizes.is_empty()
        || !plc.box_sizes.is_empty()
        || opts.max_radius_edge_ratio.is_finite();
    if want_refine && opts.max_refine_points > 0 {
        let mut min_plc_edge = f64::INFINITY;
        for t in &plc.tris {
            for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
                let d = dist3(plc.verts[t.v[i] as usize], plc.verts[t.v[j] as usize]);
                if d > 1e-12 * diag {
                    min_plc_edge = min_plc_edge.min(d);
                }
            }
        }
        let min_r_floor = 1e-4 * diag;
        let min_plc_r_floor = if min_plc_edge.is_finite() {
            (1e-4 * diag).max(0.5 * min_plc_edge)
        } else {
            min_r_floor
        };
        let min_l_floor = 1e-12 * diag;
        let eval_tet = |dt: &Delaunay3,
                        tet_tag: &[u32],
                        ti: usize|
         -> Option<(u64, [f64; 3], u32, f64)> {
            let t = dt.tets[ti];
            if !t.alive {
                return None;
            }
            let tag = tet_tag[ti];
            if tag == VOID_TAG || tag == UNSET_TAG || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                return None;
            }
            let p = [
                dt.pts[t.v[0] as usize],
                dt.pts[t.v[1] as usize],
                dt.pts[t.v[2] as usize],
                dt.pts[t.v[3] as usize],
            ];
            let mut lmin = f64::INFINITY;
            let mut lmax = 0.0f64;
            for &(i, j) in &TET_EDGES {
                let l = dist3(p[i], p[j]);
                lmin = lmin.min(l);
                lmax = lmax.max(l);
            }
            if lmin <= min_l_floor {
                return None;
            }
            let (cc, r) = tet_circumsphere(p[0], p[1], p[2], p[3])?;
            if r <= min_r_floor {
                return None;
            }
            let tet_cen = [
                0.25 * (p[0][0] + p[1][0] + p[2][0] + p[3][0]),
                0.25 * (p[0][1] + p[1][1] + p[2][1] + p[3][1]),
                0.25 * (p[0][2] + p[1][2] + p[2][2] + p[3][2]),
            ];
            let th = target_h_for(tag, tet_cen);
            let size_violation = if th.is_finite() && lmax > th {
                lmax / th
            } else {
                0.0
            };
            let qual_r_floor = if th.is_finite() {
                (0.45 * th).max(min_plc_r_floor)
            } else {
                min_plc_r_floor
            };
            let ratio = r / lmin;
            let qual_violation = if (!th.is_finite() || lmax > 0.75 * th)
                && r > qual_r_floor
                && ratio > opts.max_radius_edge_ratio
            {
                ratio / opts.max_radius_edge_ratio
            } else {
                0.0
            };
            let score = size_violation.max(qual_violation);
            (score > 1.0 && score.is_finite()).then_some((score.to_bits(), cc, tag, lmin))
        };

        let mut heap: std::collections::BinaryHeap<(u64, std::cmp::Reverse<usize>)> =
            std::collections::BinaryHeap::with_capacity(dt.tets.len());
        for ti in 0..dt.tets.len() {
            if let Some((sb, _, _, _)) = eval_tet(&dt, &tet_tag, ti) {
                heap.push((sb, std::cmp::Reverse(ti)));
            }
        }
        let blocked_hash: HashSet<[u32; 3]> = blocked_faces.iter().copied().collect();
        let mut rejected_tets: HashSet<usize> = HashSet::new();
        while steiner_int < opts.max_refine_points
            && steiner_seg + steiner_fac + steiner_int < opts.max_steiner_points
        {
            if steiner_int.is_multiple_of(64) {
                crate::progress::check()?;
            }
            let Some((_, std::cmp::Reverse(ti))) = heap.pop() else {
                break;
            };
            if rejected_tets.contains(&ti) {
                continue;
            }
            let Some((_, cc, reg, lmin)) = eval_tet(&dt, &tet_tag, ti) else {
                continue;
            };
            // Verify circumcenter lies inside the same region and stays safely away from constrained PLC walls.
            let Some(loc) = dt.locate_from(ti as u32, cc) else {
                rejected_tets.insert(ti);
                continue;
            };
            if tet_tag[loc as usize] != reg {
                rejected_tets.insert(ti);
                continue;
            }
            let min_v_dist = dt.tets[loc as usize]
                .v
                .iter()
                .map(|&v| dist3(cc, dt.pts[v as usize]))
                .fold(f64::INFINITY, f64::min);
            if min_v_dist < 0.35 * lmin {
                rejected_tets.insert(ti);
                continue;
            }
            let clearance = 0.35 * lmin;
            let near_wall = face_bvh
                .nearest_point(cc, clearance, |fid, _| {
                    let fk = plc_face_list[fid as usize];
                    let d = point_triangle_dist(
                        cc,
                        dt.pts[fk[0] as usize],
                        dt.pts[fk[1] as usize],
                        dt.pts[fk[2] as usize],
                    );
                    Some((d, ()))
                })
                .is_some_and(|(_, d, _)| d < clearance);
            if near_wall {
                rejected_tets.insert(ti);
                continue;
            }
            let prev_len = dt.tets.len();
            let vid = dt.pts.len() as u32;
            dt.pts.push(cc);
            if dt.insert_vertex_fast(vid, &blocked_hash, Some((&tet_tag, reg)), Some(loc)) {
                tet_tag.resize(dt.tets.len(), reg);
                for slot in &mut tet_tag[prev_len..] {
                    *slot = reg;
                }
                for new_ti in prev_len..dt.tets.len() {
                    if let Some((sb, _, _, _)) = eval_tet(&dt, &tet_tag, new_ti) {
                        heap.push((sb, std::cmp::Reverse(new_ti)));
                    }
                }
                steiner_int += 1;
            } else {
                dt.pts.pop();
                rejected_tets.insert(ti);
            }
        }
        if steiner_int >= opts.max_refine_points
            || steiner_seg + steiner_fac + steiner_int >= opts.max_steiner_points
        {
            while let Some((_, std::cmp::Reverse(ti))) = heap.pop() {
                if !rejected_tets.contains(&ti) && eval_tet(&dt, &tet_tag, ti).is_some() {
                    refine_capped = true;
                    break;
                }
            }
        }
    }

    // Stage 5b: Deterministic sliver elimination (2-3 / 3-2 / 4-4 flips, severe-sliver Steiner
    // breakup, and locked-boundary interior Laplacian smoothing).
    {
        let mut blocked_verts: BTreeSet<u32> = (0..((4 + n_in) as u32)).collect();
        for fk in &blocked_faces {
            blocked_verts.extend(fk.iter().copied());
        }
        let mut stage5b_steiner = 0usize;

        for _sliver_pass in 0..8 {
            crate::progress::check()?;
            let mut slivers: Vec<(f64, usize)> = dt
                .tets
                .iter()
                .enumerate()
                .filter_map(|(ti, t)| {
                    if !t.alive {
                        return None;
                    }
                    let tag = tet_tag[ti];
                    if tag == VOID_TAG
                        || tag == UNSET_TAG
                        || t.v.iter().any(|&v| Delaunay3::is_super(v))
                    {
                        return None;
                    }
                    let q = tet_mean_ratio(&dt.pts, t.v);
                    (q < 0.12).then_some((q, ti))
                })
                .collect();
            if slivers.is_empty() {
                break;
            }
            slivers.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

            let mut changed = false;
            for &(_, ti) in &slivers {
                if !dt.tets[ti].alive {
                    continue;
                }
                let reg = tet_tag[ti];
                let t = dt.tets[ti];
                if reg == VOID_TAG
                    || reg == UNSET_TAG
                    || t.v.iter().any(|&v| Delaunay3::is_super(v))
                {
                    continue;
                }
                let q0 = tet_mean_ratio(&dt.pts, t.v);
                if q0 >= 0.12 {
                    continue;
                }

                let mut flipped_or_broken = false;

                // (a) Quality-improving 2-3 face flip across unblocked same-region faces.
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !dt.tets[nb as usize].alive || tet_tag[nb as usize] != reg {
                        continue;
                    }
                    let t_nb = dt.tets[nb as usize];
                    if t_nb.v.iter().any(|&v| Delaunay3::is_super(v)) {
                        continue;
                    }
                    let f = OUTWARD_FACE[k];
                    let (u, v, w) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                    if blocked_faces.contains(&sorted_face(u, v, w)) {
                        continue;
                    }
                    let Some(kb) = t_nb.nb.iter().position(|&x| x == ti as u32) else {
                        continue;
                    };
                    let a = t.v[k];
                    let b = t_nb.v[kb];
                    let o1 = tet_orient(
                        dt.pts[a as usize],
                        dt.pts[b as usize],
                        dt.pts[u as usize],
                        dt.pts[v as usize],
                    );
                    let o2 = tet_orient(
                        dt.pts[a as usize],
                        dt.pts[b as usize],
                        dt.pts[v as usize],
                        dt.pts[w as usize],
                    );
                    let o3 = tet_orient(
                        dt.pts[a as usize],
                        dt.pts[b as usize],
                        dt.pts[w as usize],
                        dt.pts[u as usize],
                    );
                    let pos = o1 > 0.0 && o2 > 0.0 && o3 > 0.0;
                    let neg = o1 < 0.0 && o2 < 0.0 && o3 < 0.0;
                    if !pos && !neg {
                        continue;
                    }
                    let raw3 = if pos {
                        [[a, b, u, v], [a, b, v, w], [a, b, w, u]]
                    } else {
                        [[a, b, v, u], [a, b, w, v], [a, b, u, w]]
                    };
                    if raw3.iter().any(|tv| {
                        tet_orient(
                            dt.pts[tv[0] as usize],
                            dt.pts[tv[1] as usize],
                            dt.pts[tv[2] as usize],
                            dt.pts[tv[3] as usize],
                        ) <= 0.0
                            || tet_det6_f64(
                                dt.pts[tv[0] as usize],
                                dt.pts[tv[1] as usize],
                                dt.pts[tv[2] as usize],
                                dt.pts[tv[3] as usize],
                            ) <= 0.0
                    }) {
                        continue;
                    }
                    let q_old = q0.min(tet_mean_ratio(&dt.pts, t_nb.v));
                    let q_new = raw3
                        .iter()
                        .map(|&tv| tet_mean_ratio(&dt.pts, tv))
                        .fold(f64::INFINITY, f64::min);
                    if q_new > 0.0
                        && q_new > q_old * 1.02
                        && dt.replace_submesh(&[ti as u32, nb], &raw3)
                    {
                        tet_tag.resize(dt.tets.len(), reg);
                        changed = true;
                        flipped_or_broken = true;
                        break;
                    }
                }
                if flipped_or_broken {
                    continue;
                }

                // (b)-(c) Quality-improving 3-2 and 4-4 edge flips around unblocked same-region stars.
                for &(ei, ej) in &TET_EDGES {
                    let a = t.v[ei];
                    let b = t.v[ej];
                    let Some(star) = dt.edge_star(a, b, ti as u32) else {
                        continue;
                    };
                    if star.len() != 3 && star.len() != 4 {
                        continue;
                    }
                    let star_ok = star.iter().all(|&si| {
                        let ts = dt.tets[si as usize];
                        ts.alive
                            && tet_tag[si as usize] == reg
                            && !ts.v.iter().any(|&v| Delaunay3::is_super(v))
                    });
                    if !star_ok {
                        continue;
                    }
                    let mut pairs_in_star: Vec<[u32; 2]> = Vec::with_capacity(star.len());
                    let mut link_verts: Vec<u32> = Vec::with_capacity(star.len());
                    for &si in &star {
                        let ts = dt.tets[si as usize];
                        let others: Vec<u32> =
                            ts.v.iter().copied().filter(|&x| x != a && x != b).collect();
                        if others.len() != 2 {
                            pairs_in_star.clear();
                            break;
                        }
                        pairs_in_star.push([others[0], others[1]]);
                        for &w in &others {
                            if !link_verts.contains(&w) {
                                link_verts.push(w);
                            }
                        }
                    }
                    if pairs_in_star.len() != star.len() || link_verts.len() != star.len() {
                        continue;
                    }
                    if link_verts
                        .iter()
                        .any(|&w| blocked_faces.contains(&sorted_face(a, b, w)))
                    {
                        continue;
                    }
                    let q_old = star
                        .iter()
                        .map(|&si| tet_mean_ratio(&dt.pts, dt.tets[si as usize].v))
                        .fold(f64::INFINITY, f64::min);
                    let old_det6: f64 = star
                        .iter()
                        .map(|&si| {
                            let tv = dt.tets[si as usize].v;
                            tet_det6_f64(
                                dt.pts[tv[0] as usize],
                                dt.pts[tv[1] as usize],
                                dt.pts[tv[2] as usize],
                                dt.pts[tv[3] as usize],
                            )
                        })
                        .sum();

                    if star.len() == 3 {
                        let (w0, w1, w2) = (link_verts[0], link_verts[1], link_verts[2]);
                        let oa = tet_orient(
                            dt.pts[w0 as usize],
                            dt.pts[w1 as usize],
                            dt.pts[w2 as usize],
                            dt.pts[a as usize],
                        );
                        let ob = tet_orient(
                            dt.pts[w0 as usize],
                            dt.pts[w1 as usize],
                            dt.pts[w2 as usize],
                            dt.pts[b as usize],
                        );
                        if !(oa * ob < 0.0) {
                            continue;
                        }
                        let (Some(n0), Some(n1)) = (
                            orient_positive_tet(&dt.pts, [w0, w1, w2, a]),
                            orient_positive_tet(&dt.pts, [w0, w1, w2, b]),
                        ) else {
                            continue;
                        };
                        let new_det6 = tet_det6_f64(
                            dt.pts[n0[0] as usize],
                            dt.pts[n0[1] as usize],
                            dt.pts[n0[2] as usize],
                            dt.pts[n0[3] as usize],
                        ) + tet_det6_f64(
                            dt.pts[n1[0] as usize],
                            dt.pts[n1[1] as usize],
                            dt.pts[n1[2] as usize],
                            dt.pts[n1[3] as usize],
                        );
                        if (new_det6 - old_det6).abs() > 1e-6 * old_det6.max(1e-300) {
                            continue;
                        }
                        let q_new = tet_mean_ratio(&dt.pts, n0).min(tet_mean_ratio(&dt.pts, n1));
                        if q_new > 0.0
                            && q_new > q_old * 1.02
                            && dt.replace_submesh(&star, &[n0, n1])
                        {
                            tet_tag.resize(dt.tets.len(), reg);
                            changed = true;
                            flipped_or_broken = true;
                            break;
                        }
                    } else if star.len() == 4 {
                        let Some(w1) = pairs_in_star[0]
                            .iter()
                            .copied()
                            .find(|w| pairs_in_star[1].contains(w))
                        else {
                            continue;
                        };
                        let Some(w0) = pairs_in_star[0].iter().copied().find(|&w| w != w1) else {
                            continue;
                        };
                        let Some(w2) = pairs_in_star[1].iter().copied().find(|&w| w != w1) else {
                            continue;
                        };
                        let Some(&w3) = link_verts.iter().find(|&&w| w != w0 && w != w1 && w != w2)
                        else {
                            continue;
                        };
                        if !(pairs_in_star[2].contains(&w2)
                            && pairs_in_star[2].contains(&w3)
                            && pairs_in_star[3].contains(&w3)
                            && pairs_in_star[3].contains(&w0))
                        {
                            continue;
                        }
                        let mut best4: Option<(f64, [[u32; 4]; 4])> = None;
                        for (p0, p1, s0, s1) in [(w0, w2, w1, w3), (w1, w3, w0, w2)] {
                            let ab_s0 = tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[s0 as usize],
                                dt.pts[a as usize],
                            ) * tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[s0 as usize],
                                dt.pts[b as usize],
                            );
                            let ab_s1 = tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[s1 as usize],
                                dt.pts[a as usize],
                            ) * tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[s1 as usize],
                                dt.pts[b as usize],
                            );
                            let s01_a = tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[a as usize],
                                dt.pts[s0 as usize],
                            ) * tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[a as usize],
                                dt.pts[s1 as usize],
                            );
                            let s01_b = tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[b as usize],
                                dt.pts[s0 as usize],
                            ) * tet_orient(
                                dt.pts[p0 as usize],
                                dt.pts[p1 as usize],
                                dt.pts[b as usize],
                                dt.pts[s1 as usize],
                            );
                            if !(ab_s0 < 0.0 && ab_s1 < 0.0 && s01_a < 0.0 && s01_b < 0.0) {
                                continue;
                            }
                            let (Some(n0), Some(n1), Some(n2), Some(n3)) = (
                                orient_positive_tet(&dt.pts, [p0, p1, a, s0]),
                                orient_positive_tet(&dt.pts, [p0, p1, b, s0]),
                                orient_positive_tet(&dt.pts, [p0, p1, a, s1]),
                                orient_positive_tet(&dt.pts, [p0, p1, b, s1]),
                            ) else {
                                continue;
                            };
                            let cand4 = [n0, n1, n2, n3];
                            let new_det6: f64 = cand4
                                .iter()
                                .map(|tv| {
                                    tet_det6_f64(
                                        dt.pts[tv[0] as usize],
                                        dt.pts[tv[1] as usize],
                                        dt.pts[tv[2] as usize],
                                        dt.pts[tv[3] as usize],
                                    )
                                })
                                .sum();
                            if (new_det6 - old_det6).abs() > 1e-6 * old_det6.max(1e-300) {
                                continue;
                            }
                            let q_new = cand4
                                .iter()
                                .map(|&tv| tet_mean_ratio(&dt.pts, tv))
                                .fold(f64::INFINITY, f64::min);
                            if q_new > 0.0
                                && q_new > q_old * 1.02
                                && best4.as_ref().is_none_or(|&(bq, _)| q_new > bq)
                            {
                                best4 = Some((q_new, cand4));
                            }
                        }
                        if let Some((_, best_tets)) = best4 {
                            if dt.replace_submesh(&star, &best_tets) {
                                tet_tag.resize(dt.tets.len(), reg);
                                changed = true;
                                flipped_or_broken = true;
                                break;
                            }
                        }
                    }
                }
                if flipped_or_broken {
                    continue;
                }

                // (d) Severe-sliver Steiner breakup inside an adjacent healthy same-region tet.
                if q0 < 0.01
                    && stage5b_steiner < 256
                    && steiner_int < opts.max_refine_points
                    && steiner_seg + steiner_fac + steiner_int < opts.max_steiner_points
                {
                    let mut best_nb: Option<(f64, u32, usize, [u32; 3])> = None;
                    for k in 0..4 {
                        let nb = t.nb[k];
                        if nb == NONE || !dt.tets[nb as usize].alive || tet_tag[nb as usize] != reg
                        {
                            continue;
                        }
                        let t_nb = dt.tets[nb as usize];
                        if t_nb.v.iter().any(|&v| Delaunay3::is_super(v)) {
                            continue;
                        }
                        let f = OUTWARD_FACE[k];
                        let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                        if blocked_faces.contains(&sorted_face(fv[0], fv[1], fv[2])) {
                            continue;
                        }
                        let q_nb = tet_mean_ratio(&dt.pts, t_nb.v);
                        if q_nb > 0.03 && best_nb.as_ref().is_none_or(|&(bq, _, _, _)| q_nb > bq) {
                            if let Some(kb) = t_nb.nb.iter().position(|&x| x == ti as u32) {
                                best_nb = Some((q_nb, nb, kb, fv));
                            }
                        }
                    }
                    if let Some((_, nb, kb, fv)) = best_nb {
                        let t_nb = dt.tets[nb as usize];
                        let opp_p = dt.pts[t_nb.v[kb] as usize];
                        let f0 = dt.pts[fv[0] as usize];
                        let f1 = dt.pts[fv[1] as usize];
                        let f2 = dt.pts[fv[2] as usize];
                        let fcen = [
                            (f0[0] + f1[0] + f2[0]) / 3.0,
                            (f0[1] + f1[1] + f2[1]) / 3.0,
                            (f0[2] + f1[2] + f2[2]) / 3.0,
                        ];
                        let tp0 = dt.pts[t.v[0] as usize];
                        let tp1 = dt.pts[t.v[1] as usize];
                        let tp2 = dt.pts[t.v[2] as usize];
                        let tp3 = dt.pts[t.v[3] as usize];
                        let tp_pos = tet_orient(tp0, tp1, tp2, tp3) > 0.0;
                        for alpha in [0.25_f64, 0.5_f64] {
                            let p_ins = [
                                (1.0 - alpha) * fcen[0] + alpha * opp_p[0],
                                (1.0 - alpha) * fcen[1] + alpha * opp_p[1],
                                (1.0 - alpha) * fcen[2] + alpha * opp_p[2],
                            ];
                            let min_d = t_nb
                                .v
                                .iter()
                                .map(|&v| dist3(p_ins, dt.pts[v as usize]))
                                .fold(f64::INFINITY, f64::min);
                            let in_sphere = if tp_pos {
                                insphere(tp0, tp1, tp2, tp3, p_ins) < 0.0
                            } else {
                                insphere(tp0, tp2, tp1, tp3, p_ins) < 0.0
                            };
                            if min_d > 1e-6 * diag
                                && in_sphere
                                && dt
                                    .locate(p_ins)
                                    .is_some_and(|loc| tet_tag[loc as usize] == reg)
                            {
                                let prev_len = dt.tets.len();
                                let vid = dt.pts.len() as u32;
                                dt.pts.push(p_ins);
                                if dt.insert_vertex(
                                    vid,
                                    Some(&blocked_faces),
                                    Some((&tet_tag, reg)),
                                ) {
                                    tet_tag.resize(dt.tets.len(), reg);
                                    for slot in &mut tet_tag[prev_len..] {
                                        *slot = reg;
                                    }
                                    steiner_int += 1;
                                    stage5b_steiner += 1;
                                    changed = true;
                                    break;
                                } else {
                                    dt.pts.pop();
                                }
                            }
                        }
                    }
                }
            }

            // (e) Interior vertex Laplacian/quality smoothing (blocked/PLC vertices remain fixed).
            let (vert_tets, _) = dt.build_incidence();
            for v in ((4 + n_in) as u32)..(dt.pts.len() as u32) {
                if blocked_verts.contains(&v) {
                    continue;
                }
                let inc = &vert_tets[v as usize];
                if inc.is_empty() {
                    continue;
                }
                let mut reg_opt: Option<u32> = None;
                let mut valid_star = true;
                let mut min_q_old = f64::INFINITY;
                let mut nb_verts: Vec<u32> = Vec::new();
                for &ti in inc {
                    let ts = dt.tets[ti as usize];
                    if !ts.alive || ts.v.iter().any(|&x| Delaunay3::is_super(x)) {
                        valid_star = false;
                        break;
                    }
                    let tag = tet_tag[ti as usize];
                    if tag == VOID_TAG || tag == UNSET_TAG {
                        valid_star = false;
                        break;
                    }
                    if let Some(r0) = reg_opt {
                        if r0 != tag {
                            valid_star = false;
                            break;
                        }
                    } else {
                        reg_opt = Some(tag);
                    }
                    min_q_old = min_q_old.min(tet_mean_ratio(&dt.pts, ts.v));
                    for &w in &ts.v {
                        if w != v && !nb_verts.contains(&w) {
                            nb_verts.push(w);
                        }
                    }
                }
                if !valid_star || min_q_old >= 0.15 || nb_verts.is_empty() {
                    continue;
                }
                let inv_nb = 1.0 / (nb_verts.len() as f64);
                let mut p_avg = [0.0f64; 3];
                for &w in &nb_verts {
                    let pw = dt.pts[w as usize];
                    p_avg[0] += pw[0] * inv_nb;
                    p_avg[1] += pw[1] * inv_nb;
                    p_avg[2] += pw[2] * inv_nb;
                }
                let p_orig = dt.pts[v as usize];
                for alpha in [0.5, 0.25, 0.125] {
                    let p_try = [
                        (1.0 - alpha) * p_orig[0] + alpha * p_avg[0],
                        (1.0 - alpha) * p_orig[1] + alpha * p_avg[1],
                        (1.0 - alpha) * p_orig[2] + alpha * p_avg[2],
                    ];
                    dt.pts[v as usize] = p_try;
                    let mut min_q_new = f64::INFINITY;
                    let mut all_pos = true;
                    for &ti in inc {
                        let tv = dt.tets[ti as usize].v;
                        if tet_orient(
                            dt.pts[tv[0] as usize],
                            dt.pts[tv[1] as usize],
                            dt.pts[tv[2] as usize],
                            dt.pts[tv[3] as usize],
                        ) <= 0.0
                        {
                            all_pos = false;
                            break;
                        }
                        let q = tet_mean_ratio(&dt.pts, tv);
                        if q <= 0.0 {
                            all_pos = false;
                            break;
                        }
                        min_q_new = min_q_new.min(q);
                    }
                    if all_pos && min_q_new > min_q_old * 1.01 {
                        changed = true;
                        break;
                    }
                    dt.pts[v as usize] = p_orig;
                }
            }

            if !changed {
                break;
            }
        }
    }

    // Peel ultra-flat boundary sliver tets (e.g. `q < 1e-8` from ULP non-planarity across curved sweep caps)
    // whose exposed outer faces belong to the same exterior boundary surface and whose inner faces stay inside
    // the same region, promoting those inner faces to carry the peeled boundary label.
    loop {
        let mut peeled_any = false;
        for ti in 0..dt.tets.len() {
            let t = dt.tets[ti];
            if !t.alive || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                continue;
            }
            let reg = tet_tag[ti];
            if reg == VOID_TAG || reg == UNSET_TAG {
                continue;
            }
            if tet_mean_ratio(&dt.pts, t.v) >= 1e-8 {
                continue;
            }
            let mut ext_template: Option<PlcTri3> = None;
            let mut n_ext = 0usize;
            let mut int_fks: Vec<([u32; 3], [u32; 3])> = Vec::with_capacity(2);
            let mut safe = true;
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                let raw = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                let fk = sorted_face(raw[0], raw[1], raw[2]);
                let nb = t.nb[k];
                let is_ext = nb == NONE
                    || !dt.tets[nb as usize].alive
                    || tet_tag[nb as usize] == VOID_TAG
                    || tet_tag[nb as usize] == UNSET_TAG;
                if is_ext {
                    n_ext += 1;
                    if let Some(&pm) = plc_face_map.get(&fk) {
                        if pm.is_sheet {
                            safe = false;
                            break;
                        }
                        if ext_template.is_none() {
                            ext_template = Some(pm);
                        }
                    }
                } else {
                    if tet_tag[nb as usize] != reg || plc_face_map.contains_key(&fk) {
                        safe = false;
                        break;
                    }
                    int_fks.push((fk, raw));
                }
            }
            if !safe || n_ext < 2 || int_fks.is_empty() {
                continue;
            }
            if let Some(tmpl) = ext_template {
                for (fk, raw) in int_fks {
                    plc_face_map.insert(
                        fk,
                        PlcTri3 {
                            v: raw,
                            region_pos: Some(reg),
                            region_neg: None,
                            is_sheet: false,
                            ..tmpl
                        },
                    );
                }
            }
            tet_tag[ti] = VOID_TAG;
            peeled_any = true;
        }
        if !peeled_any {
            break;
        }
    }

    // Stage 6: Compact output vertices, tets, domain IDs, and tagged boundary/sheet/crease/corner metadata.
    let mut kept_tets: Vec<([u32; 4], u32)> = Vec::new();
    let mut used_v = vec![false; dt.pts.len()];
    for (ti, t) in dt.tets.iter().enumerate() {
        if !t.alive {
            continue;
        }
        let tag = tet_tag[ti];
        if tag == VOID_TAG || tag == UNSET_TAG || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            continue;
        }
        for &v in &t.v {
            used_v[v as usize] = true;
        }
        kept_tets.push((t.v, tag));
    }
    if kept_tets.is_empty() {
        return Err("cdt3d: no interior tetrahedra survived multi-region classification".into());
    }

    let mut remap = vec![NONE; dt.pts.len()];
    let mut out_verts: Vec<[f64; 3]> = Vec::new();
    for v in 4..dt.pts.len() {
        if used_v[v] {
            remap[v] = out_verts.len() as u32;
            out_verts.push(dt.pts[v]);
        }
    }

    let mut out_tets: Vec<[u32; 4]> = Vec::with_capacity(kept_tets.len());
    let mut domain_ids: Vec<i32> = Vec::with_capacity(kept_tets.len());
    let mut region_set: BTreeSet<u32> = BTreeSet::new();
    let mut kept_face_owners: BTreeMap<[u32; 3], Vec<(usize, u32)>> = BTreeMap::new();

    for (raw_v, reg) in kept_tets {
        let mut tv = raw_v.map(|v| remap[v as usize]);
        if tet_orient(
            out_verts[tv[0] as usize],
            out_verts[tv[1] as usize],
            out_verts[tv[2] as usize],
            out_verts[tv[3] as usize],
        ) < 0.0
        {
            tv.swap(1, 2);
        }
        let ci = out_tets.len();
        out_tets.push(tv);
        domain_ids.push(reg as i32 + 1);
        region_set.insert(reg);
        for k in 0..4 {
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(tv[f[0]], tv[f[1]], tv[f[2]]);
            kept_face_owners.entry(fk).or_default().push((ci, tv[k]));
        }
    }

    // Build remapped PLC face lookup (keyed by compacted output vertex indices).
    let mut remapped_plc: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
    for tri in plc_face_map.values() {
        let rv = tri.v.map(|v| remap[v as usize]);
        if rv.contains(&NONE) {
            continue;
        }
        remapped_plc.insert(sorted_face(rv[0], rv[1], rv[2]), PlcTri3 { v: rv, ..*tri });
    }

    // Emit outer boundary, multi-region interface, and interior zero-thickness `is_sheet` facets.
    let mut out_facets: Vec<TaggedFacet3> = Vec::new();
    for (fk, owners) in &kept_face_owners {
        let plc_meta = remapped_plc.get(fk).copied();
        let emit = match owners.len() {
            1 => true,
            2 => {
                let d0 = domain_ids[owners[0].0];
                let d1 = domain_ids[owners[1].0];
                d0 != d1 || plc_meta.is_some_and(|m| m.is_sheet)
            }
            _ => false,
        };
        if !emit {
            continue;
        }
        let (owner_opp, reg_pos, reg_neg, is_sheet, face_id, surface_id) =
            match (owners.len(), plc_meta) {
                (1, Some(m)) => (
                    owners[0].1,
                    Some((domain_ids[owners[0].0] - 1) as u32),
                    None,
                    m.is_sheet,
                    m.face_id,
                    m.surface_id,
                ),
                (1, None) => {
                    let cen = [
                        (out_verts[fk[0] as usize][0]
                            + out_verts[fk[1] as usize][0]
                            + out_verts[fk[2] as usize][0])
                            / 3.0,
                        (out_verts[fk[0] as usize][1]
                            + out_verts[fk[1] as usize][1]
                            + out_verts[fk[2] as usize][1])
                            / 3.0,
                        (out_verts[fk[0] as usize][2]
                            + out_verts[fk[1] as usize][2]
                            + out_verts[fk[2] as usize][2])
                            / 3.0,
                    ];
                    let mut best: Option<(usize, f64, [u32; 3], u32, u32)> = None;
                    for (&rk, rm) in &remapped_plc {
                        if rm.is_sheet {
                            continue;
                        }
                        let shared = rk.iter().filter(|v| fk.contains(v)).count();
                        let rcen = [
                            (out_verts[rk[0] as usize][0]
                                + out_verts[rk[1] as usize][0]
                                + out_verts[rk[2] as usize][0])
                                / 3.0,
                            (out_verts[rk[0] as usize][1]
                                + out_verts[rk[1] as usize][1]
                                + out_verts[rk[2] as usize][1])
                                / 3.0,
                            (out_verts[rk[0] as usize][2]
                                + out_verts[rk[1] as usize][2]
                                + out_verts[rk[2] as usize][2])
                                / 3.0,
                        ];
                        let d = sub3(cen, rcen);
                        let d2 = dot3(d, d);
                        let better = match best {
                            None => true,
                            Some((bs, bd2, brk, _, _)) => {
                                shared > bs
                                    || (shared == bs && (d2 < bd2 || (d2 == bd2 && rk < brk)))
                            }
                        };
                        if better {
                            best = Some((shared, d2, rk, rm.face_id, rm.surface_id));
                        }
                    }
                    let (fid, sid) = best.map_or((0, 0), |(_, _, _, f, s)| (f, s));
                    (
                        owners[0].1,
                        Some((domain_ids[owners[0].0] - 1) as u32),
                        None,
                        false,
                        fid,
                        sid,
                    )
                }
                (2, Some(m)) => {
                    let (d0, d1) = (domain_ids[owners[0].0], domain_ids[owners[1].0]);
                    let (opp, rp, rn) = if d0 <= d1 {
                        (owners[0].1, Some((d0 - 1) as u32), Some((d1 - 1) as u32))
                    } else {
                        (owners[1].1, Some((d1 - 1) as u32), Some((d0 - 1) as u32))
                    };
                    (opp, rp, rn, m.is_sheet, m.face_id, m.surface_id)
                }
                (2, None) => {
                    let (d0, d1) = (domain_ids[owners[0].0], domain_ids[owners[1].0]);
                    let (opp, rp, rn) = if d0 <= d1 {
                        (owners[0].1, Some((d0 - 1) as u32), Some((d1 - 1) as u32))
                    } else {
                        (owners[1].1, Some((d1 - 1) as u32), Some((d0 - 1) as u32))
                    };
                    (opp, rp, rn, false, 0, 0)
                }
                _ => continue,
            };
        let mut tri_v = *fk;
        // Orient outward away from `owner_opp` (so `tet_orient(tri_v[0], tri_v[1], tri_v[2], owner_opp) < 0`).
        if tet_orient(
            out_verts[tri_v[0] as usize],
            out_verts[tri_v[1] as usize],
            out_verts[tri_v[2] as usize],
            out_verts[owner_opp as usize],
        ) > 0.0
        {
            tri_v.swap(1, 2);
        }
        out_facets.push(TaggedFacet3 {
            v: tri_v,
            face_id,
            surface_id,
            label: face_id as i32 + 1,
            is_sheet,
            region_pos: reg_pos,
            region_neg: reg_neg,
        });
    }

    // Emit tagged crease sub-edges and corners.
    let mut out_creases: Vec<TaggedCreaseEdge3> = Vec::new();
    let mut seen_crease: BTreeSet<([u32; 2], u32)> = BTreeSet::new();
    for cr in &shifted_creases {
        let mut leaves = Vec::new();
        collect_leaf_subsegments(cr.v[0], cr.v[1], &seg_children, &mut leaves);
        for [u, v] in leaves {
            let (ru, rv) = (remap[u as usize], remap[v as usize]);
            if ru != NONE && rv != NONE {
                let ek = sorted_edge(ru, rv);
                if seen_crease.insert((ek, cr.crease_id)) {
                    out_creases.push(TaggedCreaseEdge3 {
                        v: ek,
                        crease_id: cr.crease_id,
                    });
                }
            }
        }
    }

    let mut out_corners: Vec<TaggedCorner3> = Vec::new();
    for c in &plc.corners {
        let rv = remap[(c.v + 4) as usize];
        if rv != NONE {
            out_corners.push(TaggedCorner3 {
                v: rv,
                corner_id: c.corner_id,
            });
        }
    }

    let report = Cdt3dReport {
        input_vertices: plc.verts.len(),
        input_tris: plc.tris.len(),
        steiner_segment_points: steiner_seg,
        steiner_facet_points: steiner_fac,
        steiner_interior_points: steiner_int,
        output_vertices: out_verts.len(),
        output_tets: out_tets.len(),
        output_facets: out_facets.len(),
        regions: region_set.len(),
        refine_capped,
    };

    Ok(Cdt3dOutput {
        verts: out_verts,
        tets: out_tets,
        domain_ids,
        facets: out_facets,
        crease_edges: out_creases,
        corners: out_corners,
        report,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tet_vol(verts: &[[f64; 3]], t: [u32; 4]) -> f64 {
        let a = sub3(verts[t[1] as usize], verts[t[0] as usize]);
        let b = sub3(verts[t[2] as usize], verts[t[0] as usize]);
        let c = sub3(verts[t[3] as usize], verts[t[0] as usize]);
        dot3(a, cross3(b, c)) / 6.0
    }

    /// Helper: closed outward-oriented box PLC `[lo, hi]` with `region_in` inside (`region_neg`) and
    /// `region_out` outside (`region_pos`).
    fn add_box_plc(
        plc: &mut PlcInput3,
        lo: [f64; 3],
        hi: [f64; 3],
        face_base: u32,
        region_in: Option<u32>,
        region_out: Option<u32>,
    ) {
        let base = plc.verts.len() as u32;
        plc.verts.extend_from_slice(&[
            [lo[0], lo[1], lo[2]], // 0
            [hi[0], lo[1], lo[2]], // 1
            [hi[0], hi[1], lo[2]], // 2
            [lo[0], hi[1], lo[2]], // 3
            [lo[0], lo[1], hi[2]], // 4
            [hi[0], lo[1], hi[2]], // 5
            [hi[0], hi[1], hi[2]], // 6
            [lo[0], hi[1], hi[2]], // 7
        ]);
        // Outward-facing quads `(a, b, c, d)` so `(b-a) x (c-a)` points OUTSIDE the box (`region_pos = region_out`).
        let quads = [
            ([0, 3, 2, 1], 0u32), // z = lo (-z)
            ([4, 5, 6, 7], 1u32), // z = hi (+z)
            ([0, 1, 5, 4], 2u32), // y = lo (-y)
            ([3, 7, 6, 2], 3u32), // y = hi (+y)
            ([0, 4, 7, 3], 4u32), // x = lo (-x)
            ([1, 2, 6, 5], 5u32), // x = hi (+x)
        ];
        for (q, fi) in quads {
            let fid = face_base + fi;
            plc.tris.push(PlcTri3 {
                v: [base + q[0], base + q[1], base + q[2]],
                face_id: fid,
                surface_id: fid,
                region_pos: region_out,
                region_neg: region_in,
                is_sheet: false,
            });
            plc.tris.push(PlcTri3 {
                v: [base + q[0], base + q[2], base + q[3]],
                face_id: fid,
                surface_id: fid,
                region_pos: region_out,
                region_neg: region_in,
                is_sheet: false,
            });
        }
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        for (ci, (u, v)) in edges.into_iter().enumerate() {
            plc.creases.push(PlcCrease3 {
                v: [base + u, base + v],
                crease_id: face_base * 2 + ci as u32,
                is_periodic_twin: None,
            });
        }
        for k in 0..8u32 {
            plc.corners.push(PlcCorner3 {
                v: base + k,
                corner_id: base + k,
                p_exact: plc.verts[(base + k) as usize],
            });
        }
    }

    #[test]
    fn shewchuk_exact_predicates_handle_near_degenerate_orient3d_and_insphere() {
        // Exact coplanar points with 1e-15 perturbation on large coordinates: naive float loses precision.
        let s = 1.0e7_f64;
        let a = [s, s, 0.0];
        let b = [s + 1.0, s, 0.0];
        let c = [s, s + 1.0, 0.0];
        let d_on = [s + 0.5, s + 0.5, 0.0];
        let d_up = [s + 0.5, s + 0.5, 1e-15];
        let d_dn = [s + 0.5, s + 0.5, -1e-15];

        assert_eq!(orient3d(a, b, c, d_on), 0.0);
        assert!(
            orient3d(a, b, c, d_up) < 0.0,
            "above CCW plane must give orient3d < 0"
        );
        assert!(
            orient3d(a, b, c, d_dn) > 0.0,
            "below CCW plane must give orient3d > 0"
        );
        assert!(tet_orient(a, b, c, d_up) > 0.0);
        assert!(tet_orient(a, b, c, d_dn) < 0.0);

        // Exact cospherical points on unit sphere with 1e-15 radial perturbation
        let p0 = [1.0, 0.0, 0.0];
        let p1 = [0.0, 1.0, 0.0];
        let p2 = [-1.0, 0.0, 0.0];
        let p3 = [0.0, 0.0, 1.0];
        assert!(tet_orient(p0, p1, p2, p3) > 0.0);
        assert_eq!(insphere(p0, p1, p2, p3, [0.0, -1.0, 0.0]), 0.0);
        assert!(
            insphere(p0, p1, p2, p3, [0.0, -1.0 + 1e-14, 0.0]) < 0.0,
            "strictly inside sphere"
        );
        assert!(
            insphere(p0, p1, p2, p3, [0.0, -1.0 - 1e-14, 0.0]) > 0.0,
            "strictly outside sphere"
        );

        // Verify SoS breaks exact cospherical tie consistently under tet vertex permutation
        let pts = [p0, p1, p2, p3, [0.0, -1.0, 0.0]];
        let s1 = in_circumsphere_sos(&pts, [0, 1, 2, 3], 4);
        let s2 = in_circumsphere_sos(&pts, [1, 2, 0, 3], 4); // even permutation
        assert_eq!(s1, s2);
    }

    #[test]
    fn cdt3d_unit_cube_plc_with_refinement_and_determinism() {
        let mut plc = PlcInput3::default();
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 0, Some(0), None);
        let opts = Cdt3dOptions {
            max_edge_len: Some(0.55),
            max_radius_edge_ratio: 2.0,
            ..Default::default()
        };
        let out1 = tetrahedralize_plc(&plc, &opts).expect("unit cube CDT");
        let out2 = tetrahedralize_plc(&plc, &opts).expect("unit cube CDT repeat");
        assert_eq!(
            out1.verts, out2.verts,
            "CDT vertices must be 0-ULP deterministic"
        );
        assert_eq!(out1.tets, out2.tets, "CDT tets must be 0-ULP deterministic");
        assert_eq!(out1.domain_ids, out2.domain_ids);

        let sm = out1.to_simplex_mesh().expect("valid SimplexMesh");
        assert!(sm.n_cells() >= 5);
        assert_eq!(out1.report.regions, 1);
        assert_eq!(out1.corners.len(), 8);
        assert!(!out1.crease_edges.is_empty());

        let vol: f64 = out1.tets.iter().map(|&t| tet_vol(&out1.verts, t)).sum();
        assert!(
            (vol - 1.0).abs() < 1e-10,
            "unit cube volume mismatch: {vol}"
        );
    }

    #[test]
    fn cdt3d_two_region_nested_box_in_box() {
        let mut plc = PlcInput3::default();
        // Outer shell [0, 2]^3: region 0 inside, void outside
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0], 0, Some(0), None);
        // Inner core [0.5, 1.5]^3: region 1 inside, region 0 outside
        add_box_plc(
            &mut plc,
            [0.5, 0.5, 0.5],
            [1.5, 1.5, 1.5],
            6,
            Some(1),
            Some(0),
        );

        let out =
            tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("nested box-in-box CDT");
        let _sm = out
            .to_simplex_mesh()
            .expect("nested box-in-box SimplexMesh check");
        assert_eq!(out.report.regions, 2);

        let mut v0 = 0.0;
        let mut v1 = 0.0;
        for (t, &d) in out.tets.iter().zip(&out.domain_ids) {
            let v = tet_vol(&out.verts, *t);
            if d == 1 {
                v0 += v;
            } else if d == 2 {
                v1 += v;
            }
        }
        assert!(
            (v0 - 7.0).abs() < 1e-9,
            "outer shell volume should be 7.0, got {v0}"
        );
        assert!(
            (v1 - 1.0).abs() < 1e-9,
            "inner core volume should be 1.0, got {v1}"
        );
    }

    #[test]
    fn cdt3d_preserves_internal_zero_thickness_sheet_plane() {
        let mut plc = PlcInput3::default();
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 0, Some(0), None);
        // Add an internal zero-thickness square sheet at z = 0.5, [0.25, 0.75] x [0.25, 0.75] inside region 0
        let sb = plc.verts.len() as u32;
        plc.verts.extend_from_slice(&[
            [0.25, 0.25, 0.5],
            [0.75, 0.25, 0.5],
            [0.75, 0.75, 0.5],
            [0.25, 0.75, 0.5],
        ]);
        for tri in [[sb, sb + 1, sb + 2], [sb, sb + 2, sb + 3]] {
            plc.tris.push(PlcTri3 {
                v: tri,
                face_id: 10,
                surface_id: 10,
                region_pos: Some(0),
                region_neg: Some(0),
                is_sheet: true,
            });
        }
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("sheet-in-box CDT");
        let _sm = out
            .to_simplex_mesh()
            .expect("sheet-in-box SimplexMesh check");
        assert_eq!(out.report.regions, 1);

        let sheet_facets: Vec<&TaggedFacet3> = out.facets.iter().filter(|f| f.is_sheet).collect();
        assert!(
            !sheet_facets.is_empty(),
            "interior zero-thickness sheet facets must be preserved"
        );
        let mut sheet_area = 0.0;
        for f in &sheet_facets {
            assert_eq!(f.face_id, 10);
            let a = sub3(out.verts[f.v[1] as usize], out.verts[f.v[0] as usize]);
            let b = sub3(out.verts[f.v[2] as usize], out.verts[f.v[0] as usize]);
            let c = cross3(a, b);
            sheet_area += 0.5 * dot3(c, c).sqrt();
        }
        assert!(
            (sheet_area - 0.25).abs() < 1e-9,
            "sheet area must be 0.25, got {sheet_area}"
        );
        let vol: f64 = out.tets.iter().map(|&t| tet_vol(&out.verts, t)).sum();
        assert!(
            (vol - 1.0).abs() < 1e-9,
            "box volume with sheet must remain 1.0, got {vol}"
        );
    }

    #[test]
    fn cdt3d_non_convex_l_shape_excludes_concave_notch() {
        // Non-convex L-shaped prism in XY extruded over z in [0, 1]:
        // Base polygon (CCW): (0,0) -> (2,0) -> (2,1) -> (1,1) -> (1,2) -> (0,2)
        // Area = 3.0, volume = 3.0 (concave notch [1,2] x [1,2] x [0,1] is void).
        let mut plc = PlcInput3::default();
        let poly = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
        ];
        for p in &poly {
            plc.verts.push([p[0], p[1], 0.0]); // 0..6
        }
        for p in &poly {
            plc.verts.push([p[0], p[1], 1.0]); // 6..12
        }
        // Bottom cap (z=0, outward normal -z -> CW from +z): triangulate L into 4 triangles
        let bot_tris = [[0, 2, 1], [0, 3, 2], [0, 4, 3], [0, 5, 4]];
        for t in bot_tris {
            plc.tris.push(PlcTri3 {
                v: t,
                face_id: 0,
                surface_id: 0,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            });
        }
        // Top cap (z=1, outward normal +z -> CCW from +z)
        let top_tris = [[6, 7, 8], [6, 8, 9], [6, 9, 10], [6, 10, 11]];
        for t in top_tris {
            plc.tris.push(PlcTri3 {
                v: t,
                face_id: 1,
                surface_id: 1,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            });
        }
        // 6 vertical side walls (outward normal points away from interior)
        for i in 0..6u32 {
            let j = (i + 1) % 6;
            let fid = 2 + i;
            for tri in [[i, j, j + 6], [i, j + 6, i + 6]] {
                plc.tris.push(PlcTri3 {
                    v: tri,
                    face_id: fid,
                    surface_id: fid,
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                });
            }
        }
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("L-shape CDT");
        let _sm = out.to_simplex_mesh().expect("L-shape SimplexMesh check");
        let vol: f64 = out.tets.iter().map(|&t| tet_vol(&out.verts, t)).sum();
        assert!(
            (vol - 3.0).abs() < 1e-9,
            "L-shape volume must be 3.0 (notch excluded), got {vol}"
        );
        // Verify no tet centroid falls inside the concave void notch (x > 1, y > 1)
        for &t in &out.tets {
            let cx = 0.25 * (0..4).map(|k| out.verts[t[k] as usize][0]).sum::<f64>();
            let cy = 0.25 * (0..4).map(|k| out.verts[t[k] as usize][1]).sum::<f64>();
            assert!(
                !(cx > 1.0 + 1e-9 && cy > 1.0 + 1e-9),
                "tet leaked into concave notch: ({cx}, {cy})"
            );
        }
    }

    #[test]
    fn seam_a2_from_tagged_plc_filtered_and_work3_ingestion() {
        use crate::adapt::field::UniformSize;
        use crate::adapt::topo3::Work3;
        use geom::eval::Tier;
        use geom::model::Model;
        use geom::surface3::{
            CornerId, CreaseId, FaceId, PlcCorner, PlcCreaseEdge, PlcTri, SurfaceId, TaggedPlc,
        };

        // 1. Direct From<&TaggedPlc> round-trip preserving all tag fields.
        let tpl = TaggedPlc {
            verts: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            tris: vec![PlcTri {
                v: [0, 1, 2],
                face_id: FaceId(7),
                surface_id: SurfaceId(3),
                region_pos: Some(0),
                region_neg: Some(1),
                is_sheet: true,
            }],
            creases: vec![PlcCreaseEdge {
                v: [0, 1],
                crease_id: CreaseId(11),
                is_periodic_twin: Some(2),
            }],
            corners: vec![PlcCorner {
                v: 0,
                corner_id: CornerId(5),
                p_exact: [0.0, 0.0, 0.0],
            }],
        };
        let input = PlcInput3::from(&tpl);
        assert_eq!(input.verts.len(), 4);
        assert_eq!(input.tris[0].face_id, 7);
        assert_eq!(input.tris[0].surface_id, 3);
        assert_eq!(input.tris[0].region_pos, Some(0));
        assert_eq!(input.tris[0].region_neg, Some(1));
        assert!(input.tris[0].is_sheet);
        assert_eq!(input.creases[0].crease_id, 11);
        assert_eq!(input.creases[0].is_periodic_twin, Some(2));
        assert_eq!(input.corners[0].corner_id, 5);

        // 2. Real geom 3D model evaluated via Tier::Complex producing TaggedPlc -> filtered -> CDT3D -> Work3.
        // Mixed sweep axes (`Axis::X` + `Axis::Z`) trigger `needs_plc3` -> `Complex3` + `TaggedPlc`.
        let mut m = Model::new_3d();
        let cx = m.cylinder_along("cx", geom::model::Axis::X, (-1.0, 0.0, 0.0), 0.4, 2.0);
        let cz = m.cylinder_along("cz", geom::model::Axis::Z, (0.0, 2.0, -1.0), 0.4, 2.0);
        m.overlay(&[("cx", cx), ("cz", cz)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let labels = ev.label_map().unwrap();
        let plc = ev
            .tagged_plc()
            .expect("mixed-axis cylinders model must produce TaggedPlc");
        plc.watertight_check().unwrap();

        let region_h = vec![1.0; labels.domains.len()];
        let face_h = BTreeMap::new();
        let skip = vec![false; labels.domains.len()];
        let plc_in = plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip);
        assert!(!plc_in.tris.is_empty());
        assert_eq!(plc_in.region_sizes.len(), labels.domains.len());

        let out = tetrahedralize_plc(&plc_in, &Cdt3dOptions::default()).unwrap();
        let (work_mesh, tags) = out.to_tagged_adapt_mesh(&labels).unwrap();
        let field = UniformSize(1.0);
        let w = Work3::from_tagged_mesh(&work_mesh, &field, &tags).unwrap();
        w.check().unwrap();

        // Also verify skipping one region drops its exterior facets cleanly.
        let mut skip_one = vec![false; labels.domains.len()];
        skip_one[0] = true;
        let plc_filtered =
            plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip_one);
        assert!(plc_filtered.tris.len() < plc_in.tris.len());
        assert_eq!(plc_filtered.region_sizes.len(), labels.domains.len() - 1);
    }
}
