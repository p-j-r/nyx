// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Homogenized Legendre and Jacobi polynomial kernels and affine/orientation helpers
//! following Fuentes, Keith, Demkowicz, and Nagaraj (`arXiv:1504.03025`, Section 2).
//!
//! Every polynomial family is evaluated as a pure homogeneous polynomial of `(s0, s1)`
//! with exact analytical partial derivatives `(d/ds0, d/ds1)` and zero divisions by
//! `s0 + s1`, so evaluations remain smooth at degenerate opposite vertices (`s0 = s1 = 0`).
//!
//! Both heap-allocating convenience helpers (`*_all`) and zero-allocation slice-filling
//! kernels (`*_into`) are provided for inner quadrature loops.

use crate::mesh::cells::CellType;
use crate::mesh::mixed::{d3_apply, d4_apply, HEX_QUAD_FACES, PRISM_QUAD_FACES};

/// Value and reference gradient `(val, [d/dxi, d/deta, d/dzeta])`.
pub type ScalarGrad = (f64, [f64; 3]);

/// Binary corner coordinates `(ix, iy, iz) in {0, 1}^3` for each canonical `Hex` vertex `0..8`.
/// Matches `cell_corner_ref_coords(CellType::Hex)` (`xi = 2*ix - 1`, etc.).
pub const HEX_VERTEX_BITS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
];

/// `(tri_vertex, z_end)` coordinates for each canonical `Prism` vertex `0..6`.
/// `tri_vertex in 0..3`, `z_end = 0` at `zeta = -1`, `z_end = 1` at `zeta = +1`.
/// Matches `cell_corner_ref_coords(CellType::Prism)`.
pub const PRISM_VERTEX_COORDS: [(usize, usize); 6] =
    [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)];

/// Fills `out[0..=n]` with homogenized Legendre polynomials `\mathcal{L}_k(s0, s1)`
/// and exact partial derivatives `(val, d/ds0, d/ds1)`.
///
/// Definition: `\mathcal{L}_k(s0, s1) = (s0 + s1)^k P_k((s1 - s0) / (s0 + s1))`, with
/// `\mathcal{L}_0 = 1`, `\mathcal{L}_1 = s1 - s0`, and `\mathcal{L}_k(s1, s0) = (-1)^k \mathcal{L}_k(s0, s1)`.
pub fn legendre_homog_into(n: usize, s0: f64, s1: f64, out: &mut [(f64, f64, f64)]) {
    assert!(out.len() > n, "output slice too short for n={n}");
    out[0] = (1.0, 0.0, 0.0);
    if n == 0 {
        return;
    }
    let d = s1 - s0;
    let t = s0 + s1;
    let t2 = t * t;
    out[1] = (d, -1.0, 1.0);
    for k in 2..=n {
        let (p2, p2_0, p2_1) = out[k - 2];
        let (p1, p1_0, p1_1) = out[k - 1];
        let kf = k as f64;
        let inv_k = 1.0 / kf;
        let c1 = (2 * k - 1) as f64;
        let c2 = (k - 1) as f64;
        let val = (c1 * d * p1 - c2 * t2 * p2) * inv_k;
        let ds0 = (c1 * (-p1 + d * p1_0) - c2 * (2.0 * t * p2 + t2 * p2_0)) * inv_k;
        let ds1 = (c1 * (p1 + d * p1_1) - c2 * (2.0 * t * p2 + t2 * p2_1)) * inv_k;
        out[k] = (val, ds0, ds1);
    }
}

/// Evaluates homogenized Legendre polynomials `\mathcal{L}_k(s0, s1)` for `k = 0..=n`,
/// storing `(val, d/ds0, d/ds1)` at index `k`.
pub fn legendre_homog_all(n: usize, s0: f64, s1: f64) -> Vec<(f64, f64, f64)> {
    let mut out = vec![(0.0, 0.0, 0.0); n + 1];
    legendre_homog_into(n, s0, s1, &mut out);
    out
}

/// Fills `out[0..=p]` with homogenized integrated Legendre polynomials `L_i(s0, s1)`
/// and exact partial derivatives `(val, d/ds0, d/ds1)` **indexed directly by degree `i`**.
///
/// Indices `0` and `1` are set to `(0.0, 0.0, 0.0)`. For `i >= 2`:
/// `L_i(s0, s1) = (\mathcal{L}_i(s0, s1) - (s0 + s1)^2 \mathcal{L}_{i-2}(s0, s1)) / (2 * (2i - 1))`,
/// matching the shifted integrated Legendre scaling `d/ds1 L_i - d/ds0 L_i = \mathcal{L}_{i-1}`,
/// with `L_i(0, s1) = L_i(s0, 0) = 0`, `L_i(s1, s0) = (-1)^i L_i(s0, s1)`, and `L_2 = -s0 * s1`.
pub fn integrated_legendre_homog_into(p: usize, s0: f64, s1: f64, out: &mut [(f64, f64, f64)]) {
    assert!(out.len() > p, "output slice too short for p={p}");
    out[0] = (0.0, 0.0, 0.0);
    if p == 0 {
        return;
    }
    out[1] = (0.0, 0.0, 0.0);
    if p == 1 {
        return;
    }
    let d = s1 - s0;
    let t = s0 + s1;
    let t2 = t * t;
    let mut leg2 = (1.0, 0.0, 0.0);
    let mut leg1 = (d, -1.0, 1.0);
    for i in 2..=p {
        let kf = i as f64;
        let inv_k = 1.0 / kf;
        let c1 = (2 * i - 1) as f64;
        let c2 = (i - 1) as f64;
        let cur = (
            (c1 * d * leg1.0 - c2 * t2 * leg2.0) * inv_k,
            (c1 * (-leg1.0 + d * leg1.1) - c2 * (2.0 * t * leg2.0 + t2 * leg2.1)) * inv_k,
            (c1 * (leg1.0 + d * leg1.2) - c2 * (2.0 * t * leg2.0 + t2 * leg2.2)) * inv_k,
        );
        let inv_denom = 0.5 / c1;
        out[i] = (
            (cur.0 - t2 * leg2.0) * inv_denom,
            (cur.1 - (2.0 * t * leg2.0 + t2 * leg2.1)) * inv_denom,
            (cur.2 - (2.0 * t * leg2.0 + t2 * leg2.2)) * inv_denom,
        );
        leg2 = leg1;
        leg1 = cur;
    }
}

/// Evaluates homogenized integrated Legendre polynomials `L_i(s0, s1)` for `i = 0..=p`,
/// **stored directly at index `i`** (indices `0` and `1` are `(0.0, 0.0, 0.0)`; `2..=p` hold `L_i`).
pub fn integrated_legendre_homog_all(p: usize, s0: f64, s1: f64) -> Vec<(f64, f64, f64)> {
    let mut out = vec![(0.0, 0.0, 0.0); p + 1];
    integrated_legendre_homog_into(p, s0, s1, &mut out);
    out
}

/// Fills `out[0..=n]` with homogenized Jacobi polynomials `\mathcal{P}_k^\alpha(s0, s1)`
/// (`\beta = 0`) and exact partial derivatives `(val, d/ds0, d/ds1)`.
///
/// Definition: `\mathcal{P}_k^\alpha(s0, s1) = (s0 + s1)^k P_k^{(\alpha, 0)}((s1 - s0) / (s0 + s1))`.
/// Reduces identically to [`legendre_homog_into`] when `alpha == 0`.
pub fn jacobi_homog_into(n: usize, alpha: u32, s0: f64, s1: f64, out: &mut [(f64, f64, f64)]) {
    assert!(out.len() > n, "output slice too short for n={n}");
    if alpha == 0 {
        legendre_homog_into(n, s0, s1, out);
        return;
    }
    out[0] = (1.0, 0.0, 0.0);
    if n == 0 {
        return;
    }
    let a = alpha as f64;
    let d = s1 - s0;
    let t = s0 + s1;
    let t2 = t * t;
    out[1] = ((a + 1.0) * s1 - s0, -1.0, a + 1.0);
    for k in 2..=n {
        let (p2, p2_0, p2_1) = out[k - 2];
        let (p1, p1_0, p1_1) = out[k - 1];
        let kf = k as f64;
        let inv_c0 = 1.0 / (2.0 * kf * (kf + a) * (2.0 * kf + a - 2.0));
        let m = 2.0 * kf + a - 1.0;
        let c1 = m * (2.0 * kf + a) * (2.0 * kf + a - 2.0);
        let c2 = m * a * a;
        let c3 = 2.0 * (kf + a - 1.0) * (kf - 1.0) * (2.0 * kf + a);
        let lin = c1 * d + c2 * t;
        let lin_0 = c2 - c1;
        let lin_1 = c2 + c1;
        let val = (lin * p1 - c3 * t2 * p2) * inv_c0;
        let ds0 = (lin_0 * p1 + lin * p1_0 - c3 * (2.0 * t * p2 + t2 * p2_0)) * inv_c0;
        let ds1 = (lin_1 * p1 + lin * p1_1 - c3 * (2.0 * t * p2 + t2 * p2_1)) * inv_c0;
        out[k] = (val, ds0, ds1);
    }
}

/// Evaluates homogenized Jacobi polynomials `\mathcal{P}_k^\alpha(s0, s1)` (`\beta = 0`)
/// for `k = 0..=n`, storing `(val, d/ds0, d/ds1)` at index `k`.
pub fn jacobi_homog_all(n: usize, alpha: u32, s0: f64, s1: f64) -> Vec<(f64, f64, f64)> {
    let mut out = vec![(0.0, 0.0, 0.0); n + 1];
    jacobi_homog_into(n, alpha, s0, s1, &mut out);
    out
}

/// Fills `out[0..=p]` with homogenized integrated Jacobi polynomials `L_j^\alpha(s0, s1)`
/// (`\beta = 0`) and exact partial derivatives `(val, d/ds0, d/ds1)`, **indexed directly by degree `j`**.
///
/// Follows Fuentes et al. Section 2.2:
/// - `out[0] = (0.0, 0.0, 0.0)`
/// - `out[1] = (s1, 0.0, 1.0)` (degree 1, vanishes at `s1 = 0`)
/// - For `j >= 2`: `L_j^\alpha(s0, s1) = (s0 + s1)^j \int_0^{s1/(s0+s1)} P_{j-1}^{(\alpha, 0)}(2\xi - 1) d\xi`
///   `= a_j \mathcal{P}_j^\alpha + b_j t \mathcal{P}_{j-1}^\alpha + c_j t^2 \mathcal{P}_{j-2}^\alpha`,
///   vanishing identically at `s1 = 0` for all `j >= 1` and reducing to
///   [`integrated_legendre_homog_into`] for `j >= 2` when `alpha == 0`.
pub fn integrated_jacobi_homog_into(
    p: usize,
    alpha: u32,
    s0: f64,
    s1: f64,
    out: &mut [(f64, f64, f64)],
) {
    assert!(out.len() > p, "output slice too short for p={p}");
    if alpha == 0 {
        integrated_legendre_homog_into(p, s0, s1, out);
        if p >= 1 {
            out[1] = (s1, 0.0, 1.0);
        }
        return;
    }
    out[0] = (0.0, 0.0, 0.0);
    if p == 0 {
        return;
    }
    out[1] = (s1, 0.0, 1.0);
    if p == 1 {
        return;
    }
    let a = alpha as f64;
    let d = s1 - s0;
    let t = s0 + s1;
    let t2 = t * t;
    let mut jac2 = (1.0, 0.0, 0.0);
    let mut jac1 = ((a + 1.0) * s1 - s0, -1.0, a + 1.0);
    for j in 2..=p {
        let jf = j as f64;
        let m = 2.0 * jf + a - 1.0;
        let inv_c0 = 1.0 / (2.0 * jf * (jf + a) * (m - 1.0));
        let c1 = m * (m + 1.0) * (m - 1.0);
        let c2 = m * a * a;
        let c3 = 2.0 * (jf + a - 1.0) * (jf - 1.0) * (m + 1.0);
        let lin = c1 * d + c2 * t;
        let lin_0 = c2 - c1;
        let lin_1 = c2 + c1;
        let cur = (
            (lin * jac1.0 - c3 * t2 * jac2.0) * inv_c0,
            (lin_0 * jac1.0 + lin * jac1.1 - c3 * (2.0 * t * jac2.0 + t2 * jac2.1)) * inv_c0,
            (lin_1 * jac1.0 + lin * jac1.2 - c3 * (2.0 * t * jac2.0 + t2 * jac2.2)) * inv_c0,
        );
        let aj = (jf + a) / (m * (m + 1.0));
        let bj = a / ((m - 1.0) * (m + 1.0));
        let cj = -(jf - 1.0) / ((m - 1.0) * m);
        out[j] = (
            aj * cur.0 + bj * t * jac1.0 + cj * t2 * jac2.0,
            aj * cur.1 + bj * (jac1.0 + t * jac1.1) + cj * (2.0 * t * jac2.0 + t2 * jac2.1),
            aj * cur.2 + bj * (jac1.0 + t * jac1.2) + cj * (2.0 * t * jac2.0 + t2 * jac2.2),
        );
        jac2 = jac1;
        jac1 = cur;
    }
}

/// Evaluates homogenized integrated Jacobi polynomials `L_j^\alpha(s0, s1)` (`\beta = 0`)
/// for `j = 0..=p`, **stored directly at index `j`** (`out[0] = 0`, `out[1] = s1`, `2..=p` hold `L_j^\alpha`).
pub fn integrated_jacobi_homog_all(p: usize, alpha: u32, s0: f64, s1: f64) -> Vec<(f64, f64, f64)> {
    let mut out = vec![(0.0, 0.0, 0.0); p + 1];
    integrated_jacobi_homog_into(p, alpha, s0, s1, &mut out);
    out
}

// ------------------------------------------------------------------ chain-rule & product helpers

/// Applies the chain rule to a function `f(s0, s1)` given `(val, ds0, ds1)` and reference
/// gradients `grad_s0`, `grad_s1`, returning `(val, ds0 * grad_s0 + ds1 * grad_s1)`.
#[inline]
pub fn grad_s0_s1(
    val: f64,
    ds0: f64,
    ds1: f64,
    grad_s0: [f64; 3],
    grad_s1: [f64; 3],
) -> ScalarGrad {
    (
        val,
        [
            ds0 * grad_s0[0] + ds1 * grad_s1[0],
            ds0 * grad_s0[1] + ds1 * grad_s1[1],
            ds0 * grad_s0[2] + ds1 * grad_s1[2],
        ],
    )
}

/// Evaluates the sum `a + b` and its reference gradient.
#[inline]
pub fn add_grad(a: ScalarGrad, b: ScalarGrad) -> ScalarGrad {
    (
        a.0 + b.0,
        [a.1[0] + b.1[0], a.1[1] + b.1[1], a.1[2] + b.1[2]],
    )
}

/// Evaluates the product `a * b` and its reference gradient by the product rule.
#[inline]
pub fn product_grad(a: ScalarGrad, b: ScalarGrad) -> ScalarGrad {
    (
        a.0 * b.0,
        [
            a.1[0] * b.0 + a.0 * b.1[0],
            a.1[1] * b.0 + a.0 * b.1[1],
            a.1[2] * b.0 + a.0 * b.1[2],
        ],
    )
}

/// Evaluates the triple product `a * b * c` and its reference gradient.
#[inline]
pub fn product3_grad(a: ScalarGrad, b: ScalarGrad, c: ScalarGrad) -> ScalarGrad {
    product_grad(product_grad(a, b), c)
}

/// Computes the Whitney-type vector edge combination `a * grad(b) - b * grad(a)`.
#[inline]
pub fn edge_whitney(a: ScalarGrad, b: ScalarGrad) -> [f64; 3] {
    [
        a.0 * b.1[0] - b.0 * a.1[0],
        a.0 * b.1[1] - b.0 * a.1[1],
        a.0 * b.1[2] - b.0 * a.1[2],
    ]
}

// ------------------------------------------------------------------ reference coordinates & orientation

/// Barycentric coordinates `(lambda_0, lambda_1, lambda_2)` and gradients on the reference triangle
/// `(0,0), (1,0), (0,1)`.
#[inline]
pub fn tri_bary(xi: f64, eta: f64) -> [ScalarGrad; 3] {
    [
        (1.0 - xi - eta, [-1.0, -1.0, 0.0]),
        (xi, [1.0, 0.0, 0.0]),
        (eta, [0.0, 1.0, 0.0]),
    ]
}

/// Barycentric coordinates `(lambda_0, lambda_1, lambda_2, lambda_3)` and gradients on the
/// reference tetrahedron `(0,0,0), (1,0,0), (0,1,0), (0,0,1)`.
#[inline]
pub fn tet_bary(xi: [f64; 3]) -> [ScalarGrad; 4] {
    let (x, y, z) = (xi[0], xi[1], xi[2]);
    [
        (1.0 - x - y - z, [-1.0, -1.0, -1.0]),
        (x, [1.0, 0.0, 0.0]),
        (y, [0.0, 1.0, 0.0]),
        (z, [0.0, 0.0, 1.0]),
    ]
}

/// 1D linear endpoint coordinates `[(1 - x)/2, (1 + x)/2]` along reference axis `axis in 0..3`.
#[inline]
pub fn seg_mu(x: f64, axis: usize) -> [ScalarGrad; 2] {
    let mut g0 = [0.0; 3];
    let mut g1 = [0.0; 3];
    g0[axis] = -0.5;
    g1[axis] = 0.5;
    [(0.5 * (1.0 - x), g0), (0.5 * (1.0 + x), g1)]
}

/// 1D linear endpoint coordinate pairs for `Quad` (`[-1, 1]^2`).
#[inline]
pub fn quad_mu(xi: f64, eta: f64) -> [[ScalarGrad; 2]; 2] {
    [seg_mu(xi, 0), seg_mu(eta, 1)]
}

/// 1D linear endpoint coordinate pairs for `Hex` (`[-1, 1]^3`).
#[inline]
pub fn hex_mu(xi: [f64; 3]) -> [[ScalarGrad; 2]; 3] {
    [seg_mu(xi[0], 0), seg_mu(xi[1], 1), seg_mu(xi[2], 2)]
}

/// Affine coordinates `(tri_bary, zeta_mu)` on the reference `Prism` (`Tri x [-1, 1]`).
#[inline]
pub fn prism_affine_coords(xi: [f64; 3]) -> ([ScalarGrad; 3], [ScalarGrad; 2]) {
    (tri_bary(xi[0], xi[1]), seg_mu(xi[2], 2))
}

/// Orients an edge coordinate pair `(a, b)`: returns `(a, b)` for `sign >= 0` and `(b, a)` for `sign < 0`.
#[inline]
pub fn orient_edge_pair(a: ScalarGrad, b: ScalarGrad, sign: i8) -> (ScalarGrad, ScalarGrad) {
    if sign >= 0 {
        (a, b)
    } else {
        (b, a)
    }
}

/// Applies `D_3` permutation `perm` (`0..6`) to a triangular face's barycentric coordinate triple.
#[inline]
pub fn tri_face_bary_oriented(bary: [ScalarGrad; 3], perm: u8) -> [ScalarGrad; 3] {
    d3_apply(perm, bary)
}

/// Returns the varying axis `ax` and endpoint bits `(bit_a, bit_b)` for an edge joining two
/// adjacent `Hex` vertices `(la, lb)`.
#[inline]
pub fn hex_edge_axis(la: usize, lb: usize) -> (usize, usize, usize) {
    let ba = HEX_VERTEX_BITS[la];
    let bb = HEX_VERTEX_BITS[lb];
    for ax in 0..3 {
        if ba[ax] != bb[ax] {
            return (ax, ba[ax], bb[ax]);
        }
    }
    unreachable!("hex edge endpoints {la}, {lb} must differ in exactly one axis")
}

/// Computes the canonical `D_4`-oriented parameter pairs `((u0, u1), (v0, v1), blend)` for
/// quadrilateral face `face_idx` of `ct` (`Quad`, `Prism`, or `Hex`) under dihedral index
/// `dihedral in 0..8`.
///
/// For canonical cyclic vertices `[c0, c1, c2, c3] = d4_apply(dihedral, local_face)`:
/// - `(u0, u1)` runs from edge `(c0, c3)` (`u0 = 1`) to edge `(c1, c2)` (`u1 = 1`).
/// - `(v0, v1)` runs from edge `(c0, c1)` (`v0 = 1`) to edge `(c3, c2)` (`v1 = 1`).
/// - `blend` is the linear face-normal factor (`1.0` on `Quad` and `Prism` where the opposite
///   barycentric coordinate already vanishes on non-owned faces; `mu[normal_axis][bit]` on `Hex`).
pub fn quad_face_trace_oriented(
    ct: CellType,
    face_idx: usize,
    dihedral: u8,
    xi: [f64; 3],
) -> (
    (ScalarGrad, ScalarGrad),
    (ScalarGrad, ScalarGrad),
    ScalarGrad,
) {
    match ct {
        CellType::Quad => {
            debug_assert_eq!(face_idx, 0);
            let mu = quad_mu(xi[0], xi[1]);
            let c = d4_apply(dihedral, [0usize, 1, 2, 3]);
            let pair = |a: usize, b: usize| -> (ScalarGrad, ScalarGrad) {
                let ba = HEX_VERTEX_BITS[a];
                let bb = HEX_VERTEX_BITS[b];
                if ba[0] != bb[0] {
                    (mu[0][ba[0]], mu[0][bb[0]])
                } else {
                    (mu[1][ba[1]], mu[1][bb[1]])
                }
            };
            (pair(c[0], c[1]), pair(c[0], c[3]), (1.0, [0.0; 3]))
        }
        CellType::Prism => {
            let (lam, mu_z) = prism_affine_coords(xi);
            let c = d4_apply(dihedral, PRISM_QUAD_FACES[face_idx]);
            let (t0, z0) = PRISM_VERTEX_COORDS[c[0]];
            let (t1, z1) = PRISM_VERTEX_COORDS[c[1]];
            let (t3, z3) = PRISM_VERTEX_COORDS[c[3]];
            let (u, v) = if z0 == z1 {
                ((lam[t0], lam[t1]), (mu_z[z0], mu_z[z3]))
            } else {
                ((mu_z[z0], mu_z[z1]), (lam[t0], lam[t3]))
            };
            (u, v, (1.0, [0.0; 3]))
        }
        CellType::Hex => {
            let mu = hex_mu(xi);
            let c = d4_apply(dihedral, HEX_QUAD_FACES[face_idx]);
            let (ax_u, bu0, bu1) = hex_edge_axis(c[0], c[1]);
            let (ax_v, bv0, bv1) = hex_edge_axis(c[0], c[3]);
            let ax_n = 3 - ax_u - ax_v;
            let bn = HEX_VERTEX_BITS[c[0]][ax_n];
            (
                (mu[ax_u][bu0], mu[ax_u][bu1]),
                (mu[ax_v][bv0], mu[ax_v][bv1]),
                mu[ax_n][bn],
            )
        }
        _ => panic!("quad_face_trace_oriented unsupported for cell type {ct:?}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_fd_partials<F>(label: &str, max_deg: usize, alpha: Option<u32>, f: F)
    where
        F: Fn(usize, f64, f64) -> Vec<(f64, f64, f64)>,
    {
        let h = 1e-6;
        let pts = [
            (0.17, 0.43),
            (0.0, 0.62),
            (0.71, 0.0),
            (0.31, 0.29),
            (0.02, 0.05),
        ];
        for &(s0, s1) in &pts {
            let vals = f(max_deg, s0, s1);
            let p0 = f(max_deg, s0 + h, s1);
            let m0 = f(max_deg, s0 - h, s1);
            let p1 = f(max_deg, s0, s1 + h);
            let m1 = f(max_deg, s0, s1 - h);
            for k in 0..=max_deg {
                let fd0 = (p0[k].0 - m0[k].0) / (2.0 * h);
                let fd1 = (p1[k].0 - m1[k].0) / (2.0 * h);
                let scale = 1.0 + vals[k].1.abs().max(vals[k].2.abs());
                assert!(
                    (vals[k].1 - fd0).abs() < 1e-7 * scale,
                    "{label} alpha={alpha:?} k={k} at ({s0},{s1}): ds0={} fd0={fd0}",
                    vals[k].1
                );
                assert!(
                    (vals[k].2 - fd1).abs() < 1e-7 * scale,
                    "{label} alpha={alpha:?} k={k} at ({s0},{s1}): ds1={} fd1={fd1}",
                    vals[k].2
                );
            }
        }
    }

    #[test]
    fn legendre_and_integrated_legendre_properties_and_fd() {
        let p = 10usize;
        check_fd_partials("L_k", p, None, legendre_homog_all);
        check_fd_partials("int_L_i", p, None, integrated_legendre_homog_all);

        for &(s0, s1) in &[(0.19, 0.63), (0.55, 0.45), (0.08, 0.27)] {
            let lk = legendre_homog_all(p, s0, s1);
            let lk_sw = legendre_homog_all(p, s1, s0);
            let li = integrated_legendre_homog_all(p, s0, s1);
            let li_sw = integrated_legendre_homog_all(p, s1, s0);
            let li_z0 = integrated_legendre_homog_all(p, 0.0, s1);
            let li_z1 = integrated_legendre_homog_all(p, s0, 0.0);

            for k in 0..=p {
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                let sc = 1.0 + lk[k].0.abs();
                assert!((lk_sw[k].0 - sign * lk[k].0).abs() < 1e-13 * sc);
                // Euler homogeneous theorem: s0 * d/ds0 + s1 * d/ds1 = k * f
                let euler = s0 * lk[k].1 + s1 * lk[k].2;
                assert!((euler - k as f64 * lk[k].0).abs() < 1e-13 * sc);
            }
            assert_eq!(li[0].0, 0.0);
            assert_eq!(li[1].0, 0.0);
            assert!((li[2].0 + s0 * s1).abs() < 1e-15);
            for i in 2..=p {
                let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
                let sc = 1.0 + li[i].0.abs();
                assert!((li_sw[i].0 - sign * li[i].0).abs() < 1e-14 * sc);
                assert!(li_z0[i].0.abs() < 1e-14, "L_{i}(0, s1) = {}", li_z0[i].0);
                assert!(li_z1[i].0.abs() < 1e-14, "L_{i}(s0, 0) = {}", li_z1[i].0);
                // Exact derivative identity: d/ds1 L_i - d/ds0 L_i = \mathcal{L}_{i-1}
                let diff = li[i].2 - li[i].1;
                assert!(
                    (diff - lk[i - 1].0).abs() < 1e-13 * (1.0 + lk[i - 1].0.abs()),
                    "i={i}: diff={diff}, L_{}={}",
                    i - 1,
                    lk[i - 1].0
                );
            }
        }
    }

    #[test]
    fn jacobi_and_integrated_jacobi_properties_and_fd() {
        let p = 8usize;
        for alpha in [0u32, 1, 2, 4, 8, 14] {
            check_fd_partials("P_k^a", p, Some(alpha), |n, s0, s1| {
                jacobi_homog_all(n, alpha, s0, s1)
            });
            check_fd_partials("L_j^a", p, Some(alpha), |n, s0, s1| {
                integrated_jacobi_homog_all(n, alpha, s0, s1)
            });

            // Check vanishing at s1 = 0, Euler homogeneity, and exact antiderivative identity
            // along the ray s0 + s1 = 1: d/ds1 L_j^\alpha(1 - s1, s1) = P_{j-1}^{(\alpha,0)}(2 s1 - 1).
            for &(s0, s1) in &[(0.23, 0.77), (0.61, 0.39), (0.15, 0.41)] {
                let pj = jacobi_homog_all(p, alpha, s0, s1);
                let lj = integrated_jacobi_homog_all(p, alpha, s0, s1);
                let lj_z1 = integrated_jacobi_homog_all(p, alpha, s0, 0.0);
                assert_eq!(lj[0].0, 0.0);
                assert!((lj[1].0 - s1).abs() < 1e-15);
                for j in 1..=p {
                    let sc = 1.0 + lj[j].0.abs();
                    assert!(
                        lj_z1[j].0.abs() < 1e-13 * (1.0 + pj[j].0.abs()),
                        "alpha={alpha} j={j}: L_j^a(s0, 0) = {}",
                        lj_z1[j].0
                    );
                    let euler = s0 * lj[j].1 + s1 * lj[j].2;
                    assert!(
                        (euler - j as f64 * lj[j].0).abs() < 1e-12 * sc,
                        "alpha={alpha} j={j}: euler={euler} vs {}",
                        j as f64 * lj[j].0
                    );
                    if j >= 2 {
                        let d_along = lj[j].2 - lj[j].1;
                        let target = pj[j - 1].0;
                        let tsc = 1.0 + target.abs();
                        assert!(
                            (d_along - target).abs() < 1e-12 * tsc,
                            "alpha={alpha} j={j} at ({s0},{s1}): d_along={d_along} target={target}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn alpha_zero_jacobi_reduces_to_legendre() {
        let p = 8usize;
        let (s0, s1) = (0.31, 0.47);
        let lk = legendre_homog_all(p, s0, s1);
        let pk = jacobi_homog_all(p, 0, s0, s1);
        let li = integrated_legendre_homog_all(p, s0, s1);
        let lj = integrated_jacobi_homog_all(p, 0, s0, s1);
        for k in 0..=p {
            assert!((lk[k].0 - pk[k].0).abs() < 1e-14);
            if k >= 2 {
                assert!((li[k].0 - lj[k].0).abs() < 1e-14);
                assert!((li[k].1 - lj[k].1).abs() < 1e-14);
                assert!((li[k].2 - lj[k].2).abs() < 1e-14);
            }
        }
    }
}
