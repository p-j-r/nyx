// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 1..=MAX_HP_ORDER`) curved-geometry reference nodes, canonical entity
//! interpolation helpers, and exact nodal-to-hierarchical `hp::h1` modal projection.
//!
//! All shared boundary entities (`edge`, `tri_face`, `quad_face`) use canonical global-vertex-ID
//! ordering matching [`crate::mesh::mixed`] and [`crate::hp::h1`], ensuring exact `C^0` position
//! agreement across adjacent cells of arbitrary shapes (`Tet-Tet`, `Prism-Prism`, `Hex-Hex`,
//! `Tet-Prism`, `Prism-Hex`, `Tri-Tri`, `Quad-Quad`, `Tri-Quad`) under all orientation permutations.
//!
//! Small dense Vandermonde inverses are precomputed once per `(entity, order)` via [`OnceLock`],
//! with Kronecker factorization for tensor-product entities (`Quad`, `Prism`, `Hex`) so projection
//! stays fast and well-conditioned up to [`MAX_HP_ORDER`] = 8.

use crate::fem_mixed::cell_corner_ref_coords;
use crate::hp::h1::eval_h1_into;
use crate::hp::poly::{
    integrated_jacobi_homog_into, integrated_legendre_homog_into, HEX_VERTEX_BITS,
};
use crate::hp::{h1_entity_counts, CellOrders, CellOrientation, MAX_HP_ORDER};
use crate::mesh::cells::CellType;
use crate::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, d3_apply, d3_perm_for_keys,
    d4_apply, d4_dihedral_for_keys,
};
use std::sync::OnceLock;

/// Borrowed high-order entity geometry record: `(order, interior_nodes)`.
pub type EntityGeomRef<'a> = (u8, &'a [[f64; 3]]);

/// Exact `order + 1` 1D Gauss–Lobatto–Legendre (GLL) nodes mapped to `[0.0, 1.0]`
/// for `order in 1..=MAX_HP_ORDER`.
///
/// Guarantees `t[0] == 0.0`, `t[order] == 1.0`, strict ascending monotonicity, and exact
/// symmetry `t[order - k] == 1.0 - t[k]`.
pub fn gauss_lobatto_01(order: usize) -> Vec<f64> {
    assert!(
        (1..=MAX_HP_ORDER).contains(&order),
        "GLL order {order} out of supported range 1..={MAX_HP_ORDER}"
    );
    if order == 1 {
        return vec![0.0, 1.0];
    }
    if order == 2 {
        return vec![0.0, 0.5, 1.0];
    }
    let mut t = vec![0.0; order + 1];
    t[0] = 0.0;
    t[order] = 1.0;
    let pf = order as f64;
    let half = order.div_ceil(2);
    for k in 1..half {
        // Chebyshev–Lobatto starting guess strictly inside the Newton basin for p <= 8.
        let mut x = -(std::f64::consts::PI * (k as f64) / pf).cos();
        for _ in 0..64 {
            let (mut p0, mut p1) = (1.0, x);
            for n in 2..=order {
                let nf = n as f64;
                let p2 = ((2.0 * nf - 1.0) * x * p1 - (nf - 1.0) * p0) / nf;
                p0 = p1;
                p1 = p2;
            }
            let one_m_x2 = 1.0 - x * x;
            // P'_p(x) = p (P_{p-1}(x) - x P_p(x)) / (1 - x^2)
            let dp = pf * (p0 - x * p1) / one_m_x2;
            // Legendre ODE: (1 - x^2) P''_p(x) = 2 x P'_p(x) - p (p + 1) P_p(x)
            let ddp = (2.0 * x * dp - pf * (pf + 1.0) * p1) / one_m_x2;
            let dx = dp / ddp;
            x -= dx;
            if dx.abs() <= 1e-15 * (1.0 + x.abs()) {
                break;
            }
        }
        // Round on [0.5, 1.0] first so Sterbenz's lemma makes `t[k] == 1.0 - t[order - k]` exact bit-for-bit for all k.
        let v = 0.5 * (1.0 - x);
        t[order - k] = v;
        t[k] = 1.0 - v;
    }
    if order.is_multiple_of(2) {
        t[order / 2] = 0.5;
    }
    t
}

/// Canonical `order - 1` interior GLL nodes in `(0.0, 1.0)` along edge `a -> b`.
pub fn edge_interior_nodes_01(order: usize) -> Vec<f64> {
    if order <= 1 {
        return Vec::new();
    }
    let t = gauss_lobatto_01(order);
    t[1..order].to_vec()
}

/// Canonical `(order - 1) * (order - 2) / 2` `S_3`-symmetric Blyth–Pozrikidis
/// GLL-barycentric interior nodes `[l0, l1, l2]` on a triangular face for `order >= 3`.
pub fn tri_face_interior_bary(order: usize) -> Vec<[f64; 3]> {
    if order < 3 {
        return Vec::new();
    }
    let t = gauss_lobatto_01(order);
    let mut out = Vec::with_capacity((order - 1) * (order - 2) / 2);
    for i in 1..order {
        for j in 1..(order - i) {
            let k = order - i - j;
            let l0 = (1.0 + 2.0 * t[i] - t[j] - t[k]) / 3.0;
            let l1 = (1.0 + 2.0 * t[j] - t[k] - t[i]) / 3.0;
            let l2 = 1.0 - l0 - l1;
            out.push([l0, l1, l2]);
        }
    }
    out
}

/// Canonical `(order - 1)^2` tensor-product interior GLL nodes `[u, v]` in `(0, 1)^2`
/// (`i` outer, `j` inner, `(0,0)=q0, (1,0)=q1, (1,1)=q2, (0,1)=q3`) for `order >= 2`.
pub fn quad_face_interior_nodes_01(order: usize) -> Vec<[f64; 2]> {
    if order < 2 {
        return Vec::new();
    }
    let t = gauss_lobatto_01(order);
    let mut out = Vec::with_capacity((order - 1) * (order - 1));
    for i in 1..order {
        for j in 1..order {
            out.push([t[i], t[j]]);
        }
    }
    out
}

/// Optional explicit interior geometry node positions in cell reference coordinates for `ct`
/// at polynomial order `order`.
pub fn cell_interior_ref_nodes(ct: CellType, order: usize) -> Vec<[f64; 3]> {
    match ct {
        CellType::Tri => tri_face_interior_bary(order)
            .into_iter()
            .map(|l| [l[1], l[2], 0.0])
            .collect(),
        CellType::Quad => quad_face_interior_nodes_01(order)
            .into_iter()
            .map(|[u, v]| [2.0 * u - 1.0, 2.0 * v - 1.0, 0.0])
            .collect(),
        CellType::Tet => {
            if order < 4 {
                return Vec::new();
            }
            let t = gauss_lobatto_01(order);
            let mut out = Vec::with_capacity((order - 1) * (order - 2) * (order - 3) / 6);
            for i in 1..order {
                for j in 1..(order - i) {
                    for k in 1..(order - i - j) {
                        let l = order - i - j - k;
                        let l0 = (1.0 + 3.0 * t[i] - t[j] - t[k] - t[l]) / 4.0;
                        let l1 = (1.0 + 3.0 * t[j] - t[k] - t[l] - t[i]) / 4.0;
                        let l2 = (1.0 + 3.0 * t[k] - t[l] - t[i] - t[j]) / 4.0;
                        let l3 = 1.0 - l0 - l1 - l2;
                        let _ = l0;
                        out.push([l1, l2, l3]);
                    }
                }
            }
            out
        }
        CellType::Prism => {
            if order < 3 {
                return Vec::new();
            }
            let tri = tri_face_interior_bary(order);
            let t = gauss_lobatto_01(order);
            let mut out = Vec::with_capacity(tri.len() * (order - 1));
            for l in &tri {
                for &tk in &t[1..order] {
                    out.push([l[1], l[2], 2.0 * tk - 1.0]);
                }
            }
            out
        }
        CellType::Hex => {
            if order < 2 {
                return Vec::new();
            }
            let t = gauss_lobatto_01(order);
            let m = order - 1;
            let mut out = Vec::with_capacity(m * m * m);
            for &ti in &t[1..order] {
                let x = 2.0 * ti - 1.0;
                for &tj in &t[1..order] {
                    let y = 2.0 * tj - 1.0;
                    for &tk in &t[1..order] {
                        let z = 2.0 * tk - 1.0;
                        out.push([x, y, z]);
                    }
                }
            }
            out
        }
    }
}

/// Expected number of interior nodes on a single edge of polynomial order `order`.
#[inline]
pub fn edge_interior_node_count(order: usize) -> usize {
    order.saturating_sub(1)
}

/// Expected number of interior nodes on a triangular face of polynomial order `order`.
#[inline]
pub fn tri_face_interior_node_count(order: usize) -> usize {
    if order >= 3 {
        (order - 1) * (order - 2) / 2
    } else {
        0
    }
}

/// Expected number of interior nodes on a quadrilateral face of polynomial order `order`.
#[inline]
pub fn quad_face_interior_node_count(order: usize) -> usize {
    if order >= 2 {
        (order - 1) * (order - 1)
    } else {
        0
    }
}

/// Expected number of explicit interior nodes on a cell of shape `ct` and polynomial order `order`.
#[inline]
pub fn cell_interior_node_count(ct: CellType, order: usize) -> usize {
    if order == 0 || order > MAX_HP_ORDER {
        return 0;
    }
    h1_entity_counts(ct, &CellOrders::uniform(order as u8)).n_cell_dofs
}

// ------------------------------------------------------------------ dense Vandermonde inverses

/// Computes the exact inverse of a row-major `n x n` matrix using Gaussian elimination with
/// partial pivoting.
fn invert_dense_matrix(a_in: &[f64], n: usize) -> Vec<f64> {
    let mut a = a_in.to_vec();
    let mut inv = vec![0.0; n * n];
    for i in 0..n {
        inv[i * n + i] = 1.0;
    }
    for col in 0..n {
        let mut piv_row = col;
        let mut piv_abs = a[col * n + col].abs();
        for r in (col + 1)..n {
            let v = a[r * n + col].abs();
            if v > piv_abs {
                piv_abs = v;
                piv_row = r;
            }
        }
        assert!(
            piv_abs > 1e-14,
            "singular Vandermonde block (size {n}) at column {col}: pivot={piv_abs:e}"
        );
        if piv_row != col {
            for k in col..n {
                a.swap(col * n + k, piv_row * n + k);
            }
            for k in 0..n {
                inv.swap(col * n + k, piv_row * n + k);
            }
        }
        let diag = a[col * n + col];
        let inv_diag = 1.0 / diag;
        for k in col..n {
            a[col * n + k] *= inv_diag;
        }
        for k in 0..n {
            inv[col * n + k] *= inv_diag;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r * n + col];
            if f == 0.0 {
                continue;
            }
            a[r * n + col] = 0.0;
            for k in (col + 1)..n {
                let ak = a[col * n + k];
                a[r * n + k] -= f * ak;
            }
            for k in 0..n {
                let ik = inv[col * n + k];
                inv[r * n + k] -= f * ik;
            }
        }
    }
    inv
}

/// Evaluates `V_edge^{-1}` for `order in 2..=MAX_HP_ORDER`, cached via [`OnceLock`].
///
/// `V_edge[r, m] = L_{m + 2}(1 - t[r + 1], t[r + 1])` for `r, m in 0..(order - 1)`.
fn edge_vandermonde_inv(order: usize) -> &'static [f64] {
    static CACHE: [OnceLock<Vec<f64>>; MAX_HP_ORDER + 1] =
        [const { OnceLock::new() }; MAX_HP_ORDER + 1];
    CACHE[order]
        .get_or_init(|| {
            let t = edge_interior_nodes_01(order);
            let m = t.len();
            let mut v = vec![0.0; m * m];
            let mut buf = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
            for (r, &tr) in t.iter().enumerate() {
                integrated_legendre_homog_into(order, 1.0 - tr, tr, &mut buf);
                for c in 0..m {
                    v[r * m + c] = buf[c + 2].0;
                }
            }
            invert_dense_matrix(&v, m)
        })
        .as_slice()
}

/// Evaluates `V_tri^{-1}` for `order in 3..=MAX_HP_ORDER` and `D_3` permutation `perm in 0..6`,
/// cached via [`OnceLock`].
///
/// When `perm == 0` (canonical tri face or identity-oriented 2D `Tri`), rows are
/// `tri_face_interior_bary(order)` and columns are `H1Sink::tri_bubbles` in canonical order.
/// When `perm != 0` (used for 2D `Tri` cells whose cell bubbles use local vertex order `[0, 1, 2]`
/// while stored nodes follow canonical sorted vertex order), row `r` places canonical barycentric
/// coordinates onto local vertices via inverse `d3_perm`.
fn tri_vandermonde_inv(order: usize, perm: u8) -> &'static [f64] {
    static CACHE: [[OnceLock<Vec<f64>>; 6]; MAX_HP_ORDER + 1] =
        [const { [const { OnceLock::new() }; 6] }; MAX_HP_ORDER + 1];
    CACHE[order][perm as usize]
        .get_or_init(|| {
            let canon_pts = tri_face_interior_bary(order);
            let m = canon_pts.len();
            let mut v = vec![0.0; m * m];
            let mut b0 = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
            let mut b1 = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
            let local_verts = d3_apply(perm, [0usize, 1, 2]);
            for (r, &wc) in canon_pts.iter().enumerate() {
                let mut lam = [0.0; 3];
                for k in 0..3 {
                    lam[local_verts[k]] = wc[k];
                }
                let t01 = lam[0] + lam[1];
                integrated_legendre_homog_into(order - 1, lam[0], lam[1], &mut b0);
                let mut col = 0;
                for i in 2..order {
                    let li = b0[i].0;
                    let j_max = order - i;
                    integrated_jacobi_homog_into(j_max, (2 * i) as u32, t01, lam[2], &mut b1);
                    for j in 1..=j_max {
                        v[r * m + col] = li * b1[j].0;
                        col += 1;
                    }
                }
                debug_assert_eq!(col, m);
            }
            invert_dense_matrix(&v, m)
        })
        .as_slice()
}

/// Evaluates `V_tet^{-1}` for `order in 4..=MAX_HP_ORDER`, cached via [`OnceLock`].
fn tet_vandermonde_inv(order: usize) -> &'static [f64] {
    static CACHE: [OnceLock<Vec<f64>>; MAX_HP_ORDER + 1] =
        [const { OnceLock::new() }; MAX_HP_ORDER + 1];
    CACHE[order]
        .get_or_init(|| {
            let pts = cell_interior_ref_nodes(CellType::Tet, order);
            let m = pts.len();
            let mut v = vec![0.0; m * m];
            let mut b0 = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
            let mut b1 = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
            let mut b2 = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
            for (r, &xi) in pts.iter().enumerate() {
                let l0 = 1.0 - xi[0] - xi[1] - xi[2];
                let l1 = xi[0];
                let l2 = xi[1];
                let l3 = xi[2];
                let t01 = l0 + l1;
                let t012 = t01 + l2;
                integrated_legendre_homog_into(order - 2, l0, l1, &mut b0);
                let mut col = 0;
                for i in 2..(order - 1) {
                    let li = b0[i].0;
                    let j_max = order - 1 - i;
                    integrated_jacobi_homog_into(j_max, (2 * i) as u32, t01, l2, &mut b1);
                    for j in 1..=j_max {
                        let lij = li * b1[j].0;
                        let k_max = order - i - j;
                        integrated_jacobi_homog_into(
                            k_max,
                            (2 * (i + j)) as u32,
                            t012,
                            l3,
                            &mut b2,
                        );
                        for k in 1..=k_max {
                            v[r * m + col] = lij * b2[k].0;
                            col += 1;
                        }
                    }
                }
                debug_assert_eq!(col, m);
            }
            invert_dense_matrix(&v, m)
        })
        .as_slice()
}

/// Applies a cached `m x m` inverse matrix to 3-component RHS vectors, returning `m` modal vectors.
#[inline]
fn apply_inv_vec3(inv: &[f64], m: usize, rhs: &[[f64; 3]], out: &mut [[f64; 3]]) {
    for i in 0..m {
        let row = &inv[i * m..(i + 1) * m];
        let mut acc = [0.0; 3];
        for r in 0..m {
            let w = row[r];
            acc[0] += w * rhs[r][0];
            acc[1] += w * rhs[r][1];
            acc[2] += w * rhs[r][2];
        }
        out[i] = acc;
    }
}

/// Applies `(V_edge^{-1} ⊗ V_edge^{-1})` to an `m x m` grid (`i` outer, `j` inner) of 3-vectors.
fn apply_quad_kron_inv(order: usize, rhs: &[[f64; 3]], out: &mut [[f64; 3]]) {
    let m = order - 1;
    let inv = edge_vandermonde_inv(order);
    let mut tmp = vec![[0.0; 3]; m * m];
    // Transform outer index `i` (stride `m`) for each `j`.
    for i in 0..m {
        let row = &inv[i * m..(i + 1) * m];
        for j in 0..m {
            let mut acc = [0.0; 3];
            for r in 0..m {
                let w = row[r];
                let val = rhs[r * m + j];
                acc[0] += w * val[0];
                acc[1] += w * val[1];
                acc[2] += w * val[2];
            }
            tmp[i * m + j] = acc;
        }
    }
    // Transform inner index `j` (stride `1`) for each `i`.
    for i in 0..m {
        let base = i * m;
        for j in 0..m {
            let row = &inv[j * m..(j + 1) * m];
            let mut acc = [0.0; 3];
            for r in 0..m {
                let w = row[r];
                let val = tmp[base + r];
                acc[0] += w * val[0];
                acc[1] += w * val[1];
                acc[2] += w * val[2];
            }
            out[base + j] = acc;
        }
    }
}

/// Applies `(V_edge^{-1} ⊗ V_edge^{-1} ⊗ V_edge^{-1})` to an `m^3` grid (`i`, `j`, `k`).
fn apply_hex_kron_inv(order: usize, rhs: &[[f64; 3]], out: &mut [[f64; 3]]) {
    let m = order - 1;
    let m2 = m * m;
    let inv = edge_vandermonde_inv(order);
    let mut tmp1 = vec![[0.0; 3]; m * m2];
    let mut tmp2 = vec![[0.0; 3]; m * m2];

    // Axis 0 (`i`).
    for i in 0..m {
        let row = &inv[i * m..(i + 1) * m];
        for jk in 0..m2 {
            let mut acc = [0.0; 3];
            for r in 0..m {
                let w = row[r];
                let v = rhs[r * m2 + jk];
                acc[0] += w * v[0];
                acc[1] += w * v[1];
                acc[2] += w * v[2];
            }
            tmp1[i * m2 + jk] = acc;
        }
    }
    // Axis 1 (`j`).
    for i in 0..m {
        let ib = i * m2;
        for j in 0..m {
            let row = &inv[j * m..(j + 1) * m];
            for k in 0..m {
                let mut acc = [0.0; 3];
                for r in 0..m {
                    let w = row[r];
                    let v = tmp1[ib + r * m + k];
                    acc[0] += w * v[0];
                    acc[1] += w * v[1];
                    acc[2] += w * v[2];
                }
                tmp2[ib + j * m + k] = acc;
            }
        }
    }
    // Axis 2 (`k`).
    for ij in 0..m2 {
        let base = ij * m;
        for k in 0..m {
            let row = &inv[k * m..(k + 1) * m];
            let mut acc = [0.0; 3];
            for r in 0..m {
                let w = row[r];
                let v = tmp2[base + r];
                acc[0] += w * v[0];
                acc[1] += w * v[1];
                acc[2] += w * v[2];
            }
            out[base + k] = acc;
        }
    }
}

/// Applies `(V_tri^{-1} ⊗ V_edge^{-1})` to a Prism interior grid (`nt` outer, `nz` inner).
fn apply_prism_kron_inv(order: usize, rhs: &[[f64; 3]], out: &mut [[f64; 3]]) {
    let nt = tri_face_interior_node_count(order);
    let nz = order - 1;
    let inv_tri = tri_vandermonde_inv(order, 0);
    let inv_z = edge_vandermonde_inv(order);
    let mut tmp = vec![[0.0; 3]; nt * nz];

    for t in 0..nt {
        let row = &inv_tri[t * nt..(t + 1) * nt];
        for z in 0..nz {
            let mut acc = [0.0; 3];
            for r in 0..nt {
                let w = row[r];
                let v = rhs[r * nz + z];
                acc[0] += w * v[0];
                acc[1] += w * v[1];
                acc[2] += w * v[2];
            }
            tmp[t * nz + z] = acc;
        }
    }
    for t in 0..nt {
        let base = t * nz;
        for z in 0..nz {
            let row = &inv_z[z * nz..(z + 1) * nz];
            let mut acc = [0.0; 3];
            for r in 0..nz {
                let w = row[r];
                let v = tmp[base + r];
                acc[0] += w * v[0];
                acc[1] += w * v[1];
                acc[2] += w * v[2];
            }
            out[base + z] = acc;
        }
    }
}

/// Evaluates the partial `H¹` geometry map at `xi` using `coeffs[0..n_active]` (length may be
/// smaller than `total` when higher-dimension entities are still unset at order 1).
#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_partial_residual(
    ct: CellType,
    ord: &CellOrders,
    orient: &CellOrientation,
    xi: [f64; 3],
    target: [f64; 3],
    coeffs: &[[f64; 3]],
    val_buf: &mut [f64],
    grad_buf: &mut [[f64; 3]],
) -> [f64; 3] {
    eval_h1_into(ct, ord, orient, xi, val_buf, grad_buf);
    let mut res = target;
    for (a, c) in coeffs.iter().enumerate() {
        let va = val_buf[a];
        res[0] -= va * c[0];
        res[1] -= va * c[1];
        res[2] -= va * c[2];
    }
    res
}

/// Maps canonical triangular-face barycentric coordinates `wc` (ordered by `d3_apply(perm, lf)`)
/// to cell `ct` reference coordinates.
#[inline]
fn tri_bary_to_cell_ref(ct: CellType, lf: [usize; 3], perm: u8, wc: [f64; 3]) -> [f64; 3] {
    let corners = cell_corner_ref_coords(ct);
    let canon_verts = d3_apply(perm, lf);
    let mut xi = [0.0; 3];
    for k in 0..3 {
        let ck = corners[canon_verts[k]];
        xi[0] += wc[k] * ck[0];
        xi[1] += wc[k] * ck[1];
        xi[2] += wc[k] * ck[2];
    }
    xi
}

/// Maps canonical quadrilateral-face `[u, v]` in `[0, 1]^2` (ordered by `d4_apply(dih, lq)`)
/// to cell `ct` reference coordinates.
#[inline]
fn quad_uv_to_cell_ref(ct: CellType, lq: [usize; 4], dih: u8, uv: [f64; 2]) -> [f64; 3] {
    let corners = cell_corner_ref_coords(ct);
    let c = d4_apply(dih, lq);
    let (u, v) = (uv[0], uv[1]);
    let w = [(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v];
    let mut xi = [0.0; 3];
    for k in 0..4 {
        let ck = corners[c[k]];
        xi[0] += w[k] * ck[0];
        xi[1] += w[k] * ck[1];
        xi[2] += w[k] * ck[2];
    }
    xi
}

/// Projects canonical nodal entity geometry of a single cell into exact oriented hierarchical
/// `hp::h1` modal coefficients `(orders, orient, coeffs)`.
///
/// Evaluation via `eval_h1_into(ct, &orders, &orient, xi, ...)` reproduces every supplied corner,
/// edge interior node, face interior node, and optional cell interior node to machine precision
/// (`< 1e-13`), and smoothly blends the interior via transfinite `hp::h1` prolongation when
/// `explicit_cell_nodes` is `None` (`orders.cell = 1`, zero cell bubble modes).
///
/// Entity node slices follow [`cell_local_edges`], [`cell_local_tri_faces`], and
/// [`cell_local_quad_faces`] order, except on 2D cells where `tri_face_nodes` (for `Tri`) or
/// `quad_face_nodes` (for `Quad`) may hold one canonical sorted/dihedral-ordered entry when
/// `explicit_cell_nodes` is `None`.
pub fn project_cell_geom_to_h1_modes(
    ct: CellType,
    corners: &[[f64; 3]],
    cell_vids: &[u32],
    edge_nodes: &[Option<EntityGeomRef<'_>>],
    tri_face_nodes: &[Option<EntityGeomRef<'_>>],
    quad_face_nodes: &[Option<EntityGeomRef<'_>>],
    explicit_cell_nodes: Option<EntityGeomRef<'_>>,
) -> (CellOrders, CellOrientation, Vec<[f64; 3]>) {
    let nv = ct.nv();
    assert_eq!(corners.len(), nv, "corners length mismatch for {ct:?}");
    assert_eq!(cell_vids.len(), nv, "cell_vids length mismatch for {ct:?}");
    let orient = CellOrientation::from_cell_vertices(ct, cell_vids);
    let mut orders = CellOrders::uniform(1);

    let local_edges = cell_local_edges(ct);
    let local_tris = cell_local_tri_faces(ct);
    let local_quads = cell_local_quad_faces(ct);

    assert_eq!(
        edge_nodes.len(),
        local_edges.len(),
        "edge_nodes length mismatch for {ct:?}"
    );
    if ct.dim() == 3 {
        assert_eq!(
            tri_face_nodes.len(),
            local_tris.len(),
            "tri_face_nodes length mismatch for {ct:?}"
        );
        assert_eq!(
            quad_face_nodes.len(),
            local_quads.len(),
            "quad_face_nodes length mismatch for {ct:?}"
        );
    }

    // Determine active orders per entity.
    for (e, en) in edge_nodes.iter().enumerate() {
        if let Some((p, pts)) = *en {
            let pu = p as usize;
            if pu >= 2 {
                assert!(
                    pu <= MAX_HP_ORDER,
                    "edge order {p} exceeds MAX_HP_ORDER={MAX_HP_ORDER}"
                );
                assert_eq!(
                    pts.len(),
                    edge_interior_node_count(pu),
                    "edge {e} order {p}: expected {} nodes, got {}",
                    edge_interior_node_count(pu),
                    pts.len()
                );
                orders.edges[e] = p;
            }
        }
    }

    if ct.dim() == 3 {
        for (f, fn_opt) in tri_face_nodes.iter().enumerate() {
            if let Some((p, pts)) = *fn_opt {
                let pu = p as usize;
                if pu >= 3 {
                    assert!(
                        pu <= MAX_HP_ORDER,
                        "tri face order {p} exceeds MAX_HP_ORDER={MAX_HP_ORDER}"
                    );
                    assert_eq!(
                        pts.len(),
                        tri_face_interior_node_count(pu),
                        "tri face {f} order {p}: expected {} nodes, got {}",
                        tri_face_interior_node_count(pu),
                        pts.len()
                    );
                    orders.tri_faces[f] = p;
                }
            }
        }
        for (f, qn_opt) in quad_face_nodes.iter().enumerate() {
            if let Some((p, pts)) = *qn_opt {
                let pu = p as usize;
                if pu >= 2 {
                    assert!(
                        pu <= MAX_HP_ORDER,
                        "quad face order {p} exceeds MAX_HP_ORDER={MAX_HP_ORDER}"
                    );
                    assert_eq!(
                        pts.len(),
                        quad_face_interior_node_count(pu),
                        "quad face {f} order {p}: expected {} nodes, got {}",
                        quad_face_interior_node_count(pu),
                        pts.len()
                    );
                    orders.quad_faces[f] = p;
                }
            }
        }
        if let Some((p, pts)) = explicit_cell_nodes {
            let pu = p as usize;
            let need = cell_interior_node_count(ct, pu);
            if need > 0 {
                assert!(
                    pu <= MAX_HP_ORDER,
                    "cell order {p} exceeds MAX_HP_ORDER={MAX_HP_ORDER}"
                );
                assert_eq!(
                    pts.len(),
                    need,
                    "cell {ct:?} order {p}: expected {need} interior nodes, got {}",
                    pts.len()
                );
                orders.cell = p;
            }
        }
    } else {
        // 2D cells: explicit_cell_nodes (local cell order) takes precedence over canonical face entry.
        let cell_opt = explicit_cell_nodes
            .filter(|(p, _)| cell_interior_node_count(ct, *p as usize) > 0)
            .or_else(|| match ct {
                CellType::Tri => tri_face_nodes
                    .first()
                    .copied()
                    .flatten()
                    .filter(|(p, _)| (*p as usize) >= 3),
                CellType::Quad => quad_face_nodes
                    .first()
                    .copied()
                    .flatten()
                    .filter(|(p, _)| (*p as usize) >= 2),
                _ => None,
            });
        if let Some((p, pts)) = cell_opt {
            let pu = p as usize;
            let need = cell_interior_node_count(ct, pu);
            assert!(
                pu <= MAX_HP_ORDER,
                "2D cell order {p} exceeds MAX_HP_ORDER={MAX_HP_ORDER}"
            );
            assert_eq!(
                pts.len(),
                need,
                "2D {ct:?} order {p}: expected {need} interior nodes, got {}",
                pts.len()
            );
            orders.cell = p;
        }
    }

    let counts = h1_entity_counts(ct, &orders);
    let mut coeffs = vec![[0.0; 3]; counts.total];

    // 1. Vertices.
    coeffs[..nv].copy_from_slice(corners);

    // 2. Edges (independent along each edge in canonical global-ID direction).
    let mut cursor = nv;
    for (e, &(la, lb)) in local_edges.iter().enumerate() {
        let pe = orders.edges[e] as usize;
        let m = counts.edge_counts[e];
        if m > 0 {
            let (_, pts) = edge_nodes[e].unwrap();
            let (pa, pb) = if orient.edge_signs[e] >= 0 {
                (corners[la], corners[lb])
            } else {
                (corners[lb], corners[la])
            };
            let t_nodes = edge_interior_nodes_01(pe);
            let mut rhs = vec![[0.0; 3]; m];
            for r in 0..m {
                let tr = t_nodes[r];
                let om = 1.0 - tr;
                rhs[r] = [
                    pts[r][0] - (om * pa[0] + tr * pb[0]),
                    pts[r][1] - (om * pa[1] + tr * pb[1]),
                    pts[r][2] - (om * pa[2] + tr * pb[2]),
                ];
            }
            apply_inv_vec3(
                edge_vandermonde_inv(pe),
                m,
                &rhs,
                &mut coeffs[cursor..cursor + m],
            );
            cursor += m;
        }
    }

    // Scratch orders with only vertices + edges active for subtracting boundary modes on faces.
    let ve_orders = CellOrders {
        edges: orders.edges,
        tri_faces: [1; 4],
        quad_faces: [1; 6],
        cell: 1,
    };
    let n_ve = nv + counts.n_edge_dofs;
    let mut val_buf = vec![0.0; counts.total];
    let mut grad_buf = vec![[0.0; 3]; counts.total];

    // 3. 3D triangular faces.
    if ct.dim() == 3 {
        for (f, &lf) in local_tris.iter().enumerate() {
            let pf = orders.tri_faces[f] as usize;
            let m = counts.tri_face_counts[f];
            if m > 0 {
                let (_, pts) = tri_face_nodes[f].unwrap();
                let bary_pts = tri_face_interior_bary(pf);
                let mut rhs = vec![[0.0; 3]; m];
                for r in 0..m {
                    let xi = tri_bary_to_cell_ref(ct, lf, orient.tri_perms[f], bary_pts[r]);
                    rhs[r] = eval_partial_residual(
                        ct,
                        &ve_orders,
                        &orient,
                        xi,
                        pts[r],
                        &coeffs[..n_ve],
                        &mut val_buf,
                        &mut grad_buf,
                    );
                }
                apply_inv_vec3(
                    tri_vandermonde_inv(pf, 0),
                    m,
                    &rhs,
                    &mut coeffs[cursor..cursor + m],
                );
                cursor += m;
            }
        }

        // 4. 3D quadrilateral faces.
        for (f, &lq) in local_quads.iter().enumerate() {
            let pf = orders.quad_faces[f] as usize;
            let m = counts.quad_face_counts[f];
            if m > 0 {
                let (_, pts) = quad_face_nodes[f].unwrap();
                let uv_pts = quad_face_interior_nodes_01(pf);
                let mut rhs = vec![[0.0; 3]; m];
                for r in 0..m {
                    let xi = quad_uv_to_cell_ref(ct, lq, orient.quad_dihedrals[f], uv_pts[r]);
                    rhs[r] = eval_partial_residual(
                        ct,
                        &ve_orders,
                        &orient,
                        xi,
                        pts[r],
                        &coeffs[..n_ve],
                        &mut val_buf,
                        &mut grad_buf,
                    );
                }
                apply_quad_kron_inv(pf, &rhs, &mut coeffs[cursor..cursor + m]);
                cursor += m;
            }
        }
    }

    // 5. Cell interior modes (2D face or 3D volume).
    let mc = counts.n_cell_dofs;
    if mc > 0 {
        let pc = orders.cell as usize;
        let bdry_orders = CellOrders {
            edges: orders.edges,
            tri_faces: orders.tri_faces,
            quad_faces: orders.quad_faces,
            cell: 1,
        };
        let n_bdry = counts.total - mc;
        debug_assert_eq!(cursor, n_bdry);
        let (bdry_coeffs, out_slice) = coeffs.split_at_mut(n_bdry);
        let out_slice = &mut out_slice[..mc];

        if ct.dim() == 2 {
            let use_explicit = explicit_cell_nodes
                .is_some_and(|(p, _)| cell_interior_node_count(ct, p as usize) > 0);
            match ct {
                CellType::Tri => {
                    if use_explicit {
                        let (_, pts) = explicit_cell_nodes.unwrap();
                        let ref_pts = cell_interior_ref_nodes(CellType::Tri, pc);
                        let mut rhs = vec![[0.0; 3]; mc];
                        for r in 0..mc {
                            rhs[r] = eval_partial_residual(
                                ct,
                                &bdry_orders,
                                &orient,
                                ref_pts[r],
                                pts[r],
                                &bdry_coeffs[..n_bdry],
                                &mut val_buf,
                                &mut grad_buf,
                            );
                        }
                        apply_inv_vec3(tri_vandermonde_inv(pc, 0), mc, &rhs, out_slice);
                    } else {
                        let (_, pts) = tri_face_nodes[0].unwrap();
                        let perm = d3_perm_for_keys([cell_vids[0], cell_vids[1], cell_vids[2]]);
                        let bary_pts = tri_face_interior_bary(pc);
                        let mut rhs = vec![[0.0; 3]; mc];
                        for r in 0..mc {
                            let xi =
                                tri_bary_to_cell_ref(CellType::Tri, [0, 1, 2], perm, bary_pts[r]);
                            rhs[r] = eval_partial_residual(
                                ct,
                                &bdry_orders,
                                &orient,
                                xi,
                                pts[r],
                                &bdry_coeffs[..n_bdry],
                                &mut val_buf,
                                &mut grad_buf,
                            );
                        }
                        apply_inv_vec3(tri_vandermonde_inv(pc, perm), mc, &rhs, out_slice);
                    }
                }
                CellType::Quad => {
                    if use_explicit {
                        let (_, pts) = explicit_cell_nodes.unwrap();
                        let ref_pts = cell_interior_ref_nodes(CellType::Quad, pc);
                        let mut rhs = vec![[0.0; 3]; mc];
                        for r in 0..mc {
                            rhs[r] = eval_partial_residual(
                                ct,
                                &bdry_orders,
                                &orient,
                                ref_pts[r],
                                pts[r],
                                &bdry_coeffs[..n_bdry],
                                &mut val_buf,
                                &mut grad_buf,
                            );
                        }
                        apply_quad_kron_inv(pc, &rhs, out_slice);
                    } else {
                        // Canonical D_4-ordered interior GLL nodes mapped onto the local (i, j) grid.
                        let (_, pts) = quad_face_nodes[0].unwrap();
                        let dih = d4_dihedral_for_keys([
                            cell_vids[0],
                            cell_vids[1],
                            cell_vids[2],
                            cell_vids[3],
                        ]);
                        let c = d4_apply(dih, [0usize, 1, 2, 3]);
                        let b0 = HEX_VERTEX_BITS[c[0]];
                        let b1 = HEX_VERTEX_BITS[c[1]];
                        let b3 = HEX_VERTEX_BITS[c[3]];
                        let ax_u = if b0[0] != b1[0] { 0 } else { 1 };
                        let flip_u = b0[ax_u] != 0;
                        let ax_v = if b0[0] != b3[0] { 0 } else { 1 };
                        let flip_v = b0[ax_v] != 0;

                        let m = pc - 1;
                        let uv_pts = quad_face_interior_nodes_01(pc);
                        let mut rhs = vec![[0.0; 3]; mc];
                        for ic in 0..m {
                            for jc in 0..m {
                                let rc = ic * m + jc;
                                let iu = if flip_u { m - 1 - ic } else { ic };
                                let jv = if flip_v { m - 1 - jc } else { jc };
                                let (il, jl) = if ax_u == 0 { (iu, jv) } else { (jv, iu) };
                                let xi = quad_uv_to_cell_ref(
                                    CellType::Quad,
                                    [0, 1, 2, 3],
                                    dih,
                                    uv_pts[rc],
                                );
                                rhs[il * m + jl] = eval_partial_residual(
                                    ct,
                                    &bdry_orders,
                                    &orient,
                                    xi,
                                    pts[rc],
                                    &bdry_coeffs[..n_bdry],
                                    &mut val_buf,
                                    &mut grad_buf,
                                );
                            }
                        }
                        apply_quad_kron_inv(pc, &rhs, out_slice);
                    }
                }
                _ => unreachable!(),
            }
        } else {
            let (_, pts) = explicit_cell_nodes.unwrap();
            let ref_pts = cell_interior_ref_nodes(ct, pc);
            let mut rhs = vec![[0.0; 3]; mc];
            for r in 0..mc {
                rhs[r] = eval_partial_residual(
                    ct,
                    &bdry_orders,
                    &orient,
                    ref_pts[r],
                    pts[r],
                    &bdry_coeffs[..n_bdry],
                    &mut val_buf,
                    &mut grad_buf,
                );
            }
            match ct {
                CellType::Tet => apply_inv_vec3(tet_vandermonde_inv(pc), mc, &rhs, out_slice),
                CellType::Prism => apply_prism_kron_inv(pc, &rhs, out_slice),
                CellType::Hex => apply_hex_kron_inv(pc, &rhs, out_slice),
                _ => unreachable!(),
            }
        }
        cursor += mc;
    }

    debug_assert_eq!(cursor, counts.total);
    (orders, orient, coeffs)
}

// ------------------------------------------------------------------ entity evaluation helpers

/// Evaluates points on a straight or high-order edge (`a -> b`) at parameters `ts` in `[0, 1]`.
pub fn eval_edge_points(
    a: [f64; 3],
    b: [f64; 3],
    interior_order: u8,
    interior_nodes: &[[f64; 3]],
    ts: &[f64],
) -> Vec<[f64; 3]> {
    let p = interior_order as usize;
    if p < 2 || interior_nodes.is_empty() {
        return ts
            .iter()
            .map(|&t| {
                let om = 1.0 - t;
                [
                    om * a[0] + t * b[0],
                    om * a[1] + t * b[1],
                    om * a[2] + t * b[2],
                ]
            })
            .collect();
    }
    let m = edge_interior_node_count(p);
    assert_eq!(
        interior_nodes.len(),
        m,
        "edge order {p}: expected {m} interior nodes, got {}",
        interior_nodes.len()
    );
    let t_nodes = edge_interior_nodes_01(p);
    let mut rhs = vec![[0.0; 3]; m];
    for r in 0..m {
        let tr = t_nodes[r];
        let om = 1.0 - tr;
        rhs[r] = [
            interior_nodes[r][0] - (om * a[0] + tr * b[0]),
            interior_nodes[r][1] - (om * a[1] + tr * b[1]),
            interior_nodes[r][2] - (om * a[2] + tr * b[2]),
        ];
    }
    let mut modes = vec![[0.0; 3]; m];
    apply_inv_vec3(edge_vandermonde_inv(p), m, &rhs, &mut modes);

    let mut buf = [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1];
    ts.iter()
        .map(|&t| {
            let om = 1.0 - t;
            let mut x = [
                om * a[0] + t * b[0],
                om * a[1] + t * b[1],
                om * a[2] + t * b[2],
            ];
            integrated_legendre_homog_into(p, om, t, &mut buf);
            for (k, mode) in modes.iter().enumerate() {
                let v = buf[k + 2].0;
                x[0] += v * mode[0];
                x[1] += v * mode[1];
                x[2] += v * mode[2];
            }
            x
        })
        .collect()
}

/// Evaluates points on a triangular face at barycentric points `[l0, l1, l2]` given its corners,
/// boundary edge nodes in [`crate::mesh::mixed::TRI_EDGES`] order `[(0,1), (0,2), (1,2)]`, and
/// optional face interior nodes.
pub fn eval_tri_face_points(
    corners: [[f64; 3]; 3],
    edge_nodes: [Option<EntityGeomRef<'_>>; 3],
    face_nodes: Option<EntityGeomRef<'_>>,
    bary_pts: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let (orders, orient, coeffs) = project_cell_geom_to_h1_modes(
        CellType::Tri,
        &corners,
        &[0, 1, 2],
        &edge_nodes,
        &[],
        &[],
        face_nodes,
    );
    let n = coeffs.len();
    let mut val = vec![0.0; n];
    let mut grad = vec![[0.0; 3]; n];
    bary_pts
        .iter()
        .map(|&l| {
            eval_h1_into(
                CellType::Tri,
                &orders,
                &orient,
                [l[1], l[2], 0.0],
                &mut val,
                &mut grad,
            );
            let mut x = [0.0; 3];
            for (a, c) in coeffs.iter().enumerate() {
                let va = val[a];
                x[0] += va * c[0];
                x[1] += va * c[1];
                x[2] += va * c[2];
            }
            x
        })
        .collect()
}

/// Evaluates points on a quadrilateral face at `[u, v]` in `[0, 1]^2` given its corners
/// (`(0,0), (1,0), (1,1), (0,1)`), boundary edge nodes in [`crate::mesh::mixed::QUAD_EDGES`] order
/// `[(0,1), (1,2), (2,3), (3,0)]`, and optional face interior nodes.
pub fn eval_quad_face_points(
    corners: [[f64; 3]; 4],
    edge_nodes: [Option<EntityGeomRef<'_>>; 4],
    face_nodes: Option<EntityGeomRef<'_>>,
    uv_pts: &[[f64; 2]],
) -> Vec<[f64; 3]> {
    let (orders, orient, coeffs) = project_cell_geom_to_h1_modes(
        CellType::Quad,
        &corners,
        &[0, 1, 2, 3],
        &edge_nodes,
        &[],
        &[],
        face_nodes,
    );
    let n = coeffs.len();
    let mut val = vec![0.0; n];
    let mut grad = vec![[0.0; 3]; n];
    uv_pts
        .iter()
        .map(|&[u, v]| {
            eval_h1_into(
                CellType::Quad,
                &orders,
                &orient,
                [2.0 * u - 1.0, 2.0 * v - 1.0, 0.0],
                &mut val,
                &mut grad,
            );
            let mut x = [0.0; 3];
            for (a, c) in coeffs.iter().enumerate() {
                let va = val[a];
                x[0] += va * c[0];
                x[1] += va * c[1];
                x[2] += va * c[2];
            }
            x
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::mixed::{sorted_tri_face, D3_PERMS};

    fn poly_map_2d(ct: CellType, xi: [f64; 3], p: usize) -> [f64; 3] {
        let (x, y) = (xi[0], xi[1]);
        let mut s = 0.0;
        let mut t = 0.0;
        let mut z = 0.0;
        match ct {
            CellType::Tri => {
                for a in 0..=p {
                    for b in 0..=(p - a) {
                        let w = ((a * 7 + b * 13 + 3) as f64) * 0.002 / ((a + b + 1) as f64);
                        let m = x.powi(a as i32) * y.powi(b as i32);
                        s += w * m;
                        t += 0.7 * w * ((a * 3 + b * 5 + 1) as f64) * 0.1 * m;
                        z += 0.05 * w * ((-1.0_f64).powi((a + b) as i32)) * m;
                    }
                }
            }
            CellType::Quad => {
                for a in 0..=p {
                    for b in 0..=p {
                        let w = ((a * 5 + b * 11 + 2) as f64) * 0.0005 / ((a + b + 1) as f64);
                        let m = x.powi(a as i32) * y.powi(b as i32);
                        s += w * m;
                        t += 0.6 * w * m * ((b + 1) as f64) * 0.3;
                        z += 0.03 * w * m * ((-1.0_f64).powi(a as i32));
                    }
                }
            }
            _ => unreachable!(),
        }
        [x + s, y + t, z]
    }

    fn poly_map_3d(ct: CellType, xi: [f64; 3], p: usize) -> [f64; 3] {
        let (x, y, z) = (xi[0], xi[1], xi[2]);
        let (mut dx, mut dy, mut dz) = (0.0, 0.0, 0.0);
        match ct {
            CellType::Tet => {
                for a in 0..=p {
                    for b in 0..=(p - a) {
                        for c in 0..=(p - a - b) {
                            let m = x.powi(a as i32) * y.powi(b as i32) * z.powi(c as i32);
                            let sc = 0.004 / ((a + b + c + 1) as f64);
                            dx += sc * ((a * 3 + b * 5 + c * 7 + 1) as f64) * 0.1 * m;
                            dy += sc * ((a * 2 + b * 7 + c * 3 + 2) as f64) * 0.1 * m;
                            dz += sc * ((a * 5 + b * 2 + c * 11 + 1) as f64) * 0.1 * m;
                        }
                    }
                }
            }
            CellType::Prism => {
                for a in 0..=p {
                    for b in 0..=(p - a) {
                        for c in 0..=p {
                            let m = x.powi(a as i32) * y.powi(b as i32) * z.powi(c as i32);
                            let sc = 0.001 / ((a + b + c + 1) as f64);
                            dx += sc * ((a * 3 + b * 5 + c * 2 + 1) as f64) * 0.1 * m;
                            dy += sc * ((a * 7 + b * 2 + c * 3 + 1) as f64) * 0.1 * m;
                            dz += sc * ((a * 2 + b * 3 + c * 5 + 2) as f64) * 0.1 * m;
                        }
                    }
                }
            }
            CellType::Hex => {
                for a in 0..=p {
                    for b in 0..=p {
                        for c in 0..=p {
                            let m = x.powi(a as i32) * y.powi(b as i32) * z.powi(c as i32);
                            let sc = 0.0002 / ((a + b + c + 1) as f64);
                            dx += sc * ((a * 2 + b * 3 + c * 5 + 1) as f64) * 0.1 * m;
                            dy += sc * ((a * 5 + b * 2 + c * 3 + 1) as f64) * 0.1 * m;
                            dz += sc * ((a * 3 + b * 5 + c * 2 + 1) as f64) * 0.1 * m;
                        }
                    }
                }
            }
            _ => unreachable!(),
        }
        [x + dx, y + dy, z + dz]
    }

    fn eval_projected(
        ct: CellType,
        ord: &CellOrders,
        orient: &CellOrientation,
        coeffs: &[[f64; 3]],
        xi: [f64; 3],
    ) -> [f64; 3] {
        let mut n = vec![0.0; coeffs.len()];
        let mut dn = vec![[0.0; 3]; coeffs.len()];
        eval_h1_into(ct, ord, orient, xi, &mut n, &mut dn);
        let mut out = [0.0; 3];
        for (a, c) in coeffs.iter().enumerate() {
            out[0] += n[a] * c[0];
            out[1] += n[a] * c[1];
            out[2] += n[a] * c[2];
        }
        out
    }

    fn max_dist(a: [f64; 3], b: [f64; 3]) -> f64 {
        (a[0] - b[0])
            .abs()
            .max((a[1] - b[1]).abs())
            .max((a[2] - b[2]).abs())
    }

    #[test]
    fn gauss_lobatto_01_endpoints_symmetry_and_critical_points() {
        assert_eq!(gauss_lobatto_01(1), vec![0.0, 1.0]);
        assert_eq!(gauss_lobatto_01(2), vec![0.0, 0.5, 1.0]);
        for p in 1..=MAX_HP_ORDER {
            let t = gauss_lobatto_01(p);
            assert_eq!(t.len(), p + 1);
            assert_eq!(t[0], 0.0);
            assert_eq!(t[p], 1.0);
            for k in 0..=p {
                assert_eq!(t[p - k], 1.0 - t[k], "p={p} k={k}");
                if k > 0 {
                    assert!(t[k] > t[k - 1], "p={p} k={k}");
                }
            }
            // Verify interior nodes satisfy P'_p(2t - 1) = 0.
            for &tk in &t[1..p] {
                let x = 2.0 * tk - 1.0;
                let (mut p0, mut p1) = (1.0, x);
                for n in 2..=p {
                    let nf = n as f64;
                    let p2 = ((2.0 * nf - 1.0) * x * p1 - (nf - 1.0) * p0) / nf;
                    p0 = p1;
                    p1 = p2;
                }
                let g = (p as f64) * (p0 - x * p1);
                assert!(g.abs() < 1e-13, "p={p} x={x} (1-x^2)P'_p(x)={g:e}");
            }
        }
    }

    #[test]
    fn canonical_interior_nodes_counts_and_strict_positivity() {
        for p in 1..=MAX_HP_ORDER {
            let e = edge_interior_nodes_01(p);
            assert_eq!(e.len(), p - 1);
            assert!(e.iter().all(|&t| t > 0.0 && t < 1.0));

            let tri = tri_face_interior_bary(p);
            assert_eq!(tri.len(), tri_face_interior_node_count(p));
            for l in &tri {
                assert!(l[0] > 0.0 && l[1] > 0.0 && l[2] > 0.0, "p={p} bary={l:?}");
                assert!((l[0] + l[1] + l[2] - 1.0).abs() < 1e-14);
            }

            let quad = quad_face_interior_nodes_01(p);
            assert_eq!(quad.len(), quad_face_interior_node_count(p));
            assert!(quad
                .iter()
                .all(|&[u, v]| u > 0.0 && u < 1.0 && v > 0.0 && v < 1.0));

            for ct in [
                CellType::Tri,
                CellType::Quad,
                CellType::Tet,
                CellType::Prism,
                CellType::Hex,
            ] {
                let cn = cell_interior_ref_nodes(ct, p);
                assert_eq!(cn.len(), cell_interior_node_count(ct, p));
                if ct == CellType::Tet {
                    for xi in &cn {
                        let l0 = 1.0 - xi[0] - xi[1] - xi[2];
                        assert!(
                            l0 > 0.0 && xi[0] > 0.0 && xi[1] > 0.0 && xi[2] > 0.0,
                            "Tet p={p} xi={xi:?} l0={l0}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn polynomial_reproduction_up_to_p8_all_five_shapes() {
        let test_pts = [
            (CellType::Tri, [0.23, 0.41, 0.0]),
            (CellType::Quad, [0.37, -0.53, 0.0]),
            (CellType::Tet, [0.17, 0.29, 0.31]),
            (CellType::Prism, [0.21, 0.39, -0.47]),
            (CellType::Hex, [0.19, -0.43, 0.61]),
        ];

        for (ct, probe) in test_pts {
            let nv = ct.nv();
            // Non-trivial vertex ID ordering to exercise edge signs, D_3, and D_4 permutations.
            let vids: Vec<u32> = (0..nv).map(|i| ((i * 5 + 3) % nv) as u32 + 10).collect();
            let c_ref = cell_corner_ref_coords(ct);
            for p in 2..=MAX_HP_ORDER {
                let f = |xi: [f64; 3]| {
                    if ct.dim() == 2 {
                        poly_map_2d(ct, xi, p)
                    } else {
                        poly_map_3d(ct, xi, p)
                    }
                };
                let corners: Vec<[f64; 3]> = c_ref.iter().map(|&xi| f(xi)).collect();

                let t_e = edge_interior_nodes_01(p);
                let edge_storage: Vec<Vec<[f64; 3]>> = cell_local_edges(ct)
                    .iter()
                    .map(|&(la, lb)| {
                        let (a, b) = if vids[la] < vids[lb] {
                            (c_ref[la], c_ref[lb])
                        } else {
                            (c_ref[lb], c_ref[la])
                        };
                        t_e.iter()
                            .map(|&t| {
                                f([
                                    (1.0 - t) * a[0] + t * b[0],
                                    (1.0 - t) * a[1] + t * b[1],
                                    (1.0 - t) * a[2] + t * b[2],
                                ])
                            })
                            .collect()
                    })
                    .collect();
                let edge_args: Vec<Option<EntityGeomRef<'_>>> = edge_storage
                    .iter()
                    .map(|v| Some((p as u8, v.as_slice())))
                    .collect();

                let tri_bary = tri_face_interior_bary(p);
                let tri_storage: Vec<Vec<[f64; 3]>> = if ct.dim() == 3 {
                    cell_local_tri_faces(ct)
                        .iter()
                        .map(|&lf| {
                            let perm = d3_perm_for_keys([vids[lf[0]], vids[lf[1]], vids[lf[2]]]);
                            tri_bary
                                .iter()
                                .map(|&wc| f(tri_bary_to_cell_ref(ct, lf, perm, wc)))
                                .collect()
                        })
                        .collect()
                } else if ct == CellType::Tri {
                    let perm = d3_perm_for_keys([vids[0], vids[1], vids[2]]);
                    vec![tri_bary
                        .iter()
                        .map(|&wc| f(tri_bary_to_cell_ref(ct, [0, 1, 2], perm, wc)))
                        .collect()]
                } else {
                    Vec::new()
                };
                let tri_args: Vec<Option<EntityGeomRef<'_>>> = tri_storage
                    .iter()
                    .map(|v| {
                        if p >= 3 {
                            Some((p as u8, v.as_slice()))
                        } else {
                            None
                        }
                    })
                    .collect();

                let quad_uv = quad_face_interior_nodes_01(p);
                let quad_storage: Vec<Vec<[f64; 3]>> = if ct.dim() == 3 {
                    cell_local_quad_faces(ct)
                        .iter()
                        .map(|&lq| {
                            let dih = d4_dihedral_for_keys([
                                vids[lq[0]],
                                vids[lq[1]],
                                vids[lq[2]],
                                vids[lq[3]],
                            ]);
                            quad_uv
                                .iter()
                                .map(|&uv| f(quad_uv_to_cell_ref(ct, lq, dih, uv)))
                                .collect()
                        })
                        .collect()
                } else if ct == CellType::Quad {
                    let dih = d4_dihedral_for_keys([vids[0], vids[1], vids[2], vids[3]]);
                    vec![quad_uv
                        .iter()
                        .map(|&uv| f(quad_uv_to_cell_ref(ct, [0, 1, 2, 3], dih, uv)))
                        .collect()]
                } else {
                    Vec::new()
                };
                let quad_args: Vec<Option<EntityGeomRef<'_>>> = quad_storage
                    .iter()
                    .map(|v| Some((p as u8, v.as_slice())))
                    .collect();

                let cell_pts: Vec<[f64; 3]> = if ct.dim() == 3 {
                    cell_interior_ref_nodes(ct, p).into_iter().map(f).collect()
                } else {
                    Vec::new()
                };
                let explicit = if !cell_pts.is_empty() {
                    Some((p as u8, cell_pts.as_slice()))
                } else {
                    None
                };

                let (ord, orient, coeffs) = project_cell_geom_to_h1_modes(
                    ct, &corners, &vids, &edge_args, &tri_args, &quad_args, explicit,
                );
                let got = eval_projected(ct, &ord, &orient, &coeffs, probe);
                let want = f(probe);
                let err = max_dist(got, want);
                assert!(
                    err < 1e-12,
                    "{ct:?} p={p}: err={err:e} got={got:?} want={want:?}"
                );

                // Also test transfinite blending (explicit_cell_nodes = None) reproduces corners/edges/faces.
                if ct.dim() == 3 {
                    let (ord_t, orient_t, coeffs_t) = project_cell_geom_to_h1_modes(
                        ct, &corners, &vids, &edge_args, &tri_args, &quad_args, None,
                    );
                    assert_eq!(ord_t.cell, 1);
                    for (fi, &lf) in cell_local_tri_faces(ct).iter().enumerate() {
                        let perm = d3_perm_for_keys([vids[lf[0]], vids[lf[1]], vids[lf[2]]]);
                        let xi = tri_bary_to_cell_ref(ct, lf, perm, [0.23, 0.37, 0.40]);
                        let err_f =
                            max_dist(eval_projected(ct, &ord_t, &orient_t, &coeffs_t, xi), f(xi));
                        assert!(
                            err_f < 1e-12,
                            "{ct:?} p={p} transfinite tri face {fi} err={err_f:e}"
                        );
                    }
                    for (fi, &lq) in cell_local_quad_faces(ct).iter().enumerate() {
                        let dih = d4_dihedral_for_keys([
                            vids[lq[0]],
                            vids[lq[1]],
                            vids[lq[2]],
                            vids[lq[3]],
                        ]);
                        let xi = quad_uv_to_cell_ref(ct, lq, dih, [0.29, 0.67]);
                        let err_f =
                            max_dist(eval_projected(ct, &ord_t, &orient_t, &coeffs_t, xi), f(xi));
                        assert!(
                            err_f < 1e-12,
                            "{ct:?} p={p} transfinite quad face {fi} err={err_f:e}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn shared_entity_c0_continuity_all_pairs_and_permutations() {
        let p = 5usize;
        let t_e = edge_interior_nodes_01(p);
        let tri_bary = tri_face_interior_bary(p);
        let quad_uv = quad_face_interior_nodes_01(p);

        // Curved entity evaluators in physical space based purely on vertex positions.
        let edge_curve = |a: [f64; 3], b: [f64; 3], t: f64| -> [f64; 3] {
            let s = t * (1.0 - t) * (0.15 + 0.08 * t - 0.12 * t * t + 0.05 * t * t * t);
            [
                (1.0 - t) * a[0] + t * b[0] + s,
                (1.0 - t) * a[1] + t * b[1] - 0.7 * s,
                (1.0 - t) * a[2] + t * b[2] + 0.4 * s,
            ]
        };
        let tri_surf = |cs: [[f64; 3]; 3], l: [f64; 3]| -> [f64; 3] {
            let b = l[0] * l[1] * l[2] * (0.4 + 0.2 * l[0] - 0.3 * l[1] + 0.1 * l[2] * l[2]);
            [
                l[0] * cs[0][0] + l[1] * cs[1][0] + l[2] * cs[2][0] + b,
                l[0] * cs[0][1] + l[1] * cs[1][1] + l[2] * cs[2][1] - 0.5 * b,
                l[0] * cs[0][2] + l[1] * cs[1][2] + l[2] * cs[2][2] + 0.8 * b,
            ]
        };
        let quad_surf = |cs: [[f64; 3]; 4], uv: [f64; 2]| -> [f64; 3] {
            let (u, v) = (uv[0], uv[1]);
            let w = [(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v];
            let b = u * (1.0 - u) * v * (1.0 - v) * (0.5 + 0.3 * u - 0.2 * v + 0.15 * u * u);
            let mut x = [0.0; 3];
            for k in 0..4 {
                for d in 0..3 {
                    x[d] += w[k] * cs[k][d];
                }
            }
            [x[0] + b, x[1] - 0.6 * b, x[2] + 0.9 * b]
        };

        let build_cell = |ct: CellType,
                          vids: &[u32],
                          pts: &[[f64; 3]]|
         -> (CellOrders, CellOrientation, Vec<[f64; 3]>) {
            let corners: Vec<[f64; 3]> = vids.iter().map(|&v| pts[v as usize]).collect();
            let edges_vec: Vec<Vec<[f64; 3]>> = cell_local_edges(ct)
                .iter()
                .map(|&(la, lb)| {
                    let (va, vb) = (vids[la], vids[lb]);
                    let (a, b) = if va < vb {
                        (pts[va as usize], pts[vb as usize])
                    } else {
                        (pts[vb as usize], pts[va as usize])
                    };
                    t_e.iter().map(|&t| edge_curve(a, b, t)).collect()
                })
                .collect();
            let edge_args: Vec<Option<EntityGeomRef<'_>>> = edges_vec
                .iter()
                .map(|v| Some((p as u8, v.as_slice())))
                .collect();
            let tris_vec: Vec<Vec<[f64; 3]>> = if ct.dim() == 3 {
                cell_local_tri_faces(ct)
                    .iter()
                    .map(|&lf| {
                        let st = sorted_tri_face([vids[lf[0]], vids[lf[1]], vids[lf[2]]]);
                        let cs = st.map(|v| pts[v as usize]);
                        tri_bary.iter().map(|&l| tri_surf(cs, l)).collect()
                    })
                    .collect()
            } else if ct == CellType::Tri {
                let st = sorted_tri_face([vids[0], vids[1], vids[2]]);
                let cs = st.map(|v| pts[v as usize]);
                vec![tri_bary.iter().map(|&l| tri_surf(cs, l)).collect()]
            } else {
                Vec::new()
            };
            let tri_args: Vec<Option<EntityGeomRef<'_>>> = tris_vec
                .iter()
                .map(|v| Some((p as u8, v.as_slice())))
                .collect();
            let quads_vec: Vec<Vec<[f64; 3]>> = if ct.dim() == 3 {
                cell_local_quad_faces(ct)
                    .iter()
                    .map(|&lq| {
                        let qv = [vids[lq[0]], vids[lq[1]], vids[lq[2]], vids[lq[3]]];
                        let dih = d4_dihedral_for_keys(qv);
                        let cq = d4_apply(dih, qv);
                        let cs = cq.map(|v| pts[v as usize]);
                        quad_uv.iter().map(|&uv| quad_surf(cs, uv)).collect()
                    })
                    .collect()
            } else if ct == CellType::Quad {
                let qv = [vids[0], vids[1], vids[2], vids[3]];
                let dih = d4_dihedral_for_keys(qv);
                let cq = d4_apply(dih, qv);
                let cs = cq.map(|v| pts[v as usize]);
                vec![quad_uv.iter().map(|&uv| quad_surf(cs, uv)).collect()]
            } else {
                Vec::new()
            };
            let quad_args: Vec<Option<EntityGeomRef<'_>>> = quads_vec
                .iter()
                .map(|v| Some((p as u8, v.as_slice())))
                .collect();

            project_cell_geom_to_h1_modes(
                ct, &corners, vids, &edge_args, &tri_args, &quad_args, None,
            )
        };

        // 1. Tri-Quad shared edge (both endpoint orderings via vertex relabelling).
        let pts_2d = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
        ];
        for swap_id in [false, true] {
            let mut p2 = pts_2d.clone();
            let (v1, v2) = if swap_id {
                p2.swap(1, 2);
                (2u32, 1u32)
            } else {
                (1u32, 2u32)
            };
            let (oa, ora, ca) = build_cell(CellType::Tri, &[0, v1, v2], &p2);
            let (ob, orb, cb) = build_cell(CellType::Quad, &[v1, 3, 4, v2], &p2);
            for &t in &[0.0, 0.17, 0.39, 0.5, 0.83, 1.0] {
                let pa = [1.0 - t, t, 0.0];
                let pb = [-1.0, 2.0 * t - 1.0, 0.0];
                let xa = eval_projected(CellType::Tri, &oa, &ora, &ca, pa);
                let xb = eval_projected(CellType::Quad, &ob, &orb, &cb, pb);
                assert!(max_dist(xa, xb) < 1e-13, "Tri-Quad swap={swap_id} t={t}");
            }
        }

        // 2. Tet-Tet, Tet-Prism, Prism-Prism across all 6 D_3 permutations of the shared tri face!
        let base_pts = vec![
            [0.0, 0.0, 0.0],  // 0 (shared tri)
            [1.0, 0.0, 0.0],  // 1 (shared tri)
            [0.0, 1.0, 0.0],  // 2 (shared tri)
            [0.2, 0.2, 1.0],  // 3 (tet A apex)
            [0.3, 0.2, -1.0], // 4 (tet B apex)
            [0.0, 0.0, -1.0], // 5 (prism B)
            [1.0, 0.0, -1.0], // 6 (prism B)
            [0.0, 1.0, -1.0], // 7 (prism B)
            [0.0, 0.0, 1.0],  // 8 (prism A)
            [1.0, 0.0, 1.0],  // 9 (prism A)
            [0.0, 1.0, 1.0],  // 10 (prism A)
        ];
        for perm in D3_PERMS {
            let mut pts = vec![[0.0; 3]; base_pts.len()];
            pts[3..base_pts.len()].copy_from_slice(&base_pts[3..]);
            for k in 0..3 {
                pts[perm[k]] = base_pts[k];
            }
            let s = [perm[0] as u32, perm[1] as u32, perm[2] as u32];
            let (ot1, ort1, ct1) = build_cell(CellType::Tet, &[s[0], s[1], s[2], 3], &pts);
            let (ot2, ort2, ct2) = build_cell(CellType::Tet, &[s[0], s[2], s[1], 4], &pts);
            let (op1, orp1, cp1) = build_cell(CellType::Prism, &[s[0], s[1], s[2], 8, 9, 10], &pts);
            let (op2, orp2, cp2) = build_cell(CellType::Prism, &[5, 6, 7, s[0], s[1], s[2]], &pts);

            for &l in &[[0.21, 0.34, 0.45], [0.63, 0.14, 0.23], [0.0, 0.4, 0.6]] {
                let xt1 = eval_projected(CellType::Tet, &ot1, &ort1, &ct1, [l[1], l[2], 0.0]);
                let xt2 = eval_projected(CellType::Tet, &ot2, &ort2, &ct2, [l[2], l[1], 0.0]);
                let xp1 = eval_projected(CellType::Prism, &op1, &orp1, &cp1, [l[1], l[2], -1.0]);
                let xp2 = eval_projected(CellType::Prism, &op2, &orp2, &cp2, [l[1], l[2], 1.0]);
                assert!(max_dist(xt1, xt2) < 1e-13, "Tet-Tet perm={perm:?}");
                assert!(max_dist(xt1, xp1) < 1e-13, "Tet-Prism perm={perm:?}");
                assert!(max_dist(xp1, xp2) < 1e-13, "Prism-Prism perm={perm:?}");
            }
        }

        // 3. Hex-Hex and Prism-Hex across all 8 D_4 dihedral permutations of the shared quad face!
        let hex_base = vec![
            [0.0, 0.0, 0.0],  // 0..4 shared quad z=0
            [1.0, 0.0, 0.0],  // 1
            [1.0, 1.0, 0.0],  // 2
            [0.0, 1.0, 0.0],  // 3
            [0.0, 0.0, 1.0],  // 4..8 hex A top
            [1.0, 0.0, 1.0],  // 5
            [1.0, 1.0, 1.0],  // 6
            [0.0, 1.0, 1.0],  // 7
            [0.0, 0.0, -1.0], // 8..12 hex B bot
            [1.0, 0.0, -1.0], // 9
            [1.0, 1.0, -1.0], // 10
            [0.0, 1.0, -1.0], // 11
            [2.0, 0.0, 0.0],  // 12 prism apex z=0
            [2.0, 0.0, 1.0],  // 13 prism apex z=1
        ];
        for dih in 0u8..8 {
            let mut pts = hex_base.clone();
            let qmap = d4_apply(dih, [0usize, 1, 2, 3]);
            for k in 0..4 {
                pts[qmap[k]] = hex_base[k];
            }
            let q = qmap.map(|i| i as u32);
            let (oh1, orh1, ch1) =
                build_cell(CellType::Hex, &[q[0], q[1], q[2], q[3], 4, 5, 6, 7], &pts);
            let (oh2, orh2, ch2) =
                build_cell(CellType::Hex, &[8, 9, 10, 11, q[0], q[1], q[2], q[3]], &pts);
            let (opr, orpr, cpr) = build_cell(CellType::Prism, &[q[1], 12, q[2], 5, 13, 6], &pts);

            for &(u, v) in &[(0.17, 0.29), (0.64, 0.41), (0.0, 0.72), (0.5, 0.5)] {
                let xh1 = eval_projected(
                    CellType::Hex,
                    &oh1,
                    &orh1,
                    &ch1,
                    [2.0 * u - 1.0, 2.0 * v - 1.0, -1.0],
                );
                let xh2 = eval_projected(
                    CellType::Hex,
                    &oh2,
                    &orh2,
                    &ch2,
                    [2.0 * u - 1.0, 2.0 * v - 1.0, 1.0],
                );
                assert!(max_dist(xh1, xh2) < 1e-13, "Hex-Hex dih={dih} uv=({u},{v})");
            }
            // Shared quad face between Hex1 (q[1], q[2], 6, 5) and Prism (q[2], q[1], 5, 6).
            for &(u, v) in &[(0.19, 0.37), (0.71, 0.83), (0.5, 0.0)] {
                let xh = eval_projected(
                    CellType::Hex,
                    &oh1,
                    &orh1,
                    &ch1,
                    [1.0, 2.0 * u - 1.0, 2.0 * v - 1.0],
                );
                // Prism vertices: 0=q[1] (0,0,-1), 2=q[2] (0,1,-1), 3=5 (0,0,1), 5=6 (0,1,1) => (0, u, 2v-1).
                let xp =
                    eval_projected(CellType::Prism, &opr, &orpr, &cpr, [0.0, u, 2.0 * v - 1.0]);
                assert!(max_dist(xh, xp) < 1e-13, "Prism-Hex dih={dih} uv=({u},{v})");
            }
        }
    }

    #[test]
    fn entity_eval_helpers_match_projected_modes() {
        let e_nodes = vec![[0.25, 0.04, -0.01], [0.75, -0.03, 0.02]];
        let pts = eval_edge_points(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            3,
            &e_nodes,
            &[
                0.0,
                1.0,
                edge_interior_nodes_01(3)[0],
                edge_interior_nodes_01(3)[1],
            ],
        );
        assert!(max_dist(pts[0], [0.0, 0.0, 0.0]) < 1e-14);
        assert!(max_dist(pts[1], [1.0, 0.0, 0.0]) < 1e-14);
        assert!(max_dist(pts[2], e_nodes[0]) < 1e-14);
        assert!(max_dist(pts[3], e_nodes[1]) < 1e-14);

        let tri_c = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let tri_in = [[1.0 / 3.0, 1.0 / 3.0, 0.07]];
        let got_t = eval_tri_face_points(
            tri_c,
            [None, None, None],
            Some((3, &tri_in)),
            &[[1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]],
        );
        assert!(max_dist(got_t[0], tri_in[0]) < 1e-14);

        let quad_c = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let q_uv = quad_face_interior_nodes_01(3);
        let q_in: Vec<[f64; 3]> = q_uv
            .iter()
            .map(|&[u, v]| [u, v, 0.05 * u * (1.0 - v)])
            .collect();
        let got_q =
            eval_quad_face_points(quad_c, [None, None, None, None], Some((3, &q_in)), &q_uv);
        for (a, b) in got_q.iter().zip(&q_in) {
            assert!(max_dist(*a, *b) < 1e-14);
        }
    }
}
