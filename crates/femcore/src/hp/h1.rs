// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Oriented hierarchical `H¹` basis functions up to [`MAX_HP_ORDER`] = 8 on all five
//! reference cell shapes (`Tri`, `Quad`, `Tet`, `Prism`, `Hex`), following
//! Fuentes, Keith, Demkowicz, and Nagaraj (`arXiv:1504.03025`).
//!
//! Entity DOF ordering matches [`h1_entity_counts`]:
//! 1. Vertices `0..ct.nv()` (`P1` / `Q1` / `P1 × Q1` linear/multilinear functions)
//! 2. Edges `0..ne` (`ord.edges[e] - 1` functions per edge, oriented by `orient.edge_signs[e]`)
//! 3. Triangular faces `0..ntf` (3D `Tet` / `Prism`, sorted by `orient.tri_perms[f]`)
//! 4. Quadrilateral faces `0..nqf` (3D `Prism` / `Hex`, canonicalized by `orient.quad_dihedrals[f]`)
//! 5. Cell interiors (`n_cell_dofs`)
//!
//! [`eval_h1_into`] uses stack-only polynomial buffers and performs zero heap allocations.

use crate::hp::poly::{
    add_grad, grad_s0_s1, hex_edge_axis, hex_mu, integrated_jacobi_homog_into,
    integrated_legendre_homog_into, orient_edge_pair, prism_affine_coords, product3_grad,
    product_grad, quad_face_trace_oriented, quad_mu, tet_bary, tri_bary, tri_face_bary_oriented,
    ScalarGrad, HEX_VERTEX_BITS, PRISM_VERTEX_COORDS,
};
use crate::hp::{h1_entity_counts, CellOrders, CellOrientation, HpH1Eval, MAX_HP_ORDER};
use crate::mesh::cells::CellType;
use crate::mesh::mixed::{
    HEX_EDGES, PRISM_EDGES, PRISM_TRI_FACES, QUAD_EDGES, TET_EDGES, TET_TRI_FACES, TRI_EDGES,
};

type PolyBuf = [(f64, f64, f64); MAX_HP_ORDER + 1];

#[inline]
fn assert_order_in_range(p: usize) {
    assert!(
        (1..=MAX_HP_ORDER).contains(&p),
        "hp order {p} out of supported range 1..={MAX_HP_ORDER}"
    );
}

struct H1Sink<'a> {
    val: &'a mut [f64],
    grad: &'a mut [[f64; 3]],
    idx: usize,
    b0: PolyBuf,
    b1: PolyBuf,
    b2: PolyBuf,
}

impl<'a> H1Sink<'a> {
    #[inline]
    fn new(val: &'a mut [f64], grad: &'a mut [[f64; 3]]) -> Self {
        Self {
            val,
            grad,
            idx: 0,
            b0: [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1],
            b1: [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1],
            b2: [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1],
        }
    }

    #[inline]
    fn push(&mut self, sg: ScalarGrad) {
        self.val[self.idx] = sg.0;
        self.grad[self.idx] = sg.1;
        self.idx += 1;
    }

    /// Emits edge bubbles `blend * L_i(s0, s1)` for `i = 2..=pe`.
    #[inline]
    fn edge_bubbles(
        &mut self,
        s0: ScalarGrad,
        s1: ScalarGrad,
        blend: Option<ScalarGrad>,
        pe: usize,
    ) {
        if pe < 2 {
            return;
        }
        integrated_legendre_homog_into(pe, s0.0, s1.0, &mut self.b0);
        for i in 2..=pe {
            let (v, d0, d1) = self.b0[i];
            let li = grad_s0_s1(v, d0, d1, s0.1, s1.1);
            let sg = match blend {
                Some(b) => product_grad(b, li),
                None => li,
            };
            self.push(sg);
        }
    }

    /// Emits triangular face/cell bubbles `blend * L_i(s0, s1) * L_j^{2i}(s0 + s1, s2)`
    /// for `i >= 2, j >= 1, i + j <= p`.
    #[inline]
    fn tri_bubbles(
        &mut self,
        s0: ScalarGrad,
        s1: ScalarGrad,
        s2: ScalarGrad,
        blend: Option<ScalarGrad>,
        p: usize,
    ) {
        if p < 3 {
            return;
        }
        let t01 = add_grad(s0, s1);
        integrated_legendre_homog_into(p - 1, s0.0, s1.0, &mut self.b0);
        for i in 2..p {
            let (vi, di0, di1) = self.b0[i];
            let li = grad_s0_s1(vi, di0, di1, s0.1, s1.1);
            let li_b = match blend {
                Some(b) => product_grad(b, li),
                None => li,
            };
            let j_max = p - i;
            integrated_jacobi_homog_into(j_max, (2 * i) as u32, t01.0, s2.0, &mut self.b1);
            for j in 1..=j_max {
                let (vj, dj0, dj1) = self.b1[j];
                let lj = grad_s0_s1(vj, dj0, dj1, t01.1, s2.1);
                self.push(product_grad(li_b, lj));
            }
        }
    }

    /// Emits quadrilateral face/cell bubbles `blend * L_i(u0, u1) * L_j(v0, v1)`
    /// for `i = 2..=p, j = 2..=p`.
    #[inline]
    fn quad_bubbles(
        &mut self,
        u: (ScalarGrad, ScalarGrad),
        v: (ScalarGrad, ScalarGrad),
        blend: Option<ScalarGrad>,
        p: usize,
    ) {
        if p < 2 {
            return;
        }
        integrated_legendre_homog_into(p, u.0 .0, u.1 .0, &mut self.b0);
        integrated_legendre_homog_into(p, v.0 .0, v.1 .0, &mut self.b1);
        for i in 2..=p {
            let (ui, du0, du1) = self.b0[i];
            let li = grad_s0_s1(ui, du0, du1, u.0 .1, u.1 .1);
            let li_b = match blend {
                Some(b) => product_grad(b, li),
                None => li,
            };
            for j in 2..=p {
                let (vj, dv0, dv1) = self.b1[j];
                let lj = grad_s0_s1(vj, dv0, dv1, v.0 .1, v.1 .1);
                self.push(product_grad(li_b, lj));
            }
        }
    }
}

/// Evaluates all oriented hierarchical `H¹` basis functions and reference gradients on `ct`
/// at reference point `xi` into pre-allocated slices `val_out` and `grad_out` (length `>= total`).
///
/// Performs zero heap allocations.
pub fn eval_h1_into(
    ct: CellType,
    ord: &CellOrders,
    orient: &CellOrientation,
    xi: [f64; 3],
    val_out: &mut [f64],
    grad_out: &mut [[f64; 3]],
) {
    let counts = h1_entity_counts(ct, ord);
    assert!(
        val_out.len() >= counts.total && grad_out.len() >= counts.total,
        "output buffers too short: need {}, got ({}, {})",
        counts.total,
        val_out.len(),
        grad_out.len()
    );
    let pc = ord.cell as usize;
    assert_order_in_range(pc);

    let mut sink = H1Sink::new(val_out, grad_out);

    match ct {
        CellType::Tri => {
            let lam = tri_bary(xi[0], xi[1]);
            for &lv in &lam {
                sink.push(lv);
            }
            for (e, &(la, lb)) in TRI_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (s0, s1) = orient_edge_pair(lam[la], lam[lb], orient.edge_signs[e]);
                sink.edge_bubbles(s0, s1, None, pe);
            }
            sink.tri_bubbles(lam[0], lam[1], lam[2], None, pc);
        }
        CellType::Quad => {
            let mu = quad_mu(xi[0], xi[1]);
            for v in 0..4 {
                let bits = HEX_VERTEX_BITS[v];
                sink.push(product_grad(mu[0][bits[0]], mu[1][bits[1]]));
            }
            for (e, &(la, lb)) in QUAD_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (ax, ba, bb) = hex_edge_axis(la, lb);
                let other = 1 - ax;
                let blend = mu[other][HEX_VERTEX_BITS[la][other]];
                let (s0, s1) = orient_edge_pair(mu[ax][ba], mu[ax][bb], orient.edge_signs[e]);
                sink.edge_bubbles(s0, s1, Some(blend), pe);
            }
            sink.quad_bubbles((mu[0][0], mu[0][1]), (mu[1][0], mu[1][1]), None, pc);
        }
        CellType::Tet => {
            let lam = tet_bary(xi);
            for &lv in &lam {
                sink.push(lv);
            }
            for (e, &(la, lb)) in TET_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (s0, s1) = orient_edge_pair(lam[la], lam[lb], orient.edge_signs[e]);
                sink.edge_bubbles(s0, s1, None, pe);
            }
            for (f, lf) in TET_TRI_FACES.iter().enumerate() {
                let pf = ord.tri_faces[f] as usize;
                assert_order_in_range(pf);
                let [s0, s1, s2] = tri_face_bary_oriented(
                    [lam[lf[0]], lam[lf[1]], lam[lf[2]]],
                    orient.tri_perms[f],
                );
                sink.tri_bubbles(s0, s1, s2, None, pf);
            }
            // Tet interior bubbles: L_i(l0, l1) * L_j^{2i}(l0+l1, l2) * L_k^{2(i+j)}(l0+l1+l2, l3)
            // for i >= 2, j >= 1, k >= 1, i + j + k <= pc.
            if pc >= 4 {
                let t01 = add_grad(lam[0], lam[1]);
                let t012 = add_grad(t01, lam[2]);
                integrated_legendre_homog_into(pc - 2, lam[0].0, lam[1].0, &mut sink.b0);
                for i in 2..(pc - 1) {
                    let (vi, di0, di1) = sink.b0[i];
                    let li = grad_s0_s1(vi, di0, di1, lam[0].1, lam[1].1);
                    let j_max = pc - 1 - i;
                    integrated_jacobi_homog_into(
                        j_max,
                        (2 * i) as u32,
                        t01.0,
                        lam[2].0,
                        &mut sink.b1,
                    );
                    for j in 1..=j_max {
                        let (vj, dj0, dj1) = sink.b1[j];
                        let lj = grad_s0_s1(vj, dj0, dj1, t01.1, lam[2].1);
                        let lij = product_grad(li, lj);
                        let k_max = pc - i - j;
                        integrated_jacobi_homog_into(
                            k_max,
                            (2 * (i + j)) as u32,
                            t012.0,
                            lam[3].0,
                            &mut sink.b2,
                        );
                        for k in 1..=k_max {
                            let (vk, dk0, dk1) = sink.b2[k];
                            let lk = grad_s0_s1(vk, dk0, dk1, t012.1, lam[3].1);
                            sink.push(product_grad(lij, lk));
                        }
                    }
                }
            }
        }
        CellType::Prism => {
            let (lam, mu_z) = prism_affine_coords(xi);
            for &(t, z) in &PRISM_VERTEX_COORDS {
                sink.push(product_grad(lam[t], mu_z[z]));
            }
            for (e, &(la, lb)) in PRISM_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (ta, za) = PRISM_VERTEX_COORDS[la];
                let (tb, zb) = PRISM_VERTEX_COORDS[lb];
                if za == zb {
                    let (s0, s1) = orient_edge_pair(lam[ta], lam[tb], orient.edge_signs[e]);
                    sink.edge_bubbles(s0, s1, Some(mu_z[za]), pe);
                } else {
                    let (s0, s1) = orient_edge_pair(mu_z[za], mu_z[zb], orient.edge_signs[e]);
                    sink.edge_bubbles(s0, s1, Some(lam[ta]), pe);
                }
            }
            for (f, lf) in PRISM_TRI_FACES.iter().enumerate() {
                let pf = ord.tri_faces[f] as usize;
                assert_order_in_range(pf);
                let z = PRISM_VERTEX_COORDS[lf[0]].1;
                let [s0, s1, s2] = tri_face_bary_oriented(lam, orient.tri_perms[f]);
                sink.tri_bubbles(s0, s1, s2, Some(mu_z[z]), pf);
            }
            for f in 0..3 {
                let pf = ord.quad_faces[f] as usize;
                assert_order_in_range(pf);
                let (u, v, _blend) =
                    quad_face_trace_oriented(CellType::Prism, f, orient.quad_dihedrals[f], xi);
                // On Prism lateral quad faces, opposite barycentric coordinate already vanishes.
                sink.quad_bubbles(u, v, None, pf);
            }
            // Prism interior: tri_bubbles(pc) * L_k(mu_z[0], mu_z[1]) for k = 2..=pc.
            if pc >= 3 {
                let t01 = add_grad(lam[0], lam[1]);
                integrated_legendre_homog_into(pc - 1, lam[0].0, lam[1].0, &mut sink.b0);
                integrated_legendre_homog_into(pc, mu_z[0].0, mu_z[1].0, &mut sink.b2);
                for i in 2..pc {
                    let (vi, di0, di1) = sink.b0[i];
                    let li = grad_s0_s1(vi, di0, di1, lam[0].1, lam[1].1);
                    let j_max = pc - i;
                    integrated_jacobi_homog_into(
                        j_max,
                        (2 * i) as u32,
                        t01.0,
                        lam[2].0,
                        &mut sink.b1,
                    );
                    for j in 1..=j_max {
                        let (vj, dj0, dj1) = sink.b1[j];
                        let lj = grad_s0_s1(vj, dj0, dj1, t01.1, lam[2].1);
                        let tri_b = product_grad(li, lj);
                        for k in 2..=pc {
                            let (vk, dk0, dk1) = sink.b2[k];
                            let lk = grad_s0_s1(vk, dk0, dk1, mu_z[0].1, mu_z[1].1);
                            sink.push(product_grad(tri_b, lk));
                        }
                    }
                }
            }
        }
        CellType::Hex => {
            let mu = hex_mu(xi);
            for bits in &HEX_VERTEX_BITS {
                sink.push(product3_grad(
                    mu[0][bits[0]],
                    mu[1][bits[1]],
                    mu[2][bits[2]],
                ));
            }
            for (e, &(la, lb)) in HEX_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (ax, ba, bb) = hex_edge_axis(la, lb);
                let a1 = (ax + 1) % 3;
                let a2 = (ax + 2) % 3;
                let blend = product_grad(
                    mu[a1][HEX_VERTEX_BITS[la][a1]],
                    mu[a2][HEX_VERTEX_BITS[la][a2]],
                );
                let (s0, s1) = orient_edge_pair(mu[ax][ba], mu[ax][bb], orient.edge_signs[e]);
                sink.edge_bubbles(s0, s1, Some(blend), pe);
            }
            for f in 0..6 {
                let pf = ord.quad_faces[f] as usize;
                assert_order_in_range(pf);
                let (u, v, blend) =
                    quad_face_trace_oriented(CellType::Hex, f, orient.quad_dihedrals[f], xi);
                sink.quad_bubbles(u, v, Some(blend), pf);
            }
            if pc >= 2 {
                integrated_legendre_homog_into(pc, mu[0][0].0, mu[0][1].0, &mut sink.b0);
                integrated_legendre_homog_into(pc, mu[1][0].0, mu[1][1].0, &mut sink.b1);
                integrated_legendre_homog_into(pc, mu[2][0].0, mu[2][1].0, &mut sink.b2);
                for i in 2..=pc {
                    let (vi, di0, di1) = sink.b0[i];
                    let li = grad_s0_s1(vi, di0, di1, mu[0][0].1, mu[0][1].1);
                    for j in 2..=pc {
                        let (vj, dj0, dj1) = sink.b1[j];
                        let lj = grad_s0_s1(vj, dj0, dj1, mu[1][0].1, mu[1][1].1);
                        let lij = product_grad(li, lj);
                        for k in 2..=pc {
                            let (vk, dk0, dk1) = sink.b2[k];
                            let lk = grad_s0_s1(vk, dk0, dk1, mu[2][0].1, mu[2][1].1);
                            sink.push(product_grad(lij, lk));
                        }
                    }
                }
            }
        }
    }

    debug_assert_eq!(sink.idx, counts.total);
}

/// Evaluates all oriented hierarchical `H¹` basis functions and reference gradients on `ct`
/// at reference point `xi`, returning a newly allocated [`HpH1Eval`].
pub fn eval_h1(ct: CellType, ord: &CellOrders, orient: &CellOrientation, xi: [f64; 3]) -> HpH1Eval {
    let n = h1_entity_counts(ct, ord).total;
    let mut val = vec![0.0; n];
    let mut grad = vec![[0.0; 3]; n];
    eval_h1_into(ct, ord, orient, xi, &mut val, &mut grad);
    HpH1Eval { val, grad }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fem_mixed::cell_corner_ref_coords;
    use crate::hp::quad::hp_quad_rule;
    use crate::mesh::mixed::{
        cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, d3_apply, d3_perm_for_keys,
        d4_apply, d4_dihedral_for_keys,
    };

    fn interior_pt(ct: CellType) -> [f64; 3] {
        match ct {
            CellType::Tri => [0.27, 0.34, 0.0],
            CellType::Quad => [0.19, -0.37, 0.0],
            CellType::Tet => [0.18, 0.23, 0.29],
            CellType::Prism => [0.21, 0.31, -0.27],
            CellType::Hex => [0.17, -0.33, 0.41],
        }
    }

    fn interp_corners(ct: CellType, local_verts: &[usize], weights: &[f64]) -> [f64; 3] {
        let corners = cell_corner_ref_coords(ct);
        let mut out = [0.0; 3];
        for (&lv, &w) in local_verts.iter().zip(weights) {
            out[0] += w * corners[lv][0];
            out[1] += w * corners[lv][1];
            out[2] += w * corners[lv][2];
        }
        out
    }

    fn entity_range_edge(ct: CellType, ord: &CellOrders, e: usize) -> (usize, usize) {
        let c = h1_entity_counts(ct, ord);
        let mut start = c.n_vertices;
        for i in 0..e {
            start += c.edge_counts[i];
        }
        (start, start + c.edge_counts[e])
    }

    fn entity_range_tri_face(ct: CellType, ord: &CellOrders, f: usize) -> (usize, usize) {
        let c = h1_entity_counts(ct, ord);
        let mut start = c.n_vertices + c.n_edge_dofs;
        for i in 0..f {
            start += c.tri_face_counts[i];
        }
        (start, start + c.tri_face_counts[f])
    }

    fn entity_range_quad_face(ct: CellType, ord: &CellOrders, f: usize) -> (usize, usize) {
        let c = h1_entity_counts(ct, ord);
        let mut start = c.n_vertices + c.n_edge_dofs + c.n_tri_face_dofs;
        for i in 0..f {
            start += c.quad_face_counts[i];
        }
        (start, start + c.quad_face_counts[f])
    }

    fn find_local_edge(ct: CellType, a: usize, b: usize) -> (usize, i8) {
        for (i, &(la, lb)) in cell_local_edges(ct).iter().enumerate() {
            if la == a && lb == b {
                return (i, 1);
            }
            if la == b && lb == a {
                return (i, -1);
            }
        }
        panic!("edge ({a},{b}) not found on {ct:?}");
    }

    #[test]
    fn h1_partition_of_unity_and_fd_gradients_all_shapes_and_orders() {
        let all_cts = [
            CellType::Tri,
            CellType::Quad,
            CellType::Tet,
            CellType::Prism,
            CellType::Hex,
        ];
        let h = 1e-6;
        for ct in all_cts {
            let is_2d = matches!(ct, CellType::Tri | CellType::Quad);
            let ndim = if is_2d { 2 } else { 3 };
            let xi = interior_pt(ct);
            let orient = CellOrientation {
                edge_signs: [1, -1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1],
                tri_perms: [3, 5, 2, 4],
                quad_dihedrals: [5, 3, 7, 1, 6, 2],
            };

            for p in [1u8, 2, 3, 4, 6, 8] {
                let ord = CellOrders::uniform(p);
                let counts = h1_entity_counts(ct, &ord);
                let ev = eval_h1(ct, &ord, &orient, xi);
                assert_eq!(ev.val.len(), counts.total);
                assert_eq!(ev.grad.len(), counts.total);

                // Partition of unity on vertex basis functions.
                let vsum: f64 = ev.val[..counts.n_vertices].iter().sum();
                assert!((vsum - 1.0).abs() < 1e-14, "{ct:?} p={p} vsum={vsum}");
                for d in 0..3 {
                    let gsum: f64 = ev.grad[..counts.n_vertices].iter().map(|g| g[d]).sum();
                    assert!(gsum.abs() < 1e-14, "{ct:?} p={p} d={d} gsum={gsum}");
                }

                // Central FD check on every basis function.
                for d in 0..3 {
                    let mut xp = xi;
                    let mut xm = xi;
                    xp[d] += h;
                    xm[d] -= h;
                    let ep = eval_h1(ct, &ord, &orient, xp);
                    let em = eval_h1(ct, &ord, &orient, xm);
                    for a in 0..counts.total {
                        let fd = (ep.val[a] - em.val[a]) / (2.0 * h);
                        let sc = 1.0 + ev.grad[a][d].abs();
                        assert!(
                            (ev.grad[a][d] - fd).abs() < 1e-7 * sc,
                            "{ct:?} p={p} dof={a} d={d}: analytic={} fd={fd}",
                            ev.grad[a][d]
                        );
                        if d >= ndim {
                            assert_eq!(ev.grad[a][d], 0.0);
                        }
                    }
                }
            }

            // Variable-order FD check.
            let var_ord = CellOrders {
                edges: [2, 5, 3, 7, 1, 6, 4, 8, 2, 5, 3, 6],
                tri_faces: [3, 7, 4, 6],
                quad_faces: [2, 5, 8, 4, 3, 6],
                cell: 7,
            };
            let ev = eval_h1(ct, &var_ord, &orient, xi);
            assert_eq!(ev.val.len(), h1_entity_counts(ct, &var_ord).total);
            for d in 0..ndim {
                let mut xp = xi;
                let mut xm = xi;
                xp[d] += h;
                xm[d] -= h;
                let ep = eval_h1(ct, &var_ord, &orient, xp);
                let em = eval_h1(ct, &var_ord, &orient, xm);
                for a in 0..ev.val.len() {
                    let fd = (ep.val[a] - em.val[a]) / (2.0 * h);
                    let sc = 1.0 + ev.grad[a][d].abs();
                    assert!((ev.grad[a][d] - fd).abs() < 1e-7 * sc);
                }
            }
        }
    }

    #[test]
    fn h1_edge_conformity_both_signs_and_cross_shape() {
        let pairs: [(CellType, usize, CellType, usize); 5] = [
            (CellType::Tri, 2, CellType::Tri, 0),
            (CellType::Tri, 1, CellType::Quad, 3),
            (CellType::Quad, 2, CellType::Quad, 0),
            (CellType::Tet, 4, CellType::Prism, 6),
            (CellType::Prism, 1, CellType::Hex, 9),
        ];
        for (ct_a, ea, ct_b, eb) in pairs {
            let va = cell_local_edges(ct_a)[ea];
            let vb = cell_local_edges(ct_b)[eb];
            for p in [2u8, 3, 4, 6, 8] {
                let ord = CellOrders::uniform(p);
                for flip in [false, true] {
                    let mut orient_a = CellOrientation::identity();
                    let mut orient_b = CellOrientation::identity();
                    // Global keys assign edge endpoints (0, 1) on A, and (0, 1) or (1, 0) on B.
                    orient_a.edge_signs[ea] = 1;
                    orient_b.edge_signs[eb] = if flip { -1 } else { 1 };
                    let (sa, ea_end) = entity_range_edge(ct_a, &ord, ea);
                    let (sb, eb_end) = entity_range_edge(ct_b, &ord, eb);
                    assert_eq!(ea_end - sa, eb_end - sb);

                    for &t in &[0.0, 0.13, 0.37, 0.5, 0.79, 1.0] {
                        let pa = interp_corners(ct_a, &[va.0, va.1], &[1.0 - t, t]);
                        let pb = if flip {
                            interp_corners(ct_b, &[vb.0, vb.1], &[t, 1.0 - t])
                        } else {
                            interp_corners(ct_b, &[vb.0, vb.1], &[1.0 - t, t])
                        };
                        let eva = eval_h1(ct_a, &ord, &orient_a, pa);
                        let evb = eval_h1(ct_b, &ord, &orient_b, pb);
                        for k in 0..(ea_end - sa) {
                            assert!(
                                (eva.val[sa + k] - evb.val[sb + k]).abs() < 1e-13,
                                "{ct_a:?}({ea}) vs {ct_b:?}({eb}) p={p} flip={flip} t={t} k={k}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn h1_tri_face_conformity_all_6_d3_permutations() {
        let bary_samples = [
            [0.21, 0.33, 0.46],
            [0.64, 0.19, 0.17],
            [0.12, 0.71, 0.17],
            [0.0, 0.35, 0.65],
            [0.5, 0.5, 0.0],
        ];
        // Pair 1: Tet(face 0) vs Tet(face 3)
        // Pair 2: Tet(face 1) vs Prism(face 0)
        // Pair 3: Tet(face 2) vs Prism(face 1)
        let pairs = [
            (CellType::Tet, 0usize, CellType::Tet, 3usize),
            (CellType::Tet, 1, CellType::Prism, 0),
            (CellType::Tet, 2, CellType::Prism, 1),
        ];

        for (ct_a, fa, ct_b, fb) in pairs {
            let lfa = cell_local_tri_faces(ct_a)[fa];
            let lfb = cell_local_tri_faces(ct_b)[fb];

            for perm_rel in 0u8..6 {
                // Canonical global keys [0, 1, 2] attached to A's local vertices [lfa[0], lfa[1], lfa[2]].
                // B's local vertices [lfb[0], lfb[1], lfb[2]] hold the permuted keys.
                let keys_a = [0u32, 1, 2];
                let keys_b = d3_apply(perm_rel, keys_a);

                let mut orient_a = CellOrientation::identity();
                let mut orient_b = CellOrientation::identity();
                orient_a.tri_perms[fa] = d3_perm_for_keys(keys_a);
                orient_b.tri_perms[fb] = d3_perm_for_keys(keys_b);

                // Also orient all 3 boundary edges consistently by global keys.
                let key_at_a = |lv: usize| keys_a[lfa.iter().position(|&x| x == lv).unwrap()];
                let key_at_b = |lv: usize| keys_b[lfb.iter().position(|&x| x == lv).unwrap()];
                let mut edge_pairs = Vec::new();
                for &(i, j) in &[(0usize, 1usize), (0, 2), (1, 2)] {
                    let (ea, sa_sign) = find_local_edge(ct_a, lfa[i], lfa[j]);
                    let k0 = key_at_a(lfa[i]);
                    let k1 = key_at_a(lfa[j]);
                    orient_a.edge_signs[ea] = if (k0 < k1) == (sa_sign > 0) { 1 } else { -1 };

                    // Find the matching global edge on B.
                    let bi = keys_b.iter().position(|&k| k == k0).unwrap();
                    let bj = keys_b.iter().position(|&k| k == k1).unwrap();
                    let (eb, sb_sign) = find_local_edge(ct_b, lfb[bi], lfb[bj]);
                    let kb0 = key_at_b(lfb[bi]);
                    let kb1 = key_at_b(lfb[bj]);
                    orient_b.edge_signs[eb] = if (kb0 < kb1) == (sb_sign > 0) { 1 } else { -1 };
                    edge_pairs.push((ea, eb));
                }

                for p in [2u8, 3, 4, 6, 8] {
                    let ord = CellOrders::uniform(p);
                    let (f_sa, f_ea) = entity_range_tri_face(ct_a, &ord, fa);
                    let (f_sb, f_eb) = entity_range_tri_face(ct_b, &ord, fb);
                    assert_eq!(f_ea - f_sa, f_eb - f_sb);

                    for &w in &bary_samples {
                        // w[k] is the barycentric weight for global vertex with key k.
                        let wb = d3_apply(perm_rel, w);
                        let pa = interp_corners(ct_a, &lfa, &w);
                        let pb = interp_corners(ct_b, &lfb, &wb);
                        let eva = eval_h1(ct_a, &ord, &orient_a, pa);
                        let evb = eval_h1(ct_b, &ord, &orient_b, pb);

                        // Face bubbles must match identically.
                        for k in 0..(f_ea - f_sa) {
                            assert!(
                                (eva.val[f_sa + k] - evb.val[f_sb + k]).abs() < 1e-13,
                                "tri face mismatch {ct_a:?}({fa})-{ct_b:?}({fb}) perm={perm_rel} p={p} k={k}: {} vs {}",
                                eva.val[f_sa + k],
                                evb.val[f_sb + k]
                            );
                        }
                        // Edge bubbles on the 3 shared edges must match identically.
                        for &(ea, eb) in &edge_pairs {
                            let (esa, eea) = entity_range_edge(ct_a, &ord, ea);
                            let (esb, eeb) = entity_range_edge(ct_b, &ord, eb);
                            assert_eq!(eea - esa, eeb - esb);
                            for k in 0..(eea - esa) {
                                assert!(
                                    (eva.val[esa + k] - evb.val[esb + k]).abs() < 1e-13,
                                    "tri shared edge mismatch perm={perm_rel} p={p}"
                                );
                            }
                        }
                        // Non-owned face and interior DOFs must vanish identically on this face.
                        let ca = h1_entity_counts(ct_a, &ord);
                        for f_other in 0..cell_local_tri_faces(ct_a).len() {
                            if f_other == fa {
                                continue;
                            }
                            let (s, e) = entity_range_tri_face(ct_a, &ord, f_other);
                            for a in s..e {
                                assert!(eva.val[a].abs() < 1e-14);
                            }
                        }
                        for a in (ca.total - ca.n_cell_dofs)..ca.total {
                            assert!(eva.val[a].abs() < 1e-14);
                        }
                        let cb = h1_entity_counts(ct_b, &ord);
                        for f_other in 0..cell_local_tri_faces(ct_b).len() {
                            if f_other == fb {
                                continue;
                            }
                            let (s, e) = entity_range_tri_face(ct_b, &ord, f_other);
                            for a in s..e {
                                assert!(evb.val[a].abs() < 1e-14);
                            }
                        }
                        for f_q in 0..cell_local_quad_faces(ct_b).len() {
                            let (s, e) = entity_range_quad_face(ct_b, &ord, f_q);
                            for a in s..e {
                                assert!(evb.val[a].abs() < 1e-14);
                            }
                        }
                        for a in (cb.total - cb.n_cell_dofs)..cb.total {
                            assert!(evb.val[a].abs() < 1e-14);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn h1_quad_face_conformity_all_8_d4_dihedrals() {
        let uv_samples = [
            (0.17, 0.29),
            (0.63, 0.41),
            (0.22, 0.84),
            (0.0, 0.37),
            (0.5, 1.0),
        ];
        // Test Hex-Hex and Prism-Hex shared quad faces.
        let pairs = [
            (CellType::Hex, 0usize, CellType::Hex, 5usize),
            (CellType::Prism, 0, CellType::Hex, 2),
            (CellType::Prism, 2, CellType::Hex, 4),
        ];

        for (ct_a, fa, ct_b, fb) in pairs {
            let lfa = cell_local_quad_faces(ct_a)[fa];
            let lfb = cell_local_quad_faces(ct_b)[fb];

            for d_rel in 0u8..8 {
                let keys_a = [10u32, 20, 30, 40];
                let keys_b = d4_apply(d_rel, keys_a);

                let mut orient_a = CellOrientation::identity();
                let mut orient_b = CellOrientation::identity();
                orient_a.quad_dihedrals[fa] = d4_dihedral_for_keys(keys_a);
                orient_b.quad_dihedrals[fb] = d4_dihedral_for_keys(keys_b);

                let mut edge_pairs = Vec::new();
                for i in 0..4 {
                    let j = (i + 1) % 4;
                    let k0 = keys_a[i];
                    let k1 = keys_a[j];
                    let (ea, sa_sign) = find_local_edge(ct_a, lfa[i], lfa[j]);
                    orient_a.edge_signs[ea] = if (k0 < k1) == (sa_sign > 0) { 1 } else { -1 };

                    let bi = keys_b.iter().position(|&k| k == k0).unwrap();
                    let bj = keys_b.iter().position(|&k| k == k1).unwrap();
                    let (eb, sb_sign) = find_local_edge(ct_b, lfb[bi], lfb[bj]);
                    orient_b.edge_signs[eb] = if (k0 < k1) == (sb_sign > 0) { 1 } else { -1 };
                    edge_pairs.push((ea, eb));
                }

                for p in [2u8, 3, 4, 6, 8] {
                    let ord = CellOrders::uniform(p);
                    let (f_sa, f_ea) = entity_range_quad_face(ct_a, &ord, fa);
                    let (f_sb, f_eb) = entity_range_quad_face(ct_b, &ord, fb);
                    assert_eq!(f_ea - f_sa, f_eb - f_sb);

                    for &(u, v) in &uv_samples {
                        let wa = [(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v];
                        let wb = d4_apply(d_rel, wa);
                        let pa = interp_corners(ct_a, &lfa, &wa);
                        let pb = interp_corners(ct_b, &lfb, &wb);
                        let eva = eval_h1(ct_a, &ord, &orient_a, pa);
                        let evb = eval_h1(ct_b, &ord, &orient_b, pb);

                        for k in 0..(f_ea - f_sa) {
                            assert!(
                                (eva.val[f_sa + k] - evb.val[f_sb + k]).abs() < 1e-13,
                                "quad face mismatch {ct_a:?}({fa})-{ct_b:?}({fb}) d={d_rel} p={p} k={k}: {} vs {}",
                                eva.val[f_sa + k],
                                evb.val[f_sb + k]
                            );
                        }
                        for &(ea, eb) in &edge_pairs {
                            let (esa, eea) = entity_range_edge(ct_a, &ord, ea);
                            let (esb, eeb) = entity_range_edge(ct_b, &ord, eb);
                            assert_eq!(eea - esa, eeb - esb);
                            for k in 0..(eea - esa) {
                                assert!(
                                    (eva.val[esa + k] - evb.val[esb + k]).abs() < 1e-13,
                                    "quad shared edge mismatch d={d_rel} p={p}"
                                );
                            }
                        }
                        // Non-owned quad/tri faces and cell bubbles vanish identically on this face.
                        let ca = h1_entity_counts(ct_a, &ord);
                        for f_other in 0..cell_local_quad_faces(ct_a).len() {
                            if f_other == fa {
                                continue;
                            }
                            let (s, e) = entity_range_quad_face(ct_a, &ord, f_other);
                            for a in s..e {
                                assert!(eva.val[a].abs() < 1e-14);
                            }
                        }
                        for f_t in 0..cell_local_tri_faces(ct_a).len() {
                            let (s, e) = entity_range_tri_face(ct_a, &ord, f_t);
                            for a in s..e {
                                assert!(eva.val[a].abs() < 1e-14);
                            }
                        }
                        for a in (ca.total - ca.n_cell_dofs)..ca.total {
                            assert!(eva.val[a].abs() < 1e-14);
                        }
                        let cb = h1_entity_counts(ct_b, &ord);
                        for f_other in 0..cell_local_quad_faces(ct_b).len() {
                            if f_other == fb {
                                continue;
                            }
                            let (s, e) = entity_range_quad_face(ct_b, &ord, f_other);
                            for a in s..e {
                                assert!(evb.val[a].abs() < 1e-14);
                            }
                        }
                        for a in (cb.total - cb.n_cell_dofs)..cb.total {
                            assert!(evb.val[a].abs() < 1e-14);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn h1_mass_matrix_spd_and_conditioned_order_8() {
        let p = 8u8;
        let ord = CellOrders::uniform(p);
        let orient = CellOrientation::identity();
        for (ct, expected_vol) in [
            (CellType::Tet, 1.0 / 6.0),
            (CellType::Prism, 1.0),
            (CellType::Hex, 8.0),
        ] {
            let n = h1_entity_counts(ct, &ord).total;
            let rule = hp_quad_rule(ct, 2 * p as usize);
            let mut m = vec![0.0_f64; n * n];
            let mut val = vec![0.0_f64; n];
            let mut grad = vec![[0.0; 3]; n];
            for (pt, &w) in rule.pts.iter().zip(&rule.w) {
                eval_h1_into(ct, &ord, &orient, *pt, &mut val, &mut grad);
                for i in 0..n {
                    let wi = w * val[i];
                    let row = &mut m[i * n..i * n + n];
                    for j in i..n {
                        row[j] += wi * val[j];
                    }
                }
            }
            for i in 0..n {
                for j in 0..i {
                    m[i * n + j] = m[j * n + i];
                }
            }
            // Sum of vertex-vertex block equals reference cell volume.
            let nv = ct.nv();
            let mut vvol = 0.0;
            for i in 0..nv {
                for j in 0..nv {
                    vvol += m[i * n + j];
                }
            }
            assert!(
                (vvol - expected_vol).abs() < 1e-13,
                "{ct:?}: vvol={vvol} vs {expected_vol}"
            );

            // Check strict SPD and diagonally-preconditioned condition number via faer EVD.
            let diag_inv_sqrt: Vec<f64> = (0..n).map(|i| 1.0 / m[i * n + i].sqrt()).collect();
            let m_scaled = faer::Mat::from_fn(n, n, |i, j| {
                m[i * n + j] * diag_inv_sqrt[i] * diag_inv_sqrt[j]
            });
            let evs = m_scaled
                .self_adjoint_eigenvalues(faer::Side::Lower)
                .expect("symmetric EVD converged");
            let lmin = evs[0];
            let lmax = evs[n - 1];
            let cond = lmax / lmin;
            println!(
                "H1 order 8 mass {ct:?} ({n}x{n}): lmin={lmin:.3e}, lmax={lmax:.3e}, diag-scaled cond={cond:.3e}"
            );
            assert!(
                lmin > 0.0 && cond.is_finite() && cond < 1e8,
                "{ct:?} order 8 scaled mass matrix: lmin={lmin:.3e}, lmax={lmax:.3e}, cond={cond:.3e}"
            );
        }
    }
}
