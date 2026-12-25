// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Oriented hierarchical `H(curl)` basis functions and local exact-sequence gradient operator
//! up to [`MAX_HP_ORDER`] = 8 on all five reference cell shapes (`Tri`, `Quad`, `Tet`, `Prism`,
//! `Hex`), following Fuentes, Keith, Demkowicz, and Nagaraj (`arXiv:1504.03025`).
//!
//! Entity DOF ordering matches [`hcurl_entity_counts`]:
//! 1. Edges `0..ne` (`ord.edges[e]` functions per edge, oriented by `orient.edge_signs[e]`):
//!    - DOF `0`: blended Whitney edge function `blend * (s0 * grad(s1) - s1 * grad(s0))`
//!    - DOFs `1..pe`: exact gradients `\nabla \phi^{H^1}_{edge, e, i}` (`i = 2..=pe`)
//! 2. Triangular faces `0..ntf` (3D `Tet` / `Prism`, sorted by `orient.tri_perms[f]`):
//!    - Exact gradients `\nabla \phi^{H^1}_{tri, f}` followed by rotational face bubbles
//!      spanning the complete `N_p^0(Tri)` bubble space (`p * (p - 1)` total per face).
//! 3. Quadrilateral faces `0..nqf` (3D `Prism` / `Hex`, canonicalized by `orient.quad_dihedrals[f]`):
//!    - Exact gradients `\nabla \phi^{H^1}_{quad, f}` followed by edge-like Whitney and
//!      rotational face bubbles spanning `Q_{p-1, p}^0 \times Q_{p, p-1}^0` (`2 * p * (p - 1)`).
//! 4. Cell interiors (`n_cell_dofs`):
//!    - Exact gradients `\nabla \phi^{H^1}_{cell}` followed by rotational cell bubbles completing
//!      `N_p(Tri)`, `N_p(Quad)`, `N_p(Tet)`, `(N_p(Tri) \otimes Q_p(I)) \oplus (P_p(Tri) \otimes Q_{p-1}(I) d\zeta)`,
//!      and `Q_{p-1, p, p} \times Q_{p, p-1, p} \times Q_{p, p, p-1}`.
//!
//! Because every higher-order `H¹` basis function's gradient appears directly as a basis vector
//! (and every vertex `H¹` basis function's gradient is the exact signed sum of incident Whitney
//! edge functions on all five cell shapes), [`local_gradient_triplets`] is maximally sparse with
//! entries strictly in `{-1.0, +1.0}` and satisfies `\hat{\nabla}\hat{\phi}_a = \sum_b G_{ba}\hat{\mathbf{w}}_b`
//! to machine precision for arbitrary variable [`CellOrders`] and [`CellOrientation`].
//!
//! [`eval_hcurl_into`] uses stack-only polynomial buffers and performs zero heap allocations.

use crate::hp::poly::{
    add_grad, edge_whitney, grad_s0_s1, hex_edge_axis, hex_mu, integrated_jacobi_homog_into,
    integrated_legendre_homog_into, jacobi_homog_into, legendre_homog_into, orient_edge_pair,
    prism_affine_coords, product_grad, quad_face_trace_oriented, quad_mu, tet_bary, tri_bary,
    tri_face_bary_oriented, ScalarGrad, HEX_VERTEX_BITS, PRISM_VERTEX_COORDS,
};
use crate::hp::{
    h1_entity_counts, hcurl_entity_counts, CellOrders, CellOrientation, HpCurlEval, MAX_HP_ORDER,
};
use crate::mesh::cells::CellType;
use crate::mesh::mixed::{
    cell_local_edges, HEX_EDGES, PRISM_EDGES, PRISM_TRI_FACES, QUAD_EDGES, TET_EDGES,
    TET_TRI_FACES, TRI_EDGES,
};

type PolyBuf = [(f64, f64, f64); MAX_HP_ORDER + 1];
type VecCurl = ([f64; 3], [f64; 3]);

#[inline]
fn assert_order_in_range(p: usize) {
    assert!(
        (1..=MAX_HP_ORDER).contains(&p),
        "hp order {p} out of supported range 1..={MAX_HP_ORDER}"
    );
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Pure gradient vector field `\nabla \phi` with identically zero curl.
#[inline]
fn grad_field(phi: ScalarGrad) -> VecCurl {
    (phi.1, [0.0; 3])
}

/// Skew Whitney vector pair `a \nabla b - b \nabla a` with curl `2 (\nabla a \times \nabla b)`.
#[inline]
fn whitney_pair(a: ScalarGrad, b: ScalarGrad) -> VecCurl {
    let c = cross3(a.1, b.1);
    (edge_whitney(a, b), [2.0 * c[0], 2.0 * c[1], 2.0 * c[2]])
}

/// Scaled vector field `s \mathbf{v}` with curl `\nabla s \times \mathbf{v} + s (\nabla \times \mathbf{v})`.
#[inline]
fn scale_vec_curl(s: ScalarGrad, v: VecCurl) -> VecCurl {
    let gx = cross3(s.1, v.0);
    (
        [s.0 * v.0[0], s.0 * v.0[1], s.0 * v.0[2]],
        [
            gx[0] + s.0 * v.1[0],
            gx[1] + s.0 * v.1[1],
            gx[2] + s.0 * v.1[2],
        ],
    )
}

#[inline]
fn maybe_blend(blend: Option<ScalarGrad>, v: VecCurl) -> VecCurl {
    match blend {
        Some(b) => scale_vec_curl(b, v),
        None => v,
    }
}

struct HCurlSink<'a> {
    val: &'a mut [[f64; 3]],
    curl: &'a mut [[f64; 3]],
    idx: usize,
    b0: PolyBuf,
    b1: PolyBuf,
    b2: PolyBuf,
}

impl<'a> HCurlSink<'a> {
    #[inline]
    fn new(val: &'a mut [[f64; 3]], curl: &'a mut [[f64; 3]]) -> Self {
        Self {
            val,
            curl,
            idx: 0,
            b0: [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1],
            b1: [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1],
            b2: [(0.0, 0.0, 0.0); MAX_HP_ORDER + 1],
        }
    }

    #[inline]
    fn push(&mut self, vc: VecCurl) {
        self.val[self.idx] = vc.0;
        self.curl[self.idx] = vc.1;
        self.idx += 1;
    }

    /// Emits `pe` edge DOFs: Whitney lowest-order function followed by `grad(blend * L_i(s0, s1))`
    /// for `i = 2..=pe` (exact match to `h1.rs::edge_bubbles`).
    #[inline]
    fn edge_dofs(&mut self, s0: ScalarGrad, s1: ScalarGrad, blend: Option<ScalarGrad>, pe: usize) {
        self.push(maybe_blend(blend, whitney_pair(s0, s1)));
        if pe < 2 {
            return;
        }
        integrated_legendre_homog_into(pe, s0.0, s1.0, &mut self.b0);
        for i in 2..=pe {
            let (v, d0, d1) = self.b0[i];
            let li = grad_s0_s1(v, d0, d1, s0.1, s1.1);
            let phi = match blend {
                Some(b) => product_grad(b, li),
                None => li,
            };
            self.push(grad_field(phi));
        }
    }

    /// Emits the `p * (p - 1) - (p - 1) * (p - 2) / 2 = (p - 1) * (p + 2) / 2` rotational
    /// triangular face bubbles (multiplied by `scale`, if any).
    ///
    /// - Family I (`p * (p - 1) / 2`): `L_j^{2m+2}(s0+s1, s2) * \mathcal{L}_m(s0, s1) * E_{01}`
    ///   for `m = 0..=p-2, j = 1..=p-1-m`. Its curl hits Dubiner modes `(m, j)` (`j >= 1`).
    /// - Family II (`p - 1`): `s0 * \mathcal{P}_m^2(s0, s1) * E_{12}` for `m = 0..=p-2`.
    ///   Its curl completes the remaining `(m + 1, 0)` modes in a block lower-triangular system.
    #[inline]
    fn tri_rot_bubbles(
        &mut self,
        s0: ScalarGrad,
        s1: ScalarGrad,
        s2: ScalarGrad,
        scale: Option<ScalarGrad>,
        p: usize,
    ) {
        if p < 2 {
            return;
        }
        let t01 = add_grad(s0, s1);
        let e01 = whitney_pair(s0, s1);
        let e12 = whitney_pair(s1, s2);

        legendre_homog_into(p - 2, s0.0, s1.0, &mut self.b0);
        for m in 0..=(p - 2) {
            let (vm, dm0, dm1) = self.b0[m];
            let lm = grad_s0_s1(vm, dm0, dm1, s0.1, s1.1);
            let lm_s = match scale {
                Some(sc) => product_grad(sc, lm),
                None => lm,
            };
            let j_max = p - 1 - m;
            integrated_jacobi_homog_into(j_max, (2 * m + 2) as u32, t01.0, s2.0, &mut self.b1);
            for j in 1..=j_max {
                let (vj, dj0, dj1) = self.b1[j];
                let lj = grad_s0_s1(vj, dj0, dj1, t01.1, s2.1);
                let fac = product_grad(lm_s, lj);
                self.push(scale_vec_curl(fac, e01));
            }
        }

        // Weight alpha = 2 matches the s0^2 factor on the edge s2 = 0.
        jacobi_homog_into(p - 2, 2, s0.0, s1.0, &mut self.b0);
        let s0_s = match scale {
            Some(sc) => product_grad(sc, s0),
            None => s0,
        };
        for m in 0..=(p - 2) {
            let (vm, dm0, dm1) = self.b0[m];
            let pm = grad_s0_s1(vm, dm0, dm1, s0.1, s1.1);
            let fac = product_grad(s0_s, pm);
            self.push(scale_vec_curl(fac, e12));
        }
    }

    /// Emits all `p * (p - 1)` oriented triangular face/cell bubbles: exact `H¹` gradient
    /// bubbles first (matching `h1.rs::tri_bubbles`), then [`Self::tri_rot_bubbles`].
    #[inline]
    fn tri_dofs(
        &mut self,
        s0: ScalarGrad,
        s1: ScalarGrad,
        s2: ScalarGrad,
        blend: Option<ScalarGrad>,
        p: usize,
    ) {
        if p < 2 {
            return;
        }
        if p >= 3 {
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
                    self.push(grad_field(product_grad(li_b, lj)));
                }
            }
        }
        self.tri_rot_bubbles(s0, s1, s2, blend, p);
    }

    /// Emits all `2 * p * (p - 1)` oriented quadrilateral face/cell bubbles:
    /// 1. `(p - 1)^2` exact `H¹` gradient bubbles `grad(blend * L_i(u) * L_j(v))` (matching `h1.rs::quad_bubbles`)
    /// 2. `p - 1` `u`-Whitney bubbles `blend * L_j(v) * E_u` (`j = 2..=p`)
    /// 3. `p - 1` `v`-Whitney bubbles `blend * L_i(u) * E_v` (`i = 2..=p`)
    /// 4. `(p - 1)^2` rotational companions `blend * (L_j(v) * grad(L_i(u)) - L_i(u) * grad(L_j(v)))`
    ///
    /// Using `E_u = edge_whitney(u0, u1)` and `E_v = edge_whitney(v0, v1)` guarantees that tangential
    /// traces vanish on non-owned lateral quad faces of `Prism` while agreeing identically with `Hex`
    /// (where `u0 + u1 = 1 => E_u = grad(u1)`) across all 8 `D_4` dihedral symmetries.
    #[inline]
    fn quad_dofs(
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

        // Family 0: exact gradients of `h1.rs::quad_bubbles`.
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
                self.push(grad_field(product_grad(li_b, lj)));
            }
        }

        // Family 1: u-direction Whitney * L_j(v).
        let eu = maybe_blend(blend, whitney_pair(u.0, u.1));
        for j in 2..=p {
            let (vj, dv0, dv1) = self.b1[j];
            let lj = grad_s0_s1(vj, dv0, dv1, v.0 .1, v.1 .1);
            self.push(scale_vec_curl(lj, eu));
        }

        // Family 2: v-direction Whitney * L_i(u).
        let ev = maybe_blend(blend, whitney_pair(v.0, v.1));
        for i in 2..=p {
            let (ui, du0, du1) = self.b0[i];
            let li = grad_s0_s1(ui, du0, du1, u.0 .1, u.1 .1);
            self.push(scale_vec_curl(li, ev));
        }

        // Family 3: rotational skew pairs `blend * (L_j grad L_i - L_i grad L_j)`.
        for i in 2..=p {
            let (ui, du0, du1) = self.b0[i];
            let li = grad_s0_s1(ui, du0, du1, u.0 .1, u.1 .1);
            for j in 2..=p {
                let (vj, dv0, dv1) = self.b1[j];
                let lj = grad_s0_s1(vj, dv0, dv1, v.0 .1, v.1 .1);
                self.push(maybe_blend(blend, whitney_pair(lj, li)));
            }
        }
    }

    /// Emits `C(pc, 3) = pc*(pc-1)*(pc-2)/6` Dubiner-weighted `Tet` interior bubbles
    /// `D_{a,b,c}(q0, q1, q2, q3) * vec` for `a, b, c >= 0, a + b + c <= d_max`.
    #[inline]
    fn tet_dubiner_vec(
        &mut self,
        q0: ScalarGrad,
        q1: ScalarGrad,
        q2: ScalarGrad,
        q3: ScalarGrad,
        vec: VecCurl,
        d_max: usize,
    ) {
        let t01 = add_grad(q0, q1);
        let t012 = add_grad(t01, q2);
        legendre_homog_into(d_max, q0.0, q1.0, &mut self.b0);
        for a in 0..=d_max {
            let (va, da0, da1) = self.b0[a];
            let pa = grad_s0_s1(va, da0, da1, q0.1, q1.1);
            let b_max = d_max - a;
            jacobi_homog_into(b_max, (2 * a + 1) as u32, t01.0, q2.0, &mut self.b1);
            for b in 0..=b_max {
                let (vb, db0, db1) = self.b1[b];
                let pb = grad_s0_s1(vb, db0, db1, t01.1, q2.1);
                let pab = product_grad(pa, pb);
                let c_max = b_max - b;
                jacobi_homog_into(c_max, (2 * (a + b) + 2) as u32, t012.0, q3.0, &mut self.b2);
                for c in 0..=c_max {
                    let (vc, dc0, dc1) = self.b2[c];
                    let pc_val = grad_s0_s1(vc, dc0, dc1, t012.1, q3.1);
                    self.push(scale_vec_curl(product_grad(pab, pc_val), vec));
                }
            }
        }
    }
}

/// Evaluates all oriented hierarchical `H(curl)` basis functions and reference curls on `ct`
/// at reference point `xi` into pre-allocated slices `val_out` and `curl_out` (length `>= total`).
///
/// In 2D (`Tri`, `Quad`), vectors lie in the `(xi, eta)` plane (`val[2] == 0`) and curls point
/// along `+zeta` (`curl = [0, 0, dw_y/dxi - dw_x/deta]`).
///
/// Performs zero heap allocations.
pub fn eval_hcurl_into(
    ct: CellType,
    ord: &CellOrders,
    orient: &CellOrientation,
    xi: [f64; 3],
    val_out: &mut [[f64; 3]],
    curl_out: &mut [[f64; 3]],
) {
    let counts = hcurl_entity_counts(ct, ord);
    assert!(
        val_out.len() >= counts.total && curl_out.len() >= counts.total,
        "output buffers too short: need {}, got ({}, {})",
        counts.total,
        val_out.len(),
        curl_out.len()
    );
    let pc = ord.cell as usize;
    assert_order_in_range(pc);

    let mut sink = HCurlSink::new(val_out, curl_out);

    match ct {
        CellType::Tri => {
            let lam = tri_bary(xi[0], xi[1]);
            for (e, &(la, lb)) in TRI_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (s0, s1) = orient_edge_pair(lam[la], lam[lb], orient.edge_signs[e]);
                sink.edge_dofs(s0, s1, None, pe);
            }
            sink.tri_dofs(lam[0], lam[1], lam[2], None, pc);
        }
        CellType::Quad => {
            let mu = quad_mu(xi[0], xi[1]);
            for (e, &(la, lb)) in QUAD_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (ax, ba, bb) = hex_edge_axis(la, lb);
                let other = 1 - ax;
                let blend = mu[other][HEX_VERTEX_BITS[la][other]];
                let (s0, s1) = orient_edge_pair(mu[ax][ba], mu[ax][bb], orient.edge_signs[e]);
                sink.edge_dofs(s0, s1, Some(blend), pe);
            }
            sink.quad_dofs((mu[0][0], mu[0][1]), (mu[1][0], mu[1][1]), None, pc);
        }
        CellType::Tet => {
            let lam = tet_bary(xi);
            for (e, &(la, lb)) in TET_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (s0, s1) = orient_edge_pair(lam[la], lam[lb], orient.edge_signs[e]);
                sink.edge_dofs(s0, s1, None, pe);
            }
            for (f, lf) in TET_TRI_FACES.iter().enumerate() {
                let pf = ord.tri_faces[f] as usize;
                assert_order_in_range(pf);
                let [s0, s1, s2] = tri_face_bary_oriented(
                    [lam[lf[0]], lam[lf[1]], lam[lf[2]]],
                    orient.tri_perms[f],
                );
                sink.tri_dofs(s0, s1, s2, None, pf);
            }
            if pc >= 3 {
                let t01 = add_grad(lam[0], lam[1]);
                let t012 = add_grad(t01, lam[2]);

                // Family 0: exact gradients of `h1.rs` Tet interior bubbles (`C(pc - 1, 3)`).
                if pc >= 4 {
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
                                sink.push(grad_field(product_grad(lij, lk)));
                            }
                        }
                    }
                }

                // Family 1: l1-free `P_{pc-3}(l2, l3) * l2 * l3 * E_{01}` (`C(pc - 1, 2)`).
                // Using `t01 = l0 + l1 = 1 - l2 - l3` keeps every factor strictly independent of `l1`.
                let d_max = pc - 3;
                let e01_b =
                    scale_vec_curl(product_grad(lam[2], lam[3]), whitney_pair(lam[0], lam[1]));
                jacobi_homog_into(d_max, 2, lam[2].0, t01.0, &mut sink.b0);
                for j in 0..=d_max {
                    let (vj, dj0, dj1) = sink.b0[j];
                    let pj = grad_s0_s1(vj, dj0, dj1, lam[2].1, t01.1);
                    let k_max = d_max - j;
                    jacobi_homog_into(k_max, (2 * j + 5) as u32, t012.0, lam[3].0, &mut sink.b1);
                    for k in 0..=k_max {
                        let (vk, dk0, dk1) = sink.b1[k];
                        let pk = grad_s0_s1(vk, dk0, dk1, t012.1, lam[3].1);
                        sink.push(scale_vec_curl(product_grad(pj, pk), e01_b));
                    }
                }

                // Family 2 & 3: `P_{pc-3}(Tet) * l1 * l3 * E_{02}` and `* l1 * l2 * E_{03}` (`2 * C(pc, 3)`).
                // Together with Family 0 & 1, `det([l2 l3 E01, l1 l3 E02, l1 l2 E03]) = l0^2 > 0`
                // and Euler degree separation prove strict linear independence for all `pc >= 3`.
                let e02_b =
                    scale_vec_curl(product_grad(lam[1], lam[3]), whitney_pair(lam[0], lam[2]));
                sink.tet_dubiner_vec(lam[0], lam[2], lam[1], lam[3], e02_b, d_max);
                let e03_b =
                    scale_vec_curl(product_grad(lam[1], lam[2]), whitney_pair(lam[0], lam[3]));
                sink.tet_dubiner_vec(lam[0], lam[3], lam[1], lam[2], e03_b, d_max);
            }
        }
        CellType::Prism => {
            let (lam, mu_z) = prism_affine_coords(xi);
            for (e, &(la, lb)) in PRISM_EDGES.iter().enumerate() {
                let pe = ord.edges[e] as usize;
                assert_order_in_range(pe);
                let (ta, za) = PRISM_VERTEX_COORDS[la];
                let (tb, zb) = PRISM_VERTEX_COORDS[lb];
                if za == zb {
                    let (s0, s1) = orient_edge_pair(lam[ta], lam[tb], orient.edge_signs[e]);
                    sink.edge_dofs(s0, s1, Some(mu_z[za]), pe);
                } else {
                    let (s0, s1) = orient_edge_pair(mu_z[za], mu_z[zb], orient.edge_signs[e]);
                    sink.edge_dofs(s0, s1, Some(lam[ta]), pe);
                }
            }
            for (f, lf) in PRISM_TRI_FACES.iter().enumerate() {
                let pf = ord.tri_faces[f] as usize;
                assert_order_in_range(pf);
                let z = PRISM_VERTEX_COORDS[lf[0]].1;
                let [s0, s1, s2] = tri_face_bary_oriented(lam, orient.tri_perms[f]);
                sink.tri_dofs(s0, s1, s2, Some(mu_z[z]), pf);
            }
            for f in 0..3 {
                let pf = ord.quad_faces[f] as usize;
                assert_order_in_range(pf);
                let (u, v, _blend) =
                    quad_face_trace_oriented(CellType::Prism, f, orient.quad_dihedrals[f], xi);
                // Opposite barycentric coordinate already vanishes on non-owned lateral quad faces.
                sink.quad_dofs(u, v, None, pf);
            }
            if pc >= 2 {
                integrated_legendre_homog_into(pc, mu_z[0].0, mu_z[1].0, &mut sink.b2);
                if pc >= 3 {
                    let t01 = add_grad(lam[0], lam[1]);
                    integrated_legendre_homog_into(pc - 1, lam[0].0, lam[1].0, &mut sink.b0);
                    // Family 0: exact gradients of `h1.rs` Prism interior bubbles.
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
                                sink.push(grad_field(product_grad(tri_b, lk)));
                            }
                        }
                    }
                    // Family 1: rotational skew companions `L_k * grad(tri_b) - tri_b * grad(L_k)`.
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
                                sink.push(whitney_pair(lk, tri_b));
                            }
                        }
                    }
                }
                // Family 2: `L_k(mu_z) * tri_rot_bubbles(pc)` (`(pc - 1) * (pc - 1) * (pc + 2) / 2`).
                // Copy `b2` to a small stack array since `tri_rot_bubbles` reuses `sink.b0`/`sink.b1`.
                let kz = sink.b2;
                for k in 2..=pc {
                    let (vk, dk0, dk1) = kz[k];
                    let lk = grad_s0_s1(vk, dk0, dk1, mu_z[0].1, mu_z[1].1);
                    sink.tri_rot_bubbles(lam[0], lam[1], lam[2], Some(lk), pc);
                }
                // Family 3: vertical lowest-order `dz` bubbles `tri_b * E_z` (`(pc - 1) * (pc - 2) / 2`).
                if pc >= 3 {
                    let t01 = add_grad(lam[0], lam[1]);
                    let dz_w = whitney_pair(mu_z[0], mu_z[1]);
                    integrated_legendre_homog_into(pc - 1, lam[0].0, lam[1].0, &mut sink.b0);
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
                            sink.push(scale_vec_curl(product_grad(li, lj), dz_w));
                        }
                    }
                }
            }
        }
        CellType::Hex => {
            let mu = hex_mu(xi);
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
                sink.edge_dofs(s0, s1, Some(blend), pe);
            }
            for f in 0..6 {
                let pf = ord.quad_faces[f] as usize;
                assert_order_in_range(pf);
                let (u, v, blend) =
                    quad_face_trace_oriented(CellType::Hex, f, orient.quad_dihedrals[f], xi);
                sink.quad_dofs(u, v, Some(blend), pf);
            }
            if pc >= 2 {
                integrated_legendre_homog_into(pc, mu[0][0].0, mu[0][1].0, &mut sink.b0);
                integrated_legendre_homog_into(pc, mu[1][0].0, mu[1][1].0, &mut sink.b1);
                integrated_legendre_homog_into(pc, mu[2][0].0, mu[2][1].0, &mut sink.b2);

                // Family 0: exact gradients of `h1.rs` Hex interior bubbles (`(pc - 1)^3`).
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
                            sink.push(grad_field(product_grad(lij, lk)));
                        }
                    }
                }

                // Family 1: two mutually orthogonal rotational companions per `(i, j, k)` (`2 * (pc - 1)^3`):
                //   w_a = L_k * (L_j grad L_i - L_i grad L_j)
                //   w_b = grad(L_i L_j L_k) - 3 * L_i L_j grad L_k
                for i in 2..=pc {
                    let (vi, di0, di1) = sink.b0[i];
                    let li = grad_s0_s1(vi, di0, di1, mu[0][0].1, mu[0][1].1);
                    for j in 2..=pc {
                        let (vj, dj0, dj1) = sink.b1[j];
                        let lj = grad_s0_s1(vj, dj0, dj1, mu[1][0].1, mu[1][1].1);
                        let lij = product_grad(li, lj);
                        let skew_ij = whitney_pair(lj, li);
                        for k in 2..=pc {
                            let (vk, dk0, dk1) = sink.b2[k];
                            let lk = grad_s0_s1(vk, dk0, dk1, mu[2][0].1, mu[2][1].1);
                            sink.push(scale_vec_curl(lk, skew_ij));
                            let g_ijk = product_grad(lij, lk).1;
                            let c3 = cross3(lij.1, lk.1);
                            sink.push((
                                [
                                    g_ijk[0] - 3.0 * lij.0 * lk.1[0],
                                    g_ijk[1] - 3.0 * lij.0 * lk.1[1],
                                    g_ijk[2] - 3.0 * lij.0 * lk.1[2],
                                ],
                                [-3.0 * c3[0], -3.0 * c3[1], -3.0 * c3[2]],
                            ));
                        }
                    }
                }

                // Family 2: `P_0`-along-axis bubbles (`3 * (pc - 1)^2`).
                let dx_w = whitney_pair(mu[0][0], mu[0][1]);
                let dy_w = whitney_pair(mu[1][0], mu[1][1]);
                let dz_w = whitney_pair(mu[2][0], mu[2][1]);
                for j in 2..=pc {
                    let (vj, dj0, dj1) = sink.b1[j];
                    let lj = grad_s0_s1(vj, dj0, dj1, mu[1][0].1, mu[1][1].1);
                    for k in 2..=pc {
                        let (vk, dk0, dk1) = sink.b2[k];
                        let lk = grad_s0_s1(vk, dk0, dk1, mu[2][0].1, mu[2][1].1);
                        sink.push(scale_vec_curl(product_grad(lj, lk), dx_w));
                    }
                }
                for i in 2..=pc {
                    let (vi, di0, di1) = sink.b0[i];
                    let li = grad_s0_s1(vi, di0, di1, mu[0][0].1, mu[0][1].1);
                    for k in 2..=pc {
                        let (vk, dk0, dk1) = sink.b2[k];
                        let lk = grad_s0_s1(vk, dk0, dk1, mu[2][0].1, mu[2][1].1);
                        sink.push(scale_vec_curl(product_grad(li, lk), dy_w));
                    }
                }
                for i in 2..=pc {
                    let (vi, di0, di1) = sink.b0[i];
                    let li = grad_s0_s1(vi, di0, di1, mu[0][0].1, mu[0][1].1);
                    for j in 2..=pc {
                        let (vj, dj0, dj1) = sink.b1[j];
                        let lj = grad_s0_s1(vj, dj0, dj1, mu[1][0].1, mu[1][1].1);
                        sink.push(scale_vec_curl(product_grad(li, lj), dz_w));
                    }
                }
            }
        }
    }

    debug_assert_eq!(sink.idx, counts.total);
}

/// Evaluates all oriented hierarchical `H(curl)` basis functions and reference curls on `ct`
/// at reference point `xi`, returning a newly allocated [`HpCurlEval`].
pub fn eval_hcurl(
    ct: CellType,
    ord: &CellOrders,
    orient: &CellOrientation,
    xi: [f64; 3],
) -> HpCurlEval {
    let n = hcurl_entity_counts(ct, ord).total;
    let mut val = vec![[0.0; 3]; n];
    let mut curl = vec![[0.0; 3]; n];
    eval_hcurl_into(ct, ord, orient, xi, &mut val, &mut curl);
    HpCurlEval { val, curl }
}

/// Returns exact sparse local discrete-gradient triplets `(hcurl_local_idx, h1_local_idx, coeff)`
/// satisfying `\hat{\nabla}\hat{\phi}_a(\xi) == \sum_{(b, a, c)} c\,\hat{\mathbf{w}}_b(\xi)`
/// and `\hat{\nabla}\times\sum_{(b, a, c)} c\,\hat{\mathbf{w}}_b(\xi) == 0` identically across
/// the entire reference cell for every `a in 0..h1_entity_counts(ct, ord).total`.
///
/// Every entry has coefficient strictly in `{-1.0, +1.0}`:
/// - Vertex `H¹` DOFs map via the signed vertex-to-edge incidence matrix into Whitney edge DOFs.
/// - Higher-order edge, tri-face, quad-face, and cell-interior `H¹` DOFs map identically (`+1.0`)
///   to the leading gradient block of the corresponding `H(curl)` entity.
pub fn local_gradient_triplets(
    ct: CellType,
    ord: &CellOrders,
    orient: &CellOrientation,
) -> Vec<(usize, usize, f64)> {
    let h1c = h1_entity_counts(ct, ord);
    let hcc = hcurl_entity_counts(ct, ord);
    let edges = cell_local_edges(ct);
    let mut out = Vec::with_capacity(2 * edges.len() + (h1c.total - h1c.n_vertices));

    // 1. Vertices -> lowest-order Whitney edge DOFs (signed by `orient.edge_signs`).
    let mut hc_edge_base = 0usize;
    for (e, &(la, lb)) in edges.iter().enumerate() {
        let s = if orient.edge_signs[e] >= 0 { 1.0 } else { -1.0 };
        out.push((hc_edge_base, la, -s));
        out.push((hc_edge_base, lb, s));
        hc_edge_base += hcc.edge_counts[e];
    }

    // 2. Higher-order edge bubbles -> edge gradient DOFs `1..pe`.
    let mut h1_edge_base = h1c.n_vertices;
    hc_edge_base = 0;
    for e in 0..edges.len() {
        for k in 0..h1c.edge_counts[e] {
            out.push((hc_edge_base + 1 + k, h1_edge_base + k, 1.0));
        }
        h1_edge_base += h1c.edge_counts[e];
        hc_edge_base += hcc.edge_counts[e];
    }

    // 3. Tri faces -> leading tri-face gradient block.
    let mut h1_tf_base = h1c.n_vertices + h1c.n_edge_dofs;
    let mut hc_tf_base = hcc.n_edge_dofs;
    for f in 0..h1c.tri_face_counts.len() {
        for k in 0..h1c.tri_face_counts[f] {
            out.push((hc_tf_base + k, h1_tf_base + k, 1.0));
        }
        h1_tf_base += h1c.tri_face_counts[f];
        hc_tf_base += hcc.tri_face_counts[f];
    }

    // 4. Quad faces -> leading quad-face gradient block.
    let mut h1_qf_base = h1c.n_vertices + h1c.n_edge_dofs + h1c.n_tri_face_dofs;
    let mut hc_qf_base = hcc.n_edge_dofs + hcc.n_tri_face_dofs;
    for f in 0..h1c.quad_face_counts.len() {
        for k in 0..h1c.quad_face_counts[f] {
            out.push((hc_qf_base + k, h1_qf_base + k, 1.0));
        }
        h1_qf_base += h1c.quad_face_counts[f];
        hc_qf_base += hcc.quad_face_counts[f];
    }

    // 5. Cell interior -> leading cell-interior gradient block.
    let h1_cell_base = h1c.total - h1c.n_cell_dofs;
    let hc_cell_base = hcc.total - hcc.n_cell_dofs;
    for k in 0..h1c.n_cell_dofs {
        out.push((hc_cell_base + k, h1_cell_base + k, 1.0));
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fem_mixed::cell_corner_ref_coords;
    use crate::hp::h1::{eval_h1, eval_h1_into};
    use crate::hp::quad::hp_quad_rule;
    use crate::mesh::mixed::{
        cell_local_quad_faces, cell_local_tri_faces, d3_apply, d3_perm_for_keys, d4_apply,
        d4_dihedral_for_keys,
    };

    const ALL_CTS: [CellType; 5] = [
        CellType::Tri,
        CellType::Quad,
        CellType::Tet,
        CellType::Prism,
        CellType::Hex,
    ];

    fn non_trivial_orient() -> CellOrientation {
        CellOrientation {
            edge_signs: [1, -1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1],
            tri_perms: [3, 5, 2, 4],
            quad_dihedrals: [5, 3, 7, 1, 6, 2],
        }
    }

    fn interior_pts(ct: CellType) -> [[f64; 3]; 3] {
        match ct {
            CellType::Tri => [[0.27, 0.34, 0.0], [0.13, 0.62, 0.0], [0.58, 0.19, 0.0]],
            CellType::Quad => [[0.19, -0.37, 0.0], [-0.63, 0.44, 0.0], [0.52, 0.28, 0.0]],
            CellType::Tet => [[0.18, 0.23, 0.29], [0.41, 0.12, 0.22], [0.15, 0.51, 0.17]],
            CellType::Prism => [[0.21, 0.31, -0.27], [0.49, 0.17, 0.53], [0.14, 0.61, 0.08]],
            CellType::Hex => [
                [0.17, -0.33, 0.41],
                [-0.58, 0.29, -0.46],
                [0.64, 0.11, -0.19],
            ],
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

    fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }

    fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    fn norm3(a: [f64; 3]) -> f64 {
        dot3(a, a).sqrt()
    }

    fn hc_range_edge(ct: CellType, ord: &CellOrders, e: usize) -> (usize, usize) {
        let c = hcurl_entity_counts(ct, ord);
        let mut start = 0;
        for i in 0..e {
            start += c.edge_counts[i];
        }
        (start, start + c.edge_counts[e])
    }

    fn hc_range_tri_face(ct: CellType, ord: &CellOrders, f: usize) -> (usize, usize) {
        let c = hcurl_entity_counts(ct, ord);
        let mut start = c.n_edge_dofs;
        for i in 0..f {
            start += c.tri_face_counts[i];
        }
        (start, start + c.tri_face_counts[f])
    }

    fn hc_range_quad_face(ct: CellType, ord: &CellOrders, f: usize) -> (usize, usize) {
        let c = hcurl_entity_counts(ct, ord);
        let mut start = c.n_edge_dofs + c.n_tri_face_dofs;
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

    fn check_exact_sequence_at_points(ct: CellType, ord: &CellOrders, orient: &CellOrientation) {
        let h1c = h1_entity_counts(ct, ord);
        let hcc = hcurl_entity_counts(ct, ord);
        let triplets = local_gradient_triplets(ct, ord, orient);
        for &(b, a, _) in &triplets {
            assert!(b < hcc.total && a < h1c.total);
        }
        for &xi in &interior_pts(ct) {
            let h1 = eval_h1(ct, ord, orient, xi);
            let hc = eval_hcurl(ct, ord, orient, xi);
            let mut recon_val = vec![[0.0; 3]; h1c.total];
            let mut recon_curl = vec![[0.0; 3]; h1c.total];
            for &(b, a, c) in &triplets {
                for d in 0..3 {
                    recon_val[a][d] += c * hc.val[b][d];
                    recon_curl[a][d] += c * hc.curl[b][d];
                }
            }
            for a in 0..h1c.total {
                let err_g = norm3(sub3(h1.grad[a], recon_val[a]));
                let sc = 1.0 + norm3(h1.grad[a]);
                assert!(
                    err_g < 1e-12 * sc,
                    "{ct:?} ord={ord:?} dof={a} at {xi:?}: grad mismatch {err_g} (grad={:?}, recon={:?})",
                    h1.grad[a],
                    recon_val[a]
                );
                let err_c = norm3(recon_curl[a]);
                assert!(
                    err_c < 1e-12 * sc,
                    "{ct:?} ord={ord:?} dof={a} at {xi:?}: curl(G*phi) = {err_c}"
                );
            }
        }
    }

    #[test]
    fn hcurl_counts_match_all_shapes_and_orders() {
        let expected_tet = [(1u8, 6usize), (2, 20), (3, 45), (4, 84), (6, 216), (8, 440)];
        for (p, n) in expected_tet {
            assert_eq!(
                hcurl_entity_counts(CellType::Tet, &CellOrders::uniform(p)).total,
                n
            );
        }
        assert_eq!(
            hcurl_entity_counts(CellType::Prism, &CellOrders::uniform(1)).total,
            9
        );
        assert_eq!(
            hcurl_entity_counts(CellType::Prism, &CellOrders::uniform(2)).total,
            36
        );
        assert_eq!(
            hcurl_entity_counts(CellType::Hex, &CellOrders::uniform(1)).total,
            12
        );
        assert_eq!(
            hcurl_entity_counts(CellType::Hex, &CellOrders::uniform(2)).total,
            54
        );
        for p in [1u8, 2, 3, 4, 6, 8] {
            let pu = p as usize;
            let ord = CellOrders::uniform(p);
            assert_eq!(
                hcurl_entity_counts(CellType::Tri, &ord).total,
                pu * (pu + 2)
            );
            assert_eq!(
                hcurl_entity_counts(CellType::Quad, &ord).total,
                2 * pu * (pu + 1)
            );
            assert_eq!(
                hcurl_entity_counts(CellType::Tet, &ord).total,
                pu * (pu + 2) * (pu + 3) / 2
            );
            assert_eq!(
                hcurl_entity_counts(CellType::Prism, &ord).total,
                3 * pu * (pu + 1) * (pu + 2) / 2
            );
            assert_eq!(
                hcurl_entity_counts(CellType::Hex, &ord).total,
                3 * pu * (pu + 1) * (pu + 1)
            );
        }
    }

    #[test]
    fn hcurl_fd_curls_all_shapes_and_orders() {
        let h = 1e-6;
        let orient = non_trivial_orient();
        for ct in ALL_CTS {
            let is_2d = matches!(ct, CellType::Tri | CellType::Quad);
            let xi = interior_pts(ct)[0];
            for p in [1u8, 2, 3, 4, 6, 8] {
                let ord = CellOrders::uniform(p);
                let ev = eval_hcurl(ct, &ord, &orient, xi);
                let n = hcurl_entity_counts(ct, &ord).total;
                assert_eq!(ev.val.len(), n);
                assert_eq!(ev.curl.len(), n);

                let ep_x = eval_hcurl(ct, &ord, &orient, [xi[0] + h, xi[1], xi[2]]);
                let em_x = eval_hcurl(ct, &ord, &orient, [xi[0] - h, xi[1], xi[2]]);
                let ep_y = eval_hcurl(ct, &ord, &orient, [xi[0], xi[1] + h, xi[2]]);
                let em_y = eval_hcurl(ct, &ord, &orient, [xi[0], xi[1] - h, xi[2]]);
                let (ep_z, em_z) = if is_2d {
                    (None, None)
                } else {
                    (
                        Some(eval_hcurl(ct, &ord, &orient, [xi[0], xi[1], xi[2] + h])),
                        Some(eval_hcurl(ct, &ord, &orient, [xi[0], xi[1], xi[2] - h])),
                    )
                };

                for a in 0..n {
                    let dw_dx = [
                        (ep_x.val[a][0] - em_x.val[a][0]) / (2.0 * h),
                        (ep_x.val[a][1] - em_x.val[a][1]) / (2.0 * h),
                        (ep_x.val[a][2] - em_x.val[a][2]) / (2.0 * h),
                    ];
                    let dw_dy = [
                        (ep_y.val[a][0] - em_y.val[a][0]) / (2.0 * h),
                        (ep_y.val[a][1] - em_y.val[a][1]) / (2.0 * h),
                        (ep_y.val[a][2] - em_y.val[a][2]) / (2.0 * h),
                    ];
                    let fd_curl = if is_2d {
                        assert_eq!(ev.val[a][2], 0.0);
                        assert_eq!(ev.curl[a][0], 0.0);
                        assert_eq!(ev.curl[a][1], 0.0);
                        [0.0, 0.0, dw_dx[1] - dw_dy[0]]
                    } else {
                        let pz = ep_z.as_ref().unwrap();
                        let mz = em_z.as_ref().unwrap();
                        let dw_dz = [
                            (pz.val[a][0] - mz.val[a][0]) / (2.0 * h),
                            (pz.val[a][1] - mz.val[a][1]) / (2.0 * h),
                            (pz.val[a][2] - mz.val[a][2]) / (2.0 * h),
                        ];
                        [
                            dw_dy[2] - dw_dz[1],
                            dw_dz[0] - dw_dx[2],
                            dw_dx[1] - dw_dy[0],
                        ]
                    };
                    let sc = 1.0 + norm3(ev.curl[a]);
                    let err = norm3(sub3(ev.curl[a], fd_curl));
                    assert!(
                        err < 1e-7 * sc,
                        "{ct:?} p={p} dof={a}: analytic={:?} fd={fd_curl:?} err={err}",
                        ev.curl[a]
                    );
                }
            }
        }
    }

    #[test]
    fn hcurl_exact_sequence_all_shapes_uniform_and_variable_orders() {
        let orients = [
            CellOrientation::identity(),
            non_trivial_orient(),
            CellOrientation {
                edge_signs: [-1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1, -1],
                tri_perms: [1, 4, 0, 5],
                quad_dihedrals: [2, 7, 4, 0, 5, 3],
            },
        ];
        let var_orders = [
            CellOrders {
                edges: [2, 5, 3, 7, 1, 6, 4, 8, 2, 5, 3, 6],
                tri_faces: [3, 7, 4, 6],
                quad_faces: [2, 5, 8, 4, 3, 6],
                cell: 7,
            },
            CellOrders {
                edges: [8, 1, 6, 2, 5, 3, 7, 4, 1, 8, 2, 4],
                tri_faces: [2, 8, 5, 1],
                quad_faces: [7, 1, 4, 8, 2, 5],
                cell: 3,
            },
        ];
        for ct in ALL_CTS {
            for orient in &orients {
                for p in [1u8, 2, 3, 4, 6, 8] {
                    check_exact_sequence_at_points(ct, &CellOrders::uniform(p), orient);
                }
                for ord in &var_orders {
                    check_exact_sequence_at_points(ct, ord, orient);
                }
            }
        }
    }

    #[test]
    fn hcurl_edge_tangential_conformity_both_signs_and_cross_shape() {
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
            let ca = cell_corner_ref_coords(ct_a);
            let cb = cell_corner_ref_coords(ct_b);
            let ta = sub3(ca[va.1], ca[va.0]);

            for p in [1u8, 2, 3, 4, 6, 8] {
                let ord = CellOrders::uniform(p);
                for flip in [false, true] {
                    let mut orient_a = CellOrientation::identity();
                    let mut orient_b = CellOrientation::identity();
                    orient_a.edge_signs[ea] = 1;
                    orient_b.edge_signs[eb] = if flip { -1 } else { 1 };
                    let tb = if flip {
                        sub3(cb[vb.0], cb[vb.1])
                    } else {
                        sub3(cb[vb.1], cb[vb.0])
                    };

                    let (sa, ea_end) = hc_range_edge(ct_a, &ord, ea);
                    let (sb, eb_end) = hc_range_edge(ct_b, &ord, eb);
                    assert_eq!(ea_end - sa, eb_end - sb);

                    for &t in &[0.0, 0.13, 0.37, 0.5, 0.79, 1.0] {
                        let pa = interp_corners(ct_a, &[va.0, va.1], &[1.0 - t, t]);
                        let pb = if flip {
                            interp_corners(ct_b, &[vb.0, vb.1], &[t, 1.0 - t])
                        } else {
                            interp_corners(ct_b, &[vb.0, vb.1], &[1.0 - t, t])
                        };
                        let eva = eval_hcurl(ct_a, &ord, &orient_a, pa);
                        let evb = eval_hcurl(ct_b, &ord, &orient_b, pb);

                        for k in 0..(ea_end - sa) {
                            let tr_a = dot3(eva.val[sa + k], ta);
                            let tr_b = dot3(evb.val[sb + k], tb);
                            assert!(
                                (tr_a - tr_b).abs() < 1e-13,
                                "edge {ct_a:?}({ea})-{ct_b:?}({eb}) p={p} flip={flip} t={t} k={k}: {tr_a} vs {tr_b}"
                            );
                        }

                        // All non-owned edges, faces, and cell DOFs vanish tangentially on this edge.
                        let hc = hcurl_entity_counts(ct_a, &ord);
                        for d in 0..hc.total {
                            if d >= sa && d < ea_end {
                                continue;
                            }
                            assert!(
                                dot3(eva.val[d], ta).abs() < 1e-13,
                                "non-owned dof {d} leaked onto edge {ea} of {ct_a:?} p={p}: {}",
                                dot3(eva.val[d], ta)
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn hcurl_tri_face_tangential_conformity_all_6_d3_permutations() {
        let bary_samples = [
            [0.21, 0.33, 0.46],
            [0.64, 0.19, 0.17],
            [0.12, 0.71, 0.17],
            [0.0, 0.35, 0.65],
            [0.5, 0.5, 0.0],
        ];
        let pairs = [
            (CellType::Tet, 0usize, CellType::Tet, 3usize),
            (CellType::Tet, 1, CellType::Prism, 0),
            (CellType::Tet, 2, CellType::Prism, 1),
        ];

        for (ct_a, fa, ct_b, fb) in pairs {
            let lfa = cell_local_tri_faces(ct_a)[fa];
            let lfb = cell_local_tri_faces(ct_b)[fb];
            let ca_pts = cell_corner_ref_coords(ct_a);
            let cb_pts = cell_corner_ref_coords(ct_b);
            let ta1 = sub3(ca_pts[lfa[1]], ca_pts[lfa[0]]);
            let ta2 = sub3(ca_pts[lfa[2]], ca_pts[lfa[0]]);

            for perm_rel in 0u8..6 {
                let keys_a = [0u32, 1, 2];
                let keys_b = d3_apply(perm_rel, keys_a);

                let mut orient_a = CellOrientation::identity();
                let mut orient_b = CellOrientation::identity();
                orient_a.tri_perms[fa] = d3_perm_for_keys(keys_a);
                orient_b.tri_perms[fb] = d3_perm_for_keys(keys_b);

                // Matching global vertices on B for A's local vertices 0, 1, 2.
                let b_idx_of = |ai: usize| keys_b.iter().position(|&k| k == keys_a[ai]).unwrap();
                let tb1 = sub3(cb_pts[lfb[b_idx_of(1)]], cb_pts[lfb[b_idx_of(0)]]);
                let tb2 = sub3(cb_pts[lfb[b_idx_of(2)]], cb_pts[lfb[b_idx_of(0)]]);

                let mut edge_pairs = Vec::new();
                for &(i, j) in &[(0usize, 1usize), (0, 2), (1, 2)] {
                    let (ea, sa_sign) = find_local_edge(ct_a, lfa[i], lfa[j]);
                    let k0 = keys_a[i];
                    let k1 = keys_a[j];
                    orient_a.edge_signs[ea] = if (k0 < k1) == (sa_sign > 0) { 1 } else { -1 };

                    let bi = b_idx_of(i);
                    let bj = b_idx_of(j);
                    let (eb, sb_sign) = find_local_edge(ct_b, lfb[bi], lfb[bj]);
                    orient_b.edge_signs[eb] = if (k0 < k1) == (sb_sign > 0) { 1 } else { -1 };
                    edge_pairs.push((ea, eb));
                }

                for p in [1u8, 2, 3, 4, 6, 8] {
                    let ord = CellOrders::uniform(p);
                    let (f_sa, f_ea) = hc_range_tri_face(ct_a, &ord, fa);
                    let (f_sb, f_eb) = hc_range_tri_face(ct_b, &ord, fb);
                    assert_eq!(f_ea - f_sa, f_eb - f_sb);

                    for &w in &bary_samples {
                        let wb = d3_apply(perm_rel, w);
                        let pa = interp_corners(ct_a, &lfa, &w);
                        let pb = interp_corners(ct_b, &lfb, &wb);
                        let eva = eval_hcurl(ct_a, &ord, &orient_a, pa);
                        let evb = eval_hcurl(ct_b, &ord, &orient_b, pb);

                        for k in 0..(f_ea - f_sa) {
                            let a1 = dot3(eva.val[f_sa + k], ta1);
                            let b1 = dot3(evb.val[f_sb + k], tb1);
                            let a2 = dot3(eva.val[f_sa + k], ta2);
                            let b2 = dot3(evb.val[f_sb + k], tb2);
                            assert!(
                                (a1 - b1).abs() < 1e-13 && (a2 - b2).abs() < 1e-13,
                                "tri face {ct_a:?}({fa})-{ct_b:?}({fb}) perm={perm_rel} p={p} k={k}: ({a1},{a2}) vs ({b1},{b2})"
                            );
                        }
                        for &(ea, eb) in &edge_pairs {
                            let (esa, eea) = hc_range_edge(ct_a, &ord, ea);
                            let (esb, eeb) = hc_range_edge(ct_b, &ord, eb);
                            assert_eq!(eea - esa, eeb - esb);
                            for k in 0..(eea - esa) {
                                let a1 = dot3(eva.val[esa + k], ta1);
                                let b1 = dot3(evb.val[esb + k], tb1);
                                let a2 = dot3(eva.val[esa + k], ta2);
                                let b2 = dot3(evb.val[esb + k], tb2);
                                assert!(
                                    (a1 - b1).abs() < 1e-13 && (a2 - b2).abs() < 1e-13,
                                    "tri shared edge perm={perm_rel} p={p} k={k}: ({a1},{a2}) vs ({b1},{b2})"
                                );
                            }
                        }

                        // Non-owned faces and cell bubbles must vanish tangentially on this face.
                        let check_zero = |ct: CellType, ev: &HpCurlEval, owned_f: usize, t1, t2| {
                            let c = hcurl_entity_counts(ct, &ord);
                            for f_o in 0..cell_local_tri_faces(ct).len() {
                                if f_o == owned_f {
                                    continue;
                                }
                                let (s, e) = hc_range_tri_face(ct, &ord, f_o);
                                for d in s..e {
                                    assert!(dot3(ev.val[d], t1).abs() < 1e-13);
                                    assert!(dot3(ev.val[d], t2).abs() < 1e-13);
                                }
                            }
                            for f_q in 0..cell_local_quad_faces(ct).len() {
                                let (s, e) = hc_range_quad_face(ct, &ord, f_q);
                                for d in s..e {
                                    assert!(dot3(ev.val[d], t1).abs() < 1e-13);
                                    assert!(dot3(ev.val[d], t2).abs() < 1e-13);
                                }
                            }
                            for d in (c.total - c.n_cell_dofs)..c.total {
                                assert!(dot3(ev.val[d], t1).abs() < 1e-13);
                                assert!(dot3(ev.val[d], t2).abs() < 1e-13);
                            }
                        };
                        check_zero(ct_a, &eva, fa, ta1, ta2);
                        check_zero(ct_b, &evb, fb, tb1, tb2);
                    }
                }
            }
        }
    }

    #[test]
    fn hcurl_quad_face_tangential_conformity_all_8_d4_dihedrals() {
        let uv_samples = [
            (0.17, 0.29),
            (0.63, 0.41),
            (0.22, 0.84),
            (0.0, 0.37),
            (0.5, 1.0),
        ];
        let pairs = [
            (CellType::Hex, 0usize, CellType::Hex, 5usize),
            (CellType::Prism, 0, CellType::Hex, 2),
            (CellType::Prism, 2, CellType::Hex, 4),
        ];

        for (ct_a, fa, ct_b, fb) in pairs {
            let lfa = cell_local_quad_faces(ct_a)[fa];
            let lfb = cell_local_quad_faces(ct_b)[fb];
            let ca_pts = cell_corner_ref_coords(ct_a);
            let cb_pts = cell_corner_ref_coords(ct_b);
            let ta1 = sub3(ca_pts[lfa[1]], ca_pts[lfa[0]]);
            let ta2 = sub3(ca_pts[lfa[3]], ca_pts[lfa[0]]);

            for d_rel in 0u8..8 {
                let keys_a = [10u32, 20, 30, 40];
                let keys_b = d4_apply(d_rel, keys_a);

                let mut orient_a = CellOrientation::identity();
                let mut orient_b = CellOrientation::identity();
                orient_a.quad_dihedrals[fa] = d4_dihedral_for_keys(keys_a);
                orient_b.quad_dihedrals[fb] = d4_dihedral_for_keys(keys_b);

                let b_idx_of = |ai: usize| keys_b.iter().position(|&k| k == keys_a[ai]).unwrap();
                let tb1 = sub3(cb_pts[lfb[b_idx_of(1)]], cb_pts[lfb[b_idx_of(0)]]);
                let tb2 = sub3(cb_pts[lfb[b_idx_of(3)]], cb_pts[lfb[b_idx_of(0)]]);

                let mut edge_pairs = Vec::new();
                for i in 0..4 {
                    let j = (i + 1) % 4;
                    let k0 = keys_a[i];
                    let k1 = keys_a[j];
                    let (ea, sa_sign) = find_local_edge(ct_a, lfa[i], lfa[j]);
                    orient_a.edge_signs[ea] = if (k0 < k1) == (sa_sign > 0) { 1 } else { -1 };

                    let bi = b_idx_of(i);
                    let bj = b_idx_of(j);
                    let (eb, sb_sign) = find_local_edge(ct_b, lfb[bi], lfb[bj]);
                    orient_b.edge_signs[eb] = if (k0 < k1) == (sb_sign > 0) { 1 } else { -1 };
                    edge_pairs.push((ea, eb));
                }

                for p in [1u8, 2, 3, 4, 6, 8] {
                    let ord = CellOrders::uniform(p);
                    let (f_sa, f_ea) = hc_range_quad_face(ct_a, &ord, fa);
                    let (f_sb, f_eb) = hc_range_quad_face(ct_b, &ord, fb);
                    assert_eq!(f_ea - f_sa, f_eb - f_sb);

                    for &(u, v) in &uv_samples {
                        let wa = [(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v];
                        let wb = d4_apply(d_rel, wa);
                        let pa = interp_corners(ct_a, &lfa, &wa);
                        let pb = interp_corners(ct_b, &lfb, &wb);
                        let eva = eval_hcurl(ct_a, &ord, &orient_a, pa);
                        let evb = eval_hcurl(ct_b, &ord, &orient_b, pb);

                        for k in 0..(f_ea - f_sa) {
                            let a1 = dot3(eva.val[f_sa + k], ta1);
                            let b1 = dot3(evb.val[f_sb + k], tb1);
                            let a2 = dot3(eva.val[f_sa + k], ta2);
                            let b2 = dot3(evb.val[f_sb + k], tb2);
                            assert!(
                                (a1 - b1).abs() < 1e-13 && (a2 - b2).abs() < 1e-13,
                                "quad face {ct_a:?}({fa})-{ct_b:?}({fb}) d={d_rel} p={p} k={k}: ({a1},{a2}) vs ({b1},{b2})"
                            );
                        }
                        for &(ea, eb) in &edge_pairs {
                            let (esa, eea) = hc_range_edge(ct_a, &ord, ea);
                            let (esb, eeb) = hc_range_edge(ct_b, &ord, eb);
                            assert_eq!(eea - esa, eeb - esb);
                            for k in 0..(eea - esa) {
                                let a1 = dot3(eva.val[esa + k], ta1);
                                let b1 = dot3(evb.val[esb + k], tb1);
                                let a2 = dot3(eva.val[esa + k], ta2);
                                let b2 = dot3(evb.val[esb + k], tb2);
                                assert!(
                                    (a1 - b1).abs() < 1e-13 && (a2 - b2).abs() < 1e-13,
                                    "quad shared edge d={d_rel} p={p} k={k}: ({a1},{a2}) vs ({b1},{b2})"
                                );
                            }
                        }

                        // Non-owned quad/tri faces and cell bubbles must vanish tangentially on this face.
                        let check_zero = |ct: CellType, ev: &HpCurlEval, owned_f: usize, t1, t2| {
                            let c = hcurl_entity_counts(ct, &ord);
                            for f_o in 0..cell_local_quad_faces(ct).len() {
                                if f_o == owned_f {
                                    continue;
                                }
                                let (s, e) = hc_range_quad_face(ct, &ord, f_o);
                                for d in s..e {
                                    assert!(dot3(ev.val[d], t1).abs() < 1e-13);
                                    assert!(dot3(ev.val[d], t2).abs() < 1e-13);
                                }
                            }
                            for f_t in 0..cell_local_tri_faces(ct).len() {
                                let (s, e) = hc_range_tri_face(ct, &ord, f_t);
                                for d in s..e {
                                    assert!(dot3(ev.val[d], t1).abs() < 1e-13);
                                    assert!(dot3(ev.val[d], t2).abs() < 1e-13);
                                }
                            }
                            for d in (c.total - c.n_cell_dofs)..c.total {
                                assert!(dot3(ev.val[d], t1).abs() < 1e-13);
                                assert!(dot3(ev.val[d], t2).abs() < 1e-13);
                            }
                        };
                        check_zero(ct_a, &eva, fa, ta1, ta2);
                        check_zero(ct_b, &evb, fb, tb1, tb2);
                    }
                }
            }
        }
    }

    fn verify_spd_and_exact_sequence(ct: CellType, p: u8, orient: &CellOrientation) {
        let ord = CellOrders::uniform(p);
        let nh1 = h1_entity_counts(ct, &ord).total;
        let nhc = hcurl_entity_counts(ct, &ord).total;
        let rule = hp_quad_rule(ct, 2 * p as usize);

        let mut m = vec![0.0_f64; nhc * nhc];
        let mut s = vec![0.0_f64; nhc * nhc];
        let mut k_h1 = vec![0.0_f64; nh1 * nh1];

        let mut w_val = vec![[0.0; 3]; nhc];
        let mut w_curl = vec![[0.0; 3]; nhc];
        let mut h_val = vec![0.0_f64; nh1];
        let mut h_grad = vec![[0.0; 3]; nh1];

        for (pt, &wq) in rule.pts.iter().zip(&rule.w) {
            eval_hcurl_into(ct, &ord, orient, *pt, &mut w_val, &mut w_curl);
            eval_h1_into(ct, &ord, orient, *pt, &mut h_val, &mut h_grad);
            for i in 0..nhc {
                let wi = w_val[i];
                let ci = w_curl[i];
                let mi = &mut m[i * nhc..i * nhc + nhc];
                let si = &mut s[i * nhc..i * nhc + nhc];
                for j in i..nhc {
                    mi[j] += wq * dot3(wi, w_val[j]);
                    si[j] += wq * dot3(ci, w_curl[j]);
                }
            }
            for i in 0..nh1 {
                let gi = h_grad[i];
                let ki = &mut k_h1[i * nh1..i * nh1 + nh1];
                for j in i..nh1 {
                    ki[j] += wq * dot3(gi, h_grad[j]);
                }
            }
        }
        for i in 0..nhc {
            for j in 0..i {
                m[i * nhc + j] = m[j * nhc + i];
                s[i * nhc + j] = s[j * nhc + i];
            }
        }
        for i in 0..nh1 {
            for j in 0..i {
                k_h1[i * nh1 + j] = k_h1[j * nh1 + i];
            }
        }

        // Check strict SPD of the diagonally-scaled H(curl) mass matrix.
        let d_inv: Vec<f64> = (0..nhc).map(|i| 1.0 / m[i * nhc + i].sqrt()).collect();
        let m_scaled = faer::Mat::from_fn(nhc, nhc, |i, j| m[i * nhc + j] * d_inv[i] * d_inv[j]);
        let m_evs = m_scaled
            .self_adjoint_eigenvalues(faer::Side::Lower)
            .expect("mass EVD converged");
        let lmin = m_evs[0];
        let lmax = m_evs[nhc - 1];
        let cond = lmax / lmin;
        if p == 8 {
            println!(
                "H(curl) order 8 mass {ct:?} ({nhc}x{nhc}): lmin={lmin:.3e}, lmax={lmax:.3e}, diag-scaled cond={cond:.3e}"
            );
        }
        assert!(
            lmin > 0.0 && cond.is_finite(),
            "{ct:?} p={p} mass matrix not SPD: lmin={lmin:.3e}, lmax={lmax:.3e}, cond={cond:.3e}"
        );

        // Verify exact discrete identities: S * G == 0 and G^T M G == K_H1.
        let g_triplets = local_gradient_triplets(ct, &ord, orient);
        let mut g_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); nh1];
        for &(b, a, c) in &g_triplets {
            g_cols[a].push((b, c));
        }

        let mut max_sg = 0.0_f64;
        let s_scale = s.iter().fold(1.0_f64, |acc, &v| acc.max(v.abs()));
        for a in 0..nh1 {
            for r in 0..nhc {
                let mut acc = 0.0;
                for &(b, c) in &g_cols[a] {
                    acc += s[r * nhc + b] * c;
                }
                max_sg = max_sg.max(acc.abs());
            }
        }
        assert!(
            max_sg < 1e-11 * s_scale,
            "{ct:?} p={p}: ||S * G||_max = {max_sg:.3e} (scale={s_scale:.3e})"
        );

        let mut max_gmg = 0.0_f64;
        let k_scale = k_h1.iter().fold(1.0_f64, |acc, &v| acc.max(v.abs()));
        for a in 0..nh1 {
            for b in 0..nh1 {
                let mut acc = 0.0;
                for &(i, ci) in &g_cols[a] {
                    for &(j, cj) in &g_cols[b] {
                        acc += ci * m[i * nhc + j] * cj;
                    }
                }
                max_gmg = max_gmg.max((acc - k_h1[a * nh1 + b]).abs());
            }
        }
        assert!(
            max_gmg < 1e-11 * k_scale,
            "{ct:?} p={p}: ||G^T M G - K_H1||_max = {max_gmg:.3e} (scale={k_scale:.3e})"
        );

        // Generalized eigenvalue spectrum of (S, M): exact nullspace dim == rank(G) == nh1 - 1,
        // and exact positive curl-eigenmode count == nhc - (nh1 - 1).
        let check_gen_evd = match (ct, p) {
            (CellType::Hex, p) => p <= 6,
            _ => true,
        };
        if check_gen_evd {
            // Compute symmetric M^{-1/2} S M^{-1/2} via Cholesky L (M_s = L L^T).
            let llt = m_scaled
                .llt(faer::Side::Lower)
                .expect("M_scaled Cholesky SPD");
            let mut l_inv = faer::Mat::<f64>::identity(nhc, nhc);
            faer::linalg::triangular_solve::solve_lower_triangular_in_place(
                llt.L(),
                l_inv.as_mut(),
                faer::Par::Seq,
            );
            let s_scaled =
                faer::Mat::from_fn(nhc, nhc, |i, j| s[i * nhc + j] * d_inv[i] * d_inv[j]);
            let a_sym = &l_inv * &s_scaled * l_inv.transpose();
            let evs = a_sym
                .self_adjoint_eigenvalues(faer::Side::Lower)
                .expect("generalized EVD converged");
            let expected_null = nh1 - 1;
            let s_max = evs[nhc - 1].max(1.0);
            let tol = 1e-9 * s_max;
            let n_null = evs.iter().filter(|&&v| v.abs() <= tol).count();
            let n_pos = evs.iter().filter(|&&v| v > tol).count();
            if p == 8 || (ct == CellType::Hex && p == 6) {
                println!(
                    "H(curl) (S,M) {ct:?} p={p} ({nhc}x{nhc}): null={n_null} (exp {expected_null}), pos={n_pos}, max_null={:.3e}, min_pos={:.3e}",
                    evs[expected_null - 1].abs(),
                    evs[expected_null]
                );
            }
            assert_eq!(
                n_null, expected_null,
                "{ct:?} p={p}: nullspace dim {n_null} != {expected_null} (evs around cut: {:.3e}, {:.3e})",
                evs[expected_null - 1],
                evs[expected_null]
            );
            assert_eq!(n_pos, nhc - expected_null);
        }
    }

    #[test]
    fn hcurl_mass_spd_and_curl_nullspace_all_shapes_through_order_8() {
        let orient = non_trivial_orient();
        for ct in ALL_CTS {
            for p in 1u8..=8 {
                verify_spd_and_exact_sequence(ct, p, &orient);
            }
        }
    }
}
