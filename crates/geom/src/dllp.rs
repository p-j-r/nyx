// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Dupont–Lazard–Lazard–Petitjean (DLLP) clean-room exact quadric-pencil intersection
//! for non-coaxial circular `{Cylinder3, Cone3, Sphere3}` pairs.

use crate::curve3::{
    solve_3x3, Circle3, CreaseGeom, Curve3, Ellipse3, Hyperbola3, Line3, Parabola3, QuadricBranch, QuadricCurve3,
};
use crate::error::{GeomError, GeomResult};
use crate::math::*;
use crate::ssi_tier1::{
    clip_cosine_intervals, in_bounds_pad, intersect_plane_cone_with_guard, intersect_plane_cylinder_with_guard,
    ortho_basis, resolve_finite_z_interval, SsiResult,
};
use crate::surface3::{Cone3, Cylinder3, Plane3, Sphere3, Surface3};
use std::f64::consts::PI;
use std::sync::Arc;

pub use crate::curve3::QuadricCurve3 as DllpBranch3;

/// Intersects circular quadric pairs (`Cylinder3 × Cylinder3`, `Cylinder3 × Cone3`,
/// `Cylinder3 × Sphere3`, `Cone3 × Cone3`) using exact quadric-pencil factorization
/// and algebraic tangency/grazing classification inside `bounds`.
pub fn intersect_quadrics(
    a: &Arc<dyn Surface3>,
    b: &Arc<dyn Surface3>,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<Option<SsiResult>> {
    if bounds.is_empty() {
        return Ok(Some(SsiResult::Disjoint));
    }
    let tol_eff = tol.abs().max(1e-15);
    let any_a = a.as_any();
    let any_b = b.as_any();

    if let (Some(c1), Some(c2)) = (any_a.downcast_ref::<Cylinder3>(), any_b.downcast_ref::<Cylinder3>()) {
        if !c1.is_circular() || !c2.is_circular() {
            return Ok(None);
        }
        return intersect_cyl_cyl(a, c1, b, c2, bounds, tol_eff).map(Some);
    }

    if let (Some(c), Some(s)) = (any_a.downcast_ref::<Cylinder3>(), any_b.downcast_ref::<Sphere3>()) {
        if !c.is_circular() {
            return Ok(None);
        }
        return intersect_cyl_sphere(a, c, b, s, bounds, tol_eff).map(Some);
    }
    if let (Some(s), Some(c)) = (any_a.downcast_ref::<Sphere3>(), any_b.downcast_ref::<Cylinder3>()) {
        if !c.is_circular() {
            return Ok(None);
        }
        return intersect_cyl_sphere(b, c, a, s, bounds, tol_eff).map(Some);
    }

    if let (Some(c), Some(k)) = (any_a.downcast_ref::<Cylinder3>(), any_b.downcast_ref::<Cone3>()) {
        if !c.is_circular() {
            return Ok(None);
        }
        return intersect_cone_cyl(b, k, a, c, bounds, tol_eff).map(Some);
    }
    if let (Some(k), Some(c)) = (any_a.downcast_ref::<Cone3>(), any_b.downcast_ref::<Cylinder3>()) {
        if !c.is_circular() {
            return Ok(None);
        }
        return intersect_cone_cyl(a, k, b, c, bounds, tol_eff).map(Some);
    }

    if let (Some(k1), Some(k2)) = (any_a.downcast_ref::<Cone3>(), any_b.downcast_ref::<Cone3>()) {
        return intersect_cone_cone(a, k1, b, k2, bounds, tol_eff).map(Some);
    }

    Ok(None)
}

// ============================================================================
// Normalized Frame & Symmetric 4x4 Homogeneous Quadric Pencil
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct NormFrame {
    origin: V3,
    scale: f64,
}

impl NormFrame {
    fn new(origin: V3, scale: f64) -> Self {
        Self { origin, scale: scale.max(1e-30) }
    }

    #[inline]
    fn to_norm(self, p: V3) -> V3 {
        mul3(sub3(p, self.origin), 1.0 / self.scale)
    }

    #[inline]
    fn to_world(self, q: V3) -> V3 {
        add3(self.origin, mul3(q, self.scale))
    }

    #[inline]
    fn to_world_dir(self, v: V3) -> V3 {
        mul3(v, self.scale)
    }
}

/// Symmetric 4x4 homogeneous quadric matrix `x^T A x + 2 b^T x + c = 0` in normalized coordinates.
#[derive(Clone, Copy, Debug)]
struct QuadMat4 {
    m: [[f64; 4]; 4],
}

impl QuadMat4 {
    fn from_abc(a: [[f64; 3]; 3], b: V3, c: f64) -> Self {
        Self {
            m: [
                [a[0][0], a[0][1], a[0][2], b[0]],
                [a[1][0], a[1][1], a[1][2], b[1]],
                [a[2][0], a[2][1], a[2][2], b[2]],
                [b[0], b[1], b[2], c],
            ],
        }
    }

    fn from_cylinder(p: V3, d: V3, r: f64) -> Self {
        let mut a = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] = (if i == j { 1.0 } else { 0.0 }) - d[i] * d[j];
            }
        }
        let q = mat3_mul_v3(a, p);
        Self::from_abc(a, mul3(q, -1.0), dot3(q, q) - r * r)
    }

    fn from_cone(apex: V3, d: V3, k: f64) -> Self {
        let kk = 1.0 + k * k;
        let mut a = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] = (if i == j { 1.0 } else { 0.0 }) - kk * d[i] * d[j];
            }
        }
        let av = mat3_mul_v3(a, apex);
        Self::from_abc(a, mul3(av, -1.0), dot3(apex, av))
    }

    fn from_sphere(center: V3, r: f64) -> Self {
        let a = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        Self::from_abc(a, mul3(center, -1.0), dot3(center, center) - r * r)
    }

    #[inline]
    fn mul_a(&self, v: V3) -> V3 {
        [
            self.m[0][0] * v[0] + self.m[0][1] * v[1] + self.m[0][2] * v[2],
            self.m[1][0] * v[0] + self.m[1][1] * v[1] + self.m[1][2] * v[2],
            self.m[2][0] * v[0] + self.m[2][1] * v[1] + self.m[2][2] * v[2],
        ]
    }

    #[inline]
    fn grad_half(&self, q: V3) -> V3 {
        [
            self.m[0][0] * q[0] + self.m[0][1] * q[1] + self.m[0][2] * q[2] + self.m[0][3],
            self.m[1][0] * q[0] + self.m[1][1] * q[1] + self.m[1][2] * q[2] + self.m[1][3],
            self.m[2][0] * q[0] + self.m[2][1] * q[1] + self.m[2][2] * q[2] + self.m[2][3],
        ]
    }

    #[inline]
    fn eval(&self, q: V3) -> f64 {
        let aq = self.mul_a(q);
        dot3(q, aq) + 2.0 * (self.m[0][3] * q[0] + self.m[1][3] * q[1] + self.m[2][3] * q[2]) + self.m[3][3]
    }

    fn max_abs(&self) -> f64 {
        let mut mx = 0.0_f64;
        for row in &self.m {
            for &v in row {
                mx = mx.max(v.abs());
            }
        }
        mx
    }

    fn normalized(&self) -> Self {
        let mx = self.max_abs();
        if mx <= 1e-300 {
            return *self;
        }
        let mut m = self.m;
        for row in &mut m {
            for v in row.iter_mut() {
                *v /= mx;
            }
        }
        Self { m }
    }

    fn linear_comb(lam: f64, q1: &Self, q2: &Self) -> Self {
        let mut m = [[0.0; 4]; 4];
        for (dst_row, (r1, r2)) in m.iter_mut().zip(q1.m.iter().zip(q2.m.iter())) {
            for (dst, (&v1, &v2)) in dst_row.iter_mut().zip(r1.iter().zip(r2.iter())) {
                *dst = lam * v1 + v2;
            }
        }
        Self { m }
    }

    fn det4(&self) -> f64 {
        let mut a = self.m;
        let mut det = 1.0_f64;
        for col in 0..4 {
            let mut piv_r = col;
            let mut piv_c = col;
            let mut best = 0.0_f64;
            for (r, row) in a.iter().enumerate().skip(col) {
                for (c, &val) in row.iter().enumerate().skip(col) {
                    let av = val.abs();
                    if av > best {
                        best = av;
                        piv_r = r;
                        piv_c = c;
                    }
                }
            }
            if !best.is_finite() || best <= 1e-300 {
                return 0.0;
            }
            if piv_r != col {
                a.swap(col, piv_r);
                det = -det;
            }
            if piv_c != col {
                for row in &mut a {
                    row.swap(col, piv_c);
                }
                det = -det;
            }
            let diag = a[col][col];
            det *= diag;
            let inv = 1.0 / diag;
            let pivot_row = a[col];
            for row in a.iter_mut().skip(col + 1) {
                let f = row[col] * inv;
                if f != 0.0 {
                    for (dst, &src) in row[col..4].iter_mut().zip(&pivot_row[col..4]) {
                        *dst -= f * src;
                    }
                }
            }
        }
        det
    }

    /// Cyclic Jacobi symmetric eigendecomposition returning eigenvalues sorted ascending and eigenvectors as columns.
    fn jacobi_eigen_4x4(&self) -> ([f64; 4], [[f64; 4]; 4]) {
        let mut a = self.m;
        let mut v = [[0.0; 4]; 4];
        for (i, row) in v.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        for _sweep in 0..16 {
            let mut off = 0.0_f64;
            for (p, row) in a.iter().enumerate() {
                for &val in &row[(p + 1)..] {
                    off += val.abs();
                }
            }
            if off <= 1e-16 {
                break;
            }
            for p in 0..4 {
                for q in (p + 1)..4 {
                    let apq = a[p][q];
                    if apq.abs() <= 1e-17 {
                        continue;
                    }
                    let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
                    let t = if tau >= 0.0 {
                        1.0 / (tau + (1.0 + tau * tau).sqrt())
                    } else {
                        -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                    };
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = t * c;
                    let app = a[p][p];
                    let aqq = a[q][q];
                    a[p][p] = app - t * apq;
                    a[q][q] = aqq + t * apq;
                    a[p][q] = 0.0;
                    a[q][p] = 0.0;
                    for r in 0..4 {
                        if r != p && r != q {
                            let arp = a[r][p];
                            let arq = a[r][q];
                            a[r][p] = c * arp - s * arq;
                            a[p][r] = a[r][p];
                            a[r][q] = s * arp + c * arq;
                            a[q][r] = a[r][q];
                        }
                        let vrp = v[r][p];
                        let vrq = v[r][q];
                        v[r][p] = c * vrp - s * vrq;
                        v[r][q] = s * vrp + c * vrq;
                    }
                }
            }
        }
        let mut order = [0usize, 1, 2, 3];
        order.sort_by(|&i, &j| a[i][i].total_cmp(&a[j][j]));
        let mut evals = [0.0; 4];
        let mut evecs = [[0.0; 4]; 4];
        for (new_c, &old_c) in order.iter().enumerate() {
            evals[new_c] = a[old_c][old_c];
            for r in 0..4 {
                evecs[r][new_c] = v[r][old_c];
            }
        }
        (evals, evecs)
    }
}

#[inline]
fn mat3_mul_v3(m: [[f64; 3]; 3], v: V3) -> V3 {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

#[derive(Clone, Debug)]
struct QuadCurvData {
    frame: NormFrame,
    q1: QuadMat4,
    q2: QuadMat4,
}

impl QuadCurvData {
    fn curvature(&self, p_world: V3, tangent: V3) -> Option<f64> {
        let q = self.frame.to_norm(p_world);
        let g1 = self.q1.grad_half(q);
        let g2 = self.q2.grad_half(q);
        let n1_len = norm3(g1);
        let n2_len = norm3(g2);
        if n1_len <= 1e-12 || n2_len <= 1e-12 {
            return None;
        }
        let n1 = mul3(g1, 1.0 / n1_len);
        let n2 = mul3(g2, 1.0 / n2_len);
        let rhs1 = -dot3(tangent, self.q1.mul_a(tangent)) / n1_len;
        let rhs2 = -dot3(tangent, self.q2.mul_a(tangent)) / n2_len;
        let k_norm = solve_3x3([n1, n2, tangent], [rhs1, rhs2, 0.0])?;
        Some(norm3(k_norm) / self.frame.scale)
    }
}

/// Checks whether the quadric pencil `lambda * Q1 + Q2` contains a real rank-2 reducible plane pair
/// (signature `(+, -, 0, 0)` with two distinct finite intersecting planes).
fn find_pencil_plane_pair(q1: &QuadMat4, q2: &QuadMat4, frame: &NormFrame) -> Option<[Plane3; 2]> {
    let q1n = q1.normalized();
    let q2n = q2.normalized();
    let dm2 = QuadMat4::linear_comb(-2.0, &q1n, &q2n).det4();
    let dm1 = QuadMat4::linear_comb(-1.0, &q1n, &q2n).det4();
    let d0 = q2n.det4();
    let dp1 = QuadMat4::linear_comb(1.0, &q1n, &q2n).det4();
    let dp2 = QuadMat4::linear_comb(2.0, &q1n, &q2n).det4();

    let c0 = d0;
    let e1 = 0.5 * (dp1 - dm1);
    let e2 = 0.25 * (dp2 - dm2);
    let c3 = (e2 - e1) / 3.0;
    let c1 = e1 - c3;
    let o1 = 0.5 * (dp1 + dm1) - d0;
    let o2 = 0.5 * (dp2 + dm2) - d0;
    let c4 = (o2 - 4.0 * o1) / 12.0;
    let c2 = o1 - c4;

    let mut cands = solve_poly_roots(&[c0, c1, c2, c3, c4]);
    cands.push(-1.0);
    cands.push(0.0);

    let mut mats: Vec<QuadMat4> = cands
        .into_iter()
        .filter(|x| x.is_finite())
        .map(|lam| QuadMat4::linear_comb(lam, &q1n, &q2n).normalized())
        .collect();
    mats.push(q1n);

    for m in mats {
        let (ev, vecs) = m.jacobi_eigen_4x4();
        let ev_max = ev[0].abs().max(ev[3].abs());
        if ev_max <= 1e-30 {
            continue;
        }
        if ev[1].abs() <= 1e-11 * ev_max
            && ev[2].abs() <= 1e-11 * ev_max
            && ev[0] < -1e-8 * ev_max
            && ev[3] > 1e-8 * ev_max
        {
            let s_pos = ev[3].sqrt();
            let s_neg = (-ev[0]).sqrt();
            let mut planes = Vec::with_capacity(2);
            for sgn in [1.0_f64, -1.0_f64] {
                let p4 = [
                    s_pos * vecs[0][3] + sgn * s_neg * vecs[0][0],
                    s_pos * vecs[1][3] + sgn * s_neg * vecs[1][0],
                    s_pos * vecs[2][3] + sgn * s_neg * vecs[2][0],
                    s_pos * vecs[3][3] + sgn * s_neg * vecs[3][0],
                ];
                let n_raw = [p4[0], p4[1], p4[2]];
                let nl = norm3(n_raw);
                if nl <= 1e-9 {
                    planes.clear();
                    break;
                }
                let n_w = mul3(n_raw, 1.0 / nl);
                let d_norm = -p4[3] / nl;
                let o_norm = mul3(n_w, d_norm);
                planes.push(Plane3::new(frame.to_world(o_norm), n_w));
            }
            if planes.len() == 2 {
                return Some([planes[0], planes[1]]);
            }
        }
    }
    None
}

// ============================================================================
// Polynomial (deg <= 4) & Degree-2 Trigonometric Root Isolation (Rolle)
// ============================================================================

#[inline]
fn eval_poly(c: &[f64], x: f64) -> f64 {
    let mut acc = 0.0;
    for &ci in c.iter().rev() {
        acc = acc * x + ci;
    }
    acc
}

fn eval_poly_deriv(c: &[f64], x: f64) -> (f64, f64) {
    let mut val = 0.0;
    let mut der = 0.0;
    for &ci in c.iter().rev() {
        der = der * x + val;
        val = val * x + ci;
    }
    (val, der)
}

/// Finds all real roots of polynomial `c[0] + c[1] x + ... + c[d] x^d` (`d <= 4`) cleanly via Rolle's theorem.
fn solve_poly_roots(raw: &[f64]) -> Vec<f64> {
    let max_c = raw.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if max_c <= 1e-300 {
        return Vec::new();
    }
    let mut deg = raw.len().saturating_sub(1);
    while deg > 0 && raw[deg].abs() <= 1e-14 * max_c {
        deg -= 1;
    }
    if deg == 0 {
        return Vec::new();
    }
    let c = &raw[..=deg];
    if deg == 1 {
        return vec![-c[0] / c[1]];
    }
    if deg == 2 {
        let (a, b, k) = (c[2], c[1], c[0]);
        let disc = b * b - 4.0 * a * k;
        let tol_d = 1e-13 * (b * b + (a * k).abs());
        if disc < -tol_d {
            return Vec::new();
        }
        if disc <= tol_d {
            return vec![-b / (2.0 * a)];
        }
        let sd = disc.sqrt();
        let q = -0.5 * (b + if b >= 0.0 { sd } else { -sd });
        let mut r = Vec::with_capacity(2);
        if q.abs() > 1e-300 {
            r.push(k / q);
        }
        r.push(q / a);
        r.sort_by(f64::total_cmp);
        return r;
    }

    let dc: Vec<f64> = (1..=deg).map(|i| (i as f64) * c[i]).collect();
    let crits = solve_poly_roots(&dc);
    let mut cauchy = 1.0_f64;
    for &ci in &c[..deg] {
        cauchy = cauchy.max(1.0 + (ci / c[deg]).abs());
    }
    if let (Some(&first), Some(&last)) = (crits.first(), crits.last()) {
        cauchy = cauchy.max(first.abs() + 1.0).max(last.abs() + 1.0);
    }

    let mut pts = Vec::with_capacity(crits.len() + 2);
    pts.push(-cauchy);
    pts.extend(crits.iter().copied());
    pts.push(cauchy);

    let mut roots = Vec::new();
    let zero_tol = 1e-13 * max_c;
    for w in pts.windows(2) {
        let (a, b) = (w[0], w[1]);
        let fa = eval_poly(c, a);
        let fb = eval_poly(c, b);
        if fa.abs() <= zero_tol {
            roots.push(a);
        }
        if (fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0) {
            let r = isolate_poly_root(c, a, b, fa);
            roots.push(r);
        }
    }
    if let Some(&last) = pts.last() {
        if eval_poly(c, last).abs() <= zero_tol {
            roots.push(last);
        }
    }

    roots.sort_by(f64::total_cmp);
    dedup_sorted(&mut roots, 1e-12);
    roots
}

fn isolate_poly_root(c: &[f64], mut lo: f64, mut hi: f64, flo: f64) -> f64 {
    let inc = flo < 0.0;
    let mut x = 0.5 * (lo + hi);
    for _ in 0..64 {
        let (fx, dfx) = eval_poly_deriv(c, x);
        if fx == 0.0 || (hi - lo) <= 1e-15 * (1.0 + x.abs()) {
            return x;
        }
        let go_right = if inc { fx < 0.0 } else { fx > 0.0 };
        if go_right {
            lo = x;
        } else {
            hi = x;
        }
        let cand = if dfx.abs() > 1e-300 { x - fx / dfx } else { f64::NAN };
        let next = if cand > lo && cand < hi { cand } else { 0.5 * (lo + hi) };
        if (next - x).abs() <= 1e-15 * (1.0 + x.abs()) {
            return next;
        }
        x = next;
    }
    0.5 * (lo + hi)
}

fn dedup_sorted(vals: &mut Vec<f64>, tol: f64) {
    if vals.len() <= 1 {
        return;
    }
    let mut out = Vec::with_capacity(vals.len());
    out.push(vals[0]);
    for &v in &vals[1..] {
        if (v - *out.last().unwrap()).abs() > tol * (1.0 + v.abs()) {
            out.push(v);
        }
    }
    *vals = out;
}

#[derive(Clone, Copy, Debug)]
struct Trig1 {
    c0: f64,
    c1: f64,
    s1: f64,
}

impl Trig1 {
    fn eval(&self, th: f64) -> f64 {
        let (s, c) = th.sin_cos();
        self.c0 + self.c1 * c + self.s1 * s
    }

    fn deriv(&self, th: f64) -> f64 {
        let (s, c) = th.sin_cos();
        -self.c1 * s + self.s1 * c
    }

    fn square(&self) -> Trig2 {
        Trig2 {
            c0: self.c0 * self.c0 + 0.5 * (self.c1 * self.c1 + self.s1 * self.s1),
            c1: 2.0 * self.c0 * self.c1,
            s1: 2.0 * self.c0 * self.s1,
            c2: 0.5 * (self.c1 * self.c1 - self.s1 * self.s1),
            s2: self.c1 * self.s1,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Trig2 {
    c0: f64,
    c1: f64,
    s1: f64,
    c2: f64,
    s2: f64,
}

impl Trig2 {
    fn eval(&self, th: f64) -> f64 {
        let (s1, c1) = th.sin_cos();
        let (s2, c2) = (2.0 * th).sin_cos();
        self.c0 + self.c1 * c1 + self.s1 * s1 + self.c2 * c2 + self.s2 * s2
    }

    fn deriv_val(&self, th: f64) -> f64 {
        let (s1, c1) = th.sin_cos();
        let (s2, c2) = (2.0 * th).sin_cos();
        -self.c1 * s1 + self.s1 * c1 - 2.0 * self.c2 * s2 + 2.0 * self.s2 * c2
    }

    fn deriv_trig(&self) -> Self {
        Self { c0: 0.0, c1: self.s1, s1: -self.c1, c2: 2.0 * self.s2, s2: -2.0 * self.c2 }
    }

    fn max_coef(&self) -> f64 {
        self.c0
            .abs()
            .max(self.c1.abs())
            .max(self.s1.abs())
            .max(self.c2.abs())
            .max(self.s2.abs())
    }

    fn shift(&self, theta_ref: f64) -> Self {
        let (sr1, cr1) = theta_ref.sin_cos();
        let (sr2, cr2) = (2.0 * theta_ref).sin_cos();
        Self {
            c0: self.c0,
            c1: self.c1 * cr1 + self.s1 * sr1,
            s1: self.s1 * cr1 - self.c1 * sr1,
            c2: self.c2 * cr2 + self.s2 * sr2,
            s2: self.s2 * cr2 - self.c2 * sr2,
        }
    }

    fn to_u_poly(self, theta_ref: f64) -> [f64; 5] {
        let s = self.shift(theta_ref);
        [
            s.c0 + s.c1 + s.c2,
            2.0 * s.s1 + 4.0 * s.s2,
            2.0 * s.c0 - 6.0 * s.c2,
            2.0 * s.s1 - 4.0 * s.s2,
            s.c0 - s.c1 + s.c2,
        ]
    }

    /// Returns all real roots in `[0, TAU)` sorted ascending and deduplicated.
    fn solve_roots(&self) -> Vec<f64> {
        let amp = self.max_coef();
        if amp <= 1e-300 {
            return Vec::new();
        }
        let mut best_ref = 0.0;
        let mut best_pi_val = -1.0;
        for k in 0..8 {
            let tr = TAU * (k as f64) / 8.0;
            let v = self.eval(tr + PI).abs();
            if v > best_pi_val {
                best_pi_val = v;
                best_ref = tr;
            }
        }
        if best_pi_val <= 1e-14 * amp {
            return Vec::new();
        }
        let poly = self.to_u_poly(best_ref);
        let us = solve_poly_roots(&poly);
        let mut out = Vec::with_capacity(us.len());
        for u in us {
            let mut th = best_ref + 2.0 * u.atan();
            for _ in 0..5 {
                let f = self.eval(th);
                let df = self.deriv_val(th);
                if f.abs() <= 1e-15 * amp || df.abs() <= 1e-12 * amp {
                    break;
                }
                let step = (f / df).clamp(-0.25, 0.25);
                th -= step;
                if step.abs() <= 1e-15 {
                    break;
                }
            }
            out.push(th.rem_euclid(TAU));
        }
        out.sort_by(f64::total_cmp);
        let mut clean = Vec::with_capacity(out.len());
        for th in out {
            if clean.iter().all(|&prev| angle_dist(prev, th) > 1e-11) {
                clean.push(th);
            }
        }
        clean
    }
}

#[inline]
fn angle_dist(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

// ============================================================================
// Shared Clipping, Interval, and Closed-Loop Helpers
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct AxialSpec {
    origin: V3,
    dir: V3,
    scale: f64,
    zlo: f64,
    zhi: f64,
}

impl AxialSpec {
    fn from_cylinder(cyl: &Cylinder3, bounds: Aabb, tol: f64) -> Self {
        let (zlo_raw, zhi_raw) = if cyl.z0 <= cyl.z1 { (cyl.z0, cyl.z1) } else { (cyl.z1, cyl.z0) };
        let (zlo, zhi) = resolve_finite_z_interval(&cyl.pose, zlo_raw, zhi_raw, bounds, tol);
        Self {
            origin: cyl.pose.origin,
            dir: unit3(cyl.pose.axes[2]),
            scale: cyl.pose.scale,
            zlo,
            zhi,
        }
    }

    fn from_cone(cone: &Cone3) -> Self {
        Self {
            origin: cone.pose.origin,
            dir: unit3(cone.pose.axes[2]),
            scale: cone.pose.scale,
            zlo: 0.0,
            zhi: cone.h,
        }
    }

    #[inline]
    fn z_local(&self, p_world: V3) -> f64 {
        dot3(sub3(p_world, self.origin), self.dir) / self.scale
    }

    #[inline]
    fn contains(&self, p_world: V3, tol_world: f64) -> bool {
        let t = tol_world / self.scale;
        let z = self.z_local(p_world);
        z >= self.zlo - t && z <= self.zhi + t
    }
}

fn push_branch_curve(
    out: &mut Vec<CreaseGeom>,
    surf_a: &Arc<dyn Surface3>,
    surf_b: &Arc<dyn Surface3>,
    branch: Arc<dyn QuadricBranch>,
    t0: f64,
    t1: f64,
    is_closed_tau: bool,
) {
    let curve: Arc<dyn crate::curve3::Curve3> = Arc::new(QuadricCurve3::new(surf_a.clone(), surf_b.clone(), branch));
    if is_closed_tau && (t1 - t0 - TAU).abs() <= 1e-11 {
        // Split closed non-conic QuadricCurve3 loops into two halves [0, PI] and [PI, TAU] so
        // plc3::build_crease_geom_for_chain never maps the wrap-around half onto the duplicate arc.
        out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: 0.0, t1: PI });
        out.push(CreaseGeom::Analytic { curve, t0: PI, t1: TAU });
    } else if t1 > t0 + 1e-13 {
        out.push(CreaseGeom::Analytic { curve, t0, t1 });
    }
}

fn intersect_intervals(a: &[(f64, f64)], b: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for &(a0, a1) in a {
        for &(b0, b1) in b {
            let lo = a0.max(b0);
            let hi = a1.min(b1);
            if hi > lo + 1e-12 {
                out.push((lo, hi));
            }
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.total_cmp(&y.1)));
    out
}

fn intersect_periodic_intervals(a: (f64, f64), b: (f64, f64)) -> Vec<(f64, f64)> {
    let (a0, a1) = if a.0 <= a.1 { a } else { (a.1, a.0) };
    let (b0, b1) = if b.0 <= b.1 { b } else { (b.1, b.0) };
    if a1 - a0 >= TAU - 1e-11 {
        return vec![(b0, b1)];
    }
    if b1 - b0 >= TAU - 1e-11 {
        return vec![(a0, a1)];
    }
    let mut out = Vec::new();
    for k in -2..=2 {
        let shift = (k as f64) * TAU;
        let lo = a0.max(b0 + shift);
        let hi = a1.min(b1 + shift);
        if hi > lo + 1e-12 {
            out.push((lo, hi));
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.total_cmp(&y.1)));
    out
}

fn clip_plane_conics_to_other(
    conics: Vec<CreaseGeom>,
    other: &AxialSpec,
    bounds: Aabb,
    tol: f64,
    out: &mut Vec<CreaseGeom>,
) -> GeomResult<()> {
    let tol_loc = tol / other.scale;
    for cr in conics {
        let CreaseGeom::Analytic { curve, t0, t1 } = cr else {
            continue;
        };
        let any = curve.as_any();
        if let Some(line) = any.downcast_ref::<Line3>() {
            let z0 = other.z_local(line.eval(t0));
            let dz = dot3(line.dir, other.dir) / other.scale;
            if dz.abs() <= 1e-12 {
                let p_mid = line.eval(0.5 * (t0 + t1));
                if ((z0 - other.zlo).abs() <= tol_loc || (z0 - other.zhi).abs() <= tol_loc)
                    && in_bounds_pad(bounds, p_mid, tol)
                {
                    return Err(GeomError(
                        "undecidable grazing tangency between reducible line and end cap within tolerance".into(),
                    ));
                }
                if z0 >= other.zlo - tol_loc && z0 <= other.zhi + tol_loc {
                    out.push(CreaseGeom::Analytic { curve, t0, t1 });
                }
                continue;
            }
            let z_start = other.z_local(line.p0);
            let ta = (other.zlo - z_start) / dz;
            let tb = (other.zhi - z_start) / dz;
            let lo = t0.max(ta.min(tb));
            let hi = t1.min(ta.max(tb));
            if (hi - lo).abs() <= tol_loc * other.scale && hi >= lo - tol_loc * other.scale {
                let p_hit = line.eval(0.5 * (lo + hi));
                if in_bounds_pad(bounds, p_hit, tol) {
                    return Err(GeomError(
                        "undecidable grazing tangency along reducible intersection segment within tolerance".into(),
                    ));
                }
            }
            if hi > lo + 1e-13 * other.scale {
                out.push(CreaseGeom::Analytic { curve, t0: lo, t1: hi });
            }
            continue;
        }

        if let Some(circ) = any.downcast_ref::<Circle3>() {
            clip_ellipse_or_circle_to_axial(
                &curve,
                circ.center,
                circ.u,
                circ.v,
                circ.r,
                circ.r,
                t0,
                t1,
                other,
                bounds,
                tol,
                out,
            )?;
            continue;
        }

        if let Some(ell) = any.downcast_ref::<Ellipse3>() {
            clip_ellipse_or_circle_to_axial(
                &curve,
                ell.center,
                ell.u,
                ell.v,
                ell.a,
                ell.b,
                t0,
                t1,
                other,
                bounds,
                tol,
                out,
            )?;
            continue;
        }

        if let Some(pb) = any.downcast_ref::<Parabola3>() {
            let q0 = other.z_local(pb.vertex);
            let q1 = 2.0 * pb.focal * dot3(pb.v, other.dir) / other.scale;
            let q2 = pb.focal * dot3(pb.u, other.dir) / other.scale;
            if q2.abs() > 1e-14 {
                let t_ext = -q1 / (2.0 * q2);
                if t_ext >= t0 && t_ext <= t1 {
                    let z_ext = q0 + q1 * t_ext + q2 * t_ext * t_ext;
                    if ((z_ext - other.zlo).abs() <= tol_loc || (z_ext - other.zhi).abs() <= tol_loc)
                        && in_bounds_pad(bounds, pb.eval(t_ext), tol)
                    {
                        return Err(GeomError(
                            "undecidable grazing tangency between reducible parabola and end rim within tolerance"
                                .into(),
                        ));
                    }
                }
            }
            let ivs = solve_quad_interval(q2, q1, q0, other.zlo, other.zhi);
            for (lo, hi) in intersect_intervals(&[(t0, t1)], &ivs) {
                out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: lo, t1: hi });
            }
            continue;
        }

        if let Some(hb) = any.downcast_ref::<Hyperbola3>() {
            let q0 = other.z_local(hb.center);
            let q1 = hb.branch * hb.a * dot3(hb.u, other.dir) / other.scale;
            let q2 = hb.b * dot3(hb.v, other.dir) / other.scale;
            if q1.abs() > q2.abs() + 1e-14 {
                let t_ext = (-q2 / q1).atanh();
                if t_ext >= t0 && t_ext <= t1 {
                    let z_ext = q0 + q1 * t_ext.cosh() + q2 * t_ext.sinh();
                    if ((z_ext - other.zlo).abs() <= tol_loc || (z_ext - other.zhi).abs() <= tol_loc)
                        && in_bounds_pad(bounds, hb.eval(t_ext), tol)
                    {
                        return Err(GeomError(
                            "undecidable grazing tangency between reducible hyperbola and end rim within tolerance"
                                .into(),
                        ));
                    }
                }
            }
            let ivs = solve_cosh_sinh_interval(q0, q1, q2, other.zlo, other.zhi);
            for (lo, hi) in intersect_intervals(&[(t0, t1)], &ivs) {
                out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: lo, t1: hi });
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn clip_ellipse_or_circle_to_axial(
    curve: &Arc<dyn crate::curve3::Curve3>,
    center: V3,
    u: V3,
    v: V3,
    a: f64,
    b: f64,
    t0: f64,
    t1: f64,
    other: &AxialSpec,
    bounds: Aabb,
    tol: f64,
    out: &mut Vec<CreaseGeom>,
) -> GeomResult<()> {
    let tol_loc = tol / other.scale;
    let z_mid = other.z_local(center);
    let az = a * dot3(u, other.dir) / other.scale;
    let bz = b * dot3(v, other.dir) / other.scale;
    let rz = az.hypot(bz);
    if rz <= tol_loc {
        if ((z_mid - other.zlo).abs() <= tol_loc || (z_mid - other.zhi).abs() <= tol_loc)
            && in_bounds_pad(bounds, curve.eval(0.5 * (t0 + t1)), tol)
        {
            return Err(GeomError(
                "undecidable grazing tangency between reducible conic and end rim within tolerance".into(),
            ));
        }
        if z_mid >= other.zlo - tol_loc && z_mid <= other.zhi + tol_loc {
            out.push(CreaseGeom::Analytic { curve: curve.clone(), t0, t1 });
        }
        return Ok(());
    }

    let th_max = bz.atan2(az);
    let th_min = th_max + PI;
    let in_t_range = |ang: f64| -> bool {
        if t1 - t0 >= TAU - 1e-11 {
            return true;
        }
        let w = wrap_from(ang, t0);
        w <= t1 + 1e-10
    };
    for (ang, z_ext) in [(th_max, z_mid + rz), (th_min, z_mid - rz)] {
        if in_t_range(ang)
            && ((z_ext - other.zlo).abs() <= tol_loc || (z_ext - other.zhi).abs() <= tol_loc)
            && in_bounds_pad(bounds, curve.eval(ang), tol)
        {
            return Err(GeomError(
                "undecidable grazing tangency between reducible conic and end rim within tolerance".into(),
            ));
        }
    }

    let ivs = clip_cosine_intervals((other.zlo - z_mid) / rz, (other.zhi - z_mid) / rz);
    for (p0, p1) in ivs {
        if p1 - p0 >= TAU - 1e-11 {
            out.push(CreaseGeom::Analytic { curve: curve.clone(), t0, t1 });
            continue;
        }
        let s0 = (p0 + th_max).rem_euclid(TAU);
        let b_arc = (s0, s0 + (p1 - p0));
        for (lo, hi) in intersect_periodic_intervals((t0, t1), b_arc) {
            out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: lo, t1: hi });
        }
    }
    Ok(())
}

fn solve_quad_interval(a: f64, b: f64, c: f64, z_lo: f64, z_hi: f64) -> Vec<(f64, f64)> {
    let mut bpts = vec![-1e9_f64, 1e9_f64];
    for z in [z_lo, z_hi] {
        for r in solve_poly_roots(&[c - z, b, a]) {
            bpts.push(r);
        }
    }
    bpts.sort_by(f64::total_cmp);
    dedup_sorted(&mut bpts, 1e-12);
    let mut raw = Vec::new();
    for w in bpts.windows(2) {
        let tm = 0.5 * (w[0] + w[1]);
        let zm = a * tm * tm + b * tm + c;
        if zm >= z_lo && zm <= z_hi {
            raw.push((w[0], w[1]));
        }
    }
    merge_contiguous_intervals(raw)
}

fn solve_cosh_sinh_interval(q0: f64, q1: f64, q2: f64, z_lo: f64, z_hi: f64) -> Vec<(f64, f64)> {
    let mut bpts = vec![-40.0_f64, 40.0_f64];
    for z in [z_lo, z_hi] {
        for w in solve_poly_roots(&[q1 - q2, 2.0 * (q0 - z), q1 + q2]) {
            if w > 1e-30 {
                bpts.push(w.ln());
            }
        }
    }
    bpts.sort_by(f64::total_cmp);
    dedup_sorted(&mut bpts, 1e-12);
    let mut raw = Vec::new();
    for w in bpts.windows(2) {
        let tm = 0.5 * (w[0] + w[1]);
        let zm = q0 + q1 * tm.cosh() + q2 * tm.sinh();
        if zm >= z_lo && zm <= z_hi {
            raw.push((w[0], w[1]));
        }
    }
    merge_contiguous_intervals(raw)
}

fn merge_contiguous_intervals(raw: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = Vec::new();
    for (lo, hi) in raw {
        if let Some(last) = out.last_mut() {
            if (last.1 - lo).abs() <= 1e-11 {
                last.1 = hi;
                continue;
            }
        }
        out.push((lo, hi));
    }
    out
}

fn run_reducible_planes(
    planes: [Plane3; 2],
    surf_a: &dyn Surface3,
    axial_a: &AxialSpec,
    surf_b: &dyn Surface3,
    axial_b: &AxialSpec,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let guard = |pt: V3| in_bounds_pad(bounds, pt, tol) && axial_b.contains(pt, tol);
    let _ = axial_a;
    let mut out = Vec::new();
    for pl in planes {
        let res = if let Some(cyl) = surf_a.as_any().downcast_ref::<Cylinder3>() {
            intersect_plane_cylinder_with_guard(&pl, cyl, bounds, tol, Some(&guard))?
        } else if let Some(cone) = surf_a.as_any().downcast_ref::<Cone3>() {
            intersect_plane_cone_with_guard(&pl, cone, bounds, tol, Some(&guard))?
        } else {
            return Ok(SsiResult::Disjoint);
        };
        if let SsiResult::Curves(cs) = res {
            clip_plane_conics_to_other(cs, axial_b, bounds, tol, &mut out)?;
        }
    }
    let _ = surf_b;
    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

// ============================================================================
// 1. Circular Cylinder3 × Cylinder3
// ============================================================================

fn intersect_cyl_cyl(
    sa: &Arc<dyn Surface3>,
    c1: &Cylinder3,
    sb: &Arc<dyn Surface3>,
    c2: &Cylinder3,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let r1_w = c1.pose.scale * 0.5 * (c1.rx + c1.ry);
    let r2_w = c2.pose.scale * 0.5 * (c2.rx + c2.ry);
    if r1_w <= 0.0 || r2_w <= 0.0 || c1.pose.scale <= 0.0 || c2.pose.scale <= 0.0 {
        return Ok(SsiResult::Disjoint);
    }
    let ax1 = AxialSpec::from_cylinder(c1, bounds, tol);
    let ax2 = AxialSpec::from_cylinder(c2, bounds, tol);
    if ax1.zhi <= ax1.zlo || ax2.zhi <= ax2.zlo {
        return Ok(SsiResult::Disjoint);
    }

    let d1 = ax1.dir;
    let d2 = ax2.dir;
    let cross = cross3(d1, d2);
    let sin_alpha = norm3(cross);

    // Parallel (or collinear) circular cylinders.
    if sin_alpha <= 1e-11 {
        return intersect_parallel_cyls(&ax1, r1_w, &ax2, r2_w, bounds, tol);
    }

    // Closest points on axis 1 and axis 2 along common normal e_x.
    let e_x = mul3(cross, 1.0 / sin_alpha);
    let cos_alpha = dot3(d1, d2).clamp(-1.0, 1.0);
    let sin2 = (sin_alpha * sin_alpha).max(1e-30);
    let delta_o = sub3(ax2.origin, ax1.origin);
    let s1_w = (dot3(delta_o, d1) - cos_alpha * dot3(delta_o, d2)) / sin2;
    let s2_w = (cos_alpha * dot3(delta_o, d1) - dot3(delta_o, d2)) / sin2;
    let a1_w = add3(ax1.origin, mul3(d1, s1_w));
    let a2_w = add3(ax2.origin, mul3(d2, s2_w));
    let o_mid_w = mul3(add3(a1_w, a2_w), 0.5);

    let scale_ref = r1_w.max(r2_w);
    let frame = NormFrame::new(o_mid_w, scale_ref);
    let tol_n = tol / frame.scale;
    let mach_n = 1e-12;

    let r1 = r1_w / frame.scale;
    let r2 = r2_w / frame.scale;
    let a1 = frame.to_norm(a1_w);
    let a2 = frame.to_norm(a2_w);
    let d_axes = dot3(sub3(a2, a1), e_x);
    let x1 = -0.5 * d_axes;
    let x2 = 0.5 * d_axes;

    let q1 = QuadMat4::from_cylinder(a1, d1, r1);
    let q2 = QuadMat4::from_cylinder(a2, d2, r2);
    let curv_data = Arc::new(QuadCurvData { frame, q1, q2 });

    // Local height bounds along d1 / d2 relative to a1 / a2 in normalized units.
    let z1_lo = (ax1.zlo * ax1.scale - s1_w) / frame.scale;
    let z1_hi = (ax1.zhi * ax1.scale - s1_w) / frame.scale;
    let z2_lo = (ax2.zlo * ax2.scale - s2_w) / frame.scale;
    let z2_hi = (ax2.zhi * ax2.scale - s2_w) / frame.scale;

    // 1. Exact pencil reducible pair-of-planes check (covers r1 == r2 && d_axes == 0 at any crossing angle!).
    if (r1 - r2).abs() <= mach_n && d_axes.abs() <= mach_n {
        if let Some(planes) = find_pencil_plane_pair(&q1, &q2, &frame) {
            return run_reducible_planes(planes, sa.as_ref(), &ax1, sb.as_ref(), &ax2, bounds, tol);
        }
    } else if let Some(planes) = find_pencil_plane_pair(&q1, &q2, &frame) {
        return run_reducible_planes(planes, sa.as_ref(), &ax1, sb.as_ref(), &ax2, bounds, tol);
    }

    // 2. Analyze overlap interval I = [x1 - r1, x1 + r1] ∩ [x2 - r2, x2 + r2] along common normal e_x.
    let x1_lo = x1 - r1;
    let x1_hi = x1 + r1;
    let x2_lo = x2 - r2;
    let x2_hi = x2 + r2;
    let x_lo = x1_lo.max(x2_lo);
    let x_hi = x1_hi.min(x2_hi);

    if x_hi < x_lo - tol_n {
        return Ok(SsiResult::Disjoint);
    }

    let w1_vec = cross3(d1, e_x);
    let w2_vec = cross3(d2, e_x);
    let point_in_both_z_and_bounds = |x: f64, w1: f64, w2: f64| -> bool {
        let z1 = (w2 - w1 * cos_alpha) / sin_alpha;
        let z2 = (w2 * cos_alpha - w1) / sin_alpha;
        let p_w = frame.to_world(add3(a1, add3(mul3(e_x, x - x1), add3(mul3(w1_vec, w1), mul3(d1, z1)))));
        z1 >= z1_lo - tol_n
            && z1 <= z1_hi + tol_n
            && z2 >= z2_lo - tol_n
            && z2 <= z2_hi + tol_n
            && in_bounds_pad(bounds, p_w, tol)
    };

    // External kiss along e_x: |x_hi - x_lo| <= tol_n.
    if (x_hi - x_lo).abs() <= tol_n {
        let x_kiss = 0.5 * (x_lo + x_hi);
        if point_in_both_z_and_bounds(x_kiss, 0.0, 0.0) {
            return Err(GeomError(
                "undecidable grazing tangency between crossing cylinders within tolerance".into(),
            ));
        }
        return Ok(SsiResult::Disjoint);
    }

    // Internal / saddle pinch tangency where boundary intervals coincide within tol_n.
    if (x1_lo - x2_lo).abs() <= tol_n {
        let xp = 0.5 * (x1_lo + x2_lo);
        if point_in_both_z_and_bounds(xp, 0.0, 0.0) {
            return Err(GeomError(
                "undecidable saddle/internal grazing tangency between crossing cylinders within tolerance".into(),
            ));
        }
    }
    if (x1_hi - x2_hi).abs() <= tol_n {
        let xp = 0.5 * (x1_hi + x2_hi);
        if point_in_both_z_and_bounds(xp, 0.0, 0.0) {
            return Err(GeomError(
                "undecidable saddle/internal grazing tangency between crossing cylinders within tolerance".into(),
            ));
        }
    }

    // Determine whether one cylinder's x-span strictly contains the other's (2-loop) or interlocks (1-loop).
    let c1_inside_c2 = x1_lo > x2_lo + tol_n && x1_hi < x2_hi - tol_n;
    let c2_inside_c1 = x2_lo > x1_lo + tol_n && x2_hi < x1_hi - tol_n;

    let mut out = Vec::new();
    if c1_inside_c2 || c2_inside_c1 {
        // Swap so inner cylinder is always "a" (parameterized cleanly by its full angle theta in [0, TAU]).
        let (sa_ref, sb_ref, a_loc, d_a, w_a, r_a, x_a, za_lo, za_hi, x_b, r_b, zb_lo, zb_hi, s_a_sin, s_a_cos) =
            if c1_inside_c2 {
                (sa, sb, a1, d1, w1_vec, r1, x1, z1_lo, z1_hi, x2, r2, z2_lo, z2_hi, sin_alpha, cos_alpha)
            } else {
                // Note: cross(d2, d1) = -cross(d1, d2) -> w_b = d_b x e_x keeps same e_x, so
                // d_b . w_a = -sin_alpha, d_a . w_b = +sin_alpha -> z_b = (w_b cos - w_a) / sin? Let's keep signs explicit!
                (sb, sa, a2, d2, w2_vec, r2, x2, z2_lo, z2_hi, x1, r1, z1_lo, z1_hi, -sin_alpha, cos_alpha)
            };
        // Notice with sign_sin = ±sin_alpha = (d_a x d_b) . e_x:
        // w_b = w_a * cos_alpha + z_a * sign_sin => z_a = (w_b - w_a * cos_alpha) / sign_sin
        // d_b . w_a = -sign_sin => z_b = (w_b * cos_alpha - w_a) / sign_sin
        for s_b in [1.0_f64, -1.0_f64] {
            let branch = Arc::new(CylCylContainedBranch {
                curv: curv_data.clone(),
                a_norm: a_loc,
                e_x,
                w_a,
                d_a,
                r_a,
                x_a,
                x_b,
                r_b,
                cos_alpha: s_a_cos,
                sin_alpha: s_a_sin,
                s_b,
            });
            let ivs = clip_cyl_cyl_contained_intervals(
                &branch, (za_lo, za_hi), (zb_lo, zb_hi), bounds, tol, tol_n,
            )?;
            for (t0, t1) in ivs {
                let is_closed = (t1 - t0 - TAU).abs() <= 1e-11;
                push_branch_curve(&mut out, sa_ref, sb_ref, branch.clone(), t0, t1, is_closed);
            }
        }
    } else if (x1_lo > x2_lo - tol_n && x1_hi < x2_hi + tol_n)
        || (x2_lo > x1_lo - tol_n && x2_hi < x1_hi + tol_n)
    {
        // One-sided pinch with pinch point clipped outside finite heights -> 2 half-angle smooth branches on (0, TAU)
        let swap = x2_lo > x1_lo - tol_n && x2_hi < x1_hi + tol_n && !(x1_lo > x2_lo - tol_n && x1_hi < x2_hi + tol_n);
        let (sa_ref, sb_ref, a_loc, d_a, w_a, r_a, x_a, za_lo, za_hi, x_b, r_b, zb_lo, zb_hi, s_a_sin) = if !swap {
            (sa, sb, a1, d1, w1_vec, r1, x1, z1_lo, z1_hi, x2, r2, z2_lo, z2_hi, sin_alpha)
        } else {
            (sb, sa, a2, d2, w2_vec, r2, x2, z2_lo, z2_hi, x1, r1, z1_lo, z1_hi, -sin_alpha)
        };
        let pinch_hi = ((x_a + r_a) - (x_b + r_b)).abs() <= tol_n;
        let theta_offset = if pinch_hi { 0.0 } else { PI };
        let x_other_bound = if pinch_hi { x_b - r_b } else { x_b + r_b };
        for s_b in [1.0_f64, -1.0_f64] {
            let branch = Arc::new(CylCylPinchedBranch {
                curv: curv_data.clone(),
                a_norm: a_loc,
                e_x,
                w1: w_a,
                d1: d_a,
                r1: r_a,
                x_a,
                x_other_bound,
                pinch_hi,
                theta_offset,
                cos_alpha,
                sin_alpha: s_a_sin,
                s_b,
            });
            let ivs = clip_cyl_cyl_general_branch(
                &|t| branch.eval_norm_z(t),
                (1e-11, TAU - 1e-11),
                za_lo,
                za_hi,
                zb_lo,
                zb_hi,
                &frame,
                bounds,
                tol,
                tol_n,
                false,
            )?;
            for (t0, t1) in ivs {
                push_branch_curve(&mut out, sa_ref, sb_ref, branch.clone(), t0, t1, false);
            }
        }
    } else {
        // Interlocking intervals: swap if needed so c1 provides x_hi = x1 + r1 and c2 provides x_lo = x2 - r2.
        let swap = x1_lo >= x2_lo;
        let (sa_ref, sb_ref, a_loc, d_a, w_a, r_a, x_a, za_lo, za_hi, x_b, r_b, zb_lo, zb_hi, s_a_sin) = if !swap {
            (sa, sb, a1, d1, w1_vec, r1, x1, z1_lo, z1_hi, x2, r2, z2_lo, z2_hi, sin_alpha)
        } else {
            (sb, sa, a2, d2, w2_vec, r2, x2, z2_lo, z2_hi, x1, r1, z1_lo, z1_hi, -sin_alpha)
        };
        let x_lo_int = x_b - r_b;
        let x_hi_int = x_a + r_a;
        let x_mid = 0.5 * (x_lo_int + x_hi_int);
        let x_half = 0.5 * (x_hi_int - x_lo_int);
        let branch = Arc::new(CylCylInterlockingBranch {
            curv: curv_data.clone(),
            a_norm: a_loc,
            e_x,
            w_a,
            d_a,
            x_a,
            x_a_lo: x_a - r_a,
            x_b_hi: x_b + r_b,
            x_mid,
            x_half,
            cos_alpha,
            sin_alpha: s_a_sin,
        });
        let ivs = clip_cyl_cyl_general_branch(
            &|t| branch.eval_norm_z(t),
            (0.0, TAU),
            za_lo,
            za_hi,
            zb_lo,
            zb_hi,
            &frame,
            bounds,
            tol,
            tol_n,
            true,
        )?;
        for (t0, t1) in ivs {
            let is_closed = (t1 - t0 - TAU).abs() <= 1e-11;
            push_branch_curve(&mut out, sa_ref, sb_ref, branch.clone(), t0, t1, is_closed);
        }
    }

    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

fn intersect_parallel_cyls(
    ax1: &AxialSpec,
    r1_w: f64,
    ax2: &AxialSpec,
    r2_w: f64,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let d1 = ax1.dir;
    let delta = sub3(ax2.origin, ax1.origin);
    let w = sub3(delta, mul3(d1, dot3(delta, d1)));
    let d = norm3(w);
    let r_scale = r1_w.max(r2_w);
    let mach = 1e-11 * r_scale;

    let z1a = ax1.zlo * ax1.scale;
    let z1b = ax1.zhi * ax1.scale;
    let sgn = if dot3(d1, ax2.dir) >= 0.0 { 1.0 } else { -1.0 };
    let z_off = dot3(delta, d1);
    let za2 = z_off + sgn * ax2.zlo * ax2.scale;
    let zb2 = z_off + sgn * ax2.zhi * ax2.scale;
    let ov_lo = z1a.max(za2.min(zb2));
    let ov_hi = z1b.min(za2.max(zb2));

    if ov_hi < ov_lo - tol {
        return Ok(SsiResult::Disjoint);
    }

    if d <= tol && (r1_w - r2_w).abs() <= tol {
        if d <= mach && (r1_w - r2_w).abs() <= mach {
            return Ok(SsiResult::Coincident);
        }
        return Err(GeomError(
            "undecidable nearly coincident parallel cylinders within tolerance".into(),
        ));
    }

    let sum_r = r1_w + r2_w;
    let diff_r = (r1_w - r2_w).abs();
    if d > sum_r + tol || d < diff_r - tol {
        return Ok(SsiResult::Disjoint);
    }

    let u_x = mul3(w, 1.0 / d);
    let u_y = cross3(d1, u_x);

    if (d - sum_r).abs() <= tol || (d - diff_r).abs() <= tol {
        let x_kiss = if (d - sum_r).abs() <= tol || r1_w >= r2_w {
            r1_w
        } else {
            -r1_w
        };
        let z_mid = 0.5 * (ov_lo + ov_hi);
        let p_mid = add3(ax1.origin, add3(mul3(u_x, x_kiss), mul3(d1, z_mid)));
        let p_lo = add3(ax1.origin, add3(mul3(u_x, x_kiss), mul3(d1, ov_lo)));
        let p_hi = add3(ax1.origin, add3(mul3(u_x, x_kiss), mul3(d1, ov_hi)));
        if in_bounds_pad(bounds, p_mid, tol) || in_bounds_pad(bounds, p_lo, tol) || in_bounds_pad(bounds, p_hi, tol) {
            return Err(GeomError(format!(
                "undecidable grazing tangency between parallel cylinders (d={d:.6e}, sum={sum_r:.6e}, diff={diff_r:.6e}, tol={tol:.3e})"
            )));
        }
        return Ok(SsiResult::Disjoint);
    }

    if (ov_hi - ov_lo).abs() <= tol {
        let x_hit = 0.5 * (d + (r1_w - r2_w) * (r1_w + r2_w) / d);
        let h_hit = ((r1_w - x_hit) * (r1_w + x_hit)).max(0.0).sqrt();
        let z_mid = 0.5 * (ov_lo + ov_hi);
        for sg in [-1.0_f64, 1.0_f64] {
            let pt = add3(ax1.origin, add3(mul3(u_x, x_hit), add3(mul3(u_y, sg * h_hit), mul3(d1, z_mid))));
            if in_bounds_pad(bounds, pt, tol) {
                return Err(GeomError(
                    "undecidable grazing end-cap overlap between parallel cylinders within tolerance".into(),
                ));
            }
        }
        return Ok(SsiResult::Disjoint);
    }

    let x_hit = 0.5 * (d + (r1_w - r2_w) * (r1_w + r2_w) / d);
    let h_hit = ((r1_w - x_hit) * (r1_w + x_hit)).max(0.0).sqrt();
    let len = ov_hi - ov_lo;
    let mut curves = Vec::with_capacity(2);
    for sg in [-1.0_f64, 1.0_f64] {
        let p0 = add3(ax1.origin, add3(mul3(u_x, x_hit), add3(mul3(u_y, sg * h_hit), mul3(d1, ov_lo))));
        curves.push(CreaseGeom::Analytic {
            curve: Arc::new(Line3 { p0, dir: d1 }),
            t0: 0.0,
            t1: len,
        });
    }
    Ok(SsiResult::Curves(curves))
}

#[derive(Clone, Debug)]
struct CylCylContainedBranch {
    curv: Arc<QuadCurvData>,
    a_norm: V3,
    e_x: V3,
    w_a: V3,
    d_a: V3,
    r_a: f64,
    x_a: f64,
    x_b: f64,
    r_b: f64,
    cos_alpha: f64,
    sin_alpha: f64,
    s_b: f64,
}

impl CylCylContainedBranch {
    fn eval_norm_z(&self, th: f64) -> (V3, f64, f64) {
        let (st, ct) = th.sin_cos();
        let dx = self.r_a * ct;
        let w_a = self.r_a * st;
        let xb_rel = (self.x_a + dx) - self.x_b;
        let w_b = self.s_b * (self.r_b * self.r_b - xb_rel * xb_rel).max(0.0).sqrt();
        let z_a = (w_b - w_a * self.cos_alpha) / self.sin_alpha;
        let z_b = (w_b * self.cos_alpha - w_a) / self.sin_alpha;
        let q = add3(self.a_norm, add3(mul3(self.e_x, dx), add3(mul3(self.w_a, w_a), mul3(self.d_a, z_a))));
        (q, z_a, z_b)
    }
}

impl QuadricBranch for CylCylContainedBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let dx = self.r_a * ct;
        let w_a = self.r_a * st;
        let xb_rel = (self.x_a + dx) - self.x_b;
        let w_b = self.s_b * (self.r_b * self.r_b - xb_rel * xb_rel).max(0.0).sqrt();
        let z_a = (w_b - w_a * self.cos_alpha) / self.sin_alpha;
        let q = add3(self.a_norm, add3(mul3(self.e_x, dx), add3(mul3(self.w_a, w_a), mul3(self.d_a, z_a))));

        let dx_dt = -self.r_a * st;
        let dw_a_dt = self.r_a * ct;
        let dw_b_dt = if w_b.abs() > 1e-30 { -(xb_rel * dx_dt) / w_b } else { 0.0 };
        let dz_a_dt = (dw_b_dt - dw_a_dt * self.cos_alpha) / self.sin_alpha;
        let dq = add3(mul3(self.e_x, dx_dt), add3(mul3(self.w_a, dw_a_dt), mul3(self.d_a, dz_a_dt)));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

fn clip_cyl_cyl_contained_intervals(
    br: &CylCylContainedBranch,
    (za_lo, za_hi): (f64, f64),
    (zb_lo, zb_hi): (f64, f64),
    bounds: Aabb,
    tol: f64,
    tol_n: f64,
) -> GeomResult<Vec<(f64, f64)>> {
    let mut bpts = vec![0.0_f64, TAU];
    let dx_b = br.x_a - br.x_b;
    // za(th) = z_cap => (wb - wa cos_a)^2 = (z_cap sin_a)^2? Exact trig2 for za = z_cap:
    // wb^2 = rb^2 - (dx_b + ra cos)^2 = (z_cap sin_a + ra cos_a sin)^2
    for z_cap in [za_lo, za_hi] {
        let cs = z_cap * br.sin_alpha;
        let rac = br.r_a * br.cos_alpha;
        let c0 = br.r_b * br.r_b - dx_b * dx_b - 0.5 * br.r_a * br.r_a - cs * cs - 0.5 * rac * rac;
        let c1 = -2.0 * dx_b * br.r_a;
        let s1 = -2.0 * cs * rac;
        let c2 = 0.5 * (rac * rac - br.r_a * br.r_a);
        let t2 = Trig2 { c0, c1, s1, c2, s2: 0.0 };
        for r in t2.solve_roots() {
            bpts.push(r);
        }
        for r in t2.deriv_trig().solve_roots() {
            let (q, z_a, z_b) = br.eval_norm_z(r);
            if (z_a - z_cap).abs() <= tol_n
                && z_b >= zb_lo - tol_n
                && z_b <= zb_hi + tol_n
                && in_bounds_pad(bounds, br.curv.frame.to_world(q), tol)
            {
                return Err(GeomError(
                    "undecidable grazing tangency between crossing cylinders and end cap within tolerance".into(),
                ));
            }
        }
    }
    // zb(th) = z_cap => (wb cos_a - wa) = z_cap sin_a => wb cos_a = wa + z_cap sin_a
    // wb^2 cos^2_a = (ra sin + z_cap sin_a)^2
    for z_cap in [zb_lo, zb_hi] {
        let cs = z_cap * br.sin_alpha;
        let ca2 = br.cos_alpha * br.cos_alpha;
        let c0 = ca2 * (br.r_b * br.r_b - dx_b * dx_b - 0.5 * br.r_a * br.r_a) - cs * cs - 0.5 * br.r_a * br.r_a;
        let c1 = -2.0 * ca2 * dx_b * br.r_a;
        let s1 = -2.0 * cs * br.r_a;
        let c2 = 0.5 * br.r_a * br.r_a * (1.0 - ca2);
        let t2 = Trig2 { c0, c1, s1, c2, s2: 0.0 };
        for r in t2.solve_roots() {
            bpts.push(r);
        }
        for r in t2.deriv_trig().solve_roots() {
            let (q, z_a, z_b) = br.eval_norm_z(r);
            if (z_b - z_cap).abs() <= tol_n
                && z_a >= za_lo - tol_n
                && z_a <= za_hi + tol_n
                && in_bounds_pad(bounds, br.curv.frame.to_world(q), tol)
            {
                return Err(GeomError(
                    "undecidable grazing tangency between crossing cylinders and end cap within tolerance".into(),
                ));
            }
        }
    }

    bpts.sort_by(f64::total_cmp);
    dedup_sorted(&mut bpts, 1e-11);
    let mut valid = Vec::new();
    for w in bpts.windows(2) {
        if w[1] - w[0] <= 1e-11 {
            continue;
        }
        let tm = 0.5 * (w[0] + w[1]);
        let (_, z_a, z_b) = br.eval_norm_z(tm);
        if z_a >= za_lo && z_a <= za_hi && z_b >= zb_lo && z_b <= zb_hi {
            valid.push((w[0], w[1]));
        }
    }
    Ok(merge_periodic_intervals(valid))
}

fn merge_periodic_intervals(raw: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    let mut merged = merge_contiguous_intervals(raw);
    if merged.len() >= 2 && merged[0].0.abs() <= 1e-11 && (merged.last().unwrap().1 - TAU).abs() <= 1e-11 {
        let last = merged.pop().unwrap();
        merged[0].0 = last.0 - TAU;
    }
    merged
}

#[derive(Clone, Debug)]
struct CylCylInterlockingBranch {
    curv: Arc<QuadCurvData>,
    a_norm: V3,
    e_x: V3,
    w_a: V3,
    d_a: V3,
    x_a: f64,
    x_a_lo: f64,
    x_b_hi: f64,
    x_mid: f64,
    x_half: f64,
    cos_alpha: f64,
    sin_alpha: f64,
}

impl CylCylInterlockingBranch {
    fn eval_norm_z(&self, t: f64) -> (V3, f64, f64) {
        let (st, ct) = t.sin_cos();
        let c2 = (2.0 * t).cos();
        let x = self.x_mid + self.x_half * c2;
        let fac = 2.0 * self.x_half;
        let w_a = st * (fac * (x - self.x_a_lo).max(0.0)).sqrt();
        let w_b = ct * (fac * (self.x_b_hi - x).max(0.0)).sqrt();
        let z_a = (w_b - w_a * self.cos_alpha) / self.sin_alpha;
        let z_b = (w_b * self.cos_alpha - w_a) / self.sin_alpha;
        let q = add3(self.a_norm, add3(mul3(self.e_x, x - self.x_a), add3(mul3(self.w_a, w_a), mul3(self.d_a, z_a))));
        (q, z_a, z_b)
    }
}

impl QuadricBranch for CylCylInterlockingBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let (s2, c2) = (2.0 * t).sin_cos();
        let x = self.x_mid + self.x_half * c2;
        let dx_dt = -2.0 * self.x_half * s2;
        let fac = 2.0 * self.x_half;

        let u_a = (fac * (x - self.x_a_lo).max(0.0)).sqrt();
        let u_b = (fac * (self.x_b_hi - x).max(0.0)).sqrt();
        let w_a = st * u_a;
        let w_b = ct * u_b;

        let du_a_dt = if u_a > 1e-30 { 0.5 * fac * dx_dt / u_a } else { 0.0 };
        let du_b_dt = if u_b > 1e-30 { -0.5 * fac * dx_dt / u_b } else { 0.0 };
        let dw_a_dt = ct * u_a + st * du_a_dt;
        let dw_b_dt = -st * u_b + ct * du_b_dt;

        let z_a = (w_b - w_a * self.cos_alpha) / self.sin_alpha;
        let dz_a_dt = (dw_b_dt - dw_a_dt * self.cos_alpha) / self.sin_alpha;
        let q = add3(self.a_norm, add3(mul3(self.e_x, x - self.x_a), add3(mul3(self.w_a, w_a), mul3(self.d_a, z_a))));
        let dq = add3(mul3(self.e_x, dx_dt), add3(mul3(self.w_a, dw_a_dt), mul3(self.d_a, dz_a_dt)));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[derive(Clone, Debug)]
struct CylCylPinchedBranch {
    curv: Arc<QuadCurvData>,
    a_norm: V3,
    e_x: V3,
    w1: V3,
    d1: V3,
    r1: f64,
    x_a: f64,
    x_other_bound: f64,
    pinch_hi: bool,
    theta_offset: f64,
    cos_alpha: f64,
    sin_alpha: f64,
    s_b: f64,
}

impl CylCylPinchedBranch {
    fn eval_norm_z(&self, t: f64) -> (V3, f64, f64) {
        let th = self.theta_offset + t;
        let (st, ct) = th.sin_cos();
        let dx = self.r1 * ct;
        let w1 = self.r1 * st;
        let x = self.x_a + dx;
        let half_s = (0.5 * t).sin();
        let rem = if self.pinch_hi {
            (x - self.x_other_bound).max(0.0)
        } else {
            (self.x_other_bound - x).max(0.0)
        };
        let w2 = self.s_b * half_s * (2.0 * self.r1 * rem).sqrt();
        let z1 = (w2 - w1 * self.cos_alpha) / self.sin_alpha;
        let z2 = (w2 * self.cos_alpha - w1) / self.sin_alpha;
        let q = add3(self.a_norm, add3(mul3(self.e_x, dx), add3(mul3(self.w1, w1), mul3(self.d1, z1))));
        (q, z1, z2)
    }
}

impl QuadricBranch for CylCylPinchedBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (q, _, _) = self.eval_norm_z(t);
        let h = 1e-6;
        let (qm, _, _) = self.eval_norm_z(t - h);
        let (qp, _, _) = self.eval_norm_z(t + h);
        let dq = mul3(sub3(qp, qm), 0.5 / h);
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[allow(clippy::too_many_arguments)]
fn clip_cyl_cyl_general_branch<F: Fn(f64) -> (V3, f64, f64)>(
    eval: &F,
    domain: (f64, f64),
    z1_lo: f64,
    z1_hi: f64,
    z2_lo: f64,
    z2_hi: f64,
    frame: &NormFrame,
    bounds: Aabb,
    tol: f64,
    tol_n: f64,
    periodic: bool,
) -> GeomResult<Vec<(f64, f64)>> {
    const N: usize = 128;
    let span = domain.1 - domain.0;
    let mut bpts = vec![domain.0, domain.1];
    let mut ts = Vec::with_capacity(N + 1);
    let mut z1s = Vec::with_capacity(N + 1);
    let mut z2s = Vec::with_capacity(N + 1);
    for i in 0..=N {
        let t = if i == N { domain.1 } else { domain.0 + span * (i as f64) / (N as f64) };
        let (_, z1, z2) = eval(t);
        ts.push(t);
        z1s.push(z1);
        z2s.push(z2);
    }

    let refine_cap = |cap: f64, idx: usize, use_z1: bool, a: f64, b: f64| -> f64 {
        let mut lo = a;
        let mut hi = b;
        let f_of = |t: f64| {
            let (_, z1, z2) = eval(t);
            (if use_z1 { z1 } else { z2 }) - cap
        };
        let mut flo = f_of(lo);
        let _ = idx;
        for _ in 0..54 {
            let mid = 0.5 * (lo + hi);
            let fmid = f_of(mid);
            if fmid == 0.0 || (hi - lo) <= 1e-15 * (1.0 + mid.abs()) {
                return mid;
            }
            if (flo <= 0.0 && fmid <= 0.0) || (flo >= 0.0 && fmid >= 0.0) {
                lo = mid;
                flo = fmid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };

    for use_z1 in [true, false] {
        let (vals, zlo, zhi, olo, ohi) = if use_z1 {
            (&z1s, z1_lo, z1_hi, z2_lo, z2_hi)
        } else {
            (&z2s, z2_lo, z2_hi, z1_lo, z1_hi)
        };
        for i in 0..N {
            for &cap in &[zlo, zhi] {
                let d0 = vals[i] - cap;
                let d1 = vals[i + 1] - cap;
                if (d0 <= 0.0 && d1 >= 0.0) || (d0 >= 0.0 && d1 <= 0.0) {
                    bpts.push(refine_cap(cap, i, use_z1, ts[i], ts[i + 1]));
                }
            }
            // Local extremum check for cap-rim tangency.
            if i > 0 {
                let is_ext = (vals[i] <= vals[i - 1] && vals[i] <= vals[i + 1])
                    || (vals[i] >= vals[i - 1] && vals[i] >= vals[i + 1]);
                if is_ext {
                    // Golden-section refinement of local extremum in [ts[i-1], ts[i+1]].
                    let find_min = vals[i] <= vals[i - 1] && vals[i] <= vals[i + 1];
                    let (mut a, mut b) = (ts[i - 1], ts[i + 1]);
                    const INV_PHI: f64 = 0.618_033_988_749_894_9;
                    const INV_PHI2: f64 = 0.381_966_011_250_105_1;
                    let f_obj = |t: f64| {
                        let (_, z1, z2) = eval(t);
                        let z = if use_z1 { z1 } else { z2 };
                        if find_min { z } else { -z }
                    };
                    let mut c = a + INV_PHI2 * (b - a);
                    let mut d = a + INV_PHI * (b - a);
                    let mut fc = f_obj(c);
                    let mut fd = f_obj(d);
                    for _ in 0..48 {
                        if fc < fd {
                            b = d;
                            d = c;
                            fd = fc;
                            c = a + INV_PHI2 * (b - a);
                            fc = f_obj(c);
                        } else {
                            a = c;
                            c = d;
                            fc = fd;
                            d = a + INV_PHI * (b - a);
                            fd = f_obj(d);
                        }
                    }
                    let t_ext = 0.5 * (a + b);
                    let (q_ext, z1e, z2e) = eval(t_ext);
                    let (ze, oe) = if use_z1 { (z1e, z2e) } else { (z2e, z1e) };
                    if ((ze - zlo).abs() <= tol_n || (ze - zhi).abs() <= tol_n)
                        && oe >= olo - tol_n
                        && oe <= ohi + tol_n
                        && in_bounds_pad(bounds, frame.to_world(q_ext), tol)
                    {
                        return Err(GeomError(
                            "undecidable grazing tangency between crossing cylinders and end cap within tolerance"
                                .into(),
                        ));
                    }
                }
            }
        }
    }

    bpts.sort_by(f64::total_cmp);
    dedup_sorted(&mut bpts, 1e-11);
    let mut valid = Vec::new();
    for w in bpts.windows(2) {
        if w[1] - w[0] <= 1e-11 {
            continue;
        }
        let tm = 0.5 * (w[0] + w[1]);
        let (_, z1, z2) = eval(tm);
        if z1 >= z1_lo && z1 <= z1_hi && z2 >= z2_lo && z2 <= z2_hi {
            valid.push((w[0], w[1]));
        }
    }
    Ok(if periodic {
        merge_periodic_intervals(valid)
    } else {
        merge_contiguous_intervals(valid)
    })
}

// ============================================================================
// 2. Circular Cylinder3 × Sphere3 (Viviani & General)
// ============================================================================

fn intersect_cyl_sphere(
    sa: &Arc<dyn Surface3>,
    cyl: &Cylinder3,
    sb: &Arc<dyn Surface3>,
    sph: &Sphere3,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let rc_w = cyl.pose.scale * 0.5 * (cyl.rx + cyl.ry);
    let rs_w = sph.r;
    if rc_w <= 0.0 || rs_w <= 0.0 || cyl.pose.scale <= 0.0 {
        return Ok(SsiResult::Disjoint);
    }
    let ax = AxialSpec::from_cylinder(cyl, bounds, tol);
    if ax.zhi <= ax.zlo {
        return Ok(SsiResult::Disjoint);
    }

    let c_loc = cyl.pose.inv_apply(sph.center);
    let d_loc = c_loc[0].hypot(c_loc[1]);
    let rc_loc = 0.5 * (cyl.rx + cyl.ry);
    let rs_loc = rs_w / cyl.pose.scale;
    let tol_loc = tol / cyl.pose.scale;
    let r_scale_loc = rc_loc.max(rs_loc);
    let cz_loc = c_loc[2];

    // Coaxial sphere-cylinder (center lies on cylinder axis).
    if d_loc <= 1e-12 * r_scale_loc {
        if (rs_loc - rc_loc).abs() <= tol_loc {
            let z_clamped = cz_loc.clamp(ax.zlo, ax.zhi);
            if cz_loc >= ax.zlo - tol_loc && cz_loc <= ax.zhi + tol_loc {
                let p_test = cyl.pose.apply([rc_loc, 0.0, z_clamped]);
                if in_bounds_pad(bounds, p_test, tol) || bounds.is_empty() {
                    return Err(GeomError(
                        "undecidable grazing equator tangency between coaxial cylinder and sphere within tolerance"
                            .into(),
                    ));
                }
            }
            return Ok(SsiResult::Disjoint);
        }
        if rs_loc < rc_loc - tol_loc {
            return Ok(SsiResult::Disjoint);
        }
        let dz = (rs_loc * rs_loc - rc_loc * rc_loc).max(0.0).sqrt();
        let (u, v) = ortho_basis(ax.dir);
        let mut out = Vec::new();
        for z_hit in [cz_loc - dz, cz_loc + dz] {
            let c_w = cyl.pose.apply([0.0, 0.0, z_hit]);
            if (z_hit - ax.zlo).abs() <= tol_loc || (z_hit - ax.zhi).abs() <= tol_loc {
                for q in [0, 1, 2, 3] {
                    let ang = (q as f64) * std::f64::consts::FRAC_PI_2;
                    let pt = add3(c_w, add3(mul3(u, rc_w * ang.cos()), mul3(v, rc_w * ang.sin())));
                    if in_bounds_pad(bounds, pt, tol) {
                        return Err(GeomError(
                            "undecidable grazing tangency between coaxial cylinder-sphere circle and end cap".into(),
                        ));
                    }
                }
            }
            if z_hit >= ax.zlo && z_hit <= ax.zhi {
                out.push(CreaseGeom::Analytic {
                    curve: Arc::new(Circle3 { center: c_w, u, v, r: rc_w }),
                    t0: 0.0,
                    t1: TAU,
                });
            }
        }
        return Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) });
    }

    let phi0 = c_loc[1].atan2(c_loc[0]);
    let (sp0, cp0) = phi0.sin_cos();
    let e_u = unit3(cyl.pose.apply_dir([cp0, sp0, 0.0]));
    let e_v = unit3(cyl.pose.apply_dir([-sp0, cp0, 0.0]));
    let e_z = ax.dir;

    let origin_w = cyl.pose.apply([0.0, 0.0, cz_loc]);
    let frame = NormFrame::new(origin_w, rc_w.max(rs_w));
    let tol_n = tol / frame.scale;

    let rc = rc_w / frame.scale;
    let rs = rs_w / frame.scale;
    let d = (d_loc * cyl.pose.scale) / frame.scale;
    let z_lo = (ax.zlo - cz_loc) * cyl.pose.scale / frame.scale;
    let z_hi = (ax.zhi - cz_loc) * cyl.pose.scale / frame.scale;

    let q_cyl = QuadMat4::from_cylinder([0.0, 0.0, 0.0], e_z, rc);
    let q_sph = QuadMat4::from_sphere(mul3(e_u, d), rs);
    let curv_data = Arc::new(QuadCurvData { frame, q1: q_cyl, q2: q_sph });

    // Disjoint check at closest meridian theta = 0.
    if rs < (d - rc).abs() - tol_n {
        return Ok(SsiResult::Disjoint);
    }

    // Closest meridian kiss at theta = 0: (rc, 0, 0) in frame.
    if (rs - (d - rc).abs()).abs() <= tol_n {
        let p_kiss = frame.to_world(mul3(e_u, rc));
        if 0.0 >= z_lo - tol_n && 0.0 <= z_hi + tol_n && in_bounds_pad(bounds, p_kiss, tol) {
            return Err(GeomError(
                "undecidable grazing tangency between cylinder and sphere at closest meridian within tolerance".into(),
            ));
        }
        return Ok(SsiResult::Disjoint);
    }

    // Viviani figure-8 self-tangency at farthest meridian theta = PI: (-rc, 0, 0) in frame.
    let viviani_tol = (rs - (d + rc)).abs() <= tol_n;
    if viviani_tol {
        let p_viv = frame.to_world(mul3(e_u, -rc));
        if 0.0 >= z_lo - tol_n && 0.0 <= z_hi + tol_n && in_bounds_pad(bounds, p_viv, tol) {
            return Err(GeomError(
                "undecidable Viviani figure-8 self-tangency between cylinder and sphere within tolerance".into(),
            ));
        }
        // Self-tangency lies strictly outside finite cylinder [z_lo, z_hi] or bounds -> smooth open arcs!
        let az = 2.0 * (rc * d).sqrt();
        let mut out = Vec::new();
        for s_z in [1.0_f64, -1.0_f64] {
            let z_max_mag = az;
            let ivs = clip_cosine_intervals(
                (if s_z > 0.0 { z_lo } else { -z_hi }) / z_max_mag,
                (if s_z > 0.0 { z_hi } else { -z_lo }) / z_max_mag,
            );
            let branch = Arc::new(CylSphereVivianiHalfBranch {
                curv: curv_data.clone(),
                e_u,
                e_v,
                e_z,
                rc,
                az,
                s_z,
            });
            for (h0, h1) in ivs {
                // Only keep theta in (-PI, PI) so we stay away from clipped self-crossing point PI.
                let th0 = (2.0 * h0).max(-PI + 1e-11);
                let th1 = (2.0 * h1).min(PI - 1e-11);
                if th1 > th0 + 1e-11 {
                    push_branch_curve(&mut out, sa, sb, branch.clone(), th0, th1, false);
                }
            }
        }
        return Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) });
    }

    let mut out = Vec::new();
    if rs < d + rc - tol_n {
        // 1-loop Viviani saddle: cos(theta_0) = (rc^2 + d^2 - rs^2) / (2 * rc * d) in (-1, 1).
        let cos_th0 = ((rc * rc + d * d - rs * rs) / (2.0 * rc * d)).clamp(-1.0, 1.0);
        let sin_half0 = (0.5 * (1.0 - cos_th0)).max(0.0).sqrt();
        let az = 2.0 * (rc * d).sqrt() * sin_half0;
        let check_ext = |z_ext: f64, phi_ext: f64| -> GeomResult<()> {
            if ((z_ext - z_lo).abs() <= tol_n || (z_ext - z_hi).abs() <= tol_n)
                && in_bounds_pad(bounds, frame.to_world(add3(mul3(e_u, rc), mul3(e_z, z_ext))), tol)
            {
                let _ = phi_ext;
                return Err(GeomError(
                    "undecidable cap-rim grazing tangency between cylinder and sphere within tolerance".into(),
                ));
            }
            Ok(())
        };
        check_ext(az, 0.0)?;
        check_ext(-az, PI)?;

        let branch = Arc::new(CylSphereSaddleBranch {
            curv: curv_data,
            e_u,
            e_v,
            e_z,
            rc,
            sin_half0,
            az,
        });
        for (p0, p1) in clip_cosine_intervals(z_lo / az, z_hi / az) {
            let is_closed = (p1 - p0 - TAU).abs() <= 1e-11;
            push_branch_curve(&mut out, sa, sb, branch.clone(), p0, p1, is_closed);
        }
    } else {
        // 2-loop regime: Delta(theta) = A + B cos(theta) > 0 strictly for all theta in [0, TAU].
        let a_coef = rs * rs - rc * rc - d * d;
        let b_coef = 2.0 * rc * d;
        let dz_min = (a_coef - b_coef).max(0.0).sqrt();
        let dz_max = (a_coef + b_coef).max(0.0).sqrt();
        for s_z in [1.0_f64, -1.0_f64] {
            let branch = Arc::new(CylSphereLoopBranch {
                curv: curv_data.clone(),
                e_u,
                e_v,
                e_z,
                rc,
                a_coef,
                b_coef,
                s_z,
            });
            for (ang, dz_ext) in [(0.0, dz_max), (PI, dz_min)] {
                let ze = s_z * dz_ext;
                let pe = frame.to_world(add3(mul3(e_u, rc * ang.cos()), mul3(e_z, ze)));
                if ((ze - z_lo).abs() <= tol_n || (ze - z_hi).abs() <= tol_n) && in_bounds_pad(bounds, pe, tol) {
                    return Err(GeomError(
                        "undecidable cap-rim grazing tangency between cylinder and sphere within tolerance".into(),
                    ));
                }
            }
            // Clip s_z * sqrt(A + B cos(th)) in [z_lo, z_hi].
            let (lo_mag, hi_mag) = if s_z > 0.0 { (z_lo.max(0.0), z_hi) } else { (-z_hi.min(0.0), -z_lo) };
            if hi_mag < lo_mag || hi_mag < 0.0 {
                continue;
            }
            let c_lo = (lo_mag * lo_mag - a_coef) / b_coef;
            let c_hi = (hi_mag * hi_mag - a_coef) / b_coef;
            for (p0, p1) in clip_cosine_intervals(c_lo, c_hi) {
                let is_closed = (p1 - p0 - TAU).abs() <= 1e-11;
                push_branch_curve(&mut out, sa, sb, branch.clone(), p0, p1, is_closed);
            }
        }
    }

    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

#[derive(Clone, Debug)]
struct CylSphereSaddleBranch {
    curv: Arc<QuadCurvData>,
    e_u: V3,
    e_v: V3,
    e_z: V3,
    rc: f64,
    sin_half0: f64,
    az: f64,
}

impl QuadricBranch for CylSphereSaddleBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let sh = (self.sin_half0 * st).clamp(-1.0, 1.0);
        let ch = (1.0 - sh * sh).max(0.0).sqrt();
        let cos_th = 1.0 - 2.0 * sh * sh;
        let sin_th = 2.0 * sh * ch;
        let z = self.az * ct;
        let q = add3(mul3(self.e_u, self.rc * cos_th), add3(mul3(self.e_v, self.rc * sin_th), mul3(self.e_z, z)));

        let dth_dt = if ch > 1e-15 { 2.0 * self.sin_half0 * ct / ch } else { 0.0 };
        let dq = add3(
            mul3(self.e_u, -self.rc * sin_th * dth_dt),
            add3(mul3(self.e_v, self.rc * cos_th * dth_dt), mul3(self.e_z, -self.az * st)),
        );
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[derive(Clone, Debug)]
struct CylSphereLoopBranch {
    curv: Arc<QuadCurvData>,
    e_u: V3,
    e_v: V3,
    e_z: V3,
    rc: f64,
    a_coef: f64,
    b_coef: f64,
    s_z: f64,
}

impl QuadricBranch for CylSphereLoopBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let rad = (self.a_coef + self.b_coef * ct).max(0.0).sqrt();
        let z = self.s_z * rad;
        let q = add3(mul3(self.e_u, self.rc * ct), add3(mul3(self.e_v, self.rc * st), mul3(self.e_z, z)));
        let dz = if rad > 1e-30 { -0.5 * self.s_z * self.b_coef * st / rad } else { 0.0 };
        let dq = add3(mul3(self.e_u, -self.rc * st), add3(mul3(self.e_v, self.rc * ct), mul3(self.e_z, dz)));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[derive(Clone, Debug)]
struct CylSphereVivianiHalfBranch {
    curv: Arc<QuadCurvData>,
    e_u: V3,
    e_v: V3,
    e_z: V3,
    rc: f64,
    az: f64,
    s_z: f64,
}

impl QuadricBranch for CylSphereVivianiHalfBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let (sh, ch) = (0.5 * t).sin_cos();
        let z = self.s_z * self.az * ch;
        let q = add3(mul3(self.e_u, self.rc * ct), add3(mul3(self.e_v, self.rc * st), mul3(self.e_z, z)));
        let dq = add3(
            mul3(self.e_u, -self.rc * st),
            add3(mul3(self.e_v, self.rc * ct), mul3(self.e_z, -0.5 * self.s_z * self.az * sh)),
        );
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

// ============================================================================
// 3 & 4. Cone3 × Cylinder3 and Cone3 × Cone3 (Quadric Pencil + Ray Solver)
// ============================================================================

struct ConeCanonical {
    apex_w: V3,
    e_z: V3,
    e_u: V3,
    e_v: V3,
    m: f64,
    zeta_lo_w: f64,
    zeta_hi_w: f64,
    has_sharp_apex: bool,
}

impl ConeCanonical {
    fn from_cone(cone: &Cone3) -> Option<Self> {
        if cone.h <= 0.0 || cone.pose.scale <= 0.0 || (cone.r0 <= 0.0 && cone.r1 <= 0.0) {
            return None;
        }
        let dr = cone.r1 - cone.r0;
        let k = dr / cone.h;
        if k.abs() <= 1e-12 {
            return None;
        }
        let s = cone.pose.scale;
        let d_pose = unit3(cone.pose.axes[2]);
        let e_u = unit3(cone.pose.axes[0]);
        let e_v = cross3(if k > 0.0 { d_pose } else { mul3(d_pose, -1.0) }, e_u);
        let z_apex_loc = -cone.r0 / k;
        let apex_w = add3(cone.pose.origin, mul3(d_pose, s * z_apex_loc));
        let e_z = if k > 0.0 { d_pose } else { mul3(d_pose, -1.0) };
        let m = k.abs();
        let zeta0_w = s * cone.r0 / m;
        let zeta1_w = s * cone.r1 / m;
        let zlo = zeta0_w.min(zeta1_w).max(0.0);
        let zhi = zeta0_w.max(zeta1_w);
        Some(Self {
            apex_w,
            e_z,
            e_u,
            e_v,
            m,
            zeta_lo_w: zlo,
            zeta_hi_w: zhi,
            has_sharp_apex: cone.r0 <= 0.0 || cone.r1 <= 0.0,
        })
    }
}

fn intersect_cone_cyl(
    sa: &Arc<dyn Surface3>,
    cone: &Cone3,
    sb: &Arc<dyn Surface3>,
    cyl: &Cylinder3,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let Some(cc) = ConeCanonical::from_cone(cone) else {
        if cone.h <= 0.0 || cone.pose.scale <= 0.0 || (cone.r0 <= 0.0 && cone.r1 <= 0.0) {
            return Ok(SsiResult::Disjoint);
        }
        let eq_cyl = Cylinder3::circular(cone.pose, 0.5 * (cone.r0 + cone.r1), 0.0, cone.h, cone.inward);
        return intersect_cyl_cyl(sa, &eq_cyl, sb, cyl, bounds, tol);
    };

    let rc_w = cyl.pose.scale * 0.5 * (cyl.rx + cyl.ry);
    if rc_w <= 0.0 || cyl.pose.scale <= 0.0 {
        return Ok(SsiResult::Disjoint);
    }
    let ax_cone = AxialSpec::from_cone(cone);
    let ax_cyl = AxialSpec::from_cylinder(cyl, bounds, tol);
    if ax_cyl.zhi <= ax_cyl.zlo {
        return Ok(SsiResult::Disjoint);
    }

    let r_scale = rc_w.max(cone.pose.scale * cone.r0.max(cone.r1)).max(1e-30);
    let c_origin = if bounds.is_empty() {
        mul3(add3(cone.pose.apply([0.0, 0.0, 0.5 * cone.h]), cyl.pose.origin), 0.5)
    } else {
        bounds.center()
    };
    let frame = NormFrame::new(c_origin, r_scale);
    let apex_n = frame.to_norm(cc.apex_w);
    let q_cone = QuadMat4::from_cone(apex_n, cc.e_z, cc.m);
    let q_cyl = QuadMat4::from_cylinder(frame.to_norm(cyl.pose.origin), ax_cyl.dir, rc_w / frame.scale);

    if let Some(planes) = find_pencil_plane_pair(&q_cone, &q_cyl, &frame) {
        return run_reducible_planes(planes, sa.as_ref(), &ax_cone, sb.as_ref(), &ax_cyl, bounds, tol);
    }

    solve_cone_ray_quadric(
        sa,
        &cc,
        &ax_cone,
        sb,
        &q_cone,
        &q_cyl,
        &ax_cyl,
        None,
        &frame,
        bounds,
        tol,
    )
}

fn intersect_cone_cone(
    sa: &Arc<dyn Surface3>,
    k1: &Cone3,
    sb: &Arc<dyn Surface3>,
    k2: &Cone3,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let cc1_opt = ConeCanonical::from_cone(k1);
    let cc2_opt = ConeCanonical::from_cone(k2);
    match (cc1_opt, cc2_opt) {
        (None, None) => {
            if k1.h <= 0.0 || k2.h <= 0.0 || k1.pose.scale <= 0.0 || k2.pose.scale <= 0.0 {
                return Ok(SsiResult::Disjoint);
            }
            let c1 = Cylinder3::circular(k1.pose, 0.5 * (k1.r0 + k1.r1), 0.0, k1.h, k1.inward);
            let c2 = Cylinder3::circular(k2.pose, 0.5 * (k2.r0 + k2.r1), 0.0, k2.h, k2.inward);
            intersect_cyl_cyl(sa, &c1, sb, &c2, bounds, tol)
        }
        (Some(cc1), None) => {
            if k2.h <= 0.0 || k2.pose.scale <= 0.0 || (k2.r0 <= 0.0 && k2.r1 <= 0.0) {
                return Ok(SsiResult::Disjoint);
            }
            let c2 = Cylinder3::circular(k2.pose, 0.5 * (k2.r0 + k2.r1), 0.0, k2.h, k2.inward);
            let _ = cc1;
            intersect_cone_cyl(sa, k1, sb, &c2, bounds, tol)
        }
        (None, Some(cc2)) => {
            if k1.h <= 0.0 || k1.pose.scale <= 0.0 || (k1.r0 <= 0.0 && k1.r1 <= 0.0) {
                return Ok(SsiResult::Disjoint);
            }
            let c1 = Cylinder3::circular(k1.pose, 0.5 * (k1.r0 + k1.r1), 0.0, k1.h, k1.inward);
            let _ = cc2;
            intersect_cone_cyl(sb, k2, sa, &c1, bounds, tol)
        }
        (Some(cc1), Some(cc2)) => {
            let ax1 = AxialSpec::from_cone(k1);
            let ax2 = AxialSpec::from_cone(k2);
            let r_scale = (k1.pose.scale * k1.r0.max(k1.r1))
                .max(k2.pose.scale * k2.r0.max(k2.r1))
                .max(1e-30);
            let c_origin = if bounds.is_empty() {
                mul3(add3(k1.pose.apply([0.0, 0.0, 0.5 * k1.h]), k2.pose.apply([0.0, 0.0, 0.5 * k2.h])), 0.5)
            } else {
                bounds.center()
            };
            let frame = NormFrame::new(c_origin, r_scale);
            let q1 = QuadMat4::from_cone(frame.to_norm(cc1.apex_w), cc1.e_z, cc1.m);
            let q2 = QuadMat4::from_cone(frame.to_norm(cc2.apex_w), cc2.e_z, cc2.m);

            if let Some(planes) = find_pencil_plane_pair(&q1, &q2, &frame) {
                return run_reducible_planes(planes, sa.as_ref(), &ax1, sb.as_ref(), &ax2, bounds, tol);
            }

            solve_cone_ray_quadric(
                sa,
                &cc1,
                &ax1,
                sb,
                &q1,
                &q2,
                &ax2,
                Some(&cc2),
                &frame,
                bounds,
                tol,
            )
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_cone_ray_quadric(
    sa: &Arc<dyn Surface3>,
    cc: &ConeCanonical,
    ax1: &AxialSpec,
    sb: &Arc<dyn Surface3>,
    q1: &QuadMat4,
    q2: &QuadMat4,
    ax2: &AxialSpec,
    cc2_opt: Option<&ConeCanonical>,
    frame: &NormFrame,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let tol_n = tol / frame.scale;
    let apex1 = frame.to_norm(cc.apex_w);
    let zeta_lo = cc.zeta_lo_w / frame.scale;
    let zeta_hi = cc.zeta_hi_w / frame.scale;
    let z2_lo = ax2.zlo * ax2.scale / frame.scale;
    let z2_hi = ax2.zhi * ax2.scale / frame.scale;
    let o2_n = frame.to_norm(ax2.origin);
    let d2_n = ax2.dir;

    // Sharp apex contact check on cone 1 and optional cone 2.
    if cc.has_sharp_apex
        && sb.signed_distance(cc.apex_w).abs() <= tol
        && ax2.contains(cc.apex_w, tol)
        && in_bounds_pad(bounds, cc.apex_w, tol)
    {
        return Err(GeomError(
            "undecidable grazing contact at sharp cone apex within tolerance".into(),
        ));
    }
    if let Some(cc2) = cc2_opt {
        if cc2.has_sharp_apex
            && sa.signed_distance(cc2.apex_w).abs() <= tol
            && ax1.contains(cc2.apex_w, tol)
            && in_bounds_pad(bounds, cc2.apex_w, tol)
        {
            return Err(GeomError(
                "undecidable grazing contact at sharp cone apex within tolerance".into(),
            ));
        }
        // Co-apical cones (v1 == v2 within tol_n): intersection is up to 4 straight rays along alpha(th) == 0.
        if norm3(sub3(cc.apex_w, cc2.apex_w)) <= tol {
            return solve_coapical_cones(cc, ax1, sb, ax2, cc2, frame, bounds, tol);
        }
    }

    let g0 = cc.e_z;
    let gc = mul3(cc.e_u, cc.m);
    let gs = mul3(cc.e_v, cc.m);

    let gamma0 = q2.eval(apex1);
    let h1 = q2.grad_half(apex1);
    let beta_t = Trig1 { c0: dot3(h1, g0), c1: dot3(h1, gc), s1: dot3(h1, gs) };

    let w0 = q2.mul_a(g0);
    let wc = q2.mul_a(gc);
    let ws = q2.mul_a(gs);
    let alpha_t = Trig2 {
        c0: dot3(g0, w0) + 0.5 * (dot3(gc, wc) + dot3(gs, ws)),
        c1: 2.0 * dot3(g0, wc),
        s1: 2.0 * dot3(g0, ws),
        c2: 0.5 * (dot3(gc, wc) - dot3(gs, ws)),
        s2: dot3(gc, ws),
    };

    let b2 = beta_t.square();
    let delta_t = Trig2 {
        c0: b2.c0 - gamma0 * alpha_t.c0,
        c1: b2.c1 - gamma0 * alpha_t.c1,
        s1: b2.s1 - gamma0 * alpha_t.s1,
        c2: b2.c2 - gamma0 * alpha_t.c2,
        s2: b2.s2 - gamma0 * alpha_t.s2,
    };

    // Coaxial degenerate check (alpha, beta constant): handled by coaxial SSI, emit Circle3s if called directly.
    if alpha_t.c1.abs() + alpha_t.s1.abs() + alpha_t.c2.abs() + alpha_t.s2.abs() <= 1e-12
        && beta_t.c1.abs() + beta_t.s1.abs() <= 1e-12
    {
        return solve_constant_cone_quadric(cc, alpha_t.c0, beta_t.c0, gamma0, zeta_lo, zeta_hi, sb, ax2, frame, bounds, tol);
    }

    let curv_data = Arc::new(QuadCurvData { frame: *frame, q1: *q1, q2: *q2 });
    let eval_g = |th: f64| -> V3 {
        let (s, c) = th.sin_cos();
        add3(g0, add3(mul3(gc, c), mul3(gs, s)))
    };
    let z2_of_pt = |q: V3| -> f64 { dot3(sub3(q, o2_n), d2_n) };

    // Shared-generatrix check where alpha(theta) == 0 and beta(theta) == 0 and |gamma0| <= tol.
    let alpha_roots = alpha_t.solve_roots();
    for &th in &alpha_roots {
        if beta_t.eval(th).abs() <= 1e-9 && gamma0.abs() <= tol_n {
            let g = eval_g(th);
            let z_mid = 0.5 * (zeta_lo + zeta_hi);
            let p_mid_w = frame.to_world(add3(apex1, mul3(g, z_mid)));
            if sb.signed_distance(p_mid_w).abs() <= tol && ax2.contains(p_mid_w, tol) && in_bounds_pad(bounds, p_mid_w, tol)
            {
                let na = sa.normal(p_mid_w);
                let nb = sb.normal(p_mid_w);
                if norm3(cross3(na, nb)) <= 1e-6 {
                    return Err(GeomError(
                        "undecidable shared tangent generatrix between cone and quadric within tolerance".into(),
                    ));
                }
            }
        }
    }

    // Apex lies on Q2 (gamma0 == 0): rational branch zeta(theta) = -2 * beta(theta) / alpha(theta).
    if gamma0.abs() <= 1e-13 {
        return solve_cone_apex_on_q2(
            sa, sb, &curv_data, apex1, g0, gc, gs, &alpha_t, &beta_t, zeta_lo, zeta_hi, z2_lo, z2_hi, o2_n, d2_n,
            bounds, tol, tol_n,
        );
    }

    // Algebraic tangency / shallow-oval / near-miss check at every critical point of Delta'(theta) == 0.
    for th in delta_t.deriv_trig().solve_roots() {
        let a_v = alpha_t.eval(th);
        let b_v = beta_t.eval(th);
        let g = eval_g(th);
        if a_v.abs() > 1e-10 {
            let zm = -b_v / a_v;
            let qm = add3(apex1, mul3(g, zm));
            let pm_w = frame.to_world(qm);
            let z2m = z2_of_pt(qm);
            if zm >= zeta_lo - tol_n
                && zm <= zeta_hi + tol_n
                && z2m >= z2_lo - tol_n
                && z2m <= z2_hi + tol_n
                && in_bounds_pad(bounds, pm_w, tol)
                && sb.signed_distance(pm_w).abs() <= tol
            {
                return Err(GeomError(
                    "undecidable grazing tangency between cone and quadric within tolerance".into(),
                ));
            }
        } else if b_v.abs() <= 1e-9 {
            let zm = 0.5 * (zeta_lo + zeta_hi);
            let pm_w = frame.to_world(add3(apex1, mul3(g, zm)));
            if sb.signed_distance(pm_w).abs() <= tol && ax2.contains(pm_w, tol) && in_bounds_pad(bounds, pm_w, tol) {
                return Err(GeomError(
                    "undecidable parallel-generatrix grazing tangency between cone and quadric within tolerance".into(),
                ));
            }
        }
    }

    // Solve all boundary breakpoints in [0, TAU).
    let delta_roots = delta_t.solve_roots();
    let mut bpts = vec![0.0_f64, TAU];
    bpts.extend(delta_roots.iter().copied());
    bpts.extend(alpha_roots.iter().copied());

    // Cone-1 cap crossings: alpha * z_cap^2 + 2 * beta * z_cap + gamma0 == 0.
    let make_zeta_cap_trig = |z_cap: f64| -> Trig2 {
        let z2 = z_cap * z_cap;
        Trig2 {
            c0: alpha_t.c0 * z2 + 2.0 * beta_t.c0 * z_cap + gamma0,
            c1: alpha_t.c1 * z2 + 2.0 * beta_t.c1 * z_cap,
            s1: alpha_t.s1 * z2 + 2.0 * beta_t.s1 * z_cap,
            c2: alpha_t.c2 * z2,
            s2: alpha_t.s2 * z2,
        }
    };
    let mut cap_trig_checks: Vec<(bool, f64, Trig2)> = Vec::with_capacity(4);
    for &z_cap in &[zeta_lo, zeta_hi] {
        let t2 = make_zeta_cap_trig(z_cap);
        bpts.extend(t2.solve_roots());
        cap_trig_checks.push((true, z_cap, t2));
    }

    // Surface-2 cap crossings: z2(apex1 + zeta * g) = z2_cap => zeta * L1(th) = L0.
    let l1_t = Trig1 { c0: dot3(g0, d2_n), c1: dot3(gc, d2_n), s1: dot3(gs, d2_n) };
    let l1_sq = l1_t.square();
    let l1_beta = Trig2 {
        c0: beta_t.c0 * l1_t.c0 + 0.5 * (beta_t.c1 * l1_t.c1 + beta_t.s1 * l1_t.s1),
        c1: beta_t.c0 * l1_t.c1 + beta_t.c1 * l1_t.c0,
        s1: beta_t.c0 * l1_t.s1 + beta_t.s1 * l1_t.c0,
        c2: 0.5 * (beta_t.c1 * l1_t.c1 - beta_t.s1 * l1_t.s1),
        s2: 0.5 * (beta_t.c1 * l1_t.s1 + beta_t.s1 * l1_t.c1),
    };
    bpts.extend(Trig2 { c0: l1_t.c0, c1: l1_t.c1, s1: l1_t.s1, c2: 0.0, s2: 0.0 }.solve_roots());

    let z2_apex = dot3(sub3(apex1, o2_n), d2_n);
    for &z_cap in &[z2_lo, z2_hi] {
        let l0 = z_cap - z2_apex;
        let t2 = Trig2 {
            c0: alpha_t.c0 * l0 * l0 + 2.0 * l0 * l1_beta.c0 + gamma0 * l1_sq.c0,
            c1: alpha_t.c1 * l0 * l0 + 2.0 * l0 * l1_beta.c1 + gamma0 * l1_sq.c1,
            s1: alpha_t.s1 * l0 * l0 + 2.0 * l0 * l1_beta.s1 + gamma0 * l1_sq.s1,
            c2: alpha_t.c2 * l0 * l0 + 2.0 * l0 * l1_beta.c2 + gamma0 * l1_sq.c2,
            s2: alpha_t.s2 * l0 * l0 + 2.0 * l0 * l1_beta.s2 + gamma0 * l1_sq.s2,
        };
        bpts.extend(t2.solve_roots());
        cap_trig_checks.push((false, z_cap, t2));
    }

    // Cap-rim extremum grazing check.
    let eval_zeta_sign = |th: f64, sign: i8| -> Option<f64> {
        let d = delta_t.eval(th);
        if d < 0.0 {
            return None;
        }
        let sd = d.sqrt();
        let a = alpha_t.eval(th);
        let b = beta_t.eval(th);
        let s = sign as f64;
        if s * b >= 0.0 {
            let denom = s * b + sd;
            if denom.abs() <= 1e-30 {
                None
            } else {
                Some((-s * gamma0) / denom)
            }
        } else if a.abs() <= 1e-30 {
            None
        } else {
            Some((-b + s * sd) / a)
        }
    };

    for (is_z1, z_cap, trig) in &cap_trig_checks {
        for th in trig.deriv_trig().solve_roots() {
            for sign in [1i8, -1i8] {
                let Some(z1v) = eval_zeta_sign(th, sign) else {
                    continue;
                };
                if !z1v.is_finite() {
                    continue;
                }
                let q = add3(apex1, mul3(eval_g(th), z1v));
                let z2v = z2_of_pt(q);
                let (val, other_ok) = if *is_z1 {
                    (z1v, z2v >= z2_lo - tol_n && z2v <= z2_hi + tol_n)
                } else {
                    (z2v, z1v >= zeta_lo - tol_n && z1v <= zeta_hi + tol_n)
                };
                if (val - z_cap).abs() <= tol_n && other_ok && in_bounds_pad(bounds, frame.to_world(q), tol) {
                    return Err(GeomError(
                        "undecidable cap-rim grazing tangency between cone and quadric within tolerance".into(),
                    ));
                }
            }
        }
    }

    bpts.sort_by(f64::total_cmp);
    let mut clean_bpts = Vec::with_capacity(bpts.len());
    for &b in &bpts {
        if clean_bpts.last().is_none_or(|&prev: &f64| (b - prev).abs() > 1e-11) {
            clean_bpts.push(b);
        }
    }
    if clean_bpts.len() >= 2 && (clean_bpts.last().unwrap() - TAU).abs() > 1e-11 {
        clean_bpts.push(TAU);
    } else if let Some(last) = clean_bpts.last_mut() {
        *last = TAU;
    }

    let is_fold_angle = |th: f64| -> bool { delta_roots.iter().any(|&r| angle_dist(r, th) <= 1e-9) };

    // Collect valid subintervals separately for sign = +1 and sign = -1.
    let mut raw_pieces = [Vec::<(f64, f64)>::new(), Vec::<(f64, f64)>::new()];
    for w in clean_bpts.windows(2) {
        if w[1] - w[0] <= 1e-11 {
            continue;
        }
        let tm = 0.5 * (w[0] + w[1]);
        if delta_t.eval(tm) <= 0.0 {
            continue;
        }
        let g = eval_g(tm);
        for (si, &sign) in [1i8, -1i8].iter().enumerate() {
            let Some(z1v) = eval_zeta_sign(tm, sign) else {
                continue;
            };
            if z1v < zeta_lo || z1v > zeta_hi {
                continue;
            }
            let z2v = z2_of_pt(add3(apex1, mul3(g, z1v)));
            if z2v >= z2_lo && z2v <= z2_hi {
                raw_pieces[si].push((w[0], w[1]));
            }
        }
    }

    // Merge contiguous pieces per sign, wrapping cleanly across 0 <-> TAU when not broken at a fold.
    #[derive(Clone, Copy, Debug)]
    struct ArcPiece {
        sign: i8,
        a: f64,
        b: f64,
        fold_a: bool,
        fold_b: bool,
        used: bool,
    }
    let mut pieces: Vec<ArcPiece> = Vec::new();
    for (si, &sign) in [1i8, -1i8].iter().enumerate() {
        let mut merged = merge_contiguous_intervals(std::mem::take(&mut raw_pieces[si]));
        if merged.len() >= 2
            && merged[0].0.abs() <= 1e-11
            && (merged.last().unwrap().1 - TAU).abs() <= 1e-11
            && !is_fold_angle(0.0)
        {
            let last = merged.pop().unwrap();
            merged[0].0 = last.0 - TAU;
        }
        for (a, b) in merged {
            if b - a <= 1e-11 {
                continue;
            }
            let full = (b - a - TAU).abs() <= 1e-11;
            pieces.push(ArcPiece {
                sign,
                a,
                b,
                fold_a: !full && is_fold_angle(a),
                fold_b: !full && is_fold_angle(b),
                used: false,
            });
        }
    }

    let mut out = Vec::new();
    // 1. Fuse closed two-fold loops where +1 and -1 share BOTH fold endpoints.
    for i in 0..pieces.len() {
        if pieces[i].used || !pieces[i].fold_a || !pieces[i].fold_b {
            continue;
        }
        for j in (i + 1)..pieces.len() {
            if pieces[j].used || pieces[j].sign == pieces[i].sign || !pieces[j].fold_a || !pieces[j].fold_b {
                continue;
            }
            if angle_dist(pieces[i].a, pieces[j].a) <= 1e-9
                && angle_dist(pieces[i].b, pieces[j].b) <= 1e-9
                && (pieces[i].b - pieces[i].a) < TAU - 1e-6
            {
                pieces[i].used = true;
                pieces[j].used = true;
                let th_a = pieces[i].a;
                let th_b = pieces[i].b;
                let th_mid = 0.5 * (th_a + th_b);
                let th_half = 0.5 * (th_b - th_a);
                let u0 = (0.5 * th_half).tan();
                let p4 = delta_t.to_u_poly(th_mid);
                // Factor (u0^2 - u^2) * (q2 u^2 + q1 u + q0) from a4 u^4 + a3 u^3 + a2 u^2 + a1 u + a0.
                let q2_c = -p4[4];
                let q1_c = -p4[3];
                let q0_c = 0.5 * (-(p4[2] + p4[4] * u0 * u0) + p4[0] / (u0 * u0).max(1e-30));
                let branch = Arc::new(ConeTwoFoldBranch {
                    curv: curv_data.clone(),
                    apex1,
                    g0,
                    gc,
                    gs,
                    alpha_t,
                    beta_t,
                    gamma0,
                    theta_ref: th_mid,
                    u0,
                    q_coef: [q0_c, q1_c, q2_c],
                });
                push_branch_curve(&mut out, sa, sb, branch, 0.0, TAU, true);
                break;
            }
        }
    }

    // 2. Fuse open one-fold arcs where +1 and -1 meet smoothly at ONE simple fold angle.
    for i in 0..pieces.len() {
        if pieces[i].used || (pieces[i].fold_a == pieces[i].fold_b) {
            continue;
        }
        let fold_i = if pieces[i].fold_a { pieces[i].a } else { pieces[i].b };
        let other_i = if pieces[i].fold_a { pieces[i].b } else { pieces[i].a };
        let above_i = pieces[i].fold_a;
        for j in (i + 1)..pieces.len() {
            if pieces[j].used || pieces[j].sign == pieces[i].sign || (pieces[j].fold_a == pieces[j].fold_b) {
                continue;
            }
            let fold_j = if pieces[j].fold_a { pieces[j].a } else { pieces[j].b };
            let other_j = if pieces[j].fold_a { pieces[j].b } else { pieces[j].a };
            let above_j = pieces[j].fold_a;
            if above_i == above_j && angle_dist(fold_i, fold_j) <= 1e-9 {
                pieces[i].used = true;
                pieces[j].used = true;
                let (end_pos, end_neg) = if pieces[i].sign > 0 { (other_i, other_j) } else { (other_j, other_i) };
                let th_fold = fold_i;
                // Rebase ends monotonically relative to th_fold so both lie within (-PI, PI) of th_mid.
                let d_pos = if above_i {
                    (end_pos - th_fold).rem_euclid(TAU)
                } else {
                    -((th_fold - end_pos).rem_euclid(TAU))
                };
                let d_neg = if above_i {
                    (end_neg - th_fold).rem_euclid(TAU)
                } else {
                    -((th_fold - end_neg).rem_euclid(TAU))
                };
                let th_a = th_fold + d_pos.min(d_neg).min(0.0);
                let th_b = th_fold + d_pos.max(d_neg).max(0.0);
                let th_span = th_b - th_a;
                if th_span < TAU - 0.1 {
                    let th_ref = (0.5 * (th_a + th_b)).rem_euclid(TAU);
                    let to_u = |th: f64| -> f64 {
                        let d = (th - th_ref + PI).rem_euclid(TAU) - PI;
                        (0.5 * d).tan()
                    };
                    let u_f = to_u(th_fold);
                    let u_p = to_u(th_fold + d_pos);
                    let u_n = to_u(th_fold + d_neg);
                    let p4 = delta_t.to_u_poly(th_ref);
                    let q3_c = p4[4];
                    let q2_c = p4[3] + u_f * q3_c;
                    let q1_c = p4[2] + u_f * q2_c;
                    let q0_c = p4[1] + u_f * q1_c;
                    let dir_sign = if above_i { 1.0 } else { -1.0 };
                    let t_lo = -((dir_sign * (u_n - u_f)).max(0.0).sqrt());
                    let t_hi = (dir_sign * (u_p - u_f)).max(0.0).sqrt();
                    let branch = Arc::new(ConeOneFoldBranch {
                        curv: curv_data.clone(),
                        apex1,
                        g0,
                        gc,
                        gs,
                        alpha_t,
                        beta_t,
                        gamma0,
                        theta_ref: th_ref,
                        u_fold: u_f,
                        dir_sign,
                        q_coef: [q0_c, q1_c, q2_c, q3_c],
                    });
                    push_branch_curve(&mut out, sa, sb, branch, t_lo, t_hi, false);
                    break;
                } else {
                    // Undo used flags if arc spanned nearly full circle; emit smoothly split pieces below.
                    pieces[i].used = false;
                    pieces[j].used = false;
                }
            }
        }
    }

    // 3. Emit any remaining unfolded (or nearly-full-circle) intervals directly.
    for p in pieces {
        if p.used {
            continue;
        }
        let branch = Arc::new(ConeOpenBranch {
            curv: curv_data.clone(),
            apex1,
            g0,
            gc,
            gs,
            alpha_t,
            beta_t,
            gamma0,
            delta_t,
            sign: p.sign as f64,
        });
        let is_closed = (p.b - p.a - TAU).abs() <= 1e-11;
        push_branch_curve(&mut out, sa, sb, branch, p.a, p.b, is_closed);
    }

    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

#[allow(clippy::too_many_arguments)]
fn solve_cone_apex_on_q2(
    sa: &Arc<dyn Surface3>,
    sb: &Arc<dyn Surface3>,
    curv: &Arc<QuadCurvData>,
    apex1: V3,
    g0: V3,
    gc: V3,
    gs: V3,
    alpha_t: &Trig2,
    beta_t: &Trig1,
    zeta_lo: f64,
    zeta_hi: f64,
    z2_lo: f64,
    z2_hi: f64,
    o2_n: V3,
    d2_n: V3,
    bounds: Aabb,
    tol: f64,
    tol_n: f64,
) -> GeomResult<SsiResult> {
    let mut bpts = vec![0.0_f64, TAU];
    let alpha_roots = alpha_t.solve_roots();
    bpts.extend(alpha_roots.iter().copied());
    for &zc in &[zeta_lo, zeta_hi] {
        let t2 = Trig2 {
            c0: alpha_t.c0 * zc + 2.0 * beta_t.c0,
            c1: alpha_t.c1 * zc + 2.0 * beta_t.c1,
            s1: alpha_t.s1 * zc + 2.0 * beta_t.s1,
            c2: alpha_t.c2 * zc,
            s2: alpha_t.s2 * zc,
        };
        bpts.extend(t2.solve_roots());
    }
    let l1_t = Trig1 { c0: dot3(g0, d2_n), c1: dot3(gc, d2_n), s1: dot3(gs, d2_n) };
    let z2_apex = dot3(sub3(apex1, o2_n), d2_n);
    for &zc in &[z2_lo, z2_hi] {
        let l0 = zc - z2_apex;
        // -2 * beta(th) / alpha(th) * L1(th) = l0 => l0 * alpha(th) + 2 * beta(th) * L1(th) = 0
        let t2 = Trig2 {
            c0: l0 * alpha_t.c0 + 2.0 * (beta_t.c0 * l1_t.c0 + 0.5 * (beta_t.c1 * l1_t.c1 + beta_t.s1 * l1_t.s1)),
            c1: l0 * alpha_t.c1 + 2.0 * (beta_t.c0 * l1_t.c1 + beta_t.c1 * l1_t.c0),
            s1: l0 * alpha_t.s1 + 2.0 * (beta_t.c0 * l1_t.s1 + beta_t.s1 * l1_t.c0),
            c2: l0 * alpha_t.c2 + (beta_t.c1 * l1_t.c1 - beta_t.s1 * l1_t.s1),
            s2: l0 * alpha_t.s2 + (beta_t.c1 * l1_t.s1 + beta_t.s1 * l1_t.c1),
        };
        bpts.extend(t2.solve_roots());
    }
    bpts.sort_by(f64::total_cmp);
    dedup_sorted(&mut bpts, 1e-11);

    let mut valid = Vec::new();
    for w in bpts.windows(2) {
        if w[1] - w[0] <= 1e-11 {
            continue;
        }
        let tm = 0.5 * (w[0] + w[1]);
        let a = alpha_t.eval(tm);
        if a.abs() <= 1e-12 {
            continue;
        }
        let z1v = -2.0 * beta_t.eval(tm) / a;
        if z1v < zeta_lo || z1v > zeta_hi {
            continue;
        }
        let (s, c) = tm.sin_cos();
        let g = add3(g0, add3(mul3(gc, c), mul3(gs, s)));
        let z2v = dot3(sub3(add3(apex1, mul3(g, z1v)), o2_n), d2_n);
        if z2v >= z2_lo && z2v <= z2_hi {
            valid.push((w[0], w[1]));
        }
    }
    let ivs = merge_periodic_intervals(valid);
    let _ = (bounds, tol, tol_n);
    let branch = Arc::new(ConeApexRationalBranch { curv: curv.clone(), apex1, g0, gc, gs, alpha_t: *alpha_t, beta_t: *beta_t });
    let mut out = Vec::new();
    for (t0, t1) in ivs {
        let is_closed = (t1 - t0 - TAU).abs() <= 1e-11;
        push_branch_curve(&mut out, sa, sb, branch.clone(), t0, t1, is_closed);
    }
    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

#[allow(clippy::too_many_arguments)]
fn solve_coapical_cones(
    cc1: &ConeCanonical,
    ax1: &AxialSpec,
    sb: &Arc<dyn Surface3>,
    ax2: &AxialSpec,
    cc2: &ConeCanonical,
    frame: &NormFrame,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let apex_w = mul3(add3(cc1.apex_w, cc2.apex_w), 0.5);
    let g0 = cc1.e_z;
    let gc = mul3(cc1.e_u, cc1.m);
    let gs = mul3(cc1.e_v, cc1.m);
    let q2_mat = QuadMat4::from_cone(frame.to_norm(cc2.apex_w), cc2.e_z, cc2.m);
    let w0 = q2_mat.mul_a(g0);
    let wc = q2_mat.mul_a(gc);
    let ws = q2_mat.mul_a(gs);
    let alpha_t = Trig2 {
        c0: dot3(g0, w0) + 0.5 * (dot3(gc, wc) + dot3(gs, ws)),
        c1: 2.0 * dot3(g0, wc),
        s1: 2.0 * dot3(g0, ws),
        c2: 0.5 * (dot3(gc, wc) - dot3(gs, ws)),
        s2: dot3(gc, ws),
    };
    if alpha_t.max_coef() <= 1e-12 {
        return Ok(SsiResult::Coincident);
    }
    for th in alpha_t.deriv_trig().solve_roots() {
        let (s, c) = th.sin_cos();
        let g = add3(g0, add3(mul3(gc, c), mul3(gs, s)));
        let dir = unit3(g);
        let zm = 0.5 * (cc1.zeta_lo_w + cc1.zeta_hi_w);
        let p_mid = add3(apex_w, mul3(g, zm));
        if sb.signed_distance(p_mid).abs() <= tol
            && ax1.contains(p_mid, tol)
            && ax2.contains(p_mid, tol)
            && in_bounds_pad(bounds, p_mid, tol)
        {
            let _ = dir;
            return Err(GeomError(
                "undecidable co-apical tangent generatrix between cones within tolerance".into(),
            ));
        }
    }
    let mut out = Vec::new();
    for th in alpha_t.solve_roots() {
        let (s, c) = th.sin_cos();
        let g = add3(g0, add3(mul3(gc, c), mul3(gs, s)));
        let gn = norm3(g);
        let dir = mul3(g, 1.0 / gn);
        let t_a0 = cc1.zeta_lo_w * gn;
        let t_a1 = cc1.zeta_hi_w * gn;
        let dz2 = dot3(dir, ax2.dir) / ax2.scale;
        if dz2.abs() <= 1e-12 {
            continue;
        }
        let z2_0 = ax2.z_local(apex_w);
        let t_b0 = (ax2.zlo - z2_0) / dz2;
        let t_b1 = (ax2.zhi - z2_0) / dz2;
        let lo = t_a0.max(t_b0.min(t_b1));
        let hi = t_a1.min(t_b0.max(t_b1));
        if hi > lo + 1e-13 * frame.scale {
            out.push(CreaseGeom::Analytic {
                curve: Arc::new(Line3 { p0: apex_w, dir }),
                t0: lo,
                t1: hi,
            });
        }
    }
    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

#[allow(clippy::too_many_arguments)]
fn solve_constant_cone_quadric(
    cc: &ConeCanonical,
    a: f64,
    b: f64,
    g0: f64,
    zeta_lo: f64,
    zeta_hi: f64,
    sb: &Arc<dyn Surface3>,
    ax2: &AxialSpec,
    frame: &NormFrame,
    bounds: Aabb,
    tol: f64,
) -> GeomResult<SsiResult> {
    let tol_n = tol / frame.scale;
    let d = b * b - a * g0;
    if d.abs() <= tol_n * tol_n && a.abs() > 1e-12 {
        let z = (-b / a).clamp(zeta_lo, zeta_hi);
        let pt = add3(cc.apex_w, mul3(cc.e_z, z * frame.scale));
        if in_bounds_pad(bounds, pt, tol) && sb.signed_distance(pt).abs() <= tol {
            return Err(GeomError(
                "undecidable coaxial tangent circle between cone and quadric within tolerance".into(),
            ));
        }
    }
    if d < 0.0 {
        return Ok(SsiResult::Disjoint);
    }
    let sd = d.sqrt();
    let mut out = Vec::new();
    let (u, v) = ortho_basis(cc.e_z);
    for s in [-1.0_f64, 1.0_f64] {
        let z = if a.abs() > 1e-12 {
            (-b + s * sd) / a
        } else if b.abs() > 1e-12 && s > 0.0 {
            -g0 / (2.0 * b)
        } else {
            continue;
        };
        if z < zeta_lo - tol_n || z > zeta_hi + tol_n {
            continue;
        }
        let z_w = z * frame.scale;
        let center_w = add3(cc.apex_w, mul3(cc.e_z, z_w));
        let r_w = cc.m * z_w;
        if r_w <= tol {
            continue;
        }
        let sample_w = add3(center_w, mul3(u, r_w));
        if !ax2.contains(sample_w, tol) {
            continue;
        }
        if ((z - zeta_lo).abs() <= tol_n || (z - zeta_hi).abs() <= tol_n) && in_bounds_pad(bounds, sample_w, tol) {
            return Err(GeomError(
                "undecidable coaxial cap-rim tangency between cone and quadric within tolerance".into(),
            ));
        }
        out.push(CreaseGeom::Analytic {
            curve: Arc::new(Circle3 { center: center_w, u, v, r: r_w }),
            t0: 0.0,
            t1: TAU,
        });
    }
    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

// ---- Cone Branch Evaluators ---------------------------------------------------------------------------------

#[inline]
fn solve_zeta_and_deriv(
    (a, da): (f64, f64),
    (b, db): (f64, f64),
    gamma0: f64,
    (signed_sqrt_delta, d_sqrt_delta): (f64, f64),
    prefer_citardauq_pos: bool,
) -> (f64, f64) {
    // Computes z = (-b + signed_sqrt_delta) / a and dz/dt without 0/0 cancellation near a = 0 or D = 0.
    let use_cit = if prefer_citardauq_pos {
        signed_sqrt_delta * b >= 0.0
    } else {
        b * b > 0.0 && signed_sqrt_delta * b >= 0.0
    };
    if use_cit {
        let denom = b + signed_sqrt_delta;
        if denom.abs() > 1e-30 {
            let ddenom = db + d_sqrt_delta;
            let z = -gamma0 / denom;
            let dz = gamma0 * ddenom / (denom * denom);
            return (z, dz);
        }
    }
    if a.abs() > 1e-30 {
        let num = -b + signed_sqrt_delta;
        let dnum = -db + d_sqrt_delta;
        let z = num / a;
        let dz = (dnum * a - num * da) / (a * a);
        (z, dz)
    } else if b.abs() > 1e-30 {
        let z = -gamma0 / (2.0 * b);
        let dz = gamma0 * db / (2.0 * b * b);
        (z, dz)
    } else {
        (0.0, 0.0)
    }
}

fn eval_cone_theta_coeffs(
    alpha_t: &Trig2,
    beta_t: &Trig1,
    th: f64,
    dth_dt: f64,
) -> (f64, f64, f64, f64) {
    let a = alpha_t.eval(th);
    let da = alpha_t.deriv_val(th) * dth_dt;
    let b = beta_t.eval(th);
    let db = beta_t.deriv(th) * dth_dt;
    (a, da, b, db)
}

#[derive(Clone, Debug)]
struct ConeOpenBranch {
    curv: Arc<QuadCurvData>,
    apex1: V3,
    g0: V3,
    gc: V3,
    gs: V3,
    alpha_t: Trig2,
    beta_t: Trig1,
    gamma0: f64,
    delta_t: Trig2,
    sign: f64,
}

impl QuadricBranch for ConeOpenBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let g = add3(self.g0, add3(mul3(self.gc, ct), mul3(self.gs, st)));
        let dg = add3(mul3(self.gc, -st), mul3(self.gs, ct));
        let (a, da, b, db) = eval_cone_theta_coeffs(&self.alpha_t, &self.beta_t, t, 1.0);
        let d = self.delta_t.eval(t).max(0.0);
        let sd = d.sqrt();
        let dd = self.delta_t.deriv_val(t);
        let ssd = self.sign * sd;
        let d_ssd = if sd > 1e-30 { self.sign * 0.5 * dd / sd } else { 0.0 };
        let (z, dz) = solve_zeta_and_deriv((a, da), (b, db), self.gamma0, (ssd, d_ssd), true);
        let q = add3(self.apex1, mul3(g, z));
        let dq = add3(mul3(g, dz), mul3(dg, z));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[derive(Clone, Debug)]
struct ConeTwoFoldBranch {
    curv: Arc<QuadCurvData>,
    apex1: V3,
    g0: V3,
    gc: V3,
    gs: V3,
    alpha_t: Trig2,
    beta_t: Trig1,
    gamma0: f64,
    theta_ref: f64,
    u0: f64,
    q_coef: [f64; 3],
}

impl QuadricBranch for ConeTwoFoldBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let u = self.u0 * ct;
        let du = -self.u0 * st;
        let u2 = u * u;
        let inv1u2 = 1.0 / (1.0 + u2);
        let th = self.theta_ref + 2.0 * u.atan();
        let dth = 2.0 * du * inv1u2;

        let (sth, cth) = th.sin_cos();
        let g = add3(self.g0, add3(mul3(self.gc, cth), mul3(self.gs, sth)));
        let dg = mul3(add3(mul3(self.gc, -sth), mul3(self.gs, cth)), dth);

        let q_val = (self.q_coef[2] * u2 + self.q_coef[1] * u + self.q_coef[0]).max(0.0);
        let dq_du = 2.0 * self.q_coef[2] * u + self.q_coef[1];
        let sq = q_val.sqrt();
        let d_sq = if sq > 1e-30 { 0.5 * dq_du * du / sq } else { 0.0 };

        let ssd = self.u0 * st * sq * inv1u2;
        let d_inv = -2.0 * u * du * inv1u2 * inv1u2;
        let d_ssd = self.u0 * ((ct * sq + st * d_sq) * inv1u2 + st * sq * d_inv);

        let (a, da, b, db) = eval_cone_theta_coeffs(&self.alpha_t, &self.beta_t, th, dth);
        let (z, dz) = solve_zeta_and_deriv((a, da), (b, db), self.gamma0, (ssd, d_ssd), true);
        let q = add3(self.apex1, mul3(g, z));
        let dq = add3(mul3(g, dz), mul3(dg, z));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[derive(Clone, Debug)]
struct ConeOneFoldBranch {
    curv: Arc<QuadCurvData>,
    apex1: V3,
    g0: V3,
    gc: V3,
    gs: V3,
    alpha_t: Trig2,
    beta_t: Trig1,
    gamma0: f64,
    theta_ref: f64,
    u_fold: f64,
    dir_sign: f64,
    q_coef: [f64; 4],
}

impl QuadricBranch for ConeOneFoldBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let u = self.u_fold + self.dir_sign * t * t;
        let du = 2.0 * self.dir_sign * t;
        let u2 = u * u;
        let inv1u2 = 1.0 / (1.0 + u2);
        let th = self.theta_ref + 2.0 * u.atan();
        let dth = 2.0 * du * inv1u2;

        let (sth, cth) = th.sin_cos();
        let g = add3(self.g0, add3(mul3(self.gc, cth), mul3(self.gs, sth)));
        let dg = mul3(add3(mul3(self.gc, -sth), mul3(self.gs, cth)), dth);

        let q_raw = ((self.q_coef[3] * u + self.q_coef[2]) * u + self.q_coef[1]) * u + self.q_coef[0];
        let q_val = (self.dir_sign * q_raw).max(0.0);
        let dq_du = self.dir_sign * ((3.0 * self.q_coef[3] * u + 2.0 * self.q_coef[2]) * u + self.q_coef[1]);
        let sq = q_val.sqrt();
        let d_sq = if sq > 1e-30 { 0.5 * dq_du * du / sq } else { 0.0 };

        let ssd = t * sq * inv1u2;
        let d_inv = -2.0 * u * du * inv1u2 * inv1u2;
        let d_ssd = (sq + t * d_sq) * inv1u2 + t * sq * d_inv;

        let (a, da, b, db) = eval_cone_theta_coeffs(&self.alpha_t, &self.beta_t, th, dth);
        let (z, dz) = solve_zeta_and_deriv((a, da), (b, db), self.gamma0, (ssd, d_ssd), true);
        let q = add3(self.apex1, mul3(g, z));
        let dq = add3(mul3(g, dz), mul3(dg, z));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}

#[derive(Clone, Debug)]
struct ConeApexRationalBranch {
    curv: Arc<QuadCurvData>,
    apex1: V3,
    g0: V3,
    gc: V3,
    gs: V3,
    alpha_t: Trig2,
    beta_t: Trig1,
}

impl QuadricBranch for ConeApexRationalBranch {
    fn eval_and_deriv(&self, t: f64) -> (V3, V3) {
        let (st, ct) = t.sin_cos();
        let g = add3(self.g0, add3(mul3(self.gc, ct), mul3(self.gs, st)));
        let dg = add3(mul3(self.gc, -st), mul3(self.gs, ct));
        let (a, da, b, db) = eval_cone_theta_coeffs(&self.alpha_t, &self.beta_t, t, 1.0);
        let z = if a.abs() > 1e-30 { -2.0 * b / a } else { 0.0 };
        let dz = if a.abs() > 1e-30 { -2.0 * (db * a - b * da) / (a * a) } else { 0.0 };
        let q = add3(self.apex1, mul3(g, z));
        let dq = add3(mul3(g, dz), mul3(dg, z));
        (self.curv.frame.to_world(q), self.curv.frame.to_world_dir(dq))
    }

    fn scale(&self) -> f64 {
        self.curv.frame.scale
    }

    fn algebraic_curvature(&self, p: V3, tangent: V3) -> Option<f64> {
        self.curv.curvature(p, tangent)
    }
}
