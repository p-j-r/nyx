// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Planar curves of the 2D kernel: lines, circles, ellipses, and quadratic/cubic Bézier curves in canonical
//! parametrisations, with evaluation, first/second derivatives, tangent, curvature, closest point, exact Euclidean
//! signed distance (closed curves), bounding boxes, arc length, exact closed-form Green's theorem boundary integrals,
//! and exact/analytic curve-curve intersection with tangency (`graze`) and near-coincidence (`near`) classification.
//!
//! Parametrisation:
//! - `Line { o, d }` has `o` the point nearest the origin and `d` a sign-canonical unit direction in `(-90, 90]` deg,
//!   `t = (p - o) . d`.
//! - `Circle` and `Ellipse` run counter-clockwise from the major axis, `p = c + a cos(t) e1 + b sin(t) e2`,
//!   with `phi` canonicalized into `(-pi/2, pi/2]`.
//! - `QuadraticBezier` and `CubicBezier` run over `t in [0, 1]` in Bernstein / de Casteljau form.

use crate::math::*;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

/// IEEE-754 roundoff threshold (~1.42e-14) for snapping axis-aligned trigonometric noise (`cos(90 deg)`, `sin(180 deg)`)
/// without introducing a macroscopic parameter-sweep discontinuity.
const AXIS_SNAP_EPS: f64 = 64.0 * f64::EPSILON;

/// Precomputed 16-point Gauss-Legendre nodes and weights on `[-1, 1]` (avoids heap allocations in `length`).
const GL16: [(f64, f64); 16] = [
    (-0.989_400_934_991_649_9, 0.027_152_459_411_754_095),
    (-0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (-0.865_631_202_387_831_8, 0.095_158_511_682_492_78),
    (-0.755_404_408_355_003, 0.124_628_971_255_533_87),
    (-0.617_876_244_402_643_8, 0.149_595_988_816_576_73),
    (-0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (-0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (-0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_73),
    (0.755_404_408_355_003, 0.124_628_971_255_533_87),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_78),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_095),
];

#[derive(Clone, Debug, PartialEq)]
pub enum Curve {
    Line { o: V2, d: V2 },
    Circle { c: V2, r: f64 },
    Ellipse { c: V2, a: f64, b: f64, phi: f64 },
    QuadraticBezier { p0: V2, p1: V2, p2: V2 },
    CubicBezier { p0: V2, p1: V2, p2: V2, p3: V2 },
}

/// One intersection point with its parameter on each curve.
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub p: V2,
    pub ta: f64,
    pub tb: f64,
}

/// Result of intersecting two curves. `graze` lists tangent contacts (grazing within the tolerance band), `near` is set when
/// the curves are nearly but not exactly coincident (parallel lines, concentric circles, almost equal ellipses/Béziers).
#[derive(Clone, Debug, Default)]
pub struct Inter {
    pub hits: Vec<Hit>,
    pub graze: Vec<V2>,
    pub near: bool,
}

fn ell_axes(phi: f64) -> (V2, V2) {
    let (s, c) = phi.sin_cos();
    ([c, s], [-s, c])
}

#[inline]
fn lerp2(a: V2, b: V2, t: f64) -> V2 {
    let u = 1.0 - t;
    [u * a[0] + t * b[0], u * a[1] + t * b[1]]
}

#[inline]
fn quad_blossom(p0: V2, p1: V2, p2: V2, u: f64, v: f64) -> V2 {
    lerp2(lerp2(p0, p1, v), lerp2(p1, p2, v), u)
}

#[inline]
fn cubic_blossom(p0: V2, p1: V2, p2: V2, p3: V2, u: f64, v: f64, w: f64) -> V2 {
    let a0 = lerp2(p0, p1, w);
    let a1 = lerp2(p1, p2, w);
    let a2 = lerp2(p2, p3, w);
    let b0 = lerp2(a0, a1, v);
    let b1 = lerp2(a1, a2, v);
    lerp2(b0, b1, u)
}

impl Curve {
    pub fn periodic(&self) -> bool {
        matches!(self, Curve::Circle { .. } | Curve::Ellipse { .. })
    }

    pub fn eval(&self, t: f64) -> V2 {
        match self {
            Curve::Line { o, d } => [o[0] + t * d[0], o[1] + t * d[1]],
            Curve::Circle { c, r } => [c[0] + r * t.cos(), c[1] + r * t.sin()],
            Curve::Ellipse { c, a, b, phi } => {
                let (e1, e2) = ell_axes(*phi);
                let (ca, sb) = (a * t.cos(), b * t.sin());
                [c[0] + ca * e1[0] + sb * e2[0], c[1] + ca * e1[1] + sb * e2[1]]
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                if t == 0.0 {
                    *p0
                } else if t == 1.0 {
                    *p2
                } else {
                    quad_blossom(*p0, *p1, *p2, t, t)
                }
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                if t == 0.0 {
                    *p0
                } else if t == 1.0 {
                    *p3
                } else {
                    cubic_blossom(*p0, *p1, *p2, *p3, t, t, t)
                }
            }
        }
    }

    /// Velocity `dp/dt`.
    pub fn deriv(&self, t: f64) -> V2 {
        match self {
            Curve::Line { d, .. } => *d,
            Curve::Circle { r, .. } => [-r * t.sin(), r * t.cos()],
            Curve::Ellipse { a, b, phi, .. } => {
                let (e1, e2) = ell_axes(*phi);
                let (ca, sb) = (-a * t.sin(), b * t.cos());
                [ca * e1[0] + sb * e2[0], ca * e1[1] + sb * e2[1]]
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                let d0 = sub2(*p1, *p0);
                let d1 = sub2(*p2, *p1);
                mul2(lerp2(d0, d1, t), 2.0)
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                let d0 = sub2(*p1, *p0);
                let d1 = sub2(*p2, *p1);
                let d2 = sub2(*p3, *p2);
                mul2(quad_blossom(d0, d1, d2, t, t), 3.0)
            }
        }
    }

    /// Second derivative `d^2p/dt^2`.
    pub fn deriv2(&self, t: f64) -> V2 {
        match self {
            Curve::Line { .. } => [0.0, 0.0],
            Curve::Circle { r, .. } => [-r * t.cos(), -r * t.sin()],
            Curve::Ellipse { a, b, phi, .. } => {
                let (e1, e2) = ell_axes(*phi);
                let (ca, sb) = (-a * t.cos(), -b * t.sin());
                [ca * e1[0] + sb * e2[0], ca * e1[1] + sb * e2[1]]
            }
            Curve::QuadraticBezier { p0, p1, p2 } => mul2(sub2(sub2(*p2, *p1), sub2(*p1, *p0)), 2.0),
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                let a0 = sub2(sub2(*p2, *p1), sub2(*p1, *p0));
                let a1 = sub2(sub2(*p3, *p2), sub2(*p2, *p1));
                mul2(lerp2(a0, a1, t), 6.0)
            }
        }
    }

    /// Unit tangent in the direction of increasing `t` (with L'Hôpital fallback at degenerate Bézier handles).
    pub fn tangent(&self, t: f64) -> V2 {
        let v = self.deriv(t);
        let n = norm2(v);
        if n > 1e-30 {
            return mul2(v, 1.0 / n);
        }
        match self {
            Curve::QuadraticBezier { p0, p2, .. } => {
                let a = self.deriv2(t);
                let sgn = if t > 0.5 { -1.0 } else { 1.0 };
                let na = norm2(a);
                if na > 1e-30 {
                    mul2(a, sgn / na)
                } else {
                    let ch = sub2(*p2, *p0);
                    let nc = norm2(ch);
                    if nc > 0.0 {
                        mul2(ch, 1.0 / nc)
                    } else {
                        [1.0, 0.0]
                    }
                }
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                let a = self.deriv2(t);
                let sgn = if t > 0.5 { -1.0 } else { 1.0 };
                let na = norm2(a);
                if na > 1e-30 {
                    return mul2(a, sgn / na);
                }
                let d3 = add2(sub2(*p3, mul2(*p2, 3.0)), sub2(mul2(*p1, 3.0), *p0));
                let n3 = norm2(d3);
                if n3 > 1e-30 {
                    mul2(d3, 1.0 / n3)
                } else {
                    let ch = sub2(*p3, *p0);
                    let nc = norm2(ch);
                    if nc > 0.0 {
                        mul2(ch, 1.0 / nc)
                    } else {
                        [1.0, 0.0]
                    }
                }
            }
            _ => [1.0, 0.0],
        }
    }

    /// Signed curvature (positive when the curve turns left in the direction of increasing `t`).
    pub fn curvature(&self, t: f64) -> f64 {
        match self {
            Curve::Line { .. } => 0.0,
            Curve::Circle { r, .. } => 1.0 / r,
            Curve::Ellipse { a, b, .. } => {
                let q = a * a * t.sin().powi(2) + b * b * t.cos().powi(2);
                a * b / (q * q.sqrt())
            }
            Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => {
                let v = self.deriv(t);
                let a = self.deriv2(t);
                let v2 = dot2(v, v);
                if v2 <= 1e-60 {
                    0.0
                } else {
                    cross2(v, a) / (v2 * v2.sqrt())
                }
            }
        }
    }

    /// Closest point on the whole curve (lines unrestricted, periodic in `[0, 2 pi)`, Béziers in `[0, 1]`).
    pub fn closest(&self, p: V2) -> (f64, V2) {
        let t = match self {
            Curve::Line { o, d } => dot2(sub2(p, *o), *d),
            Curve::Circle { c, .. } => {
                let v = sub2(p, *c);
                if v == [0.0, 0.0] {
                    0.0
                } else {
                    v[1].atan2(v[0]).rem_euclid(TAU)
                }
            }
            Curve::Ellipse { c, a, b, phi } => closest_ellipse_param(*c, *a, *b, *phi, p),
            Curve::QuadraticBezier { p0, p1, p2 } => closest_quad_bezier(*p0, *p1, *p2, p),
            Curve::CubicBezier { p0, p1, p2, p3 } => closest_cubic_bezier(*p0, *p1, *p2, *p3, p),
        };
        (t, self.eval(t))
    }

    /// Exact Euclidean signed distance for closed curves (negative inside, positive outside); `None` for open curves.
    pub fn sdf(&self, p: V2) -> Option<f64> {
        match self {
            Curve::Line { .. } | Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => None,
            Curve::Circle { c, r } => Some(dist2(p, *c) - r),
            Curve::Ellipse { c, a, b, phi } => {
                let (_, q_closest) = self.closest(p);
                let d = dist2(p, q_closest);
                let (e1, e2) = ell_axes(*phi);
                let v = sub2(p, *c);
                let (qx, qy) = (dot2(v, e1), dot2(v, e2));
                let level = (qx / a).powi(2) + (qy / b).powi(2) - 1.0;
                Some(if level < 0.0 { -d } else { d })
            }
        }
    }

    /// True if `t` (any representative) lies in the segment `[a, b]`, with a parameter slack `eps`.
    pub fn in_range(&self, t: f64, a: f64, b: f64, eps: f64) -> bool {
        if self.periodic() {
            if b - a >= TAU - eps {
                return true;
            }
            let u = wrap_from(t, a);
            u <= b + eps || u >= a + TAU - eps
        } else {
            let (lo, hi) = (a.min(b), a.max(b));
            t >= lo - eps && t <= hi + eps
        }
    }

    /// Parameter of a point of the curve relative to a segment start (`a`), wrapped for periodic curves.
    pub fn param_in(&self, t: f64, a: f64) -> f64 {
        if self.periodic() {
            wrap_from(t, a)
        } else {
            t
        }
    }

    /// Exact bounding box of the segment `[a, b]`.
    pub fn bbox(&self, a: f64, b: f64) -> Aabb {
        let mut bb = Aabb::EMPTY;
        let (lo, hi) = (a.min(b), a.max(b));
        for t in [lo, hi] {
            let p = self.eval(t);
            bb.grow([p[0], p[1], 0.0]);
        }
        match self {
            Curve::Line { .. } => {}
            Curve::Circle { .. } | Curve::Ellipse { .. } => {
                let (aa, bb_, phi) = match self {
                    Curve::Circle { r, .. } => (*r, *r, 0.0),
                    Curve::Ellipse { a, b, phi, .. } => (*a, *b, *phi),
                    _ => unreachable!(),
                };
                let tx = (-bb_ * phi.sin()).atan2(aa * phi.cos());
                let ty = (bb_ * phi.cos()).atan2(aa * phi.sin());
                for t in [tx, tx + PI, ty, ty + PI] {
                    if self.in_range(t, a, b, 0.0) {
                        let p = self.eval(t);
                        bb.grow([p[0], p[1], 0.0]);
                    }
                }
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                for k in 0..2 {
                    let denom = p0[k] - 2.0 * p1[k] + p2[k];
                    if denom.abs() > 1e-30 {
                        let t = (p0[k] - p1[k]) / denom;
                        if t > lo && t < hi {
                            let p = self.eval(t);
                            bb.grow([p[0], p[1], 0.0]);
                        }
                    }
                }
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                for k in 0..2 {
                    let d0 = p1[k] - p0[k];
                    let d1 = p2[k] - p1[k];
                    let d2 = p3[k] - p2[k];
                    let mut roots = [0.0; 2];
                    let nr = solve_quadratic_standard(d0 - 2.0 * d1 + d2, 2.0 * (d1 - d0), d0, &mut roots);
                    for &t in &roots[..nr] {
                        if t > lo && t < hi {
                            let p = self.eval(t);
                            bb.grow([p[0], p[1], 0.0]);
                        }
                    }
                }
            }
        }
        bb
    }

    /// Arc length of the segment `[a, b]`.
    pub fn length(&self, a: f64, b: f64) -> f64 {
        match self {
            Curve::Line { .. } => (b - a).abs(),
            Curve::Circle { r, .. } => r * (b - a).abs(),
            Curve::Ellipse { .. } => {
                let panels = 8usize;
                let h = (b - a) / panels as f64;
                let mut s = 0.0;
                for k in 0..panels {
                    let lo = a + h * k as f64;
                    s += gl16_speed_integral(self, lo, lo + h);
                }
                s.abs()
            }
            Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => {
                let (lo, hi) = (a.min(b), a.max(b));
                if hi <= lo {
                    return 0.0;
                }
                adaptive_gl16_length(self, lo, hi, gl16_speed_integral(self, lo, hi), 8)
            }
        }
    }

    /// `integral of (x dy - y dx)` along `[a, b]` about the point `o` (twice the signed area swept); Green's theorem gives exact
    /// areas. `o` should be near the model so that small regions far from the global origin do not lose digits.
    pub fn green(&self, a: f64, b: f64, o: V2) -> f64 {
        match self {
            Curve::Line { .. } => cross2(sub2(self.eval(a), o), sub2(self.eval(b), o)),
            Curve::Circle { c, r } => {
                let c = sub2(*c, o);
                r * (c[0] * (b.sin() - a.sin()) - c[1] * (b.cos() - a.cos())) + r * r * (b - a)
            }
            Curve::Ellipse { c, a: sa, b: sb, phi } => {
                let c = &sub2(*c, o);
                let (e1, e2) = ell_axes(*phi);
                let (qa, qb) = ([a.cos(), a.sin()], [b.cos(), b.sin()]);
                let dq = sub2(qb, qa);
                let aq = [sa * e1[0] * dq[0] + sb * e2[0] * dq[1], sa * e1[1] * dq[0] + sb * e2[1] * dq[1]];
                cross2(*c, aq) + sa * sb * (b - a)
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                if a == b {
                    return 0.0;
                }
                let q0 = sub2(quad_blossom(*p0, *p1, *p2, a, a), o);
                let q1 = sub2(quad_blossom(*p0, *p1, *p2, a, b), o);
                let q2 = sub2(quad_blossom(*p0, *p1, *p2, b, b), o);
                (2.0 * cross2(q0, q1) + cross2(q0, q2) + 2.0 * cross2(q1, q2)) / 3.0
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                if a == b {
                    return 0.0;
                }
                let q0 = sub2(cubic_blossom(*p0, *p1, *p2, *p3, a, a, a), o);
                let q1 = sub2(cubic_blossom(*p0, *p1, *p2, *p3, a, a, b), o);
                let q2 = sub2(cubic_blossom(*p0, *p1, *p2, *p3, a, b, b), o);
                let q3 = sub2(cubic_blossom(*p0, *p1, *p2, *p3, b, b, b), o);
                (6.0 * cross2(q0, q1)
                    + 3.0 * cross2(q0, q2)
                    + cross2(q0, q3)
                    + 3.0 * cross2(q1, q2)
                    + 3.0 * cross2(q1, q3)
                    + 6.0 * cross2(q2, q3))
                    / 10.0
            }
        }
    }

    /// Mid-parameter point of the boundary curve segment for naming and ordering.
    pub fn mid_point(&self, a: f64, b: f64) -> V2 {
        self.eval(0.5 * (a + b))
    }

    /// Stable content hash of the geometry (cache keys).
    pub fn hash_into(&self, h: &mut Hasher64) {
        match self {
            Curve::Line { o, d } => {
                h.u64(1).f64(o[0]).f64(o[1]).f64(d[0]).f64(d[1]);
            }
            Curve::Circle { c, r } => {
                h.u64(2).f64(c[0]).f64(c[1]).f64(*r);
            }
            Curve::Ellipse { c, a, b, phi } => {
                h.u64(3).f64(c[0]).f64(c[1]).f64(*a).f64(*b).f64(*phi);
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                h.u64(4).f64(p0[0]).f64(p0[1]).f64(p1[0]).f64(p1[1]).f64(p2[0]).f64(p2[1]);
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                h.u64(5).f64(p0[0]).f64(p0[1]).f64(p1[0]).f64(p1[1]).f64(p2[0]).f64(p2[1]).f64(p3[0]).f64(p3[1]);
            }
        }
    }
}

fn gl16_speed_integral(c: &Curve, lo: f64, hi: f64) -> f64 {
    let half = 0.5 * (hi - lo);
    let mid = 0.5 * (lo + hi);
    let mut sum = 0.0;
    for &(x, w) in &GL16 {
        sum += w * norm2(c.deriv(mid + half * x));
    }
    (sum * half).abs()
}

fn adaptive_gl16_length(c: &Curve, lo: f64, hi: f64, whole: f64, depth: u8) -> f64 {
    let mid = 0.5 * (lo + hi);
    let left = gl16_speed_integral(c, lo, mid);
    let right = gl16_speed_integral(c, mid, hi);
    let two = left + right;
    if depth == 0 || (two - whole).abs() <= 1e-14 * two.max(1e-30) {
        two
    } else {
        adaptive_gl16_length(c, lo, mid, left, depth - 1) + adaptive_gl16_length(c, mid, hi, right, depth - 1)
    }
}

/// Exact first-quadrant-reduced closest eccentric angle on an ellipse `c + a cos(t) e1 + b sin(t) e2`.
/// Handles the center, evolute interior on the axes in closed form, and the unique monotone root on `(0, pi/2)`.
fn closest_ellipse_param(c: V2, a: f64, b: f64, phi: f64, p: V2) -> f64 {
    let (e1, e2) = ell_axes(phi);
    let d = sub2(p, c);
    let (qx, qy) = (dot2(d, e1), dot2(d, e2));
    let (u, v) = (qx.abs(), qy.abs());
    let theta = if v == 0.0 {
        if a > b && a * u < a * a - b * b {
            (a * u / (a * a - b * b)).clamp(0.0, 1.0).acos()
        } else {
            0.0
        }
    } else if u == 0.0 {
        if b > a && b * v < b * b - a * a {
            (b * v / (b * b - a * a)).clamp(0.0, 1.0).asin()
        } else {
            FRAC_PI_2
        }
    } else {
        let diff2 = b * b - a * a;
        let g = |th: f64| {
            let (s, co) = th.sin_cos();
            diff2 * s * co + a * u * s - b * v * co
        };
        let dg = |th: f64| {
            let (s, co) = th.sin_cos();
            diff2 * (co * co - s * s) + a * u * co + b * v * s
        };
        let mut lo = 0.0;
        let mut hi = FRAC_PI_2;
        let mut th = (v / b).atan2(u / a).clamp(1e-12, FRAC_PI_2 - 1e-12);
        for _ in 0..48 {
            let val = g(th);
            if val.abs() <= 1e-15 * (a + b) * (a + b + u + v) {
                break;
            }
            if val < 0.0 {
                lo = th;
            } else {
                hi = th;
            }
            let der = dg(th);
            let cand = if der > 0.0 { th - val / der } else { f64::NAN };
            let next = if cand > lo && cand < hi { cand } else { 0.5 * (lo + hi) };
            if (next - th).abs() <= 1e-15 {
                th = next;
                break;
            }
            th = next;
        }
        th
    };
    let tx = if qx >= 0.0 { theta } else { PI - theta };
    let full = if qy >= 0.0 { tx } else { TAU - tx };
    full.rem_euclid(TAU)
}

/// Closest parameter `t in [0, 1]` on a quadratic Bézier via exact degree-3 Bernstein stationary root isolation.
fn closest_quad_bezier(p0: V2, p1: V2, p2: V2, p: V2) -> f64 {
    let cv = Curve::QuadraticBezier { p0, p1, p2 };
    let a = [sub2(p0, p), sub2(p1, p), sub2(p2, p)];
    let d = [mul2(sub2(p1, p0), 2.0), mul2(sub2(p2, p1), 2.0)];
    // Exact degree-3 Bernstein coefficients of g(t) = (B(t) - p) . B'(t)
    let bern = [
        dot2(a[0], d[0]),
        (dot2(a[0], d[1]) + 2.0 * dot2(a[1], d[0])) / 3.0,
        (2.0 * dot2(a[1], d[1]) + dot2(a[2], d[0])) / 3.0,
        dot2(a[2], d[1]),
    ];
    let mut roots = Vec::with_capacity(4);
    isolate_bernstein_roots(
        &bern,
        0.0,
        1.0,
        &|t| dot2(sub2(cv.eval(t), p), cv.deriv(t)),
        &|t| {
            let v = cv.deriv(t);
            dot2(v, v) + dot2(sub2(cv.eval(t), p), cv.deriv2(t))
        },
        &mut roots,
    );
    let mut best_t = 0.0;
    let mut best_d2 = dot2(a[0], a[0]);
    let d2_end = dot2(a[2], a[2]);
    if d2_end < best_d2 {
        best_d2 = d2_end;
        best_t = 1.0;
    }
    for t in roots {
        let t = t.clamp(0.0, 1.0);
        let q = sub2(cv.eval(t), p);
        let d2 = dot2(q, q);
        if d2 < best_d2 {
            best_d2 = d2;
            best_t = t;
        }
    }
    best_t
}

/// Closest parameter `t in [0, 1]` on a cubic Bézier via exact degree-5 Bernstein stationary root isolation.
fn closest_cubic_bezier(p0: V2, p1: V2, p2: V2, p3: V2, p: V2) -> f64 {
    let cv = Curve::CubicBezier { p0, p1, p2, p3 };
    let a = [sub2(p0, p), sub2(p1, p), sub2(p2, p), sub2(p3, p)];
    let d = [mul2(sub2(p1, p0), 3.0), mul2(sub2(p2, p1), 3.0), mul2(sub2(p3, p2), 3.0)];
    // Exact degree-5 Bernstein coefficients of g(t) = (B(t) - p) . B'(t)
    // Binom(3, i) = [1, 3, 3, 1], Binom(2, j) = [1, 2, 1], Binom(5, k) = [1, 5, 10, 10, 5, 1]
    let bern = [
        dot2(a[0], d[0]),
        (2.0 * dot2(a[0], d[1]) + 3.0 * dot2(a[1], d[0])) / 5.0,
        (dot2(a[0], d[2]) + 6.0 * dot2(a[1], d[1]) + 3.0 * dot2(a[2], d[0])) / 10.0,
        (3.0 * dot2(a[1], d[2]) + 6.0 * dot2(a[2], d[1]) + dot2(a[3], d[0])) / 10.0,
        (3.0 * dot2(a[2], d[2]) + 2.0 * dot2(a[3], d[1])) / 5.0,
        dot2(a[3], d[2]),
    ];
    let mut roots = Vec::with_capacity(6);
    isolate_bernstein_roots(
        &bern,
        0.0,
        1.0,
        &|t| dot2(sub2(cv.eval(t), p), cv.deriv(t)),
        &|t| {
            let v = cv.deriv(t);
            dot2(v, v) + dot2(sub2(cv.eval(t), p), cv.deriv2(t))
        },
        &mut roots,
    );
    let mut best_t = 0.0;
    let mut best_d2 = dot2(a[0], a[0]);
    let d2_end = dot2(a[3], a[3]);
    if d2_end < best_d2 {
        best_d2 = d2_end;
        best_t = 1.0;
    }
    for t in roots {
        let t = t.clamp(0.0, 1.0);
        let q = sub2(cv.eval(t), p);
        let d2 = dot2(q, q);
        if d2 < best_d2 {
            best_d2 = d2;
            best_t = t;
        }
    }
    best_t
}

/// Variation-diminishing Bernstein root isolator + safeguarded Newton-bisection on `[t0, t1]` (`deg <= 6`).
fn isolate_bernstein_roots(
    coeffs: &[f64],
    t0: f64,
    t1: f64,
    f: &dyn Fn(f64) -> f64,
    df: &dyn Fn(f64) -> f64,
    out: &mut Vec<f64>,
) {
    let n = coeffs.len();
    debug_assert!((2..=7).contains(&n));
    let scale = coeffs.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if scale == 0.0 {
        return;
    }
    let zero_tol = 1e-14 * scale;
    let mut stack: Vec<([f64; 7], f64, f64, u8)> = Vec::with_capacity(16);
    let mut init = [0.0; 7];
    init[..n].copy_from_slice(coeffs);
    stack.push((init, t0, t1, 0));

    while let Some((c, lo, hi, depth)) = stack.pop() {
        let slice = &c[..n];
        let vars = bernstein_sign_changes(slice, zero_tol);
        if vars == 0 {
            if slice[0].abs() <= zero_tol {
                push_unique_root(out, polish_bracketed_root(f, df, lo, (lo + 1e-9 * (hi - lo)).min(hi)));
            }
            if slice[n - 1].abs() <= zero_tol {
                push_unique_root(out, polish_bracketed_root(f, df, (hi - 1e-9 * (hi - lo)).max(lo), hi));
            }
            continue;
        }
        if vars == 1 || depth >= 44 || (hi - lo) <= 1e-12 {
            let flo = f(lo);
            let fhi = f(hi);
            if flo.abs() <= zero_tol || fhi.abs() <= zero_tol || (flo < 0.0) != (fhi < 0.0) {
                push_unique_root(out, polish_bracketed_root(f, df, lo, hi));
            } else {
                // Near-double root where sign barely stays positive/negative: polish extremum of |f| via df = 0
                let mut t = 0.5 * (lo + hi);
                for _ in 0..16 {
                    let d = df(t);
                    if d.abs() <= 1e-30 {
                        break;
                    }
                    let step = (f(t) / d).clamp(-0.5 * (hi - lo), 0.5 * (hi - lo));
                    t = (t - step).clamp(lo, hi);
                    if step.abs() <= 1e-15 {
                        break;
                    }
                }
                if f(t).abs() <= 1e-11 * scale {
                    push_unique_root(out, t);
                }
            }
            continue;
        }
        // De Casteljau midpoint split
        let mid = 0.5 * (lo + hi);
        let mut left = [0.0; 7];
        let mut right = [0.0; 7];
        let mut work = c;
        left[0] = work[0];
        right[n - 1] = work[n - 1];
        for r in 1..n {
            for i in 0..(n - r) {
                work[i] = 0.5 * (work[i] + work[i + 1]);
            }
            left[r] = work[0];
            right[n - 1 - r] = work[n - 1 - r];
        }
        stack.push((right, mid, hi, depth + 1));
        stack.push((left, lo, mid, depth + 1));
    }
    out.sort_by(f64::total_cmp);
}

fn bernstein_sign_changes(c: &[f64], zero_tol: f64) -> usize {
    let mut changes = 0usize;
    let mut prev_sign: i8 = 0;
    for &v in c {
        let s = if v > zero_tol {
            1
        } else if v < -zero_tol {
            -1
        } else {
            // Treat near-zero interior control value conservatively as capable of a sign flip
            if prev_sign != 0 {
                changes += 1;
                prev_sign = -prev_sign;
            }
            continue;
        };
        if prev_sign != 0 && s != prev_sign {
            changes += 1;
        }
        prev_sign = s;
    }
    changes
}

fn push_unique_root(out: &mut Vec<f64>, t: f64) {
    if !t.is_finite() {
        return;
    }
    if out.iter().all(|&r| (r - t).abs() > 1e-10) {
        out.push(t);
    }
}

fn polish_bracketed_root(f: &dyn Fn(f64) -> f64, df: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let mut flo = f(lo);
    let fhi = f(hi);
    if flo == 0.0 {
        return lo;
    }
    if fhi == 0.0 {
        return hi;
    }
    if (flo < 0.0) == (fhi < 0.0) {
        return if flo.abs() <= fhi.abs() { lo } else { hi };
    }
    let mut t = 0.5 * (lo + hi);
    for _ in 0..60 {
        let ft = f(t);
        if ft == 0.0 || (hi - lo).abs() <= 1e-15 * (1.0 + lo.abs().max(hi.abs())) {
            return t;
        }
        if (ft < 0.0) == (flo < 0.0) {
            lo = t;
            flo = ft;
        } else {
            hi = t;
        }
        let dt = df(t);
        let cand = if dt.abs() > 1e-30 { t - ft / dt } else { f64::NAN };
        t = if cand > lo && cand < hi { cand } else { 0.5 * (lo + hi) };
    }
    t
}

/// Solves `a t^2 + b t + c = 0` for real roots in ascending order using numerically stable Citardauq formula.
fn solve_quadratic_standard(a: f64, b: f64, c: f64, out: &mut [f64; 2]) -> usize {
    let scale = a.abs().max(b.abs()).max(c.abs());
    if scale == 0.0 {
        return 0;
    }
    if a.abs() <= 1e-14 * scale {
        if b.abs() <= 1e-14 * scale {
            return 0;
        }
        out[0] = -c / b;
        return 1;
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        if disc > -1e-15 * b * b {
            out[0] = -0.5 * b / a;
            return 1;
        }
        return 0;
    }
    if disc == 0.0 {
        out[0] = -0.5 * b / a;
        return 1;
    }
    let sq = disc.sqrt();
    let q = -0.5 * (b + sq.copysign(b));
    let r0 = q / a;
    let r1 = if q.abs() > 1e-300 { c / q } else { -b / a };
    if r0 <= r1 {
        out[0] = r0;
        out[1] = r1;
    } else {
        out[0] = r1;
        out[1] = r0;
    }
    2
}

/// Solves monic cubic `w^3 + p2 w^2 + p1 w + p0 = 0` for all real roots in ascending order via exact quadratic
/// critical-point isolation + safeguarded Newton-bisection.
fn solve_monic_cubic(p2: f64, p1: f64, p0: f64, out: &mut [f64; 3]) -> usize {
    let q = |w: f64| ((w + p2) * w + p1) * w + p0;
    let dq = |w: f64| (3.0 * w + 2.0 * p2) * w + p1;

    let find_ray_left = |hi: f64| -> f64 {
        let qhi = q(hi);
        debug_assert!(qhi > 0.0);
        let mut step = 1.0 + p2.abs() + p1.abs().sqrt();
        let mut lo = hi - step;
        while q(lo) > 0.0 && step < 1e150 {
            step *= 2.0;
            lo = hi - step;
        }
        polish_bracketed_root(&q, &dq, lo, hi)
    };
    let find_ray_right = |lo: f64| -> f64 {
        let qlo = q(lo);
        debug_assert!(qlo < 0.0);
        let mut step = 1.0 + p2.abs() + p1.abs().sqrt();
        let mut hi = lo + step;
        while q(hi) < 0.0 && step < 1e150 {
            step *= 2.0;
            hi = lo + step;
        }
        polish_bracketed_root(&q, &dq, lo, hi)
    };

    let disc = p2 * p2 - 3.0 * p1;
    if disc <= 0.0 {
        let c = -p2 / 3.0;
        let qc = q(c);
        out[0] = if qc == 0.0 {
            c
        } else if qc > 0.0 {
            find_ray_left(c)
        } else {
            find_ray_right(c)
        };
        return 1;
    }
    let sq = disc.sqrt();
    let q_big = -(p2 + sq.copysign(p2)) / 3.0;
    let q_small = if q_big.abs() > 1e-300 { p1 / (3.0 * q_big) } else { 0.0 };
    let (u0, u1) = if q_big <= q_small { (q_big, q_small) } else { (q_small, q_big) };
    let (qu0, qu1) = (q(u0), q(u1));

    if qu0 > 0.0 && qu1 < 0.0 {
        out[0] = find_ray_left(u0);
        out[1] = polish_bracketed_root(&q, &dq, u0, u1);
        out[2] = find_ray_right(u1);
        3
    } else if qu0 == 0.0 && qu1 == 0.0 {
        out[0] = 0.5 * (u0 + u1);
        1
    } else if qu0 == 0.0 {
        out[0] = u0;
        if qu1 < 0.0 {
            out[1] = find_ray_right(u1);
            2
        } else {
            1
        }
    } else if qu1 == 0.0 {
        if qu0 > 0.0 {
            out[0] = find_ray_left(u0);
            out[1] = u1;
            2
        } else {
            out[0] = u1;
            1
        }
    } else if qu0 < 0.0 {
        out[0] = find_ray_right(u1);
        1
    } else {
        out[0] = find_ray_left(u0);
        1
    }
}

/// Gauss-Legendre nodes and weights on `[-1, 1]` by Newton iteration on the Legendre polynomial.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 16 {
        return (GL16.iter().map(|x| x.0).collect(), GL16.iter().map(|x| x.1).collect());
    }
    let (mut xs, mut ws) = (vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        xs[i] = x;
        ws[i] = 2.0 / ((1.0 - x * x) * dp * dp);
    }
    (xs, ws)
}

/// Canonical line through `p` with direction `dir` (canonical angle in `(-90, 90]` deg) and whether `dir` is reversed
/// with respect to the canonical direction. Axis-aligned trig roundoff (`<= 64 * EPSILON`) snaps cleanly without
/// introducing a `1e-12` sweep discontinuity.
pub fn canonical_line(p: V2, dir: V2) -> (Curve, bool) {
    let n = norm2(dir);
    let mut d = if n > 0.0 { mul2(dir, 1.0 / n) } else { [1.0, 0.0] };
    if d[0].abs() <= AXIS_SNAP_EPS {
        d = [0.0, if d[1] < 0.0 { -1.0 } else { 1.0 }];
    } else if d[1].abs() <= AXIS_SNAP_EPS {
        d = [if d[0] < 0.0 { -1.0 } else { 1.0 }, 0.0];
    }
    let rev = d[0] < 0.0 || (d[0] == 0.0 && d[1] < 0.0);
    if rev {
        d = [-d[0], -d[1]];
    }
    if d[0] == 0.0 {
        d[0] = 0.0;
    }
    if d[1] == 0.0 {
        d[1] = 0.0;
    }
    let s = dot2(p, d);
    let mut o = sub2(p, mul2(d, s));
    if o[0] == 0.0 {
        o[0] = 0.0;
    }
    if o[1] == 0.0 {
        o[1] = 0.0;
    }
    (Curve::Line { o, d }, rev)
}

/// Canonical ellipse: collapses to `Curve::Circle` when `tol > 0` and `|a - b| <= tol`, otherwise orders `a >= b`
/// and wraps `phi` into `(-pi/2, pi/2]` (keeping `phi = 0` in the smooth interior away from the antipodal seam).
pub fn canonical_ellipse(c: V2, a: f64, b: f64, phi: f64, tol: f64) -> Curve {
    if tol > 0.0 && (a - b).abs() <= tol {
        return Curve::Circle { c, r: 0.5 * (a + b) };
    }
    let (a, b, phi_raw) = if a >= b { (a, b, phi) } else { (b, a, phi + FRAC_PI_2) };
    let mut phi = (phi_raw + FRAC_PI_2).rem_euclid(PI) - FRAC_PI_2;
    if phi.abs() <= AXIS_SNAP_EPS {
        phi = 0.0;
    } else if (phi + FRAC_PI_2).abs() <= AXIS_SNAP_EPS || (phi - FRAC_PI_2).abs() <= AXIS_SNAP_EPS {
        phi = FRAC_PI_2;
    }
    Curve::Ellipse { c, a, b, phi }
}

/// Intersection of two curves. `k` is the grazing band in units of `tol`: contacts closer than `k * tol` are tangent.
pub fn intersect(ca: &Curve, cb: &Curve, ra: (f64, f64), rb: (f64, f64), tol: f64, k: f64) -> Inter {
    let band = k * tol;
    let mut out = Inter::default();
    let push = |ca: &Curve, cb: &Curve, p: V2, out: &mut Inter| {
        out.hits.push(Hit { p, ta: ca.closest(p).0, tb: cb.closest(p).0 });
    };
    match (ca, cb) {
        (Curve::Line { o: o1, d: d1 }, Curve::Line { o: o2, d: d2 }) => {
            let den = cross2(*d1, *d2);
            if den.abs() < 1e-10 {
                if cross2(*d1, sub2(*o2, *o1)).abs() <= band {
                    out.near = true;
                }
            } else {
                let t = cross2(sub2(*o2, *o1), *d2) / den;
                push(ca, cb, add2(*o1, mul2(*d1, t)), &mut out);
            }
        }
        (Curve::Line { .. }, Curve::Circle { c, r }) | (Curve::Circle { c, r }, Curve::Line { .. }) => {
            let l = if matches!(ca, Curve::Line { .. }) { ca } else { cb };
            let Curve::Line { o, d } = l else { unreachable!() };
            let s = dot2(sub2(*c, *o), *d);
            let dist = cross2(*d, sub2(*c, *o)).abs();
            if dist > r + band {
            } else if (dist - r).abs() <= band {
                out.graze.push(add2(*o, mul2(*d, s)));
            } else {
                let h = ((r - dist) * (r + dist)).max(0.0).sqrt();
                for sg in [-1.0, 1.0] {
                    push(ca, cb, add2(*o, mul2(*d, s + sg * h)), &mut out);
                }
            }
        }
        (Curve::Circle { c: c1, r: r1 }, Curve::Circle { c: c2, r: r2 }) => {
            let d = dist2(*c1, *c2);
            if d <= band {
                if (r1 - r2).abs() <= band {
                    out.near = true;
                }
            } else if (d - (r1 + r2)).abs() <= band || (d - (r1 - r2).abs()).abs() <= band {
                let u = mul2(sub2(*c2, *c1), 1.0 / d);
                let toward = if (d - (r1 + r2)).abs() <= band || r1 > r2 { *r1 } else { -*r1 };
                out.graze.push(add2(*c1, mul2(u, toward)));
            } else if d < r1 + r2 && d > (r1 - r2).abs() {
                let x = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
                let h = ((r1 - x.abs()) * (r1 + x.abs())).max(0.0).sqrt();
                let u = mul2(sub2(*c2, *c1), 1.0 / d);
                let m = add2(*c1, mul2(u, x));
                for sg in [-1.0, 1.0] {
                    push(ca, cb, add2(m, mul2(perp(u), sg * h)), &mut out);
                }
            }
        }
        (Curve::Line { o, d }, Curve::Ellipse { c, a, b, phi }) => {
            intersect_line_ellipse(*o, *d, *c, *a, *b, *phi, false, band, &mut out);
        }
        (Curve::Ellipse { c, a, b, phi }, Curve::Line { o, d }) => {
            intersect_line_ellipse(*o, *d, *c, *a, *b, *phi, true, band, &mut out);
        }
        (Curve::Circle { c: c1, r }, Curve::Ellipse { c: c2, a, b, phi }) => {
            intersect_ellipse_ellipse(*c1, *r, *r, 0.0, *c2, *a, *b, *phi, ca, cb, band, &mut out);
        }
        (Curve::Ellipse { c: c1, a, b, phi }, Curve::Circle { c: c2, r }) => {
            intersect_ellipse_ellipse(*c1, *a, *b, *phi, *c2, *r, *r, 0.0, ca, cb, band, &mut out);
        }
        (Curve::Ellipse { c: c1, a: a1, b: b1, phi: p1 }, Curve::Ellipse { c: c2, a: a2, b: b2, phi: p2 }) => {
            intersect_ellipse_ellipse(*c1, *a1, *b1, *p1, *c2, *a2, *b2, *p2, ca, cb, band, &mut out);
        }
        (Curve::Line { o, d }, Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }) => {
            intersect_line_bezier(*o, *d, ra, cb, rb, ca, cb, false, band, &mut out);
        }
        (Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }, Curve::Line { o, d }) => {
            intersect_line_bezier(*o, *d, rb, ca, ra, ca, cb, true, band, &mut out);
        }
        (Curve::Circle { .. } | Curve::Ellipse { .. }, Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }) => {
            intersect_conic_bezier(ca, cb, rb, ca, cb, false, band, &mut out);
        }
        (Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }, Curve::Circle { .. } | Curve::Ellipse { .. }) => {
            intersect_conic_bezier(cb, ca, ra, ca, cb, true, band, &mut out);
        }
        (
            Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. },
            Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. },
        ) => {
            intersect_bezier_bezier(ca, ra, cb, rb, band, &mut out);
        }
    }
    out
}

/// Exact closed-form `Line × Ellipse` intersection using the ellipse support function `h_ell = hypot(a*dy, b*dx)`
/// and cancellation-free factored chord half-width `(h_ell - |h_line|) * (h_ell + |h_line|)`.
#[allow(clippy::too_many_arguments)]
fn intersect_line_ellipse(o: V2, d: V2, c: V2, a: f64, b: f64, phi: f64, swapped: bool, band: f64, out: &mut Inter) {
    let s0 = dot2(sub2(c, o), d);
    let p_base = add2(o, mul2(d, s0));
    let (e1, e2) = ell_axes(phi);
    let w0 = sub2(p_base, c);
    let (wx, wy) = (dot2(w0, e1), dot2(w0, e2));
    let (dx, dy) = (dot2(d, e1), dot2(d, e2));

    // Exact signed Euclidean distance from ellipse center to the line along unit normal (-dy, dx)
    let h_line = -dy * wx + dx * wy;
    // Exact Euclidean support distance of the ellipse along (-dy, dx)
    let h_ell = (a * dy).hypot(b * dx);
    if h_ell <= 0.0 {
        return;
    }
    let h_ell_sq = h_ell * h_ell;
    let abs_hl = h_line.abs();
    if abs_hl > h_ell + band {
        return;
    }
    let u_mid = -(b * b * wx * dx + a * a * wy * dy) / h_ell_sq;
    if (abs_hl - h_ell).abs() <= band {
        out.graze.push(add2(p_base, mul2(d, u_mid)));
        return;
    }
    let u_half = a * b * ((h_ell - abs_hl) * (h_ell + abs_hl)).max(0.0).sqrt() / h_ell_sq;
    for sg in [-1.0, 1.0] {
        let mut u = u_mid + sg * u_half;
        // One exact Newton polish step on ((wx + u*dx)/a)^2 + ((wy + u*dy)/b)^2 - 1 = 0
        let x = (wx + u * dx) / a;
        let y = (wy + u * dy) / b;
        let f = x * x + y * y - 1.0;
        let df = 2.0 * (x * dx / a + y * dy / b);
        if df.abs() > 1e-30 {
            u -= f / df;
        }
        let p = add2(p_base, mul2(d, u));
        let t_line = s0 + u;
        let t_ell = closest_ellipse_param(c, a, b, phi, p);
        if swapped {
            out.hits.push(Hit { p, ta: t_ell, tb: t_line });
        } else {
            out.hits.push(Hit { p, ta: t_line, tb: t_ell });
        }
    }
}

/// Exact closed-form quartic `Ellipse × Ellipse` (and `Circle × Ellipse`) solver:
/// 1. Order conics so the better-conditioned ellipse defines the normalized implicit frame `(X/a2)^2 + (Y/b2)^2 - 1 = 0`.
/// 2. Pick a cardinal/diagonal phase shift `t_pole` maximizing `|g(t_pole + pi)|` so the Weierstrass quartic
///    `P(w) = c4 w^4 + c3 w^3 + c2 w^2 + c1 w + c0` has `|c4| >= ||g||_inf / sqrt(5)` (zero missed roots at infinity).
/// 3. Isolate all critical points of `P'(w) = 0` via `solve_monic_cubic` and solve every monotone sign-change interval
///    by safeguarded Newton-bisection, followed by trigonometric + coupled 2D Newton polish to `< 1e-15`.
/// 4. Classify shallow sub-band crossings, exact/near-miss tangencies (`graze`), and near-coincident conics (`near`)
///    against exact Euclidean `sdf`.
#[allow(clippy::too_many_arguments)]
fn intersect_ellipse_ellipse(
    c1: V2,
    a1: f64,
    b1: f64,
    p1: f64,
    c2: V2,
    a2: f64,
    b2: f64,
    p2: f64,
    ca: &Curve,
    cb: &Curve,
    band: f64,
    out: &mut Inter,
) {
    // Fast exact AABB separation check (padded by band)
    let rmax1 = a1.max(b1);
    let rmax2 = a2.max(b2);
    if dist2(c1, c2) > rmax1 + rmax2 + band {
        return;
    }

    // Parameterize E_param and test against normalized implicit E_imp (pick larger min-axis as E_imp for best conditioning)
    let swap = a1.min(b1) > a2.min(b2);
    let ((cp, ap, bp, phip), (ci, ai, bi, phii)) =
        if swap { ((c2, a2, b2, p2), (c1, a1, b1, p1)) } else { ((c1, a1, b1, p1), (c2, a2, b2, p2)) };
    let c_param = Curve::Ellipse { c: cp, a: ap, b: bp, phi: phip };
    let c_imp = Curve::Ellipse { c: ci, a: ai, b: bi, phi: phii };
    let scale = rmax1.max(rmax2).max(1e-30);

    let (ep1, ep2) = ell_axes(phip);
    let (ei1, ei2) = ell_axes(phii);
    let dc = sub2(cp, ci);
    let p0_norm = [dot2(dc, ei1) / ai, dot2(dc, ei2) / bi];
    let u_norm = [ap * dot2(ep1, ei1) / ai, ap * dot2(ep1, ei2) / bi];
    let v_norm = [bp * dot2(ep2, ei1) / ai, bp * dot2(ep2, ei2) / bi];

    let eval_g = |t: f64| -> (f64, f64) {
        let (s, co) = t.sin_cos();
        let x = p0_norm[0] + u_norm[0] * co + v_norm[0] * s;
        let y = p0_norm[1] + u_norm[1] * co + v_norm[1] * s;
        let dx = -u_norm[0] * s + v_norm[0] * co;
        let dy = -u_norm[1] * s + v_norm[1] * co;
        (x * x + y * y - 1.0, 2.0 * (x * dx + y * dy))
    };

    // Select t_pole among {0, pi/2, pi, -pi/2, pi/4} maximizing |g(t_pole + pi)|
    let poles = [0.0, FRAC_PI_2, PI, -FRAC_PI_2, FRAC_PI_4];
    let mut t_pole = 0.0;
    let mut best_c4 = -1.0_f64;
    for &tp in &poles {
        let g_inf = eval_g(tp + PI).0.abs();
        if g_inf > best_c4 {
            best_c4 = g_inf;
            t_pole = tp;
        }
    }

    // If ||g||_inf is tiny, check Euclidean separation around E_param -> nearly coincident!
    if best_c4 <= 1e-13 {
        let max_sdf = (0..16)
            .map(|i| c_imp.sdf(c_param.eval(TAU * i as f64 / 16.0)).unwrap_or(0.0).abs())
            .fold(0.0_f64, f64::max);
        if max_sdf <= band {
            out.near = true;
        }
        return;
    }

    let (sp, cop) = t_pole.sin_cos();
    let u_hat = [u_norm[0] * cop + v_norm[0] * sp, u_norm[1] * cop + v_norm[1] * sp];
    let v_hat = [-u_norm[0] * sp + v_norm[0] * cop, -u_norm[1] * sp + v_norm[1] * cop];

    let va = sub2(p0_norm, u_hat);
    let vb = mul2(v_hat, 2.0);
    let vc = add2(p0_norm, u_hat);

    let c4 = dot2(va, va) - 1.0;
    let c3 = 2.0 * dot2(va, vb);
    let c2_coeff = dot2(vb, vb) + 2.0 * dot2(va, vc) - 2.0;
    let c1_coeff = 2.0 * dot2(vb, vc);
    let c0 = dot2(vc, vc) - 1.0;

    let inv_c4 = 1.0 / c4;
    let (a3, a2_q, a1_q, a0_q) = (c3 * inv_c4, c2_coeff * inv_c4, c1_coeff * inv_c4, c0 * inv_c4);
    let poly = |w: f64| (((w + a3) * w + a2_q) * w + a1_q) * w + a0_q;
    let dpoly = |w: f64| ((4.0 * w + 3.0 * a3) * w + 2.0 * a2_q) * w + a1_q;

    let mut crit = [0.0; 3];
    let n_crit = solve_monic_cubic(0.75 * a3, 0.5 * a2_q, 0.25 * a1_q, &mut crit);

    // Build monotone intervals (-inf, crit[0]], [crit[0], crit[1]], ..., [crit[n-1], +inf)
    let w_bound = {
        let mut bnd = 2.0 + a3.abs() + a2_q.abs().sqrt() + crit[..n_crit].iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        while (poly(-bnd) <= 0.0 || poly(bnd) <= 0.0) && bnd < 1e100 {
            bnd *= 2.0;
        }
        bnd
    };

    let mut knots = Vec::with_capacity(n_crit + 2);
    knots.push(-w_bound);
    for &r in &crit[..n_crit] {
        if r > -w_bound && r < w_bound {
            knots.push(r);
        }
    }
    knots.push(w_bound);

    let w_to_t = |w: f64| (t_pole + 2.0 * w.atan()).rem_euclid(TAU);
    let polish_t_root = |mut t: f64| -> f64 {
        for _ in 0..12 {
            let (g, dg) = eval_g(t);
            if g.abs() <= 1e-16 || dg.abs() <= 1e-30 {
                break;
            }
            let step = (g / dg).clamp(-0.25, 0.25);
            t = (t - step).rem_euclid(TAU);
            if step.abs() <= 1e-16 {
                break;
            }
        }
        t
    };

    // Collect strict sign-change crossing roots of P(w) without pre-merging split double roots
    // so topological parity stays even and shallow/double-root intervals collapse cleanly into `graze`.
    let mut raw_crossings: Vec<f64> = Vec::with_capacity(4);
    for win in knots.windows(2) {
        let (lo, hi) = (win[0], win[1]);
        let (plo, phi_v) = (poly(lo), poly(hi));
        if (plo < 0.0) != (phi_v < 0.0) {
            let w_root = polish_bracketed_root(&poly, &dpoly, lo, hi);
            let t_root = polish_t_root(w_to_t(w_root));
            raw_crossings.push(t_root);
        }
    }
    raw_crossings.sort_by(f64::total_cmp);

    let sdf_at = |t: f64| c_imp.sdf(c_param.eval(t)).unwrap_or(0.0);

    // Refine minimum of |sdf| on an interval [ta, tb] (tb >= ta) via golden-section search
    let extremum_abs_sdf = |ta: f64, tb: f64, maximize: bool| -> (f64, f64) {
        let (mut lo, mut hi) = (ta, tb);
        let gr = (5.0_f64.sqrt() - 1.0) * 0.5;
        let mut x1 = hi - gr * (hi - lo);
        let mut x2 = lo + gr * (hi - lo);
        let mut f1 = sdf_at(x1).abs();
        let mut f2 = sdf_at(x2).abs();
        for _ in 0..64 {
            if (hi - lo) <= 1e-14 {
                break;
            }
            let pick_left = if maximize { f1 > f2 } else { f1 < f2 };
            if pick_left {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - gr * (hi - lo);
                f1 = sdf_at(x1).abs();
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + gr * (hi - lo);
                f2 = sdf_at(x2).abs();
            }
        }
        let tm = 0.5 * (lo + hi);
        (tm.rem_euclid(TAU), sdf_at(tm).abs())
    };

    let push_graze = |p: V2, out: &mut Inter| {
        let merge_r = (4.0 * band).max(1e-11 * scale);
        if out.graze.iter().all(|g| dist2(*g, p) > merge_r) && out.hits.iter().all(|h| dist2(h.p, p) > merge_r) {
            out.graze.push(p);
        }
    };

    // Evaluate cyclic intervals between consecutive crossings to detect near-coincidence or shallow sub-band grazes
    let m = raw_crossings.len();
    let mut consumed = vec![false; m];
    if m >= 2 {
        let mut arc_max: Vec<(f64, f64)> = Vec::with_capacity(m);
        for i in 0..m {
            let ta = raw_crossings[i];
            let tb = if i + 1 < m { raw_crossings[i + 1] } else { raw_crossings[0] + TAU };
            // Seed maximum check with midpoint and any critical points inside (ta, tb)
            let mut best = extremum_abs_sdf(ta, tb, true);
            for &r in &crit[..n_crit] {
                let tc = wrap_from(w_to_t(r), ta);
                if tc > ta && tc < tb {
                    let v = sdf_at(tc).abs();
                    if v > best.1 {
                        best = (tc.rem_euclid(TAU), v);
                    }
                }
            }
            arc_max.push(best);
        }
        if arc_max.iter().all(|&(_, mx)| mx <= band) {
            out.near = true;
            return;
        }
        for i in 0..m {
            let j = (i + 1) % m;
            if !consumed[i] && !consumed[j] && arc_max[i].1 <= band {
                consumed[i] = true;
                consumed[j] = true;
                let tg = arc_max[i].0;
                let p_param = c_param.eval(tg);
                let p_imp = c_imp.closest(p_param).1;
                push_graze(mul2(add2(p_param, p_imp), 0.5), out);
            }
        }
    }

    // Emit surviving transverse hits polished by coupled 2D Newton to < 1e-15
    for (i, &t_init) in raw_crossings.iter().enumerate() {
        if consumed[i] {
            continue;
        }
        let p_seed = c_param.eval(t_init);
        let (mut ta, mut tb) = if swap { (c_imp.closest(p_seed).0, t_init) } else { (t_init, c_imp.closest(p_seed).0) };
        let p = polish_coupled_2d(ca, cb, &mut ta, &mut tb, scale);
        if ca.periodic() {
            ta = ta.rem_euclid(TAU);
        }
        if cb.periodic() {
            tb = tb.rem_euclid(TAU);
        }
        if cross2(ca.tangent(ta), cb.tangent(tb)).abs() <= 1e-7
            && (sdf_at(t_init - 1e-3) < 0.0) == (sdf_at(t_init + 1e-3) < 0.0)
        {
            push_graze(p, out);
            continue;
        }
        if out.hits.iter().all(|h| dist2(h.p, p) > 1e-11 * scale) {
            out.hits.push(Hit { p, ta, tb });
        }
    }

    // Check non-crossing critical points (exact double roots or external/internal near-tangent grazes)
    let mut cand_t: Vec<f64> = crit[..n_crit].iter().map(|&r| w_to_t(r)).collect();
    // Include t_pole + PI in case an extremum sits right at w = infinity
    cand_t.push((t_pole + PI).rem_euclid(TAU));
    cand_t.sort_by(f64::total_cmp);
    for &tc in &cand_t {
        let win = 0.25_f64;
        let (tmin, dmin) = extremum_abs_sdf(tc - win, tc + win, false);
        if dmin <= band {
            // Skip if tmin lies near an already-emitted transverse hit
            let p_param = c_param.eval(tmin);
            let p_imp = c_imp.closest(p_param).1;
            let pm = mul2(add2(p_param, p_imp), 0.5);
            push_graze(pm, out);
        }
    }

    // If zero hits and zero grazes, check global max distance in case curves are concentric within band
    if out.hits.is_empty() && out.graze.is_empty() {
        let max_sdf = (0..16).map(|i| sdf_at(TAU * i as f64 / 16.0).abs()).fold(0.0_f64, f64::max);
        if max_sdf <= band {
            out.near = true;
        }
    }
}

/// Coupled 2D Newton refinement solving `ca.eval(ta) - cb.eval(tb) = [0, 0]` to machine precision.
fn polish_coupled_2d(ca: &Curve, cb: &Curve, ta: &mut f64, tb: &mut f64, scale: f64) -> V2 {
    for _ in 0..10 {
        let pa = ca.eval(*ta);
        let pb = cb.eval(*tb);
        let err = sub2(pa, pb);
        if norm2(err) <= 1e-15 * scale {
            return mul2(add2(pa, pb), 0.5);
        }
        let da = ca.deriv(*ta);
        let db = cb.deriv(*tb);
        // Solve da * dta - db * dtb = -err  =>  det = -da_x * db_y + da_y * db_x = -cross2(da, db)
        let det = cross2(da, db);
        let denom_scale = norm2(da) * norm2(db);
        if det.abs() <= 1e-12 * denom_scale || denom_scale <= 1e-60 {
            break;
        }
        // dta = cross2(db, err) / cross2(da, db)? Let's verify:
        // cross2(da * dta - db * dtb, db) = dta * cross2(da, db) = cross2(-err, db) = -cross2(err, db)
        // cross2(da, da * dta - db * dtb) = -dtb * cross2(da, db) = cross2(da, -err) = -cross2(da, err) => dtb = cross2(da, err) / det? Wait:
        // Check: -dtb * det = -cross2(da, err) => dtb = cross2(da, err) / det? Wait:
        // If da = [1, 0], db = [0, 1], err = [ex, ey]: det = 1.
        // Equation: [dta, -dtb] = [-ex, -ey] => dta = -ex, dtb = +ey!
        // Formula: -cross2(err, db) / det = -(ex * 1 - ey * 0) / 1 = -ex (MATCHES dta!).
        // Formula: -cross2(da, err) / det? cross2([1,0], [ex,ey]) = ey, so +cross2(da, err)? Wait:
        // cross2(da, da * dta - db * dtb) = -dtb * cross2(da, db) = -dtb * det.
        // RHS: cross2(da, -err) = -cross2(da, err).
        // Divide both sides by -det: dtb = +cross2(da, err) / det = +ey / 1 = +ey (MATCHES dtb!!).
        let dta = -cross2(err, db) / det;
        let dtb = cross2(da, err) / det;
        *ta += dta;
        *tb += dtb;
        if !ca.periodic() {
            *ta = (*ta).clamp(-0.1, 1.1);
        }
        if !cb.periodic() {
            *tb = (*tb).clamp(-0.1, 1.1);
        }
        if dta.abs() <= 1e-15 && dtb.abs() <= 1e-15 {
            break;
        }
    }
    mul2(add2(ca.eval(*ta), cb.eval(*tb)), 0.5)
}

/// Elevates a quadratic or cubic Bézier segment `[t0, t1]` to an exact cubic Bézier `[V2; 4]` on `u in [0, 1]`.
fn bezier_sub_cubic(c: &Curve, t0: f64, t1: f64) -> [V2; 4] {
    match *c {
        Curve::QuadraticBezier { p0, p1, p2 } => {
            let q0 = quad_blossom(p0, p1, p2, t0, t0);
            let q1 = quad_blossom(p0, p1, p2, t0, t1);
            let q2 = quad_blossom(p0, p1, p2, t1, t1);
            [
                q0,
                [(q0[0] + 2.0 * q1[0]) / 3.0, (q0[1] + 2.0 * q1[1]) / 3.0],
                [(2.0 * q1[0] + q2[0]) / 3.0, (2.0 * q1[1] + q2[1]) / 3.0],
                q2,
            ]
        }
        Curve::CubicBezier { p0, p1, p2, p3 } => [
            cubic_blossom(p0, p1, p2, p3, t0, t0, t0),
            cubic_blossom(p0, p1, p2, p3, t0, t0, t1),
            cubic_blossom(p0, p1, p2, p3, t0, t1, t1),
            cubic_blossom(p0, p1, p2, p3, t1, t1, t1),
        ],
        _ => unreachable!(),
    }
}

/// Exact `Line × Bezier` intersection using exact Euclidean signed-distance Bernstein polynomial `n . (B(t) - o)`.
#[allow(clippy::too_many_arguments)]
fn intersect_line_bezier(
    o: V2,
    d: V2,
    r_line: (f64, f64),
    bez: &Curve,
    r_bez: (f64, f64),
    ca: &Curve,
    cb: &Curve,
    swapped: bool,
    band: f64,
    out: &mut Inter,
) {
    let (b0, b1) = (r_bez.0.min(r_bez.1), r_bez.0.max(r_bez.1));
    let span = b1 - b0;
    if span <= 0.0 {
        return;
    }
    let n = perp(d);
    let q = bezier_sub_cubic(bez, b0, b1);
    let h = [dot2(n, sub2(q[0], o)), dot2(n, sub2(q[1], o)), dot2(n, sub2(q[2], o)), dot2(n, sub2(q[3], o))];

    // Near-coincidence: entire Bézier control polygon lies within `band` of the line
    if h.iter().all(|v| v.abs() <= band) {
        let (l0, l1) = (r_line.0.min(r_line.1), r_line.0.max(r_line.1));
        let s_pts = [dot2(sub2(q[0], o), d), dot2(sub2(q[3], o), d)];
        let (s_lo, s_hi) = (s_pts[0].min(s_pts[1]), s_pts[0].max(s_pts[1]));
        if s_lo <= l1 + band && l0 <= s_hi + band {
            out.near = true;
        }
        return;
    }
    if h.iter().all(|&v| v > band) || h.iter().all(|&v| v < -band) {
        return;
    }

    let f_dist = |t: f64| dot2(n, sub2(bez.eval(t), o));
    let df_dist = |t: f64| dot2(n, bez.deriv(t));

    // Critical points of f_dist on (b0, b1)
    let mut crits = Vec::with_capacity(4);
    let d0 = h[1] - h[0];
    let d1 = h[2] - h[1];
    let d2 = h[3] - h[2];
    let mut qr = [0.0; 2];
    let nq = solve_quadratic_standard(d0 - 2.0 * d1 + d2, 2.0 * (d1 - d0), d0, &mut qr);
    for &u in &qr[..nq] {
        if u > 0.0 && u < 1.0 {
            crits.push(b0 + u * span);
        }
    }
    crits.sort_by(f64::total_cmp);

    let mut knots = Vec::with_capacity(crits.len() + 2);
    knots.push(b0);
    knots.extend_from_slice(&crits);
    knots.push(b1);

    // Isolate strict sign-change roots on monotone sub-intervals
    let mut roots = Vec::with_capacity(3);
    for win in knots.windows(2) {
        let (lo, hi) = (win[0], win[1]);
        let (flo, fhi) = (f_dist(lo), f_dist(hi));
        if flo == 0.0 {
            push_unique_root(&mut roots, lo);
        } else if (flo < 0.0) != (fhi < 0.0) {
            push_unique_root(&mut roots, polish_bracketed_root(&f_dist, &df_dist, lo, hi));
        }
    }
    if f_dist(b1) == 0.0 {
        push_unique_root(&mut roots, b1);
    }
    roots.sort_by(f64::total_cmp);

    let scale = bez.bbox(b0, b1).diagonal().max(1e-30);
    let mut consumed = vec![false; roots.len()];
    for i in 0..roots.len().saturating_sub(1) {
        if consumed[i] {
            continue;
        }
        let (ta, tb) = (roots[i], roots[i + 1]);
        let tm = crits.iter().copied().find(|&c| c > ta && c < tb).unwrap_or(0.5 * (ta + tb));
        if f_dist(tm).abs() <= band {
            consumed[i] = true;
            consumed[i + 1] = true;
            let p_b = bez.eval(tm);
            let p_l = add2(o, mul2(d, dot2(sub2(p_b, o), d)));
            out.graze.push(mul2(add2(p_b, p_l), 0.5));
        }
    }

    for (i, &t_b) in roots.iter().enumerate() {
        if consumed[i] {
            continue;
        }
        // Check if root is strictly an interior tangent touch without crossing deeper than band on one side
        let eps_probe = 1e-4 * span;
        let left_max = f_dist((t_b - eps_probe).max(b0)).abs().max(f_dist(b0).abs());
        let right_max = f_dist((t_b + eps_probe).min(b1)).abs().max(f_dist(b1).abs());
        if t_b > b0 + 1e-9 * span
            && t_b < b1 - 1e-9 * span
            && df_dist(t_b).abs() <= 1e-8 * scale
            && (f_dist((t_b - eps_probe).max(b0)) < 0.0) == (f_dist((t_b + eps_probe).min(b1)) < 0.0)
            && left_max.min(right_max) > band
        {
            out.graze.push(bez.eval(t_b));
            continue;
        }
        let p_seed = bez.eval(t_b);
        let t_l = dot2(sub2(p_seed, o), d);
        let (mut ta, mut tb) = if swapped { (t_b, t_l) } else { (t_l, t_b) };
        let p = polish_coupled_2d(ca, cb, &mut ta, &mut tb, scale);
        out.hits.push(Hit { p, ta, tb });
    }

    // Non-crossing interior extrema within `band` -> graze
    for &tc in &crits {
        let dc = f_dist(tc).abs();
        if dc <= band {
            let p_b = bez.eval(tc);
            let p_l = add2(o, mul2(d, dot2(sub2(p_b, o), d)));
            let pm = mul2(add2(p_b, p_l), 0.5);
            let merge_r = (4.0 * band).max(1e-11 * scale);
            if out.graze.iter().all(|g| dist2(*g, pm) > merge_r) && out.hits.iter().all(|h| dist2(h.p, pm) > merge_r) {
                out.graze.push(pm);
            }
        }
    }
}

/// Exact `Circle/Ellipse × Bezier` intersection using exact degree-4 / degree-6 Bernstein polynomial root & critical-point isolation.
#[allow(clippy::too_many_arguments)]
fn intersect_conic_bezier(
    conic: &Curve,
    bez: &Curve,
    r_bez: (f64, f64),
    ca: &Curve,
    cb: &Curve,
    swapped: bool,
    band: f64,
    out: &mut Inter,
) {
    let (b0, b1) = (r_bez.0.min(r_bez.1), r_bez.0.max(r_bez.1));
    let span = b1 - b0;
    if span <= 0.0 {
        return;
    }
    if !conic.bbox(0.0, TAU).pad(band).overlaps(&bez.bbox(b0, b1)) {
        return;
    }
    let (cc, a, b, phi) = match *conic {
        Curve::Circle { c, r } => (c, r, r, 0.0),
        Curve::Ellipse { c, a, b, phi } => (c, a, b, phi),
        _ => unreachable!(),
    };
    let (e1, e2) = ell_axes(phi);
    let to_norm = |p: V2| -> V2 {
        let v = sub2(p, cc);
        [dot2(v, e1) / a, dot2(v, e2) / b]
    };

    // Exact degree-6 Bernstein coefficients of g(u) = ||Q_norm(u)||^2 - 1 on u in [0, 1]
    let q_world = bezier_sub_cubic(bez, b0, b1);
    let q = [to_norm(q_world[0]), to_norm(q_world[1]), to_norm(q_world[2]), to_norm(q_world[3])];
    // Binom(3, i) = [1, 3, 3, 1]; Binom(6, k) = [1, 6, 15, 20, 15, 6, 1]
    let g_bern = [
        dot2(q[0], q[0]) - 1.0,
        (6.0 * dot2(q[0], q[1])) / 6.0 - 1.0,
        (6.0 * dot2(q[0], q[2]) + 9.0 * dot2(q[1], q[1])) / 15.0 - 1.0,
        (2.0 * dot2(q[0], q[3]) + 18.0 * dot2(q[1], q[2])) / 20.0 - 1.0,
        (9.0 * dot2(q[2], q[2]) + 6.0 * dot2(q[1], q[3])) / 15.0 - 1.0,
        (6.0 * dot2(q[2], q[3])) / 6.0 - 1.0,
        dot2(q[3], q[3]) - 1.0,
    ];
    let mut dg_bern = [0.0; 6];
    for k in 0..6 {
        dg_bern[k] = 6.0 * (g_bern[k + 1] - g_bern[k]);
    }

    let eval_g = |u: f64| -> (f64, f64) {
        let t = b0 + u * span;
        let p = to_norm(bez.eval(t));
        let dp_w = mul2(bez.deriv(t), span);
        let dp = [dot2(dp_w, e1) / a, dot2(dp_w, e2) / b];
        (dot2(p, p) - 1.0, 2.0 * dot2(p, dp))
    };
    let eval_d2g = |u: f64| -> f64 {
        let t = b0 + u * span;
        let p = to_norm(bez.eval(t));
        let dp_w = mul2(bez.deriv(t), span);
        let dp = [dot2(dp_w, e1) / a, dot2(dp_w, e2) / b];
        let d2p_w = mul2(bez.deriv2(t), span * span);
        let d2p = [dot2(d2p_w, e1) / a, dot2(d2p_w, e2) / b];
        2.0 * (dot2(dp, dp) + dot2(p, d2p))
    };

    let sdf_u = |u: f64| conic.sdf(bez.eval(b0 + u * span)).unwrap_or(0.0);

    // Check near-coincidence across the Bézier segment
    let max_sample_sdf = (0..=16).map(|i| sdf_u(i as f64 / 16.0).abs()).fold(0.0_f64, f64::max);
    if max_sample_sdf <= band {
        out.near = true;
        return;
    }

    let mut u_crits = Vec::with_capacity(6);
    isolate_bernstein_roots(&dg_bern, 0.0, 1.0, &|u| eval_g(u).1, &eval_d2g, &mut u_crits);

    let mut knots = Vec::with_capacity(u_crits.len() + 2);
    knots.push(0.0);
    for &uc in &u_crits {
        if uc > 0.0 && uc < 1.0 {
            knots.push(uc);
        }
    }
    knots.push(1.0);
    knots.sort_by(f64::total_cmp);

    let mut u_roots = Vec::with_capacity(6);
    for win in knots.windows(2) {
        let (lo, hi) = (win[0], win[1]);
        let (glo, ghi) = (eval_g(lo).0, eval_g(hi).0);
        if glo == 0.0 {
            push_unique_root(&mut u_roots, lo);
        } else if (glo < 0.0) != (ghi < 0.0) {
            push_unique_root(&mut u_roots, polish_bracketed_root(&|u| eval_g(u).0, &|u| eval_g(u).1, lo, hi));
        }
    }
    if eval_g(1.0).0 == 0.0 {
        push_unique_root(&mut u_roots, 1.0);
    }
    u_roots.sort_by(f64::total_cmp);

    let scale = conic.bbox(0.0, TAU).diagonal().max(bez.bbox(b0, b1).diagonal()).max(1e-30);
    let push_graze = |p: V2, out: &mut Inter| {
        let merge_r = (4.0 * band).max(1e-11 * scale);
        if out.graze.iter().all(|g| dist2(*g, p) > merge_r) && out.hits.iter().all(|h| dist2(h.p, p) > merge_r) {
            out.graze.push(p);
        }
    };

    let mut consumed = vec![false; u_roots.len()];
    for i in 0..u_roots.len().saturating_sub(1) {
        if consumed[i] {
            continue;
        }
        let (ua, ub) = (u_roots[i], u_roots[i + 1]);
        let um = u_crits.iter().copied().find(|&c| c > ua && c < ub).unwrap_or(0.5 * (ua + ub));
        // Golden-section maximize |sdf| on [ua, ub]
        let (mut lo, mut hi) = (ua, ub);
        let gr = (5.0_f64.sqrt() - 1.0) * 0.5;
        for _ in 0..48 {
            let x1 = hi - gr * (hi - lo);
            let x2 = lo + gr * (hi - lo);
            if sdf_u(x1).abs() > sdf_u(x2).abs() {
                hi = x2;
            } else {
                lo = x1;
            }
        }
        let u_peak = if sdf_u(um).abs() > sdf_u(0.5 * (lo + hi)).abs() { um } else { 0.5 * (lo + hi) };
        if sdf_u(u_peak).abs() <= band {
            consumed[i] = true;
            consumed[i + 1] = true;
            let pb = bez.eval(b0 + u_peak * span);
            let pc = conic.closest(pb).1;
            push_graze(mul2(add2(pb, pc), 0.5), out);
        }
    }

    for (i, &ur) in u_roots.iter().enumerate() {
        if consumed[i] {
            continue;
        }
        let t_bez = b0 + ur * span;
        let p_seed = bez.eval(t_bez);
        let t_conic = conic.closest(p_seed).0;
        let (mut ta, mut tb) = if swapped { (t_bez, t_conic) } else { (t_conic, t_bez) };
        let p = polish_coupled_2d(ca, cb, &mut ta, &mut tb, scale);
        if ca.periodic() {
            ta = ta.rem_euclid(TAU);
        }
        if cb.periodic() {
            tb = tb.rem_euclid(TAU);
        }
        if ur > 1e-6
            && ur < 1.0 - 1e-6
            && cross2(ca.tangent(ta), cb.tangent(tb)).abs() <= 1e-7
            && (sdf_u((ur - 1e-3).max(0.0)) < 0.0) == (sdf_u((ur + 1e-3).min(1.0)) < 0.0)
        {
            push_graze(p, out);
            continue;
        }
        if out.hits.iter().all(|h| dist2(h.p, p) > 1e-11 * scale) {
            out.hits.push(Hit { p, ta, tb });
        }
    }

    // Non-crossing interior extrema within `band` -> graze
    for &uc in &u_crits {
        let (mut lo, mut hi) = ((uc - 0.05).max(0.0), (uc + 0.05).min(1.0));
        let gr = (5.0_f64.sqrt() - 1.0) * 0.5;
        for _ in 0..48 {
            let x1 = hi - gr * (hi - lo);
            let x2 = lo + gr * (hi - lo);
            if sdf_u(x1).abs() < sdf_u(x2).abs() {
                hi = x2;
            } else {
                lo = x1;
            }
        }
        let u_min = 0.5 * (lo + hi);
        if sdf_u(u_min).abs() <= band {
            let pb = bez.eval(b0 + u_min * span);
            let pc = conic.closest(pb).1;
            push_graze(mul2(add2(pb, pc), 0.5), out);
        }
    }
}

/// De Casteljau fat-line Bézier clipping + coupled 2D Newton refinement for `Bezier × Bezier` intersections,
/// with accurate `graze` and `near`-coincidence detection.
fn intersect_bezier_bezier(ca: &Curve, ra: (f64, f64), cb: &Curve, rb: (f64, f64), band: f64, out: &mut Inter) {
    let (a0, a1) = (ra.0.min(ra.1), ra.0.max(ra.1));
    let (b0, b1) = (rb.0.min(rb.1), rb.0.max(rb.1));
    if a1 <= a0 || b1 <= b0 {
        return;
    }
    let bba_full = ca.bbox(a0, a1);
    let bbb_full = cb.bbox(b0, b1);
    if !bba_full.pad(band).overlaps(&bbb_full) {
        return;
    }
    let scale = bba_full.diagonal().max(bbb_full.diagonal()).max(1e-30);

    // Check near-coincidence: if every sample along ca[a0..a1] (or cb[b0..b1]) stays within `band` of the other segment
    let dist_to_sub = |c: &Curve, lo: f64, hi: f64, p: V2| -> (f64, f64) {
        let (t, q) = c.closest(p);
        if t >= lo && t <= hi {
            (t, dist2(p, q))
        } else {
            let (p_lo, p_hi) = (c.eval(lo), c.eval(hi));
            let (d_lo, d_hi) = (dist2(p, p_lo), dist2(p, p_hi));
            if d_lo <= d_hi {
                (lo, d_lo)
            } else {
                (hi, d_hi)
            }
        }
    };
    let a_on_b_max =
        (0..=12).map(|i| dist_to_sub(cb, b0, b1, ca.eval(a0 + (a1 - a0) * i as f64 / 12.0)).1).fold(0.0_f64, f64::max);
    let b_on_a_max =
        (0..=12).map(|i| dist_to_sub(ca, a0, a1, cb.eval(b0 + (b1 - b0) * i as f64 / 12.0)).1).fold(0.0_f64, f64::max);
    if a_on_b_max <= band || b_on_a_max <= band {
        out.near = true;
        return;
    }

    let qa_init = bezier_sub_cubic(ca, a0, a1);
    let qb_init = bezier_sub_cubic(cb, b0, b1);

    type BezierClipState = (f64, f64, [V2; 4], f64, f64, [V2; 4], u8, bool);
    let leaf_eps = (1e-8 * scale).max(1e-13);
    let mut stack: Vec<BezierClipState> = Vec::with_capacity(32);
    stack.push((a0, a1, qa_init, b0, b1, qb_init, 0, false));

    let mut cand_pairs: Vec<(f64, f64)> = Vec::new();

    while let Some((ta0, ta1, qa, tb0, tb1, qb, depth, swapped_clip)) = stack.pop() {
        let bba = ctrl_bbox(&qa);
        let bbb = ctrl_bbox(&qb);
        if !bba.pad(band).overlaps(&bbb) {
            continue;
        }
        let da = ctrl_diag(&qa);
        let db = ctrl_diag(&qb);
        if (da.max(db) <= leaf_eps && (ta1 - ta0).max(tb1 - tb0) <= 1e-6) || depth >= 42 {
            let tam = 0.5 * (ta0 + ta1);
            let tbm = 0.5 * (tb0 + tb1);
            if cand_pairs.iter().all(|&(x, y)| (x - tam).abs() > 1e-4 || (y - tbm).abs() > 1e-4) {
                cand_pairs.push((tam, tbm));
            }
            continue;
        }

        // Fat-line clip `qa` against `qb` (padded by `band` so tangent grazes are retained)
        if let Some((u0, u1)) = fat_line_clip_cubic(&qa, &qb, band) {
            if u1 < u0 {
                continue;
            }
            if u1 - u0 < 0.75 {
                let nta0 = ta0 + u0 * (ta1 - ta0);
                let nta1 = ta0 + u1 * (ta1 - ta0);
                let nqa = bezier_sub_cubic(ca, nta0, nta1);
                if !swapped_clip {
                    if let Some((v0, v1)) = fat_line_clip_cubic(&qb, &nqa, band) {
                        if v1 < v0 {
                            continue;
                        }
                        if v1 - v0 < 0.75 {
                            let ntb0 = tb0 + v0 * (tb1 - tb0);
                            let ntb1 = tb0 + v1 * (tb1 - tb0);
                            let nqb = bezier_sub_cubic(cb, ntb0, ntb1);
                            stack.push((nta0, nta1, nqa, ntb0, ntb1, nqb, depth + 1, false));
                            continue;
                        }
                    }
                }
                stack.push((nta0, nta1, nqa, tb0, tb1, qb, depth + 1, !swapped_clip));
                continue;
            }
        }

        // Fallback bisection on the spatially larger curve
        if da >= db {
            let tam = 0.5 * (ta0 + ta1);
            let (qa_l, qa_r) = split_cubic_mid(&qa);
            stack.push((tam, ta1, qa_r, tb0, tb1, qb, depth + 1, false));
            stack.push((ta0, tam, qa_l, tb0, tb1, qb, depth + 1, false));
        } else {
            let tbm = 0.5 * (tb0 + tb1);
            let (qb_l, qb_r) = split_cubic_mid(&qb);
            stack.push((ta0, ta1, qa, tbm, tb1, qb_r, depth + 1, false));
            stack.push((ta0, ta1, qa, tb0, tbm, qb_l, depth + 1, false));
        }
    }

    // Refine every candidate leaf: coupled 2D Newton for transverse crossings + 1D distance minimization for tangencies
    let eps_a = 1e-9 * (a1 - a0);
    let eps_b = 1e-9 * (b1 - b0);
    for (ta_seed, tb_seed) in cand_pairs {
        let (mut ta, mut tb) = (ta_seed, tb_seed);
        let p = polish_coupled_2d(ca, cb, &mut ta, &mut tb, scale);
        let d_res = dist2(ca.eval(ta), cb.eval(tb));
        let in_dom = ta >= a0 - eps_a && ta <= a1 + eps_a && tb >= b0 - eps_b && tb <= b1 + eps_b;

        if in_dom && d_res <= 1e-12 * scale {
            let ta_c = ta.clamp(a0, a1);
            let tb_c = tb.clamp(b0, b1);
            let tga = ca.tangent(ta_c);
            let tgb = cb.tangent(tb_c);
            let sin_ang = cross2(tga, tgb).abs();

            // Check if curves cross transversely deeper than `band` or merely kiss tangentially
            let probe = 1e-3 * (a1 - a0);
            let nb = perp(tgb);
            let side_lo = dot2(
                nb,
                sub2(
                    ca.eval((ta_c - probe).max(a0)),
                    cb.eval(dist_to_sub(cb, b0, b1, ca.eval((ta_c - probe).max(a0))).0),
                ),
            );
            let side_hi = dot2(
                nb,
                sub2(
                    ca.eval((ta_c + probe).min(a1)),
                    cb.eval(dist_to_sub(cb, b0, b1, ca.eval((ta_c + probe).min(a1))).0),
                ),
            );
            let is_tangent_graze =
                sin_ang <= 1e-7 && ((side_lo < 0.0) == (side_hi < 0.0) || side_lo.abs().min(side_hi.abs()) <= band);

            if is_tangent_graze {
                let merge_r = (4.0 * band).max(1e-11 * scale);
                if out.graze.iter().all(|g| dist2(*g, p) > merge_r) && out.hits.iter().all(|h| dist2(h.p, p) > merge_r)
                {
                    out.graze.push(p);
                }
            } else if out.hits.iter().all(|h| dist2(h.p, p) > 1e-10 * scale) {
                out.hits.push(Hit { p, ta: ta_c, tb: tb_c });
            }
            continue;
        }

        // Minimize distance over local neighborhood around ta_seed for non-crossing / near-singular tangent graze
        let win = 0.02 * (a1 - a0);
        let (mut lo, mut hi) = ((ta_seed - win).max(a0), (ta_seed + win).min(a1));
        let gr = (5.0_f64.sqrt() - 1.0) * 0.5;
        for _ in 0..56 {
            let x1 = hi - gr * (hi - lo);
            let x2 = lo + gr * (hi - lo);
            if dist_to_sub(cb, b0, b1, ca.eval(x1)).1 < dist_to_sub(cb, b0, b1, ca.eval(x2)).1 {
                hi = x2;
            } else {
                lo = x1;
            }
        }
        let ta_min = 0.5 * (lo + hi);
        let pa = ca.eval(ta_min);
        let (tb_min, d_min) = dist_to_sub(cb, b0, b1, pa);
        let pb = cb.eval(tb_min);
        let pm = mul2(add2(pa, pb), 0.5);
        if d_min <= 1e-12 * scale {
            // Check whether it crosses transversely (e.g. inflection crossing where Jacobian vanished at seed)
            let probe = 1e-3 * (a1 - a0);
            let nb = perp(cb.tangent(tb_min));
            let s_lo = dot2(
                nb,
                sub2(
                    ca.eval((ta_min - probe).max(a0)),
                    cb.eval(dist_to_sub(cb, b0, b1, ca.eval((ta_min - probe).max(a0))).0),
                ),
            );
            let s_hi = dot2(
                nb,
                sub2(
                    ca.eval((ta_min + probe).min(a1)),
                    cb.eval(dist_to_sub(cb, b0, b1, ca.eval((ta_min + probe).min(a1))).0),
                ),
            );
            if (s_lo < 0.0) != (s_hi < 0.0) && s_lo.abs() > band && s_hi.abs() > band {
                if out.hits.iter().all(|h| dist2(h.p, pm) > 1e-10 * scale) {
                    out.hits.push(Hit { p: pm, ta: ta_min, tb: tb_min });
                }
            } else {
                let merge_r = (4.0 * band).max(1e-11 * scale);
                if out.graze.iter().all(|g| dist2(*g, pm) > merge_r)
                    && out.hits.iter().all(|h| dist2(h.p, pm) > merge_r)
                {
                    out.graze.push(pm);
                }
            }
        } else if d_min <= band {
            let merge_r = (4.0 * band).max(1e-11 * scale);
            if out.graze.iter().all(|g| dist2(*g, pm) > merge_r) && out.hits.iter().all(|h| dist2(h.p, pm) > merge_r) {
                out.graze.push(pm);
            }
        }
    }

    // Collapse pairs of ultra-shallow sub-band hits along ca if their peak separation <= band
    if out.hits.len() >= 2 {
        out.hits.sort_by(|x, y| x.ta.total_cmp(&y.ta));
        let mut keep = vec![true; out.hits.len()];
        for i in 0..out.hits.len() - 1 {
            if !keep[i] {
                continue;
            }
            let (ta_i, ta_j) = (out.hits[i].ta, out.hits[i + 1].ta);
            let peak = (1..8)
                .map(|k| dist_to_sub(cb, b0, b1, ca.eval(ta_i + (ta_j - ta_i) * k as f64 / 8.0)).1)
                .fold(0.0_f64, f64::max);
            if peak <= band {
                keep[i] = false;
                keep[i + 1] = false;
                let pm = ca.eval(0.5 * (ta_i + ta_j));
                let merge_r = (4.0 * band).max(1e-11 * scale);
                if out.graze.iter().all(|g| dist2(*g, pm) > merge_r) {
                    out.graze.push(pm);
                }
            }
        }
        let mut new_hits = Vec::with_capacity(out.hits.len());
        for (i, h) in out.hits.drain(..).enumerate() {
            if keep[i] {
                new_hits.push(h);
            }
        }
        out.hits = new_hits;
    }
}

fn ctrl_bbox(q: &[V2; 4]) -> Aabb {
    let mut bb = Aabb::EMPTY;
    for p in q {
        bb.grow([p[0], p[1], 0.0]);
    }
    bb
}

fn ctrl_diag(q: &[V2; 4]) -> f64 {
    let bb = ctrl_bbox(q);
    (bb.hi[0] - bb.lo[0]).hypot(bb.hi[1] - bb.lo[1])
}

fn split_cubic_mid(q: &[V2; 4]) -> ([V2; 4], [V2; 4]) {
    let m01 = mul2(add2(q[0], q[1]), 0.5);
    let m12 = mul2(add2(q[1], q[2]), 0.5);
    let m23 = mul2(add2(q[2], q[3]), 0.5);
    let m012 = mul2(add2(m01, m12), 0.5);
    let m123 = mul2(add2(m12, m23), 0.5);
    let mid = mul2(add2(m012, m123), 0.5);
    ([q[0], m01, m012, mid], [mid, m123, m23, q[3]])
}

/// Clips the 4-point distance convex hull `(i/3, d_i)` of `qa` against the `band`-padded fat line of `qb`.
/// Returns `None` if baseline of `qb` is degenerate, `Some((1.0, 0.0))` if disjoint, or `Some((u_min, u_max))`.
fn fat_line_clip_cubic(qa: &[V2; 4], qb: &[V2; 4], band: f64) -> Option<(f64, f64)> {
    let mut base = sub2(qb[3], qb[0]);
    let mut blen = norm2(base);
    if blen <= 1e-30 {
        base = sub2(qb[2], qb[0]);
        blen = norm2(base);
        if blen <= 1e-30 {
            return None;
        }
    }
    let n = perp(mul2(base, 1.0 / blen));
    let d1 = dot2(n, sub2(qb[1], qb[0]));
    let d2 = dot2(n, sub2(qb[2], qb[0]));
    let d3 = dot2(n, sub2(qb[3], qb[0]));
    let d_lo = 0.0_f64.min(d1).min(d2).min(d3) - band;
    let d_hi = 0.0_f64.max(d1).max(d2).max(d3) + band;

    let e = [
        dot2(n, sub2(qa[0], qb[0])),
        dot2(n, sub2(qa[1], qb[0])),
        dot2(n, sub2(qa[2], qb[0])),
        dot2(n, sub2(qa[3], qb[0])),
    ];
    if e.iter().all(|&v| v < d_lo) || e.iter().all(|&v| v > d_hi) {
        return Some((1.0, 0.0));
    }

    // Clip all 6 pairwise segments of the 4-vertex graph {(u_i, e_i)} against [d_lo, d_hi]
    // (their union equals the exact intersection of the 4-point convex hull with the strip [d_lo, d_hi]!)
    let us = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let mut u_min = 1.0_f64;
    let mut u_max = 0.0_f64;
    for i in 0..4 {
        if e[i] >= d_lo && e[i] <= d_hi {
            u_min = u_min.min(us[i]);
            u_max = u_max.max(us[i]);
        }
        for j in (i + 1)..4 {
            let (u_a, e_a, u_b, e_b) = (us[i], e[i], us[j], e[j]);
            let de = e_b - e_a;
            if de.abs() <= 1e-30 {
                continue;
            }
            for bound in [d_lo, d_hi] {
                if (e_a <= bound && bound <= e_b) || (e_b <= bound && bound <= e_a) {
                    let t = ((bound - e_a) / de).clamp(0.0, 1.0);
                    let u_hit = u_a + t * (u_b - u_a);
                    u_min = u_min.min(u_hit);
                    u_max = u_max.max(u_hit);
                }
            }
        }
    }
    Some((u_min.clamp(0.0, 1.0), u_max.clamp(0.0, 1.0)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_ellipse_shallow_90nm_sagitta_on_1mm_returns_both_roots() {
        // Ellipse with semi-axes 1.5 mm x 1.0 mm; horizontal secant line at y = 1.0 mm - 90 nm (90 nm sagitta!)
        let a = 1.5e-3;
        let b = 1.0e-3;
        let sagitta = 90e-9;
        let y_sec = b - sagitta;
        let ell = Curve::Ellipse { c: [0.0, 0.0], a, b, phi: 0.0 };
        let (line, _) = canonical_line([0.0, y_sec], [1.0, 0.0]);

        // Model tol on 1 mm scale: 1e-9 * 3e-3 = 3e-12 m, band = 64 * tol = 1.92e-10 m << 90 nm
        let tol = 3e-12;
        let inter = intersect(&line, &ell, (-1e-2, 1e-2), (0.0, TAU), tol, 64.0);
        assert_eq!(inter.hits.len(), 2, "must detect both shallow-secant crossings: {inter:?}");
        assert!(inter.graze.is_empty());

        let x_exact = a * (1.0 - (y_sec / b).powi(2)).sqrt();
        let mut xs: Vec<f64> = inter.hits.iter().map(|h| h.p[0]).collect();
        xs.sort_by(f64::total_cmp);
        assert!((xs[0] + x_exact).abs() < 1e-15, "left root err: {}", (xs[0] + x_exact).abs());
        assert!((xs[1] - x_exact).abs() < 1e-15, "right root err: {}", (xs[1] - x_exact).abs());
        for h in &inter.hits {
            assert!(dist2(line.eval(h.ta), ell.eval(h.tb)) < 1e-17);
        }

        // Grazing within band at y = b + 0.4 * band
        let band = 64.0 * tol;
        let (line_graze, _) = canonical_line([0.0, b + 0.4 * band], [1.0, 0.0]);
        let g_inter = intersect(&line_graze, &ell, (-1e-2, 1e-2), (0.0, TAU), tol, 64.0);
        assert!(g_inter.hits.is_empty());
        assert_eq!(g_inter.graze.len(), 1);
        assert!(dist2(g_inter.graze[0], [0.0, b]) <= 2.0 * band);
    }

    #[test]
    fn ellipse_ellipse_and_circle_ellipse_all_multiplicities_to_machine_precision() {
        let tol = 1e-9;
        // 4 real crossings: two orthogonal ellipses
        let e1 = Curve::Ellipse { c: [0.1, -0.05], a: 2.0, b: 0.6, phi: 0.3 };
        let e2 = Curve::Ellipse { c: [0.1, -0.05], a: 1.8, b: 0.5, phi: -1.1 };
        let r4 = intersect(&e1, &e2, (0.0, TAU), (0.0, TAU), tol, 64.0);
        assert_eq!(r4.hits.len(), 4, "expected 4 hits, got {r4:?}");
        for h in &r4.hits {
            assert!(dist2(e1.eval(h.ta), e2.eval(h.tb)) < 1e-14);
            assert!(e2.sdf(h.p).unwrap().abs() < 1e-14);
        }

        // 3 contacts (2 crossings + 1 exact internal tangency): circle r=1 at (0,0), ellipse a=1.5, b=0.8 shifted so left end (-a, 0) touches (-1, 0) -> c = (0.5, 0) => right end at +2.0 (outside), left end at -1.0 (tangent!)
        let circ = Curve::Circle { c: [0.0, 0.0], r: 1.0 };
        let ell3 = Curve::Ellipse { c: [0.5, 0.0], a: 1.5, b: 0.7, phi: 0.0 };
        let r3 = intersect(&circ, &ell3, (0.0, TAU), (0.0, TAU), tol, 64.0);
        assert_eq!(r3.hits.len(), 2, "expected 2 crossings: {r3:?}");
        assert_eq!(r3.graze.len(), 1, "expected 1 tangent graze at (-1, 0): {r3:?}");
        assert!(dist2(r3.graze[0], [-1.0, 0.0]) < 1e-7);
        for h in &r3.hits {
            assert!(dist2(circ.eval(h.ta), ell3.eval(h.tb)) < 1e-14);
        }

        // Shallow 90 nm sagitta between Circle (R = 1 mm) and Ellipse (1.5 mm x 1.0 mm)
        let c_mm = Curve::Circle { c: [0.0, 2.0e-3 - 90e-9], r: 1.0e-3 };
        let e_mm = Curve::Ellipse { c: [0.0, 0.0], a: 1.5e-3, b: 1.0e-3, phi: 0.0 };
        let r_shallow = intersect(&c_mm, &e_mm, (0.0, TAU), (0.0, TAU), 3e-12, 64.0);
        assert_eq!(r_shallow.hits.len(), 2, "must resolve 90 nm circle-ellipse sagitta: {r_shallow:?}");
        for h in &r_shallow.hits {
            assert!(dist2(c_mm.eval(h.ta), e_mm.eval(h.tb)) < 1e-17);
        }

        // Near-coincident ellipses
        let e_near = Curve::Ellipse { c: [0.1, -0.05], a: 2.0 + 1e-8, b: 0.6 - 1e-8, phi: 0.3 };
        let r_near = intersect(&e1, &e_near, (0.0, TAU), (0.0, TAU), tol, 64.0);
        assert!(r_near.near);
    }

    #[test]
    fn exact_euclidean_ellipse_sdf_inside_evolute_and_outside() {
        // High-aspect ellipse a = 2.0, b = 1.0; point p = [1.0, 0.0] lies strictly inside the evolute (a^2 - b^2)/a = 1.5!
        // Closest point on x^2/4 + y^2 = 1 to (1, 0) has x = 4/3, y = sqrt(5)/3 => exact Euclidean distance = sqrt(2/3)!
        let ell = Curve::Ellipse { c: [0.0, 0.0], a: 2.0, b: 1.0, phi: 0.0 };
        let d = ell.sdf([1.0, 0.0]).unwrap();
        let exact = -(2.0_f64 / 3.0).sqrt();
        assert!((d - exact).abs() < 1e-15, "got {d}, expected {exact}");

        // Center distance = -min(a, b) = -1.0
        assert!((ell.sdf([0.0, 0.0]).unwrap() + 1.0).abs() < 1e-15);

        // Rotated ellipse: verify |sdf(p)| == dist(p, closest(p)) and gradient unit norm
        let rot = Curve::Ellipse { c: [3.0, -2.0], a: 4.0, b: 0.5, phi: 0.7 };
        for pt in [[3.2, -1.9], [1.0, -2.5], [6.0, 1.0], [3.0, -2.0]] {
            let s = rot.sdf(pt).unwrap();
            let (_, q) = rot.closest(pt);
            assert!((s.abs() - dist2(pt, q)).abs() < 1e-15);
        }
    }

    #[test]
    fn canonical_line_and_ellipse_have_no_sub_tolerance_discontinuities() {
        // Exact rotated 90 deg and 270 deg vertical lines snap to identical canonical [0.0, 1.0]
        let r90 = 90.0_f64.to_radians();
        let r270 = 270.0_f64.to_radians();
        let (l1, rev1) = canonical_line([2.0, 1.0], [r90.cos(), r90.sin()]);
        let (l2, rev2) = canonical_line([2.0, 1.0], [r270.cos(), r270.sin()]);
        assert_eq!(l1, Curve::Line { o: [2.0, 0.0], d: [0.0, 1.0] });
        assert_eq!(l1, l2);
        assert!(!rev1 && rev2);

        // Ellipse phi around 0 has zero 180-deg seam jump across +/- 1e-12
        let e_neg = canonical_ellipse([0.0, 0.0], 2.0, 1.0, -1e-12, 0.0);
        let e_pos = canonical_ellipse([0.0, 0.0], 2.0, 1.0, 1e-12, 0.0);
        assert!(dist2(e_neg.eval(0.0), e_pos.eval(0.0)) < 1e-11);
    }

    #[test]
    fn quadratic_and_cubic_bezier_exact_green_bbox_closest_and_intersections() {
        // Closed lens formed by quadratic Bezier (0,0)->(1,1)->(2,0) (parabola y = x(2-x)/2? Wait: x(t) = 2t, y(t) = 2t(1-t) = x - x^2/2, area under curve on [0,2] = [x^2/2 - x^3/6]_0^2 = 2 - 8/6 = 2/3!) and bottom line (2,0)->(0,0)
        let qb = Curve::QuadraticBezier { p0: [0.0, 0.0], p1: [1.0, 1.0], p2: [2.0, 0.0] };
        let (bot, _) = canonical_line([0.0, 0.0], [1.0, 0.0]);
        let o = [0.7, -0.3];
        // Traversal CCW: bottom (0,0)->(2,0), then qb backwards (t: 1 -> 0) from (2,0) to (0,0)
        let area = 0.5 * (bot.green(0.0, 2.0, o) + qb.green(1.0, 0.0, o));
        assert!((area - 2.0 / 3.0).abs() < 1e-15, "quad bezier area {area} vs 2/3");

        let bb_q = qb.bbox(0.0, 1.0);
        assert!((bb_q.hi[1] - 0.5).abs() < 1e-15);

        // Cubic Bezier arch: x(t) = t, y(t) = 3t(1-t)^2 + 3t^2(1-t) = 3t(1-t), integral_0^1 3t(1-t) dt = 3 * (1/2 - 1/3) = 0.5
        let cb = Curve::CubicBezier { p0: [0.0, 0.0], p1: [1.0 / 3.0, 1.0], p2: [2.0 / 3.0, 1.0], p3: [1.0, 0.0] };
        let area_c = 0.5 * (bot.green(0.0, 1.0, o) + cb.green(1.0, 0.0, o));
        assert!((area_c - 0.5).abs() < 1e-15, "cubic bezier area {area_c} vs 0.5");

        // Closest point orthogonality on S-shaped cubic Bezier
        let s_bez = Curve::CubicBezier { p0: [0.0, 0.0], p1: [1.0, 2.0], p2: [2.0, -2.0], p3: [3.0, 0.0] };
        let query = [1.4, 0.3];
        let (tc, qc) = s_bez.closest(query);
        assert!(tc > 0.0 && tc < 1.0);
        assert!(dot2(sub2(qc, query), s_bez.deriv(tc)).abs() < 1e-13);

        // Cubic x Cubic intersection (crossed S-curves)
        let s_bez2 = Curve::CubicBezier { p0: [0.0, 1.0], p1: [1.0, -1.5], p2: [2.0, 1.5], p3: [3.0, -1.0] };
        let inter = intersect(&s_bez, &s_bez2, (0.0, 1.0), (0.0, 1.0), 1e-9, 64.0);
        assert_eq!(inter.hits.len(), 3, "crossed S-curves must intersect 3 times: {inter:?}");
        for h in &inter.hits {
            assert!(dist2(s_bez.eval(h.ta), s_bez2.eval(h.tb)) < 1e-14);
        }

        // Circle x CubicBezier intersection
        let circ = Curve::Circle { c: [1.5, 0.0], r: 0.8 };
        let ic = intersect(&circ, &s_bez, (0.0, TAU), (0.0, 1.0), 1e-9, 64.0);
        assert_eq!(ic.hits.len(), 2, "circle crosses S-curve twice: {ic:?}");
        for h in &ic.hits {
            assert!(dist2(circ.eval(h.ta), s_bez.eval(h.tb)) < 1e-14);
        }
    }
}
