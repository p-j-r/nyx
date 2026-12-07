// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 3 Track 3A: `Sweep3` (rotation-minimizing Bishop frame along 3D line/arc/Bezier spine)
//! and `Loft3` (smooth C1/C2 cross-section skinning) implementing [`crate::surface3::Surface3`],
//! plus `SweepSolid` / `LoftedSolid` CSG/watertight mesh discretization helpers.

use crate::error::{GeomError, GeomResult};
use crate::expr::Dual;
use crate::math::*;
use crate::model::{Axis, LoftInterp};
use crate::predicates::orient2d;
use crate::prim::{DGeom, LShape};
use crate::surface3::{
    dual_cross3, dual_dot3, dual_norm3, dual_unit3, DualAff3, DualPlane3, Plane3, SurfHit3, Surface3, Surface3Dual,
};
use std::f64::consts::PI;
use std::sync::Arc;

/// 16-point Gauss-Legendre nodes and weights on `[-1, 1]`.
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

// ============================================================================
// 1. 3D Spine Segments & Rotation-Minimizing Bishop Frame
// ============================================================================

/// Parametric 3D spine segment.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum SpineSeg3 {
    Line {
        p0: V3,
        p1: V3,
    },
    /// Circular arc starting at `center + r * u0`, sweeping `sweep` radians around unit `axis`.
    Arc {
        center: V3,
        u0: V3,
        axis: V3,
        r: f64,
        sweep: f64,
    },
    QuadBezier {
        p0: V3,
        p1: V3,
        p2: V3,
    },
    CubicBezier {
        p0: V3,
        p1: V3,
        p2: V3,
        p3: V3,
    },
}

#[inline]
fn clean_sincos(ang: f64) -> (f64, f64) {
    let (mut s, mut c) = ang.sin_cos();
    let snap = |v: f64| -> f64 {
        if v.abs() <= 1e-14 {
            0.0
        } else if (v - 1.0).abs() <= 1e-14 {
            1.0
        } else if (v + 1.0).abs() <= 1e-14 {
            -1.0
        } else {
            v
        }
    };
    s = snap(s);
    c = snap(c);
    (s, c)
}

impl SpineSeg3 {
    /// Constructs a circular arc from `center`, `start` point, rotation `axis`, and signed `sweep_rad`.
    pub fn arc_from_points(center: V3, start: V3, axis: V3, sweep_rad: f64) -> GeomResult<Self> {
        let ax_len = norm3(axis);
        if !ax_len.is_finite() || ax_len <= 1e-15 {
            return Err(GeomError("SpineSeg3::Arc needs a nonzero rotation axis".into()));
        }
        let axis_u = mul3(axis, 1.0 / ax_len);
        let rel = sub3(start, center);
        let proj = sub3(rel, mul3(axis_u, dot3(rel, axis_u)));
        let r = norm3(proj);
        if !r.is_finite() || r <= 1e-15 {
            return Err(GeomError("SpineSeg3::Arc start point lies on the rotation axis".into()));
        }
        if !sweep_rad.is_finite() || sweep_rad.abs() <= 1e-12 {
            return Err(GeomError("SpineSeg3::Arc needs a nonzero sweep angle".into()));
        }
        Ok(Self::Arc { center, u0: mul3(proj, 1.0 / r), axis: axis_u, r, sweep: sweep_rad })
    }

    pub fn eval(&self, t: f64) -> V3 {
        let t = t.clamp(0.0, 1.0);
        match *self {
            Self::Line { p0, p1 } => add3(p0, mul3(sub3(p1, p0), t)),
            Self::Arc { center, u0, axis, r, sweep } => {
                let v0 = cross3(axis, u0);
                let (s, c) = clean_sincos(t * sweep);
                add3(center, mul3(add3(mul3(u0, c), mul3(v0, s)), r))
            }
            Self::QuadBezier { p0, p1, p2 } => {
                let u = 1.0 - t;
                add3(add3(mul3(p0, u * u), mul3(p1, 2.0 * u * t)), mul3(p2, t * t))
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let u = 1.0 - t;
                let (u2, t2) = (u * u, t * t);
                add3(add3(mul3(p0, u2 * u), mul3(p1, 3.0 * u2 * t)), add3(mul3(p2, 3.0 * u * t2), mul3(p3, t2 * t)))
            }
        }
    }

    pub fn deriv(&self, t: f64) -> V3 {
        let t = t.clamp(0.0, 1.0);
        match *self {
            Self::Line { p0, p1 } => sub3(p1, p0),
            Self::Arc { u0, axis, r, sweep, .. } => {
                let v0 = cross3(axis, u0);
                let (s, c) = (t * sweep).sin_cos();
                mul3(add3(mul3(u0, -s), mul3(v0, c)), r * sweep)
            }
            Self::QuadBezier { p0, p1, p2 } => {
                let u = 1.0 - t;
                add3(mul3(sub3(p1, p0), 2.0 * u), mul3(sub3(p2, p1), 2.0 * t))
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let u = 1.0 - t;
                let (a0, a1, a2) = (3.0 * u * u, 6.0 * u * t, 3.0 * t * t);
                add3(add3(mul3(sub3(p1, p0), a0), mul3(sub3(p2, p1), a1)), mul3(sub3(p3, p2), a2))
            }
        }
    }

    pub fn dderiv(&self, t: f64) -> V3 {
        let t = t.clamp(0.0, 1.0);
        match *self {
            Self::Line { .. } => [0.0; 3],
            Self::Arc { u0, axis, r, sweep, .. } => {
                let v0 = cross3(axis, u0);
                let (s, c) = (t * sweep).sin_cos();
                mul3(add3(mul3(u0, -c), mul3(v0, -s)), r * sweep * sweep)
            }
            Self::QuadBezier { p0, p1, p2 } => mul3(sub3(sub3(p2, p1), sub3(p1, p0)), 2.0),
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let u = 1.0 - t;
                let a0 = sub3(sub3(p2, p1), sub3(p1, p0));
                let a1 = sub3(sub3(p3, p2), sub3(p2, p1));
                add3(mul3(a0, 6.0 * u), mul3(a1, 6.0 * t))
            }
        }
    }

    /// Unit tangent with L'Hôpital fallback at degenerate Bézier handles.
    pub fn tangent(&self, t: f64) -> V3 {
        let d = self.deriv(t);
        let n = norm3(d);
        if n > 1e-24 {
            return mul3(d, 1.0 / n);
        }
        match *self {
            Self::QuadBezier { p0, p2, .. } => {
                let dd = self.dderiv(t);
                let sgn = if t > 0.5 { -1.0 } else { 1.0 };
                let nd = norm3(dd);
                if nd > 1e-24 {
                    mul3(dd, sgn / nd)
                } else {
                    let ch = sub3(p2, p0);
                    let nc = norm3(ch);
                    if nc > 0.0 {
                        mul3(ch, 1.0 / nc)
                    } else {
                        [1.0, 0.0, 0.0]
                    }
                }
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let dd = self.dderiv(t);
                let sgn = if t > 0.5 { -1.0 } else { 1.0 };
                let nd = norm3(dd);
                if nd > 1e-24 {
                    return mul3(dd, sgn / nd);
                }
                let d3 = add3(sub3(p3, mul3(p2, 3.0)), sub3(mul3(p1, 3.0), p0));
                let n3 = norm3(d3);
                if n3 > 1e-24 {
                    mul3(d3, 1.0 / n3)
                } else {
                    let ch = sub3(p3, p0);
                    let nc = norm3(ch);
                    if nc > 0.0 {
                        mul3(ch, 1.0 / nc)
                    } else {
                        [1.0, 0.0, 0.0]
                    }
                }
            }
            _ => [1.0, 0.0, 0.0],
        }
    }

    pub fn arc_length(&self, t0: f64, t1: f64) -> f64 {
        let (a, b) = (t0.clamp(0.0, 1.0), t1.clamp(0.0, 1.0));
        if (b - a).abs() <= 0.0 {
            return 0.0;
        }
        match *self {
            Self::Line { p0, p1 } => norm3(sub3(p1, p0)) * (b - a).abs(),
            Self::Arc { r, sweep, .. } => r * sweep.abs() * (b - a).abs(),
            Self::QuadBezier { .. } | Self::CubicBezier { .. } => {
                let half = 0.5 * (b - a);
                let mid = 0.5 * (a + b);
                let mut sum = 0.0;
                for (node, w) in GL16 {
                    sum += w * norm3(self.deriv(mid + half * node));
                }
                sum * half.abs()
            }
        }
    }

    #[allow(dead_code)]
    fn key(&self, h: &mut Hasher64) {
        match *self {
            Self::Line { p0, p1 } => {
                h.u64(1);
                for x in p0.iter().chain(&p1) {
                    h.f64(*x);
                }
            }
            Self::Arc { center, u0, axis, r, sweep } => {
                h.u64(2);
                for x in center.iter().chain(&u0).chain(&axis) {
                    h.f64(*x);
                }
                h.f64(r).f64(sweep);
            }
            Self::QuadBezier { p0, p1, p2 } => {
                h.u64(3);
                for x in p0.iter().chain(&p1).chain(&p2) {
                    h.f64(*x);
                }
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                h.u64(4);
                for x in p0.iter().chain(&p1).chain(&p2).chain(&p3) {
                    h.f64(*x);
                }
            }
        }
    }
}

/// 3D spine for [`Sweep3`].
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Spine3 {
    /// Piecewise linear / smooth polyline or sampled spline in world frame.
    Polyline(Vec<V3>),
    /// Exact piecewise parametric spine segments (`Line`, `Arc`, `QuadBezier`, `CubicBezier`).
    Segs(Vec<SpineSeg3>),
}

impl Spine3 {
    pub fn to_segs(&self) -> GeomResult<Vec<SpineSeg3>> {
        match self {
            Spine3::Polyline(pts) => {
                if pts.len() < 2 {
                    return Err(GeomError("Spine3::Polyline needs at least 2 points".into()));
                }
                let mut segs = Vec::with_capacity(pts.len() - 1);
                for w in pts.windows(2) {
                    if norm3(sub3(w[1], w[0])) > 1e-15 {
                        segs.push(SpineSeg3::Line { p0: w[0], p1: w[1] });
                    }
                }
                if segs.is_empty() {
                    return Err(GeomError("Spine3::Polyline has zero total length".into()));
                }
                Ok(segs)
            }
            Spine3::Segs(segs) => {
                if segs.is_empty() {
                    return Err(GeomError("Spine3::Segs needs at least one segment".into()));
                }
                for s in segs {
                    if s.arc_length(0.0, 1.0) <= 1e-15 {
                        return Err(GeomError("Spine3 segment has zero arc length".into()));
                    }
                }
                Ok(segs.clone())
            }
        }
    }

    pub(crate) fn key(&self, h: &mut Hasher64) {
        match self {
            Spine3::Polyline(pts) => {
                h.u64(1).u64(pts.len() as u64);
                for p in pts {
                    h.f64(p[0]).f64(p[1]).f64(p[2]);
                }
            }
            Spine3::Segs(segs) => {
                h.u64(2).u64(segs.len() as u64);
                for s in segs {
                    s.key(h);
                }
            }
        }
    }
}

/// Minimal-rotation parallel transport of vector `x` from unit tangent `a` to unit tangent `b`.
#[inline]
fn minimal_rotate(a: V3, b: V3, x: V3) -> V3 {
    let c = dot3(a, b);
    if c > 1.0 - 1e-15 {
        return x;
    }
    if c < -1.0 + 1e-12 {
        // 180-degree reversal fallback: reflect across perpendicular axis
        let ref_v = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let k = unit3(cross3(a, ref_v));
        return sub3(mul3(k, 2.0 * dot3(k, x)), x);
    }
    let v = cross3(a, b);
    let vx = cross3(v, x);
    let corr = dot3(v, x) / (1.0 + c);
    add3(add3(mul3(x, c), vx), mul3(v, corr))
}

/// Right-handed initial frame `(u0, v0, t0)` from unit tangent `t0` and optional `up` vector.
fn initial_bishop_frame(t0: V3, up_opt: Option<V3>) -> (V3, V3, V3) {
    let t = unit3(t0);
    let candidates = [up_opt.unwrap_or([0.0, 0.0, 1.0]), [0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]];
    let mut v0 = [0.0, 1.0, 0.0];
    for cand in candidates {
        let len_c = norm3(cand);
        if len_c <= 1e-15 {
            continue;
        }
        let c_unit = mul3(cand, 1.0 / len_c);
        let proj = sub3(c_unit, mul3(t, dot3(c_unit, t)));
        let np = norm3(proj);
        if np > 1e-6 {
            v0 = mul3(proj, 1.0 / np);
            break;
        }
    }
    let u0 = unit3(cross3(v0, t));
    let v0_ortho = unit3(cross3(t, u0));
    (u0, v0_ortho, t)
}

#[derive(Clone, Copy, Debug)]
pub struct BishopFrame {
    pub c: V3,
    pub u: V3,
    pub v: V3,
    pub t: V3,
    /// `dt/ds . u` (curvature component along `u`)
    pub k1: f64,
    /// `dt/ds . v` (curvature component along `v`)
    pub k2: f64,
    /// `||dC/du||` where `u in [0, 1]` is normalized arc-length fraction (= `total_len`)
    pub speed: f64,
}

#[derive(Clone, Debug)]
enum SegEvaluator {
    Line { p0: V3, p1: V3, u0: V3, v0: V3, t: V3, len: f64 },
    Arc { center: V3, r_vec: V3, v_arc: V3, axis: V3, r: f64, sweep: f64, u0: V3, v0: V3, len: f64 },
    Bezier { seg: SpineSeg3, s_lut: Vec<f64>, rmf_t: Vec<V3>, rmf_u: Vec<V3>, len: f64 },
}

impl SegEvaluator {
    fn build(seg: SpineSeg3, u_start: V3, v_start: V3) -> Self {
        match seg {
            SpineSeg3::Line { p0, p1 } => {
                let d = sub3(p1, p0);
                let len = norm3(d);
                let t = if len > 0.0 { mul3(d, 1.0 / len) } else { [1.0, 0.0, 0.0] };
                let u0 = unit3(sub3(u_start, mul3(t, dot3(u_start, t))));
                let v0 = unit3(cross3(t, u0));
                Self::Line { p0, p1, u0, v0, t, len }
            }
            SpineSeg3::Arc { center, u0: r_vec, axis, r, sweep } => {
                let t0 = seg.tangent(0.0);
                let u0 = unit3(sub3(u_start, mul3(t0, dot3(u_start, t0))));
                let v0 = unit3(cross3(t0, u0));
                let v_arc = cross3(axis, r_vec);
                let len = r * sweep.abs();
                Self::Arc { center, r_vec, v_arc, axis, r, sweep, u0, v0, len }
            }
            SpineSeg3::QuadBezier { .. } | SpineSeg3::CubicBezier { .. } => {
                const N_ARC: usize = 128;
                const N_RMF: usize = 256;
                let mut s_lut = Vec::with_capacity(N_ARC + 1);
                s_lut.push(0.0);
                let mut acc = 0.0;
                for k in 0..N_ARC {
                    let t0 = (k as f64) / (N_ARC as f64);
                    let t1 = ((k + 1) as f64) / (N_ARC as f64);
                    acc += seg.arc_length(t0, t1);
                    s_lut.push(acc);
                }
                let len = acc.max(1e-30);

                // 4th-order Runge-Kutta integration of exact zero-twist Bishop ODE:
                // u'(t) = -(u(t) . t'(t)) t(t)
                let mut rmf_t = Vec::with_capacity(N_RMF + 1);
                let mut rmf_u = Vec::with_capacity(N_RMF + 1);
                let t0 = seg.tangent(0.0);
                let mut r_cur = unit3(sub3(u_start, mul3(t0, dot3(u_start, t0))));
                if norm3(r_cur) <= 0.5 {
                    let (uf, _, _) = initial_bishop_frame(t0, Some(v_start));
                    r_cur = uf;
                }
                let t_prime = |tp: f64| -> V3 {
                    let d1 = seg.deriv(tp);
                    let d2 = seg.dderiv(tp);
                    let spd = norm3(d1);
                    if spd <= 1e-24 {
                        return [0.0; 3];
                    }
                    let tv = mul3(d1, 1.0 / spd);
                    mul3(sub3(d2, mul3(tv, dot3(d2, tv))), 1.0 / spd)
                };
                let rhs = |tp: f64, uv: V3| -> V3 {
                    let tv = seg.tangent(tp);
                    let dt = t_prime(tp);
                    mul3(tv, -dot3(uv, dt))
                };
                rmf_t.push(t0);
                rmf_u.push(r_cur);

                let dt_step = 1.0 / (N_RMF as f64);
                for k in 0..N_RMF {
                    let tk = (k as f64) * dt_step;
                    let k1 = rhs(tk, r_cur);
                    let k2 = rhs(tk + 0.5 * dt_step, add3(r_cur, mul3(k1, 0.5 * dt_step)));
                    let k3 = rhs(tk + 0.5 * dt_step, add3(r_cur, mul3(k2, 0.5 * dt_step)));
                    let k4 = rhs(tk + dt_step, add3(r_cur, mul3(k3, dt_step)));
                    let incr = mul3(add3(add3(k1, k4), mul3(add3(k2, k3), 2.0)), dt_step / 6.0);
                    let t_next = seg.tangent(tk + dt_step);
                    let mut r_next = add3(r_cur, incr);
                    r_next = unit3(sub3(r_next, mul3(t_next, dot3(r_next, t_next))));
                    if norm3(r_next) <= 0.5 {
                        r_next = minimal_rotate(seg.tangent(tk), t_next, r_cur);
                    }
                    rmf_t.push(t_next);
                    rmf_u.push(r_next);
                    r_cur = r_next;
                }

                Self::Bezier { seg, s_lut, rmf_t, rmf_u, len }
            }
        }
    }

    fn length(&self) -> f64 {
        match self {
            Self::Line { len, .. } | Self::Arc { len, .. } | Self::Bezier { len, .. } => *len,
        }
    }

    fn invert_arc_s(&self, s_local: f64) -> f64 {
        let Self::Bezier { seg, s_lut, len, .. } = self else {
            return 0.0;
        };
        let target = s_local.clamp(0.0, *len);
        if target <= 0.0 {
            return 0.0;
        }
        if target >= *len {
            return 1.0;
        }
        let n = s_lut.len() - 1;
        let idx = match s_lut.binary_search_by(|v| v.total_cmp(&target)) {
            Ok(i) => return (i as f64) / (n as f64),
            Err(i) => i.saturating_sub(1).min(n - 1),
        };
        let s0 = s_lut[idx];
        let s1 = s_lut[idx + 1];
        let t0 = (idx as f64) / (n as f64);
        let t1 = ((idx + 1) as f64) / (n as f64);
        let frac = if s1 > s0 { (target - s0) / (s1 - s0) } else { 0.0 };
        let mut t = t0 + frac * (t1 - t0);
        for _ in 0..4 {
            let s_cur = s0 + seg.arc_length(t0, t);
            let err = s_cur - target;
            if err.abs() <= 1e-15 * (*len) {
                break;
            }
            let spd = norm3(seg.deriv(t));
            if spd <= 1e-24 {
                break;
            }
            t = (t - err / spd).clamp(t0, t1);
        }
        t
    }

    fn eval_at_local_s(&self, s_local: f64, total_len: f64) -> BishopFrame {
        match *self {
            Self::Line { p0, p1, u0, v0, t, len } => {
                let tau = if len > 0.0 { (s_local / len).clamp(0.0, 1.0) } else { 0.0 };
                BishopFrame {
                    c: add3(p0, mul3(sub3(p1, p0), tau)),
                    u: u0,
                    v: v0,
                    t,
                    k1: 0.0,
                    k2: 0.0,
                    speed: total_len,
                }
            }
            Self::Arc { center, r_vec, v_arc, axis, r, sweep, u0, v0, len } => {
                let tau = if len > 0.0 { (s_local / len).clamp(0.0, 1.0) } else { 0.0 };
                let ang = tau * sweep;
                let (s, c) = clean_sincos(ang);
                let pos = add3(center, mul3(add3(mul3(r_vec, c), mul3(v_arc, s)), r));
                let rot = Aff3::rotation(axis, ang, [0.0; 3]);
                let t0 = unit3(mul3(v_arc, sweep));
                let t_cur = unit3(rot.apply_dir(t0));
                let u_cur = unit3(rot.apply_dir(u0));
                let v_cur = unit3(cross3(t_cur, u_cur));
                // d(t)/ds = -(1/r) * radial
                let radial = add3(mul3(r_vec, c), mul3(v_arc, s));
                let dt_ds = mul3(radial, -1.0 / r.max(1e-30));
                let _ = v0;
                BishopFrame {
                    c: pos,
                    u: u_cur,
                    v: v_cur,
                    t: t_cur,
                    k1: dot3(dt_ds, u_cur),
                    k2: dot3(dt_ds, v_cur),
                    speed: total_len,
                }
            }
            Self::Bezier { ref seg, ref rmf_t, ref rmf_u, .. } => {
                let t_param = self.invert_arc_s(s_local);
                let c_pos = seg.eval(t_param);
                let d1 = seg.deriv(t_param);
                let d2 = seg.dderiv(t_param);
                let spd = norm3(d1);
                let t_cur = seg.tangent(t_param);
                let n = rmf_u.len() - 1;
                let f = (t_param * (n as f64)).clamp(0.0, n as f64);
                let k = (f.floor() as usize).min(n - 1);
                let tau = (f - (k as f64)).clamp(0.0, 1.0);
                // Quintic smoothstep w(tau) = tau^3 (10 - 15 tau + 6 tau^2) gives C^2 continuity across RMF knots
                let w = tau * tau * tau * (10.0 + tau * (-15.0 + 6.0 * tau));
                let ua = minimal_rotate(rmf_t[k], t_cur, rmf_u[k]);
                let ub = minimal_rotate(rmf_t[k + 1], t_cur, rmf_u[k + 1]);
                let mut u_cur = add3(mul3(ua, 1.0 - w), mul3(ub, w));
                u_cur = unit3(sub3(u_cur, mul3(t_cur, dot3(u_cur, t_cur))));
                let v_cur = unit3(cross3(t_cur, u_cur));
                let dt_ds = if spd > 1e-24 {
                    mul3(sub3(d2, mul3(t_cur, dot3(d2, t_cur))), 1.0 / (spd * spd))
                } else {
                    [0.0; 3]
                };
                BishopFrame {
                    c: c_pos,
                    u: u_cur,
                    v: v_cur,
                    t: t_cur,
                    k1: dot3(dt_ds, u_cur),
                    k2: dot3(dt_ds, v_cur),
                    speed: total_len,
                }
            }
        }
    }
}

/// Precomputed smooth arc-length Bishop-frame spine evaluator over `u in [0, 1]`.
#[derive(Clone, Debug)]
pub struct BishopSpine {
    segs: Vec<SegEvaluator>,
    cum_s: Vec<f64>,
    pub total_len: f64,
    start_frame: BishopFrame,
    end_frame: BishopFrame,
}

impl BishopSpine {
    pub fn from_segs(segs_in: &[SpineSeg3], up: Option<V3>) -> GeomResult<Self> {
        if segs_in.is_empty() {
            return Err(GeomError("BishopSpine requires at least one segment".into()));
        }
        let t0 = segs_in[0].tangent(0.0);
        let (mut u_cur, mut v_cur, _) = initial_bishop_frame(t0, up);
        let mut t_prev = t0;

        let mut segs = Vec::with_capacity(segs_in.len());
        let mut cum_s = Vec::with_capacity(segs_in.len() + 1);
        cum_s.push(0.0);
        let mut acc = 0.0;

        for (i, s) in segs_in.iter().enumerate() {
            if i > 0 {
                let ts = s.tangent(0.0);
                u_cur = unit3(minimal_rotate(t_prev, ts, u_cur));
                u_cur = unit3(sub3(u_cur, mul3(ts, dot3(u_cur, ts))));
                v_cur = unit3(cross3(ts, u_cur));
            }
            let ev = SegEvaluator::build(s.clone(), u_cur, v_cur);
            let len = ev.length();
            if !len.is_finite() || len <= 1e-15 {
                return Err(GeomError("BishopSpine segment has zero length".into()));
            }
            let end_f = ev.eval_at_local_s(len, 1.0);
            u_cur = end_f.u;
            v_cur = end_f.v;
            t_prev = end_f.t;
            acc += len;
            cum_s.push(acc);
            segs.push(ev);
        }
        let total_len = acc;
        let start_frame = segs[0].eval_at_local_s(0.0, total_len);
        let end_frame = segs.last().unwrap().eval_at_local_s(segs.last().unwrap().length(), total_len);
        Ok(Self { segs, cum_s, total_len, start_frame, end_frame })
    }

    pub fn from_spine(spine: &Spine3, up: Option<V3>) -> GeomResult<Self> {
        let segs = spine.to_segs()?;
        Self::from_segs(&segs, up)
    }

    /// Evaluates exact Bishop frame on `u in [0, 1]`.
    pub fn eval(&self, u: f64) -> BishopFrame {
        let u = u.clamp(0.0, 1.0);
        if u <= 0.0 {
            return self.start_frame;
        }
        if u >= 1.0 {
            return self.end_frame;
        }
        let s = u * self.total_len;
        let idx = match self.cum_s.binary_search_by(|v| v.total_cmp(&s)) {
            Ok(i) => i.min(self.segs.len() - 1),
            Err(i) => i.saturating_sub(1).min(self.segs.len() - 1),
        };
        let s_loc = (s - self.cum_s[idx]).clamp(0.0, self.segs[idx].length());
        self.segs[idx].eval_at_local_s(s_loc, self.total_len)
    }

    /// Evaluates Bishop frame with smooth linear tangent extension outside `[0, 1]`.
    pub fn eval_extended(&self, u: f64) -> BishopFrame {
        if u < 0.0 {
            let mut f = self.start_frame;
            f.c = add3(f.c, mul3(f.t, u * self.total_len));
            f.k1 = 0.0;
            f.k2 = 0.0;
            f
        } else if u > 1.0 {
            let mut f = self.end_frame;
            f.c = add3(f.c, mul3(f.t, (u - 1.0) * self.total_len));
            f.k1 = 0.0;
            f.k2 = 0.0;
            f
        } else {
            self.eval(u)
        }
    }

    /// Estimates `d(t)/du` and `d^2(C)/du^2` in normalized arc-length `u in [0, 1]`.
    pub fn dframe_du(&self, u: f64) -> (BishopFrame, V3, V3) {
        let f = self.eval_extended(u);
        let l = self.total_len;
        let dt_ds = add3(mul3(f.u, f.k1), mul3(f.v, f.k2));
        let dt_du = mul3(dt_ds, l);
        let d2c_du2 = mul3(dt_ds, l * l);
        (f, dt_du, d2c_du2)
    }

    pub fn is_straight_only(&self) -> bool {
        self.segs.iter().all(|s| matches!(s, SegEvaluator::Line { .. }))
    }

    /// Chord-bounded spine sample parameters `0 = u_0 < ... < u_M = 1`.
    pub fn sample_u_for_chord(&self, max_radial: f64, delta: f64) -> Vec<f64> {
        let n_base = self.segs.len() * 8;
        let mut us: Vec<f64> = (0..=n_base).map(|i| (i as f64) / (n_base as f64)).collect();
        let eff_delta = delta.max(1e-13 * self.total_len);
        let mut i = 0usize;
        while i + 1 < us.len() && us.len() < 4096 {
            let (ua, ub) = (us[i], us[i + 1]);
            let um = 0.5 * (ua + ub);
            let fa = self.eval(ua);
            let fb = self.eval(ub);
            let fm = self.eval(um);
            let chord = sub3(fb.c, fa.c);
            let clen = norm3(chord);
            let dev_c = if clen > 1e-30 {
                let d = mul3(chord, 1.0 / clen);
                let rel = sub3(fm.c, fa.c);
                norm3(sub3(rel, mul3(d, dot3(rel, d))))
            } else {
                0.0
            };
            // Also bound outer-radius sagitta from frame rotation across segment
            let sin_half_rot = 0.5 * norm3(sub3(fb.t, fa.t)).max(norm3(sub3(fb.u, fa.u)));
            let dev_rot = max_radial * (1.0 - (1.0 - sin_half_rot * sin_half_rot).max(0.0).sqrt());
            if dev_c + dev_rot > eff_delta {
                us.insert(i + 1, um);
            } else {
                i += 1;
            }
        }
        us
    }
}

/// Splits a spine into $G^1$-smooth sub-spans at sharp tangent corners (`dot < 1 - 1e-6`).
fn split_spine_smooth_spans(segs: &[SpineSeg3]) -> Vec<Vec<SpineSeg3>> {
    if segs.is_empty() {
        return Vec::new();
    }
    let mut spans = Vec::new();
    let mut cur = vec![segs[0].clone()];
    for s in &segs[1..] {
        let t_prev = cur.last().unwrap().tangent(1.0);
        let t_next = s.tangent(0.0);
        if dot3(t_prev, t_next) >= 1.0 - 1e-6 {
            cur.push(s.clone());
        } else {
            spans.push(cur);
            cur = vec![s.clone()];
        }
    }
    spans.push(cur);
    spans
}

// ============================================================================
// 2. Clean 2D Cross-Section Segment Parameterization (`v in [0, 1]`)
// ============================================================================

/// Parametric 2D cross-section boundary segment over `v in [0, 1]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ProfileSeg2 {
    Line { p0: V2, p1: V2 },
    Arc { c: V2, r: f64, a0: f64, sweep: f64 },
    EllArc { c: V2, a: f64, b: f64, phi: f64, t0: f64, t1: f64 },
    QuadBezier { p: [V2; 3] },
    CubicBezier { p: [V2; 4] },
}

impl ProfileSeg2 {
    pub fn from_dgeom(g: &DGeom) -> Self {
        match *g {
            DGeom::Line { p0, p1 } => Self::Line { p0, p1 },
            DGeom::Arc { c, r, a0, sweep } => Self::Arc { c, r, a0, sweep },
            DGeom::Ell { c, a, b, phi } => Self::EllArc { c, a, b, phi, t0: 0.0, t1: TAU },
            DGeom::EllArc { c, a, b, phi, a0, sweep } => Self::EllArc { c, a, b, phi, t0: a0, t1: a0 + sweep },
            DGeom::QuadBezier { p0, p1, p2 } => Self::QuadBezier { p: [p0, p1, p2] },
            DGeom::CubicBezier { p0, p1, p2, p3 } => Self::CubicBezier { p: [p0, p1, p2, p3] },
        }
    }

    pub fn is_line(&self) -> bool {
        matches!(self, Self::Line { .. })
    }

    pub fn is_periodic(&self) -> bool {
        match *self {
            Self::Arc { sweep, .. } => sweep.abs() >= TAU - 1e-12,
            Self::EllArc { t0, t1, .. } => (t1 - t0).abs() >= TAU - 1e-12,
            _ => false,
        }
    }

    pub fn eval(&self, v: f64) -> V2 {
        match *self {
            Self::Line { p0, p1 } => add2(p0, mul2(sub2(p1, p0), v)),
            Self::Arc { c, r, a0, sweep } => {
                let ang = a0 + v * sweep;
                [c[0] + r * ang.cos(), c[1] + r * ang.sin()]
            }
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                let th = t0 + v * (t1 - t0);
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (a * ct, b * st);
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            Self::QuadBezier { p } => {
                let u = 1.0 - v;
                [
                    u * u * p[0][0] + 2.0 * u * v * p[1][0] + v * v * p[2][0],
                    u * u * p[0][1] + 2.0 * u * v * p[1][1] + v * v * p[2][1],
                ]
            }
            Self::CubicBezier { p } => {
                let u = 1.0 - v;
                let (u2, v2) = (u * u, v * v);
                let (b0, b1, b2, b3) = (u2 * u, 3.0 * u2 * v, 3.0 * u * v2, v2 * v);
                [
                    b0 * p[0][0] + b1 * p[1][0] + b2 * p[2][0] + b3 * p[3][0],
                    b0 * p[0][1] + b1 * p[1][1] + b2 * p[2][1] + b3 * p[3][1],
                ]
            }
        }
    }

    pub fn deriv(&self, v: f64) -> V2 {
        match *self {
            Self::Line { p0, p1 } => sub2(p1, p0),
            Self::Arc { r, sweep, a0, .. } => {
                let ang = a0 + v * sweep;
                [-r * sweep * ang.sin(), r * sweep * ang.cos()]
            }
            Self::EllArc { a, b, phi, t0, t1, .. } => {
                let dt = t1 - t0;
                let th = t0 + v * dt;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-a * dt * st, b * dt * ct);
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            Self::QuadBezier { p } => {
                let u = 1.0 - v;
                [
                    2.0 * u * (p[1][0] - p[0][0]) + 2.0 * v * (p[2][0] - p[1][0]),
                    2.0 * u * (p[1][1] - p[0][1]) + 2.0 * v * (p[2][1] - p[1][1]),
                ]
            }
            Self::CubicBezier { p } => {
                let u = 1.0 - v;
                let (a0, a1, a2) = (3.0 * u * u, 6.0 * u * v, 3.0 * v * v);
                [
                    a0 * (p[1][0] - p[0][0]) + a1 * (p[2][0] - p[1][0]) + a2 * (p[3][0] - p[2][0]),
                    a0 * (p[1][1] - p[0][1]) + a1 * (p[2][1] - p[1][1]) + a2 * (p[3][1] - p[2][1]),
                ]
            }
        }
    }

    pub fn dderiv(&self, v: f64) -> V2 {
        match *self {
            Self::Line { .. } => [0.0, 0.0],
            Self::Arc { r, sweep, a0, .. } => {
                let ang = a0 + v * sweep;
                let s2 = sweep * sweep;
                [-r * s2 * ang.cos(), -r * s2 * ang.sin()]
            }
            Self::EllArc { a, b, phi, t0, t1, .. } => {
                let dt = t1 - t0;
                let dt2 = dt * dt;
                let th = t0 + v * dt;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-a * dt2 * ct, -b * dt2 * st);
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            Self::QuadBezier { p } => {
                [2.0 * (p[2][0] - 2.0 * p[1][0] + p[0][0]), 2.0 * (p[2][1] - 2.0 * p[1][1] + p[0][1])]
            }
            Self::CubicBezier { p } => {
                let u = 1.0 - v;
                [
                    6.0 * u * (p[2][0] - 2.0 * p[1][0] + p[0][0]) + 6.0 * v * (p[3][0] - 2.0 * p[2][0] + p[1][0]),
                    6.0 * u * (p[2][1] - 2.0 * p[1][1] + p[0][1]) + 6.0 * v * (p[3][1] - 2.0 * p[2][1] + p[1][1]),
                ]
            }
        }
    }

    /// Evaluates position, velocity, and acceleration on `v`, with linear tangent extension outside `[0, 1]` when open.
    pub fn eval_ext(&self, v: f64) -> (V2, V2, V2) {
        if self.is_periodic() {
            let vw = v.rem_euclid(1.0);
            return (self.eval(vw), self.deriv(vw), self.dderiv(vw));
        }
        if v < 0.0 {
            let p0 = self.eval(0.0);
            let d0 = self.deriv(0.0);
            (add2(p0, mul2(d0, v)), d0, [0.0, 0.0])
        } else if v > 1.0 {
            let p1 = self.eval(1.0);
            let d1 = self.deriv(1.0);
            (add2(p1, mul2(d1, v - 1.0)), d1, [0.0, 0.0])
        } else {
            (self.eval(v), self.deriv(v), self.dderiv(v))
        }
    }

    pub fn tangent_normal_curvature(&self, v: f64) -> (V2, V2, f64) {
        let d = self.deriv(v);
        let len = norm2(d);
        let tan = if len > 1e-24 { [d[0] / len, d[1] / len] } else { [1.0, 0.0] };
        let n2 = [tan[1], -tan[0]]; // right normal (outward for CCW profile)
        let dd = self.dderiv(v);
        let kappa = if len > 1e-18 { cross2(d, dd) / (len * len * len) } else { 0.0 };
        (tan, n2, kappa)
    }

    pub fn reversed(self) -> Self {
        match self {
            Self::Line { p0, p1 } => Self::Line { p0: p1, p1: p0 },
            Self::Arc { c, r, a0, sweep } => Self::Arc { c, r, a0: a0 + sweep, sweep: -sweep },
            Self::EllArc { c, a, b, phi, t0, t1 } => Self::EllArc { c, a, b, phi, t0: t1, t1: t0 },
            Self::QuadBezier { mut p } => {
                p.reverse();
                Self::QuadBezier { p }
            }
            Self::CubicBezier { mut p } => {
                p.reverse();
                Self::CubicBezier { p }
            }
        }
    }

    /// Mirrors `x -> -x` and reverses direction to preserve CCW interior-on-left orientation.
    pub fn mirror_x_ccw(self) -> Self {
        match self {
            Self::Line { p0, p1 } => Self::Line { p0: [-p1[0], p1[1]], p1: [-p0[0], p0[1]] },
            Self::Arc { c, r, a0, sweep } => {
                Self::Arc { c: [-c[0], c[1]], r, a0: std::f64::consts::PI - (a0 + sweep), sweep }
            }
            Self::EllArc { c, a, b, phi, t0, t1 } => Self::EllArc {
                c: [-c[0], c[1]],
                a,
                b,
                phi: -phi,
                t0: std::f64::consts::PI - t1,
                t1: std::f64::consts::PI - t0,
            },
            Self::QuadBezier { p } => {
                Self::QuadBezier { p: [[-p[2][0], p[2][1]], [-p[1][0], p[1][1]], [-p[0][0], p[0][1]]] }
            }
            Self::CubicBezier { p } => Self::CubicBezier {
                p: [[-p[3][0], p[3][1]], [-p[2][0], p[2][1]], [-p[1][0], p[1][1]], [-p[0][0], p[0][1]]],
            },
        }
    }

    /// Trims to parameter sub-interval `[f0, f1]` (`0 <= f0 < f1 <= 1`), reparameterized to `[0, 1]`.
    pub fn trim(self, f0: f64, f1: f64) -> Self {
        let f0 = f0.clamp(0.0, 1.0);
        let f1 = f1.clamp(0.0, 1.0);
        match self {
            Self::Line { .. } => Self::Line { p0: self.eval(f0), p1: self.eval(f1) },
            Self::Arc { c, r, a0, sweep } => Self::Arc { c, r, a0: a0 + f0 * sweep, sweep: (f1 - f0) * sweep },
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                let dt = t1 - t0;
                Self::EllArc { c, a, b, phi, t0: t0 + f0 * dt, t1: t0 + f1 * dt }
            }
            Self::QuadBezier { p } => {
                let split_q = |pts: [V2; 3], t: f64| -> ([V2; 3], [V2; 3]) {
                    let q0 = add2(pts[0], mul2(sub2(pts[1], pts[0]), t));
                    let q1 = add2(pts[1], mul2(sub2(pts[2], pts[1]), t));
                    let r = add2(q0, mul2(sub2(q1, q0), t));
                    ([pts[0], q0, r], [r, q1, pts[2]])
                };
                let (_, right) = split_q(p, f0);
                let rel = if 1.0 - f0 > 1e-15 { ((f1 - f0) / (1.0 - f0)).clamp(0.0, 1.0) } else { 1.0 };
                let (mid, _) = split_q(right, rel);
                Self::QuadBezier { p: mid }
            }
            Self::CubicBezier { p } => {
                let split_c = |pts: [V2; 4], t: f64| -> ([V2; 4], [V2; 4]) {
                    let lerp = |a: V2, b: V2| add2(a, mul2(sub2(b, a), t));
                    let q0 = lerp(pts[0], pts[1]);
                    let q1 = lerp(pts[1], pts[2]);
                    let q2 = lerp(pts[2], pts[3]);
                    let r0 = lerp(q0, q1);
                    let r1 = lerp(q1, q2);
                    let s = lerp(r0, r1);
                    ([pts[0], q0, r0, s], [s, r1, q2, pts[3]])
                };
                let (_, right) = split_c(p, f0);
                let rel = if 1.0 - f0 > 1e-15 { ((f1 - f0) / (1.0 - f0)).clamp(0.0, 1.0) } else { 1.0 };
                let (mid, _) = split_c(right, rel);
                Self::CubicBezier { p: mid }
            }
        }
    }

    pub fn arc_length(&self) -> f64 {
        match *self {
            Self::Line { p0, p1 } => dist2(p0, p1),
            Self::Arc { r, sweep, .. } => r * sweep.abs(),
            Self::EllArc { .. } | Self::QuadBezier { .. } | Self::CubicBezier { .. } => {
                let mut sum = 0.0;
                for (node, w) in GL16 {
                    sum += w * norm2(self.deriv(0.5 + 0.5 * node));
                }
                sum * 0.5
            }
        }
    }

    pub fn closest(&self, q: V2) -> (f64, V2) {
        match *self {
            Self::Line { p0, p1 } => {
                let d = sub2(p1, p0);
                let l2 = dot2(d, d);
                if l2 <= 0.0 {
                    return (0.0, p0);
                }
                let v = (dot2(sub2(q, p0), d) / l2).clamp(0.0, 1.0);
                (v, add2(p0, mul2(d, v)))
            }
            Self::Arc { c, a0, sweep, .. } => {
                let d = sub2(q, c);
                let ang = if norm2(d) <= 1e-30 { a0 } else { d[1].atan2(d[0]) };
                if self.is_periodic() {
                    let v = ((ang - a0) / sweep).rem_euclid(1.0);
                    return (v, self.eval(v));
                }
                let s_abs = sweep.abs();
                let rel = (if sweep >= 0.0 { ang - a0 } else { a0 - ang }).rem_euclid(TAU);
                if rel <= s_abs {
                    let v = rel / s_abs;
                    return (v, self.eval(v));
                }
                let (p0, p1) = (self.eval(0.0), self.eval(1.0));
                if dist2(q, p0) <= dist2(q, p1) {
                    (0.0, p0)
                } else {
                    (1.0, p1)
                }
            }
            _ => {
                let periodic = self.is_periodic();
                let mut best_v = 0.0;
                let mut best_d2 = f64::INFINITY;
                let n = 32usize;
                for i in 0..=n {
                    let v = (i as f64) / (n as f64);
                    let pt = self.eval(v);
                    let d2 = dot2(sub2(pt, q), sub2(pt, q));
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_v = v;
                    }
                }
                let mut v = best_v;
                for _ in 0..16 {
                    let pt = self.eval(v);
                    let r = sub2(pt, q);
                    let d = self.deriv(v);
                    let dd = self.dderiv(v);
                    let f = dot2(r, d);
                    let df = dot2(d, d) + dot2(r, dd);
                    if df.abs() <= 1e-30 {
                        break;
                    }
                    let mut next = v - f / df;
                    if periodic {
                        next = next.rem_euclid(1.0);
                    } else {
                        next = next.clamp(0.0, 1.0);
                    }
                    if (next - v).abs() <= 1e-14 {
                        v = next;
                        break;
                    }
                    v = next;
                }
                (v, self.eval(v))
            }
        }
    }

    pub fn discretize_params(&self, delta: f64) -> Vec<f64> {
        let tol = delta.max(1e-12);
        match *self {
            Self::Line { .. } => vec![0.0, 1.0],
            Self::Arc { r, sweep, .. } => {
                let min_s = if sweep.abs() >= TAU - 1e-9 { 24 } else { 4 };
                let ratio = (1.0 - tol / r.max(1e-30)).clamp(-1.0, 1.0);
                let dth = 2.0 * ratio.acos();
                let n = if dth.is_finite() && dth > 1e-6 {
                    ((sweep.abs() / dth).ceil() as usize).clamp(min_s, 192)
                } else {
                    192
                };
                (0..=n).map(|k| (k as f64) / (n as f64)).collect()
            }
            _ => {
                let min_s = if self.is_periodic() { 24 } else { 4 };
                let mut vs: Vec<f64> = (0..=min_s).map(|k| (k as f64) / (min_s as f64)).collect();
                let mut i = 0usize;
                while i + 1 < vs.len() && vs.len() < 512 {
                    let (va, vb) = (vs[i], vs[i + 1]);
                    let vm = 0.5 * (va + vb);
                    let pa = self.eval(va);
                    let pb = self.eval(vb);
                    let pm = self.eval(vm);
                    let d = sub2(pb, pa);
                    let l = norm2(d);
                    let dev = if l > 1e-30 { cross2(d, sub2(pm, pa)).abs() / l } else { dist2(pm, pa) };
                    if dev > tol {
                        vs.insert(i + 1, vm);
                    } else {
                        i += 1;
                    }
                }
                vs
            }
        }
    }

    #[allow(dead_code)]
    fn key(&self, h: &mut Hasher64) {
        match *self {
            Self::Line { p0, p1 } => {
                h.u64(1).f64(p0[0]).f64(p0[1]).f64(p1[0]).f64(p1[1]);
            }
            Self::Arc { c, r, a0, sweep } => {
                h.u64(2).f64(c[0]).f64(c[1]).f64(r).f64(a0).f64(sweep);
            }
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                h.u64(3).f64(c[0]).f64(c[1]).f64(a).f64(b).f64(phi).f64(t0).f64(t1);
            }
            Self::QuadBezier { p } => {
                h.u64(4);
                for q in p {
                    h.f64(q[0]).f64(q[1]);
                }
            }
            Self::CubicBezier { p } => {
                h.u64(5);
                for q in p {
                    h.f64(q[0]).f64(q[1]);
                }
            }
        }
    }
}

pub(crate) fn shape_to_ccw_segs(shape: &LShape, xf: &Xf2) -> Vec<(ProfileSeg2, String)> {
    let mut segs: Vec<(ProfileSeg2, String)> =
        shape.local_segs().into_iter().map(|(g, role)| (ProfileSeg2::from_dgeom(&g.map(xf)), role)).collect();
    if xf.mirrored() {
        for (s, _) in &mut segs {
            *s = s.reversed();
        }
        segs.reverse();
    }
    segs
}

/// Exact `orient2d` ear clipping for simple 2D rings (convex or concave).
fn ear_clip_2d_exact(poly: &[V2]) -> Vec<[usize; 3]> {
    let n0 = poly.len();
    if n0 < 3 {
        return Vec::new();
    }
    if n0 == 3 {
        return if orient2d(poly[0], poly[1], poly[2]) > 0.0 { vec![[0, 1, 2]] } else { vec![[0, 2, 1]] };
    }
    let area2: f64 = (0..n0).map(|i| cross2(poly[i], poly[(i + 1) % n0])).sum();
    let ref_area = {
        let mut s = 0.0_f64;
        for q in poly {
            s = s.max(q[0].abs()).max(q[1].abs());
        }
        (s * s).max(1e-30)
    };
    let mut rem: Vec<usize> = if area2 >= 0.0 { (0..n0).collect() } else { (0..n0).rev().collect() };
    let mut out = Vec::with_capacity(n0 - 2);

    while rem.len() > 3 {
        let m = rem.len();
        if m == 4 {
            let (i0, i1, i2, i3) = (rem[0], rem[1], rem[2], rem[3]);
            let o02_a = orient2d(poly[i0], poly[i1], poly[i2]);
            let o02_b = orient2d(poly[i0], poly[i2], poly[i3]);
            let o13_a = orient2d(poly[i1], poly[i2], poly[i3]);
            let o13_b = orient2d(poly[i1], poly[i3], poly[i0]);
            let min02 = o02_a.min(o02_b);
            let min13 = o13_a.min(o13_b);
            if min02 >= min13 && min02 > 0.0 {
                out.push([i0, i1, i2]);
                out.push([i0, i2, i3]);
            } else if min13 > 0.0 {
                out.push([i1, i2, i3]);
                out.push([i1, i3, i0]);
            } else if min02.abs() >= min13.abs() {
                if o02_a.abs() > 1e-18 * ref_area {
                    out.push([i0, i1, i2]);
                }
                if o02_b.abs() > 1e-18 * ref_area {
                    out.push([i0, i2, i3]);
                }
            } else {
                if o13_a.abs() > 1e-18 * ref_area {
                    out.push([i1, i2, i3]);
                }
                if o13_b.abs() > 1e-18 * ref_area {
                    out.push([i1, i3, i0]);
                }
            }
            rem.clear();
            break;
        }
        let mut clipped = false;
        for pass in 0..2 {
            for i in 0..m {
                let ip = rem[(i + m - 1) % m];
                let ic = rem[i];
                let inx = rem[(i + 1) % m];
                let (a, b, c) = (poly[ip], poly[ic], poly[inx]);
                if orient2d(a, b, c) <= 1e-18 * ref_area {
                    continue;
                }
                let contains = rem.iter().enumerate().any(|(j, &k)| {
                    j != i
                        && j != (i + m - 1) % m
                        && j != (i + 1) % m
                        && orient2d(a, b, poly[k]) >= 0.0
                        && orient2d(b, c, poly[k]) >= 0.0
                        && orient2d(c, a, poly[k]) >= 0.0
                });
                if contains {
                    continue;
                }
                // On pass 0, refuse to leave behind a 100%-collinear remaining chain.
                if pass == 0 {
                    let has_noncollinear_rest = rem.iter().enumerate().any(|(j, &k)| {
                        j != i
                            && j != (i + m - 1) % m
                            && j != (i + 1) % m
                            && orient2d(a, c, poly[k]).abs() > 1e-16 * ref_area
                    });
                    if !has_noncollinear_rest {
                        continue;
                    }
                }
                out.push([ip, ic, inx]);
                rem.remove(i);
                clipped = true;
                break;
            }
            if clipped {
                break;
            }
        }
        if !clipped {
            let mut best = 0usize;
            let mut best_a = f64::NEG_INFINITY;
            for i in 0..m {
                let a = orient2d(poly[rem[(i + m - 1) % m]], poly[rem[i]], poly[rem[(i + 1) % m]]);
                if a > best_a {
                    best_a = a;
                    best = i;
                }
            }
            out.push([rem[(best + m - 1) % m], rem[best], rem[(best + 1) % m]]);
            rem.remove(best);
        }
    }
    if rem.len() == 3 && orient2d(poly[rem[0]], poly[rem[1]], poly[rem[2]]).abs() > 1e-18 * ref_area {
        out.push([rem[0], rem[1], rem[2]]);
    }
    out
}

// ============================================================================
// 3. Shared Scale-Invariant Box-Constrained 2D Damped Newton Surface Projector
// ============================================================================

struct SurfEvalDeriv {
    p: V3,
    su: V3,
    sv: V3,
    suu: V3,
    suv: V3,
    svv: V3,
    n: V3,
    k1: f64,
    k2: f64,
}

fn solve_2x2(h00: f64, h01: f64, h11: f64, rhs0: f64, rhs1: f64) -> Option<[f64; 2]> {
    let det = h00 * h11 - h01 * h01;
    if !det.is_finite() || det.abs() <= 1e-36 * (h00.abs() * h11.abs()).max(1e-36) {
        return None;
    }
    Some([(h11 * rhs0 - h01 * rhs1) / det, (-h01 * rhs0 + h00 * rhs1) / det])
}

#[allow(clippy::too_many_arguments)]
fn project_uv_newton(
    p: V3,
    seeds: &[(f64, f64)],
    u_bounds: (f64, f64),
    v_bounds: (f64, f64),
    periodic_v: bool,
    ref_scale: f64,
    eval_fn: &dyn Fn(f64, f64) -> SurfEvalDeriv,
) -> (f64, f64, SurfEvalDeriv) {
    let clamp_v = |v: f64| {
        if periodic_v {
            v.rem_euclid(1.0)
        } else {
            v.clamp(v_bounds.0, v_bounds.1)
        }
    };
    let clamp_uv = |u: f64, v: f64| (u.clamp(u_bounds.0, u_bounds.1), clamp_v(v));
    let scale = ref_scale.max(1e-18);

    let active_grad = |u: f64, v: f64, r: V3, ev: &SurfEvalDeriv| -> (f64, f64, f64, f64, bool, bool, f64) {
        let gu = dot3(r, ev.su);
        let gv = dot3(r, ev.sv);
        let ju = norm3(ev.su).max(1e-30);
        let jv = norm3(ev.sv).max(1e-30);
        let lock_u = (u <= u_bounds.0 + 1e-15 && gu >= 0.0) || (u >= u_bounds.1 - 1e-15 && gu <= 0.0);
        let lock_v = !periodic_v && ((v <= v_bounds.0 + 1e-15 && gv >= 0.0) || (v >= v_bounds.1 - 1e-15 && gv <= 0.0));
        let eff_gu = if lock_u { 0.0 } else { gu / (ju * scale) };
        let eff_gv = if lock_v { 0.0 } else { gv / (jv * scale) };
        (gu, gv, ju, jv, lock_u, lock_v, eff_gu * eff_gu + eff_gv * eff_gv)
    };

    let mut best_u = seeds[0].0;
    let mut best_v = seeds[0].1;
    let mut best_ev = eval_fn(best_u, best_v);
    let best_r = sub3(best_ev.p, p);
    let mut best_d2 = dot3(best_r, best_r);
    let mut best_g2 = active_grad(best_u, best_v, best_r, &best_ev).6;

    for &(su, sv) in seeds {
        let (mut u, mut v) = clamp_uv(su, sv);
        let mut ev = eval_fn(u, v);
        let mut r = sub3(ev.p, p);
        let mut d2 = dot3(r, r);

        for _ in 0..28 {
            let (gu, gv, ju, jv, lock_u, lock_v, g2) = active_grad(u, v, r, &ev);
            let _ = (ju, jv);
            if g2 <= 1e-29 || (lock_u && lock_v) {
                break;
            }

            let h00 = dot3(ev.su, ev.su) + dot3(r, ev.suu);
            let h01 = dot3(ev.su, ev.sv) + dot3(r, ev.suv);
            let h11 = dot3(ev.sv, ev.sv) + dot3(r, ev.svv);

            let g00 = dot3(ev.su, ev.su) + 1e-12 * scale * scale;
            let g01 = dot3(ev.su, ev.sv);
            let g11 = dot3(ev.sv, ev.sv) + 1e-12 * scale * scale;

            let (du, dv) = if lock_u {
                let denom = if h11 > 1e-6 * g11 { h11 } else { g11 };
                (0.0, (-gv / denom).clamp(-0.5, 0.5))
            } else if lock_v {
                let denom = if h00 > 1e-6 * g00 { h00 } else { g00 };
                ((-gu / denom).clamp(-0.5, 0.5), 0.0)
            } else {
                let pd = h00 > 0.0 && (h00 * h11 - h01 * h01) > 1e-6 * h00 * h11;
                let step = if pd { solve_2x2(h00, h01, h11, -gu, -gv) } else { None }
                    .or_else(|| solve_2x2(g00, g01, g11, -gu, -gv))
                    .unwrap_or([-gu / g00, -gv / g11]);
                (step[0].clamp(-0.5, 0.5), step[1].clamp(-0.5, 0.5))
            };

            let mut alpha = 1.0_f64;
            let mut accepted = false;
            let flat_tol = 64.0 * f64::EPSILON * d2 + 1e-30 * scale * scale;
            for _ in 0..14 {
                let (nu, nv) = clamp_uv(u + alpha * du, v + alpha * dv);
                let nev = eval_fn(nu, nv);
                let nr = sub3(nev.p, p);
                let nd2 = dot3(nr, nr);
                let (_, _, _, _, _, _, ng2) = active_grad(nu, nv, nr, &nev);
                // When d^2 hits the sqrt(eps_mach) floor near a positive minimum distance,
                // keep accepting damped Newton steps that shrink the orthogonal residual |g|.
                if nd2 < d2 || (nd2 <= d2 + flat_tol && ng2 < 0.9 * g2) {
                    let moved = norm3(sub3(nev.p, ev.p));
                    u = nu;
                    v = nv;
                    ev = nev;
                    r = nr;
                    d2 = nd2;
                    accepted = true;
                    if moved <= 1e-15 * scale && (alpha * du).abs() <= 1e-15 && (alpha * dv).abs() <= 1e-15 {
                        alpha = 0.0;
                    }
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted || alpha == 0.0 {
                break;
            }
        }

        let end_g2 = active_grad(u, v, r, &ev).6;
        let tie_tol = 64.0 * f64::EPSILON * d2.max(best_d2);
        if d2 + tie_tol < best_d2 || ((d2 - best_d2).abs() <= tie_tol && end_g2 < best_g2) {
            best_d2 = d2;
            best_g2 = end_g2;
            best_u = u;
            best_v = v;
            best_ev = ev;
        }
    }

    (best_u, best_v, best_ev)
}

fn curvatures_from_fundamental_forms(su: V3, sv: V3, suu: V3, suv: V3, svv: V3, n: V3) -> (f64, f64) {
    let e = dot3(su, su);
    let f = dot3(su, sv);
    let g = dot3(sv, sv);
    let denom = e * g - f * f;
    if !denom.is_finite() || denom <= 1e-30 * (e * g).max(1e-36) {
        return (0.0, 0.0);
    }
    let l = -dot3(suu, n);
    let m = -dot3(suv, n);
    let n2 = -dot3(svv, n);
    let mean = (e * n2 - 2.0 * f * m + g * l) / (2.0 * denom);
    let gauss = (l * n2 - m * m) / denom;
    let disc = (mean * mean - gauss).max(0.0).sqrt();
    (mean + disc, mean - disc)
}

// ============================================================================
// 4. `Sweep3` (`Surface3` Implementation)
// ============================================================================

/// Smooth swept wall surface generated by sweeping a 2D cross-section edge along a
/// rotation-minimizing Bishop frame `[u(s), v(s), t(s)]`.
#[derive(Clone, Debug)]
pub struct Sweep3 {
    pub spine: Spine3,
    pub seg: ProfileSeg2,
    pub up: Option<V3>,
    pub inward: bool,
    bishop: BishopSpine,
}

impl Sweep3 {
    pub fn new(spine: Spine3, seg: ProfileSeg2, up: Option<V3>, inward: bool) -> GeomResult<Self> {
        let bishop = BishopSpine::from_spine(&spine, up)?;
        Ok(Self { spine, seg, up, inward, bishop })
    }

    pub(crate) fn from_bishop(
        spine: Spine3,
        bishop: BishopSpine,
        seg: ProfileSeg2,
        up: Option<V3>,
        inward: bool,
    ) -> Self {
        Self { spine, seg, up, inward, bishop }
    }

    fn eval_deriv(&self, u: f64, v: f64, extended: bool) -> SurfEvalDeriv {
        let f = if extended { self.bishop.eval_extended(u) } else { self.bishop.eval(u) };
        let (c2, dc2, ddc2) = if extended {
            self.seg.eval_ext(v)
        } else {
            let vc = if self.seg.is_periodic() { v.rem_euclid(1.0) } else { v.clamp(0.0, 1.0) };
            (self.seg.eval(vc), self.seg.deriv(vc), self.seg.dderiv(vc))
        };
        let p = add3(f.c, add3(mul3(f.u, c2[0]), mul3(f.v, c2[1])));
        let l = f.speed;
        let alpha = l * (1.0 - f.k1 * c2[0] - f.k2 * c2[1]);
        let su = mul3(f.t, alpha);
        let sv = add3(mul3(f.u, dc2[0]), mul3(f.v, dc2[1]));

        let dt_du = mul3(add3(mul3(f.u, f.k1), mul3(f.v, f.k2)), l);
        let suu = mul3(dt_du, alpha);
        let dalpha_dv = -l * (f.k1 * dc2[0] + f.k2 * dc2[1]);
        let suv = mul3(f.t, dalpha_dv);
        let svv = add3(mul3(f.u, ddc2[0]), mul3(f.v, ddc2[1]));

        let len_dc = norm2(dc2);
        let n2 = if len_dc > 1e-24 { [dc2[1] / len_dc, -dc2[0] / len_dc] } else { [1.0, 0.0] };
        let sgn = if self.inward { -1.0 } else { 1.0 };
        let n = unit3(add3(mul3(f.u, sgn * n2[0]), mul3(f.v, sgn * n2[1])));
        let (k1, k2) = curvatures_from_fundamental_forms(su, sv, suu, suv, svv, n);
        SurfEvalDeriv { p, su, sv, suu, suv, svv, n, k1, k2 }
    }

    fn seed_candidates(&self, p: V3) -> Vec<(f64, f64)> {
        let n_u = (self.bishop.segs.len() * 24).clamp(24, 128);
        let mut cands: Vec<(f64, f64, f64)> = Vec::with_capacity(n_u + 1);
        for i in 0..=n_u {
            let u = (i as f64) / (n_u as f64);
            let f = self.bishop.eval(u);
            let rel = sub3(p, f.c);
            let q2 = [dot3(rel, f.u), dot3(rel, f.v)];
            let (v, cp) = self.seg.closest(q2);
            let pt = add3(f.c, add3(mul3(f.u, cp[0]), mul3(f.v, cp[1])));
            let d2 = dot3(sub3(pt, p), sub3(pt, p));
            cands.push((d2, u, v));
        }
        // Keep top global sample plus all local minima along u.
        let mut selected: Vec<(f64, f64, f64)> = Vec::new();
        for i in 0..cands.len() {
            let is_min =
                (i == 0 || cands[i].0 <= cands[i - 1].0) && (i + 1 == cands.len() || cands[i].0 <= cands[i + 1].0);
            if is_min {
                selected.push(cands[i]);
            }
        }
        selected.sort_by(|a, b| a.0.total_cmp(&b.0));
        selected.truncate(4);
        if selected.is_empty() {
            selected.push((0.0, 0.5, 0.5));
        }
        selected.into_iter().map(|(_, u, v)| (u, v)).collect()
    }
}

impl Surface3 for Sweep3 {
    fn kind_name(&self) -> &'static str {
        "sweep"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        if self.bishop.is_straight_only() && self.seg.is_line() {
            return None;
        }
        let nu = (self.bishop.segs.len() * 16).clamp(16, 96);
        let nv = if self.seg.is_line() { 1 } else { 16 };
        let mut max_k = 0.0_f64;
        for iu in 0..=nu {
            let u = (iu as f64) / (nu as f64);
            for iv in 0..=nv {
                let v = (iv as f64) / (nv as f64);
                let ev = self.eval_deriv(u, v, false);
                max_k = max_k.max(ev.k1.abs()).max(ev.k2.abs());
            }
        }
        let thresh = 1e-12 / self.bishop.total_len.max(1e-12);
        if max_k > thresh {
            Some(1.0 / max_k)
        } else {
            None
        }
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let seeds = self.seed_candidates(p);
        let ref_s = self.bishop.total_len.max(self.seg.arc_length()).max(1e-12);
        let (_, _, ev) =
            project_uv_newton(p, &seeds, (-0.25, 1.25), (-0.5, 1.5), self.seg.is_periodic(), ref_s, &|u, v| {
                self.eval_deriv(u, v, true)
            });
        dot3(sub3(p, ev.p), ev.n)
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let seeds = self.seed_candidates(p);
        let ref_s = self.bishop.total_len.max(self.seg.arc_length()).max(1e-12);
        let (u, v, ev) =
            project_uv_newton(p, &seeds, (0.0, 1.0), (0.0, 1.0), self.seg.is_periodic(), ref_s, &|u, v| {
                self.eval_deriv(u, v, false)
            });
        SurfHit3 { p: ev.p, n: ev.n, uv: [u, v], k1: ev.k1, k2: ev.k2, dist: norm3(sub3(p, ev.p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        self.eval_deriv(uv[0], uv[1], false).p
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        let seeds = self.seed_candidates(p);
        let ref_s = self.bishop.total_len.max(self.seg.arc_length()).max(1e-12);
        let (_, _, ev) =
            project_uv_newton(p, &seeds, (-0.25, 1.25), (-0.5, 1.5), self.seg.is_periodic(), ref_s, &|u, v| {
                self.eval_deriv(u, v, true)
            });
        ev.n
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

// ============================================================================
// 5. `Loft3` (`Surface3` Implementation with C1/C2 Axial Splines)
// ============================================================================

/// Solves a tridiagonal linear system `a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = rhs[i]` (Thomas algorithm).
fn solve_tridiag(a: &[f64], b: &[f64], c: &[f64], rhs: &[f64]) -> Vec<f64> {
    let n = rhs.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![rhs[0] / b[0]];
    }
    let mut cp = vec![0.0; n];
    let mut dp = vec![0.0; n];
    cp[0] = c[0] / b[0];
    dp[0] = rhs[0] / b[0];
    for i in 1..n {
        let m = b[i] - a[i] * cp[i - 1];
        cp[i] = if i + 1 < n { c[i] / m } else { 0.0 };
        dp[i] = (rhs[i] - a[i] * dp[i - 1]) / m;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = dp[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = dp[i] - cp[i] * x[i + 1];
    }
    x
}

/// Precomputed axial interpolation weights `m_k = sum_j w_mat[k][j] * y_j`.
#[derive(Clone, Debug)]
struct AxialSpline {
    us: Vec<f64>,
    interp: LoftInterp,
    w_mat: Vec<Vec<f64>>,
}

impl AxialSpline {
    fn new(us: Vec<f64>, interp: LoftInterp) -> Self {
        let k = us.len();
        let mut w_mat = vec![vec![0.0; k]; k];
        match interp {
            LoftInterp::Linear => {}
            LoftInterp::CatmullRom => {
                if k == 2 {
                    let inv_h = 1.0 / (us[1] - us[0]).max(1e-30);
                    w_mat[0][0] = -inv_h;
                    w_mat[0][1] = inv_h;
                    w_mat[1][0] = -inv_h;
                    w_mat[1][1] = inv_h;
                } else {
                    for i in 1..k - 1 {
                        let hm = (us[i] - us[i - 1]).max(1e-30);
                        let hp = (us[i + 1] - us[i]).max(1e-30);
                        let denom = hm + hp;
                        w_mat[i][i - 1] = -hp / (hm * denom);
                        w_mat[i][i] = (hp / hm - hm / hp) / denom;
                        w_mat[i][i + 1] = hm / (hp * denom);
                    }
                    // Quadratic 3-point Lagrange derivative at endpoints
                    let h0 = (us[1] - us[0]).max(1e-30);
                    let h1 = (us[2] - us[1]).max(1e-30);
                    w_mat[0][0] = -(2.0 * h0 + h1) / (h0 * (h0 + h1));
                    w_mat[0][1] = (h0 + h1) / (h0 * h1);
                    w_mat[0][2] = -h0 / (h1 * (h0 + h1));

                    let ha = (us[k - 2] - us[k - 3]).max(1e-30);
                    let hb = (us[k - 1] - us[k - 2]).max(1e-30);
                    w_mat[k - 1][k - 3] = hb / (ha * (ha + hb));
                    w_mat[k - 1][k - 2] = -(ha + hb) / (ha * hb);
                    w_mat[k - 1][k - 1] = (2.0 * hb + ha) / (hb * (ha + hb));
                }
            }
            LoftInterp::CubicSplineC2 | LoftInterp::SmoothStepC2 => {
                let clamped = interp == LoftInterp::SmoothStepC2;
                if k == 2 && !clamped {
                    let inv_h = 1.0 / (us[1] - us[0]).max(1e-30);
                    w_mat[0][0] = -inv_h;
                    w_mat[0][1] = inv_h;
                    w_mat[1][0] = -inv_h;
                    w_mat[1][1] = inv_h;
                } else if k >= 3 {
                    let mut a = vec![0.0; k];
                    let mut b = vec![0.0; k];
                    let mut c = vec![0.0; k];
                    if clamped {
                        b[0] = 1.0;
                        b[k - 1] = 1.0;
                    } else {
                        let h0 = (us[1] - us[0]).max(1e-30);
                        let hn = (us[k - 1] - us[k - 2]).max(1e-30);
                        b[0] = 2.0 / h0;
                        c[0] = 1.0 / h0;
                        a[k - 1] = 1.0 / hn;
                        b[k - 1] = 2.0 / hn;
                    }
                    for i in 1..k - 1 {
                        let hm = (us[i] - us[i - 1]).max(1e-30);
                        let hp = (us[i + 1] - us[i]).max(1e-30);
                        a[i] = 1.0 / hm;
                        b[i] = 2.0 * (1.0 / hm + 1.0 / hp);
                        c[i] = 1.0 / hp;
                    }
                    // Solve for each basis column j = 0..k
                    for j in 0..k {
                        let mut rhs = vec![0.0; k];
                        if !clamped {
                            let h0 = (us[1] - us[0]).max(1e-30);
                            if j == 0 {
                                rhs[0] -= 3.0 / (h0 * h0);
                            } else if j == 1 {
                                rhs[0] += 3.0 / (h0 * h0);
                            }
                            let hn = (us[k - 1] - us[k - 2]).max(1e-30);
                            if j == k - 2 {
                                rhs[k - 1] -= 3.0 / (hn * hn);
                            } else if j == k - 1 {
                                rhs[k - 1] += 3.0 / (hn * hn);
                            }
                        }
                        for i in 1..k - 1 {
                            let hm = (us[i] - us[i - 1]).max(1e-30);
                            let hp = (us[i + 1] - us[i]).max(1e-30);
                            if j == i - 1 {
                                rhs[i] -= 3.0 / (hm * hm);
                            } else if j == i {
                                rhs[i] += 3.0 / (hm * hm) - 3.0 / (hp * hp);
                            } else if j == i + 1 {
                                rhs[i] += 3.0 / (hp * hp);
                            }
                        }
                        let col = solve_tridiag(&a, &b, &c, &rhs);
                        for (w_row, &val) in w_mat.iter_mut().zip(&col) {
                            w_row[j] = val;
                        }
                    }
                }
            }
        }
        Self { us, interp, w_mat }
    }

    /// Computes `(phi[j], dphi_du[j], d2phi_du2[j])` at `u` (with tangent extension outside `[0, 1]` when `extended`).
    fn basis(&self, u: f64, extended: bool) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let k = self.us.len();
        if extended && u < 0.0 {
            let (mut phi, dphi, _) = self.basis(0.0, false);
            for j in 0..k {
                phi[j] += u * dphi[j];
            }
            return (phi, dphi, vec![0.0; k]);
        }
        if extended && u > 1.0 {
            let (mut phi, dphi, _) = self.basis(1.0, false);
            let du = u - 1.0;
            for j in 0..k {
                phi[j] += du * dphi[j];
            }
            return (phi, dphi, vec![0.0; k]);
        }

        let u = u.clamp(0.0, 1.0);
        let i = match self.us.binary_search_by(|v| v.total_cmp(&u)) {
            Ok(pos) => pos.min(k - 2),
            Err(pos) => pos.saturating_sub(1).min(k - 2),
        };
        let h = (self.us[i + 1] - self.us[i]).max(1e-30);
        let t = ((u - self.us[i]) / h).clamp(0.0, 1.0);

        let mut phi = vec![0.0; k];
        let mut dphi = vec![0.0; k];
        let mut ddphi = vec![0.0; k];

        match self.interp {
            LoftInterp::Linear => {
                phi[i] = 1.0 - t;
                phi[i + 1] = t;
                dphi[i] = -1.0 / h;
                dphi[i + 1] = 1.0 / h;
            }
            LoftInterp::SmoothStepC2 if k == 2 => {
                let t2 = t * t;
                let t3 = t2 * t;
                let w = t3 * (10.0 + t * (-15.0 + 6.0 * t));
                let dw = (30.0 * t2 * (1.0 - t) * (1.0 - t)) / h;
                let ddw = (60.0 * t * (1.0 - t) * (1.0 - 2.0 * t)) / (h * h);
                phi[0] = 1.0 - w;
                phi[1] = w;
                dphi[0] = -dw;
                dphi[1] = dw;
                ddphi[0] = -ddw;
                ddphi[1] = ddw;
            }
            LoftInterp::CatmullRom | LoftInterp::CubicSplineC2 | LoftInterp::SmoothStepC2 => {
                let t2 = t * t;
                let t3 = t2 * t;
                let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
                let h10 = t3 - 2.0 * t2 + t;
                let h01 = -2.0 * t3 + 3.0 * t2;
                let h11 = t3 - t2;

                let dh00 = (6.0 * t2 - 6.0 * t) / h;
                let dh10 = 3.0 * t2 - 4.0 * t + 1.0;
                let dh01 = (-6.0 * t2 + 6.0 * t) / h;
                let dh11 = 3.0 * t2 - 2.0 * t;

                let ddh00 = (12.0 * t - 6.0) / (h * h);
                let ddh10 = (6.0 * t - 4.0) / h;
                let ddh01 = (-12.0 * t + 6.0) / (h * h);
                let ddh11 = (6.0 * t - 2.0) / h;

                phi[i] += h00;
                phi[i + 1] += h01;
                dphi[i] += dh00;
                dphi[i + 1] += dh01;
                ddphi[i] += ddh00;
                ddphi[i + 1] += ddh01;

                for j in 0..k {
                    let wi = self.w_mat[i][j];
                    let wip = self.w_mat[i + 1][j];
                    phi[j] += h * (h10 * wi + h11 * wip);
                    dphi[j] += dh10 * wi + dh11 * wip;
                    ddphi[j] += ddh10 * wi + ddh11 * wip;
                }
            }
        }
        (phi, dphi, ddphi)
    }
}

/// One station slice of a [`Loft3`] patch.
#[derive(Clone, Copy, Debug)]
pub struct LoftPatchStation {
    pub frame: Pose3,
    pub seg: ProfileSeg2,
    pub u: f64,
}

/// Smooth C1/C2 lofted surface skinning ordered 2D curve segments across 3D frames.
#[derive(Clone, Debug)]
pub struct Loft3 {
    pub stations: Vec<LoftPatchStation>,
    pub interp: LoftInterp,
    pub inward: bool,
    axial_xs: AxialSpline,
    axial_spine: AxialSpline,
    parallel_frames: bool,
    ref_scale: f64,
}

impl Loft3 {
    pub fn new(stations: Vec<LoftPatchStation>, interp: LoftInterp, inward: bool) -> GeomResult<Self> {
        if stations.len() < 2 {
            return Err(GeomError("Loft3 requires at least 2 stations".into()));
        }
        let us: Vec<f64> = stations.iter().map(|s| s.u).collect();
        for w in us.windows(2) {
            if w[1] <= w[0] {
                return Err(GeomError("Loft3 station u parameters must be strictly increasing".into()));
            }
        }
        let parallel_frames = stations[1..].iter().all(|s| {
            norm3(sub3(s.frame.axes[0], stations[0].frame.axes[0])) < 1e-12
                && norm3(sub3(s.frame.axes[1], stations[0].frame.axes[1])) < 1e-12
        });
        let spine_interp = match interp {
            LoftInterp::SmoothStepC2 => {
                if stations.len() == 2 {
                    LoftInterp::Linear
                } else {
                    LoftInterp::CatmullRom
                }
            }
            other => other,
        };
        let axial_xs = AxialSpline::new(us.clone(), interp);
        let axial_spine = AxialSpline::new(us, spine_interp);

        let mut bb = Aabb::EMPTY;
        for st in &stations {
            for iv in 0..=4 {
                let q = st.seg.eval((iv as f64) * 0.25);
                bb.grow(st.frame.apply([q[0], q[1], 0.0]));
            }
        }
        let ref_scale = bb.diagonal().max(1e-12);
        Ok(Self { stations, interp, inward, axial_xs, axial_spine, parallel_frames, ref_scale })
    }

    fn is_periodic_v(&self) -> bool {
        self.stations.iter().all(|s| s.seg.is_periodic())
    }

    fn eval_pos(&self, u: f64, v: f64) -> V3 {
        let k = self.stations.len();
        let (phi_x, _, _) = self.axial_xs.basis(u, false);
        let periodic_v = self.is_periodic_v();
        let vc = if periodic_v { v.rem_euclid(1.0) } else { v.clamp(0.0, 1.0) };
        if self.parallel_frames && self.interp == LoftInterp::SmoothStepC2 {
            let (phi_s, _, _) = self.axial_spine.basis(u, false);
            let e0 = self.stations[0].frame.axes[0];
            let e1 = self.stations[0].frame.axes[1];
            let mut o_pos = [0.0; 3];
            let mut x2 = [0.0; 2];
            for j in 0..k {
                let st = &self.stations[j];
                o_pos = add3(o_pos, mul3(st.frame.origin, phi_s[j]));
                let c2 = mul2(st.seg.eval(vc), st.frame.scale);
                x2 = add2(x2, mul2(c2, phi_x[j]));
            }
            add3(o_pos, add3(mul3(e0, x2[0]), mul3(e1, x2[1])))
        } else {
            let mut p = [0.0; 3];
            for (st, &w) in self.stations.iter().zip(&phi_x) {
                let c2 = st.seg.eval(vc);
                let w_p = st.frame.apply([c2[0], c2[1], 0.0]);
                p = add3(p, mul3(w_p, w));
            }
            p
        }
    }

    fn eval_deriv(&self, u: f64, v: f64, extended: bool) -> SurfEvalDeriv {
        let k = self.stations.len();
        let (phi_x, dphi_x, ddphi_x) = self.axial_xs.basis(u, extended);
        let (phi_s, dphi_s, ddphi_s) = self.axial_spine.basis(u, extended);
        let periodic_v = self.is_periodic_v();

        let eval_st_v = |st: &LoftPatchStation| -> (V2, V2, V2) {
            if extended {
                st.seg.eval_ext(v)
            } else {
                let vc = if periodic_v { v.rem_euclid(1.0) } else { v.clamp(0.0, 1.0) };
                (st.seg.eval(vc), st.seg.deriv(vc), st.seg.dderiv(vc))
            }
        };

        let (mut p, mut su, mut sv, mut suu, mut suv, mut svv) =
            ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);

        if self.parallel_frames && self.interp == LoftInterp::SmoothStepC2 {
            let e0 = self.stations[0].frame.axes[0];
            let e1 = self.stations[0].frame.axes[1];
            let mut o_pos = [0.0; 3];
            let mut o_du = [0.0; 3];
            let mut o_duu = [0.0; 3];
            let (mut x2, mut x2u, mut x2uu, mut x2v, mut x2uv, mut x2vv) =
                ([0.0; 2], [0.0; 2], [0.0; 2], [0.0; 2], [0.0; 2], [0.0; 2]);
            for j in 0..k {
                let org = self.stations[j].frame.origin;
                o_pos = add3(o_pos, mul3(org, phi_s[j]));
                o_du = add3(o_du, mul3(org, dphi_s[j]));
                o_duu = add3(o_duu, mul3(org, ddphi_s[j]));

                let (c2, dc2, ddc2) = eval_st_v(&self.stations[j]);
                let c2 = mul2(c2, self.stations[j].frame.scale);
                let dc2 = mul2(dc2, self.stations[j].frame.scale);
                let ddc2 = mul2(ddc2, self.stations[j].frame.scale);

                x2 = add2(x2, mul2(c2, phi_x[j]));
                x2u = add2(x2u, mul2(c2, dphi_x[j]));
                x2uu = add2(x2uu, mul2(c2, ddphi_x[j]));
                x2v = add2(x2v, mul2(dc2, phi_x[j]));
                x2uv = add2(x2uv, mul2(dc2, dphi_x[j]));
                x2vv = add2(x2vv, mul2(ddc2, phi_x[j]));
            }
            let lift = |q: V2| add3(mul3(e0, q[0]), mul3(e1, q[1]));
            p = add3(o_pos, lift(x2));
            su = add3(o_du, lift(x2u));
            suu = add3(o_duu, lift(x2uu));
            sv = lift(x2v);
            suv = lift(x2uv);
            svv = lift(x2vv);
        } else {
            for j in 0..k {
                let st = &self.stations[j];
                let (c2, dc2, ddc2) = eval_st_v(st);
                let w_p = st.frame.apply([c2[0], c2[1], 0.0]);
                let w_dv = mul3(add3(mul3(st.frame.axes[0], dc2[0]), mul3(st.frame.axes[1], dc2[1])), st.frame.scale);
                let w_ddv =
                    mul3(add3(mul3(st.frame.axes[0], ddc2[0]), mul3(st.frame.axes[1], ddc2[1])), st.frame.scale);

                p = add3(p, mul3(w_p, phi_x[j]));
                su = add3(su, mul3(w_p, dphi_x[j]));
                suu = add3(suu, mul3(w_p, ddphi_x[j]));
                sv = add3(sv, mul3(w_dv, phi_x[j]));
                suv = add3(suv, mul3(w_dv, dphi_x[j]));
                svv = add3(svv, mul3(w_ddv, phi_x[j]));
            }
        }

        let cr = cross3(sv, su);
        let len_cr = norm3(cr);
        let mut n = if len_cr > 1e-24 * self.ref_scale {
            mul3(cr, 1.0 / len_cr)
        } else {
            // Collapsed-edge tip fallback: probe slightly away from endpoint in u
            let u_probe = if u < 0.5 { (u + 1e-4).min(0.99) } else { (u - 1e-4).max(0.01) };
            let mut sv_p = [0.0; 3];
            let mut su_p = [0.0; 3];
            let (pp, dpp, _) = self.axial_xs.basis(u_probe, false);
            for j in 0..k {
                let st = &self.stations[j];
                let (c2, dc2, _) = eval_st_v(st);
                let w_p = st.frame.apply([c2[0], c2[1], 0.0]);
                let w_dv = mul3(add3(mul3(st.frame.axes[0], dc2[0]), mul3(st.frame.axes[1], dc2[1])), st.frame.scale);
                su_p = add3(su_p, mul3(w_p, dpp[j]));
                sv_p = add3(sv_p, mul3(w_dv, pp[j]));
            }
            let crp = cross3(sv_p, su_p);
            if norm3(crp) > 1e-30 {
                unit3(crp)
            } else {
                self.stations[0].frame.axes[0]
            }
        };
        if self.inward {
            n = mul3(n, -1.0);
        }
        let (k1, k2) = curvatures_from_fundamental_forms(su, sv, suu, suv, svv, n);
        SurfEvalDeriv { p, su, sv, suu, suv, svv, n, k1, k2 }
    }

    fn seed_candidates(&self, p: V3) -> Vec<(f64, f64)> {
        let nu = (self.stations.len() * 3).clamp(10, 24);
        let nv = 5usize;
        let mut cands: Vec<(f64, f64, f64)> = Vec::with_capacity((nu + 1) * (nv + 1));
        for iu in 0..=nu {
            let u = (iu as f64) / (nu as f64);
            for iv in 0..=nv {
                let v = (iv as f64) / (nv as f64);
                let pt = self.eval_pos(u, v);
                let d2 = dot3(sub3(pt, p), sub3(pt, p));
                cands.push((d2, u, v));
            }
        }
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut selected: Vec<(f64, f64)> = Vec::new();
        for &(_, u, v) in &cands {
            if selected.iter().all(|&(su, sv)| (su - u).hypot(sv - v) > 0.1) {
                selected.push((u, v));
                if selected.len() >= 3 {
                    break;
                }
            }
        }
        if selected.is_empty() {
            selected.push((0.5, 0.5));
        }
        selected
    }
}

impl Surface3 for Loft3 {
    fn kind_name(&self) -> &'static str {
        "loft"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        let nu = (self.stations.len() * 12).clamp(16, 64);
        let nv = 12usize;
        let mut max_k = 0.0_f64;
        for iu in 0..=nu {
            let u = (iu as f64) / (nu as f64);
            for iv in 0..=nv {
                let v = (iv as f64) / (nv as f64);
                let ev = self.eval_deriv(u, v, false);
                max_k = max_k.max(ev.k1.abs()).max(ev.k2.abs());
            }
        }
        let thresh = 1e-12 / self.ref_scale;
        if max_k > thresh {
            Some(1.0 / max_k)
        } else {
            None
        }
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let seeds = self.seed_candidates(p);
        let (_, _, ev) =
            project_uv_newton(p, &seeds, (-0.25, 1.25), (-0.5, 1.5), self.is_periodic_v(), self.ref_scale, &|u, v| {
                self.eval_deriv(u, v, true)
            });
        dot3(sub3(p, ev.p), ev.n)
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let seeds = self.seed_candidates(p);
        let (u, v, ev) =
            project_uv_newton(p, &seeds, (0.0, 1.0), (0.0, 1.0), self.is_periodic_v(), self.ref_scale, &|u, v| {
                self.eval_deriv(u, v, false)
            });
        SurfHit3 { p: ev.p, n: ev.n, uv: [u, v], k1: ev.k1, k2: ev.k2, dist: norm3(sub3(p, ev.p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        self.eval_deriv(uv[0], uv[1], false).p
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        let seeds = self.seed_candidates(p);
        let (_, _, ev) =
            project_uv_newton(p, &seeds, (-0.25, 1.25), (-0.5, 1.5), self.is_periodic_v(), self.ref_scale, &|u, v| {
                self.eval_deriv(u, v, true)
            });
        ev.n
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

// ============================================================================
// 6. `SweepSolid` & `LoftedSolid` + Watertight Discretization Helpers
// ============================================================================

/// Watertight discretized patch ready for `plc3` ingestion.
#[derive(Clone, Debug)]
pub struct DiscretizedPatch {
    pub surface: Arc<dyn Surface3>,
    pub role: String,
    pub tris: Vec<[u32; 3]>,
}

/// Complete watertight surface mesh decomposed into exact `Surface3` patches.
#[derive(Clone, Debug)]
pub struct DiscretizedSolid {
    pub verts: Vec<V3>,
    pub patches: Vec<DiscretizedPatch>,
}

/// Local-frame swept solid geometry for `SolidGeom::Swept`.
#[derive(Clone, Debug)]
pub struct SweepSolid {
    pub spine: Spine3,
    pub shape: LShape,
    pub xf: Xf2,
    pub up: Option<V3>,
    pub closed: bool,
}

impl SweepSolid {
    pub fn validate(&self) -> GeomResult<()> {
        let segs = self.spine.to_segs()?;
        let spans = split_spine_smooth_spans(&segs);
        let segs2 = shape_to_ccw_segs(&self.shape, &self.xf);
        let mut r_max = 0.0_f64;
        for (s, _) in &segs2 {
            for k in 0..=8 {
                let q = s.eval((k as f64) * 0.125);
                r_max = r_max.max(norm2(q));
            }
        }
        for span in spans {
            let bishop = BishopSpine::from_segs(&span, self.up)?;
            if bishop.is_straight_only() {
                continue;
            }
            let nu = (span.len() * 32).clamp(32, 256);
            for iu in 0..=nu {
                let u = (iu as f64) / (nu as f64);
                let f = bishop.eval(u);
                for (s, _) in &segs2 {
                    for iv in 0..=8 {
                        let q = s.eval((iv as f64) * 0.125);
                        if 1.0 - f.k1 * q[0] - f.k2 * q[1] <= 1e-6 {
                            return Err(GeomError(format!(
                                "Sweep bend radius is smaller than cross-section radius (r_max ~ {r_max:.3e}), causing local self-intersection"
                            )));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    pub fn min_curvature_radius(&self) -> Option<f64> {
        let segs2 = shape_to_ccw_segs(&self.shape, &self.xf);
        let mut r_xs = 0.0_f64;
        for (s, _) in &segs2 {
            for k in 0..=8 {
                r_xs = r_xs.max(norm2(s.eval((k as f64) * 0.125)));
            }
        }
        if r_xs > 0.0 {
            Some(r_xs)
        } else {
            None
        }
    }

    pub fn local_bbox(&self) -> Aabb {
        let Ok(segs) = self.spine.to_segs() else {
            return Aabb::EMPTY;
        };
        let Ok(bishop) = BishopSpine::from_segs(&segs, self.up) else {
            return Aabb::EMPTY;
        };
        let segs2 = shape_to_ccw_segs(&self.shape, &self.xf);
        let mut pts2 = Vec::new();
        for (s, _) in &segs2 {
            for k in 0..=16 {
                pts2.push(s.eval((k as f64) / 16.0));
            }
        }
        let nu = (segs.len() * 32).clamp(32, 192);
        let mut bb = Aabb::EMPTY;
        for iu in 0..=nu {
            let f = bishop.eval((iu as f64) / (nu as f64));
            for &q in &pts2 {
                bb.grow(add3(f.c, add3(mul3(f.u, q[0]), mul3(f.v, q[1]))));
            }
        }
        let pad = 1e-3 * bishop.total_len.max(1e-12);
        if bb.is_empty() {
            bb
        } else {
            bb.pad(pad)
        }
    }

    pub fn local_sdf(&self, p: V3) -> f64 {
        let Ok(segs) = self.spine.to_segs() else {
            return f64::INFINITY;
        };
        let spans = split_spine_smooth_spans(&segs);
        let inv_xf = self.xf.inverse();
        let xscale = self.xf.scale();
        let mut best_sdf = f64::INFINITY;

        for span in &spans {
            let Ok(bishop) = BishopSpine::from_segs(span, self.up) else {
                continue;
            };
            let nu = (span.len() * 24).clamp(24, 96);
            let mut min_pts = Vec::new();
            let mut vals = Vec::with_capacity(nu + 1);
            for iu in 0..=nu {
                let u = (iu as f64) / (nu as f64);
                let f = bishop.eval(u);
                vals.push((norm3(sub3(p, f.c)), u));
            }
            for i in 0..vals.len() {
                if (i == 0 || vals[i].0 <= vals[i - 1].0) && (i + 1 == vals.len() || vals[i].0 <= vals[i + 1].0) {
                    min_pts.push(vals[i].1);
                }
            }
            if min_pts.is_empty() {
                min_pts.push(0.5);
            }
            for mut u in min_pts {
                // 1D Newton for (C(u) - p) . t(u) = 0
                for _ in 0..12 {
                    let (f, dt_du, _) = bishop.dframe_du(u);
                    let r = sub3(f.c, p);
                    let g = dot3(r, f.t);
                    let dg = f.speed + dot3(r, dt_du);
                    if dg.abs() <= 1e-24 {
                        break;
                    }
                    let next = (u - g / dg).clamp(0.0, 1.0);
                    if (next - u).abs() <= 1e-13 {
                        u = next;
                        break;
                    }
                    u = next;
                }
                let f = bishop.eval(u);
                let rel = sub3(p, f.c);
                let q2 = [dot3(rel, f.u), dot3(rel, f.v)];
                let d_xs = xscale * self.shape.sdf(inv_xf.apply(q2));
                let axial = dot3(rel, f.t);
                let d = if self.closed {
                    d_xs
                } else {
                    let at_cap = (u <= 1e-9 && axial < 0.0) || (u >= 1.0 - 1e-9 && axial > 0.0);
                    if !at_cap {
                        d_xs
                    } else if d_xs > 0.0 {
                        d_xs.hypot(axial.abs())
                    } else {
                        d_xs.max(axial.abs())
                    }
                };
                if d < best_sdf {
                    best_sdf = d;
                }
            }
        }
        best_sdf
    }

    pub fn key(&self, h: &mut Hasher64) {
        self.spine.key(h);
        self.shape.hash(h);
        h.f64(self.xf.m[0][0])
            .f64(self.xf.m[0][1])
            .f64(self.xf.m[1][0])
            .f64(self.xf.m[1][1])
            .f64(self.xf.t[0])
            .f64(self.xf.t[1])
            .u64(self.closed as u64);
        if let Some(u) = self.up {
            h.u64(1).f64(u[0]).f64(u[1]).f64(u[2]);
        } else {
            h.u64(0);
        }
    }

    /// Watertight surface discretization bounded by chord deviation `delta`, transformed into `pose`.
    pub fn discretize(&self, pose: &Pose3, delta: f64) -> GeomResult<DiscretizedSolid> {
        let segs_local = self.spine.to_segs()?;
        let mirrored = dot3(cross3(pose.axes[0], pose.axes[1]), pose.axes[2]) < 0.0;
        let map_seg = |s: &SpineSeg3| -> SpineSeg3 {
            match *s {
                SpineSeg3::Line { p0, p1 } => SpineSeg3::Line { p0: pose.apply(p0), p1: pose.apply(p1) },
                SpineSeg3::Arc { center, u0, axis, r, sweep } => SpineSeg3::Arc {
                    center: pose.apply(center),
                    u0: unit3(pose.apply_dir(u0)),
                    axis: unit3(mul3(pose.apply_dir(axis), if mirrored { -1.0 } else { 1.0 })),
                    r: r * pose.scale,
                    sweep: if mirrored { -sweep } else { sweep },
                },
                SpineSeg3::QuadBezier { p0, p1, p2 } => {
                    SpineSeg3::QuadBezier { p0: pose.apply(p0), p1: pose.apply(p1), p2: pose.apply(p2) }
                }
                SpineSeg3::CubicBezier { p0, p1, p2, p3 } => SpineSeg3::CubicBezier {
                    p0: pose.apply(p0),
                    p1: pose.apply(p1),
                    p2: pose.apply(p2),
                    p3: pose.apply(p3),
                },
            }
        };
        let segs_world: Vec<SpineSeg3> = segs_local.iter().map(map_seg).collect();
        let up_world = self.up.map(|u| unit3(pose.apply_dir(u)));

        // Cross-section segments scaled to world units (and mirrored to keep right-handed frame if pose mirrors)
        let raw_segs2 = shape_to_ccw_segs(&self.shape, &self.xf);
        let mut segs2: Vec<(ProfileSeg2, String)> = raw_segs2
            .into_iter()
            .map(|(s, role)| {
                let scaled = scale_profile_seg(s, pose.scale);
                let final_s = if mirrored { scaled.mirror_x_ccw() } else { scaled };
                (final_s, role)
            })
            .collect();
        if mirrored {
            segs2.reverse();
        }
        if segs2.is_empty() {
            return Err(GeomError("Sweep cross-section has no boundary segments".into()));
        }

        let delta_eff = delta.max(1e-13);
        let mut perim_2d: Vec<V2> = Vec::new();
        let mut seg_spans: Vec<(usize, usize, ProfileSeg2, String)> = Vec::new();
        let dup_tol = 1e-11 * delta_eff.max(1.0);
        for (seg, role) in &segs2 {
            let vs = seg.discretize_params(delta_eff);
            if vs.len() < 2 {
                continue;
            }
            let pts: Vec<V2> = vs.iter().map(|&v| seg.eval(v)).collect();
            let start_idx = perim_2d.len();
            for (k, &pt) in pts.iter().enumerate() {
                if k == 0 && !perim_2d.is_empty() && dist2(*perim_2d.last().unwrap(), pt) <= dup_tol {
                    continue;
                }
                if k + 1 == pts.len() && !perim_2d.is_empty() && dist2(perim_2d[0], pt) <= dup_tol {
                    continue;
                }
                perim_2d.push(pt);
            }
            let seg_start = if start_idx > 0 && dist2(perim_2d[start_idx - 1], pts[0]) <= dup_tol {
                start_idx - 1
            } else {
                start_idx
            };
            seg_spans.push((seg_start, pts.len() - 1, *seg, role.clone()));
        }
        let n_ring = perim_2d.len();
        if n_ring < 3 {
            return Err(GeomError("Sweep cross-section collapsed below 3 ring vertices".into()));
        }
        let max_radial = perim_2d.iter().map(|&q| norm2(q)).fold(0.0_f64, f64::max);

        // If the spine is piecewise linear with corners, miter each straight leg; otherwise split at G0 corners.
        let smooth_spans = split_spine_smooth_spans(&segs_world);
        let all_straight = segs_world.iter().all(|s| matches!(s, SpineSeg3::Line { .. }));
        if smooth_spans.len() > 1 && all_straight && !self.closed {
            return self.discretize_mitered_lines(&segs_world, up_world, &perim_2d, &seg_spans, mirrored);
        }

        let mut verts: Vec<V3> = Vec::new();
        let mut patches: Vec<DiscretizedPatch> = Vec::new();
        let cap_tris = ear_clip_2d_exact(&perim_2d);

        // Propagate Bishop `up` across smooth spans when multiple G0 spans exist.
        let mut cur_up = up_world;
        let mut prev_end_t: Option<V3> = None;

        for (span_idx, span_segs) in smooth_spans.iter().enumerate() {
            if let (Some(pt), Some(up_v)) = (prev_end_t, cur_up) {
                let ts = span_segs[0].tangent(0.0);
                cur_up = Some(minimal_rotate(pt, ts, up_v));
            }
            let span_spine = Spine3::Segs(span_segs.clone());
            let bishop = BishopSpine::from_segs(span_segs, cur_up)?;
            let us = bishop.sample_u_for_chord(max_radial, delta_eff);
            let m = us.len() - 1;

            let is_truly_closed = self.closed
                && smooth_spans.len() == 1
                && norm3(sub3(bishop.eval(0.0).c, bishop.eval(1.0).c)) <= 1e-8 * bishop.total_len.max(1.0)
                && norm3(sub3(bishop.eval(0.0).t, bishop.eval(1.0).t)) <= 1e-6
                && norm3(sub3(bishop.eval(0.0).u, bishop.eval(1.0).u)) <= 1e-6;

            let mut rings: Vec<Vec<u32>> = Vec::with_capacity(m + 1);
            for (iu, &u_val) in us.iter().enumerate() {
                if is_truly_closed && iu == m {
                    rings.push(rings[0].clone());
                    break;
                }
                let f = bishop.eval(u_val);
                let is_cap = !is_truly_closed && (iu == 0 || iu == m);
                let mut ring = Vec::with_capacity(n_ring);
                for &q in &perim_2d {
                    let vid = verts.len() as u32;
                    let mut pt = add3(f.c, add3(mul3(f.u, q[0]), mul3(f.v, q[1])));
                    if is_cap {
                        // Project start/end cap ring vertices strictly onto the planar cap plane so
                        // floating-point frame arithmetic cannot leave `1e-17` non-planarity slivers.
                        pt = sub3(pt, mul3(f.t, dot3(sub3(pt, f.c), f.t)));
                    }
                    verts.push(pt);
                    ring.push(vid);
                }
                rings.push(ring);
            }

            let suf = if smooth_spans.len() > 1 { format!("_{span_idx}") } else { String::new() };
            for (seg_start, count, seg, role) in &seg_spans {
                let surf = Arc::new(Sweep3::from_bishop(span_spine.clone(), bishop.clone(), *seg, cur_up, false));
                let mut tris = Vec::with_capacity(2 * m * (*count));
                for iu in 0..m {
                    for k in 0..*count {
                        let j0 = (seg_start + k) % n_ring;
                        let j1 = (j0 + 1) % n_ring;
                        let (a0, a1, b0, b1) = (rings[iu][j0], rings[iu][j1], rings[iu + 1][j0], rings[iu + 1][j1]);
                        tris.push([a0, a1, b1]);
                        tris.push([a0, b1, b0]);
                    }
                }
                patches.push(DiscretizedPatch { surface: surf, role: format!("side:{role}{suf}"), tris });
            }

            if !is_truly_closed {
                let f0 = bishop.eval(0.0);
                let f1 = bishop.eval(1.0);
                let mut s_tris = Vec::with_capacity(cap_tris.len());
                let mut e_tris = Vec::with_capacity(cap_tris.len());
                for &[i0, i1, i2] in &cap_tris {
                    s_tris.push([rings[0][i0], rings[0][i2], rings[0][i1]]);
                    e_tris.push([rings[m][i0], rings[m][i1], rings[m][i2]]);
                }
                patches.push(DiscretizedPatch {
                    surface: Arc::new(Plane3::new(f0.c, mul3(f0.t, -1.0))),
                    role: format!("start{suf}"),
                    tris: s_tris,
                });
                patches.push(DiscretizedPatch {
                    surface: Arc::new(Plane3::new(f1.c, f1.t)),
                    role: format!("end{suf}"),
                    tris: e_tris,
                });
                let _ = mirrored;
            }
            let f_end = bishop.eval(1.0);
            cur_up = Some(f_end.v);
            prev_end_t = Some(f_end.t);
        }

        Ok(DiscretizedSolid { verts, patches })
    }

    fn discretize_mitered_lines(
        &self,
        segs_world: &[SpineSeg3],
        up_world: Option<V3>,
        perim_2d: &[V2],
        seg_spans: &[(usize, usize, ProfileSeg2, String)],
        _mirrored: bool,
    ) -> GeomResult<DiscretizedSolid> {
        let n_seg = segs_world.len();
        let n_ring = perim_2d.len();
        let cap_tris = ear_clip_2d_exact(perim_2d);
        let mut verts: Vec<V3> = Vec::new();
        let mut patches: Vec<DiscretizedPatch> = Vec::new();

        // Build per-leg frames via minimal rotation across corners
        let mut frames = Vec::with_capacity(n_seg);
        let t0 = segs_world[0].tangent(0.0);
        let (mut u_cur, mut v_cur, mut t_prev) = initial_bishop_frame(t0, up_world);
        frames.push((u_cur, v_cur, t_prev));
        for s in &segs_world[1..] {
            let t_next = s.tangent(0.0);
            u_cur = unit3(minimal_rotate(t_prev, t_next, u_cur));
            u_cur = unit3(sub3(u_cur, mul3(t_next, dot3(u_cur, t_next))));
            v_cur = unit3(cross3(t_next, u_cur));
            t_prev = t_next;
            frames.push((u_cur, v_cur, t_next));
        }

        let mut joint_rings: Vec<Vec<u32>> = Vec::with_capacity(n_seg + 1);
        for ji in 0..=n_seg {
            let pt = if ji < n_seg { segs_world[ji].eval(0.0) } else { segs_world[n_seg - 1].eval(1.0) };
            let (u, v, t) = if ji < n_seg { frames[ji] } else { frames[n_seg - 1] };
            let n_miter = if ji == 0 || ji == n_seg {
                t
            } else {
                let sum = add3(frames[ji - 1].2, frames[ji].2);
                let l = norm3(sum);
                if l <= 1e-6 {
                    return Err(GeomError("Sweep polyline has a 180-degree reversal corner".into()));
                }
                mul3(sum, 1.0 / l)
            };
            let denom = dot3(t, n_miter);
            if denom.abs() <= 0.1 {
                return Err(GeomError("Sweep polyline has a sharp corner exceeding miter angle limit".into()));
            }
            let mut ring = Vec::with_capacity(n_ring);
            for &q in perim_2d {
                let p_base = add3(pt, add3(mul3(u, q[0]), mul3(v, q[1])));
                let shift = -dot3(sub3(p_base, pt), n_miter) / denom;
                let vid = verts.len() as u32;
                verts.push(add3(p_base, mul3(t, shift)));
                ring.push(vid);
            }
            joint_rings.push(ring);
        }

        for si in 0..n_seg {
            let p0 = segs_world[si].eval(0.0);
            let p1 = segs_world[si].eval(1.0);
            let (_, _, t_leg) = frames[si];
            let span_spine = Spine3::Segs(vec![SpineSeg3::Line { p0, p1 }]);
            let bishop = BishopSpine::from_segs(&[SpineSeg3::Line { p0, p1 }], Some(frames[si].1))?;
            for (seg_start, count, seg, role) in seg_spans {
                let surf: Arc<dyn Surface3> = if seg.is_line() {
                    let a = seg.eval(0.0);
                    let b = seg.eval(1.0);
                    let d = sub2(b, a);
                    let n2 = [d[1], -d[0]];
                    let n_w = unit3(add3(mul3(frames[si].0, n2[0]), mul3(frames[si].1, n2[1])));
                    let o_w = add3(p0, add3(mul3(frames[si].0, a[0]), mul3(frames[si].1, a[1])));
                    Arc::new(Plane3::new(o_w, n_w))
                } else {
                    Arc::new(Sweep3::from_bishop(span_spine.clone(), bishop.clone(), *seg, Some(frames[si].1), false))
                };
                let mut tris = Vec::with_capacity(2 * (*count));
                for k in 0..*count {
                    let j0 = (seg_start + k) % n_ring;
                    let j1 = (j0 + 1) % n_ring;
                    let (a0, a1, b0, b1) =
                        (joint_rings[si][j0], joint_rings[si][j1], joint_rings[si + 1][j0], joint_rings[si + 1][j1]);
                    tris.push([a0, a1, b1]);
                    tris.push([a0, b1, b0]);
                }
                patches.push(DiscretizedPatch { surface: surf, role: format!("side:{role}_{si}"), tris });
            }
            let _ = t_leg;
        }

        let mut s_tris = Vec::with_capacity(cap_tris.len());
        let mut e_tris = Vec::with_capacity(cap_tris.len());
        for &[i0, i1, i2] in &cap_tris {
            s_tris.push([joint_rings[0][i0], joint_rings[0][i2], joint_rings[0][i1]]);
            e_tris.push([joint_rings[n_seg][i0], joint_rings[n_seg][i1], joint_rings[n_seg][i2]]);
        }
        let p_start = segs_world[0].eval(0.0);
        let p_end = segs_world[n_seg - 1].eval(1.0);
        patches.push(DiscretizedPatch {
            surface: Arc::new(Plane3::new(p_start, mul3(frames[0].2, -1.0))),
            role: "start".into(),
            tris: s_tris,
        });
        patches.push(DiscretizedPatch {
            surface: Arc::new(Plane3::new(p_end, frames[n_seg - 1].2)),
            role: "end".into(),
            tris: e_tris,
        });

        Ok(DiscretizedSolid { verts, patches })
    }
}

fn scale_profile_seg(s: ProfileSeg2, k: f64) -> ProfileSeg2 {
    if (k - 1.0).abs() <= 1e-15 {
        return s;
    }
    match s {
        ProfileSeg2::Line { p0, p1 } => ProfileSeg2::Line { p0: mul2(p0, k), p1: mul2(p1, k) },
        ProfileSeg2::Arc { c, r, a0, sweep } => ProfileSeg2::Arc { c: mul2(c, k), r: r * k, a0, sweep },
        ProfileSeg2::EllArc { c, a, b, phi, t0, t1 } => {
            ProfileSeg2::EllArc { c: mul2(c, k), a: a * k, b: b * k, phi, t0, t1 }
        }
        ProfileSeg2::QuadBezier { p } => ProfileSeg2::QuadBezier { p: [mul2(p[0], k), mul2(p[1], k), mul2(p[2], k)] },
        ProfileSeg2::CubicBezier { p } => {
            ProfileSeg2::CubicBezier { p: [mul2(p[0], k), mul2(p[1], k), mul2(p[2], k), mul2(p[3], k)] }
        }
    }
}

/// One local cross-section station for [`LoftedSolid`].
#[derive(Clone, Debug)]
pub struct LoftSectionData {
    pub shape: LShape,
    pub xf: Xf2,
    pub origin: V3,
    pub normal: Option<V3>,
    pub up: Option<V3>,
}

/// Local-frame lofted solid geometry for `SolidGeom::Lofted`.
#[derive(Clone, Debug)]
pub struct LoftedSolid {
    pub sections: Vec<LoftSectionData>,
    pub axis: Option<Axis>,
    pub interp: LoftInterp,
}

type LoftFramesAndSegs = (Vec<Pose3>, Vec<Vec<(ProfileSeg2, String)>>, Vec<f64>);

impl LoftedSolid {
    pub fn validate(&self) -> GeomResult<()> {
        if self.sections.len() < 2 {
            return Err(GeomError("LoftedSolid requires at least 2 cross-section stations".into()));
        }
        let mut tot_step = 0.0_f64;
        for w in self.sections.windows(2) {
            let d = norm3(sub3(w[1].origin, w[0].origin));
            if !d.is_finite() || d <= 1e-15 {
                return Err(GeomError("Loft has two consecutive cross-sections at identical origins".into()));
            }
            tot_step += d;
        }
        if tot_step <= 1e-15 {
            return Err(GeomError("Loft has zero total axial span".into()));
        }
        Ok(())
    }

    pub fn min_curvature_radius(&self) -> Option<f64> {
        let mut r_xs = 0.0_f64;
        for s in &self.sections {
            for (seg, _) in shape_to_ccw_segs(&s.shape, &s.xf) {
                for k in 0..=4 {
                    r_xs = r_xs.max(norm2(seg.eval((k as f64) * 0.25)));
                }
            }
        }
        if r_xs > 0.0 {
            Some(r_xs)
        } else {
            None
        }
    }

    fn resolve_frames_and_segs(&self, pose: &Pose3) -> GeomResult<LoftFramesAndSegs> {
        self.validate()?;
        let k = self.sections.len();
        let mirrored = dot3(cross3(pose.axes[0], pose.axes[1]), pose.axes[2]) < 0.0;

        let mut origins_w: Vec<V3> = self.sections.iter().map(|s| pose.apply(s.origin)).collect();
        let _ = &mut origins_w;

        let mut us = Vec::with_capacity(k);
        us.push(0.0);
        let mut acc = 0.0;
        for i in 0..k - 1 {
            acc += norm3(sub3(origins_w[i + 1], origins_w[i]));
            us.push(acc);
        }
        let tot = acc.max(1e-30);
        for u in &mut us {
            *u /= tot;
        }

        let mut frames = Vec::with_capacity(k);
        let mut section_segs = Vec::with_capacity(k);

        if let Some(ax) = self.axis {
            let ax_idx = ax.index();
            let pm = crate::scene::axis_perm(ax_idx);
            let mut e_ax = [0.0; 3];
            e_ax[ax_idx] = 1.0;
            let e_ax_w = unit3(pose.apply_dir(e_ax));
            let dir_sgn = if dot3(sub3(origins_w[k - 1], origins_w[0]), e_ax_w) >= 0.0 { 1.0 } else { -1.0 };

            let mut e_p0 = [0.0; 3];
            e_p0[pm[0]] = 1.0;
            let mut e_p1 = [0.0; 3];
            e_p1[pm[1]] = 1.0;
            let p0_w = unit3(pose.apply_dir(e_p0));
            let p1_w = unit3(pose.apply_dir(e_p1));
            let t_w = mul3(e_ax_w, dir_sgn);
            let right_handed_p0_p1 = dot3(cross3(p0_w, p1_w), t_w) >= 0.0;
            let (e0_rh, e1_rh) = if right_handed_p0_p1 { (p0_w, p1_w) } else { (unit3(cross3(p1_w, t_w)), p1_w) };

            for (&origin, sec) in origins_w.iter().zip(&self.sections) {
                let st_frame = Pose3 { origin, axes: [e0_rh, e1_rh, t_w], scale: 1.0 };
                frames.push(st_frame);
                let raw = shape_to_ccw_segs(&sec.shape, &sec.xf);
                let mut segs: Vec<(ProfileSeg2, String)> = raw
                    .into_iter()
                    .map(|(s, role)| {
                        let sc = scale_profile_seg(s, pose.scale);
                        (if right_handed_p0_p1 { sc } else { sc.mirror_x_ccw() }, role)
                    })
                    .collect();
                if !right_handed_p0_p1 {
                    segs.reverse();
                }
                section_segs.push(segs);
            }
        } else {
            // General 3D frames along loft trajectory using Bishop minimal rotation
            let mut tangents = Vec::with_capacity(k);
            for i in 0..k {
                let t = if let Some(n) = self.sections[i].normal {
                    let nw = pose.apply_dir(n);
                    if norm3(nw) > 1e-15 {
                        unit3(nw)
                    } else {
                        [0.0, 0.0, 1.0]
                    }
                } else if i == 0 {
                    unit3(sub3(origins_w[1], origins_w[0]))
                } else if i + 1 == k {
                    unit3(sub3(origins_w[k - 1], origins_w[k - 2]))
                } else {
                    unit3(add3(
                        unit3(sub3(origins_w[i], origins_w[i - 1])),
                        unit3(sub3(origins_w[i + 1], origins_w[i])),
                    ))
                };
                tangents.push(t);
            }
            let up0 = self.sections[0].up.map(|u| unit3(pose.apply_dir(u)));
            let (mut u_cur, mut v_cur, _) = initial_bishop_frame(tangents[0], up0);
            for i in 0..k {
                if i > 0 {
                    if let Some(up_i) = self.sections[i].up {
                        let (un, vn, _) = initial_bishop_frame(tangents[i], Some(unit3(pose.apply_dir(up_i))));
                        u_cur = un;
                        v_cur = vn;
                    } else {
                        u_cur = unit3(minimal_rotate(tangents[i - 1], tangents[i], u_cur));
                        u_cur = unit3(sub3(u_cur, mul3(tangents[i], dot3(u_cur, tangents[i]))));
                        v_cur = unit3(cross3(tangents[i], u_cur));
                    }
                }
                frames.push(Pose3 { origin: origins_w[i], axes: [u_cur, v_cur, tangents[i]], scale: 1.0 });
                let raw = shape_to_ccw_segs(&self.sections[i].shape, &self.sections[i].xf);
                let mut segs: Vec<(ProfileSeg2, String)> = raw
                    .into_iter()
                    .map(|(s, role)| {
                        let sc = scale_profile_seg(s, pose.scale);
                        (if mirrored { sc.mirror_x_ccw() } else { sc }, role)
                    })
                    .collect();
                if mirrored {
                    segs.reverse();
                }
                section_segs.push(segs);
            }
        }

        Ok((frames, section_segs, us))
    }

    /// Matches segment chains across sections: 1-to-1 when counts match, else arc-length breakpoint union.
    fn match_section_patches(
        frames: &[Pose3],
        section_segs: &[Vec<(ProfileSeg2, String)>],
        us: &[f64],
    ) -> Vec<(Vec<LoftPatchStation>, String)> {
        let k = frames.len();
        let same_counts = section_segs.iter().all(|s| s.len() == section_segs[0].len());
        if same_counts && !section_segs[0].is_empty() {
            let m = section_segs[0].len();
            // Align each subsequent section's start edge shift to minimize vertex twist
            let mut aligned: Vec<Vec<(ProfileSeg2, String)>> = Vec::with_capacity(k);
            aligned.push(section_segs[0].clone());
            for si in 1..k {
                let prev = &aligned[si - 1];
                let cur = &section_segs[si];
                let mut best_shift = 0usize;
                let mut best_cost = f64::INFINITY;
                for shift in 0..m {
                    let cost: f64 = (0..m)
                        .map(|i| {
                            let pa = frames[si - 1].apply([prev[i].0.eval(0.0)[0], prev[i].0.eval(0.0)[1], 0.0]);
                            let j = (i + shift) % m;
                            let pb = frames[si].apply([cur[j].0.eval(0.0)[0], cur[j].0.eval(0.0)[1], 0.0]);
                            dot3(sub3(pa, pb), sub3(pa, pb))
                        })
                        .sum();
                    if cost < best_cost {
                        best_cost = cost;
                        best_shift = shift;
                    }
                }
                let mut rot = Vec::with_capacity(m);
                for i in 0..m {
                    rot.push(cur[(i + best_shift) % m].clone());
                }
                aligned.push(rot);
            }

            return (0..m)
                .map(|ei| {
                    let stations: Vec<LoftPatchStation> = (0..k)
                        .map(|si| LoftPatchStation { frame: frames[si], seg: aligned[si][ei].0, u: us[si] })
                        .collect();
                    (stations, aligned[0][ei].1.clone())
                })
                .collect();
        }

        // General mismatched-section correspondence: align start direction to section 0's start corner,
        // parameterize by normalized arc length, and split at the sorted union of all segment breakpoints.
        let centroid_of = |segs: &[(ProfileSeg2, String)]| -> V2 {
            let mut sum = [0.0, 0.0];
            let mut cnt = 0usize;
            for (s, _) in segs {
                for iv in 0..4 {
                    sum = add2(sum, s.eval((iv as f64) * 0.25));
                    cnt += 1;
                }
            }
            if cnt > 0 {
                mul2(sum, 1.0 / (cnt as f64))
            } else {
                [0.0, 0.0]
            }
        };

        let c0 = centroid_of(&section_segs[0]);
        let p0_0 = section_segs[0][0].0.eval(0.0);
        let d0 = {
            let v = sub2(p0_0, c0);
            let l = norm2(v);
            if l > 1e-30 {
                mul2(v, 1.0 / l)
            } else {
                [1.0, 0.0]
            }
        };

        // Re-anchor each section k at its segment/point best aligned with `d0`
        let mut anchored: Vec<Vec<(ProfileSeg2, String)>> = Vec::with_capacity(k);
        anchored.push(section_segs[0].clone());
        for cur in &section_segs[1..] {
            let ck = centroid_of(cur);
            if cur.len() == 1 && cur[0].0.is_periodic() {
                let s = cur[0].0;
                let best_f = (0..64)
                    .map(|j| (j as f64) / 64.0)
                    .max_by(|&a, &b| {
                        let da = sub2(s.eval(a), ck);
                        let db = sub2(s.eval(b), ck);
                        let la = norm2(da).max(1e-30);
                        let lb = norm2(db).max(1e-30);
                        dot2(mul2(da, 1.0 / la), d0).total_cmp(&dot2(mul2(db, 1.0 / lb), d0))
                    })
                    .unwrap_or(0.0);
                let shifted = match s {
                    ProfileSeg2::Arc { c, r, a0, sweep } => ProfileSeg2::Arc { c, r, a0: a0 + best_f * sweep, sweep },
                    ProfileSeg2::EllArc { c, a, b, phi, t0, t1 } => {
                        let dt = t1 - t0;
                        let nt0 = t0 + best_f * dt;
                        ProfileSeg2::EllArc { c, a, b, phi, t0: nt0, t1: nt0 + dt }
                    }
                    other => other,
                };
                anchored.push(vec![(shifted, cur[0].1.clone())]);
            } else {
                let m = cur.len();
                let best_i = (0..m)
                    .max_by(|&a, &b| {
                        let da = sub2(cur[a].0.eval(0.0), ck);
                        let db = sub2(cur[b].0.eval(0.0), ck);
                        let la = norm2(da).max(1e-30);
                        let lb = norm2(db).max(1e-30);
                        dot2(mul2(da, 1.0 / la), d0).total_cmp(&dot2(mul2(db, 1.0 / lb), d0))
                    })
                    .unwrap_or(0);
                let mut rot = Vec::with_capacity(m);
                for j in 0..m {
                    rot.push(cur[(j + best_i) % m].clone());
                }
                anchored.push(rot);
            }
        }

        // Compute normalized cumulative arc-length intervals per section
        let mut sec_intervals: Vec<Vec<(f64, f64, ProfileSeg2, String)>> = Vec::with_capacity(k);
        let mut raw_breaks: Vec<f64> = vec![0.0, 1.0];
        for segs in &anchored {
            let lens: Vec<f64> = segs.iter().map(|(s, _)| s.arc_length().max(1e-30)).collect();
            let tot_l: f64 = lens.iter().sum::<f64>().max(1e-30);
            let mut acc = 0.0;
            let mut ivs = Vec::with_capacity(segs.len());
            for (idx, ((s, r), l)) in segs.iter().zip(lens).enumerate() {
                let a = acc / tot_l;
                acc += l;
                let b = if idx + 1 == segs.len() { 1.0 } else { acc / tot_l };
                ivs.push((a, b, *s, r.clone()));
                raw_breaks.push(a);
                raw_breaks.push(b);
            }
            sec_intervals.push(ivs);
        }

        raw_breaks.sort_by(|a, b| a.total_cmp(b));
        let mut breaks: Vec<f64> = Vec::new();
        for &b in &raw_breaks {
            if breaks.last().is_none_or(|&prev| b - prev > 1e-8) {
                breaks.push(b);
            }
        }
        if let Some(last) = breaks.last_mut() {
            *last = 1.0;
        }

        let mut patches = Vec::with_capacity(breaks.len().saturating_sub(1));
        for w in breaks.windows(2) {
            let (va, vb) = (w[0], w[1]);
            if vb - va <= 1e-9 {
                continue;
            }
            let vm = 0.5 * (va + vb);
            let mut stations = Vec::with_capacity(k);
            let mut role_out = String::new();
            for si in 0..k {
                let (sa, sb, seg, role) = sec_intervals[si]
                    .iter()
                    .find(|(a, b, _, _)| vm >= *a - 1e-12 && vm <= *b + 1e-12)
                    .unwrap_or(&sec_intervals[si][0]);
                if si == 0 {
                    role_out = role.clone();
                }
                let span = (sb - sa).max(1e-30);
                let f0 = ((va - sa) / span).clamp(0.0, 1.0);
                let f1 = ((vb - sa) / span).clamp(0.0, 1.0);
                stations.push(LoftPatchStation { frame: frames[si], seg: seg.trim(f0, f1), u: us[si] });
            }
            patches.push((stations, role_out));
        }
        patches
    }

    pub fn local_bbox(&self) -> Aabb {
        let Ok((frames, segs, us)) = self.resolve_frames_and_segs(&Pose3::ID) else {
            return Aabb::EMPTY;
        };
        let patch_specs = Self::match_section_patches(&frames, &segs, &us);
        let mut bb = Aabb::EMPTY;
        for (stations, _) in patch_specs {
            let Ok(loft) = Loft3::new(stations, self.interp, false) else {
                continue;
            };
            for iu in 0..=16 {
                let u = (iu as f64) / 16.0;
                for iv in 0..=8 {
                    let v = (iv as f64) / 8.0;
                    bb.grow(loft.eval([u, v]));
                }
            }
        }
        let diag = bb.diagonal();
        if bb.is_empty() {
            bb
        } else {
            bb.pad(1e-3 * diag.max(1e-12))
        }
    }

    pub fn local_sdf(&self, p: V3) -> f64 {
        let Ok((frames, segs, us)) = self.resolve_frames_and_segs(&Pose3::ID) else {
            return f64::INFINITY;
        };
        let k = frames.len();
        let axial_spine = AxialSpline::new(
            us.clone(),
            match self.interp {
                LoftInterp::SmoothStepC2 if k == 2 => LoftInterp::Linear,
                LoftInterp::SmoothStepC2 => LoftInterp::CatmullRom,
                o => o,
            },
        );

        let eval_center = |u: f64| -> (V3, V3) {
            let (phi, dphi, _) = axial_spine.basis(u, false);
            let mut c = [0.0; 3];
            let mut dc = [0.0; 3];
            for j in 0..k {
                c = add3(c, mul3(frames[j].origin, phi[j]));
                dc = add3(dc, mul3(frames[j].origin, dphi[j]));
            }
            (c, dc)
        };

        // Find u solving (C(u) - p) . C'(u) = 0
        let mut best_u = 0.0;
        let mut best_d2 = f64::INFINITY;
        for iu in 0..=32 {
            let u = (iu as f64) / 32.0;
            let (c, _) = eval_center(u);
            let d2 = dot3(sub3(c, p), sub3(c, p));
            if d2 < best_d2 {
                best_d2 = d2;
                best_u = u;
            }
        }
        let mut u = best_u;
        for _ in 0..12 {
            let (c, dc) = eval_center(u);
            let spd = norm3(dc);
            if spd <= 1e-24 {
                break;
            }
            let r = sub3(c, p);
            let step = dot3(r, dc) / (spd * spd);
            let next = (u - step).clamp(0.0, 1.0);
            if (next - u).abs() <= 1e-13 {
                u = next;
                break;
            }
            u = next;
        }

        let (c_u, dc_u) = eval_center(u);
        let t_u = if norm3(dc_u) > 1e-24 { unit3(dc_u) } else { frames[0].axes[2] };
        let axial = dot3(sub3(p, c_u), t_u);

        // Interpolate closed cross-section polygon at `u` and evaluate exact 2D SDF
        let patch_specs = Self::match_section_patches(&frames, &segs, &us);
        let mut ring_3d = Vec::new();
        for (stations, _) in &patch_specs {
            if let Ok(loft) = Loft3::new(stations.clone(), self.interp, false) {
                for iv in 0..8 {
                    ring_3d.push(loft.eval([u, (iv as f64) / 8.0]));
                }
            }
        }
        if ring_3d.len() < 3 {
            return f64::INFINITY;
        }
        // Project into plane orthogonal to `t_u` at `c_u`
        let e0 = frames[0].axes[0];
        let e1 = unit3(cross3(t_u, e0));
        let e0 = unit3(cross3(e1, t_u));
        let rel = sub3(p, c_u);
        let q2 = [dot3(rel, e0), dot3(rel, e1)];
        let poly2: Vec<V2> = ring_3d
            .iter()
            .map(|&pt| {
                let d = sub3(pt, c_u);
                [dot3(d, e0), dot3(d, e1)]
            })
            .collect();
        let d_xs = poly2_sdf(q2, &poly2);

        let at_cap = (u <= 1e-9 && axial < 0.0) || (u >= 1.0 - 1e-9 && axial > 0.0);
        if !at_cap {
            d_xs
        } else if d_xs > 0.0 {
            d_xs.hypot(axial.abs())
        } else {
            d_xs.max(axial.abs())
        }
    }

    pub fn key(&self, h: &mut Hasher64) {
        h.u64(self.sections.len() as u64);
        h.u64(self.axis.map_or(99, |a| a.index() as u64));
        h.u64(self.interp as u64);
        for s in &self.sections {
            s.shape.hash(h);
            h.f64(s.xf.m[0][0])
                .f64(s.xf.m[0][1])
                .f64(s.xf.m[1][0])
                .f64(s.xf.m[1][1])
                .f64(s.xf.t[0])
                .f64(s.xf.t[1])
                .f64(s.origin[0])
                .f64(s.origin[1])
                .f64(s.origin[2]);
        }
    }

    /// Watertight surface discretization bounded by chord deviation `delta`, transformed into `pose`.
    pub fn discretize(&self, pose: &Pose3, delta: f64) -> GeomResult<DiscretizedSolid> {
        let (frames, segs, us) = self.resolve_frames_and_segs(pose)?;
        let patch_specs = Self::match_section_patches(&frames, &segs, &us);
        if patch_specs.is_empty() {
            return Err(GeomError("Loft produced no boundary patches".into()));
        }

        let delta_eff = delta.max(1e-13);
        let mut lofts: Vec<(Loft3, String)> = Vec::with_capacity(patch_specs.len());
        for (stations, role) in patch_specs {
            lofts.push((Loft3::new(stations, self.interp, false)?, role));
        }

        // Choose chord-bounded circumferential sample count per patch
        let patch_vs: Vec<Vec<f64>> = lofts
            .iter()
            .map(|(loft, _)| {
                let mut vs = vec![0.0, 1.0];
                for st in &loft.stations {
                    for v in st.seg.discretize_params(delta_eff) {
                        vs.push(v);
                    }
                }
                vs.sort_by(|a, b| a.total_cmp(b));
                let mut clean = Vec::new();
                for v in vs {
                    if clean.last().is_none_or(|&prev| v - prev > 1e-8) {
                        clean.push(v);
                    }
                }
                if let Some(l) = clean.last_mut() {
                    *l = 1.0;
                }
                clean
            })
            .collect();

        // Choose chord-bounded axial sample parameters shared across ALL patches so corners conform 100%
        let mut axial_us: Vec<f64> = Vec::new();
        for i in 0..us.len() - 1 {
            let n_sub = if self.interp == LoftInterp::Linear { 1 } else { 4 };
            for s in 0..n_sub {
                axial_us.push(us[i] + (us[i + 1] - us[i]) * (s as f64) / (n_sub as f64));
            }
        }
        axial_us.push(1.0);
        let mut i = 0usize;
        while i + 1 < axial_us.len() && axial_us.len() < 1024 {
            let (ua, ub) = (axial_us[i], axial_us[i + 1]);
            let um = 0.5 * (ua + ub);
            let mut max_dev = 0.0_f64;
            for (loft, vs) in lofts.iter().zip(&patch_vs) {
                for &v in &[0.0, 0.5, 1.0] {
                    let pa = loft.0.eval([ua, v]);
                    let pb = loft.0.eval([ub, v]);
                    let pm = loft.0.eval([um, v]);
                    let d = sub3(pb, pa);
                    let l = norm3(d);
                    let dev = if l > 1e-30 {
                        let rel = sub3(pm, pa);
                        norm3(sub3(rel, mul3(d, dot3(rel, d) / (l * l))))
                    } else {
                        norm3(sub3(pm, pa))
                    };
                    max_dev = max_dev.max(dev);
                }
                let _ = vs;
            }
            if max_dev > delta_eff {
                axial_us.insert(i + 1, um);
            } else {
                i += 1;
            }
        }

        // Build shared perimeter vertex rings across all axial slices
        let m_u = axial_us.len() - 1;
        let mut perim_counts: Vec<usize> = Vec::with_capacity(lofts.len());
        let mut n_ring = 0usize;
        for vs in &patch_vs {
            let c = vs.len() - 1;
            perim_counts.push(c);
            n_ring += c;
        }
        let mut verts: Vec<V3> = Vec::new();
        let mut rings: Vec<Vec<u32>> = Vec::with_capacity(m_u + 1);
        for &u in &axial_us {
            let mut ring = Vec::with_capacity(n_ring);
            for (loft, vs) in lofts.iter().zip(&patch_vs) {
                for &v in &vs[..vs.len() - 1] {
                    let vid = verts.len() as u32;
                    verts.push(loft.0.eval([u, v]));
                    ring.push(vid);
                }
            }
            rings.push(ring);
        }

        let mut patches: Vec<DiscretizedPatch> = Vec::new();
        let mut off = 0usize;
        for (pi, (loft, role)) in lofts.into_iter().enumerate() {
            let count = perim_counts[pi];
            let mut tris = Vec::with_capacity(2 * m_u * count);
            for iu in 0..m_u {
                for k in 0..count {
                    let j0 = (off + k) % n_ring;
                    let j1 = (j0 + 1) % n_ring;
                    let (a0, a1, b0, b1) = (rings[iu][j0], rings[iu][j1], rings[iu + 1][j0], rings[iu + 1][j1]);
                    tris.push([a0, a1, b1]);
                    tris.push([a0, b1, b0]);
                }
            }
            patches.push(DiscretizedPatch { surface: Arc::new(loft), role: format!("side:{role}"), tris });
            off += count;
        }

        // Start & end cap polygons projected in each end frame
        let emit_cap = |ring: &[u32], frame: &Pose3, outward_sign: f64| -> (Arc<dyn Surface3>, Vec<[u32; 3]>) {
            let poly2: Vec<V2> = ring
                .iter()
                .map(|&vi| {
                    let q = frame.inv_apply(verts[vi as usize]);
                    [q[0], q[1]]
                })
                .collect();
            let tris2 = ear_clip_2d_exact(&poly2);
            let mut tris = Vec::with_capacity(tris2.len());
            for [i0, i1, i2] in tris2 {
                if outward_sign < 0.0 {
                    tris.push([ring[i0], ring[i2], ring[i1]]);
                } else {
                    tris.push([ring[i0], ring[i1], ring[i2]]);
                }
            }
            let plane: Arc<dyn Surface3> = Arc::new(Plane3::new(frame.origin, mul3(frame.axes[2], outward_sign)));
            (plane, tris)
        };

        let (s_surf, s_tris) = emit_cap(&rings[0], &frames[0], -1.0);
        patches.push(DiscretizedPatch { surface: s_surf, role: "start".into(), tris: s_tris });

        let (e_surf, e_tris) = emit_cap(&rings[m_u], &frames[frames.len() - 1], 1.0);
        patches.push(DiscretizedPatch { surface: e_surf, role: "end".into(), tris: e_tris });

        Ok(DiscretizedSolid { verts, patches })
    }
}

fn poly2_sdf(p: V2, poly: &[V2]) -> f64 {
    let n = poly.len();
    let mut min_d2 = f64::INFINITY;
    let mut inside = false;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let ab = sub2(b, a);
        let l2 = dot2(ab, ab);
        let t = if l2 > 0.0 { (dot2(sub2(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let q = add2(a, mul2(ab, t));
        min_d2 = min_d2.min(dot2(sub2(p, q), sub2(p, q)));
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
    }
    if inside {
        -min_d2.sqrt()
    } else {
        min_d2.sqrt()
    }
}

// ============================================================================
// 7. Cold Post-Construction AD Support (`DualSweep3`, `DualLoft3`, Collectors)
// ============================================================================

#[inline]
fn dual_add3(a: [Dual; 3], b: [Dual; 3]) -> [Dual; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
fn dual_sub3(a: [Dual; 3], b: [Dual; 3]) -> [Dual; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dual_mul3(a: [Dual; 3], s: Dual) -> [Dual; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
fn dual_vec2_sub(a: [Dual; 2], b: [Dual; 2]) -> [Dual; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn dual_vec2_norm(a: [Dual; 2]) -> Dual {
    a[0].hypot(a[1])
}

/// Dual minimal-rotation parallel transport of `x` from unit tangent `a` to unit tangent `b`.
pub fn dual_minimal_rotate(a: [Dual; 3], b: [Dual; 3], x: [Dual; 3]) -> [Dual; 3] {
    let c = dual_dot3(a, b);
    if c.val > 1.0 - 1e-15 {
        return x;
    }
    if c.val < -1.0 + 1e-12 {
        let ref_v = if a[0].val.abs() < 0.9 {
            [Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)]
        } else {
            [Dual::constant(0.0), Dual::constant(1.0), Dual::constant(0.0)]
        };
        let k = dual_unit3(dual_cross3(a, ref_v));
        let k2 = Dual::constant(2.0) * dual_dot3(k, x);
        return dual_sub3(dual_mul3(k, k2), x);
    }
    let v = dual_cross3(a, b);
    let vx = dual_cross3(v, x);
    let corr = dual_dot3(v, x) / (Dual::constant(1.0) + c);
    dual_add3(dual_add3(dual_mul3(x, c), vx), dual_mul3(v, corr))
}

/// Dual right-handed initial Bishop frame `(u0, v0, t0)` from unit tangent `t0` and optional `up`.
pub fn dual_initial_bishop_frame(t0: [Dual; 3], up_opt: Option<[Dual; 3]>) -> ([Dual; 3], [Dual; 3], [Dual; 3]) {
    let t = dual_unit3(t0);
    let cands: [[Dual; 3]; 4] = [
        up_opt.unwrap_or([Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)]),
        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
        [Dual::constant(0.0), Dual::constant(1.0), Dual::constant(0.0)],
        [Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)],
    ];
    let mut v0 = [Dual::constant(0.0), Dual::constant(1.0), Dual::constant(0.0)];
    for cand in cands {
        let len_c = dual_norm3(cand);
        if len_c.val <= 1e-15 {
            continue;
        }
        let c_unit = dual_mul3(cand, Dual::constant(1.0) / len_c);
        let proj = dual_sub3(c_unit, dual_mul3(t, dual_dot3(c_unit, t)));
        let np = dual_norm3(proj);
        if np.val > 1e-6 {
            v0 = dual_mul3(proj, Dual::constant(1.0) / np);
            break;
        }
    }
    let u0 = dual_unit3(dual_cross3(v0, t));
    let v0_ortho = dual_unit3(dual_cross3(t, u0));
    (u0, v0_ortho, t)
}

/// Dual 3D spine segment aligned 1-to-1 with [`SpineSeg3`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DualSpineSeg3 {
    Line { p0: [Dual; 3], p1: [Dual; 3] },
    Arc { center: [Dual; 3], u0: [Dual; 3], axis: [Dual; 3], r: Dual, sweep: Dual },
    QuadBezier { p0: [Dual; 3], p1: [Dual; 3], p2: [Dual; 3] },
    CubicBezier { p0: [Dual; 3], p1: [Dual; 3], p2: [Dual; 3], p3: [Dual; 3] },
}

impl DualSpineSeg3 {
    pub fn arc_from_points(center: [Dual; 3], start: [Dual; 3], axis: [Dual; 3], sweep_rad: Dual) -> Option<Self> {
        let ax_len = dual_norm3(axis);
        if !ax_len.is_finite() || ax_len.val <= 1e-15 {
            return None;
        }
        let axis_u = dual_mul3(axis, Dual::constant(1.0) / ax_len);
        let rel = dual_sub3(start, center);
        let proj = dual_sub3(rel, dual_mul3(axis_u, dual_dot3(rel, axis_u)));
        let r = dual_norm3(proj);
        if !r.is_finite() || r.val <= 1e-15 || !sweep_rad.is_finite() || sweep_rad.val.abs() <= 1e-12 {
            return None;
        }
        Some(Self::Arc { center, u0: dual_mul3(proj, Dual::constant(1.0) / r), axis: axis_u, r, sweep: sweep_rad })
    }

    pub fn primal(&self) -> SpineSeg3 {
        let v3 = |a: [Dual; 3]| [a[0].val, a[1].val, a[2].val];
        match *self {
            Self::Line { p0, p1 } => SpineSeg3::Line { p0: v3(p0), p1: v3(p1) },
            Self::Arc { center, u0, axis, r, sweep } => {
                SpineSeg3::Arc { center: v3(center), u0: v3(u0), axis: v3(axis), r: r.val, sweep: sweep.val }
            }
            Self::QuadBezier { p0, p1, p2 } => SpineSeg3::QuadBezier { p0: v3(p0), p1: v3(p1), p2: v3(p2) },
            Self::CubicBezier { p0, p1, p2, p3 } => {
                SpineSeg3::CubicBezier { p0: v3(p0), p1: v3(p1), p2: v3(p2), p3: v3(p3) }
            }
        }
    }

    pub fn eval_dual(&self, t: Dual) -> [Dual; 3] {
        match *self {
            Self::Line { p0, p1 } => dual_add3(p0, dual_mul3(dual_sub3(p1, p0), t)),
            Self::Arc { center, u0, axis, r, sweep } => {
                let v0 = dual_cross3(axis, u0);
                let (s, c) = (t * sweep).sin_cos();
                dual_add3(center, dual_mul3(dual_add3(dual_mul3(u0, c), dual_mul3(v0, s)), r))
            }
            Self::QuadBezier { p0, p1, p2 } => {
                let u = Dual::constant(1.0) - t;
                dual_add3(
                    dual_add3(dual_mul3(p0, u * u), dual_mul3(p1, Dual::constant(2.0) * u * t)),
                    dual_mul3(p2, t * t),
                )
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let u = Dual::constant(1.0) - t;
                let (u2, t2) = (u * u, t * t);
                let three = Dual::constant(3.0);
                dual_add3(
                    dual_add3(dual_mul3(p0, u2 * u), dual_mul3(p1, three * u2 * t)),
                    dual_add3(dual_mul3(p2, three * u * t2), dual_mul3(p3, t2 * t)),
                )
            }
        }
    }

    pub fn deriv_dual(&self, t: Dual) -> [Dual; 3] {
        match *self {
            Self::Line { p0, p1 } => dual_sub3(p1, p0),
            Self::Arc { u0, axis, r, sweep, .. } => {
                let v0 = dual_cross3(axis, u0);
                let (s, c) = (t * sweep).sin_cos();
                dual_mul3(dual_add3(dual_mul3(u0, -s), dual_mul3(v0, c)), r * sweep)
            }
            Self::QuadBezier { p0, p1, p2 } => {
                let u = Dual::constant(1.0) - t;
                let two = Dual::constant(2.0);
                dual_add3(dual_mul3(dual_sub3(p1, p0), two * u), dual_mul3(dual_sub3(p2, p1), two * t))
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let u = Dual::constant(1.0) - t;
                let three = Dual::constant(3.0);
                let six = Dual::constant(6.0);
                let (a0, a1, a2) = (three * u * u, six * u * t, three * t * t);
                dual_add3(
                    dual_add3(dual_mul3(dual_sub3(p1, p0), a0), dual_mul3(dual_sub3(p2, p1), a1)),
                    dual_mul3(dual_sub3(p3, p2), a2),
                )
            }
        }
    }

    pub fn dderiv_dual(&self, t: Dual) -> [Dual; 3] {
        match *self {
            Self::Line { .. } => [Dual::constant(0.0); 3],
            Self::Arc { u0, axis, r, sweep, .. } => {
                let v0 = dual_cross3(axis, u0);
                let (s, c) = (t * sweep).sin_cos();
                dual_mul3(dual_add3(dual_mul3(u0, -c), dual_mul3(v0, -s)), r * sweep * sweep)
            }
            Self::QuadBezier { p0, p1, p2 } => {
                dual_mul3(dual_sub3(dual_sub3(p2, p1), dual_sub3(p1, p0)), Dual::constant(2.0))
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let u = Dual::constant(1.0) - t;
                let six = Dual::constant(6.0);
                let a0 = dual_sub3(dual_sub3(p2, p1), dual_sub3(p1, p0));
                let a1 = dual_sub3(dual_sub3(p3, p2), dual_sub3(p2, p1));
                dual_add3(dual_mul3(a0, six * u), dual_mul3(a1, six * t))
            }
        }
    }

    pub fn tangent_dual(&self, t: Dual) -> [Dual; 3] {
        let d = self.deriv_dual(t);
        let n = dual_norm3(d);
        if n.val > 1e-24 {
            return dual_mul3(d, Dual::constant(1.0) / n);
        }
        match *self {
            Self::QuadBezier { p0, p2, .. } => {
                let dd = self.dderiv_dual(t);
                let sgn = Dual::constant(if t.val > 0.5 { -1.0 } else { 1.0 });
                let nd = dual_norm3(dd);
                if nd.val > 1e-24 {
                    dual_mul3(dd, sgn / nd)
                } else {
                    dual_unit3(dual_sub3(p2, p0))
                }
            }
            Self::CubicBezier { p0, p1, p2, p3 } => {
                let dd = self.dderiv_dual(t);
                let sgn = Dual::constant(if t.val > 0.5 { -1.0 } else { 1.0 });
                let nd = dual_norm3(dd);
                if nd.val > 1e-24 {
                    return dual_mul3(dd, sgn / nd);
                }
                let three = Dual::constant(3.0);
                let d3 = dual_add3(dual_sub3(p3, dual_mul3(p2, three)), dual_sub3(dual_mul3(p1, three), p0));
                let n3 = dual_norm3(d3);
                if n3.val > 1e-24 {
                    dual_mul3(d3, Dual::constant(1.0) / n3)
                } else {
                    dual_unit3(dual_sub3(p3, p0))
                }
            }
            _ => [Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)],
        }
    }

    pub fn arc_length_dual(&self, t0: Dual, t1: Dual) -> Dual {
        if (t1.val - t0.val).abs() <= 0.0 && (t1.deriv - t0.deriv).abs() <= 0.0 {
            return Dual::constant(0.0);
        }
        match *self {
            Self::Line { p0, p1 } => dual_norm3(dual_sub3(p1, p0)) * (t1 - t0),
            Self::Arc { r, sweep, .. } => r * Dual::constant(sweep.val.signum()) * sweep * (t1 - t0),
            Self::QuadBezier { .. } | Self::CubicBezier { .. } => {
                let half = Dual::constant(0.5) * (t1 - t0);
                let mid = Dual::constant(0.5) * (t0 + t1);
                let mut sum = Dual::constant(0.0);
                for (node, w) in GL16 {
                    let pt = mid + half * Dual::constant(node);
                    sum = sum + Dual::constant(w) * dual_norm3(self.deriv_dual(pt));
                }
                sum * half
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct DualBishopFrame {
    c: [Dual; 3],
    u: [Dual; 3],
    v: [Dual; 3],
    t: [Dual; 3],
}

#[derive(Clone, Debug)]
enum DualSegEvaluator {
    Line {
        p0: [Dual; 3],
        p1: [Dual; 3],
        u0: [Dual; 3],
        v0: [Dual; 3],
        t: [Dual; 3],
        len: Dual,
    },
    Arc {
        center: [Dual; 3],
        r_vec: [Dual; 3],
        v_arc: [Dual; 3],
        axis: [Dual; 3],
        r: Dual,
        sweep: Dual,
        u0: [Dual; 3],
        len: Dual,
    },
    Bezier {
        seg: DualSpineSeg3,
        s_lut: Vec<Dual>,
        rmf_t: Vec<[Dual; 3]>,
        rmf_u: Vec<[Dual; 3]>,
        len: Dual,
    },
}

impl DualSegEvaluator {
    fn build(seg: DualSpineSeg3, u_start: [Dual; 3], v_start: [Dual; 3]) -> Self {
        match seg {
            DualSpineSeg3::Line { p0, p1 } => {
                let d = dual_sub3(p1, p0);
                let len = dual_norm3(d);
                let t = dual_unit3(d);
                let u0 = dual_unit3(dual_sub3(u_start, dual_mul3(t, dual_dot3(u_start, t))));
                let v0 = dual_unit3(dual_cross3(t, u0));
                Self::Line { p0, p1, u0, v0, t, len }
            }
            DualSpineSeg3::Arc { center, u0: r_vec, axis, r, sweep } => {
                let t0 = seg.tangent_dual(Dual::constant(0.0));
                let u0 = dual_unit3(dual_sub3(u_start, dual_mul3(t0, dual_dot3(u_start, t0))));
                let v_arc = dual_cross3(axis, r_vec);
                let len = r * sweep.abs();
                Self::Arc { center, r_vec, v_arc, axis, r, sweep, u0, len }
            }
            DualSpineSeg3::QuadBezier { .. } | DualSpineSeg3::CubicBezier { .. } => {
                const N_ARC: usize = 128;
                const N_RMF: usize = 256;
                let mut s_lut = Vec::with_capacity(N_ARC + 1);
                s_lut.push(Dual::constant(0.0));
                let mut acc = Dual::constant(0.0);
                for k in 0..N_ARC {
                    let t0 = Dual::constant((k as f64) / (N_ARC as f64));
                    let t1 = Dual::constant(((k + 1) as f64) / (N_ARC as f64));
                    acc = acc + seg.arc_length_dual(t0, t1);
                    s_lut.push(acc);
                }
                let len = if acc.val > 1e-30 { acc } else { Dual::constant(1e-30) };

                let mut rmf_t = Vec::with_capacity(N_RMF + 1);
                let mut rmf_u = Vec::with_capacity(N_RMF + 1);
                let t0 = seg.tangent_dual(Dual::constant(0.0));
                let mut r_cur = dual_unit3(dual_sub3(u_start, dual_mul3(t0, dual_dot3(u_start, t0))));
                if dual_norm3(r_cur).val <= 0.5 {
                    let (uf, _, _) = dual_initial_bishop_frame(t0, Some(v_start));
                    r_cur = uf;
                }
                let t_prime = |tp: f64| -> [Dual; 3] {
                    let d1 = seg.deriv_dual(Dual::constant(tp));
                    let d2 = seg.dderiv_dual(Dual::constant(tp));
                    let spd = dual_norm3(d1);
                    if spd.val <= 1e-24 {
                        return [Dual::constant(0.0); 3];
                    }
                    let tv = dual_mul3(d1, Dual::constant(1.0) / spd);
                    dual_mul3(dual_sub3(d2, dual_mul3(tv, dual_dot3(d2, tv))), Dual::constant(1.0) / spd)
                };
                let rhs = |tp: f64, uv: [Dual; 3]| -> [Dual; 3] {
                    let tv = seg.tangent_dual(Dual::constant(tp));
                    let dt = t_prime(tp);
                    dual_mul3(tv, -dual_dot3(uv, dt))
                };
                rmf_t.push(t0);
                rmf_u.push(r_cur);
                let dt_step = 1.0 / (N_RMF as f64);
                let half_dt = Dual::constant(0.5 * dt_step);
                let full_dt = Dual::constant(dt_step);
                let rk_scale = Dual::constant(dt_step / 6.0);
                let two = Dual::constant(2.0);
                for k in 0..N_RMF {
                    let tk = (k as f64) * dt_step;
                    let k1 = rhs(tk, r_cur);
                    let k2 = rhs(tk + 0.5 * dt_step, dual_add3(r_cur, dual_mul3(k1, half_dt)));
                    let k3 = rhs(tk + 0.5 * dt_step, dual_add3(r_cur, dual_mul3(k2, half_dt)));
                    let k4 = rhs(tk + dt_step, dual_add3(r_cur, dual_mul3(k3, full_dt)));
                    let incr = dual_mul3(dual_add3(dual_add3(k1, k4), dual_mul3(dual_add3(k2, k3), two)), rk_scale);
                    let t_next = seg.tangent_dual(Dual::constant(tk + dt_step));
                    let mut r_next = dual_add3(r_cur, incr);
                    r_next = dual_unit3(dual_sub3(r_next, dual_mul3(t_next, dual_dot3(r_next, t_next))));
                    if dual_norm3(r_next).val <= 0.5 {
                        r_next = dual_minimal_rotate(seg.tangent_dual(Dual::constant(tk)), t_next, r_cur);
                    }
                    rmf_t.push(t_next);
                    rmf_u.push(r_next);
                    r_cur = r_next;
                }
                Self::Bezier { seg, s_lut, rmf_t, rmf_u, len }
            }
        }
    }

    fn length(&self) -> Dual {
        match *self {
            Self::Line { len, .. } | Self::Arc { len, .. } | Self::Bezier { len, .. } => len,
        }
    }

    fn invert_arc_s_dual(&self, s_local: Dual) -> Dual {
        let Self::Bezier { ref seg, ref s_lut, len, .. } = *self else {
            return Dual::constant(0.0);
        };
        let target_val = s_local.val.clamp(0.0, len.val);
        if target_val <= 0.0 {
            return Dual { val: 0.0, deriv: 0.0 };
        }
        if target_val >= len.val {
            // At t = 1: ds/dtheta = d(len)/dtheta, so (s_local.deriv - len.deriv) gives exact boundary dt/dtheta
            let spd1 = norm3(seg.primal().deriv(1.0)).max(1e-24);
            return Dual { val: 1.0, deriv: (s_local.deriv - len.deriv) / spd1 };
        }
        let n = s_lut.len() - 1;
        let idx = match s_lut.binary_search_by(|v| v.val.total_cmp(&target_val)) {
            Ok(i) => i.min(n - 1),
            Err(i) => i.saturating_sub(1).min(n - 1),
        };
        let s0_d = s_lut[idx];
        let t0 = (idx as f64) / (n as f64);
        let t1 = ((idx + 1) as f64) / (n as f64);
        let s1 = s_lut[idx + 1].val;
        let frac = if s1 > s0_d.val { (target_val - s0_d.val) / (s1 - s0_d.val) } else { 0.0 };
        let mut t = t0 + frac * (t1 - t0);
        let seg_p = seg.primal();
        for _ in 0..5 {
            let s_cur = s0_d.val + seg_p.arc_length(t0, t);
            let err = s_cur - target_val;
            if err.abs() <= 1e-15 * len.val {
                break;
            }
            let spd = norm3(seg_p.deriv(t));
            if spd <= 1e-24 {
                break;
            }
            t = (t - err / spd).clamp(t0, t1);
        }
        let s_at_t = s0_d + seg.arc_length_dual(Dual::constant(t0), Dual::constant(t));
        let spd0 = dual_norm3(seg.deriv_dual(Dual::constant(t))).val.max(1e-24);
        Dual { val: t, deriv: (s_local.deriv - s_at_t.deriv) / spd0 }
    }

    fn eval_at_local_s(&self, s_local: Dual, _total_len: Dual) -> DualBishopFrame {
        match *self {
            Self::Line { p0, p1, u0, v0, t, len } => {
                let tau = if len.val > 0.0 {
                    Dual { val: (s_local.val / len.val).clamp(0.0, 1.0), deriv: (s_local / len).deriv }
                } else {
                    Dual::constant(0.0)
                };
                DualBishopFrame { c: dual_add3(p0, dual_mul3(dual_sub3(p1, p0), tau)), u: u0, v: v0, t }
            }
            Self::Arc { center, r_vec, v_arc, axis, r, sweep, u0, len } => {
                let tau = if len.val > 0.0 {
                    Dual { val: (s_local.val / len.val).clamp(0.0, 1.0), deriv: (s_local / len).deriv }
                } else {
                    Dual::constant(0.0)
                };
                let ang = tau * sweep;
                let (s, c) = ang.sin_cos();
                let pos = dual_add3(center, dual_mul3(dual_add3(dual_mul3(r_vec, c), dual_mul3(v_arc, s)), r));
                let omc = Dual::constant(1.0) - c;
                let rot_dir = |v: [Dual; 3]| -> [Dual; 3] {
                    let kxv = dual_cross3(axis, v);
                    let kdv = dual_dot3(axis, v) * omc;
                    dual_add3(dual_add3(dual_mul3(v, c), dual_mul3(kxv, s)), dual_mul3(axis, kdv))
                };
                let t0 = dual_unit3(dual_mul3(v_arc, sweep));
                let t_cur = dual_unit3(rot_dir(t0));
                let u_cur = dual_unit3(rot_dir(u0));
                let v_cur = dual_unit3(dual_cross3(t_cur, u_cur));
                DualBishopFrame { c: pos, u: u_cur, v: v_cur, t: t_cur }
            }
            Self::Bezier { ref seg, ref rmf_t, ref rmf_u, .. } => {
                let t_param = self.invert_arc_s_dual(s_local);
                let c_pos = seg.eval_dual(t_param);
                let t_cur = seg.tangent_dual(t_param);
                let n = rmf_u.len() - 1;
                let f = t_param * Dual::constant(n as f64);
                let k = (f.val.floor() as usize).min(n - 1);
                let tau = Dual { val: (f.val - (k as f64)).clamp(0.0, 1.0), deriv: f.deriv };
                let w = tau
                    * tau
                    * tau
                    * (Dual::constant(10.0) + tau * (Dual::constant(-15.0) + Dual::constant(6.0) * tau));
                let ua = dual_minimal_rotate(rmf_t[k], t_cur, rmf_u[k]);
                let ub = dual_minimal_rotate(rmf_t[k + 1], t_cur, rmf_u[k + 1]);
                let mut u_cur = dual_add3(dual_mul3(ua, Dual::constant(1.0) - w), dual_mul3(ub, w));
                u_cur = dual_unit3(dual_sub3(u_cur, dual_mul3(t_cur, dual_dot3(u_cur, t_cur))));
                let v_cur = dual_unit3(dual_cross3(t_cur, u_cur));
                DualBishopFrame { c: c_pos, u: u_cur, v: v_cur, t: t_cur }
            }
        }
    }
}

#[derive(Clone, Debug)]
struct DualBishopSpine {
    segs: Vec<DualSegEvaluator>,
    cum_s: Vec<Dual>,
    total_len: Dual,
    start_frame: DualBishopFrame,
    end_frame: DualBishopFrame,
}

impl DualBishopSpine {
    fn from_segs(segs_in: &[DualSpineSeg3], up: Option<[Dual; 3]>) -> Option<Self> {
        if segs_in.is_empty() {
            return None;
        }
        let t0 = segs_in[0].tangent_dual(Dual::constant(0.0));
        let (mut u_cur, mut v_cur, mut t_prev) = dual_initial_bishop_frame(t0, up);
        let mut segs = Vec::with_capacity(segs_in.len());
        let mut cum_s = Vec::with_capacity(segs_in.len() + 1);
        cum_s.push(Dual::constant(0.0));
        let mut acc = Dual::constant(0.0);
        for (i, s) in segs_in.iter().enumerate() {
            if i > 0 {
                let ts = s.tangent_dual(Dual::constant(0.0));
                u_cur = dual_unit3(dual_minimal_rotate(t_prev, ts, u_cur));
                u_cur = dual_unit3(dual_sub3(u_cur, dual_mul3(ts, dual_dot3(u_cur, ts))));
                v_cur = dual_unit3(dual_cross3(ts, u_cur));
            }
            let ev = DualSegEvaluator::build(*s, u_cur, v_cur);
            let len = ev.length();
            if !len.is_finite() || len.val <= 1e-15 {
                return None;
            }
            let end_f = ev.eval_at_local_s(len, Dual::constant(1.0));
            u_cur = end_f.u;
            v_cur = end_f.v;
            t_prev = end_f.t;
            acc = acc + len;
            cum_s.push(acc);
            segs.push(ev);
        }
        let total_len = acc;
        let start_frame = segs[0].eval_at_local_s(Dual::constant(0.0), total_len);
        let end_frame = segs.last()?.eval_at_local_s(segs.last()?.length(), total_len);
        Some(Self { segs, cum_s, total_len, start_frame, end_frame })
    }

    fn eval(&self, u: Dual) -> DualBishopFrame {
        if u.val <= 0.0 && u.deriv == 0.0 {
            return self.start_frame;
        }
        if u.val >= 1.0 && u.deriv == 0.0 {
            return self.end_frame;
        }
        let uc = Dual { val: u.val.clamp(0.0, 1.0), deriv: u.deriv };
        let s = uc * self.total_len;
        let idx = match self.cum_s.binary_search_by(|v| v.val.total_cmp(&s.val)) {
            Ok(i) => i.min(self.segs.len() - 1),
            Err(i) => i.saturating_sub(1).min(self.segs.len() - 1),
        };
        let s_loc = s - self.cum_s[idx];
        let seg_len = self.segs[idx].length().val;
        let s_loc_c = Dual { val: s_loc.val.clamp(0.0, seg_len), deriv: s_loc.deriv };
        self.segs[idx].eval_at_local_s(s_loc_c, self.total_len)
    }

    fn eval_extended(&self, u: Dual) -> DualBishopFrame {
        if u.val < 0.0 {
            let mut f = self.start_frame;
            f.c = dual_add3(f.c, dual_mul3(f.t, u * self.total_len));
            f
        } else if u.val > 1.0 {
            let mut f = self.end_frame;
            f.c = dual_add3(f.c, dual_mul3(f.t, (u - Dual::constant(1.0)) * self.total_len));
            f
        } else {
            self.eval(u)
        }
    }
}

/// Dual 2D cross-section curve segment over `v in [0, 1]` aligned with [`ProfileSeg2`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DualProfileSeg2 {
    Line { p0: [Dual; 2], p1: [Dual; 2] },
    Arc { c: [Dual; 2], r: Dual, a0: Dual, sweep: Dual },
    EllArc { c: [Dual; 2], a: Dual, b: Dual, phi: Dual, t0: Dual, t1: Dual },
    QuadBezier { p: [[Dual; 2]; 3] },
    CubicBezier { p: [[Dual; 2]; 4] },
}

impl DualProfileSeg2 {
    pub fn primal(&self) -> ProfileSeg2 {
        let p2 = |a: [Dual; 2]| [a[0].val, a[1].val];
        match *self {
            Self::Line { p0, p1 } => ProfileSeg2::Line { p0: p2(p0), p1: p2(p1) },
            Self::Arc { c, r, a0, sweep } => ProfileSeg2::Arc { c: p2(c), r: r.val, a0: a0.val, sweep: sweep.val },
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                ProfileSeg2::EllArc { c: p2(c), a: a.val, b: b.val, phi: phi.val, t0: t0.val, t1: t1.val }
            }
            Self::QuadBezier { p } => ProfileSeg2::QuadBezier { p: p.map(p2) },
            Self::CubicBezier { p } => ProfileSeg2::CubicBezier { p: p.map(p2) },
        }
    }

    pub fn is_line(&self) -> bool {
        matches!(self, Self::Line { .. })
    }

    pub fn is_periodic(&self) -> bool {
        match *self {
            Self::Arc { sweep, .. } => sweep.val.abs() >= TAU - 1e-12,
            Self::EllArc { t0, t1, .. } => (t1.val - t0.val).abs() >= TAU - 1e-12,
            _ => false,
        }
    }

    pub fn eval_dual(&self, v: Dual) -> [Dual; 2] {
        match *self {
            Self::Line { p0, p1 } => [p0[0] + (p1[0] - p0[0]) * v, p0[1] + (p1[1] - p0[1]) * v],
            Self::Arc { c, r, a0, sweep } => {
                let (s, cs) = (a0 + v * sweep).sin_cos();
                [c[0] + r * cs, c[1] + r * s]
            }
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                let th = t0 + v * (t1 - t0);
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (a * ct, b * st);
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            Self::QuadBezier { p } => {
                let u = Dual::constant(1.0) - v;
                let (a, b, c) = (u * u, Dual::constant(2.0) * u * v, v * v);
                [a * p[0][0] + b * p[1][0] + c * p[2][0], a * p[0][1] + b * p[1][1] + c * p[2][1]]
            }
            Self::CubicBezier { p } => {
                let u = Dual::constant(1.0) - v;
                let (u2, v2) = (u * u, v * v);
                let three = Dual::constant(3.0);
                let (b0, b1, b2, b3) = (u2 * u, three * u2 * v, three * u * v2, v2 * v);
                [
                    b0 * p[0][0] + b1 * p[1][0] + b2 * p[2][0] + b3 * p[3][0],
                    b0 * p[0][1] + b1 * p[1][1] + b2 * p[2][1] + b3 * p[3][1],
                ]
            }
        }
    }

    pub fn deriv_dual(&self, v: Dual) -> [Dual; 2] {
        match *self {
            Self::Line { p0, p1 } => dual_vec2_sub(p1, p0),
            Self::Arc { r, sweep, a0, .. } => {
                let (s, cs) = (a0 + v * sweep).sin_cos();
                [-r * sweep * s, r * sweep * cs]
            }
            Self::EllArc { a, b, phi, t0, t1, .. } => {
                let dt = t1 - t0;
                let th = t0 + v * dt;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-a * dt * st, b * dt * ct);
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            Self::QuadBezier { p } => {
                let u = Dual::constant(1.0) - v;
                let two = Dual::constant(2.0);
                [
                    two * u * (p[1][0] - p[0][0]) + two * v * (p[2][0] - p[1][0]),
                    two * u * (p[1][1] - p[0][1]) + two * v * (p[2][1] - p[1][1]),
                ]
            }
            Self::CubicBezier { p } => {
                let u = Dual::constant(1.0) - v;
                let three = Dual::constant(3.0);
                let six = Dual::constant(6.0);
                let (a0, a1, a2) = (three * u * u, six * u * v, three * v * v);
                [
                    a0 * (p[1][0] - p[0][0]) + a1 * (p[2][0] - p[1][0]) + a2 * (p[3][0] - p[2][0]),
                    a0 * (p[1][1] - p[0][1]) + a1 * (p[2][1] - p[1][1]) + a2 * (p[3][1] - p[2][1]),
                ]
            }
        }
    }

    pub fn eval_ext_dual(&self, v: Dual) -> ([Dual; 2], [Dual; 2]) {
        if !self.is_periodic() && v.val < 0.0 {
            let p0 = self.eval_dual(Dual::constant(0.0));
            let d0 = self.deriv_dual(Dual::constant(0.0));
            ([p0[0] + d0[0] * v, p0[1] + d0[1] * v], d0)
        } else if !self.is_periodic() && v.val > 1.0 {
            let p1 = self.eval_dual(Dual::constant(1.0));
            let d1 = self.deriv_dual(Dual::constant(1.0));
            let dv = v - Dual::constant(1.0);
            ([p1[0] + d1[0] * dv, p1[1] + d1[1] * dv], d1)
        } else {
            (self.eval_dual(v), self.deriv_dual(v))
        }
    }

    pub fn arc_length_dual(&self) -> Dual {
        match *self {
            Self::Line { p0, p1 } => dual_vec2_norm(dual_vec2_sub(p1, p0)),
            Self::Arc { r, sweep, .. } => r * sweep.abs(),
            _ => {
                let mut s = Dual::constant(0.0);
                let half = Dual::constant(0.5);
                for (node, w) in GL16 {
                    s = s + Dual::constant(w)
                        * dual_vec2_norm(self.deriv_dual(half * (Dual::constant(1.0) + Dual::constant(node))));
                }
                s * half
            }
        }
    }

    pub fn scale_dual(self, k: Dual) -> Self {
        let s2 = |q: [Dual; 2]| [q[0] * k, q[1] * k];
        match self {
            Self::Line { p0, p1 } => Self::Line { p0: s2(p0), p1: s2(p1) },
            Self::Arc { c, r, a0, sweep } => Self::Arc { c: s2(c), r: r * k, a0, sweep },
            Self::EllArc { c, a, b, phi, t0, t1 } => Self::EllArc { c: s2(c), a: a * k, b: b * k, phi, t0, t1 },
            Self::QuadBezier { p } => Self::QuadBezier { p: p.map(s2) },
            Self::CubicBezier { p } => Self::CubicBezier { p: p.map(s2) },
        }
    }

    pub fn mirror_x_ccw_dual(self) -> Self {
        let pi_d = Dual::constant(PI);
        match self {
            Self::Line { p0, p1 } => Self::Line { p0: [-p1[0], p1[1]], p1: [-p0[0], p0[1]] },
            Self::Arc { c, r, a0, sweep } => Self::Arc { c: [-c[0], c[1]], r, a0: pi_d - (a0 + sweep), sweep },
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                Self::EllArc { c: [-c[0], c[1]], a, b, phi: -phi, t0: pi_d - t1, t1: pi_d - t0 }
            }
            Self::QuadBezier { p } => {
                Self::QuadBezier { p: [[-p[2][0], p[2][1]], [-p[1][0], p[1][1]], [-p[0][0], p[0][1]]] }
            }
            Self::CubicBezier { p } => Self::CubicBezier {
                p: [[-p[3][0], p[3][1]], [-p[2][0], p[2][1]], [-p[1][0], p[1][1]], [-p[0][0], p[0][1]]],
            },
        }
    }

    pub fn trim_dual(self, f0: Dual, f1: Dual) -> Self {
        match self {
            Self::Line { .. } => Self::Line { p0: self.eval_dual(f0), p1: self.eval_dual(f1) },
            Self::Arc { c, r, a0, sweep } => Self::Arc { c, r, a0: a0 + f0 * sweep, sweep: (f1 - f0) * sweep },
            Self::EllArc { c, a, b, phi, t0, t1 } => {
                let dt = t1 - t0;
                Self::EllArc { c, a, b, phi, t0: t0 + f0 * dt, t1: t0 + f1 * dt }
            }
            Self::QuadBezier { p } => {
                let split_q = |pts: [[Dual; 2]; 3], t: Dual| -> ([[Dual; 2]; 3], [[Dual; 2]; 3]) {
                    let q0 = [pts[0][0] + (pts[1][0] - pts[0][0]) * t, pts[0][1] + (pts[1][1] - pts[0][1]) * t];
                    let q1 = [pts[1][0] + (pts[2][0] - pts[1][0]) * t, pts[1][1] + (pts[2][1] - pts[1][1]) * t];
                    let r = [q0[0] + (q1[0] - q0[0]) * t, q0[1] + (q1[1] - q0[1]) * t];
                    ([pts[0], q0, r], [r, q1, pts[2]])
                };
                let (_, right) = split_q(p, f0);
                let rel = if (1.0 - f0.val).abs() > 1e-15 {
                    (f1 - f0) / (Dual::constant(1.0) - f0)
                } else {
                    Dual::constant(1.0)
                };
                let (mid, _) = split_q(right, rel);
                Self::QuadBezier { p: mid }
            }
            Self::CubicBezier { p } => {
                let split_c = |pts: [[Dual; 2]; 4], t: Dual| -> ([[Dual; 2]; 4], [[Dual; 2]; 4]) {
                    let lerp = |a: [Dual; 2], b: [Dual; 2]| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
                    let (q0, q1, q2) = (lerp(pts[0], pts[1]), lerp(pts[1], pts[2]), lerp(pts[2], pts[3]));
                    let (r0, r1) = (lerp(q0, q1), lerp(q1, q2));
                    let s = lerp(r0, r1);
                    ([pts[0], q0, r0, s], [s, r1, q2, pts[3]])
                };
                let (_, right) = split_c(p, f0);
                let rel = if (1.0 - f0.val).abs() > 1e-15 {
                    (f1 - f0) / (Dual::constant(1.0) - f0)
                } else {
                    Dual::constant(1.0)
                };
                let (mid, _) = split_c(right, rel);
                Self::CubicBezier { p: mid }
            }
        }
    }
}

/// Cold [`Surface3Dual`] evaluator for [`Sweep3`].
#[derive(Clone, Debug)]
pub struct DualSweep3 {
    bishop: DualBishopSpine,
    seg: DualProfileSeg2,
    inward: bool,
    primal: Sweep3,
}

impl Surface3Dual for DualSweep3 {
    fn kind_name(&self) -> &'static str {
        "sweep"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        let (uv, sd) = self.project_uv_primal(p)?;
        let uvd = [Dual::constant(uv[0]), Dual::constant(uv[1])];
        let pd = self.eval_dual(uvd)?;
        let nd = self.normal_dual(uvd)?;
        let n = [nd[0].val, nd[1].val, nd[2].val];
        let nl = norm3(n);
        if nl <= 1e-30 {
            return None;
        }
        let n_unit = mul3(n, 1.0 / nl);
        Some((sd, n_unit, dot3([pd[0].deriv, pd[1].deriv, pd[2].deriv], n_unit)))
    }

    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let f = self.bishop.eval_extended(uv[0]);
        let (c2, _) = self.seg.eval_ext_dual(uv[1]);
        Some(dual_add3(f.c, dual_add3(dual_mul3(f.u, c2[0]), dual_mul3(f.v, c2[1]))))
    }

    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let f = self.bishop.eval_extended(uv[0]);
        let (_, dc2) = self.seg.eval_ext_dual(uv[1]);
        let len_dc = dual_vec2_norm(dc2);
        let n2 = if len_dc.val > 1e-24 {
            [dc2[1] / len_dc, -dc2[0] / len_dc]
        } else {
            [Dual::constant(1.0), Dual::constant(0.0)]
        };
        let sgn = Dual::constant(if self.inward { -1.0 } else { 1.0 });
        Some(dual_unit3(dual_add3(dual_mul3(f.u, sgn * n2[0]), dual_mul3(f.v, sgn * n2[1]))))
    }

    fn project_uv_primal(&self, p: [f64; 3]) -> Option<([f64; 2], f64)> {
        let h = self.primal.project(p);
        let sd = dot3(sub3(p, h.p), h.n);
        Some((h.uv, sd))
    }
}

/// Solves a dual tridiagonal linear system via Thomas algorithm.
fn solve_tridiag_dual(a: &[Dual], b: &[Dual], c: &[Dual], rhs: &[Dual]) -> Vec<Dual> {
    let n = rhs.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![rhs[0] / b[0]];
    }
    let mut cp = vec![Dual::constant(0.0); n];
    let mut dp = vec![Dual::constant(0.0); n];
    cp[0] = c[0] / b[0];
    dp[0] = rhs[0] / b[0];
    for i in 1..n {
        let m = b[i] - a[i] * cp[i - 1];
        cp[i] = if i + 1 < n { c[i] / m } else { Dual::constant(0.0) };
        dp[i] = (rhs[i] - a[i] * dp[i - 1]) / m;
    }
    let mut x = vec![Dual::constant(0.0); n];
    x[n - 1] = dp[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = dp[i] - cp[i] * x[i + 1];
    }
    x
}

#[derive(Clone, Debug)]
struct DualAxialSpline {
    us: Vec<Dual>,
    interp: LoftInterp,
    w_mat: Vec<Vec<Dual>>,
}

impl DualAxialSpline {
    fn new(us: Vec<Dual>, interp: LoftInterp) -> Self {
        let k = us.len();
        let zero = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        let two = Dual::constant(2.0);
        let three = Dual::constant(3.0);
        let mut w_mat = vec![vec![zero; k]; k];
        let safe_h = |d: Dual| if d.val > 1e-30 { d } else { Dual::constant(1e-30) };
        match interp {
            LoftInterp::Linear => {}
            LoftInterp::CatmullRom => {
                if k == 2 {
                    let inv_h = one / safe_h(us[1] - us[0]);
                    w_mat[0][0] = -inv_h;
                    w_mat[0][1] = inv_h;
                    w_mat[1][0] = -inv_h;
                    w_mat[1][1] = inv_h;
                } else {
                    for i in 1..k - 1 {
                        let hm = safe_h(us[i] - us[i - 1]);
                        let hp = safe_h(us[i + 1] - us[i]);
                        let denom = hm + hp;
                        w_mat[i][i - 1] = -hp / (hm * denom);
                        w_mat[i][i] = (hp / hm - hm / hp) / denom;
                        w_mat[i][i + 1] = hm / (hp * denom);
                    }
                    let h0 = safe_h(us[1] - us[0]);
                    let h1 = safe_h(us[2] - us[1]);
                    w_mat[0][0] = -(two * h0 + h1) / (h0 * (h0 + h1));
                    w_mat[0][1] = (h0 + h1) / (h0 * h1);
                    w_mat[0][2] = -h0 / (h1 * (h0 + h1));
                    let ha = safe_h(us[k - 2] - us[k - 3]);
                    let hb = safe_h(us[k - 1] - us[k - 2]);
                    w_mat[k - 1][k - 3] = hb / (ha * (ha + hb));
                    w_mat[k - 1][k - 2] = -(ha + hb) / (ha * hb);
                    w_mat[k - 1][k - 1] = (two * hb + ha) / (hb * (ha + hb));
                }
            }
            LoftInterp::CubicSplineC2 | LoftInterp::SmoothStepC2 => {
                let clamped = interp == LoftInterp::SmoothStepC2;
                if k == 2 && !clamped {
                    let inv_h = one / safe_h(us[1] - us[0]);
                    w_mat[0][0] = -inv_h;
                    w_mat[0][1] = inv_h;
                    w_mat[1][0] = -inv_h;
                    w_mat[1][1] = inv_h;
                } else if k >= 3 {
                    let mut a = vec![zero; k];
                    let mut b = vec![zero; k];
                    let mut c = vec![zero; k];
                    if clamped {
                        b[0] = one;
                        b[k - 1] = one;
                    } else {
                        let h0 = safe_h(us[1] - us[0]);
                        let hn = safe_h(us[k - 1] - us[k - 2]);
                        b[0] = two / h0;
                        c[0] = one / h0;
                        a[k - 1] = one / hn;
                        b[k - 1] = two / hn;
                    }
                    for i in 1..k - 1 {
                        let hm = safe_h(us[i] - us[i - 1]);
                        let hp = safe_h(us[i + 1] - us[i]);
                        a[i] = one / hm;
                        b[i] = two * (one / hm + one / hp);
                        c[i] = one / hp;
                    }
                    for j in 0..k {
                        let mut rhs = vec![zero; k];
                        if !clamped {
                            let h0 = safe_h(us[1] - us[0]);
                            if j == 0 {
                                rhs[0] = rhs[0] - three / (h0 * h0);
                            } else if j == 1 {
                                rhs[0] = rhs[0] + three / (h0 * h0);
                            }
                            let hn = safe_h(us[k - 1] - us[k - 2]);
                            if j == k - 2 {
                                rhs[k - 1] = rhs[k - 1] - three / (hn * hn);
                            } else if j == k - 1 {
                                rhs[k - 1] = rhs[k - 1] + three / (hn * hn);
                            }
                        }
                        for i in 1..k - 1 {
                            let hm = safe_h(us[i] - us[i - 1]);
                            let hp = safe_h(us[i + 1] - us[i]);
                            if j == i - 1 {
                                rhs[i] = rhs[i] - three / (hm * hm);
                            } else if j == i {
                                rhs[i] = rhs[i] + three / (hm * hm) - three / (hp * hp);
                            } else if j == i + 1 {
                                rhs[i] = rhs[i] + three / (hp * hp);
                            }
                        }
                        let col = solve_tridiag_dual(&a, &b, &c, &rhs);
                        for (w_row, &val) in w_mat.iter_mut().zip(&col) {
                            w_row[j] = val;
                        }
                    }
                }
            }
        }
        Self { us, interp, w_mat }
    }

    fn basis(&self, u: Dual, extended: bool) -> (Vec<Dual>, Vec<Dual>) {
        let k = self.us.len();
        if extended && u.val < 0.0 {
            let (mut phi, dphi) = self.basis(Dual::constant(0.0), false);
            for j in 0..k {
                phi[j] = phi[j] + u * dphi[j];
            }
            return (phi, dphi);
        }
        if extended && u.val > 1.0 {
            let (mut phi, dphi) = self.basis(Dual::constant(1.0), false);
            let du = u - Dual::constant(1.0);
            for j in 0..k {
                phi[j] = phi[j] + du * dphi[j];
            }
            return (phi, dphi);
        }
        let u_val = u.val.clamp(0.0, 1.0);
        let i = match self.us.binary_search_by(|v| v.val.total_cmp(&u_val)) {
            Ok(pos) => pos.min(k - 2),
            Err(pos) => pos.saturating_sub(1).min(k - 2),
        };
        let dh = self.us[i + 1] - self.us[i];
        let h = if dh.val > 1e-30 { dh } else { Dual::constant(1e-30) };
        let u_in = Dual { val: u_val, deriv: u.deriv };
        let t_raw = (u_in - self.us[i]) / h;
        let t = Dual { val: t_raw.val.clamp(0.0, 1.0), deriv: t_raw.deriv };

        let zero = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        let two = Dual::constant(2.0);
        let three = Dual::constant(3.0);
        let four = Dual::constant(4.0);
        let six = Dual::constant(6.0);
        let mut phi = vec![zero; k];
        let mut dphi = vec![zero; k];

        match self.interp {
            LoftInterp::Linear => {
                phi[i] = one - t;
                phi[i + 1] = t;
                dphi[i] = -one / h;
                dphi[i + 1] = one / h;
            }
            LoftInterp::SmoothStepC2 if k == 2 => {
                let t2 = t * t;
                let t3 = t2 * t;
                let w = t3 * (Dual::constant(10.0) + t * (Dual::constant(-15.0) + six * t));
                let dw = (Dual::constant(30.0) * t2 * (one - t) * (one - t)) / h;
                phi[0] = one - w;
                phi[1] = w;
                dphi[0] = -dw;
                dphi[1] = dw;
            }
            LoftInterp::CatmullRom | LoftInterp::CubicSplineC2 | LoftInterp::SmoothStepC2 => {
                let t2 = t * t;
                let t3 = t2 * t;
                let h00 = two * t3 - three * t2 + one;
                let h10 = t3 - two * t2 + t;
                let h01 = -two * t3 + three * t2;
                let h11 = t3 - t2;

                let dh00 = (six * t2 - six * t) / h;
                let dh10 = three * t2 - four * t + one;
                let dh01 = (-six * t2 + six * t) / h;
                let dh11 = three * t2 - two * t;

                phi[i] = phi[i] + h00;
                phi[i + 1] = phi[i + 1] + h01;
                dphi[i] = dphi[i] + dh00;
                dphi[i + 1] = dphi[i + 1] + dh01;
                for j in 0..k {
                    let wi = self.w_mat[i][j];
                    let wip = self.w_mat[i + 1][j];
                    phi[j] = phi[j] + h * (h10 * wi + h11 * wip);
                    dphi[j] = dphi[j] + dh10 * wi + dh11 * wip;
                }
            }
        }
        (phi, dphi)
    }
}

#[derive(Clone, Copy, Debug)]
struct DualLoftPatchStation {
    frame: DualAff3,
    seg: DualProfileSeg2,
    u: Dual,
}

/// Cold [`Surface3Dual`] evaluator for [`Loft3`].
#[derive(Clone, Debug)]
pub struct DualLoft3 {
    stations: Vec<DualLoftPatchStation>,
    interp: LoftInterp,
    inward: bool,
    axial_xs: DualAxialSpline,
    axial_spine: DualAxialSpline,
    parallel_frames: bool,
    primal: Loft3,
}

impl DualLoft3 {
    fn new(
        stations: Vec<DualLoftPatchStation>,
        primal_stations: Vec<LoftPatchStation>,
        interp: LoftInterp,
        inward: bool,
    ) -> Option<Self> {
        if stations.len() < 2 {
            return None;
        }
        let us: Vec<Dual> = stations.iter().map(|s| s.u).collect();
        let parallel_frames = primal_stations[1..].iter().all(|s| {
            norm3(sub3(s.frame.axes[0], primal_stations[0].frame.axes[0])) < 1e-12
                && norm3(sub3(s.frame.axes[1], primal_stations[0].frame.axes[1])) < 1e-12
        });
        let spine_interp = match interp {
            LoftInterp::SmoothStepC2 => {
                if stations.len() == 2 {
                    LoftInterp::Linear
                } else {
                    LoftInterp::CatmullRom
                }
            }
            other => other,
        };
        let axial_xs = DualAxialSpline::new(us.clone(), interp);
        let axial_spine = DualAxialSpline::new(us, spine_interp);
        let primal = Loft3::new(primal_stations, interp, inward).ok()?;
        Some(Self { stations, interp, inward, axial_xs, axial_spine, parallel_frames, primal })
    }

    fn eval_pos_and_normal(&self, uv: [Dual; 2], extended: bool) -> ([Dual; 3], [Dual; 3]) {
        let k = self.stations.len();
        let (phi_x, dphi_x) = self.axial_xs.basis(uv[0], extended);
        let (phi_s, dphi_s) = self.axial_spine.basis(uv[0], extended);
        let v = uv[1];

        let eval_st_v = |st: &DualLoftPatchStation| -> ([Dual; 2], [Dual; 2]) {
            if st.seg.is_periodic() {
                (st.seg.eval_dual(v), st.seg.deriv_dual(v))
            } else if extended {
                st.seg.eval_ext_dual(v)
            } else {
                let vc = Dual { val: v.val.clamp(0.0, 1.0), deriv: v.deriv };
                (st.seg.eval_dual(vc), st.seg.deriv_dual(vc))
            }
        };

        let zero3 = [Dual::constant(0.0); 3];
        let (mut p, mut su, mut sv) = (zero3, zero3, zero3);
        if self.parallel_frames && self.interp == LoftInterp::SmoothStepC2 {
            let f0 = self.stations[0].frame;
            let e0 = [f0.m[0][0], f0.m[1][0], f0.m[2][0]];
            let e1 = [f0.m[0][1], f0.m[1][1], f0.m[2][1]];
            let mut o_pos = zero3;
            let mut o_du = zero3;
            let mut x2 = [Dual::constant(0.0); 2];
            let mut x2u = [Dual::constant(0.0); 2];
            let mut x2v = [Dual::constant(0.0); 2];
            for j in 0..k {
                let org = self.stations[j].frame.t;
                o_pos = dual_add3(o_pos, dual_mul3(org, phi_s[j]));
                o_du = dual_add3(o_du, dual_mul3(org, dphi_s[j]));
                let (c2, dc2) = eval_st_v(&self.stations[j]);
                x2 = [x2[0] + c2[0] * phi_x[j], x2[1] + c2[1] * phi_x[j]];
                x2u = [x2u[0] + c2[0] * dphi_x[j], x2u[1] + c2[1] * dphi_x[j]];
                x2v = [x2v[0] + dc2[0] * phi_x[j], x2v[1] + dc2[1] * phi_x[j]];
            }
            let lift = |q: [Dual; 2]| dual_add3(dual_mul3(e0, q[0]), dual_mul3(e1, q[1]));
            p = dual_add3(o_pos, lift(x2));
            su = dual_add3(o_du, lift(x2u));
            sv = lift(x2v);
        } else {
            for j in 0..k {
                let st = &self.stations[j];
                let (c2, dc2) = eval_st_v(st);
                let w_p = st.frame.apply([c2[0], c2[1], Dual::constant(0.0)]);
                let w_dv = st.frame.apply_dir([dc2[0], dc2[1], Dual::constant(0.0)]);
                p = dual_add3(p, dual_mul3(w_p, phi_x[j]));
                su = dual_add3(su, dual_mul3(w_p, dphi_x[j]));
                sv = dual_add3(sv, dual_mul3(w_dv, phi_x[j]));
            }
        }

        let cr = dual_cross3(sv, su);
        let mut n = if dual_norm3(cr).val > 1e-24 * self.primal.ref_scale {
            dual_unit3(cr)
        } else {
            let u_probe = if uv[0].val < 0.5 {
                Dual::constant((uv[0].val + 1e-4).min(0.99))
            } else {
                Dual::constant((uv[0].val - 1e-4).max(0.01))
            };
            let (pp, dpp) = self.axial_xs.basis(u_probe, false);
            let (mut sv_p, mut su_p) = (zero3, zero3);
            for j in 0..k {
                let st = &self.stations[j];
                let (c2, dc2) = eval_st_v(st);
                let w_p = st.frame.apply([c2[0], c2[1], Dual::constant(0.0)]);
                let w_dv = st.frame.apply_dir([dc2[0], dc2[1], Dual::constant(0.0)]);
                su_p = dual_add3(su_p, dual_mul3(w_p, dpp[j]));
                sv_p = dual_add3(sv_p, dual_mul3(w_dv, pp[j]));
            }
            let crp = dual_cross3(sv_p, su_p);
            if dual_norm3(crp).val > 1e-30 {
                dual_unit3(crp)
            } else {
                [self.stations[0].frame.m[0][0], self.stations[0].frame.m[1][0], self.stations[0].frame.m[2][0]]
            }
        };
        if self.inward {
            n = dual_mul3(n, Dual::constant(-1.0));
        }
        (p, n)
    }
}

impl Surface3Dual for DualLoft3 {
    fn kind_name(&self) -> &'static str {
        "loft"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        let (uv, sd) = self.project_uv_primal(p)?;
        let uvd = [Dual::constant(uv[0]), Dual::constant(uv[1])];
        let (pd, nd) = self.eval_pos_and_normal(uvd, false);
        let n = [nd[0].val, nd[1].val, nd[2].val];
        let nl = norm3(n);
        if nl <= 1e-30 {
            return None;
        }
        let n_unit = mul3(n, 1.0 / nl);
        Some((sd, n_unit, dot3([pd[0].deriv, pd[1].deriv, pd[2].deriv], n_unit)))
    }

    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        Some(self.eval_pos_and_normal(uv, false).0)
    }

    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        Some(self.eval_pos_and_normal(uv, false).1)
    }

    fn project_uv_primal(&self, p: [f64; 3]) -> Option<([f64; 2], f64)> {
        let h = self.primal.project(p);
        let sd = dot3(sub3(p, h.p), h.n);
        Some((h.uv, sd))
    }
}

/// Dual loft cross-section input matching [`LoftSectionData`].
#[derive(Clone, Debug)]
pub struct DualLoftSectionInput {
    pub segs: Vec<(DualProfileSeg2, String)>,
    pub origin: [Dual; 3],
    pub normal: Option<[Dual; 3]>,
    pub up: Option<[Dual; 3]>,
}

/// Cold collected surface patch returned by `build_dual_sweep_patches` / `build_dual_loft_patches`.
#[derive(Clone, Debug)]
pub struct DualPatchSurface {
    pub surface: Arc<dyn Surface3Dual>,
    pub role: String,
}

/// Collection of cold `Surface3Dual` patches plus optional tangent/landmark `(p_primal, dp_dtheta)` hints.
#[derive(Clone, Debug, Default)]
pub struct DualSolidPatches {
    pub patches: Vec<DualPatchSurface>,
    pub hints: Vec<(V3, V3)>,
}

fn dual_affine_scale_and_mirror(aff: &DualAff3) -> (Dual, bool) {
    let col0 = [aff.m[0][0], aff.m[1][0], aff.m[2][0]];
    (dual_norm3(col0), aff.det().val < 0.0)
}

fn split_dual_spine_smooth_spans(segs: &[DualSpineSeg3]) -> Vec<Vec<DualSpineSeg3>> {
    if segs.is_empty() {
        return Vec::new();
    }
    let mut spans = Vec::new();
    let mut cur = vec![segs[0]];
    for &s in &segs[1..] {
        let t_prev = cur.last().unwrap().tangent_dual(Dual::constant(1.0));
        let t_next = s.tangent_dual(Dual::constant(0.0));
        if dual_dot3(t_prev, t_next).val >= 1.0 - 1e-6 {
            cur.push(s);
        } else {
            spans.push(cur);
            cur = vec![s];
        }
    }
    spans.push(cur);
    spans
}

/// Builds cold dual `Surface3Dual` patches and tangent/landmark vertex hints for an `Op::Sweep`.
pub fn build_dual_sweep_patches(
    spine_local: &[DualSpineSeg3],
    up_local: Option<[Dual; 3]>,
    profile_segs: &[(DualProfileSeg2, String)],
    closed: bool,
    world_aff: &DualAff3,
) -> Option<DualSolidPatches> {
    if spine_local.is_empty() || profile_segs.is_empty() {
        return None;
    }
    let (scale_d, mirrored) = dual_affine_scale_and_mirror(world_aff);
    let map_seg = |s: &DualSpineSeg3| -> DualSpineSeg3 {
        match *s {
            DualSpineSeg3::Line { p0, p1 } => DualSpineSeg3::Line { p0: world_aff.apply(p0), p1: world_aff.apply(p1) },
            DualSpineSeg3::Arc { center, u0, axis, r, sweep } => DualSpineSeg3::Arc {
                center: world_aff.apply(center),
                u0: dual_unit3(world_aff.apply_dir(u0)),
                axis: dual_mul3(
                    dual_unit3(world_aff.apply_dir(axis)),
                    Dual::constant(if mirrored { -1.0 } else { 1.0 }),
                ),
                r: r * scale_d,
                sweep: if mirrored { -sweep } else { sweep },
            },
            DualSpineSeg3::QuadBezier { p0, p1, p2 } => {
                DualSpineSeg3::QuadBezier { p0: world_aff.apply(p0), p1: world_aff.apply(p1), p2: world_aff.apply(p2) }
            }
            DualSpineSeg3::CubicBezier { p0, p1, p2, p3 } => DualSpineSeg3::CubicBezier {
                p0: world_aff.apply(p0),
                p1: world_aff.apply(p1),
                p2: world_aff.apply(p2),
                p3: world_aff.apply(p3),
            },
        }
    };
    let segs_world: Vec<DualSpineSeg3> = spine_local.iter().map(map_seg).collect();
    let up_world = up_local.map(|u| dual_unit3(world_aff.apply_dir(u)));

    let mut segs2: Vec<(DualProfileSeg2, String)> = profile_segs
        .iter()
        .map(|(s, r)| {
            let scaled = s.scale_dual(scale_d);
            (if mirrored { scaled.mirror_x_ccw_dual() } else { scaled }, r.clone())
        })
        .collect();
    if mirrored {
        segs2.reverse();
    }

    let smooth_spans = split_dual_spine_smooth_spans(&segs_world);
    let all_straight = segs_world.iter().all(|s| matches!(s, DualSpineSeg3::Line { .. }));

    let mut out = DualSolidPatches::default();
    let push_pt_hint = |out: &mut DualSolidPatches, pt: [Dual; 3]| {
        out.hints.push(([pt[0].val, pt[1].val, pt[2].val], [pt[0].deriv, pt[1].deriv, pt[2].deriv]));
    };

    if smooth_spans.len() > 1 && all_straight && !closed {
        let n_seg = segs_world.len();
        let mut frames: Vec<([Dual; 3], [Dual; 3], [Dual; 3])> = Vec::with_capacity(n_seg);
        let t0 = segs_world[0].tangent_dual(Dual::constant(0.0));
        let (mut u_cur, mut v_cur, mut t_prev) = dual_initial_bishop_frame(t0, up_world);
        frames.push((u_cur, v_cur, t_prev));
        for s in &segs_world[1..] {
            let t_next = s.tangent_dual(Dual::constant(0.0));
            u_cur = dual_unit3(dual_minimal_rotate(t_prev, t_next, u_cur));
            u_cur = dual_unit3(dual_sub3(u_cur, dual_mul3(t_next, dual_dot3(u_cur, t_next))));
            v_cur = dual_unit3(dual_cross3(t_next, u_cur));
            t_prev = t_next;
            frames.push((u_cur, v_cur, t_next));
        }

        // Compute mitered corner vertex positions for all joints & profile endpoints
        for ji in 0..=n_seg {
            let pt = if ji < n_seg {
                segs_world[ji].eval_dual(Dual::constant(0.0))
            } else {
                segs_world[n_seg - 1].eval_dual(Dual::constant(1.0))
            };
            let (u, v, t) = if ji < n_seg { frames[ji] } else { frames[n_seg - 1] };
            let n_miter =
                if ji == 0 || ji == n_seg { t } else { dual_unit3(dual_add3(frames[ji - 1].2, frames[ji].2)) };
            let denom = dual_dot3(t, n_miter);
            if denom.val.abs() > 0.1 {
                for (seg, _) in &segs2 {
                    for vv in [0.0, 1.0] {
                        let q = seg.eval_dual(Dual::constant(vv));
                        let p_base = dual_add3(pt, dual_add3(dual_mul3(u, q[0]), dual_mul3(v, q[1])));
                        let shift = -dual_dot3(dual_sub3(p_base, pt), n_miter) / denom;
                        push_pt_hint(&mut out, dual_add3(p_base, dual_mul3(t, shift)));
                    }
                }
            }
        }

        for si in 0..n_seg {
            let p0 = segs_world[si].eval_dual(Dual::constant(0.0));
            let p1 = segs_world[si].eval_dual(Dual::constant(1.0));
            let span_segs_d = vec![DualSpineSeg3::Line { p0, p1 }];
            let span_segs_p = vec![span_segs_d[0].primal()];
            let bishop_d = DualBishopSpine::from_segs(&span_segs_d, Some(frames[si].1))?;
            let bishop_p = BishopSpine::from_segs(
                &span_segs_p,
                Some([frames[si].1[0].val, frames[si].1[1].val, frames[si].1[2].val]),
            )
            .ok()?;
            let spine_p = Spine3::Segs(span_segs_p);
            for (seg, role) in &segs2 {
                let surf: Arc<dyn Surface3Dual> = if let DualProfileSeg2::Line { p0: a, p1: b } = *seg {
                    let d = dual_vec2_sub(b, a);
                    let n2 = [d[1], -d[0]];
                    let n_w = dual_unit3(dual_add3(dual_mul3(frames[si].0, n2[0]), dual_mul3(frames[si].1, n2[1])));
                    let o_w = dual_add3(p0, dual_add3(dual_mul3(frames[si].0, a[0]), dual_mul3(frames[si].1, a[1])));
                    Arc::new(DualPlane3::from_point_normal(o_w, n_w))
                } else {
                    let primal = Sweep3::from_bishop(
                        spine_p.clone(),
                        bishop_p.clone(),
                        seg.primal(),
                        Some([frames[si].1[0].val, frames[si].1[1].val, frames[si].1[2].val]),
                        false,
                    );
                    Arc::new(DualSweep3 { bishop: bishop_d.clone(), seg: *seg, inward: false, primal })
                };
                out.patches.push(DualPatchSurface { surface: surf, role: format!("side:{role}_{si}") });
            }
        }

        let p_start = segs_world[0].eval_dual(Dual::constant(0.0));
        let p_end = segs_world[n_seg - 1].eval_dual(Dual::constant(1.0));
        out.patches.push(DualPatchSurface {
            surface: Arc::new(DualPlane3::from_point_normal(p_start, dual_mul3(frames[0].2, Dual::constant(-1.0)))),
            role: "start".to_string(),
        });
        out.patches.push(DualPatchSurface {
            surface: Arc::new(DualPlane3::from_point_normal(p_end, frames[n_seg - 1].2)),
            role: "end".to_string(),
        });
        return Some(out);
    }

    let mut cur_up = up_world;
    let mut prev_end_t: Option<[Dual; 3]> = None;
    for (span_idx, span_segs) in smooth_spans.iter().enumerate() {
        if let (Some(pt), Some(up_v)) = (prev_end_t, cur_up) {
            let ts = span_segs[0].tangent_dual(Dual::constant(0.0));
            cur_up = Some(dual_minimal_rotate(pt, ts, up_v));
        }
        let span_segs_p: Vec<SpineSeg3> = span_segs.iter().map(DualSpineSeg3::primal).collect();
        let up_p = cur_up.map(|u| [u[0].val, u[1].val, u[2].val]);
        let bishop_d = DualBishopSpine::from_segs(span_segs, cur_up)?;
        let bishop_p = BishopSpine::from_segs(&span_segs_p, up_p).ok()?;
        let spine_p = Spine3::Segs(span_segs_p);

        let f0 = bishop_d.eval(Dual::constant(0.0));
        let f1 = bishop_d.eval(Dual::constant(1.0));
        let is_truly_closed = closed
            && smooth_spans.len() == 1
            && norm3(sub3([f0.c[0].val, f0.c[1].val, f0.c[2].val], [f1.c[0].val, f1.c[1].val, f1.c[2].val]))
                <= 1e-8 * bishop_d.total_len.val.max(1.0)
            && norm3(sub3([f0.t[0].val, f0.t[1].val, f0.t[2].val], [f1.t[0].val, f1.t[1].val, f1.t[2].val])) <= 1e-6
            && norm3(sub3([f0.u[0].val, f0.u[1].val, f0.u[2].val], [f1.u[0].val, f1.u[1].val, f1.u[2].val])) <= 1e-6;

        let suf = if smooth_spans.len() > 1 { format!("_{span_idx}") } else { String::new() };
        for (seg, role) in &segs2 {
            let primal = Sweep3::from_bishop(spine_p.clone(), bishop_p.clone(), seg.primal(), up_p, false);
            let dual_surf = DualSweep3 { bishop: bishop_d.clone(), seg: *seg, inward: false, primal };
            for uu in [0.0, 1.0] {
                let fd = bishop_d.eval(Dual::constant(uu));
                for vv in [0.0, 1.0] {
                    let c2 = seg.eval_dual(Dual::constant(vv));
                    push_pt_hint(&mut out, dual_add3(fd.c, dual_add3(dual_mul3(fd.u, c2[0]), dual_mul3(fd.v, c2[1]))));
                }
            }
            out.patches.push(DualPatchSurface { surface: Arc::new(dual_surf), role: format!("side:{role}{suf}") });
        }
        if !is_truly_closed {
            out.patches.push(DualPatchSurface {
                surface: Arc::new(DualPlane3::from_point_normal(f0.c, dual_mul3(f0.t, Dual::constant(-1.0)))),
                role: format!("start{suf}"),
            });
            out.patches.push(DualPatchSurface {
                surface: Arc::new(DualPlane3::from_point_normal(f1.c, f1.t)),
                role: format!("end{suf}"),
            });
        }
        cur_up = Some(f1.v);
        prev_end_t = Some(f1.t);
    }
    Some(out)
}

/// Builds cold dual `Surface3Dual` patches and tangent/landmark vertex hints for an `Op::Loft`.
pub fn build_dual_loft_patches(
    sections: &[DualLoftSectionInput],
    axis: Option<Axis>,
    interp: LoftInterp,
    world_aff: &DualAff3,
) -> Option<DualSolidPatches> {
    let k = sections.len();
    if k < 2 {
        return None;
    }
    let (scale_d, mirrored) = dual_affine_scale_and_mirror(world_aff);
    let origins_w: Vec<[Dual; 3]> = sections.iter().map(|s| world_aff.apply(s.origin)).collect();

    let mut us = Vec::with_capacity(k);
    us.push(Dual::constant(0.0));
    let mut acc = Dual::constant(0.0);
    for i in 0..k - 1 {
        acc = acc + dual_norm3(dual_sub3(origins_w[i + 1], origins_w[i]));
        us.push(acc);
    }
    if acc.val <= 1e-30 {
        return None;
    }
    for u in &mut us {
        *u = *u / acc;
    }

    let mut frames_d: Vec<DualAff3> = Vec::with_capacity(k);
    let mut frames_p: Vec<Pose3> = Vec::with_capacity(k);
    let mut section_segs: Vec<Vec<(DualProfileSeg2, String)>> = Vec::with_capacity(k);

    if let Some(ax) = axis {
        let ax_idx = ax.index();
        let pm = crate::scene::axis_perm(ax_idx);
        let zero = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        let mut e_ax = [zero; 3];
        e_ax[ax_idx] = one;
        let e_ax_w = dual_unit3(world_aff.apply_dir(e_ax));
        let dir_sgn = Dual::constant(if dual_dot3(dual_sub3(origins_w[k - 1], origins_w[0]), e_ax_w).val >= 0.0 {
            1.0
        } else {
            -1.0
        });
        let mut e_p0 = [zero; 3];
        e_p0[pm[0]] = one;
        let mut e_p1 = [zero; 3];
        e_p1[pm[1]] = one;
        let p0_w = dual_unit3(world_aff.apply_dir(e_p0));
        let p1_w = dual_unit3(world_aff.apply_dir(e_p1));
        let t_w = dual_mul3(e_ax_w, dir_sgn);
        let rh_p0_p1 = dual_dot3(dual_cross3(p0_w, p1_w), t_w).val >= 0.0;
        let (e0_rh, e1_rh) = if rh_p0_p1 { (p0_w, p1_w) } else { (dual_unit3(dual_cross3(p1_w, t_w)), p1_w) };

        let to_v3 = |a: [Dual; 3]| [a[0].val, a[1].val, a[2].val];
        for (&origin, sec) in origins_w.iter().zip(sections) {
            let fd = DualAff3::from_frame(origin, e0_rh, e1_rh, t_w);
            frames_d.push(fd);
            frames_p.push(Pose3 { origin: to_v3(origin), axes: [to_v3(e0_rh), to_v3(e1_rh), to_v3(t_w)], scale: 1.0 });
            let mut segs: Vec<(DualProfileSeg2, String)> = sec
                .segs
                .iter()
                .map(|(s, role)| {
                    let sc = s.scale_dual(scale_d);
                    (if rh_p0_p1 { sc } else { sc.mirror_x_ccw_dual() }, role.clone())
                })
                .collect();
            if !rh_p0_p1 {
                segs.reverse();
            }
            section_segs.push(segs);
        }
    } else {
        let mut tangents: Vec<[Dual; 3]> = Vec::with_capacity(k);
        for i in 0..k {
            let t = if let Some(n) = sections[i].normal {
                let nw = world_aff.apply_dir(n);
                if dual_norm3(nw).val > 1e-15 {
                    dual_unit3(nw)
                } else {
                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)]
                }
            } else if i == 0 {
                dual_unit3(dual_sub3(origins_w[1], origins_w[0]))
            } else if i + 1 == k {
                dual_unit3(dual_sub3(origins_w[k - 1], origins_w[k - 2]))
            } else {
                dual_unit3(dual_add3(
                    dual_unit3(dual_sub3(origins_w[i], origins_w[i - 1])),
                    dual_unit3(dual_sub3(origins_w[i + 1], origins_w[i])),
                ))
            };
            tangents.push(t);
        }
        let up0 = sections[0].up.map(|u| dual_unit3(world_aff.apply_dir(u)));
        let (mut u_cur, mut v_cur, _) = dual_initial_bishop_frame(tangents[0], up0);
        let to_v3 = |a: [Dual; 3]| [a[0].val, a[1].val, a[2].val];
        for i in 0..k {
            if i > 0 {
                if let Some(up_i) = sections[i].up {
                    let (un, vn, _) =
                        dual_initial_bishop_frame(tangents[i], Some(dual_unit3(world_aff.apply_dir(up_i))));
                    u_cur = un;
                    v_cur = vn;
                } else {
                    u_cur = dual_unit3(dual_minimal_rotate(tangents[i - 1], tangents[i], u_cur));
                    u_cur = dual_unit3(dual_sub3(u_cur, dual_mul3(tangents[i], dual_dot3(u_cur, tangents[i]))));
                    v_cur = dual_unit3(dual_cross3(tangents[i], u_cur));
                }
            }
            frames_d.push(DualAff3::from_frame(origins_w[i], u_cur, v_cur, tangents[i]));
            frames_p.push(Pose3 {
                origin: to_v3(origins_w[i]),
                axes: [to_v3(u_cur), to_v3(v_cur), to_v3(tangents[i])],
                scale: 1.0,
            });
            let mut segs: Vec<(DualProfileSeg2, String)> = sections[i]
                .segs
                .iter()
                .map(|(s, role)| {
                    let sc = s.scale_dual(scale_d);
                    (if mirrored { sc.mirror_x_ccw_dual() } else { sc }, role.clone())
                })
                .collect();
            if mirrored {
                segs.reverse();
            }
            section_segs.push(segs);
        }
    }

    let same_counts = section_segs.iter().all(|s| s.len() == section_segs[0].len());
    let mut patch_specs: Vec<(Vec<DualLoftPatchStation>, Vec<LoftPatchStation>, String)> = Vec::new();
    if same_counts && !section_segs[0].is_empty() {
        let m = section_segs[0].len();
        let mut aligned: Vec<Vec<(DualProfileSeg2, String)>> = Vec::with_capacity(k);
        aligned.push(section_segs[0].clone());
        for si in 1..k {
            let prev = &aligned[si - 1];
            let cur = &section_segs[si];
            let mut best_shift = 0usize;
            let mut best_cost = f64::INFINITY;
            for shift in 0..m {
                let cost: f64 = (0..m)
                    .map(|i| {
                        let c0 = prev[i].0.primal().eval(0.0);
                        let pa = frames_p[si - 1].apply([c0[0], c0[1], 0.0]);
                        let j = (i + shift) % m;
                        let c1 = cur[j].0.primal().eval(0.0);
                        let pb = frames_p[si].apply([c1[0], c1[1], 0.0]);
                        dot3(sub3(pa, pb), sub3(pa, pb))
                    })
                    .sum();
                if cost < best_cost {
                    best_cost = cost;
                    best_shift = shift;
                }
            }
            let mut rot = Vec::with_capacity(m);
            for i in 0..m {
                rot.push(cur[(i + best_shift) % m].clone());
            }
            aligned.push(rot);
        }
        for (ei, first_item) in aligned[0].iter().enumerate().take(m) {
            let sd: Vec<DualLoftPatchStation> = (0..k)
                .map(|si| DualLoftPatchStation { frame: frames_d[si], seg: aligned[si][ei].0, u: us[si] })
                .collect();
            let sp: Vec<LoftPatchStation> = (0..k)
                .map(|si| LoftPatchStation { frame: frames_p[si], seg: aligned[si][ei].0.primal(), u: us[si].val })
                .collect();
            patch_specs.push((sd, sp, first_item.1.clone()));
        }
    } else {
        let centroid_p = |segs: &[(DualProfileSeg2, String)]| -> V2 {
            let mut sum = [0.0, 0.0];
            let mut cnt = 0usize;
            for (s, _) in segs {
                let pr = s.primal();
                for iv in 0..4 {
                    sum = add2(sum, pr.eval((iv as f64) * 0.25));
                    cnt += 1;
                }
            }
            if cnt > 0 {
                mul2(sum, 1.0 / (cnt as f64))
            } else {
                [0.0, 0.0]
            }
        };
        let c0 = centroid_p(&section_segs[0]);
        let d0 = {
            let v = sub2(section_segs[0][0].0.primal().eval(0.0), c0);
            let l = norm2(v);
            if l > 1e-30 {
                mul2(v, 1.0 / l)
            } else {
                [1.0, 0.0]
            }
        };
        let mut anchored: Vec<Vec<(DualProfileSeg2, String)>> = Vec::with_capacity(k);
        anchored.push(section_segs[0].clone());
        for cur in &section_segs[1..] {
            let ck = centroid_p(cur);
            if cur.len() == 1 && cur[0].0.is_periodic() {
                let s = cur[0].0;
                let sp = s.primal();
                let best_f = (0..64)
                    .map(|j| (j as f64) / 64.0)
                    .max_by(|&a, &b| {
                        let da = sub2(sp.eval(a), ck);
                        let db = sub2(sp.eval(b), ck);
                        let la = norm2(da).max(1e-30);
                        let lb = norm2(db).max(1e-30);
                        dot2(mul2(da, 1.0 / la), d0).total_cmp(&dot2(mul2(db, 1.0 / lb), d0))
                    })
                    .unwrap_or(0.0);
                let shifted = match s {
                    DualProfileSeg2::Arc { c, r, a0, sweep } => {
                        DualProfileSeg2::Arc { c, r, a0: a0 + Dual::constant(best_f) * sweep, sweep }
                    }
                    DualProfileSeg2::EllArc { c, a, b, phi, t0, t1 } => {
                        let dt = t1 - t0;
                        let nt0 = t0 + Dual::constant(best_f) * dt;
                        DualProfileSeg2::EllArc { c, a, b, phi, t0: nt0, t1: nt0 + dt }
                    }
                    other => other,
                };
                anchored.push(vec![(shifted, cur[0].1.clone())]);
            } else {
                let m = cur.len();
                let best_i = (0..m)
                    .max_by(|&a, &b| {
                        let da = sub2(cur[a].0.primal().eval(0.0), ck);
                        let db = sub2(cur[b].0.primal().eval(0.0), ck);
                        let la = norm2(da).max(1e-30);
                        let lb = norm2(db).max(1e-30);
                        dot2(mul2(da, 1.0 / la), d0).total_cmp(&dot2(mul2(db, 1.0 / lb), d0))
                    })
                    .unwrap_or(0);
                let mut rot = Vec::with_capacity(m);
                for j in 0..m {
                    rot.push(cur[(j + best_i) % m].clone());
                }
                anchored.push(rot);
            }
        }
        let mut sec_ivs: Vec<Vec<(Dual, Dual, DualProfileSeg2, String)>> = Vec::with_capacity(k);
        let mut raw_breaks: Vec<Dual> = vec![Dual::constant(0.0), Dual::constant(1.0)];
        for segs in &anchored {
            let lens: Vec<Dual> = segs
                .iter()
                .map(|(s, _)| {
                    let l = s.arc_length_dual();
                    if l.val > 1e-30 {
                        l
                    } else {
                        Dual::constant(1e-30)
                    }
                })
                .collect();
            let mut tot_l = Dual::constant(0.0);
            for &l in &lens {
                tot_l = tot_l + l;
            }
            if tot_l.val <= 1e-30 {
                tot_l = Dual::constant(1e-30);
            }
            let mut acc = Dual::constant(0.0);
            let mut ivs = Vec::with_capacity(segs.len());
            for (idx, ((s, r), l)) in segs.iter().zip(lens).enumerate() {
                let a = acc / tot_l;
                acc = acc + l;
                let b = if idx + 1 == segs.len() { Dual::constant(1.0) } else { acc / tot_l };
                ivs.push((a, b, *s, r.clone()));
                raw_breaks.push(a);
                raw_breaks.push(b);
            }
            sec_ivs.push(ivs);
        }
        raw_breaks.sort_by(|a, b| a.val.total_cmp(&b.val));
        let mut breaks: Vec<Dual> = Vec::new();
        for &b in &raw_breaks {
            if breaks.last().is_none_or(|&prev| b.val - prev.val > 1e-8) {
                breaks.push(b);
            }
        }
        if let Some(last) = breaks.last_mut() {
            *last = Dual::constant(1.0);
        }
        for w in breaks.windows(2) {
            let (va, vb) = (w[0], w[1]);
            if vb.val - va.val <= 1e-9 {
                continue;
            }
            let vm = 0.5 * (va.val + vb.val);
            let mut sd = Vec::with_capacity(k);
            let mut sp = Vec::with_capacity(k);
            let mut role_out = String::new();
            for si in 0..k {
                let (sa, sb, seg, role) = sec_ivs[si]
                    .iter()
                    .find(|(a, b, _, _)| vm >= a.val - 1e-12 && vm <= b.val + 1e-12)
                    .unwrap_or(&sec_ivs[si][0]);
                if si == 0 {
                    role_out = role.clone();
                }
                let span_raw = *sb - *sa;
                let span = if span_raw.val > 1e-30 { span_raw } else { Dual::constant(1e-30) };
                let f0_r = (va - *sa) / span;
                let f1_r = (vb - *sa) / span;
                let f0 = Dual { val: f0_r.val.clamp(0.0, 1.0), deriv: f0_r.deriv };
                let f1 = Dual { val: f1_r.val.clamp(0.0, 1.0), deriv: f1_r.deriv };
                let trimmed = seg.trim_dual(f0, f1);
                sd.push(DualLoftPatchStation { frame: frames_d[si], seg: trimmed, u: us[si] });
                sp.push(LoftPatchStation { frame: frames_p[si], seg: trimmed.primal(), u: us[si].val });
            }
            patch_specs.push((sd, sp, role_out));
        }
    }

    let mut out = DualSolidPatches::default();
    for (sd, sp, role) in patch_specs {
        let dl = DualLoft3::new(sd, sp, interp, false)?;
        for (si, st) in dl.stations.iter().enumerate() {
            let zero = Dual::constant(0.0);
            if si == 0 || si + 1 == k {
                for vv in [0.0, 1.0] {
                    let c2 = st.seg.eval_dual(Dual::constant(vv));
                    let wp = st.frame.apply([c2[0], c2[1], zero]);
                    out.hints.push(([wp[0].val, wp[1].val, wp[2].val], [wp[0].deriv, wp[1].deriv, wp[2].deriv]));
                }
            }
        }
        out.patches.push(DualPatchSurface { surface: Arc::new(dl), role: format!("side:{role}") });
    }
    let f_start = frames_d[0];
    let f_end = frames_d[k - 1];
    let n_start = dual_mul3([f_start.m[0][2], f_start.m[1][2], f_start.m[2][2]], Dual::constant(-1.0));
    let n_end = [f_end.m[0][2], f_end.m[1][2], f_end.m[2][2]];
    out.patches.push(DualPatchSurface {
        surface: Arc::new(DualPlane3::from_point_normal(f_start.t, n_start)),
        role: "start".to_string(),
    });
    out.patches.push(DualPatchSurface {
        surface: Arc::new(DualPlane3::from_point_normal(f_end.t, n_end)),
        role: "end".to_string(),
    });
    Some(out)
}

// ============================================================================
// 8. Unit Tests (Bishop Frame, Surface3 Invariants < 1e-12, Discretization)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface3::TaggedPlc;

    fn verify_surface_invariants(surf: &dyn Surface3, uv: [f64; 2], offset: f64, eps: f64) {
        let p0 = surf.eval(uv);
        let h0 = surf.project(p0);
        assert!(h0.dist < 1e-12, "{} on-surface dist={}", surf.kind_name(), h0.dist);
        assert!(norm3(sub3(h0.p, p0)) < 1e-12, "{} on-surface proj mismatch", surf.kind_name());
        assert!((norm3(h0.n) - 1.0).abs() < 1e-12, "{} unit normal", surf.kind_name());

        let p_back = surf.eval(h0.uv);
        assert!(norm3(sub3(p_back, h0.p)) < 1e-12, "{} uv roundtrip", surf.kind_name());

        // Idempotent re-projection < 1e-12
        let h_idem = surf.project(h0.p);
        assert!(norm3(sub3(h_idem.p, h0.p)) < 1e-12, "{} idempotent project", surf.kind_name());

        let p_off = add3(p0, mul3(h0.n, offset));
        let h_off = surf.project(p_off);
        assert!(
            (h_off.dist - offset.abs()).abs() < 1e-10,
            "{} offset dist {} vs {}",
            surf.kind_name(),
            h_off.dist,
            offset.abs()
        );
        assert!(norm3(sub3(h_off.p, p0)) < 1e-10, "{} offset proj", surf.kind_name());
        assert!(
            (surf.signed_distance(p_off) - offset).abs() < 1e-10,
            "{} signed_distance {} vs {}",
            surf.kind_name(),
            surf.signed_distance(p_off),
            offset
        );
        assert!(norm3(sub3(surf.normal(p_off), h0.n)) < 1e-10, "{} normal()", surf.kind_name());

        let tu = sub3(surf.eval([uv[0] + eps, uv[1]]), surf.eval([uv[0] - eps, uv[1]]));
        let tv = sub3(surf.eval([uv[0], uv[1] + eps]), surf.eval([uv[0], uv[1] - eps]));
        let dp = sub3(p_off, h_off.p);
        if norm3(tu) > 1e-12 {
            assert!(dot3(unit3(tu), unit3(dp)).abs() < 1e-6, "{} tangent u orthog", surf.kind_name());
        }
        if norm3(tv) > 1e-12 {
            assert!(dot3(unit3(tv), unit3(dp)).abs() < 1e-6, "{} tangent v orthog", surf.kind_name());
        }
    }

    fn verify_watertight(ds: &DiscretizedSolid) {
        use crate::surface3::{FaceId, PlcTri, SurfaceId};
        let mut tris = Vec::new();
        for (pi, p) in ds.patches.iter().enumerate() {
            for &v in &p.tris {
                tris.push(PlcTri {
                    v,
                    face_id: FaceId(pi as u32),
                    surface_id: SurfaceId(pi as u32),
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                });
            }
        }
        let plc = TaggedPlc { verts: ds.verts.clone(), tris, creases: vec![], corners: vec![] };
        plc.watertight_check().expect("discretized solid must be watertight");
    }

    #[test]
    fn bishop_frame_vertical_launch_and_zero_twist() {
        // Vertical 3D wirebond arch: launches vertically along +Z, arches across X-Y, lands vertically along -Z
        let spine = Spine3::Segs(vec![SpineSeg3::CubicBezier {
            p0: [0.0, 0.0, 0.0],
            p1: [0.0, 0.0, 2.0],
            p2: [3.0, 1.5, 2.0],
            p3: [3.0, 1.5, 0.0],
        }]);
        let bishop = BishopSpine::from_spine(&spine, None).unwrap();
        let mut prev = bishop.eval(0.0);
        for k in 1..=200 {
            let f = bishop.eval((k as f64) / 200.0);
            assert!((norm3(f.u) - 1.0).abs() < 1e-13);
            assert!((norm3(f.v) - 1.0).abs() < 1e-13);
            assert!((norm3(f.t) - 1.0).abs() < 1e-13);
            assert!(dot3(f.u, f.v).abs() < 1e-13);
            assert!(norm3(sub3(cross3(f.u, f.v), f.t)) < 1e-13);
            // Zero twist condition relative to parallel transport across step
            let u_tr = minimal_rotate(prev.t, f.t, prev.u);
            let twist_approx = dot3(sub3(f.u, u_tr), f.v);
            assert!(twist_approx.abs() < 1e-7, "unexpected frame twist: {twist_approx}");
            prev = f;
        }
    }

    #[test]
    fn sweep3_surface_invariants_on_line_arc_and_3d_bezier() {
        let seg_line = ProfileSeg2::Line { p0: [-0.2, -0.1], p1: [0.2, -0.1] };
        let seg_arc = ProfileSeg2::Arc { c: [0.0, 0.0], r: 0.15, a0: 0.0, sweep: TAU };

        let bez_spine = Spine3::Segs(vec![SpineSeg3::CubicBezier {
            p0: [0.0, 0.0, 0.0],
            p1: [0.0, 0.0, 1.8],
            p2: [2.5, 1.0, 1.8],
            p3: [2.5, 1.0, 0.0],
        }]);
        let s_line = Sweep3::new(bez_spine.clone(), seg_line, Some([0.0, 1.0, 0.0]), false).unwrap();
        let s_arc = Sweep3::new(bez_spine, seg_arc, Some([0.0, 1.0, 0.0]), false).unwrap();

        verify_surface_invariants(&s_line, [0.37, 0.62], 0.05, 1e-5);
        verify_surface_invariants(&s_line, [0.81, 0.25], -0.04, 1e-5);
        verify_surface_invariants(&s_arc, [0.43, 0.71], 0.03, 1e-5);
        verify_surface_invariants(&s_arc, [0.19, 0.35], -0.03, 1e-5);
        assert!(s_arc.min_radius_of_curvature().is_some());

        // Composite Line -> Arc -> Line G1 bend
        let arc_spine = Spine3::Segs(vec![
            SpineSeg3::Line { p0: [0.0, 0.0, 0.0], p1: [1.0, 0.0, 0.0] },
            SpineSeg3::arc_from_points([1.0, 1.5, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], std::f64::consts::FRAC_PI_2)
                .unwrap(),
            SpineSeg3::Line { p0: [2.5, 1.5, 0.0], p1: [2.5, 3.0, 0.0] },
        ]);
        let s_bend = Sweep3::new(arc_spine, seg_line, Some([0.0, 0.0, 1.0]), false).unwrap();
        verify_surface_invariants(&s_bend, [0.55, 0.4], 0.04, 1e-5);
    }

    #[test]
    fn loft3_surface_invariants_and_c2_continuity() {
        let stations = vec![
            LoftPatchStation {
                frame: Pose3::from_axis([0.0, 0.0, 0.0], 1),
                seg: ProfileSeg2::Line { p0: [-1.0, 0.0], p1: [1.0, 0.0] },
                u: 0.0,
            },
            LoftPatchStation {
                frame: Pose3::from_axis([0.0, 2.0, 0.0], 1),
                seg: ProfileSeg2::Line { p0: [-0.6, 0.1], p1: [0.6, 0.1] },
                u: 0.5,
            },
            LoftPatchStation {
                frame: Pose3::from_axis([0.0, 4.0, 0.0], 1),
                seg: ProfileSeg2::Line { p0: [-0.25, 0.0], p1: [0.25, 0.0] },
                u: 1.0,
            },
        ];
        for interp in [LoftInterp::CatmullRom, LoftInterp::CubicSplineC2, LoftInterp::SmoothStepC2] {
            let loft = Loft3::new(stations.clone(), interp, false).unwrap();
            verify_surface_invariants(&loft, [0.35, 0.45], 0.05, 1e-5);
            verify_surface_invariants(&loft, [0.72, 0.65], -0.05, 1e-5);

            if interp == LoftInterp::CubicSplineC2 {
                // Verify C2 continuous tangent & curvature across interior knot u = 0.5
                let eps = 1e-6;
                let em = loft.eval_deriv(0.5 - eps, 0.4, false);
                let ep = loft.eval_deriv(0.5 + eps, 0.4, false);
                assert!(norm3(sub3(em.su, ep.su)) < 1e-5);
                assert!(norm3(sub3(em.suu, ep.suu)) < 1e-4);
            }
        }
    }

    #[test]
    fn sweep_and_loft_solids_discretize_watertight() {
        let solid = SweepSolid {
            spine: Spine3::Segs(vec![SpineSeg3::CubicBezier {
                p0: [-2.0, 0.0, 0.0],
                p1: [-2.0, 0.0, 1.5],
                p2: [2.0, 0.0, 1.5],
                p3: [2.0, 0.0, 0.0],
            }]),
            shape: LShape::Rect { lo: [-0.3, -0.1], hi: [0.3, 0.1] },
            xf: Xf2::ID,
            up: Some([0.0, 0.0, 1.0]),
            closed: false,
        };
        solid.validate().unwrap();
        let ds = solid.discretize(&Pose3::ID, 0.02).unwrap();
        verify_watertight(&ds);

        let loft = LoftedSolid {
            sections: vec![
                LoftSectionData {
                    shape: LShape::Rect { lo: [-1.0, 0.0], hi: [1.0, 0.22] },
                    xf: Xf2::ID,
                    origin: [0.0, 0.0, 0.0],
                    normal: None,
                    up: None,
                },
                LoftSectionData {
                    shape: LShape::Rounded { lo: [-0.5, 0.0], hi: [0.5, 0.22], r: 0.05 },
                    xf: Xf2::ID,
                    origin: [0.0, 2.5, 0.0],
                    normal: None,
                    up: None,
                },
                LoftSectionData {
                    shape: LShape::Circle { c: [0.0, 0.11], r: 0.15 },
                    xf: Xf2::ID,
                    origin: [0.0, 5.0, 0.0],
                    normal: None,
                    up: None,
                },
            ],
            axis: Some(Axis::Y),
            interp: LoftInterp::CubicSplineC2,
        };
        let dl = loft.discretize(&Pose3::ID, 0.01).unwrap();
        verify_watertight(&dl);
    }
}
