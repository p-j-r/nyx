// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analytic 3D crease curves (`Curve3`, `CreaseGeom`, line & conics) and coupled 2-surface Newton
//! projection (`project_transverse_pair`) plus 3-surface corner snapping (`snap_three_surface_corner`).

use crate::math::*;
use crate::surface3::{CurveHit3, Surface3};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

/// Precomputed 16-point Gauss-Legendre nodes and weights on `[-1, 1]`.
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

/// Exact 3D parametric curve oracle on domain `[t0, t1]`.
pub trait Curve3: Send + Sync + std::fmt::Debug {
    fn kind_name(&self) -> &'static str;
    fn eval(&self, t: f64) -> V3;
    fn tangent(&self, t: f64) -> V3;
    fn curvature(&self, t: f64) -> f64;
    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3;
    fn chord_deviation(&self, ta: f64, tb: f64) -> f64;
    fn length(&self, t_range: (f64, f64)) -> f64;
    fn as_any(&self) -> &dyn std::any::Any;
}

/// Infinite 3D line `eval(t) = p0 + t * dir` (with normalized `dir`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line3 {
    pub p0: V3,
    pub dir: V3,
}

impl Line3 {
    pub fn new(p0: V3, dir: V3) -> Self {
        let d = unit3(dir);
        Self { p0, dir: if norm3(d) > 0.0 { d } else { [1.0, 0.0, 0.0] } }
    }
}

impl Curve3 for Line3 {
    fn kind_name(&self) -> &'static str {
        "line"
    }

    fn eval(&self, t: f64) -> V3 {
        add3(self.p0, mul3(self.dir, t))
    }

    fn tangent(&self, _t: f64) -> V3 {
        let n = norm3(self.dir);
        if n > 0.0 { mul3(self.dir, 1.0 / n) } else { [1.0, 0.0, 0.0] }
    }

    fn curvature(&self, _t: f64) -> f64 {
        0.0
    }

    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3 {
        let (lo, hi) = sorted_range(t_range);
        let d2 = dot3(self.dir, self.dir);
        let t_raw = if d2 > 0.0 { dot3(sub3(p, self.p0), self.dir) / d2 } else { 0.0 };
        let t = t_raw.clamp(lo, hi);
        let q = self.eval(t);
        CurveHit3 { p: q, tangent: self.tangent(t), curvature: 0.0, t, dist: norm3(sub3(p, q)) }
    }

    fn chord_deviation(&self, _ta: f64, _tb: f64) -> f64 {
        0.0
    }

    fn length(&self, t_range: (f64, f64)) -> f64 {
        (t_range.1 - t_range.0).abs() * norm3(self.dir)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// World-frame 3D circle `eval(t) = center + r * (cos(t) * u + sin(t) * v)` with orthonormal `(u, v)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle3 {
    pub center: V3,
    pub u: V3,
    pub v: V3,
    pub r: f64,
}

impl Circle3 {
    pub fn new(center: V3, u: V3, v: V3, r: f64) -> Self {
        let uu = unit3(u);
        let v_orth = sub3(v, mul3(uu, dot3(v, uu)));
        let vv = unit3(v_orth);
        Self { center, u: uu, v: vv, r }
    }
}

impl Curve3 for Circle3 {
    fn kind_name(&self) -> &'static str {
        "circle"
    }

    fn eval(&self, t: f64) -> V3 {
        let (s, c) = t.sin_cos();
        add3(self.center, add3(mul3(self.u, self.r * c), mul3(self.v, self.r * s)))
    }

    fn tangent(&self, t: f64) -> V3 {
        let (s, c) = t.sin_cos();
        let d = add3(mul3(self.u, -s), mul3(self.v, c));
        let n = norm3(d);
        if n > 0.0 { mul3(d, 1.0 / n) } else { self.v }
    }

    fn curvature(&self, _t: f64) -> f64 {
        let ra = self.r.abs();
        if ra > 0.0 { 1.0 / ra } else { 0.0 }
    }

    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3 {
        let (lo, hi) = sorted_range(t_range);
        let d = sub3(p, self.center);
        let (qx, qy) = (dot3(d, self.u), dot3(d, self.v));
        let theta = if qx == 0.0 && qy == 0.0 { lo } else { qy.atan2(qx) };
        let span = hi - lo;
        let t = if span >= TAU - 1e-12 {
            wrap_from(theta, lo)
        } else {
            let mut best_t = lo;
            let mut best_d2 = dist3_sq(p, self.eval(lo));
            let d2_hi = dist3_sq(p, self.eval(hi));
            if d2_hi < best_d2 {
                best_d2 = d2_hi;
                best_t = hi;
            }
            let cand = wrap_from(theta, lo);
            if cand <= hi {
                let d2_c = dist3_sq(p, self.eval(cand));
                if d2_c < best_d2 {
                    best_t = cand;
                }
            }
            best_t
        };
        let q = self.eval(t);
        CurveHit3 {
            p: q,
            tangent: self.tangent(t),
            curvature: self.curvature(t),
            t,
            dist: norm3(sub3(p, q)),
        }
    }

    fn chord_deviation(&self, ta: f64, tb: f64) -> f64 {
        let dt = (tb - ta).abs();
        if dt >= TAU {
            2.0 * self.r.abs()
        } else {
            self.r.abs() * (1.0 - (0.5 * dt).cos())
        }
    }

    fn length(&self, t_range: (f64, f64)) -> f64 {
        self.r.abs() * (t_range.1 - t_range.0).abs()
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// World-frame 3D ellipse `eval(t) = center + a * cos(t) * u + b * sin(t) * v` with orthonormal `(u, v)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse3 {
    pub center: V3,
    pub u: V3,
    pub v: V3,
    pub a: f64,
    pub b: f64,
}

impl Ellipse3 {
    fn deriv(&self, t: f64) -> V3 {
        let (s, c) = t.sin_cos();
        add3(mul3(self.u, -self.a * s), mul3(self.v, self.b * c))
    }

    /// Exact first-quadrant safeguarded Newton closest eccentric angle on `[0, TAU)`.
    fn closest_full_param(&self, qx: f64, qy: f64) -> f64 {
        let (a, b) = (self.a.abs(), self.b.abs());
        if (a - b).abs() <= 1e-14 * a.max(b) {
            return if qx == 0.0 && qy == 0.0 { 0.0 } else { qy.atan2(qx).rem_euclid(TAU) };
        }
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
            let g = |th: f64| -> (f64, f64) {
                let (s, co) = th.sin_cos();
                let val = diff2 * s * co + a * u * s - b * v * co;
                let der = diff2 * (co * co - s * s) + a * u * co + b * v * s;
                (val, der)
            };
            let mut lo = 0.0_f64;
            let mut hi = FRAC_PI_2;
            let mut th = (v / b).atan2(u / a).clamp(1e-12, FRAC_PI_2 - 1e-12);
            let scale = (a + b) * (a + b + u + v);
            for _ in 0..64 {
                let (val, der) = g(th);
                if val.abs() <= 1e-15 * scale || (hi - lo) <= 1e-15 {
                    break;
                }
                if val < 0.0 {
                    lo = th;
                } else {
                    hi = th;
                }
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
}

impl Curve3 for Ellipse3 {
    fn kind_name(&self) -> &'static str {
        "ellipse"
    }

    fn eval(&self, t: f64) -> V3 {
        let (s, c) = t.sin_cos();
        add3(self.center, add3(mul3(self.u, self.a * c), mul3(self.v, self.b * s)))
    }

    fn tangent(&self, t: f64) -> V3 {
        let d = self.deriv(t);
        let n = norm3(d);
        if n > 0.0 { mul3(d, 1.0 / n) } else { self.v }
    }

    fn curvature(&self, t: f64) -> f64 {
        let (s, c) = t.sin_cos();
        let q = self.a * self.a * s * s + self.b * self.b * c * c;
        if q <= 1e-60 { 0.0 } else { (self.a * self.b).abs() / (q * q.sqrt()) }
    }

    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3 {
        let (lo, hi) = sorted_range(t_range);
        let d = sub3(p, self.center);
        let (qx, qy) = (dot3(d, self.u), dot3(d, self.v));
        let t_glob = self.closest_full_param(qx, qy);
        let span = hi - lo;
        let t = if span >= TAU - 1e-12 {
            wrap_from(t_glob, lo)
        } else {
            let cand_glob = wrap_from(t_glob, lo);
            if cand_glob <= hi {
                cand_glob
            } else {
                // Global minimum lies outside `[lo, hi]`; check endpoints and any interior critical minimum.
                let mut best_t = lo;
                let mut best_d2 = dist3_sq(p, self.eval(lo));
                let d2_hi = dist3_sq(p, self.eval(hi));
                if d2_hi < best_d2 {
                    best_d2 = d2_hi;
                    best_t = hi;
                }
                let eval_fp = |th: f64| -> (f64, f64) {
                    let (s, c) = th.sin_cos();
                    let dx = self.a * c - qx;
                    let dy = self.b * s - qy;
                    let ddx = -self.a * s;
                    let ddy = self.b * c;
                    let d2x = -self.a * c;
                    let d2y = -self.b * s;
                    (dx * ddx + dy * ddy, ddx * ddx + ddy * ddy + dx * d2x + dy * d2y)
                };
                const N: usize = 32;
                let mut t0 = lo;
                let mut f0 = eval_fp(t0).0;
                for i in 1..=N {
                    let t1 = if i == N { hi } else { lo + span * (i as f64) / (N as f64) };
                    let f1 = eval_fp(t1).0;
                    if f0 <= 0.0 && f1 >= 0.0 {
                        let r = safeguarded_newton_root(t0, t1, eval_fp);
                        let d2 = dist3_sq(p, self.eval(r));
                        if d2 < best_d2 {
                            best_d2 = d2;
                            best_t = r;
                        }
                    }
                    t0 = t1;
                    f0 = f1;
                }
                best_t
            }
        };
        let q = self.eval(t);
        CurveHit3 {
            p: q,
            tangent: self.tangent(t),
            curvature: self.curvature(t),
            t,
            dist: norm3(sub3(p, q)),
        }
    }

    fn chord_deviation(&self, ta: f64, tb: f64) -> f64 {
        sampled_chord_deviation(|t| self.eval(t), ta, tb, 32)
    }

    fn length(&self, t_range: (f64, f64)) -> f64 {
        let (lo, hi) = sorted_range(t_range);
        if hi <= lo {
            return 0.0;
        }
        adaptive_gl16_arc_length(|t| norm3(self.deriv(t)), lo, hi, 8)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// World-frame 3D parabola `eval(t) = vertex + focal * t^2 * u + 2 * focal * t * v` with orthonormal `(u, v)` and `focal > 0`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parabola3 {
    pub vertex: V3,
    pub u: V3,
    pub v: V3,
    pub focal: f64,
}

impl Parabola3 {
    fn deriv(&self, t: f64) -> V3 {
        let f2 = 2.0 * self.focal;
        add3(mul3(self.u, f2 * t), mul3(self.v, f2))
    }

    /// Exact antiderivative of `2 * |focal| * sqrt(1 + t^2)` using odd symmetry for `t < 0`.
    fn arc_antideriv(&self, t: f64) -> f64 {
        let s = t.abs();
        let val = self.focal.abs() * (s * (1.0 + s * s).sqrt() + s.asinh());
        if t < 0.0 { -val } else { val }
    }
}

impl Curve3 for Parabola3 {
    fn kind_name(&self) -> &'static str {
        "parabola"
    }

    fn eval(&self, t: f64) -> V3 {
        add3(
            self.vertex,
            add3(mul3(self.u, self.focal * t * t), mul3(self.v, 2.0 * self.focal * t)),
        )
    }

    fn tangent(&self, t: f64) -> V3 {
        let d = self.deriv(t);
        let n = norm3(d);
        if n > 0.0 { mul3(d, 1.0 / n) } else { self.v }
    }

    fn curvature(&self, t: f64) -> f64 {
        let fa = self.focal.abs();
        if fa <= 1e-30 {
            0.0
        } else {
            let s = 1.0 + t * t;
            1.0 / (2.0 * fa * s * s.sqrt())
        }
    }

    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3 {
        let (lo, hi) = sorted_range(t_range);
        let d = sub3(p, self.vertex);
        let (x, y) = (dot3(d, self.u), dot3(d, self.v));
        let mut cands = [0.0_f64; 5];
        let mut n_cand = 0usize;
        if lo.is_finite() {
            cands[n_cand] = lo;
            n_cand += 1;
        }
        if hi.is_finite() {
            cands[n_cand] = hi;
            n_cand += 1;
        }
        if self.focal.abs() > 1e-30 {
            // Depressed cubic: t^3 + p_c * t + q_c = 0 where p_c = 2 - x / f, q_c = -y / f.
            let pc = 2.0 - x / self.focal;
            let qc = -y / self.focal;
            let roots = solve_depressed_cubic(pc, qc);
            for &r in &roots {
                if let Some(mut rv) = r {
                    // Polish root with up to 4 monotone Newton steps to eliminate cbrt/trig roundoff.
                    for _ in 0..4 {
                        let g = rv * rv * rv + pc * rv + qc;
                        let dg = 3.0 * rv * rv + pc;
                        if dg.abs() <= 1e-30 {
                            break;
                        }
                        let next = rv - g / dg;
                        let g_next = next * next * next + pc * next + qc;
                        if g_next.abs() <= g.abs() {
                            rv = next;
                        } else {
                            break;
                        }
                    }
                    cands[n_cand] = rv.clamp(lo, hi);
                    n_cand += 1;
                }
            }
        } else {
            cands[n_cand] = 0.0_f64.clamp(lo, hi);
            n_cand += 1;
        }

        let mut best_t = cands[0];
        let mut best_d2 = f64::INFINITY;
        for &tc in &cands[..n_cand] {
            let d2 = dist3_sq(p, self.eval(tc));
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = tc;
            }
        }
        let q = self.eval(best_t);
        CurveHit3 {
            p: q,
            tangent: self.tangent(best_t),
            curvature: self.curvature(best_t),
            t: best_t,
            dist: norm3(sub3(p, q)),
        }
    }

    fn chord_deviation(&self, ta: f64, tb: f64) -> f64 {
        sampled_chord_deviation(|t| self.eval(t), ta, tb, 32)
    }

    fn length(&self, t_range: (f64, f64)) -> f64 {
        let (lo, hi) = sorted_range(t_range);
        if hi <= lo {
            return 0.0;
        }
        if hi - lo < 0.1 * (1.0 + lo.abs().min(hi.abs())) {
            gl16_arc_length(|t| norm3(self.deriv(t)), lo, hi)
        } else {
            (self.arc_antideriv(hi) - self.arc_antideriv(lo)).abs()
        }
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// World-frame 3D hyperbola branch `eval(t) = center + branch * a * cosh(t) * u + b * sinh(t) * v`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hyperbola3 {
    pub center: V3,
    pub u: V3,
    pub v: V3,
    pub a: f64,
    pub b: f64,
    pub branch: f64,
}

impl Hyperbola3 {
    fn deriv(&self, t: f64) -> V3 {
        add3(
            mul3(self.u, self.branch * self.a * t.sinh()),
            mul3(self.v, self.b * t.cosh()),
        )
    }
}

impl Curve3 for Hyperbola3 {
    fn kind_name(&self) -> &'static str {
        "hyperbola"
    }

    fn eval(&self, t: f64) -> V3 {
        add3(
            self.center,
            add3(mul3(self.u, self.branch * self.a * t.cosh()), mul3(self.v, self.b * t.sinh())),
        )
    }

    fn tangent(&self, t: f64) -> V3 {
        let d = self.deriv(t);
        let n = norm3(d);
        if n > 0.0 { mul3(d, 1.0 / n) } else { self.v }
    }

    fn curvature(&self, t: f64) -> f64 {
        let (sh, ch) = (t.sinh(), t.cosh());
        let ax = self.branch * self.a;
        let q = ax * ax * sh * sh + self.b * self.b * ch * ch;
        if q <= 1e-60 {
            0.0
        } else {
            (ax.abs() * self.b.abs()) / (q * q.sqrt())
        }
    }

    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3 {
        let (lo, hi) = sorted_range(t_range);
        let d = sub3(p, self.center);
        let (px, py) = (dot3(d, self.u), dot3(d, self.v));
        let ax = self.branch * self.a;
        let ab2 = ax * ax + self.b * self.b;

        let scale = self.a.abs().min(self.b.abs()).max(1e-12);
        let t_est = ((px.abs() + py.abs()) / scale).asinh() + 4.0;
        let s_lo = if lo.is_finite() { lo } else { (-t_est).max(-40.0) };
        let s_hi = if hi.is_finite() { hi } else { t_est.min(40.0) };

        let eval_fp = |t: f64| -> (f64, f64) {
            let (sh, ch) = (t.sinh(), t.cosh());
            let fp = ab2 * sh * ch - ax * px * sh - self.b * py * ch;
            let fpp = ab2 * (ch * ch + sh * sh) - ax * px * ch - self.b * py * sh;
            (fp, fpp)
        };

        let mut best_t = s_lo.clamp(lo, hi);
        let mut best_d2 = dist3_sq(p, self.eval(best_t));
        let s_hi_c = s_hi.clamp(lo, hi);
        let d2_hi = dist3_sq(p, self.eval(s_hi_c));
        if d2_hi < best_d2 {
            best_d2 = d2_hi;
            best_t = s_hi_c;
        }

        if s_hi > s_lo {
            const N: usize = 32;
            let span = s_hi - s_lo;
            let mut t0 = s_lo;
            let mut f0 = eval_fp(t0).0;
            for i in 1..=N {
                let t1 = if i == N { s_hi } else { s_lo + span * (i as f64) / (N as f64) };
                let f1 = eval_fp(t1).0;
                if f0 <= 0.0 && f1 >= 0.0 {
                    let r = safeguarded_newton_root(t0, t1, eval_fp);
                    let d2 = dist3_sq(p, self.eval(r));
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_t = r;
                    }
                }
                t0 = t1;
                f0 = f1;
            }
        }

        let q = self.eval(best_t);
        CurveHit3 {
            p: q,
            tangent: self.tangent(best_t),
            curvature: self.curvature(best_t),
            t: best_t,
            dist: norm3(sub3(p, q)),
        }
    }

    fn chord_deviation(&self, ta: f64, tb: f64) -> f64 {
        sampled_chord_deviation(|t| self.eval(t), ta, tb, 32)
    }

    fn length(&self, t_range: (f64, f64)) -> f64 {
        let (lo, hi) = sorted_range(t_range);
        if hi <= lo {
            return 0.0;
        }
        adaptive_gl16_arc_length(|t| norm3(self.deriv(t)), lo, hi, 8)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Parametric branch evaluator for an exact DLLP quadric-pair intersection curve.
pub trait QuadricBranch: Send + Sync + std::fmt::Debug {
    /// Closed-form world position `p(t)` and unnormalized parametric derivative `dp/dt`.
    fn eval_and_deriv(&self, t: f64) -> (V3, V3);
    /// Characteristic world length scale `> 0` for scale-invariant Newton polish.
    fn scale(&self) -> f64;
    /// Optional exact algebraic curvature `kappa(p, unit_tangent)` from quadric Hessians.
    fn algebraic_curvature(&self, _p: V3, _tangent: V3) -> Option<f64> {
        None
    }
}

/// Exact DLLP quadric-pair intersection branch implementing `Curve3` with coupled 2-surface
/// Newton polish (`< 1e-15 * scale`), normal-cross tangents, exact quadric curvature,
/// 16-point Gauss-Legendre arc length, and safeguarded bracketed projection on `[t_lo, t_hi]`.
#[derive(Clone, Debug)]
pub struct QuadricCurve3 {
    pub surf_a: Arc<dyn Surface3>,
    pub surf_b: Arc<dyn Surface3>,
    pub branch: Arc<dyn QuadricBranch>,
}

impl QuadricCurve3 {
    pub fn new(surf_a: Arc<dyn Surface3>, surf_b: Arc<dyn Surface3>, branch: Arc<dyn QuadricBranch>) -> Self {
        Self { surf_a, surf_b, branch }
    }

    fn polish_point(&self, t: f64) -> (V3, V3, V3) {
        let (p0, dp0) = self.branch.eval_and_deriv(t);
        let scale = self.branch.scale().max(1e-30);
        let dp_norm = norm3(dp0);
        let tan_hint = if dp_norm > 1e-30 * scale {
            mul3(dp0, 1.0 / dp_norm)
        } else {
            [1.0, 0.0, 0.0]
        };
        let target_tol = (1e-15 * scale).max(1e-300);
        if let Some((q, tg)) =
            snap_to_surface_pair_scaled(self.surf_a.as_ref(), self.surf_b.as_ref(), p0, tan_hint, target_tol)
        {
            (q, tg, dp0)
        } else {
            (p0, tan_hint, dp0)
        }
    }

    fn refine_min_interval(&self, p: V3, mut t0: f64, mut t1: f64) -> f64 {
        let f_val = |t: f64| -> (f64, f64, f64) {
            let (q, dq) = self.branch.eval_and_deriv(t);
            let d = sub3(q, p);
            (dot3(d, dq), dot3(d, d), norm3(dq))
        };
        let mut x0 = t0;
        let mut x1 = t1;
        let (mut f0, d0, n0) = f_val(x0);
        let (mut f1, d1, n1) = f_val(x1);
        if f0 <= 0.0 && f1 >= 0.0 {
            if f0 == 0.0 {
                return t0;
            }
            if f1 == 0.0 {
                return t1;
            }
            let mut best_t = if f0.abs() / n0.max(1e-30) <= f1.abs() / n1.max(1e-30) { t0 } else { t1 };
            let mut best_g = (f0.abs() / n0.max(1e-30)).min(f1.abs() / n1.max(1e-30));
            let mut t = 0.5 * (t0 + t1);
            let mut prev_t = t0;
            let mut prev_f = f0;
            for _ in 0..48 {
                let (ft, _, nt) = f_val(t);
                let g = ft.abs() / nt.max(1e-30);
                if g < best_g {
                    best_g = g;
                    best_t = t;
                }
                if (t1 - t0) <= 1e-15 * (1.0 + t.abs()) || ft == 0.0 {
                    return t;
                }
                if ft <= 0.0 {
                    t0 = t;
                    f0 = ft;
                } else {
                    t1 = t;
                    f1 = ft;
                }
                let sec = if (ft - prev_f).abs() > 1e-300 {
                    t - ft * (t - prev_t) / (ft - prev_f)
                } else {
                    f64::NAN
                };
                prev_t = t;
                prev_f = ft;
                let _ = (f0, f1);
                t = if sec > t0 && sec < t1 { sec } else { 0.5 * (t0 + t1) };
            }
            return best_t;
        }
        let mut best_t = if d0 <= d1 { x0 } else { x1 };
        let best_d2 = d0.min(d1);
        // Golden-section fallback for any local minimum inside `[x0, x1]` without endpoint sign flip.
        const INV_PHI: f64 = 0.618_033_988_749_894_9;
        const INV_PHI2: f64 = 0.381_966_011_250_105_1;
        let mut c = x0 + INV_PHI2 * (x1 - x0);
        let mut d = x0 + INV_PHI * (x1 - x0);
        let mut fc = f_val(c).1;
        let mut fd = f_val(d).1;
        for _ in 0..56 {
            if (x1 - x0) <= 1e-15 * (1.0 + x0.abs().max(x1.abs())) {
                break;
            }
            if fc < fd {
                x1 = d;
                d = c;
                fd = fc;
                c = x0 + INV_PHI2 * (x1 - x0);
                fc = f_val(c).1;
            } else {
                x0 = c;
                c = d;
                fc = fd;
                d = x0 + INV_PHI * (x1 - x0);
                fd = f_val(d).1;
            }
        }
        let mid = 0.5 * (x0 + x1);
        let dm = f_val(mid).1;
        if dm < best_d2 { best_t = mid; }
        best_t
    }
}

impl Curve3 for QuadricCurve3 {
    fn kind_name(&self) -> &'static str {
        "quadric_curve"
    }

    fn eval(&self, t: f64) -> V3 {
        self.polish_point(t).0
    }

    fn tangent(&self, t: f64) -> V3 {
        self.polish_point(t).1
    }

    fn curvature(&self, t: f64) -> f64 {
        let (p, tg, _) = self.polish_point(t);
        if let Some(k) = self.branch.algebraic_curvature(p, tg) {
            if k.is_finite() {
                return k;
            }
        }
        let scale = self.branch.scale().max(1e-30);
        let h = 1e-5 * scale;
        let target_tol = (1e-15 * scale).max(1e-300);
        let p_a = sub3(p, mul3(tg, h));
        let p_b = add3(p, mul3(tg, h));
        if let (Some((qa, tga)), Some((qb, tgb))) = (
            snap_to_surface_pair_scaled(self.surf_a.as_ref(), self.surf_b.as_ref(), p_a, tg, target_tol),
            snap_to_surface_pair_scaled(self.surf_a.as_ref(), self.surf_b.as_ref(), p_b, tg, target_tol),
        ) {
            let ds = norm3(sub3(qb, qa));
            if ds > 1e-30 * scale {
                return norm3(sub3(tgb, tga)) / ds;
            }
        }
        0.0
    }

    fn project(&self, p: V3, t_range: (f64, f64)) -> CurveHit3 {
        let (lo, hi) = sorted_range(t_range);
        if !lo.is_finite() || !hi.is_finite() || hi <= lo {
            let t = if lo.is_finite() { lo } else { 0.0 };
            let (q, tg, _) = self.polish_point(t);
            let k = self.branch.algebraic_curvature(q, tg).unwrap_or_else(|| self.curvature(t));
            return CurveHit3 { p: q, tangent: tg, curvature: k, t, dist: norm3(sub3(p, q)) };
        }

        let mut best_t = lo;
        let mut best_d2 = dist3_sq(p, self.eval(lo));
        let d2_hi = dist3_sq(p, self.eval(hi));
        if d2_hi < best_d2 {
            best_d2 = d2_hi;
            best_t = hi;
        }

        const N: usize = 64;
        let span = hi - lo;
        let eval_raw = |t: f64| -> (f64, f64) {
            let (q, dq) = self.branch.eval_and_deriv(t);
            let d = sub3(q, p);
            (dot3(d, d), dot3(d, dq))
        };

        let mut ts = [0.0_f64; N + 1];
        let mut d2s = [0.0_f64; N + 1];
        let mut fps = [0.0_f64; N + 1];
        let mut min_idx = 0usize;
        for i in 0..=N {
            let ti = if i == N { hi } else { lo + span * (i as f64) / (N as f64) };
            let (d2, fp) = eval_raw(ti);
            ts[i] = ti;
            d2s[i] = d2;
            fps[i] = fp;
            if d2 < d2s[min_idx] {
                min_idx = i;
            }
        }

        for i in 0..N {
            if fps[i] <= 0.0 && fps[i + 1] >= 0.0 {
                let cand_t = self.refine_min_interval(p, ts[i], ts[i + 1]);
                let d2 = dist3_sq(p, self.eval(cand_t));
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_t = cand_t;
                }
            }
        }
        if min_idx > 0 && min_idx < N {
            let cand_t = self.refine_min_interval(p, ts[min_idx - 1], ts[min_idx + 1]);
            let d2 = dist3_sq(p, self.eval(cand_t));
            if d2 < best_d2 {
                best_t = cand_t;
            }
        }

        // Local safeguarded bisection/secant refinement on polished evaluation when `best_t` is strictly interior.
        if best_t > lo + 1e-13 * span && best_t < hi - 1e-13 * span {
            let eps = (1e-8 * span).max(1e-12);
            let mut a = (best_t - eps).max(lo);
            let mut b = (best_t + eps).min(hi);
            let g_eval = |t: f64| -> f64 {
                let (q, tg, _) = self.polish_point(t);
                dot3(sub3(q, p), tg)
            };
            let mut ga = g_eval(a);
            let mut gb = g_eval(b);
            if ga <= 0.0 && gb >= 0.0 && (gb - ga) > 1e-300 {
                let mut t_cur = best_t;
                let mut gc = g_eval(t_cur);
                let mut best_g = gc.abs();
                let mut prev_t = if gc < 0.0 { b } else { a };
                let mut prev_g = if gc < 0.0 { gb } else { ga };
                for _ in 0..16 {
                    if gc.abs() < best_g {
                        best_g = gc.abs();
                        best_t = t_cur;
                    }
                    if gc == 0.0 || (b - a) <= 1e-15 * (1.0 + t_cur.abs()) {
                        best_t = t_cur;
                        break;
                    }
                    if gc <= 0.0 {
                        a = t_cur;
                        ga = gc;
                    } else {
                        b = t_cur;
                        gb = gc;
                    }
                    let sec = if (gc - prev_g).abs() > 1e-300 {
                        t_cur - gc * (t_cur - prev_t) / (gc - prev_g)
                    } else {
                        f64::NAN
                    };
                    prev_t = t_cur;
                    prev_g = gc;
                    t_cur = if sec > a && sec < b { sec } else { 0.5 * (a + b) };
                    gc = g_eval(t_cur);
                }
                let _ = (ga, gb);
            }
        }

        let (q, tg, _) = self.polish_point(best_t);
        let k = self.branch.algebraic_curvature(q, tg).unwrap_or_else(|| self.curvature(best_t));
        CurveHit3 { p: q, tangent: tg, curvature: k, t: best_t, dist: norm3(sub3(p, q)) }
    }

    fn chord_deviation(&self, ta: f64, tb: f64) -> f64 {
        sampled_chord_deviation(|t| self.eval(t), ta, tb, 32)
    }

    fn length(&self, t_range: (f64, f64)) -> f64 {
        let (lo, hi) = sorted_range(t_range);
        if hi <= lo {
            return 0.0;
        }
        adaptive_gl16_arc_length(|t| norm3(self.branch.eval_and_deriv(t).1), lo, hi, 8)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Three-tier exact 3D crease carrier (`Analytic` conic/line, coupled 2-surface Newton intersection,
/// or polyline fallback).
#[derive(Clone, Debug)]
pub enum CreaseGeom {
    Analytic {
        curve: Arc<dyn Curve3>,
        t0: f64,
        t1: f64,
    },
    TransversePair {
        surf_a: Arc<dyn Surface3>,
        surf_b: Arc<dyn Surface3>,
        polyline: Vec<V3>,
    },
    Polyline(Vec<V3>),
}

impl CreaseGeom {
    /// Projects `p` onto this 3D crease carrier using exact analytic / coupled Newton / polyline math.
    pub fn project(&self, p: V3) -> CurveHit3 {
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => curve.project(p, (*t0, *t1)),
            CreaseGeom::TransversePair { surf_a, surf_b, polyline } => {
                project_transverse_pair(surf_a.as_ref(), surf_b.as_ref(), polyline, p)
            }
            CreaseGeom::Polyline(pts) => project_polyline(pts, p),
        }
    }

    /// Evaluates at normalized fraction `u01 in [0, 1]`.
    pub fn eval(&self, u01: f64) -> V3 {
        let u = u01.clamp(0.0, 1.0);
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => {
                let t = if u == 1.0 { *t1 } else { *t0 + u * (*t1 - *t0) };
                curve.eval(t)
            }
            CreaseGeom::TransversePair { surf_a, surf_b, polyline } => {
                let (seed, tan_hint) = eval_and_tan_polyline(polyline, u);
                if polyline.len() < 2 {
                    return seed;
                }
                snap_to_surface_pair(surf_a.as_ref(), surf_b.as_ref(), seed, tan_hint)
                    .map_or(seed, |(q, _)| q)
            }
            CreaseGeom::Polyline(pts) => eval_and_tan_polyline(pts, u).0,
        }
    }

    /// Unit tangent along increasing `u01` at normalized fraction `u01 in [0, 1]`.
    pub fn tangent(&self, u01: f64) -> V3 {
        let u = u01.clamp(0.0, 1.0);
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => {
                let t = if u == 1.0 { *t1 } else { *t0 + u * (*t1 - *t0) };
                let tg = curve.tangent(t);
                if *t1 < *t0 { mul3(tg, -1.0) } else { tg }
            }
            CreaseGeom::TransversePair { surf_a, surf_b, polyline } => {
                let (seed, tan_hint) = eval_and_tan_polyline(polyline, u);
                if polyline.len() < 2 {
                    return tan_hint;
                }
                snap_to_surface_pair(surf_a.as_ref(), surf_b.as_ref(), seed, tan_hint)
                    .map_or(tan_hint, |(_, tg)| tg)
            }
            CreaseGeom::Polyline(pts) => eval_and_tan_polyline(pts, u).1,
        }
    }

    /// Unsigned 3D curvature at normalized fraction `u01 in [0, 1]`.
    pub fn curvature(&self, u01: f64) -> f64 {
        let u = u01.clamp(0.0, 1.0);
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => {
                let t = if u == 1.0 { *t1 } else { *t0 + u * (*t1 - *t0) };
                curve.curvature(t)
            }
            CreaseGeom::TransversePair { surf_a, surf_b, polyline } => {
                if polyline.len() < 2 {
                    return 0.0;
                }
                let (seed, tan_hint) = eval_and_tan_polyline(polyline, u);
                let Some((q, tg)) = snap_to_surface_pair(surf_a.as_ref(), surf_b.as_ref(), seed, tan_hint) else {
                    return 0.0;
                };
                pair_curvature_at(surf_a.as_ref(), surf_b.as_ref(), q, tg, polyline_length(polyline), u)
            }
            CreaseGeom::Polyline(pts) => polyline_curvature_at(pts, u),
        }
    }

    /// Arc length of this crease edge.
    pub fn length(&self) -> f64 {
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => curve.length((*t0, *t1)),
            CreaseGeom::TransversePair { polyline, .. } => {
                let pts = self.discretize_transverse_default(polyline);
                polyline_length_from_pairs(&pts)
            }
            CreaseGeom::Polyline(pts) => polyline_length(pts),
        }
    }

    /// Minimum radius of curvature along this crease (`f64::INFINITY` for straight edges).
    pub fn min_radius_of_curvature(&self) -> f64 {
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => analytic_min_radius(curve.as_ref(), *t0, *t1),
            CreaseGeom::TransversePair { .. } => {
                let mut max_k = 0.0_f64;
                for i in 0..=32 {
                    max_k = max_k.max(self.curvature((i as f64) / 32.0));
                }
                if max_k > 1e-30 { 1.0 / max_k } else { f64::INFINITY }
            }
            CreaseGeom::Polyline(pts) => {
                if pts.len() < 3 {
                    return f64::INFINITY;
                }
                let mut max_k = 0.0_f64;
                for w in pts.windows(3) {
                    max_k = max_k.max(circumcircle_curvature(w[0], w[1], w[2]));
                }
                if max_k > 1e-30 { 1.0 / max_k } else { f64::INFINITY }
            }
        }
    }

    /// Chord deviation over normalized sub-interval `[u0, u1] in [0, 1]`.
    pub fn chord_deviation(&self, u0: f64, u1: f64) -> f64 {
        let a = u0.clamp(0.0, 1.0);
        let b = u1.clamp(0.0, 1.0);
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => {
                let ta = if a == 1.0 { *t1 } else { *t0 + a * (*t1 - *t0) };
                let tb = if b == 1.0 { *t1 } else { *t0 + b * (*t1 - *t0) };
                curve.chord_deviation(ta, tb)
            }
            CreaseGeom::TransversePair { .. } => sampled_chord_deviation(|u| self.eval(u), a, b, 16),
            CreaseGeom::Polyline(pts) => {
                if pts.len() < 3 {
                    return 0.0;
                }
                let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
                let pa = self.eval(lo);
                let pb = self.eval(hi);
                let mut worst = sampled_chord_deviation(|u| self.eval(u), lo, hi, 16);
                let cum = polyline_arc_fractions(pts);
                for (i, &u_v) in cum.iter().enumerate() {
                    if u_v > lo && u_v < hi {
                        worst = worst.max(point_segment_dist3(pts[i], pa, pb));
                    }
                }
                worst
            }
        }
    }

    /// Deterministic `(u, p)` discretization (`u` in `[0, 1]`, endpoints `0.0` and `1.0` exact)
    /// satisfying chord deviation `<= max_dev` and chord length `<= max_len`.
    pub fn discretize(&self, max_dev: f64, max_len: f64) -> Vec<(f64, V3)> {
        let eff_len = if max_len > 0.0 && max_len.is_finite() { max_len } else { f64::INFINITY };
        let eff_dev = if max_dev > 0.0 && max_dev.is_finite() { max_dev } else { f64::INFINITY };
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => {
                discretize_analytic(curve.as_ref(), *t0, *t1, eff_dev, eff_len)
            }
            CreaseGeom::TransversePair { polyline, .. } => {
                if polyline.is_empty() {
                    return Vec::new();
                }
                if polyline.len() == 1 {
                    let q = self.eval(0.0);
                    return vec![(0.0, q), (1.0, q)];
                }
                let mut us = polyline_arc_fractions(polyline);
                if us.len() < 9 {
                    us = (0..=8).map(|i| (i as f64) / 8.0).collect();
                }
                us[0] = 0.0;
                *us.last_mut().unwrap() = 1.0;
                let mut pts: Vec<V3> = us.iter().map(|&u| self.eval(u)).collect();
                let mut k = 0usize;
                while k + 1 < us.len() && us.len() < 50_000 {
                    let seg_len = norm3(sub3(pts[k + 1], pts[k]));
                    let u_mid = 0.5 * (us[k] + us[k + 1]);
                    let p_mid = self.eval(u_mid);
                    let dev = point_segment_dist3(p_mid, pts[k], pts[k + 1]);
                    if dev > eff_dev || seg_len > eff_len {
                        us.insert(k + 1, u_mid);
                        pts.insert(k + 1, p_mid);
                    } else {
                        k += 1;
                    }
                }
                us.into_iter().zip(pts).collect()
            }
            CreaseGeom::Polyline(pts) => {
                if pts.is_empty() {
                    return Vec::new();
                }
                if pts.len() == 1 {
                    return vec![(0.0, pts[0]), (1.0, pts[0])];
                }
                let fracs = polyline_arc_fractions(pts);
                let mut out = Vec::with_capacity(pts.len());
                out.push((0.0, pts[0]));
                for i in 0..(pts.len() - 1) {
                    let seg = norm3(sub3(pts[i + 1], pts[i]));
                    let n = if eff_len.is_finite() {
                        (seg / eff_len).ceil().clamp(1.0, 10_000.0) as usize
                    } else {
                        1
                    };
                    let u0 = fracs[i];
                    let u1 = fracs[i + 1];
                    for s in 1..=n {
                        let a = (s as f64) / (n as f64);
                        let is_last = i + 1 == pts.len() - 1 && s == n;
                        let u = if is_last { 1.0 } else { u0 + a * (u1 - u0) };
                        let p = if s == n {
                            pts[i + 1]
                        } else {
                            add3(pts[i], mul3(sub3(pts[i + 1], pts[i]), a))
                        };
                        out.push((u, p));
                    }
                }
                out
            }
        }
    }

    /// Exact start and end points of this crease edge.
    pub fn endpoints(&self) -> (V3, V3) {
        match self {
            CreaseGeom::Analytic { curve, t0, t1 } => (curve.eval(*t0), curve.eval(*t1)),
            CreaseGeom::TransversePair { .. } => (self.eval(0.0), self.eval(1.0)),
            CreaseGeom::Polyline(pts) => match (pts.first(), pts.last()) {
                (Some(&a), Some(&b)) => (a, b),
                _ => ([0.0; 3], [0.0; 3]),
            },
        }
    }

    fn discretize_transverse_default(&self, polyline: &[V3]) -> Vec<(f64, V3)> {
        if polyline.len() < 2 {
            return polyline.iter().enumerate().map(|(i, &p)| (i as f64, p)).collect();
        }
        let n = (polyline.len() - 1).clamp(16, 1024);
        (0..=n)
            .map(|i| {
                let u = if i == n { 1.0 } else { (i as f64) / (n as f64) };
                (u, self.eval(u))
            })
            .collect()
    }
}

/// Projects `p` onto the transverse intersection of `surf_a` and `surf_b`, seeded from `polyline`.
pub fn project_transverse_pair(
    surf_a: &dyn Surface3,
    surf_b: &dyn Surface3,
    polyline: &[V3],
    p: V3,
) -> CurveHit3 {
    let poly_hit = project_polyline(polyline, p);
    if polyline.len() < 2 {
        return poly_hit;
    }
    let Some((mut q, mut tg)) = snap_to_surface_pair(surf_a, surf_b, poly_hit.p, poly_hit.tangent) else {
        return poly_hit;
    };

    let total_len = polyline_length(polyline);
    let closed = total_len > 0.0
        && norm3(sub3(*polyline.first().unwrap(), *polyline.last().unwrap())) <= 1e-9 * total_len;
    let is_interior = closed || (poly_hit.t > 1e-9 && poly_hit.t < 1.0 - 1e-9);

    // Slide along the exact intersection tangent to minimize ||p - q|| on the curve.
    if is_interior {
        let max_slide = total_len.max(norm3(sub3(p, q))).max(1e-6);
        let mut prev_state: Option<(f64, f64)> = None; // (last_signed_ds, prev_g)
        for _ in 0..24 {
            let diff = sub3(p, q);
            let dist = norm3(diff);
            let g = dot3(diff, tg);
            if g.abs() <= 1e-13 * (1.0 + dist) {
                break;
            }
            let raw_step = if let Some((last_ds, prev_g)) = prev_state {
                let dg = g - prev_g;
                if last_ds.abs() > 1e-15 && (dg / last_ds) < -0.05 {
                    -g / (dg / last_ds)
                } else {
                    g
                }
            } else {
                g
            };
            let step = raw_step.clamp(-0.5 * max_slide, 0.5 * max_slide);
            let mut alpha = 1.0;
            let mut improved = false;
            for _ in 0..10 {
                let ds = alpha * step;
                let trial = add3(q, mul3(tg, ds));
                if let Some((q_next, tg_next)) = snap_to_surface_pair(surf_a, surf_b, trial, tg) {
                    if dist3_sq(p, q_next) < dist3_sq(p, q) {
                        prev_state = Some((ds, g));
                        q = q_next;
                        tg = tg_next;
                        improved = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !improved {
                break;
            }
        }
    }

    let t_norm = project_polyline(polyline, q).t;
    let curvature = pair_curvature_at(surf_a, surf_b, q, tg, total_len, t_norm);
    CurveHit3 { p: q, tangent: tg, curvature, t: t_norm, dist: norm3(sub3(p, q)) }
}

/// Snaps `seed` onto the 3-surface corner intersection of `(sa, sb, sc)` via damped partial-pivoted
/// Newton iteration, rejecting nearly linearly dependent normals or divergence far outside `tol * 1e6`.
pub fn snap_three_surface_corner(
    sa: &dyn Surface3,
    sb: &dyn Surface3,
    sc: &dyn Surface3,
    seed: V3,
    tol: f64,
) -> Option<V3> {
    let tol_eff = if tol > 0.0 && tol.is_finite() { tol } else { 1e-9 };
    let max_disp = tol_eff * 1e7; // generous factor beyond tol*1e6 to accept coarse mesh seeds while blocking runaway divergence

    let mut x = seed;
    let eval_res = |pt: V3| -> [f64; 3] {
        [sa.signed_distance(pt), sb.signed_distance(pt), sc.signed_distance(pt)]
    };

    for _ in 0..16 {
        let r = eval_res(x);
        let err = r[0].abs().max(r[1].abs()).max(r[2].abs());
        if !err.is_finite() {
            return None;
        }
        if err < 1e-13 {
            return (norm3(sub3(x, seed)) <= max_disp).then_some(x);
        }

        let na = sa.normal(x);
        let nb = sb.normal(x);
        let nc = sc.normal(x);
        let det = dot3(na, cross3(nb, nc));
        if !det.is_finite() || det.abs() < 1e-8 {
            return None;
        }

        let dx = solve_3x3([na, nb, nc], [-r[0], -r[1], -r[2]])?;
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        for _ in 0..8 {
            let cand = add3(x, mul3(dx, alpha));
            if norm3(sub3(cand, seed)) <= max_disp {
                let rc = eval_res(cand);
                let err_c = rc[0].abs().max(rc[1].abs()).max(rc[2].abs());
                if err_c.is_finite() && err_c < err {
                    x = cand;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let r = eval_res(x);
    let err = r[0].abs().max(r[1].abs()).max(r[2].abs());
    if err.is_finite() && err < 1e-12 && norm3(sub3(x, seed)) <= max_disp {
        Some(x)
    } else {
        None
    }
}

// ---- Internal Helpers -------------------------------------------------------------------------------------

/// Coupled 2-surface Newton step enforcing `dot(na, dx) = -sda`, `dot(nb, dx) = -sdb`, `dot(tg, dx) = 0`.
fn snap_to_surface_pair(
    surf_a: &dyn Surface3,
    surf_b: &dyn Surface3,
    seed: V3,
    tan_hint: V3,
) -> Option<(V3, V3)> {
    snap_to_surface_pair_scaled(surf_a, surf_b, seed, tan_hint, 1e-13)
}

fn snap_to_surface_pair_scaled(
    surf_a: &dyn Surface3,
    surf_b: &dyn Surface3,
    seed: V3,
    tan_hint: V3,
    target_tol: f64,
) -> Option<(V3, V3)> {
    let mut x = seed;
    let mut best_x = seed;
    let mut best_err = surf_a.signed_distance(seed).abs().max(surf_b.signed_distance(seed).abs());
    let mut best_tg = tan_hint;

    for _ in 0..20 {
        let sda = surf_a.signed_distance(x);
        let sdb = surf_b.signed_distance(x);
        let err = sda.abs().max(sdb.abs());
        if !err.is_finite() {
            break;
        }
        let na = surf_a.normal(x);
        let nb = surf_b.normal(x);
        let cross = cross3(na, nb);
        let sin_ang = norm3(cross);
        if sin_ang < 1e-10 {
            break;
        }
        let mut tg = mul3(cross, 1.0 / sin_ang);
        if dot3(tg, best_tg) < 0.0 {
            tg = mul3(tg, -1.0);
        }
        if err <= best_err {
            best_err = err;
            best_x = x;
            best_tg = tg;
        }
        if err <= target_tol {
            return Some((x, tg));
        }
        let Some(dx) = solve_3x3([na, nb, tg], [-sda, -sdb, 0.0]) else {
            break;
        };
        let mut alpha = 1.0_f64;
        let mut improved = false;
        for _ in 0..6 {
            let cand = add3(x, mul3(dx, alpha));
            let err_c = surf_a.signed_distance(cand).abs().max(surf_b.signed_distance(cand).abs());
            if err_c.is_finite() && err_c < err {
                x = cand;
                improved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !improved {
            break;
        }
    }

    if best_err.is_finite() {
        let na = surf_a.normal(best_x);
        let nb = surf_b.normal(best_x);
        let cross = cross3(na, nb);
        let sin_ang = norm3(cross);
        if sin_ang >= 1e-10 {
            let mut tg = mul3(cross, 1.0 / sin_ang);
            if dot3(tg, best_tg) < 0.0 {
                tg = mul3(tg, -1.0);
            }
            return Some((best_x, tg));
        }
    }
    None
}

fn pair_curvature_at(
    surf_a: &dyn Surface3,
    surf_b: &dyn Surface3,
    q: V3,
    tg: V3,
    total_len: f64,
    u01: f64,
) -> f64 {
    let h = (1e-5 * total_len.max(1.0)).clamp(1e-7, 1e-3);
    let (p_a, p_b) = if u01 < 0.01 {
        (q, add3(q, mul3(tg, h)))
    } else if u01 > 0.99 {
        (sub3(q, mul3(tg, h)), q)
    } else {
        (sub3(q, mul3(tg, h)), add3(q, mul3(tg, h)))
    };
    let (Some((qa, tga)), Some((qb, tgb))) = (
        snap_to_surface_pair(surf_a, surf_b, p_a, tg),
        snap_to_surface_pair(surf_a, surf_b, p_b, tg),
    ) else {
        return 0.0;
    };
    let ds = norm3(sub3(qb, qa));
    if ds <= 1e-15 { 0.0 } else { norm3(sub3(tgb, tga)) / ds }
}

/// Solves a 3x3 linear system `a * x = b` via Gaussian elimination with partial pivoting.
pub(crate) fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for (row, rdata) in a.iter().enumerate().skip(col + 1) {
            let v = rdata[col].abs();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if !best.is_finite() || best <= 1e-14 {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let inv = 1.0 / a[col][col];
        let pivot_row = a[col];
        for r in (col + 1)..3 {
            let f = a[r][col] * inv;
            if f != 0.0 {
                for (dst, &src) in a[r][col..3].iter_mut().zip(&pivot_row[col..3]) {
                    *dst -= f * src;
                }
                b[r] -= f * b[col];
            }
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut sum = b[i];
        for j in (i + 1)..3 {
            sum -= a[i][j] * x[j];
        }
        x[i] = sum / a[i][i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
}

#[inline]
fn sorted_range(r: (f64, f64)) -> (f64, f64) {
    if r.0 <= r.1 { (r.0, r.1) } else { (r.1, r.0) }
}

#[inline]
fn dist3_sq(a: V3, b: V3) -> f64 {
    let d = sub3(a, b);
    dot3(d, d)
}

fn point_segment_dist3(p: V3, a: V3, b: V3) -> f64 {
    let d = sub3(b, a);
    let l2 = dot3(d, d);
    if l2 <= 0.0 {
        return norm3(sub3(p, a));
    }
    let s = (dot3(sub3(p, a), d) / l2).clamp(0.0, 1.0);
    norm3(sub3(p, add3(a, mul3(d, s))))
}

fn sampled_chord_deviation<F: Fn(f64) -> V3>(eval: F, ta: f64, tb: f64, samples: usize) -> f64 {
    if (tb - ta).abs() <= 0.0 {
        return 0.0;
    }
    let pa = eval(ta);
    let pb = eval(tb);
    let mut worst = 0.0_f64;
    for k in 1..samples {
        let t = ta + (tb - ta) * (k as f64) / (samples as f64);
        worst = worst.max(point_segment_dist3(eval(t), pa, pb));
    }
    worst
}

fn gl16_arc_length<F: Fn(f64) -> f64>(speed: F, lo: f64, hi: f64) -> f64 {
    let half = 0.5 * (hi - lo);
    let mid = 0.5 * (lo + hi);
    let mut sum = 0.0;
    for &(x, w) in &GL16 {
        sum += w * speed(mid + half * x);
    }
    (sum * half).abs()
}

fn adaptive_gl16_arc_length<F: Fn(f64) -> f64>(speed: F, lo: f64, hi: f64, depth: u8) -> f64 {
    fn rec<F: Fn(f64) -> f64>(speed: &F, lo: f64, hi: f64, whole: f64, depth: u8) -> f64 {
        let mid = 0.5 * (lo + hi);
        let left = gl16_arc_length(speed, lo, mid);
        let right = gl16_arc_length(speed, mid, hi);
        let two = left + right;
        if depth == 0 || (two - whole).abs() <= 1e-14 * two.max(1e-30) {
            two
        } else {
            rec(speed, lo, mid, left, depth - 1) + rec(speed, mid, hi, right, depth - 1)
        }
    }
    let whole = gl16_arc_length(&speed, lo, hi);
    rec(&speed, lo, hi, whole, depth)
}

/// Solves `t^3 + p * t + q = 0`, returning up to 3 real roots without catastrophic cancellation.
fn solve_depressed_cubic(p: f64, q: f64) -> [Option<f64>; 3] {
    if p == 0.0 && q == 0.0 {
        return [Some(0.0), None, None];
    }
    let p3 = p / 3.0;
    let q2 = q * 0.5;
    let disc = q2 * q2 + p3 * p3 * p3;
    if disc > 0.0 {
        let s = disc.sqrt();
        let a = if q2 <= 0.0 { -q2 + s } else { -q2 - s };
        let u = a.cbrt();
        let v = if u != 0.0 { -p3 / u } else { 0.0 };
        [Some(u + v), None, None]
    } else if p == 0.0 {
        [Some((-q).cbrt()), None, None]
    } else {
        let r = 2.0 * (-p3).sqrt();
        let denom = (-p3) * (-p3).sqrt();
        let cos_phi = if denom > 0.0 { (-q2 / denom).clamp(-1.0, 1.0) } else { 0.0 };
        let phi = cos_phi.acos();
        [
            Some(r * (phi / 3.0).cos()),
            Some(r * ((phi + TAU) / 3.0).cos()),
            Some(r * ((phi + 2.0 * TAU) / 3.0).cos()),
        ]
    }
}

fn safeguarded_newton_root<F: Fn(f64) -> (f64, f64)>(mut lo: f64, mut hi: f64, f: F) -> f64 {
    let mut t = 0.5 * (lo + hi);
    for _ in 0..64 {
        let (val, der) = f(t);
        if val.abs() <= 1e-15 || (hi - lo) <= 1e-15 * t.abs().max(1.0) {
            break;
        }
        if val <= 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let cand = if der > 0.0 { t - val / der } else { f64::NAN };
        let next = if cand > lo && cand < hi { cand } else { 0.5 * (lo + hi) };
        if (next - t).abs() <= 1e-15 * t.abs().max(1.0) {
            t = next;
            break;
        }
        t = next;
    }
    t
}

fn analytic_min_radius(curve: &dyn Curve3, t0: f64, t1: f64) -> f64 {
    if curve.as_any().is::<Line3>() {
        return f64::INFINITY;
    }
    if let Some(c) = curve.as_any().downcast_ref::<Circle3>() {
        let ra = c.r.abs();
        return if ra > 0.0 { ra } else { f64::INFINITY };
    }
    let (lo, hi) = sorted_range((t0, t1));
    let mut max_k = curve.curvature(lo).abs().max(curve.curvature(hi).abs());
    if curve.as_any().is::<Ellipse3>() {
        if hi - lo >= TAU - 1e-12 {
            for q in 0..4 {
                max_k = max_k.max(curve.curvature((q as f64) * FRAC_PI_2).abs());
            }
        } else {
            for q in 0..4 {
                let tq = wrap_from((q as f64) * FRAC_PI_2, lo);
                if tq <= hi {
                    max_k = max_k.max(curve.curvature(tq).abs());
                }
            }
        }
    } else if curve.as_any().is::<Parabola3>() || curve.as_any().is::<Hyperbola3>() {
        if lo <= 0.0 && 0.0 <= hi {
            max_k = max_k.max(curve.curvature(0.0).abs());
        }
    } else {
        for i in 1..64 {
            let t = lo + (hi - lo) * (i as f64) / 64.0;
            max_k = max_k.max(curve.curvature(t).abs());
        }
    }
    if max_k > 1e-30 { 1.0 / max_k } else { f64::INFINITY }
}

fn discretize_analytic(curve: &dyn Curve3, t0: f64, t1: f64, max_dev: f64, max_len: f64) -> Vec<(f64, V3)> {
    let len = curve.length((t0, t1));
    let span = (t1 - t0).abs();
    let mut n = if max_len.is_finite() && len > 0.0 {
        (len / max_len).ceil().clamp(1.0, 50_000.0) as usize
    } else {
        1
    };
    if let Some(c) = curve.as_any().downcast_ref::<Circle3>() {
        let ra = c.r.abs();
        if ra > 0.0 && max_dev.is_finite() {
            let half = (1.0 - max_dev / ra).clamp(-1.0, 1.0).acos();
            n = n.max((span / (2.0 * half).max(1e-4)).ceil() as usize);
        }
        n = n.max((span / FRAC_PI_2).ceil() as usize).min(50_000);
        return (0..=n)
            .map(|i| {
                let u = if i == n { 1.0 } else { (i as f64) / (n as f64) };
                let t = if i == n { t1 } else { t0 + u * (t1 - t0) };
                (u, curve.eval(t))
            })
            .collect();
    }
    if curve.as_any().is::<Line3>() {
        return (0..=n)
            .map(|i| {
                let u = if i == n { 1.0 } else { (i as f64) / (n as f64) };
                let t = if i == n { t1 } else { t0 + u * (t1 - t0) };
                (u, curve.eval(t))
            })
            .collect();
    }

    if curve.as_any().is::<Ellipse3>() {
        n = n.max((span / (PI / 8.0)).ceil() as usize);
    } else {
        n = n.max(8);
    }
    n = n.min(50_000);
    let mut us: Vec<f64> = (0..=n)
        .map(|i| if i == n { 1.0 } else { (i as f64) / (n as f64) })
        .collect();
    let mut k = 0usize;
    while k + 1 < us.len() && us.len() < 50_000 {
        let ta = t0 + us[k] * (t1 - t0);
        let tb = if k + 1 == us.len() - 1 { t1 } else { t0 + us[k + 1] * (t1 - t0) };
        let dev = curve.chord_deviation(ta, tb);
        let seg_len = norm3(sub3(curve.eval(tb), curve.eval(ta)));
        if dev > max_dev || seg_len > max_len {
            us.insert(k + 1, 0.5 * (us[k] + us[k + 1]));
        } else {
            k += 1;
        }
    }
    let last = us.len() - 1;
    us.into_iter()
        .enumerate()
        .map(|(i, u)| {
            let t = if i == last { t1 } else { t0 + u * (t1 - t0) };
            (u, curve.eval(t))
        })
        .collect()
}

fn polyline_length(pts: &[V3]) -> f64 {
    pts.windows(2).map(|w| norm3(sub3(w[1], w[0]))).sum()
}

fn polyline_length_from_pairs(pts: &[(f64, V3)]) -> f64 {
    pts.windows(2).map(|w| norm3(sub3(w[1].1, w[0].1))).sum()
}

fn polyline_arc_fractions(pts: &[V3]) -> Vec<f64> {
    if pts.is_empty() {
        return Vec::new();
    }
    let mut cum = Vec::with_capacity(pts.len());
    cum.push(0.0);
    let mut acc = 0.0;
    for w in pts.windows(2) {
        acc += norm3(sub3(w[1], w[0]));
        cum.push(acc);
    }
    if acc > 0.0 {
        for x in &mut cum {
            *x /= acc;
        }
        *cum.last_mut().unwrap() = 1.0;
    } else if pts.len() > 1 {
        let n = (pts.len() - 1) as f64;
        for (i, x) in cum.iter_mut().enumerate() {
            *x = (i as f64) / n;
        }
    }
    cum
}

fn eval_and_tan_polyline(pts: &[V3], u01: f64) -> (V3, V3) {
    if pts.is_empty() {
        return ([0.0; 3], [1.0, 0.0, 0.0]);
    }
    if pts.len() == 1 {
        return (pts[0], [1.0, 0.0, 0.0]);
    }
    let u = u01.clamp(0.0, 1.0);
    let fracs = polyline_arc_fractions(pts);
    let mut idx = pts.len() - 2;
    for i in 0..(pts.len() - 1) {
        if u <= fracs[i + 1] || i == pts.len() - 2 {
            idx = i;
            break;
        }
    }
    let span = fracs[idx + 1] - fracs[idx];
    let local = if span > 0.0 { ((u - fracs[idx]) / span).clamp(0.0, 1.0) } else { 0.0 };
    let d = sub3(pts[idx + 1], pts[idx]);
    let q = add3(pts[idx], mul3(d, local));
    let tg = if norm3(d) > 0.0 { unit3(d) } else { [1.0, 0.0, 0.0] };
    (q, tg)
}

fn circumcircle_curvature(a: V3, b: V3, c: V3) -> f64 {
    let ab = sub3(b, a);
    let bc = sub3(c, b);
    let ca = sub3(a, c);
    let denom = norm3(ab) * norm3(bc) * norm3(ca);
    if denom <= 1e-45 {
        return 0.0;
    }
    2.0 * norm3(cross3(ab, bc)) / denom
}

fn polyline_curvature_at(pts: &[V3], u01: f64) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let fracs = polyline_arc_fractions(pts);
    let u = u01.clamp(0.0, 1.0);
    let mut best_i = 1usize;
    let mut best_du = f64::INFINITY;
    for (i, &fi) in fracs.iter().enumerate().take(pts.len() - 1).skip(1) {
        let du = (fi - u).abs();
        if du < best_du {
            best_du = du;
            best_i = i;
        }
    }
    circumcircle_curvature(pts[best_i - 1], pts[best_i], pts[best_i + 1])
}

pub(crate) fn project_polyline(pts: &[V3], p: V3) -> CurveHit3 {
    if pts.is_empty() {
        return CurveHit3 { p, tangent: [1.0, 0.0, 0.0], curvature: 0.0, t: 0.0, dist: 0.0 };
    }
    if pts.len() == 1 {
        let q = pts[0];
        return CurveHit3 { p: q, tangent: [1.0, 0.0, 0.0], curvature: 0.0, t: 0.0, dist: norm3(sub3(p, q)) };
    }
    let fracs = polyline_arc_fractions(pts);
    let mut best = CurveHit3 { p: pts[0], tangent: [1.0, 0.0, 0.0], curvature: 0.0, t: 0.0, dist: f64::INFINITY };
    for (i, w) in pts.windows(2).enumerate() {
        let d = sub3(w[1], w[0]);
        let l2 = dot3(d, d);
        let u = if l2 > 0.0 { (dot3(sub3(p, w[0]), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let q = add3(w[0], mul3(d, u));
        let dist = norm3(sub3(p, q));
        if dist < best.dist {
            let tg = if l2 > 0.0 { unit3(d) } else { [1.0, 0.0, 0.0] };
            let t = fracs[i] + u * (fracs[i + 1] - fracs[i]);
            best = CurveHit3 { p: q, tangent: tg, curvature: 0.0, t, dist };
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface3::{Cylinder3, Plane3, Sphere3};

    #[test]
    fn line3_and_circle3_exact_queries() {
        let l = Line3::new([1.0, 2.0, 3.0], [3.0, 4.0, 0.0]);
        assert_eq!(l.kind_name(), "line");
        assert!((l.length((1.0, 4.0)) - 3.0).abs() < 1e-14);
        assert_eq!(l.chord_deviation(0.0, 5.0), 0.0);
        assert_eq!(l.curvature(2.0), 0.0);
        let hl = l.project([1.0 + 3.0 * 0.6, 2.0 + 3.0 * 0.8, 10.0], (0.0, 5.0));
        assert!((hl.t - 3.0).abs() < 1e-14);
        assert!((hl.dist - 7.0).abs() < 1e-14);

        let c = Circle3::new([1.0, -1.0, 2.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.5);
        assert_eq!(c.kind_name(), "circle");
        assert!((c.curvature(0.4) - 0.4).abs() < 1e-14);
        assert!((c.length((0.0, TAU)) - TAU * 2.5).abs() < 1e-13);
        let dt = 0.6;
        assert!((c.chord_deviation(1.0, 1.0 + dt) - 2.5 * (1.0 - (0.5 * dt).cos())).abs() < 1e-15);

        // Seam-crossing arc [5.5, 7.0]: project point at angle 0.2 (wraps to ~6.483 in range).
        let p_seam = add3(c.eval(0.2), mul3(sub3(c.eval(0.2), c.center), 0.5));
        let hs = c.project(p_seam, (5.5, 7.0));
        assert!(hs.t >= 5.5 && hs.t <= 7.0);
        assert!(norm3(sub3(hs.p, c.eval(0.2))) < 1e-14);
    }

    #[test]
    fn ellipse3_closest_length_and_discretize() {
        let u = unit3([1.0, 1.0, 0.0]);
        let v = unit3([-1.0, 1.0, 1.0]);
        let v = unit3(sub3(v, mul3(u, dot3(v, u))));
        let e = Ellipse3 { center: [2.0, -1.0, 3.0], u, v, a: 3.0, b: 1.5 };
        assert_eq!(e.kind_name(), "ellipse");

        // Closest point along true normal must recover exact eccentric angle < 1e-14.
        for &t_true in &[0.37, 2.1, 3.8, 5.4] {
            let q = e.eval(t_true);
            let tg = e.tangent(t_true);
            let n_inplane = cross3(cross3(u, v), tg);
            let p = add3(q, mul3(n_inplane, 0.4));
            let hit = e.project(p, (0.0, TAU));
            assert!(norm3(sub3(hit.p, q)) < 1e-14, "err={}", norm3(sub3(hit.p, q)));
            assert!((hit.dist - 0.4).abs() < 1e-14);
            assert!(dot3(sub3(p, hit.p), hit.tangent).abs() < 1e-14);
        }

        // Circumference of (a=3, b=1.5) via Ramanujan II check (accuracy ~1e-8) and symmetry check.
        let len_full = e.length((0.0, TAU));
        let len_q1 = e.length((0.0, FRAC_PI_2));
        assert!((len_full - 4.0 * len_q1).abs() < 1e-13);
        let h = (3.0 - 1.5) / (3.0 + 1.5);
        let ram = PI * (3.0 + 1.5) * (1.0 + 3.0 * h * h / (10.0 + (4.0_f64 - 3.0 * h * h).sqrt()));
        assert!((len_full - ram).abs() < 1e-7);

        let cg = CreaseGeom::Analytic { curve: Arc::new(e), t0: 0.0, t1: TAU };
        let pts = cg.discretize(1e-3, 0.5);
        assert_eq!(pts.first().unwrap().0, 0.0);
        assert_eq!(pts.last().unwrap().0, 1.0);
        for w in pts.windows(2) {
            let dev = cg.chord_deviation(w[0].0, w[1].0);
            assert!(dev <= 1e-3 + 1e-12);
            assert!(norm3(sub3(w[1].1, w[0].1)) <= 0.5 + 1e-12);
        }
        assert!((cg.min_radius_of_curvature() - (1.5 * 1.5 / 3.0)).abs() < 1e-12);
    }

    #[test]
    fn parabola3_and_hyperbola3_exact_closest_and_length() {
        let pb = Parabola3 {
            vertex: [0.0, 1.0, -1.0],
            u: [0.0, 0.0, 1.0],
            v: [1.0, 0.0, 0.0],
            focal: 0.5,
        };
        assert_eq!(pb.kind_name(), "parabola");
        assert!((pb.curvature(0.0) - 1.0).abs() < 1e-14);
        // Point inside evolute along axis: multiple real roots in depressed cubic; verify global min < 1e-13.
        let p_in = add3(pb.vertex, mul3(pb.u, 3.0));
        let h_pb = pb.project(p_in, (-5.0, 5.0));
        assert!(dot3(sub3(p_in, h_pb.p), h_pb.tangent).abs() < 1e-13);
        let t_exact = 2.0;
        assert!((h_pb.t.abs() - t_exact).abs() < 1e-13);
        // GL16 vs analytic antiderivative length agreement
        let l_full = pb.length((-1.5, 2.0));
        let l_sum = pb.length((-1.5, 0.0)) + pb.length((0.0, 2.0));
        assert!((l_full - l_sum).abs() < 1e-13);

        let hb = Hyperbola3 {
            center: [1.0, 2.0, 0.0],
            u: [1.0, 0.0, 0.0],
            v: [0.0, 1.0, 0.0],
            a: 2.0,
            b: 1.5,
            branch: 1.0,
        };
        assert_eq!(hb.kind_name(), "hyperbola");
        assert!((hb.curvature(0.0) - (2.0 / 2.25)).abs() < 1e-14);
        for &t_true in &[-1.2, 0.0, 0.85] {
            let q = hb.eval(t_true);
            let tg = hb.tangent(t_true);
            let n = cross3(tg, [0.0, 0.0, 1.0]);
            let p = add3(q, mul3(n, 0.3));
            let hh = hb.project(p, (-3.0, 3.0));
            assert!(norm3(sub3(hh.p, q)) < 1e-13, "err={}", norm3(sub3(hh.p, q)));
            assert!(dot3(sub3(p, hh.p), hh.tangent).abs() < 1e-13);
        }
        let l_hb = hb.length((-1.0, 1.0));
        assert!((l_hb - 2.0 * hb.length((0.0, 1.0))).abs() < 1e-13);
    }

    #[test]
    fn transverse_pair_newton_and_three_surface_corner_snap() {
        // Transverse intersection of two orthogonal unit cylinders: x^2+y^2=1 (Z) and y^2+z^2=1 (X).
        let cy_z = Arc::new(Cylinder3::circular(Pose3::ID, 1.0, -2.0, 2.0, false));
        let cy_x = Arc::new(Cylinder3::circular(Pose3::from_axis([0.0; 3], 0), 1.0, -2.0, 2.0, false));
        // Coarse polyline on the x = z branch (z > 0, x = z = sqrt(1 - y^2)):
        let poly: Vec<V3> = (0..=8)
            .map(|i| {
                let y = -0.9 + 1.8 * (i as f64) / 8.0;
                let x = (1.0 - y * y).sqrt();
                [x, y, x]
            })
            .collect();
        let cg = CreaseGeom::TransversePair {
            surf_a: cy_z.clone(),
            surf_b: cy_x.clone(),
            polyline: poly,
        };
        let p_test = [0.8, 0.35, 0.85];
        let hit = cg.project(p_test);
        assert!(cy_z.signed_distance(hit.p).abs() < 1e-13);
        assert!(cy_x.signed_distance(hit.p).abs() < 1e-13);
        assert!(dot3(sub3(p_test, hit.p), hit.tangent).abs() < 1e-12);
        assert!(hit.curvature > 0.1 && hit.curvature.is_finite());

        // Three-surface corner snap: Sphere(origin, 1) /\ Cylinder(X, r=0.7) /\ Plane(y=0.3)
        let sp = Sphere3::new([0.0; 3], 1.0, false);
        let cy_r = Cylinder3::circular(Pose3::from_axis([0.0; 3], 0), 0.7, -2.0, 2.0, false);
        let pl_y = Plane3::new([0.0, 0.3, 0.0], [0.0, 1.0, 0.0]);
        let seed = [0.72, 0.31, 0.64];
        let corner = snap_three_surface_corner(&sp, &cy_r, &pl_y, seed, 1e-8).expect("snaps");
        assert!(sp.signed_distance(corner).abs() < 1e-13);
        assert!(cy_r.signed_distance(corner).abs() < 1e-13);
        assert!(pl_y.signed_distance(corner).abs() < 1e-13);

        // Coincident-circle degeneracy (Sphere /\ Z-Cylinder /\ Z-Plane) -> dependent normals -> None
        let pl_z = Plane3::new([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]);
        let cy_z2 = Cylinder3::circular(Pose3::ID, 0.75_f64.sqrt(), -2.0, 2.0, false);
        assert!(snap_three_surface_corner(&sp, &cy_z2, &pl_z, [0.65, 0.60, 0.502], 1e-8).is_none());

        // Divergence outside tol*1e7 -> None
        assert!(snap_three_surface_corner(&sp, &cy_r, &pl_y, [10.0, 10.0, 10.0], 1e-9).is_none());

        // Verify all CreaseGeom methods on TransversePair and Polyline
        let ep = cg.endpoints();
        assert!(cy_z.signed_distance(ep.0).abs() < 1e-13);
        assert!(cy_x.signed_distance(ep.1).abs() < 1e-13);
        let mid_p = cg.eval(0.5);
        assert!(cy_z.signed_distance(mid_p).abs() < 1e-13);
        assert!(cy_x.signed_distance(mid_p).abs() < 1e-13);
        assert!((norm3(cg.tangent(0.5)) - 1.0).abs() < 1e-14);
        assert!(cg.curvature(0.5) > 0.1);
        assert!(cg.length() > 1.5);
        assert!(cg.min_radius_of_curvature() < 10.0);
        assert!(cg.chord_deviation(0.2, 0.4) > 0.0);
        let d_tp = cg.discretize(1e-3, 0.5);
        assert_eq!(d_tp.first().unwrap().0, 0.0);
        assert_eq!(d_tp.last().unwrap().0, 1.0);

        let poly_cg = CreaseGeom::Polyline(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 2.0, 0.0]]);
        assert!((poly_cg.length() - 3.0).abs() < 1e-14);
        assert!(norm3(sub3(poly_cg.eval(0.5), [1.0, 0.5, 0.0])) < 1e-14);
        assert_eq!(poly_cg.endpoints(), ([0.0, 0.0, 0.0], [1.0, 2.0, 0.0]));
        assert!(poly_cg.chord_deviation(0.0, 1.0) > 0.4);
        let d_pl = poly_cg.discretize(1e-3, 0.75);
        assert_eq!(d_pl.first().unwrap().0, 0.0);
        assert_eq!(d_pl.last().unwrap().0, 1.0);
        assert!(d_pl.windows(2).all(|w| norm3(sub3(w[1].1, w[0].1)) <= 0.75 + 1e-12));
    }
}
