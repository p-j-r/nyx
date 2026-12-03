// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Exact queries on an evaluated 2D or 3D model: measures, curve evaluation with first and second derivatives, curvature radii,
//! chord / facet deviation, edge discretisation by deviation and size, midpoint projection (where a quadratic element puts its
//! mid-edge node), parametric fractions of boundary nodes, and the topology signature. Everything is analytic or tabulated from
//! the exact curves; nothing here meshes.
//!
//! 2D parametrisation conventions (`edge_*`, varying continuously with feature parameters):
//! * line: `t` is arc length along the canonical direction (angle in (-90, 90] degrees), measured from the foot of the
//!   perpendicular from the origin; a segment keeps its end points as `t0 < t1`;
//! * circle: `t` is the counter-clockwise angle from +x; an arc is `[a, a + sweep]` with `a` in `[0, 2 pi)`; a full circle has
//!   `t1 - t0 = 2 pi` and its seam at `t0`, which is the angle where the circle's first boundary piece starts (0 unless a transform
//!   rotated it);
//! * ellipse: `t` is the eccentric angle from the major axis; the seam is at the major-axis end;
//! * quadratic / cubic Bézier: `t` in `[0, 1]`.
//!
//! 3D crease-edge parametrisation conventions (`edge3_*`, operating in the world frame over `cx.edges3`):
//! * `t` is the normalised fraction in `[0, 1]` along the edge: `[a, b]` for `EdgeGeom::Segment`, `[z0, z1]` for
//!   `EdgeGeom::Vertical`, `[t0, t1]` on the overlay `Curve` for `EdgeGeom::Horizontal`, and angle `2 pi * t` in `[0, 2 pi)` for
//!   `EdgeGeom::Circle` (periodic with period `1.0`).

use crate::complex::EdgeGeom;
use crate::curve::Curve;
use crate::eval::Evaluated;
use crate::math::*;
use crate::sim::EntityRef;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DiscretizeOpts {
    pub max_dev: f64,
    pub max_len: f64,
}

/// Parametric position on an entity: one fraction along an edge (`v` is 0), two for a face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fractions {
    pub u: f64,
    pub v: f64,
}

impl Evaluated {
    // ---- measures (analytic) -------------------------------------------------------------------------------

    /// Length of an edge (dispatches to [`Self::edge3_length`] on 3D models; returns `0.0` if out of range).
    pub fn length(&self, edge: u32) -> f64 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.edge3_length(edge);
        }
        cx.edges.get(edge as usize).map_or(0.0, |ed| ed.length)
    }
    /// Area of a region (volume in 3D).
    pub fn volume(&self, region: u32) -> f64 {
        self.complex().regions[region as usize].measure
    }
    /// Measure of the interface between two regions: length of the shared edges in 2D, area in 3D.
    pub fn interface_area(&self, a: u32, b: u32) -> f64 {
        self.complex().interface_length(a, b)
    }

    // ---- 2D curves (guarded on 3D models) ------------------------------------------------------------------

    // Points and directions are in world coordinates: a 2D model lies in the x-z plane, `(x, 0, z)`.

    pub fn edge_eval(&self, e: u32, t: f64) -> V3 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.edge3_eval(e, t);
        }
        if (e as usize) >= cx.edges.len() {
            return [0.0; 3];
        }
        cx.wv(cx.edge_point(e, t))
    }
    pub fn edge_tangent(&self, e: u32, t: f64) -> V3 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.edge3_tangent(e, t);
        }
        if (e as usize) >= cx.edges.len() {
            return [0.0; 3];
        }
        cx.wv(to3(cx.curve_of(e).0.tangent(t)))
    }
    /// Signed curvature along the canonical direction in 2D (positive: turns left); unsigned 3D curvature when called on a 3D model.
    pub fn edge_curvature(&self, e: u32, t: f64) -> f64 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.edge3_curvature(e, t);
        }
        if (e as usize) >= cx.edges.len() {
            return 0.0;
        }
        cx.curve_of(e).0.curvature(t)
    }
    /// Closest point of the edge (between its end points) and its parameter.
    pub fn edge_closest(&self, e: u32, p: V3) -> (V3, f64) {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.edge3_closest(e, p);
        }
        if (e as usize) >= cx.edges.len() {
            return ([0.0; 3], 0.0);
        }
        let p = cx.iv(p);
        let (t, q) = cx.edge_closest(e, [p[0], p[1]]);
        (cx.wv(to3(q)), t)
    }

    /// Smallest radius of curvature on the edge (infinite for a line); a mesher derives `n = pi / acos(1 - d / r)` chords from it.
    pub fn min_radius_of_curvature(&self, e: u32) -> f64 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.min_radius_of_curvature3(e);
        }
        if (e as usize) >= cx.edges.len() {
            return f64::INFINITY;
        }
        let (c, t0, t1) = cx.curve_of(e);
        curve_min_radius(c, t0, t1)
    }

    /// Largest distance between the curve on `[ta, tb]` and its chord (exact for lines and circles, sampled for ellipses / Béziers).
    pub fn chord_deviation(&self, e: u32, ta: f64, tb: f64) -> f64 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.chord_deviation3(e, ta, tb);
        }
        if (e as usize) >= cx.edges.len() {
            return 0.0;
        }
        chord_dev(cx.curve_of(e).0, ta, tb)
    }

    /// Largest distance from the polyline through `pts` (straight facets) to the exact edge, sampled along each segment.
    pub fn facet_deviation(&self, e: u32, pts: &[V3]) -> f64 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.facet_deviation3(e, pts);
        }
        if (e as usize) >= cx.edges.len() {
            return 0.0;
        }
        let mut worst = 0.0f64;
        for w in pts.windows(2) {
            for k in 0..=16 {
                let p = cx.iv(add3(mul3(w[0], 1.0 - k as f64 / 16.0), mul3(w[1], k as f64 / 16.0)));
                let q = cx.edge_closest(e, [p[0], p[1]]).1;
                worst = worst.max(dist2([p[0], p[1]], q));
            }
        }
        worst
    }

    /// The point of the exact edge nearest the midpoint of the chord between parameters `ta` and `tb` (the mid-edge node of a
    /// quadratic element). Returns `(t, point)` with `t` between `ta` and `tb`; seam-safe (parameters are taken relative to `ta`).
    pub fn point_at_mid(&self, e: u32, ta: f64, tb: f64) -> (f64, V3) {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.point_at_mid3(e, ta, tb);
        }
        if (e as usize) >= cx.edges.len() {
            return (0.5 * (ta + tb), [0.0; 3]);
        }
        let c = cx.curve_of(e).0;
        let m = mul2(add2(c.eval(ta), c.eval(tb)), 0.5);
        let (t, q) = c.closest(m);
        let u = c.param_in(t, ta.min(tb));
        if u >= ta.min(tb) && u <= ta.max(tb) {
            (u, cx.wv(to3(q)))
        } else {
            let tm = 0.5 * (ta + tb);
            (tm, cx.wv(to3(c.eval(tm))))
        }
    }

    /// The point of the exact edge nearest the chord midpoint of two positions on (or near) the edge; valid for chords up to a half turn.
    pub fn project_midpoint(&self, e: u32, a: V3, b: V3) -> V3 {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.project_midpoint3(e, a, b);
        }
        if (e as usize) >= cx.edges.len() {
            return [0.0; 3];
        }
        self.edge_closest(e, mul3(add3(a, b), 0.5)).0
    }

    /// Points `(t, p)` along the edge, end points included, such that the chord deviation is at most `max_dev` and each chord is at
    /// most `max_len` long. Depends only on the edge, so both neighbouring regions get identical points; deterministic.
    pub fn discretize_edge(&self, e: u32, o: DiscretizeOpts) -> Vec<(f64, V3)> {
        let cx = self.complex();
        if cx.dim == 3 {
            return self.discretize_edge3(e, o);
        }
        if (e as usize) >= cx.edges.len() {
            return vec![];
        }
        cx.discretize_edge(e, o).into_iter().map(|(t, p)| (t, cx.wv(p))).collect()
    }

    // ---- 3D crease curves (world frame, `t` in `[0, 1]`) ---------------------------------------------------

    /// Length of 3D crease edge `e` in `edges3` (`0.0` in 2D or if out of range).
    pub fn edge3_length(&self, e: u32) -> f64 {
        let cx = self.complex();
        if cx.dim != 3 {
            return 0.0;
        }
        cx.edges3.get(e as usize).map_or(0.0, |ed| ed.length)
    }

    /// World-frame point along 3D crease edge `e` at normalised parameter `t` (`t in [0, 1]`, periodic with period `1.0` for `Circle`
    /// and smooth across `[t0, t1]` for `Horizontal`). Returns `[0.0; 3]` if out of range.
    pub fn edge3_eval(&self, e: u32, t: f64) -> V3 {
        let cx = self.complex();
        if cx.dim != 3 {
            return [0.0; 3];
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return cr.eval(t);
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return [0.0; 3];
        };
        match ed3.geom {
            EdgeGeom::Segment { a, b } => cx.wv(add3(a, mul3(sub3(b, a), t))),
            EdgeGeom::Circle { c, r } => {
                let u = t.rem_euclid(1.0);
                let (s, co) = (u * TAU).sin_cos();
                cx.wv([c[0] + r * co, c[1] + r * s, c[2]])
            }
            EdgeGeom::Vertical { vertex, z0, z1 } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return [0.0; 3];
                };
                let Some(vx) = ov.vertices.get(vertex as usize) else {
                    return [0.0; 3];
                };
                cx.wv([vx.p[0], vx.p[1], z0 + t * (z1 - z0)])
            }
            EdgeGeom::Horizontal { edge, z } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return [0.0; 3];
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return [0.0; 3];
                };
                let Some(c) = ov.curves.get(ed.curve as usize) else {
                    return [0.0; 3];
                };
                let q = c.eval(ed.t0 + t * (ed.t1 - ed.t0));
                cx.wv([q[0], q[1], z])
            }
        }
    }

    /// Unit tangent vector in world coordinates along 3D crease edge `e` at normalised parameter `t` (in the direction of increasing `t`).
    pub fn edge3_tangent(&self, e: u32, t: f64) -> V3 {
        let cx = self.complex();
        if cx.dim != 3 {
            return [0.0; 3];
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return cr.tangent(t);
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return [0.0; 3];
        };
        match ed3.geom {
            EdgeGeom::Segment { a, b } => {
                let d = sub3(b, a);
                let n = norm3(d);
                if n > 1e-30 {
                    cx.wv(mul3(d, 1.0 / n))
                } else {
                    [0.0; 3]
                }
            }
            EdgeGeom::Circle { r, .. } => {
                if r <= 0.0 {
                    [0.0; 3]
                } else {
                    let u = t.rem_euclid(1.0);
                    let (s, co) = (u * TAU).sin_cos();
                    cx.wv([-s, co, 0.0])
                }
            }
            EdgeGeom::Vertical { vertex, z0, z1 } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return [0.0; 3];
                };
                if (vertex as usize) >= ov.vertices.len() {
                    return [0.0; 3];
                }
                let dz = z1 - z0;
                if dz == 0.0 {
                    [0.0; 3]
                } else {
                    cx.wv([0.0, 0.0, dz.signum()])
                }
            }
            EdgeGeom::Horizontal { edge, .. } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return [0.0; 3];
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return [0.0; 3];
                };
                let Some(c) = ov.curves.get(ed.curve as usize) else {
                    return [0.0; 3];
                };
                let dt = ed.t1 - ed.t0;
                let tg = c.tangent(ed.t0 + t * dt);
                let sgn = if dt < 0.0 { -1.0 } else { 1.0 };
                cx.wv([sgn * tg[0], sgn * tg[1], 0.0])
            }
        }
    }

    /// 3D curvature magnitude `kappa >= 0` (`1 / R`) of 3D crease edge `e` at normalised parameter `t`.
    pub fn edge3_curvature(&self, e: u32, t: f64) -> f64 {
        let cx = self.complex();
        if cx.dim != 3 {
            return 0.0;
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return cr.curvature(t);
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return 0.0;
        };
        match ed3.geom {
            EdgeGeom::Segment { .. } | EdgeGeom::Vertical { .. } => 0.0,
            EdgeGeom::Circle { r, .. } => {
                if r > 0.0 {
                    1.0 / r
                } else {
                    0.0
                }
            }
            EdgeGeom::Horizontal { edge, .. } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return 0.0;
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return 0.0;
                };
                let Some(c) = ov.curves.get(ed.curve as usize) else {
                    return 0.0;
                };
                c.curvature(ed.t0 + t * (ed.t1 - ed.t0)).abs()
            }
        }
    }

    /// Closest world-frame point of 3D crease edge `e` to `p`, together with its normalised parameter `t` in `[0, 1]`.
    pub fn edge3_closest(&self, e: u32, p: V3) -> (V3, f64) {
        let cx = self.complex();
        if cx.dim != 3 {
            return ([0.0; 3], 0.0);
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return crease_closest_u01(cr, p);
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return ([0.0; 3], 0.0);
        };
        let pi = cx.iv(p);
        match ed3.geom {
            EdgeGeom::Circle { c, r } => {
                let d = sub3(pi, c);
                let u = if d[0] == 0.0 && d[1] == 0.0 { 0.0 } else { (d[1].atan2(d[0]) / TAU).rem_euclid(1.0) };
                let (s, co) = (u * TAU).sin_cos();
                (cx.wv([c[0] + r * co, c[1] + r * s, c[2]]), u)
            }
            EdgeGeom::Segment { a, b } => {
                let d = sub3(b, a);
                let dd = dot3(d, d);
                let u = if dd > 0.0 { (dot3(sub3(pi, a), d) / dd).clamp(0.0, 1.0) } else { 0.0 };
                (cx.wv(add3(a, mul3(d, u))), u)
            }
            EdgeGeom::Vertical { vertex, z0, z1 } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return ([0.0; 3], 0.0);
                };
                let Some(vx) = ov.vertices.get(vertex as usize) else {
                    return ([0.0; 3], 0.0);
                };
                let (zlo, zhi) = (z0.min(z1), z0.max(z1));
                let z = pi[2].clamp(zlo, zhi);
                let dz = z1 - z0;
                let u = if dz.abs() > 0.0 { ((z - z0) / dz).clamp(0.0, 1.0) } else { 0.0 };
                (cx.wv([vx.p[0], vx.p[1], z]), u)
            }
            EdgeGeom::Horizontal { edge, z } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return ([0.0; 3], 0.0);
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return ([0.0; 3], 0.0);
                };
                if (ed.curve as usize) >= ov.curves.len() {
                    return ([0.0; 3], 0.0);
                }
                let (tc, q) = ov.edge_closest(edge, [pi[0], pi[1]]);
                let dt = ed.t1 - ed.t0;
                let u = if dt.abs() > 0.0 { ((tc - ed.t0) / dt).clamp(0.0, 1.0) } else { 0.0 };
                (cx.wv([q[0], q[1], z]), u)
            }
        }
    }

    /// Smallest radius of curvature on 3D crease edge `e` (`f64::INFINITY` for straight segments, vertical runs, and horizontal lines).
    pub fn min_radius_of_curvature3(&self, e: u32) -> f64 {
        let cx = self.complex();
        if cx.dim != 3 {
            return f64::INFINITY;
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return cr.min_radius_of_curvature();
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return f64::INFINITY;
        };
        match ed3.geom {
            EdgeGeom::Segment { .. } | EdgeGeom::Vertical { .. } => f64::INFINITY,
            EdgeGeom::Circle { r, .. } => {
                if r > 0.0 {
                    r
                } else {
                    f64::INFINITY
                }
            }
            EdgeGeom::Horizontal { edge, .. } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return f64::INFINITY;
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return f64::INFINITY;
                };
                let Some(c) = ov.curves.get(ed.curve as usize) else {
                    return f64::INFINITY;
                };
                curve_min_radius(c, ed.t0, ed.t1)
            }
        }
    }

    /// Largest distance between 3D crease edge `e` on `[ta, tb]` (normalised parameters) and its chord.
    pub fn chord_deviation3(&self, e: u32, ta: f64, tb: f64) -> f64 {
        let cx = self.complex();
        if cx.dim != 3 {
            return 0.0;
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return cr.chord_deviation(ta, tb);
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return 0.0;
        };
        match ed3.geom {
            EdgeGeom::Segment { .. } | EdgeGeom::Vertical { .. } => 0.0,
            EdgeGeom::Circle { r, .. } => {
                let dtheta = ((tb - ta).abs() * TAU).min(TAU);
                r * (1.0 - (0.5 * dtheta).cos())
            }
            EdgeGeom::Horizontal { edge, .. } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return 0.0;
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return 0.0;
                };
                let Some(c) = ov.curves.get(ed.curve as usize) else {
                    return 0.0;
                };
                let dt = ed.t1 - ed.t0;
                chord_dev(c, ed.t0 + ta * dt, ed.t0 + tb * dt)
            }
        }
    }

    /// Largest 3D Euclidean distance from the polyline through `pts` (world coordinates) to the exact 3D crease edge `e`.
    pub fn facet_deviation3(&self, e: u32, pts: &[V3]) -> f64 {
        let cx = self.complex();
        if cx.dim != 3 || (e as usize) >= cx.edges3.len() {
            return 0.0;
        }
        let mut worst = 0.0f64;
        for w in pts.windows(2) {
            for k in 0..=16 {
                let s = k as f64 / 16.0;
                let p = add3(mul3(w[0], 1.0 - s), mul3(w[1], s));
                let (q, _) = self.edge3_closest(e, p);
                worst = worst.max(norm3(sub3(p, q)));
            }
        }
        worst
    }

    /// Point of the exact 3D crease edge `e` nearest the midpoint of the chord between normalised parameters `ta` and `tb`.
    /// Returns `(t, point)` with `t` between `ta` and `tb`, seam-safe across periodic boundaries.
    pub fn point_at_mid3(&self, e: u32, ta: f64, tb: f64) -> (f64, V3) {
        let cx = self.complex();
        let tm = 0.5 * (ta + tb);
        if cx.dim != 3 {
            return (tm, [0.0; 3]);
        }
        let (lo, hi) = (ta.min(tb), ta.max(tb));
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                let pa = cr.eval(ta);
                let pb = cr.eval(tb);
                let mid = mul3(add3(pa, pb), 0.5);
                let (q, u) = crease_closest_u01(cr, mid);
                if u >= lo - 1e-12 && u <= hi + 1e-12 {
                    return (u.clamp(lo, hi), q);
                }
                return (tm, cr.eval(tm));
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return (tm, [0.0; 3]);
        };
        match ed3.geom {
            EdgeGeom::Segment { .. } | EdgeGeom::Vertical { .. } => (tm, self.edge3_eval(e, tm)),
            EdgeGeom::Circle { c, r } => {
                let pa = self.edge3_eval(e, ta);
                let pb = self.edge3_eval(e, tb);
                let m = cx.iv(mul3(add3(pa, pb), 0.5));
                let d = sub3(m, c);
                if d[0].hypot(d[1]) <= 1e-15 * r.max(1.0) {
                    return (tm, self.edge3_eval(e, tm));
                }
                let u0 = (d[1].atan2(d[0]) / TAU).rem_euclid(1.0);
                let mut u = lo + (u0 - lo).rem_euclid(1.0);
                if u > hi + 1e-12 && (u - 1.0) >= lo - 1e-12 {
                    u -= 1.0;
                }
                if u >= lo - 1e-12 && u <= hi + 1e-12 {
                    let uc = u.clamp(lo, hi);
                    (uc, self.edge3_eval(e, uc))
                } else {
                    (tm, self.edge3_eval(e, tm))
                }
            }
            EdgeGeom::Horizontal { edge, z } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return (tm, [0.0; 3]);
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return (tm, [0.0; 3]);
                };
                let Some(c) = ov.curves.get(ed.curve as usize) else {
                    return (tm, [0.0; 3]);
                };
                let dt = ed.t1 - ed.t0;
                if dt.abs() <= 1e-30 {
                    return (tm, self.edge3_eval(e, tm));
                }
                let ca = ed.t0 + ta * dt;
                let cb = ed.t0 + tb * dt;
                let (clo, chi) = (ca.min(cb), ca.max(cb));
                let m = mul2(add2(c.eval(ca), c.eval(cb)), 0.5);
                let (tc, q) = c.closest(m);
                let mut cu = c.param_in(tc, clo);
                if c.periodic() && cu > chi + 1e-12 && (cu - TAU) >= clo - 1e-12 {
                    cu -= TAU;
                }
                if cu >= clo - 1e-12 && cu <= chi + 1e-12 {
                    let uc = ((cu.clamp(clo, chi) - ed.t0) / dt).clamp(lo, hi);
                    (uc, cx.wv([q[0], q[1], z]))
                } else {
                    let qm = c.eval(ed.t0 + tm * dt);
                    (tm, cx.wv([qm[0], qm[1], z]))
                }
            }
        }
    }

    /// World-frame point on 3D crease edge `e` nearest the chord midpoint of world points `a` and `b`.
    pub fn project_midpoint3(&self, e: u32, a: V3, b: V3) -> V3 {
        let cx = self.complex();
        if cx.dim != 3 || (e as usize) >= cx.edges3.len() {
            return [0.0; 3];
        }
        self.edge3_closest(e, mul3(add3(a, b), 0.5)).0
    }

    /// Deterministic `(t, p)` discretisation of 3D crease edge `e` (`t` in `[0, 1]`, endpoints `0.0` and `1.0` included)
    /// such that chord deviation is at most `o.max_dev` and chord length is at most `o.max_len`.
    pub fn discretize_edge3(&self, e: u32, o: DiscretizeOpts) -> Vec<(f64, V3)> {
        let cx = self.complex();
        if cx.dim != 3 {
            return vec![];
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(cr) = cx.edge3_crease(e) {
                return cr.discretize(o.max_dev, o.max_len);
            }
        }
        let Some(ed3) = cx.edges3.get(e as usize) else {
            return vec![];
        };
        let max_len = if o.max_len > 0.0 { o.max_len } else { f64::INFINITY };
        match ed3.geom {
            EdgeGeom::Segment { .. } | EdgeGeom::Vertical { .. } => {
                let n = (ed3.length / max_len).ceil().clamp(1.0, 100_000.0) as usize;
                (0..=n)
                    .map(|k| {
                        let t = if k == n { 1.0 } else { k as f64 / n as f64 };
                        (t, self.edge3_eval(e, t))
                    })
                    .collect()
            }
            EdgeGeom::Circle { r, .. } => {
                let mut n = (ed3.length / max_len).ceil().max(1.0) as usize;
                if r > 0.0 && o.max_dev > 0.0 {
                    let half = (1.0 - o.max_dev / r).clamp(-1.0, 1.0).acos();
                    n = n.max((TAU / (2.0 * half).max(1e-3)).ceil() as usize);
                }
                n = n.clamp(4, 100_000);
                (0..=n)
                    .map(|k| {
                        let t = if k == n { 1.0 } else { k as f64 / n as f64 };
                        (t, self.edge3_eval(e, t))
                    })
                    .collect()
            }
            EdgeGeom::Horizontal { edge, z } => {
                let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                    return vec![];
                };
                let Some(ed) = ov.edges.get(edge as usize) else {
                    return vec![];
                };
                if (ed.curve as usize) >= ov.curves.len() {
                    return vec![];
                }
                let raw = ov.discretize_edge(
                    edge,
                    DiscretizeOpts { max_dev: o.max_dev.max(1e-15 * ed.length.max(1.0)), max_len },
                );
                let dt = ed.t1 - ed.t0;
                let last = raw.len().saturating_sub(1);
                raw.into_iter()
                    .enumerate()
                    .map(|(idx, (tc, q))| {
                        let u = if idx == 0 || dt.abs() <= 1e-30 {
                            0.0
                        } else if idx == last {
                            1.0
                        } else {
                            ((tc - ed.t0) / dt).clamp(0.0, 1.0)
                        };
                        (u, cx.wv([q[0], q[1], z]))
                    })
                    .collect()
            }
        }
    }

    // ---- parametric positions (parameter sweeps) -----------------------------------------------------------------------------

    /// Fractions of the point of the entity closest to `p`. Edges: `u` in `[0, 1]` along `[t0, t1]`. Returns `None` for entities
    /// without a parametrisation (2D regions) or for unknown ids.
    pub fn fractions_of(&self, ent: EntityRef, p: V3) -> Option<Fractions> {
        match ent {
            EntityRef::Edge(i) if self.complex().dim == 3 && (i as usize) < self.complex().edges3.len() => {
                Some(Fractions { u: self.edge3_closest(i, p).1, v: 0.0 })
            }
            EntityRef::Edge(i) if (i as usize) < self.complex().edges.len() => {
                let ed = &self.complex().edges[i as usize];
                let p = self.complex().iv(p);
                let (t, _) = self.complex().edge_closest(i, [p[0], p[1]]);
                Some(Fractions { u: ((t - ed.t0) / (ed.t1 - ed.t0)).clamp(0.0, 1.0), v: 0.0 })
            }
            EntityRef::Face(i) if (i as usize) < self.complex().faces.len() => {
                let cx = self.complex();
                if cx.stack.is_none() && cx.planar.is_empty() {
                    let surf = cx.facet_surface(i)?;
                    let q = cx.facet_project(i, p);
                    let hit = surf.project(q);
                    return Some(Fractions { u: hit.uv[0], v: hit.uv[1] });
                }
                let q = cx.iv(cx.facet_project(i, p));
                let f = &cx.faces[i as usize];
                Some(match f.geom {
                    crate::complex::FaceGeom::Lateral { edge, z0, z1 } => {
                        let ov = &cx.stack.as_ref()?.overlay;
                        let ed = &ov.edges[edge as usize];
                        let (t, _) = ov.edge_closest(edge, [q[0], q[1]]);
                        Fractions {
                            u: ((t - ed.t0) / (ed.t1 - ed.t0)).clamp(0.0, 1.0),
                            v: ((q[2] - z0) / (z1 - z0)).clamp(0.0, 1.0),
                        }
                    }
                    crate::complex::FaceGeom::Quadric(b) => {
                        let (u, v) = b.fractions(q);
                        Fractions { u, v }
                    }
                    crate::complex::FaceGeom::Planar { plane, cell } => {
                        let pd = &cx.planar[plane as usize];
                        let (b, d) = (pd.cx.regions[cell as usize].bbox, sub3(q, pd.o));
                        let fr = |x: f64, k: usize| {
                            if b.hi[k] > b.lo[k] {
                                ((x - b.lo[k]) / (b.hi[k] - b.lo[k])).clamp(0.0, 1.0)
                            } else {
                                0.0
                            }
                        };
                        Fractions { u: fr(dot3(d, pd.u), 0), v: fr(dot3(d, pd.v), 1) }
                    }
                    crate::complex::FaceGeom::Cap { cell, .. } => {
                        let b = cx.stack.as_ref()?.overlay.regions[cell as usize].bbox;
                        let frac = |x: f64, k: usize| {
                            if b.hi[k] > b.lo[k] {
                                ((x - b.lo[k]) / (b.hi[k] - b.lo[k])).clamp(0.0, 1.0)
                            } else {
                                0.0
                            }
                        };
                        Fractions { u: frac(q[0], 0), v: frac(q[1], 1) }
                    }
                })
            }
            EntityRef::Vertex(i) if (i as usize) < self.complex().vertices.len() => Some(Fractions { u: 0.0, v: 0.0 }),
            _ => None,
        }
    }

    /// The exact point of the entity at the given fractions.
    pub fn position_at(&self, ent: EntityRef, fr: Fractions) -> Option<V3> {
        match ent {
            EntityRef::Edge(i) if self.complex().dim == 3 && (i as usize) < self.complex().edges3.len() => {
                Some(self.edge3_eval(i, fr.u))
            }
            EntityRef::Edge(i) if (i as usize) < self.complex().edges.len() => {
                let ed = &self.complex().edges[i as usize];
                let cx = self.complex();
                Some(cx.wv(cx.edge_point(i, ed.t0 + fr.u.clamp(0.0, 1.0) * (ed.t1 - ed.t0))))
            }
            EntityRef::Face(i) if (i as usize) < self.complex().faces.len() => {
                let cx = self.complex();
                if cx.stack.is_none() && cx.planar.is_empty() {
                    let surf = cx.facet_surface(i)?;
                    let p_raw = surf.eval([fr.u, fr.v]);
                    return Some(cx.facet_project(i, p_raw));
                }
                let f = &cx.faces[i as usize];
                let p = match f.geom {
                    crate::complex::FaceGeom::Lateral { edge, z0, z1 } => {
                        let ed = &cx.stack.as_ref()?.overlay.edges[edge as usize];
                        let q = cx.stack.as_ref()?.overlay.edge_point(edge, ed.t0 + f.u_clamp(fr.u) * (ed.t1 - ed.t0));
                        [q[0], q[1], z0 + f.u_clamp(fr.v) * (z1 - z0)]
                    }
                    crate::complex::FaceGeom::Quadric(b) => b.point_at(fr.u.clamp(0.0, 1.0), fr.v.clamp(0.0, 1.0)),
                    crate::complex::FaceGeom::Planar { plane, cell } => {
                        let b = cx.planar[plane as usize].cx.regions[cell as usize].bbox;
                        cx.plane_lift(
                            plane,
                            [
                                b.lo[0] + fr.u.clamp(0.0, 1.0) * (b.hi[0] - b.lo[0]),
                                b.lo[1] + fr.v.clamp(0.0, 1.0) * (b.hi[1] - b.lo[1]),
                            ],
                        )
                    }
                    crate::complex::FaceGeom::Cap { cell, z } => {
                        let b = cx.stack.as_ref()?.overlay.regions[cell as usize].bbox;
                        [
                            b.lo[0] + f.u_clamp(fr.u) * (b.hi[0] - b.lo[0]),
                            b.lo[1] + f.u_clamp(fr.v) * (b.hi[1] - b.lo[1]),
                            z,
                        ]
                    }
                };
                // `p` is in the internal frame (identity for polyhedral models)
                Some(cx.facet_project(i, cx.wv(p)))
            }
            EntityRef::Vertex(i) => self.complex().vertices.get(i as usize).map(|v| v.p),
            _ => None,
        }
    }

    // ---- topology signature ------------------------------------------------------------------------------------------------

    /// Hash of the combinatorial structure only: regions (kinds), edges (curve kinds, end vertices, sides, origins and names),
    /// vertices, loops and their incidence. Independent of parameter values; equal signatures mean identical id sets, in identical
    /// order, with the same meaning (names and provenance included).
    pub fn topology_signature(&self) -> u64 {
        let cx = self.complex();
        let mut h = Hasher64::new();
        h.u64(cx.dim as u64)
            .u64(cx.regions.len() as u64)
            .u64(cx.edges.len() as u64)
            .u64(cx.vertices.len() as u64)
            .u64(cx.loops.len() as u64);
        for r in &cx.regions {
            h.u64(r.kind as u64)
                .u64(r.feature as u64)
                .u64(r.parent.map_or(u64::MAX, |p| p as u64))
                .u64(r.loops.len() as u64);
            h.str(&r.name);
            r.loops.iter().for_each(|&l| {
                h.u64(l as u64);
            });
        }
        for e in &cx.edges {
            h.str(crate::complex::curve_kind(&cx.curves[e.curve as usize])).u64(e.v0 as u64).u64(e.v1 as u64);
            h.u64(e.left.map_or(u64::MAX, |x| x as u64)).u64(e.right.map_or(u64::MAX, |x| x as u64)).str(&e.name);
            for p in &e.prov {
                h.u64(p.feature as u64).str(&p.instance).str(&p.role);
            }
        }
        for l in &cx.loops {
            h.u64(l.region as u64).u64((l.area < 0.0) as u64).u64(l.outer.map_or(u64::MAX, |x| x as u64));
            for &(e, f) in &l.edges {
                h.u64(e as u64 * 2 + f as u64);
            }
        }
        for r in &cx.regions {
            h.u64(r.kind as u64);
        }
        if cx.dim == 3 {
            h.u64(cx.faces.len() as u64).u64(cx.edges3.len() as u64).u64(cx.planar.len() as u64);
            for e in &cx.edges3 {
                h.str(&e.name).u64(e.v0 as u64).u64(e.v1 as u64).u64(e.faces.len() as u64);
                e.faces.iter().for_each(|&f| {
                    h.u64(f as u64);
                });
            }
            for f in &cx.faces {
                h.str(&f.name).u64(f.first.map_or(u64::MAX, |x| x as u64)).u64(f.second.map_or(u64::MAX, |x| x as u64));
                match f.geom {
                    crate::complex::FaceGeom::Lateral { edge, .. } => h.u64(1).u64(edge as u64),
                    crate::complex::FaceGeom::Cap { cell, .. } => h.u64(2).u64(cell as u64),
                    crate::complex::FaceGeom::Quadric(b) => h.u64(3).str(b.kind()),
                    crate::complex::FaceGeom::Planar { plane, cell } => h.u64(4).u64(plane as u64).u64(cell as u64),
                };
                h.u64(f.prov.len() as u64);
                for p in &f.prov {
                    h.u64(p.feature as u64).str(&p.instance).str(&p.role);
                }
            }
            for pd in &cx.planar {
                h.u64(Evaluated::partition_sig(&pd.cx));
            }
        }
        if let Some(st) = &cx.stack {
            h.u64(st.layers.len() as u64);
            for l in &st.layers {
                h.u64(l.region_ids.len() as u64);
                l.region_of.iter().for_each(|r| {
                    h.u64(r.map_or(u64::MAX, |x| x as u64));
                });
                h.u64(Evaluated::partition_sig(&l.partition));
            }
            h.u64(Evaluated::partition_sig(&st.overlay));
        }
        h.finish()
    }

    /// Hash of the structure of a 2D partition (used for the layers and the overlay of a stack).
    fn partition_sig(cx: &crate::complex::Complex) -> u64 {
        let mut h = Hasher64::new();
        h.u64(cx.regions.len() as u64).u64(cx.edges.len() as u64).u64(cx.vertices.len() as u64);
        for e in &cx.edges {
            h.str(crate::complex::curve_kind(&cx.curves[e.curve as usize])).u64(e.v0 as u64).u64(e.v1 as u64);
            h.u64(e.left.map_or(u64::MAX, |x| x as u64)).u64(e.right.map_or(u64::MAX, |x| x as u64));
        }
        for l in &cx.loops {
            h.u64(l.region as u64).u64(l.edges.len() as u64);
        }
        h.finish()
    }

    /// Hash of the xy geometry of the overlay of a layer stack (curves and edge ranges): unchanged when only z extents move.
    pub fn overlay_geometry_hash(&self) -> Option<u64> {
        let ov = &self.complex.as_ref()?.stack.as_ref()?.overlay;
        let mut h = Hasher64::new();
        for e in &ov.edges {
            ov.curves[e.curve as usize].hash_into(&mut h);
            h.f64(e.t0).f64(e.t1);
        }
        // curved bodies are not part of the overlay: any change to one is more than a z change
        for p in self.scene.as_ref()?.prims.iter().filter(|p| p.is_curved_solid()) {
            h.u64(p.key);
        }
        Some(h.finish())
    }
}

impl crate::complex::Complex {
    pub fn discretize_edge(&self, e: u32, o: DiscretizeOpts) -> Vec<(f64, V3)> {
        let (c, t0, t1) = self.curve_of(e);
        let sweep = t1 - t0;
        let len = self.edges[e as usize].length;
        let mut n = (len / o.max_len).ceil().max(1.0) as usize;
        match c {
            Curve::Line { .. } => {}
            Curve::Circle { r, .. } => {
                let half = (1.0 - o.max_dev / r).clamp(-1.0, 1.0).acos();
                n = n
                    .max((sweep / (2.0 * half).max(1e-3)).ceil() as usize)
                    .max((sweep / std::f64::consts::FRAC_PI_2).ceil() as usize);
            }
            Curve::Ellipse { .. } => n = n.max((sweep / (std::f64::consts::PI / 8.0)).ceil() as usize),
            Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => n = n.max(8),
        }
        let mut ts: Vec<f64> = (0..=n).map(|k| t0 + sweep * k as f64 / n as f64).collect();
        if matches!(c, Curve::Ellipse { .. } | Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }) {
            // refine where the sampled chord deviation is too large
            let mut k = 0;
            while k + 1 < ts.len() && ts.len() < 100_000 {
                if chord_dev(c, ts[k], ts[k + 1]) > o.max_dev || dist2(c.eval(ts[k]), c.eval(ts[k + 1])) > o.max_len {
                    ts.insert(k + 1, 0.5 * (ts[k] + ts[k + 1]));
                } else {
                    k += 1;
                }
            }
        }
        let last = ts.len() - 1;
        ts.iter().enumerate().map(|(i, &t)| (t, to3(c.eval(if i == last { t1 } else { t })))).collect()
    }
}

fn crease_closest_u01(cr: &crate::curve3::CreaseGeom, p: V3) -> (V3, f64) {
    let hit = cr.project(p);
    let u = match cr {
        crate::curve3::CreaseGeom::Analytic { t0, t1, .. } => {
            let dt = t1 - t0;
            if dt.abs() > 1e-30 {
                ((hit.t - t0) / dt).clamp(0.0, 1.0)
            } else {
                0.0
            }
        }
        _ => hit.t.clamp(0.0, 1.0),
    };
    (hit.p, u)
}

fn curve_min_radius(c: &Curve, t0: f64, t1: f64) -> f64 {
    let mut k = c.curvature(t0).abs().max(c.curvature(t1).abs());
    if c.periodic() {
        for q in 0..4 {
            let t = q as f64 * std::f64::consts::FRAC_PI_2;
            if c.in_range(t, t0, t1, 0.0) {
                k = k.max(c.curvature(t).abs());
            }
        }
    } else if matches!(c, Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }) {
        for q in 1..64 {
            let t = t0 + (t1 - t0) * q as f64 / 64.0;
            k = k.max(c.curvature(t).abs());
        }
    }
    if k == 0.0 {
        f64::INFINITY
    } else {
        1.0 / k
    }
}

fn chord_dev(c: &Curve, ta: f64, tb: f64) -> f64 {
    match c {
        Curve::Line { .. } => 0.0,
        Curve::Circle { r, .. } => r * (1.0 - (0.5 * (tb - ta).abs().min(std::f64::consts::TAU)).cos()),
        Curve::Ellipse { .. } | Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => {
            let (pa, pb) = (c.eval(ta), c.eval(tb));
            let d = sub2(pb, pa);
            let l = norm2(d);
            if l == 0.0 {
                // a closed chord: distance from its end point to the farthest sample
                return (1..32).map(|k| dist2(c.eval(ta + (tb - ta) * k as f64 / 32.0), pa)).fold(0.0, f64::max) * 0.5;
            }
            (1..32)
                .map(|k| {
                    let p = c.eval(ta + (tb - ta) * k as f64 / 32.0);
                    cross2(d, sub2(p, pa)).abs() / l
                })
                .fold(0.0, f64::max)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::DiscretizeOpts;
    use crate::complex::EdgeGeom;
    use crate::curve::Curve;
    use crate::diff::{diff, ChangeKind};
    use crate::eval::Tier;
    use crate::math::{add3, dot3, norm3, sub3, TAU};
    use crate::model::{Axis, Model, TStep};

    #[test]
    fn planar_3d_topology_signature_distinguishes_morph_from_remesh() {
        let make = |h: f64, cut_z: f64| {
            let mut m = Model::new_3d();
            let base = m.rect("p", (0.0, 0.0), (2.0, 2.0));
            let pyr = m.extrude_tapered("pyr", base, 0.0, h, 10.0);
            let cut = m.box_("cut", (-1.0, -1.0, cut_z), (3.0, 3.0, cut_z + 0.5));
            let part = m.difference("part", pyr, &[cut]);
            m.overlay(&[("part", part)]);
            m.eval(Tier::Complex).unwrap()
        };
        // Smooth morph: cut completely above pyramid (no intersection), height changes slightly.
        let a = make(2.0, 5.0);
        let b = make(2.2, 5.0);
        assert!(a.complex().stack.is_none(), "tapered prism must use planar path");
        assert_eq!(a.topology_signature(), b.topology_signature());
        assert_eq!(diff(&a, &b).kind, ChangeKind::Morph);

        // Topology change: cut slices across the pyramid mid-height, adding faces/edges.
        let c = make(2.0, 0.5);
        assert_ne!(a.topology_signature(), c.topology_signature());
        assert_eq!(diff(&a, &c).kind, ChangeKind::Remesh);
    }

    #[test]
    fn edge3_queries_cover_all_geom_variants_and_2d_calls_never_panic_in_3d() {
        let check_all_2d_dispatch_and_oob = |ev: &crate::eval::Evaluated| {
            let opts = DiscretizeOpts { max_dev: 1e-3, max_len: 0.4 };
            for e in (0..ev.edges3().len() as u32).chain([999_999, u32::MAX]) {
                let len = ev.length(e);
                let p = ev.edge_eval(e, 0.35);
                let tg = ev.edge_tangent(e, 0.35);
                let k = ev.edge_curvature(e, 0.35);
                let (cp, ct) = ev.edge_closest(e, [0.3, -0.4, 0.7]);
                let rmin = ev.min_radius_of_curvature(e);
                let cdev = ev.chord_deviation(e, 0.1, 0.4);
                let (mt, mp) = ev.point_at_mid(e, 0.1, 0.4);
                let pm = ev.project_midpoint(e, p, cp);
                let disc = ev.discretize_edge(e, opts);
                let poly: Vec<_> = disc.iter().map(|x| x.1).collect();
                let fdev = ev.facet_deviation(e, &poly);
                assert!(
                    len.is_finite()
                        && k.is_finite()
                        && ct.is_finite()
                        && cdev.is_finite()
                        && mt.is_finite()
                        && fdev.is_finite()
                );
                assert!(p.iter().all(|v| v.is_finite()) && tg.iter().all(|v| v.is_finite()));
                assert!(
                    cp.iter().all(|v| v.is_finite())
                        && mp.iter().all(|v| v.is_finite())
                        && pm.iter().all(|v| v.is_finite())
                );
                assert!(rmin > 0.0);
                if (e as usize) >= ev.edges3().len() {
                    assert_eq!(len, 0.0);
                    assert_eq!(p, [0.0; 3]);
                    assert_eq!(tg, [0.0; 3]);
                    assert_eq!(k, 0.0);
                    assert_eq!((cp, ct), ([0.0; 3], 0.0));
                    assert_eq!(rmin, f64::INFINITY);
                    assert_eq!(cdev, 0.0);
                    assert_eq!(fdev, 0.0);
                    assert!(disc.is_empty());
                }
            }
        };

        // 1. Polyhedral model -> EdgeGeom::Segment
        let mut mp = Model::new_3d();
        let bx = mp.box_("bx", (0.0, 0.0, 0.0), (2.0, 1.0, 3.0));
        let turned = mp.transform(
            "turned",
            bx,
            vec![TStep::Rotate { axis: Axis::X, deg: 25.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
        );
        mp.overlay(&[("bx", turned)]);
        let ev_seg = mp.eval(Tier::Complex).unwrap();
        assert_eq!(ev_seg.edges3().len(), 12);
        for (ei, ed3) in ev_seg.edges3().iter().enumerate() {
            let e = ei as u32;
            assert!(matches!(ed3.geom, EdgeGeom::Segment { .. }));
            assert!((ev_seg.edge3_length(e) - ed3.length).abs() < 1e-12);
            let p0 = ev_seg.edge3_eval(e, 0.0);
            let p1 = ev_seg.edge3_eval(e, 1.0);
            assert!(norm3(sub3(p0, ev_seg.vertices()[ed3.v0 as usize].p)) < 1e-10);
            assert!(norm3(sub3(p1, ev_seg.vertices()[ed3.v1 as usize].p)) < 1e-10);
            let tg = ev_seg.edge3_tangent(e, 0.4);
            assert!((norm3(tg) - 1.0).abs() < 1e-12);
            assert!((dot3(tg, sub3(p1, p0)) - ed3.length).abs() < 1e-10);
            assert_eq!(ev_seg.edge3_curvature(e, 0.4), 0.0);
            assert_eq!(ev_seg.min_radius_of_curvature3(e), f64::INFINITY);
            assert_eq!(ev_seg.chord_deviation3(e, 0.2, 0.8), 0.0);
            let (mt, mp_pt) = ev_seg.point_at_mid3(e, 0.2, 0.8);
            assert!((mt - 0.5).abs() < 1e-12 && norm3(sub3(mp_pt, ev_seg.edge3_eval(e, 0.5))) < 1e-12);
            let disc = ev_seg.discretize_edge3(e, DiscretizeOpts { max_dev: 1e-3, max_len: 0.45 });
            assert_eq!(disc.first().unwrap().0, 0.0);
            assert_eq!(disc.last().unwrap().0, 1.0);
            assert!(disc.windows(2).all(|w| norm3(sub3(w[1].1, w[0].1)) <= 0.45 + 1e-12));
            let poly: Vec<_> = disc.iter().map(|x| x.1).collect();
            assert!(ev_seg.facet_deviation3(e, &poly) < 1e-12);
        }
        check_all_2d_dispatch_and_oob(&ev_seg);

        // 2. Stack + curved bodies model -> Vertical, Horizontal (Line, Circle, Ellipse), and Circle (cone rim)
        let mut ms = Model::new_3d();
        let host = ms.box_("host", (-10.0, -10.0, -2.0), (10.0, 10.0, 6.0));
        let cyl = ms.cylinder("cyl", (-5.0, -4.0, 0.0), 1.2, 2.5);
        let ell_p = ms.ellipse("ell_p", (-5.0, 4.0), (2.0, 1.0), 20.0);
        let ell_ext = ms.extrude_along("ell_ext", Axis::Z, ell_p, 0.0, 2.5);
        let cone = ms.cone("cone", (4.0, 0.0, 0.0), 1.5, 0.6, 2.0);
        ms.overlay(&[("host", host), ("cyl", cyl), ("ell", ell_ext), ("cone", cone)]);
        let ev = ms.eval(Tier::Complex).unwrap();
        let ov = &ev.layer_stack().unwrap().overlay;

        let (mut saw_vert, mut saw_hline, mut saw_hcirc, mut saw_hell, mut saw_circ3) =
            (false, false, false, false, false);
        let opts = DiscretizeOpts { max_dev: 1e-3, max_len: 0.5 };

        for (ei, ed3) in ev.edges3().iter().enumerate() {
            let e = ei as u32;
            let p0 = ev.edge3_eval(e, 0.0);
            let p1 = ev.edge3_eval(e, 1.0);
            assert!(norm3(sub3(p0, ev.vertices()[ed3.v0 as usize].p)) < 1e-9);
            assert!(norm3(sub3(p1, ev.vertices()[ed3.v1 as usize].p)) < 1e-9);

            // Finite-difference tangent check at t = 0.37
            let eps = 1e-7;
            let fd = sub3(ev.edge3_eval(e, 0.37 + eps), ev.edge3_eval(e, 0.37 - eps));
            let fd_u = crate::math::unit3(fd);
            let tg = ev.edge3_tangent(e, 0.37);
            assert!((norm3(tg) - 1.0).abs() < 1e-12);
            assert!(norm3(sub3(tg, fd_u)) < 1e-5, "tangent mismatch on edge {e}: tg={tg:?} fd={fd_u:?}");

            // Closest point round-trip + orthogonal normal offset projection
            let pt_on = ev.edge3_eval(e, 0.37);
            let (q_on, t_on) = ev.edge3_closest(e, pt_on);
            assert!(norm3(sub3(q_on, pt_on)) < 1e-10 && (t_on - 0.37).abs() < 1e-8);
            let off_probe = add3(pt_on, [0.03, -0.02, 0.01]);
            let (q_off, t_off) = ev.edge3_closest(e, off_probe);
            assert!(t_off > 0.0 && t_off < 1.0);
            let tg_off = ev.edge3_tangent(e, t_off);
            assert!(dot3(sub3(off_probe, q_off), tg_off).abs() < 1e-6);

            // Discretization bounds: chord_deviation3 <= max_dev, facet_deviation3 <= max_dev, chord len <= max_len
            let disc = ev.discretize_edge3(e, opts);
            assert_eq!(disc.first().unwrap().0, 0.0);
            assert_eq!(disc.last().unwrap().0, 1.0);
            for w in disc.windows(2) {
                assert!(ev.chord_deviation3(e, w[0].0, w[1].0) <= opts.max_dev * 1.0001 + 1e-14);
                assert!(norm3(sub3(w[1].1, w[0].1)) <= opts.max_len + 1e-10);
                let (tm, pm) = ev.point_at_mid3(e, w[0].0, w[1].0);
                assert!(tm >= w[0].0 - 1e-12 && tm <= w[1].0 + 1e-12);
                assert!(norm3(sub3(ev.edge3_closest(e, pm).0, pm)) < 1e-10);
                let pm2 = ev.project_midpoint3(e, w[0].1, w[1].1);
                assert!(norm3(sub3(pm2, pm)) < 1e-9);
            }
            let poly: Vec<_> = disc.iter().map(|x| x.1).collect();
            assert!(ev.facet_deviation3(e, &poly) <= opts.max_dev * 1.0001 + 1e-13);

            match ed3.geom {
                EdgeGeom::Vertical { .. } => {
                    saw_vert = true;
                    assert_eq!(ev.edge3_curvature(e, 0.5), 0.0);
                    assert_eq!(ev.min_radius_of_curvature3(e), f64::INFINITY);
                }
                EdgeGeom::Horizontal { edge, .. } => match ov.curves[ov.edges[edge as usize].curve as usize] {
                    Curve::Line { .. } => {
                        saw_hline = true;
                        assert_eq!(ev.edge3_curvature(e, 0.5), 0.0);
                        assert_eq!(ev.min_radius_of_curvature3(e), f64::INFINITY);
                    }
                    Curve::Circle { r, .. } => {
                        saw_hcirc = true;
                        assert!((ev.edge3_curvature(e, 0.5) - 1.0 / r).abs() < 1e-12);
                        assert!((ev.min_radius_of_curvature3(e) - r).abs() < 1e-12);
                    }
                    Curve::Ellipse { a, b, .. } => {
                        saw_hell = true;
                        let r_min = a.min(b).powi(2) / a.max(b);
                        assert!((ev.min_radius_of_curvature3(e) - r_min).abs() < 1e-12);
                        assert!(ev.edge3_curvature(e, 0.25) > 0.0);
                    }
                    _ => {}
                },
                EdgeGeom::Circle { r, .. } => {
                    saw_circ3 = true;
                    assert!((ev.edge3_length(e) - TAU * r).abs() < 1e-12);
                    assert!((ev.edge3_curvature(e, 0.5) - 1.0 / r).abs() < 1e-12);
                    assert!((ev.min_radius_of_curvature3(e) - r).abs() < 1e-12);
                    // Seam-crossing midpoint check across t = 1.0
                    let (t_seam, p_seam) = ev.point_at_mid3(e, 0.96, 1.04);
                    assert!((t_seam - 1.0).abs() < 1e-12);
                    assert!(norm3(sub3(p_seam, p0)) < 1e-12);
                }
                EdgeGeom::Segment { .. } => {}
            }
        }
        assert!(saw_vert && saw_hline && saw_hcirc && saw_hell && saw_circ3);
        check_all_2d_dispatch_and_oob(&ev);
    }
}
