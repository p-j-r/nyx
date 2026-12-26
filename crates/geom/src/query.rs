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

use crate::bvh::{AabbBvh3, Bbox3};
use crate::complex::{Complex, EdgeGeom, FaceGeom};
use crate::curve::Curve;
use crate::error::{GeomError, GeomResult};
use crate::eval::Evaluated;
use crate::math::*;
use crate::select::{EntityKind, EntitySet, Selector};
use crate::sim::EntityRef;
use crate::surface3::{Cylinder3, Sphere3};
use std::collections::{BTreeSet, BinaryHeap};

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

/// Topological / geometric clearance status returned by [`Evaluated::clearance`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ClearanceStatus {
    Flush,
    NearGap,
    Intersecting,
    Disjoint,
}

/// Exact minimum Euclidean clearance between two resolved selector sets, with witness points in world coordinates.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ClearanceReport {
    pub distance: f64,
    pub status: ClearanceStatus,
    pub witness_a: [f64; 3],
    pub witness_b: [f64; 3],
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
    /// High-accuracy analytic curved volume of a 3D region (using exact `Surface3` + `CreaseGeom` quadrature).
    pub fn analytic_volume(&self, region: u32) -> f64 {
        crate::cad3::analytic_region_volume_and_area(self, region).0
    }
    /// High-accuracy analytic curved boundary surface area of a 3D region.
    pub fn analytic_surface_area(&self, region: u32) -> f64 {
        crate::cad3::analytic_region_volume_and_area(self, region).1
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
        self.discretize_edge_with_max_arc(e, o, std::f64::consts::FRAC_PI_2)
    }

    /// Like [`Self::discretize_edge`], capping circular arc step angles at `max_arc_rad` radians.
    pub fn discretize_edge_with_max_arc(&self, e: u32, o: DiscretizeOpts, max_arc_rad: f64) -> Vec<(f64, V3)> {
        let (c, t0, t1) = self.curve_of(e);
        let sweep = t1 - t0;
        let len = self.edges[e as usize].length;
        let mut n = (len / o.max_len).ceil().max(1.0) as usize;
        match c {
            Curve::Line { .. } => {}
            Curve::Circle { r, .. } => {
                let half = (1.0 - o.max_dev / r).clamp(-1.0, 1.0).acos();
                let arc_cap = max_arc_rad.max(1e-3);
                n = n.max((sweep / (2.0 * half).max(1e-3)).ceil() as usize).max((sweep / arc_cap).ceil() as usize);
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

// ============================================================================
// Exact Euclidean Clearance Engine (2D & 3D, BVH-accelerated)
// ============================================================================

impl Evaluated {
    /// Computes exact minimum Euclidean clearance between two resolved selector sets (`sel_a`, `sel_b`)
    /// with witness points `witness_a` and `witness_b` in world coordinates.
    pub fn clearance(&self, sel_a: &Selector, sel_b: &Selector) -> GeomResult<ClearanceReport> {
        let Some(cx) = self.complex.as_ref() else {
            return Err(GeomError("clearance requires an evaluation at Tier::Complex or higher".into()));
        };
        let ra = self.resolve(sel_a)?;
        let rb = self.resolve(sel_b)?;
        if ra.set.ids.is_empty() {
            return Err(GeomError(format!("clearance: selector '{sel_a}' matches nothing")));
        }
        if rb.set.ids.is_empty() {
            return Err(GeomError(format!("clearance: selector '{sel_b}' matches nothing")));
        }

        // 1. Fast topological intersection / shared-entity / shared-boundary checks.
        if ra.set.kind == EntityKind::Regions && rb.set.kind == EntityKind::Regions {
            let mut i = 0usize;
            let mut j = 0usize;
            while i < ra.set.ids.len() && j < rb.set.ids.len() {
                match ra.set.ids[i].cmp(&rb.set.ids[j]) {
                    std::cmp::Ordering::Equal => {
                        let rid = ra.set.ids[i];
                        let p = region_interior_witness(cx, rid);
                        return Ok(ClearanceReport {
                            distance: 0.0,
                            status: ClearanceStatus::Intersecting,
                            witness_a: p,
                            witness_b: p,
                        });
                    }
                    std::cmp::Ordering::Less => i += 1,
                    std::cmp::Ordering::Greater => j += 1,
                }
            }
            let set_a: BTreeSet<u32> = ra.set.ids.iter().copied().collect();
            let set_b: BTreeSet<u32> = rb.set.ids.iter().copied().collect();
            for fi in 0..cx.facet_count() as u32 {
                let (s0, s1) = cx.facet_sides(fi);
                let hit = (s0.is_some_and(|r| set_a.contains(&r)) && s1.is_some_and(|r| set_b.contains(&r)))
                    || (s1.is_some_and(|r| set_a.contains(&r)) && s0.is_some_and(|r| set_b.contains(&r)));
                if hit {
                    let p = facet_witness_world(cx, fi);
                    return Ok(ClearanceReport {
                        distance: 0.0,
                        status: ClearanceStatus::Flush,
                        witness_a: p,
                        witness_b: p,
                    });
                }
            }
        } else if ra.set.kind == rb.set.kind {
            let mut i = 0usize;
            let mut j = 0usize;
            while i < ra.set.ids.len() && j < rb.set.ids.len() {
                match ra.set.ids[i].cmp(&rb.set.ids[j]) {
                    std::cmp::Ordering::Equal => {
                        let id = ra.set.ids[i];
                        let p = entity_witness_world(self, ra.set.kind, id);
                        return Ok(ClearanceReport {
                            distance: 0.0,
                            status: ClearanceStatus::Flush,
                            witness_a: p,
                            witness_b: p,
                        });
                    }
                    std::cmp::Ordering::Less => i += 1,
                    std::cmp::Ordering::Greater => j += 1,
                }
            }
        }

        // Check shared vertices (and shared facets for mixed Region/Facet selections).
        let verts_a = entity_set_vertices(cx, &ra.set);
        let verts_b = entity_set_vertices(cx, &rb.set);
        for &va in &verts_a {
            if verts_b.contains(&va) {
                let p = cx.vertices[va as usize].p;
                return Ok(ClearanceReport {
                    distance: 0.0,
                    status: ClearanceStatus::Flush,
                    witness_a: p,
                    witness_b: p,
                });
            }
        }

        // 2. Exact geometric minimum distance via BVH-accelerated entity-pair evaluation.
        let (dist, wa, wb) =
            if cx.dim == 2 { clearance_2d(cx, &ra.set, &rb.set) } else { clearance_3d(self, &ra.set, &rb.set) };

        let tol = self.tol();
        let snap_zero = 1e-15 * self.bounds().diagonal();
        let (distance, status) = if dist <= snap_zero {
            (0.0, ClearanceStatus::Flush)
        } else if dist < 10.0 * tol {
            (dist, ClearanceStatus::NearGap)
        } else {
            (dist, ClearanceStatus::Disjoint)
        };
        Ok(ClearanceReport { distance, status, witness_a: wa, witness_b: wb })
    }
}

fn region_interior_witness(cx: &Complex, rid: u32) -> V3 {
    if cx.dim == 2 {
        if let Some(q) = crate::stack::interior_point(cx, rid) {
            return cx.wv(to3(q));
        }
    }
    cx.regions.get(rid as usize).map_or([0.0; 3], |r| r.bbox.center())
}

fn facet_witness_world(cx: &Complex, fi: u32) -> V3 {
    if cx.dim == 2 {
        if let Some(ed) = cx.edges.get(fi as usize) {
            return cx.wv(cx.edge_point(fi, 0.5 * (ed.t0 + ed.t1)));
        }
    }
    if let Some(f) = cx.faces.get(fi as usize) {
        let p = cx.facet_project(fi, f.bbox.center());
        if p.iter().all(|x| x.is_finite()) {
            return p;
        }
    }
    cx.facet_samples(fi).into_iter().next().unwrap_or([0.0; 3])
}

fn entity_witness_world(ev: &Evaluated, kind: EntityKind, id: u32) -> V3 {
    let cx = ev.complex();
    match kind {
        EntityKind::Regions => region_interior_witness(cx, id),
        EntityKind::Faces => facet_witness_world(cx, id),
        EntityKind::Edges => {
            if cx.dim == 2 {
                facet_witness_world(cx, id)
            } else {
                ev.edge3_eval(id, 0.5)
            }
        }
        EntityKind::Vertices => cx.vertices.get(id as usize).map_or([0.0; 3], |v| v.p),
    }
}

fn entity_set_vertices(cx: &Complex, set: &EntitySet) -> BTreeSet<u32> {
    let mut out = BTreeSet::new();
    match set.kind {
        EntityKind::Vertices => {
            out.extend(set.ids.iter().copied());
        }
        EntityKind::Edges if cx.dim == 2 => {
            for &ei in &set.ids {
                if let Some(e) = cx.edges.get(ei as usize) {
                    out.insert(e.v0);
                    out.insert(e.v1);
                }
            }
        }
        EntityKind::Edges => {
            for &ei in &set.ids {
                if let Some(e) = cx.edges3.get(ei as usize) {
                    out.insert(e.v0);
                    out.insert(e.v1);
                }
            }
        }
        EntityKind::Faces => {
            let fset: BTreeSet<u32> = set.ids.iter().copied().collect();
            for e in &cx.edges3 {
                if e.faces.iter().any(|fi| fset.contains(fi)) {
                    out.insert(e.v0);
                    out.insert(e.v1);
                }
            }
        }
        EntityKind::Regions => {
            let rset: BTreeSet<u32> = set.ids.iter().copied().collect();
            if cx.dim == 2 {
                for e in &cx.edges {
                    if e.left.is_some_and(|r| rset.contains(&r)) || e.right.is_some_and(|r| rset.contains(&r)) {
                        out.insert(e.v0);
                        out.insert(e.v1);
                    }
                }
            } else {
                let fset: BTreeSet<u32> = cx
                    .faces
                    .iter()
                    .enumerate()
                    .filter(|(_, f)| {
                        f.first.is_some_and(|r| rset.contains(&r)) || f.second.is_some_and(|r| rset.contains(&r))
                    })
                    .map(|(i, _)| i as u32)
                    .collect();
                for e in &cx.edges3 {
                    if e.faces.iter().any(|fi| fset.contains(fi)) {
                        out.insert(e.v0);
                        out.insert(e.v1);
                    }
                }
            }
        }
    }
    out
}

#[derive(Clone, Copy, PartialEq)]
struct BvhNodeCand {
    d2: f64,
    node: u32,
}

impl Eq for BvhNodeCand {}

impl Ord for BvhNodeCand {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other.d2.total_cmp(&self.d2).then_with(|| other.node.cmp(&self.node))
    }
}

impl PartialOrd for BvhNodeCand {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

#[inline]
pub(crate) fn aabb_dist_sq(a: &Aabb, b: &Aabb) -> f64 {
    if a.is_empty() || b.is_empty() {
        return f64::INFINITY;
    }
    let mut d2 = 0.0;
    for k in 0..3 {
        let gap = (a.lo[k] - b.hi[k]).max(b.lo[k] - a.hi[k]).max(0.0);
        d2 += gap * gap;
    }
    d2
}

#[inline]
fn bbox3_dist_sq(a: &Bbox3, b: &Bbox3) -> f64 {
    if a.is_empty() || b.is_empty() {
        return f64::INFINITY;
    }
    let mut d2 = 0.0;
    for k in 0..3 {
        let gap = (a.lo[k] - b.hi[k]).max(b.lo[k] - a.hi[k]).max(0.0);
        d2 += gap * gap;
    }
    d2
}

fn bvh_best_first(bvh: &AabbBvh3, target: &Bbox3, best_d2: &mut f64, mut eval_leaf: impl FnMut(u32, &mut f64)) {
    if bvh.is_empty() || target.is_empty() {
        return;
    }
    let root_d2 = bbox3_dist_sq(&bvh.nodes[0].bbox, target);
    if root_d2 >= *best_d2 {
        return;
    }
    let mut heap = BinaryHeap::new();
    heap.push(BvhNodeCand { d2: root_d2, node: 0 });
    while let Some(BvhNodeCand { d2, node }) = heap.pop() {
        if d2 >= *best_d2 {
            break;
        }
        let n = &bvh.nodes[node as usize];
        if n.count > 0 {
            let start = n.left_or_start as usize;
            let end = start + n.count as usize;
            let mut leaf_items: Vec<(f64, u32)> = bvh.items[start..end]
                .iter()
                .map(|&id| (bbox3_dist_sq(&bvh.item_boxes[id as usize], target), id))
                .collect();
            leaf_items.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            for (ld2, id) in leaf_items {
                if ld2 >= *best_d2 {
                    break;
                }
                eval_leaf(id, best_d2);
            }
        } else {
            for child in [n.left_or_start, n.right] {
                let cd2 = bbox3_dist_sq(&bvh.nodes[child as usize].bbox, target);
                if cd2 < *best_d2 {
                    heap.push(BvhNodeCand { d2: cd2, node: child });
                }
            }
        }
    }
}

enum Target2d {
    Points(Vec<V3>),
    Edges(Vec<u32>),
    Boxes(Vec<Aabb>),
}

fn build_target_2d(cx: &Complex, set: &EntitySet) -> Target2d {
    match set.kind {
        EntityKind::Vertices => Target2d::Points(set.ids.iter().map(|&v| cx.vertices[v as usize].p).collect()),
        EntityKind::Edges => Target2d::Edges(set.ids.clone()),
        EntityKind::Regions => {
            let rset: BTreeSet<u32> = set.ids.iter().copied().collect();
            let edges: Vec<u32> = (0..cx.edges.len() as u32)
                .filter(|&ei| {
                    let e = &cx.edges[ei as usize];
                    e.left.is_some_and(|r| rset.contains(&r)) ^ e.right.is_some_and(|r| rset.contains(&r))
                })
                .collect();
            if edges.is_empty() {
                Target2d::Boxes(set.ids.iter().map(|&r| cx.regions[r as usize].bbox).collect())
            } else {
                Target2d::Edges(edges)
            }
        }
        EntityKind::Faces => Target2d::Edges(vec![]),
    }
}

fn clearance_2d(cx: &Complex, sa: &EntitySet, sb: &EntitySet) -> (f64, V3, V3) {
    let ta = build_target_2d(cx, sa);
    let tb = build_target_2d(cx, sb);
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let mut update = |d: f64, a: V3, b: V3| {
        if d < best.0 {
            best = (d, a, b);
        }
    };
    match (&ta, &tb) {
        (Target2d::Points(pa), Target2d::Points(pb)) => {
            for &a in pa {
                for &b in pb {
                    update(norm3(sub3(a, b)), a, b);
                }
            }
        }
        (Target2d::Points(pts), Target2d::Edges(edges)) => {
            let (d, q_pt, q_ed) = points_edges_closest_2d(cx, pts, edges);
            update(d, q_pt, q_ed);
        }
        (Target2d::Edges(edges), Target2d::Points(pts)) => {
            let (d, q_pt, q_ed) = points_edges_closest_2d(cx, pts, edges);
            update(d, q_ed, q_pt);
        }
        (Target2d::Edges(ea), Target2d::Edges(eb)) => {
            let (d, wa, wb) = edges_edges_closest_2d(cx, ea, eb);
            update(d, wa, wb);
        }
        (Target2d::Boxes(ba), Target2d::Boxes(bb)) => {
            for a in ba {
                for b in bb {
                    let (d, pa, pb) = box_box_closest_3d(a, b);
                    update(d, pa, pb);
                }
            }
        }
        (Target2d::Points(pts), Target2d::Boxes(boxes)) => {
            for &p in pts {
                for b in boxes {
                    let q = clamp_point_box(p, b);
                    update(norm3(sub3(p, q)), p, q);
                }
            }
        }
        (Target2d::Boxes(boxes), Target2d::Points(pts)) => {
            for &p in pts {
                for b in boxes {
                    let q = clamp_point_box(p, b);
                    update(norm3(sub3(p, q)), q, p);
                }
            }
        }
        (Target2d::Edges(edges), Target2d::Boxes(boxes)) => {
            let (d, qa, qb) = edges_boxes_closest_2d(cx, edges, boxes);
            update(d, qa, qb);
        }
        (Target2d::Boxes(boxes), Target2d::Edges(edges)) => {
            let (d, qa, qb) = edges_boxes_closest_2d(cx, edges, boxes);
            update(d, qb, qa);
        }
    }
    best
}

fn points_edges_closest_2d(cx: &Complex, pts: &[V3], edges: &[u32]) -> (f64, V3, V3) {
    let boxes: Vec<Bbox3> = edges.iter().map(|&e| Bbox3::from_aabb(&cx.edges[e as usize].bbox)).collect();
    let bvh = AabbBvh3::build(boxes);
    let mut best_d2 = f64::INFINITY;
    let mut best = ([0.0; 3], [0.0; 3]);
    for &p in pts {
        let p_int = cx.iv(p);
        let p_box = Bbox3::new(p, p);
        bvh_best_first(&bvh, &p_box, &mut best_d2, |idx, d2_lim| {
            let ei = edges[idx as usize];
            let (_, q2) = cx.edge_closest(ei, [p_int[0], p_int[1]]);
            let qw = cx.wv(to3(q2));
            let diff = sub3(p, qw);
            let d2 = dot3(diff, diff);
            if d2 < *d2_lim {
                *d2_lim = d2;
                best = (p, qw);
            }
        });
    }
    (best_d2.sqrt(), best.0, best.1)
}

fn edges_edges_closest_2d(cx: &Complex, ea: &[u32], eb: &[u32]) -> (f64, V3, V3) {
    let boxes_b: Vec<Bbox3> = eb.iter().map(|&e| Bbox3::from_aabb(&cx.edges[e as usize].bbox)).collect();
    let bvh_b = AabbBvh3::build(boxes_b);
    let root_b = bvh_b.root_bbox();
    let mut order_a: Vec<(f64, u32)> =
        ea.iter().map(|&e| (bbox3_dist_sq(&Bbox3::from_aabb(&cx.edges[e as usize].bbox), &root_b), e)).collect();
    order_a.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));

    let mut best_d2 = f64::INFINITY;
    let mut best = ([0.0; 3], [0.0; 3]);
    for (lb_a, e1) in order_a {
        if lb_a >= best_d2 {
            break;
        }
        let bb_a = Bbox3::from_aabb(&cx.edges[e1 as usize].bbox);
        bvh_best_first(&bvh_b, &bb_a, &mut best_d2, |idx, d2_lim| {
            let e2 = eb[idx as usize];
            let (d, q1, q2) = edge_edge_closest_2d_internal(cx, e1, e2);
            let d2 = d * d;
            if d2 < *d2_lim {
                *d2_lim = d2;
                best = (cx.wv(to3(q1)), cx.wv(to3(q2)));
            }
        });
    }
    (best_d2.sqrt(), best.0, best.1)
}

fn edges_boxes_closest_2d(cx: &Complex, edges: &[u32], boxes: &[Aabb]) -> (f64, V3, V3) {
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    for &ei in edges {
        let ed = &cx.edges[ei as usize];
        for bx in boxes {
            if aabb_dist_sq(&ed.bbox, bx).sqrt() >= best.0 {
                continue;
            }
            let segs = [
                ([bx.lo[0], bx.lo[2]], [bx.hi[0], bx.lo[2]]),
                ([bx.hi[0], bx.lo[2]], [bx.hi[0], bx.hi[2]]),
                ([bx.hi[0], bx.hi[2]], [bx.lo[0], bx.hi[2]]),
                ([bx.lo[0], bx.hi[2]], [bx.lo[0], bx.lo[2]]),
            ];
            let c = &cx.curves[ed.curve as usize];
            let p_mid = c.eval(0.5 * (ed.t0 + ed.t1));
            if bx.contains(cx.wv(to3(p_mid))) {
                let w = cx.wv(to3(p_mid));
                return (0.0, w, w);
            }
            for (b0, b1) in segs {
                let d_vec = sub2(b1, b0);
                let len = norm2(d_vec);
                if len <= 1e-300 {
                    continue;
                }
                let line = Curve::Line { o: b0, d: mul2(d_vec, 1.0 / len) };
                let (d, q1, q2) = curve_curve_closest_2d(c, ed.t0, ed.t1, &line, 0.0, len);
                if d < best.0 {
                    best = (d, cx.wv(to3(q1)), cx.wv(to3(q2)));
                }
            }
        }
    }
    best
}

pub(crate) fn edge_edge_closest_2d_internal(cx: &Complex, ea: u32, eb: u32) -> (f64, V2, V2) {
    let a = &cx.edges[ea as usize];
    let b = &cx.edges[eb as usize];
    if a.v0 == b.v0 || a.v0 == b.v1 {
        let p = [cx.iv(cx.vertices[a.v0 as usize].p)[0], cx.iv(cx.vertices[a.v0 as usize].p)[1]];
        return (0.0, p, p);
    }
    if a.v1 == b.v0 || a.v1 == b.v1 {
        let p = [cx.iv(cx.vertices[a.v1 as usize].p)[0], cx.iv(cx.vertices[a.v1 as usize].p)[1]];
        return (0.0, p, p);
    }
    curve_curve_closest_2d(&cx.curves[a.curve as usize], a.t0, a.t1, &cx.curves[b.curve as usize], b.t0, b.t1)
}

pub(crate) fn curve_curve_closest_2d(ca: &Curve, ta0: f64, ta1: f64, cb: &Curve, tb0: f64, tb1: f64) -> (f64, V2, V2) {
    match (ca, cb) {
        (Curve::Line { .. }, Curve::Line { .. }) => {
            seg_seg_closest_2d(ca.eval(ta0), ca.eval(ta1), cb.eval(tb0), cb.eval(tb1))
        }
        (Curve::Line { .. }, Curve::Circle { c, r }) => {
            seg_circle_arc_closest_2d(ca.eval(ta0), ca.eval(ta1), *c, *r, tb0, tb1)
        }
        (Curve::Circle { c, r }, Curve::Line { .. }) => {
            let (d, q_seg, q_arc) = seg_circle_arc_closest_2d(cb.eval(tb0), cb.eval(tb1), *c, *r, ta0, ta1);
            (d, q_arc, q_seg)
        }
        (Curve::Circle { c: ca_c, r: ra }, Curve::Circle { c: cb_c, r: rb }) => {
            circle_arc_circle_arc_closest_2d((*ca_c, *ra, ta0, ta1), (*cb_c, *rb, tb0, tb1))
        }
        _ => general_curve_closest_2d(ca, ta0, ta1, cb, tb0, tb1),
    }
}

fn seg_seg_closest_2d(a0: V2, a1: V2, b0: V2, b1: V2) -> (f64, V2, V2) {
    let (d, qa, qb) = seg_seg_closest_3d(to3(a0), to3(a1), to3(b0), to3(b1));
    (d, [qa[0], qa[1]], [qb[0], qb[1]])
}

fn seg_closest_2d(a0: V2, a1: V2, p: V2) -> V2 {
    let d = sub2(a1, a0);
    let dd = dot2(d, d);
    if dd <= 0.0 {
        return a0;
    }
    let t = (dot2(sub2(p, a0), d) / dd).clamp(0.0, 1.0);
    add2(a0, mul2(d, t))
}

fn arc_closest_2d(c: V2, r: f64, t0: f64, t1: f64, p: V2) -> V2 {
    let curve = Curve::Circle { c, r };
    let v = sub2(p, c);
    let ang = if v == [0.0, 0.0] { t0 } else { v[1].atan2(v[0]).rem_euclid(TAU) };
    if curve.in_range(ang, t0, t1, 0.0) {
        curve.eval(ang)
    } else {
        let pa = curve.eval(t0);
        let pb = curve.eval(t1);
        if dist2(p, pa) <= dist2(p, pb) {
            pa
        } else {
            pb
        }
    }
}

fn seg_circle_arc_closest_2d(a0: V2, a1: V2, c: V2, r: f64, t0: f64, t1: f64) -> (f64, V2, V2) {
    let arc = Curve::Circle { c, r };
    let seg_vec = sub2(a1, a0);
    let len = norm2(seg_vec);
    if len > 0.0 {
        let dir = mul2(seg_vec, 1.0 / len);
        let w = sub2(a0, c);
        let b = dot2(w, dir);
        let c0 = dot2(w, w) - r * r;
        let disc = b * b - c0;
        if disc >= 0.0 {
            let sq = disc.sqrt();
            for s in [-b - sq, -b + sq] {
                if s >= -1e-13 * len && s <= len * (1.0 + 1e-13) {
                    let q = add2(a0, mul2(dir, s.clamp(0.0, len)));
                    let ang = (q[1] - c[1]).atan2(q[0] - c[0]).rem_euclid(TAU);
                    if arc.in_range(ang, t0, t1, 1e-12) {
                        let qa = arc.eval(arc.param_in(ang, t0).clamp(t0, t1));
                        return (dist2(q, qa), q, qa);
                    }
                }
            }
        }
    }
    let mut best = (f64::INFINITY, a0, arc.eval(t0));
    let mut upd = |qs: V2, qa: V2| {
        let d = dist2(qs, qa);
        if d < best.0 {
            best = (d, qs, qa);
        }
    };
    let q_c = seg_closest_2d(a0, a1, c);
    upd(q_c, arc_closest_2d(c, r, t0, t1, q_c));
    upd(a0, arc_closest_2d(c, r, t0, t1, a0));
    upd(a1, arc_closest_2d(c, r, t0, t1, a1));
    let p0 = arc.eval(t0);
    let p1 = arc.eval(t1);
    upd(seg_closest_2d(a0, a1, p0), p0);
    upd(seg_closest_2d(a0, a1, p1), p1);
    best
}

fn circle_arc_circle_arc_closest_2d(arc_a_spec: (V2, f64, f64, f64), arc_b_spec: (V2, f64, f64, f64)) -> (f64, V2, V2) {
    let (ca, ra, ta0, ta1) = arc_a_spec;
    let (cb, rb, tb0, tb1) = arc_b_spec;
    let arc_a = Curve::Circle { c: ca, r: ra };
    let arc_b = Curve::Circle { c: cb, r: rb };
    let dc = sub2(cb, ca);
    let d = norm2(dc);
    let mut best = (f64::INFINITY, arc_a.eval(ta0), arc_b.eval(tb0));
    let mut upd = |qa: V2, qb: V2| {
        let dist = dist2(qa, qb);
        if dist < best.0 {
            best = (dist, qa, qb);
        }
    };

    if d > 1e-15 * (ra + rb).max(1.0) && d <= ra + rb + 1e-12 * (ra + rb) && d >= (ra - rb).abs() - 1e-12 * (ra + rb) {
        let x = ((d * d - rb * rb + ra * ra) / (2.0 * d)).clamp(-ra, ra);
        let h = (ra * ra - x * x).max(0.0).sqrt();
        let ex = mul2(dc, 1.0 / d);
        let ey = [-ex[1], ex[0]];
        for sgn in [-1.0, 1.0] {
            let p = add2(ca, add2(mul2(ex, x), mul2(ey, sgn * h)));
            let ang_a = (p[1] - ca[1]).atan2(p[0] - ca[0]).rem_euclid(TAU);
            let ang_b = (p[1] - cb[1]).atan2(p[0] - cb[0]).rem_euclid(TAU);
            if arc_a.in_range(ang_a, ta0, ta1, 1e-12) && arc_b.in_range(ang_b, tb0, tb1, 1e-12) {
                let qa = arc_a.eval(arc_a.param_in(ang_a, ta0).clamp(ta0, ta1));
                let qb = arc_b.eval(arc_b.param_in(ang_b, tb0).clamp(tb0, tb1));
                upd(qa, qb);
            }
        }
    }
    if d > 0.0 {
        let u = mul2(dc, 1.0 / d);
        for sa in [-1.0, 1.0] {
            let qa = add2(ca, mul2(u, sa * ra));
            let ang_a = (sa * u[1]).atan2(sa * u[0]).rem_euclid(TAU);
            if arc_a.in_range(ang_a, ta0, ta1, 0.0) {
                for sb in [-1.0, 1.0] {
                    let qb = add2(cb, mul2(u, sb * rb));
                    let ang_b = (sb * u[1]).atan2(sb * u[0]).rem_euclid(TAU);
                    if arc_b.in_range(ang_b, tb0, tb1, 0.0) {
                        upd(qa, qb);
                    }
                }
            }
        }
    }
    for t in [ta0, ta1] {
        let pa = arc_a.eval(t);
        upd(pa, arc_closest_2d(cb, rb, tb0, tb1, pa));
    }
    for t in [tb0, tb1] {
        let pb = arc_b.eval(t);
        upd(arc_closest_2d(ca, ra, ta0, ta1, pb), pb);
    }
    best
}

fn curve_clamped_closest_2d(c: &Curve, t0: f64, t1: f64, p: V2) -> (f64, V2) {
    let (t, q) = c.closest(p);
    if c.in_range(t, t0, t1, 0.0) {
        let u = c.param_in(t, t0).clamp(t0, t1);
        return (u, if (u - t).abs() == 0.0 { q } else { c.eval(u) });
    }
    let (pa, pb) = (c.eval(t0), c.eval(t1));
    if dist2(p, pa) <= dist2(p, pb) {
        (t0, pa)
    } else {
        (t1, pb)
    }
}

fn general_curve_closest_2d(ca: &Curve, ta0: f64, ta1: f64, cb: &Curve, tb0: f64, tb1: f64) -> (f64, V2, V2) {
    let mut best = (f64::INFINITY, ca.eval(ta0), cb.eval(tb0));
    let mut best_params = (ta0, tb0);
    let upd = |ta: f64, tb: f64, best: &mut (f64, V2, V2), best_params: &mut (f64, f64)| {
        let pa = ca.eval(ta);
        let pb = cb.eval(tb);
        let d = dist2(pa, pb);
        if d < best.0 {
            *best = (d, pa, pb);
            *best_params = (ta, tb);
        }
    };
    for &ta in &[ta0, ta1] {
        let pa = ca.eval(ta);
        let (tb, _) = curve_clamped_closest_2d(cb, tb0, tb1, pa);
        upd(ta, tb, &mut best, &mut best_params);
    }
    for &tb in &[tb0, tb1] {
        let pb = cb.eval(tb);
        let (ta, _) = curve_clamped_closest_2d(ca, ta0, ta1, pb);
        upd(ta, tb, &mut best, &mut best_params);
    }

    #[derive(Clone, Copy, PartialEq)]
    struct PairBox {
        d2: f64,
        a0: f64,
        a1: f64,
        b0: f64,
        b1: f64,
        depth: u8,
    }
    impl Eq for PairBox {}
    impl Ord for PairBox {
        fn cmp(&self, other: &Self) -> std::cmp::Ordering {
            other.d2.total_cmp(&self.d2).then_with(|| self.depth.cmp(&other.depth))
        }
    }
    impl PartialOrd for PairBox {
        fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(other))
        }
    }

    let n0 = 8usize;
    let mut heap = BinaryHeap::new();
    for i in 0..n0 {
        let a0 = ta0 + (ta1 - ta0) * (i as f64 / n0 as f64);
        let a1 = ta0 + (ta1 - ta0) * ((i + 1) as f64 / n0 as f64);
        let bba = ca.bbox(a0, a1);
        for j in 0..n0 {
            let b0 = tb0 + (tb1 - tb0) * (j as f64 / n0 as f64);
            let b1 = tb0 + (tb1 - tb0) * ((j + 1) as f64 / n0 as f64);
            let bbb = cb.bbox(b0, b1);
            let d2 = aabb_dist_sq(&bba, &bbb);
            if d2 <= best.0 * best.0 {
                heap.push(PairBox { d2, a0, a1, b0, b1, depth: 0 });
            }
            upd(0.5 * (a0 + a1), 0.5 * (b0 + b1), &mut best, &mut best_params);
        }
    }

    let mut seeds = vec![best_params];
    let mut pops = 0usize;
    while let Some(bx) = heap.pop() {
        if bx.d2 > best.0 * best.0 || pops >= 256 {
            break;
        }
        pops += 1;
        let am = 0.5 * (bx.a0 + bx.a1);
        let bm = 0.5 * (bx.b0 + bx.b1);
        let (tb_c, _) = curve_clamped_closest_2d(cb, bx.b0, bx.b1, ca.eval(am));
        upd(am, tb_c, &mut best, &mut best_params);
        let (ta_c, _) = curve_clamped_closest_2d(ca, bx.a0, bx.a1, cb.eval(bm));
        upd(ta_c, bm, &mut best, &mut best_params);
        if seeds.len() < 8 {
            seeds.push((am, tb_c));
        }
        if bx.depth < 14 && (bx.a1 - bx.a0 > 1e-8 * (ta1 - ta0) || bx.b1 - bx.b0 > 1e-8 * (tb1 - tb0)) {
            let a_halves = [(bx.a0, am), (am, bx.a1)];
            let b_halves = [(bx.b0, bm), (bm, bx.b1)];
            for &(aa0, aa1) in &a_halves {
                let bba = ca.bbox(aa0, aa1);
                for &(bb0, bb1) in &b_halves {
                    let bbb = cb.bbox(bb0, bb1);
                    let d2 = aabb_dist_sq(&bba, &bbb);
                    if d2 <= best.0 * best.0 {
                        heap.push(PairBox { d2, a0: aa0, a1: aa1, b0: bb0, b1: bb1, depth: bx.depth + 1 });
                    }
                }
            }
        }
    }
    if !seeds.contains(&best_params) {
        seeds.push(best_params);
    }

    // 2x2 Newton polish on orthogonality conditions `(pa'(ta).(pa-pb) = 0, pb'(tb).(pb-pa) = 0)`.
    for (mut ta, mut tb) in seeds {
        for _ in 0..16 {
            let pa = ca.eval(ta);
            let pb = cb.eval(tb);
            let da = ca.deriv(ta);
            let db = cb.deriv(tb);
            let dda = ca.deriv2(ta);
            let ddb = cb.deriv2(tb);
            let diff = sub2(pa, pb);
            let fa = dot2(da, diff);
            let fb = -dot2(db, diff);
            let h00 = dot2(dda, diff) + dot2(da, da);
            let h01 = -dot2(da, db);
            let h11 = -dot2(ddb, diff) + dot2(db, db);
            let det = h00 * h11 - h01 * h01;
            if !det.is_finite() || det.abs() <= 1e-30 {
                break;
            }
            let dta = -(h11 * fa - h01 * fb) / det;
            let dtb = -(h00 * fb - h01 * fa) / det;
            if !dta.is_finite() || !dtb.is_finite() {
                break;
            }
            ta = (ta + dta).clamp(ta0, ta1);
            tb = (tb + dtb).clamp(tb0, tb1);
            upd(ta, tb, &mut best, &mut best_params);
            if dta.abs() <= 1e-14 * (ta1 - ta0).max(1.0) && dtb.abs() <= 1e-14 * (tb1 - tb0).max(1.0) {
                break;
            }
        }
        // Boundary alternating projection polish
        for _ in 0..4 {
            let (tb_n, _) = curve_clamped_closest_2d(cb, tb0, tb1, ca.eval(ta));
            tb = tb_n;
            let (ta_n, _) = curve_clamped_closest_2d(ca, ta0, ta1, cb.eval(tb));
            ta = ta_n;
            upd(ta, tb, &mut best, &mut best_params);
        }
    }
    best
}

fn clamp_point_box(p: V3, b: &Aabb) -> V3 {
    [p[0].clamp(b.lo[0], b.hi[0]), p[1].clamp(b.lo[1], b.hi[1]), p[2].clamp(b.lo[2], b.hi[2])]
}

fn box_box_closest_3d(a: &Aabb, b: &Aabb) -> (f64, V3, V3) {
    let mut pa = [0.0; 3];
    let mut pb = [0.0; 3];
    for k in 0..3 {
        if a.hi[k] < b.lo[k] {
            pa[k] = a.hi[k];
            pb[k] = b.lo[k];
        } else if b.hi[k] < a.lo[k] {
            pa[k] = a.lo[k];
            pb[k] = b.hi[k];
        } else {
            let m = 0.5 * (a.lo[k].max(b.lo[k]) + a.hi[k].min(b.hi[k]));
            pa[k] = m;
            pb[k] = m;
        }
    }
    (norm3(sub3(pa, pb)), pa, pb)
}

/// Exact closest pair between two 3D line segments `[a0, a1]` and `[b0, b1]` (Ericson).
pub(crate) fn seg_seg_closest_3d(a0: V3, a1: V3, b0: V3, b1: V3) -> (f64, V3, V3) {
    let d1 = sub3(a1, a0);
    let d2 = sub3(b1, b0);
    let r = sub3(a0, b0);
    let a = dot3(d1, d1);
    let e = dot3(d2, d2);
    let f = dot3(d2, r);
    let eps = 1e-30 * (a + e + 1.0);
    let (s, t) = if a <= eps && e <= eps {
        (0.0, 0.0)
    } else if a <= eps {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = dot3(d1, r);
        if e <= eps {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = dot3(d1, d2);
            let denom = a * e - b * b;
            let mut s_val = if denom > 1e-24 * a * e { ((b * f - c * e) / denom).clamp(0.0, 1.0) } else { 0.0 };
            let mut t_val = (b * s_val + f) / e;
            if t_val < 0.0 {
                t_val = 0.0;
                s_val = (-c / a).clamp(0.0, 1.0);
            } else if t_val > 1.0 {
                t_val = 1.0;
                s_val = ((b - c) / a).clamp(0.0, 1.0);
            }
            (s_val, t_val)
        }
    };
    let pa = add3(a0, mul3(d1, s));
    let pb = add3(b0, mul3(d2, t));
    (norm3(sub3(pa, pb)), pa, pb)
}

enum Target3d {
    Points(Vec<V3>),
    Edges(Vec<u32>),
    Faces(Vec<u32>),
    Boxes(Vec<Aabb>),
}

fn build_target_3d(cx: &Complex, set: &EntitySet) -> Target3d {
    match set.kind {
        EntityKind::Vertices => Target3d::Points(set.ids.iter().map(|&v| cx.vertices[v as usize].p).collect()),
        EntityKind::Edges => Target3d::Edges(set.ids.clone()),
        EntityKind::Faces => Target3d::Faces(set.ids.clone()),
        EntityKind::Regions => {
            let rset: BTreeSet<u32> = set.ids.iter().copied().collect();
            let faces: Vec<u32> = (0..cx.faces.len() as u32)
                .filter(|&fi| {
                    let f = &cx.faces[fi as usize];
                    f.first.is_some_and(|r| rset.contains(&r)) ^ f.second.is_some_and(|r| rset.contains(&r))
                })
                .collect();
            if faces.is_empty() {
                Target3d::Boxes(set.ids.iter().map(|&r| cx.regions[r as usize].bbox).collect())
            } else {
                Target3d::Faces(faces)
            }
        }
    }
}

fn clearance_3d(ev: &Evaluated, sa: &EntitySet, sb: &EntitySet) -> (f64, V3, V3) {
    let cx = ev.complex();
    let ta = build_target_3d(cx, sa);
    let tb = build_target_3d(cx, sb);
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let mut upd = |d: f64, a: V3, b: V3| {
        if d < best.0 {
            best = (d, a, b);
        }
    };
    match (&ta, &tb) {
        (Target3d::Points(pa), Target3d::Points(pb)) => {
            for &a in pa {
                for &b in pb {
                    upd(norm3(sub3(a, b)), a, b);
                }
            }
        }
        (Target3d::Points(pts), Target3d::Edges(edges)) => {
            for &p in pts {
                for &ei in edges {
                    let (q, _) = ev.edge3_closest(ei, p);
                    upd(norm3(sub3(p, q)), p, q);
                }
            }
        }
        (Target3d::Edges(edges), Target3d::Points(pts)) => {
            for &p in pts {
                for &ei in edges {
                    let (q, _) = ev.edge3_closest(ei, p);
                    upd(norm3(sub3(p, q)), q, p);
                }
            }
        }
        (Target3d::Points(pts), Target3d::Faces(faces)) => {
            let (d, qp, qf) = points_faces_closest_3d(ev, pts, faces);
            upd(d, qp, qf);
        }
        (Target3d::Faces(faces), Target3d::Points(pts)) => {
            let (d, qp, qf) = points_faces_closest_3d(ev, pts, faces);
            upd(d, qf, qp);
        }
        (Target3d::Edges(ea), Target3d::Edges(eb)) => {
            let (d, qa, qb) = edges_edges_closest_3d(ev, ea, eb);
            upd(d, qa, qb);
        }
        (Target3d::Edges(edges), Target3d::Faces(faces)) => {
            let (d, qe, qf) = edges_faces_closest_3d(ev, edges, faces);
            upd(d, qe, qf);
        }
        (Target3d::Faces(faces), Target3d::Edges(edges)) => {
            let (d, qe, qf) = edges_faces_closest_3d(ev, edges, faces);
            upd(d, qf, qe);
        }
        (Target3d::Faces(fa), Target3d::Faces(fb)) => {
            let (d, qa, qb) = faces_faces_closest_3d(ev, fa, fb);
            upd(d, qa, qb);
        }
        (Target3d::Boxes(ba), Target3d::Boxes(bb)) => {
            for a in ba {
                for b in bb {
                    let (d, pa, pb) = box_box_closest_3d(a, b);
                    upd(d, pa, pb);
                }
            }
        }
        (Target3d::Points(pts), Target3d::Boxes(boxes)) => {
            for &p in pts {
                for b in boxes {
                    let q = clamp_point_box(p, b);
                    upd(norm3(sub3(p, q)), p, q);
                }
            }
        }
        (Target3d::Boxes(boxes), Target3d::Points(pts)) => {
            for &p in pts {
                for b in boxes {
                    let q = clamp_point_box(p, b);
                    upd(norm3(sub3(p, q)), q, p);
                }
            }
        }
        (Target3d::Edges(edges), Target3d::Boxes(boxes)) => {
            for &ei in edges {
                for b in boxes {
                    let (d, qe, qb) = edge3_box_closest(ev, ei, b);
                    upd(d, qe, qb);
                }
            }
        }
        (Target3d::Boxes(boxes), Target3d::Edges(edges)) => {
            for &ei in edges {
                for b in boxes {
                    let (d, qe, qb) = edge3_box_closest(ev, ei, b);
                    upd(d, qb, qe);
                }
            }
        }
        (Target3d::Faces(faces), Target3d::Boxes(boxes)) => {
            for &fi in faces {
                for b in boxes {
                    let (d, qf, qb) = face_box_closest_3d(ev, fi, b);
                    upd(d, qf, qb);
                }
            }
        }
        (Target3d::Boxes(boxes), Target3d::Faces(faces)) => {
            for &fi in faces {
                for b in boxes {
                    let (d, qf, qb) = face_box_closest_3d(ev, fi, b);
                    upd(d, qb, qf);
                }
            }
        }
    }
    best
}

fn points_faces_closest_3d(ev: &Evaluated, pts: &[V3], faces: &[u32]) -> (f64, V3, V3) {
    let cx = ev.complex();
    let boxes: Vec<Bbox3> = faces.iter().map(|&f| Bbox3::from_aabb(&cx.faces[f as usize].bbox)).collect();
    let bvh = AabbBvh3::build(boxes);
    let mut best_d2 = f64::INFINITY;
    let mut best = ([0.0; 3], [0.0; 3]);
    for &p in pts {
        let pb = Bbox3::new(p, p);
        bvh_best_first(&bvh, &pb, &mut best_d2, |idx, d2_lim| {
            let fi = faces[idx as usize];
            let q = face_project_exact(ev, fi, p);
            let diff = sub3(p, q);
            let d2 = dot3(diff, diff);
            if d2 < *d2_lim {
                *d2_lim = d2;
                best = (p, q);
            }
        });
    }
    (best_d2.sqrt(), best.0, best.1)
}

fn edges_edges_closest_3d(ev: &Evaluated, ea: &[u32], eb: &[u32]) -> (f64, V3, V3) {
    let cx = ev.complex();
    let boxes_b: Vec<Bbox3> = eb.iter().map(|&e| Bbox3::from_aabb(&cx.edges3[e as usize].bbox)).collect();
    let bvh_b = AabbBvh3::build(boxes_b);
    let root_b = bvh_b.root_bbox();
    let mut order_a: Vec<(f64, u32)> =
        ea.iter().map(|&e| (bbox3_dist_sq(&Bbox3::from_aabb(&cx.edges3[e as usize].bbox), &root_b), e)).collect();
    order_a.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));

    let mut best_d2 = f64::INFINITY;
    let mut best = ([0.0; 3], [0.0; 3]);
    for (lb_a, e1) in order_a {
        if lb_a >= best_d2 {
            break;
        }
        let bb_a = Bbox3::from_aabb(&cx.edges3[e1 as usize].bbox);
        bvh_best_first(&bvh_b, &bb_a, &mut best_d2, |idx, d2_lim| {
            let e2 = eb[idx as usize];
            let (d, q1, q2) = edge3_edge3_closest(ev, e1, e2);
            let d2 = d * d;
            if d2 < *d2_lim {
                *d2_lim = d2;
                best = (q1, q2);
            }
        });
    }
    (best_d2.sqrt(), best.0, best.1)
}

fn edges_faces_closest_3d(ev: &Evaluated, edges: &[u32], faces: &[u32]) -> (f64, V3, V3) {
    let cx = ev.complex();
    let boxes_f: Vec<Bbox3> = faces.iter().map(|&f| Bbox3::from_aabb(&cx.faces[f as usize].bbox)).collect();
    let bvh_f = AabbBvh3::build(boxes_f);
    let root_f = bvh_f.root_bbox();
    let mut order_e: Vec<(f64, u32)> =
        edges.iter().map(|&e| (bbox3_dist_sq(&Bbox3::from_aabb(&cx.edges3[e as usize].bbox), &root_f), e)).collect();
    order_e.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));

    let mut best_d2 = f64::INFINITY;
    let mut best = ([0.0; 3], [0.0; 3]);
    for (lb_e, ei) in order_e {
        if lb_e >= best_d2 {
            break;
        }
        let bb_e = Bbox3::from_aabb(&cx.edges3[ei as usize].bbox);
        bvh_best_first(&bvh_f, &bb_e, &mut best_d2, |idx, d2_lim| {
            let fi = faces[idx as usize];
            let (d, qe, qf) = edge3_face_closest(ev, ei, fi);
            let d2 = d * d;
            if d2 < *d2_lim {
                *d2_lim = d2;
                best = (qe, qf);
            }
        });
    }
    (best_d2.sqrt(), best.0, best.1)
}

fn faces_faces_closest_3d(ev: &Evaluated, fa: &[u32], fb: &[u32]) -> (f64, V3, V3) {
    let cx = ev.complex();
    let boxes_b: Vec<Bbox3> = fb.iter().map(|&f| Bbox3::from_aabb(&cx.faces[f as usize].bbox)).collect();
    let bvh_b = AabbBvh3::build(boxes_b);
    let root_b = bvh_b.root_bbox();
    let mut order_a: Vec<(f64, u32)> =
        fa.iter().map(|&f| (bbox3_dist_sq(&Bbox3::from_aabb(&cx.faces[f as usize].bbox), &root_b), f)).collect();
    order_a.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));

    let mut best_d2 = f64::INFINITY;
    let mut best = ([0.0; 3], [0.0; 3]);
    for (lb_a, f1) in order_a {
        if lb_a >= best_d2 {
            break;
        }
        let bb_a = Bbox3::from_aabb(&cx.faces[f1 as usize].bbox);
        bvh_best_first(&bvh_b, &bb_a, &mut best_d2, |idx, d2_lim| {
            let f2 = fb[idx as usize];
            let (d, q1, q2) = face_face_closest_3d(ev, f1, f2);
            let d2 = d * d;
            if d2 < *d2_lim {
                *d2_lim = d2;
                best = (q1, q2);
            }
        });
    }
    (best_d2.sqrt(), best.0, best.1)
}

fn is_straight_edge3(ev: &Evaluated, ei: u32) -> Option<(V3, V3)> {
    let cx = ev.complex();
    let e = &cx.edges3[ei as usize];
    match e.geom {
        EdgeGeom::Segment { a, b } => {
            if cx.stack.is_none() && cx.planar.is_empty() {
                if let Some(crate::curve3::CreaseGeom::Analytic { curve, t0, t1 }) = cx.edge3_crease(ei) {
                    if curve.kind_name() == "line" {
                        return Some((curve.eval(*t0), curve.eval(*t1)));
                    }
                    return None;
                }
            }
            Some((cx.wv(a), cx.wv(b)))
        }
        EdgeGeom::Vertical { vertex, z0, z1 } => {
            let p = cx.stack.as_ref()?.overlay.vertices.get(vertex as usize)?.p;
            Some((cx.wv([p[0], p[1], z0]), cx.wv([p[0], p[1], z1])))
        }
        EdgeGeom::Horizontal { edge, z } => {
            let ov = &cx.stack.as_ref()?.overlay;
            let ed = ov.edges.get(edge as usize)?;
            if matches!(ov.curves.get(ed.curve as usize), Some(Curve::Line { .. })) {
                let qa = ov.curves[ed.curve as usize].eval(ed.t0);
                let qb = ov.curves[ed.curve as usize].eval(ed.t1);
                Some((cx.wv([qa[0], qa[1], z]), cx.wv([qb[0], qb[1], z])))
            } else {
                None
            }
        }
        EdgeGeom::Circle { .. } => None,
    }
}

/// Exact 1D Brent minimization of `f(u)` over `[ax, bx]` with parameter tolerance `1e-14`.
fn brent_min_1d(ax: f64, bx: f64, mut f: impl FnMut(f64) -> f64) -> (f64, f64) {
    const CGOLD: f64 = 0.381_966_011_250_105_1;
    let (mut a, mut b) = if ax <= bx { (ax, bx) } else { (bx, ax) };
    let mut x = a + CGOLD * (b - a);
    let mut w = x;
    let mut v = x;
    let mut fx = f(x);
    let mut fw = fx;
    let mut fv = fx;
    let mut d = 0.0_f64;
    let mut e = 0.0_f64;

    for _ in 0..64 {
        let xm = 0.5 * (a + b);
        let tol1 = 1e-14 * x.abs() + 1e-16;
        let tol2 = 2.0 * tol1;
        if (x - xm).abs() <= tol2 - 0.5 * (b - a) {
            break;
        }
        let mut use_golden = true;
        if e.abs() > tol1 {
            let r = (x - w) * (fx - fv);
            let mut q = (x - v) * (fx - fw);
            let mut p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            } else {
                q = -q;
            }
            let etemp = e;
            e = d;
            if p.abs() < (0.5 * q * etemp).abs() && p > q * (a - x) && p < q * (b - x) {
                d = p / q;
                let u = x + d;
                if u - a < tol2 || b - u < tol2 {
                    d = if xm - x >= 0.0 { tol1 } else { -tol1 };
                }
                use_golden = false;
            }
        }
        if use_golden {
            e = if x >= xm { a - x } else { b - x };
            d = CGOLD * e;
        }
        let u = if d.abs() >= tol1 {
            x + d
        } else if d >= 0.0 {
            x + tol1
        } else {
            x - tol1
        };
        let fu = f(u);
        if fu <= fx {
            if u >= x {
                a = x;
            } else {
                b = x;
            }
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    (x, fx)
}

fn edge3_edge3_closest(ev: &Evaluated, ea: u32, eb: u32) -> (f64, V3, V3) {
    let cx = ev.complex();
    let e1 = &cx.edges3[ea as usize];
    let e2 = &cx.edges3[eb as usize];
    if e1.v0 == e2.v0 || e1.v0 == e2.v1 {
        let p = cx.vertices[e1.v0 as usize].p;
        return (0.0, p, p);
    }
    if e1.v1 == e2.v0 || e1.v1 == e2.v1 {
        let p = cx.vertices[e1.v1 as usize].p;
        return (0.0, p, p);
    }
    if let (Some((a0, a1)), Some((b0, b1))) = (is_straight_edge3(ev, ea), is_straight_edge3(ev, eb)) {
        return seg_seg_closest_3d(a0, a1, b0, b1);
    }
    if let (EdgeGeom::Horizontal { edge: ha, z: za }, EdgeGeom::Horizontal { edge: hb, z: zb }) = (&e1.geom, &e2.geom) {
        if let Some(st) = &cx.stack {
            let (d2, qa, qb) = edge_edge_closest_2d_internal(&st.overlay, *ha, *hb);
            return (d2.hypot(za - zb), cx.wv([qa[0], qa[1], *za]), cx.wv([qb[0], qb[1], *zb]));
        }
    }
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let mut upd = |pa: V3, pb: V3| {
        let d = norm3(sub3(pa, pb));
        if d < best.0 {
            best = (d, pa, pb);
        }
    };
    let n = 16usize;
    let mut samples_a = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let u = k as f64 / n as f64;
        let pa = ev.edge3_eval(ea, u);
        let (pb, _) = ev.edge3_closest(eb, pa);
        let d = norm3(sub3(pa, pb));
        upd(pa, pb);
        samples_a.push((u, d));
    }
    let mut cand_intervals: Vec<(f64, f64, f64)> = Vec::new();
    for k in 0..=n {
        let prev = if k == 0 { f64::INFINITY } else { samples_a[k - 1].1 };
        let next = if k == n { f64::INFINITY } else { samples_a[k + 1].1 };
        if samples_a[k].1 <= prev && samples_a[k].1 <= next {
            let lo = if k == 0 { 0.0 } else { samples_a[k - 1].0 };
            let hi = if k == n { 1.0 } else { samples_a[k + 1].0 };
            cand_intervals.push((samples_a[k].1, lo, hi));
        }
    }
    cand_intervals.sort_by(|x, y| x.0.total_cmp(&y.0));
    for &(_, lo, hi) in cand_intervals.iter().take(4) {
        let (u_opt, _) = brent_min_1d(lo, hi, |u| {
            let pa = ev.edge3_eval(ea, u);
            let (pb, _) = ev.edge3_closest(eb, pa);
            let diff = sub3(pa, pb);
            dot3(diff, diff)
        });
        let pa = ev.edge3_eval(ea, u_opt);
        let (pb, _) = ev.edge3_closest(eb, pa);
        upd(pa, pb);
    }
    for k in 0..=n {
        let v = k as f64 / n as f64;
        let pb = ev.edge3_eval(eb, v);
        let (pa, _) = ev.edge3_closest(ea, pb);
        upd(pa, pb);
    }
    best
}

fn edge3_box_closest(ev: &Evaluated, ei: u32, bx: &Aabb) -> (f64, V3, V3) {
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let n = 16usize;
    let mut samples = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let u = k as f64 / n as f64;
        let pe = ev.edge3_eval(ei, u);
        let qb = clamp_point_box(pe, bx);
        let d = norm3(sub3(pe, qb));
        if d < best.0 {
            best = (d, pe, qb);
        }
        samples.push((u, d));
    }
    for k in 0..=n {
        let prev = if k == 0 { f64::INFINITY } else { samples[k - 1].1 };
        let next = if k == n { f64::INFINITY } else { samples[k + 1].1 };
        if samples[k].1 <= prev && samples[k].1 <= next {
            let lo = if k == 0 { 0.0 } else { samples[k - 1].0 };
            let hi = if k == n { 1.0 } else { samples[k + 1].0 };
            let (u_opt, _) = brent_min_1d(lo, hi, |u| {
                let pe = ev.edge3_eval(ei, u);
                let qb = clamp_point_box(pe, bx);
                let diff = sub3(pe, qb);
                dot3(diff, diff)
            });
            let pe = ev.edge3_eval(ei, u_opt);
            let qb = clamp_point_box(pe, bx);
            let d = norm3(sub3(pe, qb));
            if d < best.0 {
                best = (d, pe, qb);
            }
        }
    }
    best
}

fn edge3_face_closest(ev: &Evaluated, ei: u32, fi: u32) -> (f64, V3, V3) {
    if let Some((a, b)) = is_straight_edge3(ev, ei) {
        if ev.complex().facet_kind(fi) == "plane" {
            let qa = face_project_exact(ev, fi, a);
            let qb = face_project_exact(ev, fi, b);
            let mut best = (norm3(sub3(a, qa)), a, qa);
            let db = norm3(sub3(b, qb));
            if db < best.0 {
                best = (db, b, qb);
            }
            let pm = mul3(add3(a, b), 0.5);
            let qm = face_project_exact(ev, fi, pm);
            let dm = norm3(sub3(pm, qm));
            if dm < best.0 {
                best = (dm, pm, qm);
            }
            // Refine minimum distance along straight segment against trimmed plane boundary.
            let (u_opt, _) = brent_min_1d(0.0, 1.0, |u| {
                let pe = add3(a, mul3(sub3(b, a), u));
                let qf = face_project_exact(ev, fi, pe);
                let diff = sub3(pe, qf);
                dot3(diff, diff)
            });
            let pe = add3(a, mul3(sub3(b, a), u_opt));
            let qf = face_project_exact(ev, fi, pe);
            let df = norm3(sub3(pe, qf));
            if df < best.0 {
                best = (df, pe, qf);
            }
            return best;
        }
    }
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let n = 12usize;
    let mut samples = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let u = k as f64 / n as f64;
        let pe = ev.edge3_eval(ei, u);
        let qf = face_project_exact(ev, fi, pe);
        let d = norm3(sub3(pe, qf));
        if d < best.0 {
            best = (d, pe, qf);
        }
        samples.push((u, d));
    }
    let mut cands: Vec<(f64, f64, f64)> = Vec::new();
    for k in 0..=n {
        let prev = if k == 0 { f64::INFINITY } else { samples[k - 1].1 };
        let next = if k == n { f64::INFINITY } else { samples[k + 1].1 };
        if samples[k].1 <= prev && samples[k].1 <= next {
            let lo = if k == 0 { 0.0 } else { samples[k - 1].0 };
            let hi = if k == n { 1.0 } else { samples[k + 1].0 };
            cands.push((samples[k].1, lo, hi));
        }
    }
    cands.sort_by(|x, y| x.0.total_cmp(&y.0));
    for &(_, lo, hi) in cands.iter().take(3) {
        let (u_opt, _) = brent_min_1d(lo, hi, |u| {
            let pe = ev.edge3_eval(ei, u);
            let qf = face_project_exact(ev, fi, pe);
            let diff = sub3(pe, qf);
            dot3(diff, diff)
        });
        let pe = ev.edge3_eval(ei, u_opt);
        let qf = face_project_exact(ev, fi, pe);
        let d = norm3(sub3(pe, qf));
        if d < best.0 {
            best = (d, pe, qf);
        }
    }
    best
}

/// Exact trimmed projection onto 3D face `fi` across all paths (`stack`, `planar`, `plc3`) with scale invariance.
pub(crate) fn face_project_exact(ev: &Evaluated, fi: u32, p: V3) -> V3 {
    let cx = ev.complex();
    if cx.stack.is_none() && cx.planar.is_empty() {
        if let Some(cx3) = cx.complex3() {
            if let Some(plc) = &cx3.tagged_plc {
                if let Some(surf) = cx3.surface_of(fi) {
                    if surf.kind_name() == "plane" {
                        let hit = surf.project(p);
                        let mut min_d2 = f64::INFINITY;
                        let mut max_edge2 = 0.0f64;
                        let mut has_tri = false;
                        for t in &plc.tris {
                            if t.face_id.0 != fi {
                                continue;
                            }
                            has_tri = true;
                            let a = plc.verts[t.v[0] as usize];
                            let b = plc.verts[t.v[1] as usize];
                            let c = plc.verts[t.v[2] as usize];
                            let e0 = sub3(b, a);
                            let e1 = sub3(c, b);
                            let e2 = sub3(a, c);
                            max_edge2 = max_edge2.max(dot3(e0, e0)).max(dot3(e1, e1)).max(dot3(e2, e2));
                            let q = crate::complex::closest_point_on_tri3(hit.p, a, b, c);
                            let diff = sub3(hit.p, q);
                            min_d2 = min_d2.min(dot3(diff, diff));
                        }
                        if has_tri {
                            let max_edge = max_edge2.sqrt().max(1e-30);
                            if min_d2 <= (1e-13 * max_edge).powi(2) {
                                return hit.p;
                            }
                            let any_curved = cx.edges3.iter().enumerate().any(|(ei, e)| {
                                e.faces.contains(&fi)
                                    && cx3.crease(ei as u32).is_some_and(|c| c.min_radius_of_curvature().is_finite())
                            });
                            if any_curved {
                                return cx.facet_project(fi, p);
                            }
                            let mut best_bdy = (f64::INFINITY, hit.p);
                            for (ei, e) in cx.edges3.iter().enumerate() {
                                if e.faces.contains(&fi) {
                                    let (q, _) = ev.edge3_closest(ei as u32, p);
                                    let d = norm3(sub3(p, q));
                                    if d < best_bdy.0 {
                                        best_bdy = (d, q);
                                    }
                                }
                            }
                            return best_bdy.1;
                        }
                    }
                }
            }
        }
        return cx.facet_project(fi, p);
    }
    let Some(f) = cx.faces.get(fi as usize) else {
        return p;
    };
    match f.geom {
        FaceGeom::Cap { .. } | FaceGeom::Lateral { .. } | FaceGeom::Planar { .. } => {
            cx.wv(cx.facet_project_internal(fi, cx.iv(p)))
        }
        FaceGeom::Quadric(_) => cx.facet_project(fi, p),
    }
}

fn overlay_cell_edge_closest_2d(ov: &Complex, cell: u32, edge: u32) -> (f64, V2, V2) {
    let mut best = (f64::INFINITY, [0.0; 2], [0.0; 2]);
    let eb = &ov.edges[edge as usize];
    for &li in &ov.regions[cell as usize].loops {
        for &(ec, _) in &ov.loops[li as usize].edges {
            if ec == edge {
                let c = &ov.curves[eb.curve as usize];
                let q = c.eval(0.5 * (eb.t0 + eb.t1));
                return (0.0, q, q);
            }
            let (d, q1, q2) = edge_edge_closest_2d_internal(ov, ec, edge);
            if d < best.0 {
                best = (d, q1, q2);
            }
        }
    }
    best
}

fn overlay_cell_cell_closest_2d(ov: &Complex, ca: u32, cb: u32) -> (f64, V2, V2) {
    if ca == cb {
        let q = crate::stack::interior_point(ov, ca).unwrap_or_else(|| {
            let bb = ov.regions[ca as usize].bbox;
            [0.5 * (bb.lo[0] + bb.hi[0]), 0.5 * (bb.lo[1] + bb.hi[1])]
        });
        return (0.0, q, q);
    }
    let mut edges_a: Vec<u32> = Vec::new();
    for &li in &ov.regions[ca as usize].loops {
        edges_a.extend(ov.loops[li as usize].edges.iter().map(|x| x.0));
    }
    edges_a.sort_unstable();
    edges_a.dedup();

    let mut edges_b: Vec<u32> = Vec::new();
    for &li in &ov.regions[cb as usize].loops {
        edges_b.extend(ov.loops[li as usize].edges.iter().map(|x| x.0));
    }
    edges_b.sort_unstable();
    edges_b.dedup();

    let (d, wa, wb) = edges_edges_closest_2d(ov, &edges_a, &edges_b);
    let ia = ov.iv(wa);
    let ib = ov.iv(wb);
    (d, [ia[0], ia[1]], [ib[0], ib[1]])
}

#[inline]
fn interval_closest(a0: f64, a1: f64, b0: f64, b1: f64) -> (f64, f64, f64) {
    let (alo, ahi) = (a0.min(a1), a0.max(a1));
    let (blo, bhi) = (b0.min(b1), b0.max(b1));
    if ahi < blo {
        (blo - ahi, ahi, blo)
    } else if bhi < alo {
        (alo - bhi, alo, bhi)
    } else {
        let m = 0.5 * (alo.max(blo) + ahi.min(bhi));
        (0.0, m, m)
    }
}

fn face_box_closest_3d(ev: &Evaluated, fi: u32, bx: &Aabb) -> (f64, V3, V3) {
    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let mut upd = |qf: V3, qb: V3| {
        let d = norm3(sub3(qf, qb));
        if d < best.0 {
            best = (d, qf, qb);
        }
    };
    let corners = [
        [bx.lo[0], bx.lo[1], bx.lo[2]],
        [bx.hi[0], bx.lo[1], bx.lo[2]],
        [bx.lo[0], bx.hi[1], bx.lo[2]],
        [bx.hi[0], bx.hi[1], bx.lo[2]],
        [bx.lo[0], bx.lo[1], bx.hi[2]],
        [bx.hi[0], bx.lo[1], bx.hi[2]],
        [bx.lo[0], bx.hi[1], bx.hi[2]],
        [bx.hi[0], bx.hi[1], bx.hi[2]],
    ];
    for &c in &corners {
        let qf = face_project_exact(ev, fi, c);
        upd(qf, c);
    }
    for s in ev.complex().facet_samples(fi) {
        let qb = clamp_point_box(s, bx);
        let qf = face_project_exact(ev, fi, qb);
        upd(qf, qb);
    }
    let edges: Vec<u32> =
        ev.complex().edges3.iter().enumerate().filter(|(_, e)| e.faces.contains(&fi)).map(|(i, _)| i as u32).collect();
    for ei in edges {
        let (_, qe, qb) = edge3_box_closest(ev, ei, bx);
        upd(qe, qb);
    }
    best
}

pub(crate) fn face_face_closest_3d(ev: &Evaluated, fa: u32, fb: u32) -> (f64, V3, V3) {
    let cx = ev.complex();
    let f1 = &cx.faces[fa as usize];
    let f2 = &cx.faces[fb as usize];

    // 1. Exact closed-form path for prismatic stack Cap / Lateral pairs.
    if let Some(st) = &cx.stack {
        let ov = &st.overlay;
        match (&f1.geom, &f2.geom) {
            (FaceGeom::Cap { cell: ca, z: za }, FaceGeom::Cap { cell: cb, z: zb }) => {
                let (d2, qa, qb) = overlay_cell_cell_closest_2d(ov, *ca, *cb);
                return (d2.hypot(za - zb), cx.wv([qa[0], qa[1], *za]), cx.wv([qb[0], qb[1], *zb]));
            }
            (FaceGeom::Lateral { edge: ea, z0: za0, z1: za1 }, FaceGeom::Lateral { edge: eb, z0: zb0, z1: zb1 }) => {
                let (d2, qa, qb) = edge_edge_closest_2d_internal(ov, *ea, *eb);
                let (dz, za, zb) = interval_closest(*za0, *za1, *zb0, *zb1);
                return (d2.hypot(dz), cx.wv([qa[0], qa[1], za]), cx.wv([qb[0], qb[1], zb]));
            }
            (FaceGeom::Cap { cell, z }, FaceGeom::Lateral { edge, z0, z1 }) => {
                let (d2, q_cell, q_edge) = overlay_cell_edge_closest_2d(ov, *cell, *edge);
                let (dz, za, zb) = interval_closest(*z, *z, *z0, *z1);
                return (d2.hypot(dz), cx.wv([q_cell[0], q_cell[1], za]), cx.wv([q_edge[0], q_edge[1], zb]));
            }
            (FaceGeom::Lateral { edge, z0, z1 }, FaceGeom::Cap { cell, z }) => {
                let (d2, q_cell, q_edge) = overlay_cell_edge_closest_2d(ov, *cell, *edge);
                let (dz, zb, za) = interval_closest(*z, *z, *z0, *z1);
                return (d2.hypot(dz), cx.wv([q_edge[0], q_edge[1], za]), cx.wv([q_cell[0], q_cell[1], zb]));
            }
            _ => {}
        }
    }

    let mut best = (f64::INFINITY, [0.0; 3], [0.0; 3]);
    let upd = |qa: V3, qb: V3, best: &mut (f64, V3, V3)| {
        let d = norm3(sub3(qa, qb));
        if d < best.0 {
            *best = (d, qa, qb);
        }
    };

    // 2. Boundary vertex & edge-to-face / edge-to-edge exact candidates.
    let edges_a: Vec<u32> =
        cx.edges3.iter().enumerate().filter(|(_, e)| e.faces.contains(&fa)).map(|(i, _)| i as u32).collect();
    let edges_b: Vec<u32> =
        cx.edges3.iter().enumerate().filter(|(_, e)| e.faces.contains(&fb)).map(|(i, _)| i as u32).collect();

    for vi in cx.facet_vertices(fa) {
        let p = cx.vertices[vi as usize].p;
        upd(p, face_project_exact(ev, fb, p), &mut best);
    }
    for vi in cx.facet_vertices(fb) {
        let p = cx.vertices[vi as usize].p;
        upd(face_project_exact(ev, fa, p), p, &mut best);
    }

    for &ea in &edges_a {
        for &eb in &edges_b {
            if aabb_dist_sq(&cx.edges3[ea as usize].bbox, &cx.edges3[eb as usize].bbox).sqrt() < best.0 {
                let (_, qa, qb) = edge3_edge3_closest(ev, ea, eb);
                upd(qa, qb, &mut best);
            }
        }
        if aabb_dist_sq(&cx.edges3[ea as usize].bbox, &f2.bbox).sqrt() < best.0 {
            let (_, qa, qb) = edge3_face_closest(ev, ea, fb);
            upd(qa, qb, &mut best);
        }
    }
    for &eb in &edges_b {
        if aabb_dist_sq(&cx.edges3[eb as usize].bbox, &f1.bbox).sqrt() < best.0 {
            let (_, qb, qa) = edge3_face_closest(ev, eb, fa);
            upd(qa, qb, &mut best);
        }
    }

    let both_planar = cx.facet_kind(fa) == "plane"
        && cx.facet_kind(fb) == "plane"
        && edges_a.iter().all(|&e| is_straight_edge3(ev, e).is_some())
        && edges_b.iter().all(|&e| is_straight_edge3(ev, e).is_some());
    if both_planar {
        return best;
    }

    // 3. Analytic & Anderson-accelerated alternating projection for curved surfaces.
    let mut seeds_a: Vec<V3> = cx.facet_samples(fa);
    let mut seeds_b: Vec<V3> = cx.facet_samples(fb);
    if let Some(sa) = cx.facet_surface(fa) {
        if let Some(sp) = sa.as_any().downcast_ref::<Sphere3>() {
            let q = face_project_exact(ev, fb, sp.center);
            seeds_a.push(face_project_exact(ev, fa, q));
        }
        if let Some(cy_a) = sa.as_any().downcast_ref::<Cylinder3>() {
            if let Some(sb) = cx.facet_surface(fb) {
                if let Some(cy_b) = sb.as_any().downcast_ref::<Cylinder3>() {
                    let a0 = cy_a.pose.apply([0.0, 0.0, cy_a.z0]);
                    let a1 = cy_a.pose.apply([0.0, 0.0, cy_a.z1]);
                    let b0 = cy_b.pose.apply([0.0, 0.0, cy_b.z0]);
                    let b1 = cy_b.pose.apply([0.0, 0.0, cy_b.z1]);
                    let (_, pa_ax, pb_ax) = seg_seg_closest_3d(a0, a1, b0, b1);
                    let q1 = face_project_exact(ev, fb, pa_ax);
                    seeds_a.push(face_project_exact(ev, fa, q1));
                    let q2 = face_project_exact(ev, fa, pb_ax);
                    seeds_a.push(q2);
                }
            }
        }
    }
    if let Some(sb) = cx.facet_surface(fb) {
        if let Some(sp) = sb.as_any().downcast_ref::<Sphere3>() {
            let q = face_project_exact(ev, fa, sp.center);
            seeds_a.push(q);
        }
    }
    if let Some(plc) = cx.complex3().and_then(|c| c.tagged_plc.as_ref()) {
        for (idx, t) in plc.tris.iter().enumerate() {
            if t.face_id.0 == fa && idx % 4 == 0 {
                let c = mul3(
                    add3(add3(plc.verts[t.v[0] as usize], plc.verts[t.v[1] as usize]), plc.verts[t.v[2] as usize]),
                    1.0 / 3.0,
                );
                seeds_a.push(face_project_exact(ev, fa, c));
            } else if t.face_id.0 == fb && idx % 4 == 0 {
                let c = mul3(
                    add3(add3(plc.verts[t.v[0] as usize], plc.verts[t.v[1] as usize]), plc.verts[t.v[2] as usize]),
                    1.0 / 3.0,
                );
                seeds_b.push(face_project_exact(ev, fb, c));
            }
            if seeds_a.len() >= 32 && seeds_b.len() >= 32 {
                break;
            }
        }
    }
    if seeds_a.len() < 16 {
        if let FaceGeom::Quadric(b) = f1.geom {
            for iu in 0..4 {
                for iv in 0..4 {
                    seeds_a.push(cx.wv(b.point_at(iu as f64 / 4.0, (iv as f64 + 0.5) / 4.0)));
                }
            }
        }
    }
    for sb in seeds_b.iter().take(16) {
        seeds_a.push(face_project_exact(ev, fa, *sb));
    }

    let scale = f1.bbox.diagonal().max(f2.bbox.diagonal()).max(1e-30);
    let mut ranked: Vec<(f64, V3)> = seeds_a
        .into_iter()
        .map(|sa| {
            let qa = face_project_exact(ev, fa, sa);
            let qb = face_project_exact(ev, fb, qa);
            let d = norm3(sub3(qa, qb));
            upd(qa, qb, &mut best);
            (d, qa)
        })
        .collect();
    ranked.sort_by(|x, y| x.0.total_cmp(&y.0));
    for &(_, seed) in ranked.iter().take(6) {
        let (d, qa, qb) = anderson_pocs_face_pair(ev, fa, fb, seed, scale);
        if d < best.0 {
            best = (d, qa, qb);
        }
    }
    best
}

fn anderson_pocs_face_pair(ev: &Evaluated, fa: u32, fb: u32, seed_a: V3, scale: f64) -> (f64, V3, V3) {
    let mut x = face_project_exact(ev, fa, seed_a);
    let y0 = face_project_exact(ev, fb, x);
    let mut best = (norm3(sub3(x, y0)), x, y0);
    let mut hist_x: Vec<V3> = Vec::with_capacity(4);
    let mut hist_g: Vec<V3> = Vec::with_capacity(4);
    let mut hist_f: Vec<V3> = Vec::with_capacity(4);

    for _ in 0..32 {
        let y = face_project_exact(ev, fb, x);
        let d_xy = norm3(sub3(x, y));
        if d_xy < best.0 {
            best = (d_xy, x, y);
        }
        let gx = face_project_exact(ev, fa, y);
        let yg = face_project_exact(ev, fb, gx);
        let d_gx = norm3(sub3(gx, yg));
        if d_gx < best.0 {
            best = (d_gx, gx, yg);
        }
        let f = sub3(gx, x);
        if norm3(f) <= 1e-14 * scale {
            break;
        }
        hist_x.push(x);
        hist_g.push(gx);
        hist_f.push(f);
        if hist_x.len() > 4 {
            hist_x.remove(0);
            hist_g.remove(0);
            hist_f.remove(0);
        }
        let m = hist_x.len() - 1;
        let mut next_x = gx;
        if m >= 1 {
            // Solve `min || sum_{j=0..m-1} gamma_j (f_{j+1} - f_j) + f_m ||` via normal equations (`<= 3x3`).
            let mut df = [[0.0f64; 3]; 3];
            let mut dg = [[0.0f64; 3]; 3];
            for j in 0..m {
                df[j] = sub3(hist_f[j + 1], hist_f[j]);
                dg[j] = sub3(hist_g[j + 1], hist_g[j]);
            }
            let mut ata = [[0.0f64; 3]; 3];
            let mut atb = [0.0f64; 3];
            for r in 0..m {
                atb[r] = -dot3(df[r], hist_f[m]);
                for c in 0..m {
                    ata[r][c] = dot3(df[r], df[c]);
                }
                ata[r][r] += 1e-18 * (scale * scale);
            }
            if let Some(gamma) = solve_small_sym(m, ata, atb) {
                let mut x_aa = gx;
                for j in 0..m {
                    x_aa = add3(x_aa, mul3(dg[j], gamma[j]));
                }
                let x_proj = face_project_exact(ev, fa, x_aa);
                let y_proj = face_project_exact(ev, fb, x_proj);
                let d_aa = norm3(sub3(x_proj, y_proj));
                if d_aa < d_gx {
                    if d_aa < best.0 {
                        best = (d_aa, x_proj, y_proj);
                    }
                    next_x = x_proj;
                }
            }
        }
        x = next_x;
    }
    best
}

fn solve_small_sym(n: usize, mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for k in 0..n {
        let mut piv = k;
        let mut max_v = a[k][k].abs();
        for (i, row) in a.iter().enumerate().take(n).skip(k + 1) {
            if row[k].abs() > max_v {
                max_v = row[k].abs();
                piv = i;
            }
        }
        if !max_v.is_finite() || max_v <= 1e-300 {
            return None;
        }
        if piv != k {
            a.swap(k, piv);
            b.swap(k, piv);
        }
        let inv = 1.0 / a[k][k];
        let pivot_row = a[k];
        for i in (k + 1)..n {
            let f = a[i][k] * inv;
            for (aij, &akj) in a[i][k..n].iter_mut().zip(&pivot_row[k..n]) {
                *aij -= f * akj;
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0f64; 3];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i][j] * x[j];
        }
        x[i] = s / a[i][i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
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

    #[test]
    fn clearance_exact_2d_3d_flush_neargap_disjoint_and_intersecting() {
        use super::ClearanceStatus;
        use crate::error::GeomErrorKind;
        use crate::select::Selector;

        // 1. 2D lines & circles: exact < 1e-12 witness accuracy + Flush/NearGap/Disjoint/Intersecting + empty error
        let mut m2 = Model::new_2d();
        let r1 = m2.rect("r1", (0.0, 0.0), (2.0, 1.0));
        let r2 = m2.rect("r2", (2.0, 0.0), (4.0, 1.0)); // Flush with r1
        let c1 = m2.circle("c1", (1.0, 4.0), 0.75);
        let r3 = m2.rect("r3", (5.0, 3.0), (7.0, 5.0)); // nearest point from c1 is (5.0, 4.0): exact dist = 4.0 - 0.75 = 3.25
        let c2 = m2.circle("c2", (1.0, 4.0 + 1.5 + 1.0 - 0.5), 0.25); // center (1, 6.0): dist to c1 = 2.0 - 0.75 - 0.25 = 1.0
        m2.overlay(&[("r1", r1), ("r2", r2), ("c1", c1), ("r3", r3), ("c2", c2)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();

        let err_empty = ev2
            .clearance(&Selector::parse("name(missing.edge)").unwrap(), &Selector::parse("region(r1)").unwrap())
            .unwrap_err();
        assert_eq!(err_empty.kind(), GeomErrorKind::BadSelector);

        let rep_flush =
            ev2.clearance(&Selector::parse("region(r1)").unwrap(), &Selector::parse("region(r2)").unwrap()).unwrap();
        assert_eq!(rep_flush.status, ClearanceStatus::Flush);
        assert_eq!(rep_flush.distance, 0.0);
        assert!(norm3(sub3(rep_flush.witness_a, rep_flush.witness_b)) < 1e-12);

        let rep_inter =
            ev2.clearance(&Selector::parse("region(r1)").unwrap(), &Selector::parse("region(r1)").unwrap()).unwrap();
        assert_eq!(rep_inter.status, ClearanceStatus::Intersecting);
        assert_eq!(rep_inter.distance, 0.0);

        let rep_c1_r3 =
            ev2.clearance(&Selector::parse("region(c1)").unwrap(), &Selector::parse("region(r3)").unwrap()).unwrap();
        assert_eq!(rep_c1_r3.status, ClearanceStatus::Disjoint);
        assert!((rep_c1_r3.distance - 3.25).abs() < 1e-12, "got {}", rep_c1_r3.distance);
        assert!(norm3(sub3(rep_c1_r3.witness_a, [1.75, 0.0, 4.0])) < 1e-12);
        assert!(norm3(sub3(rep_c1_r3.witness_b, [5.0, 0.0, 4.0])) < 1e-12);

        let rep_c1_c2 =
            ev2.clearance(&Selector::parse("region(c1)").unwrap(), &Selector::parse("region(c2)").unwrap()).unwrap();
        assert_eq!(rep_c1_c2.status, ClearanceStatus::Disjoint);
        assert!((rep_c1_c2.distance - 1.0).abs() < 1e-12, "got {}", rep_c1_c2.distance);
        assert!(norm3(sub3(rep_c1_c2.witness_a, [1.0, 0.0, 4.75])) < 1e-12);
        assert!(norm3(sub3(rep_c1_c2.witness_b, [1.0, 0.0, 5.75])) < 1e-12);

        // NearGap in 2D: multiscale chip where local_band << gap < 10.0 * ev.tol()
        let mut mn = Model::new_2d();
        let host = mn.rect("host", (-50.0, -50.0), (50.0, 50.0));
        let b_a = mn.rect("a", (0.0, 0.0), (0.01, 0.01));
        let b_b = mn.rect("b", (0.01 + 5e-7, 0.0), (0.02 + 5e-7, 0.01));
        mn.overlay(&[("host", host), ("a", b_a), ("b", b_b)]);
        let ev_near = mn.eval(Tier::Complex).unwrap();
        let rep_near =
            ev_near.clearance(&Selector::parse("region(a)").unwrap(), &Selector::parse("region(b)").unwrap()).unwrap();
        assert_eq!(rep_near.status, ClearanceStatus::NearGap);
        assert!((rep_near.distance - 5e-7).abs() < 1e-12, "got {}", rep_near.distance);

        // 2. 3D boxes & cylinders & spheres (both stack and plc3 paths)
        let mut m3 = Model::new_3d();
        let bx1 = m3.box_("bx1", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let bx2 = m3.box_("bx2", (2.5, 0.25, 0.25), (3.5, 0.75, 0.75)); // dist to bx1 = 1.5
        let cy1 = m3.cylinder("cy1", (0.0, 5.0, 0.0), 0.5, 2.0);
        let cy2 = m3.cylinder("cy2", (3.0, 9.0, 0.5), 0.75, 1.0); // xy dist centers = 5.0 => gap = 5.0 - 0.5 - 0.75 = 3.75
        m3.overlay(&[("bx1", bx1), ("bx2", bx2), ("cy1", cy1), ("cy2", cy2)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();

        let rep_bx =
            ev3.clearance(&Selector::parse("region(bx1)").unwrap(), &Selector::parse("region(bx2)").unwrap()).unwrap();
        assert_eq!(rep_bx.status, ClearanceStatus::Disjoint);
        assert!((rep_bx.distance - 1.5).abs() < 1e-12, "got {}", rep_bx.distance);
        assert!((rep_bx.witness_a[0] - 1.0).abs() < 1e-12 && (rep_bx.witness_b[0] - 2.5).abs() < 1e-12);

        let rep_cy =
            ev3.clearance(&Selector::parse("region(cy1)").unwrap(), &Selector::parse("region(cy2)").unwrap()).unwrap();
        assert_eq!(rep_cy.status, ClearanceStatus::Disjoint);
        assert!((rep_cy.distance - 3.75).abs() < 1e-12, "got {}", rep_cy.distance);
        assert!((rep_cy.witness_a[0] - 0.3).abs() < 1e-12 && (rep_cy.witness_a[1] - 5.4).abs() < 1e-12);
        assert!((rep_cy.witness_b[0] - 2.55).abs() < 1e-12 && (rep_cy.witness_b[1] - 8.4).abs() < 1e-12);

        // 3D plc3 path: rotated cylinder vs box separated by exact distance 1.25 along X
        let mut mp = Model::new_3d();
        let pcyl = mp.cylinder("pcyl", (0.0, 0.0, 0.0), 0.5, 2.0);
        let rot_cyl = mp.transform(
            "rot_cyl",
            pcyl,
            vec![TStep::Rotate { axis: Axis::X, deg: 90.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
        );
        // Rotated cylinder has axis along -Y: x^2 + z^2 = 0.25, y in [-2, 0].
        // Place box at x in [1.75, 2.75], y in [-1.5, -0.5], z in [-0.5, 0.5] => exact min dist along x = 1.75 - 0.5 = 1.25
        let pbox = mp.box_("pbox", (1.75, -1.5, -0.5), (2.75, -0.5, 0.5));
        mp.overlay(&[("cyl", rot_cyl), ("blk", pbox)]);
        let evp = mp.eval(Tier::Complex).unwrap();
        assert!(evp.tagged_plc().is_some());
        let rep_plc =
            evp.clearance(&Selector::parse("region(cyl)").unwrap(), &Selector::parse("region(blk)").unwrap()).unwrap();
        assert_eq!(rep_plc.status, ClearanceStatus::Disjoint);
        assert!((rep_plc.distance - 1.25).abs() < 1e-12, "plc3 distance got {}", rep_plc.distance);
        assert!((rep_plc.witness_a[0] - 0.5).abs() < 1e-12 && rep_plc.witness_a[2].abs() < 1e-12);
        assert!((rep_plc.witness_b[0] - 1.75).abs() < 1e-12 && rep_plc.witness_b[2].abs() < 1e-12);

        // JSON serde round-trip
        let j = serde_json::to_string(&rep_plc).unwrap();
        assert_eq!(serde_json::from_str::<super::ClearanceReport>(&j).unwrap(), rep_plc);
    }
}
