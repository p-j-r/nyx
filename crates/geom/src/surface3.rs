// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analytic 3D surface oracles (`Surface3`), `geom -> femcore` topology contract types
//! (`SurfaceId`, `FaceId`, `CreaseId`, `CornerId`, `SurfHit3`, `CurveHit3`, `TaggedPlc`),
//! and world-frame curved/planar surface implementations using `Pose3`.

use crate::error::{GeomError, GeomResult};
use crate::expr::Dual;
use crate::math::*;
use std::collections::BTreeMap;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize)]
pub struct SurfaceId(pub u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize)]
pub struct FaceId(pub u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize)]
pub struct CreaseId(pub u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize)]
pub struct CornerId(pub u32);

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct SurfHit3 {
    pub p: [f64; 3],
    pub n: [f64; 3],
    pub uv: [f64; 2],
    pub k1: f64,
    pub k2: f64,
    pub dist: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct CurveHit3 {
    pub p: [f64; 3],
    pub tangent: [f64; 3],
    pub curvature: f64,
    pub t: f64,
    pub dist: f64,
}

/// Exact analytic surface projection, evaluation, normal, signed distance, and curvature oracle.
///
/// Sign conventions:
/// - `signed_distance(p)` is positive on the `+n` side of the surface and negative on the `-n` side.
/// - `SurfHit3::dist` is the unsigned distance `||p - hit.p|| >= 0`.
/// - Principal curvatures `(k1, k2)` are positive where the surface bends away from `+n` (convex outward
///   when `inward == false`, negative when `inward == true`).
pub trait Surface3: Send + Sync + std::fmt::Debug {
    fn kind_name(&self) -> &'static str;
    fn min_radius_of_curvature(&self) -> Option<f64>;
    fn signed_distance(&self, p: [f64; 3]) -> f64;
    fn project(&self, p: [f64; 3]) -> SurfHit3;
    fn eval(&self, uv: [f64; 2]) -> [f64; 3];
    fn normal(&self, p: [f64; 3]) -> [f64; 3];
    fn as_any(&self) -> &dyn std::any::Any;
}

#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct TaggedPlc {
    pub verts: Vec<[f64; 3]>,
    pub tris: Vec<PlcTri>,
    pub creases: Vec<PlcCreaseEdge>,
    pub corners: Vec<PlcCorner>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct PlcTri {
    pub v: [u32; 3],
    pub face_id: FaceId,
    pub surface_id: SurfaceId,
    pub region_pos: Option<u32>,
    pub region_neg: Option<u32>,
    pub is_sheet: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct PlcCreaseEdge {
    pub v: [u32; 2],
    pub crease_id: CreaseId,
    pub is_periodic_twin: Option<u32>,
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PlcCorner {
    pub v: u32,
    pub corner_id: CornerId,
    pub p_exact: [f64; 3],
}

impl TaggedPlc {
    pub fn bbox(&self) -> Aabb {
        let mut b = Aabb::EMPTY;
        for &p in &self.verts {
            b.grow(p);
        }
        b
    }

    /// Validates index bounds, non-degenerate triangles, distinct non-sheet regions, and
    /// watertight closed boundary orientation per volumetric region.
    pub fn watertight_check(&self) -> GeomResult<()> {
        let nv = self.verts.len();
        for (i, t) in self.tris.iter().enumerate() {
            if t.v.iter().any(|&vi| (vi as usize) >= nv) {
                return Err(GeomError(format!(
                    "topology check failed: tagged PLC triangle {i} references out-of-bounds vertex {:?}",
                    t.v
                )));
            }
            if t.v[0] == t.v[1] || t.v[1] == t.v[2] || t.v[2] == t.v[0] {
                return Err(GeomError(format!(
                    "topology check failed: tagged PLC triangle {i} has repeated vertices {:?}",
                    t.v
                )));
            }
            if !t.is_sheet && t.region_pos.is_some() && t.region_pos == t.region_neg {
                return Err(GeomError(format!(
                    "topology check failed: non-sheet triangle {i} has the same region on both sides ({:?})",
                    t.region_pos
                )));
            }
        }
        for (i, e) in self.creases.iter().enumerate() {
            if (e.v[0] as usize) >= nv || (e.v[1] as usize) >= nv {
                return Err(GeomError(format!(
                    "topology check failed: crease edge {i} references out-of-bounds vertex {:?}",
                    e.v
                )));
            }
            if e.v[0] == e.v[1] {
                return Err(GeomError(format!("topology check failed: crease edge {i} is degenerate ({:?})", e.v)));
            }
        }
        for (i, c) in self.corners.iter().enumerate() {
            if (c.v as usize) >= nv {
                return Err(GeomError(format!(
                    "topology check failed: corner {i} references out-of-bounds vertex {}",
                    c.v
                )));
            }
        }

        // Per-region edge incidence: (region_id, min_v, max_v) -> (forward_count, backward_count)
        let mut counts: BTreeMap<(u32, u32, u32), (usize, usize)> = BTreeMap::new();
        for t in &self.tris {
            if t.is_sheet && t.region_pos == t.region_neg {
                continue;
            }
            let edges = [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])];
            if let Some(r) = t.region_pos {
                for (a, b) in edges {
                    let (lo, hi, fwd) = if a < b { (a, b, true) } else { (b, a, false) };
                    let entry = counts.entry((r, lo, hi)).or_insert((0, 0));
                    if fwd {
                        entry.0 += 1;
                    } else {
                        entry.1 += 1;
                    }
                }
            }
            if let Some(r) = t.region_neg {
                for (a, b) in edges {
                    let (lo, hi, fwd) = if a < b { (a, b, false) } else { (b, a, true) };
                    let entry = counts.entry((r, lo, hi)).or_insert((0, 0));
                    if fwd {
                        entry.0 += 1;
                    } else {
                        entry.1 += 1;
                    }
                }
            }
        }
        for ((r, a, b), (fwd, bwd)) in counts {
            if fwd != bwd {
                return Err(GeomError(format!(
                    "topology check failed: tagged PLC region {r} is not closed along edge ({a}, {b}) (fwd={fwd}, bwd={bwd})"
                )));
            }
        }
        Ok(())
    }
}

fn ortho_basis_from_normal(n: V3) -> (V3, V3, V3) {
    let nu = unit3(n);
    let ref_v = if nu[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit3(cross3(nu, ref_v));
    let v = cross3(nu, u);
    (u, v, nu)
}

/// Analytic plane surface parameterized by orthonormal `(u, v)` from `origin`.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Plane3 {
    pub n: V3,
    pub d: f64,
    pub origin: V3,
    pub u: V3,
    pub v: V3,
}

impl Plane3 {
    pub fn new(origin: V3, n: V3) -> Self {
        let (u, v, nu) = ortho_basis_from_normal(n);
        Self { n: nu, d: dot3(nu, origin), origin, u, v }
    }

    pub fn from_frame(origin: V3, u: V3, v: V3, n: V3) -> Self {
        let nu = unit3(n);
        Self { n: nu, d: dot3(nu, origin), origin, u: unit3(u), v: unit3(v) }
    }

    pub fn from_pose(pose: Pose3) -> Self {
        let nu = unit3(pose.axes[2]);
        Self { n: nu, d: dot3(nu, pose.origin), origin: pose.origin, u: unit3(pose.axes[0]), v: unit3(pose.axes[1]) }
    }
}

impl Surface3 for Plane3 {
    fn kind_name(&self) -> &'static str {
        "plane"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        None
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        dot3(self.n, p) - self.d
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let sd = dot3(self.n, p) - self.d;
        let proj = sub3(p, mul3(self.n, sd));
        let delta = sub3(proj, self.origin);
        SurfHit3 {
            p: proj,
            n: self.n,
            uv: [dot3(delta, self.u), dot3(delta, self.v)],
            k1: 0.0,
            k2: 0.0,
            dist: sd.abs(),
        }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        add3(self.origin, add3(mul3(self.u, uv[0]), mul3(self.v, uv[1])))
    }

    fn normal(&self, _p: [f64; 3]) -> [f64; 3] {
        self.n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Closest point `(theta, [x, y])` on a 2D axis-aligned ellipse `(rx * cos(t), ry * sin(t))`
/// via Eberly's scale-normalized monotone Lagrange solver.
fn closest_point_ellipse_2d(rx: f64, ry: f64, q: V2) -> (f64, V2) {
    if (rx - ry).abs() <= 1e-12 * rx.max(ry) {
        let r = 0.5 * (rx + ry);
        let rho = q[0].hypot(q[1]);
        if rho == 0.0 {
            return (0.0, [r, 0.0]);
        }
        let ux = q[0] / rho;
        let uy = q[1] / rho;
        return (uy.atan2(ux).rem_euclid(TAU), [r * ux, r * uy]);
    }

    let swapped = rx < ry;
    let (e0_raw, e1_raw, qu, qv) = if swapped { (ry, rx, q[1], q[0]) } else { (rx, ry, q[0], q[1]) };
    let scale = e0_raw.max(1e-300);
    let e0 = 1.0_f64;
    let e1 = e1_raw / scale;
    let y0 = qu.abs() / scale;
    let y1 = qv.abs() / scale;
    let gap = ((e0_raw - e1_raw) * (e0_raw + e1_raw)) / (scale * scale);

    let (x0, x1) = if y1 <= 1e-300 {
        if gap > 0.0 && y0 < gap {
            let xx = y0 / gap;
            let yy = e1 * (1.0 - xx * xx).max(0.0).sqrt();
            (xx, yy)
        } else {
            (e0, 0.0)
        }
    } else if y0 <= 1e-300 {
        (0.0, e1)
    } else {
        // Solve in shifted coordinate `u = t + e1^2 > 0` so near-center queries `(y0, y1) ~ 1e-17`
        // suffer zero `t + e1^2` cancellation to zero.
        let e1_sq = e1 * e1;
        let n0 = e0 * y0;
        let n1 = e1 * y1;
        let mut u_lo = n1;
        let mut u_hi = n0.hypot(n1);
        let eval_g = |u: f64| -> (f64, f64) {
            let d0 = u + gap;
            let d1 = u;
            let r0 = n0 / d0;
            let r1 = n1 / d1;
            let g = r0 * r0 + r1 * r1 - 1.0;
            let dg = -2.0 * (r0 * r0 / d0 + r1 * r1 / d1);
            (g, dg)
        };
        let mut u = 0.5 * (u_lo + u_hi);
        for _ in 0..64 {
            let (g, dg) = eval_g(u);
            if !g.is_finite() || (u_hi - u_lo) <= 1e-15 * u.max(1e-300) {
                break;
            }
            if g.abs() <= 1e-15 {
                break;
            }
            if g > 0.0 {
                u_lo = u;
            } else {
                u_hi = u;
            }
            let next = if dg.is_finite() && dg.abs() > 1e-300 { u - g / dg } else { 0.5 * (u_lo + u_hi) };
            u = if next > u_lo && next < u_hi { next } else { 0.5 * (u_lo + u_hi) };
        }
        (y0 / (u + gap), (e1_sq * y1) / u)
    };

    let xu = if qu < 0.0 { -x0 * scale } else { x0 * scale };
    let xv = if qv < 0.0 { -x1 * scale } else { x1 * scale };
    let (px, py) = if swapped { (xv, xu) } else { (xu, xv) };
    let theta = (py / ry).atan2(px / rx).rem_euclid(TAU);
    (theta, [px, py])
}

/// Circular or elliptic cylinder wall in an arbitrary `Pose3`, bounded by local `z in [z0, z1]` on projection.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Cylinder3 {
    pub pose: Pose3,
    pub rx: f64,
    pub ry: f64,
    pub z0: f64,
    pub z1: f64,
    pub inward: bool,
}

impl Cylinder3 {
    pub fn circular(pose: Pose3, r: f64, z0: f64, z1: f64, inward: bool) -> Self {
        Self { pose, rx: r, ry: r, z0, z1, inward }
    }

    pub fn elliptic(pose: Pose3, rx: f64, ry: f64, z0: f64, z1: f64, inward: bool) -> Self {
        Self { pose, rx, ry, z0, z1, inward }
    }

    pub fn is_circular(&self) -> bool {
        (self.rx - self.ry).abs() <= 1e-12 * self.rx.max(self.ry)
    }

    fn clamp_z(&self, z: f64) -> f64 {
        let lo = self.z0.min(self.z1);
        let hi = self.z0.max(self.z1);
        let mut r = z;
        if lo.is_finite() {
            r = r.max(lo);
        }
        if hi.is_finite() {
            r = r.min(hi);
        }
        r
    }

    fn ellipse_normal_and_curvature(&self, theta: f64) -> (V2, f64) {
        let (st, ct) = theta.sin_cos();
        let n_raw = [self.ry * ct, self.rx * st];
        let n_len = norm2(n_raw);
        let n2 = if n_len > 0.0 { [n_raw[0] / n_len, n_raw[1] / n_len] } else { [1.0, 0.0] };
        let q = self.rx * self.rx * st * st + self.ry * self.ry * ct * ct;
        let k_local = if q > 0.0 { self.rx * self.ry / (q * q.sqrt()) } else { 0.0 };
        (n2, k_local)
    }
}

impl Surface3 for Cylinder3 {
    fn kind_name(&self) -> &'static str {
        if self.is_circular() {
            "cylinder"
        } else {
            "elliptic cylinder"
        }
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        let a = self.rx.abs();
        let b = self.ry.abs();
        let big = a.max(b);
        if big <= 0.0 {
            return None;
        }
        let small = a.min(b);
        Some(self.pose.scale * (small * small / big))
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let q = self.pose.inv_apply(p);
        let (_, cp) = closest_point_ellipse_2d(self.rx, self.ry, [q[0], q[1]]);
        let d2 = dist2([q[0], q[1]], cp) * self.pose.scale;
        let ell_val = (q[0] / self.rx).powi(2) + (q[1] / self.ry).powi(2) - 1.0;
        let outward_sd = if ell_val < 0.0 { -d2 } else { d2 };
        if self.inward {
            -outward_sd
        } else {
            outward_sd
        }
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let (theta, cp) = closest_point_ellipse_2d(self.rx, self.ry, [q[0], q[1]]);
        let z_loc = self.clamp_z(q[2]);
        let hit_p = self.pose.apply([cp[0], cp[1], z_loc]);
        let (n2, k_loc) = self.ellipse_normal_and_curvature(theta);
        let sign = if self.inward { -1.0 } else { 1.0 };
        let n = self.pose.apply_dir([sign * n2[0], sign * n2[1], 0.0]);
        let k1 = sign * k_loc / self.pose.scale;
        SurfHit3 { p: hit_p, n, uv: [theta, z_loc], k1, k2: 0.0, dist: norm3(sub3(p, hit_p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        let (s, c) = uv[0].sin_cos();
        self.pose.apply([self.rx * c, self.ry * s, uv[1]])
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Cone frustum or sharp cone in an arbitrary `Pose3`, extending from local `z = 0` (`r0`) to `z = h` (`r1`).
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Cone3 {
    pub pose: Pose3,
    pub r0: f64,
    pub r1: f64,
    pub h: f64,
    pub inward: bool,
}

impl Cone3 {
    pub fn new(pose: Pose3, r0: f64, r1: f64, h: f64, inward: bool) -> Self {
        Self { pose, r0, r1, h, inward }
    }
}

impl Surface3 for Cone3 {
    fn kind_name(&self) -> &'static str {
        "cone"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        let r_eff = if self.r0 > 0.0 && self.r1 > 0.0 { self.r0.min(self.r1) } else { self.r0.max(self.r1) };
        if r_eff > 0.0 && self.h > 0.0 {
            Some(self.pose.scale * r_eff * self.h.hypot(self.r0 - self.r1) / self.h)
        } else {
            None
        }
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let hit = self.project(p);
        let q = self.pose.inv_apply(p);
        let rho = q[0].hypot(q[1]);
        let dr = self.r1 - self.r0;
        let s_line = (rho - self.r0) * self.h - q[2] * dr;
        let outward_sign = if s_line < 0.0 { -1.0 } else { 1.0 };
        let sign = if self.inward { -outward_sign } else { outward_sign };
        sign * hit.dist
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let rho = q[0].hypot(q[1]);
        let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (q[0] / rho, q[1] / rho) };
        let u = uy.atan2(ux).rem_euclid(TAU);

        let dr = self.r1 - self.r0;
        let l2 = dr * dr + self.h * self.h;
        let v = if l2 > 0.0 { (((rho - self.r0) * dr + q[2] * self.h) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let rho_hit = self.r0 + dr * v;
        let z_hit = self.h * v;
        let hit_p = self.pose.apply([rho_hit * ux, rho_hit * uy, z_hit]);

        let s = l2.sqrt();
        let sign = if self.inward { -1.0 } else { 1.0 };
        let n_loc = if s > 0.0 {
            [sign * (self.h / s) * ux, sign * (self.h / s) * uy, sign * (-dr / s)]
        } else {
            [sign * ux, sign * uy, 0.0]
        };
        let n = self.pose.apply_dir(n_loc);

        let world_rho = rho_hit * self.pose.scale;
        let cos_alpha = if s > 0.0 { self.h / s } else { 1.0 };
        let k2 = if world_rho > 1e-15 { sign * cos_alpha / world_rho } else { 0.0 };

        SurfHit3 { p: hit_p, n, uv: [u, v], k1: 0.0, k2, dist: norm3(sub3(p, hit_p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        let rho = self.r0 + (self.r1 - self.r0) * uv[1];
        let (s, c) = uv[0].sin_cos();
        self.pose.apply([rho * c, rho * s, self.h * uv[1]])
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Analytic sphere surface centered at `center` with radius `r`.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Sphere3 {
    pub center: V3,
    pub r: f64,
    pub inward: bool,
}

impl Sphere3 {
    pub fn new(center: V3, r: f64, inward: bool) -> Self {
        Self { center, r, inward }
    }
}

impl Surface3 for Sphere3 {
    fn kind_name(&self) -> &'static str {
        "sphere"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        if self.r > 0.0 {
            Some(self.r)
        } else {
            None
        }
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let d = norm3(sub3(p, self.center)) - self.r;
        if self.inward {
            -d
        } else {
            d
        }
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let d = sub3(p, self.center);
        let len = norm3(d);
        let dir = if len == 0.0 { [1.0, 0.0, 0.0] } else { mul3(d, 1.0 / len) };
        let hit_p = add3(self.center, mul3(dir, self.r));
        let sign = if self.inward { -1.0 } else { 1.0 };
        let n = mul3(dir, sign);
        let u = dir[1].atan2(dir[0]).rem_euclid(TAU);
        let v = (-dir[2]).clamp(-1.0, 1.0).acos();
        let k = if self.r > 0.0 { sign / self.r } else { 0.0 };
        SurfHit3 { p: hit_p, n, uv: [u, v], k1: k, k2: k, dist: (len - self.r).abs() }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        let (su, cu) = uv[0].sin_cos();
        let (sv, cv) = uv[1].sin_cos();
        [self.center[0] + self.r * sv * cu, self.center[1] + self.r * sv * su, self.center[2] - self.r * cv]
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Analytic torus in an arbitrary `Pose3` with major radius `major` in local XY and minor tube radius `minor`.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Torus3 {
    pub pose: Pose3,
    pub major: f64,
    pub minor: f64,
    pub inward: bool,
}

impl Torus3 {
    pub fn new(pose: Pose3, major: f64, minor: f64, inward: bool) -> Self {
        Self { pose, major, minor, inward }
    }
}

impl Surface3 for Torus3 {
    fn kind_name(&self) -> &'static str {
        "torus"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        if self.minor <= 0.0 {
            return None;
        }
        let inner = self.major - self.minor;
        let r_min = if inner > 0.0 { self.minor.min(inner) } else { self.minor };
        Some(self.pose.scale * r_min)
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let q = self.pose.inv_apply(p);
        let d = ((q[0].hypot(q[1]) - self.major).hypot(q[2]) - self.minor) * self.pose.scale;
        if self.inward {
            -d
        } else {
            d
        }
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let rho = q[0].hypot(q[1]);
        let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (q[0] / rho, q[1] / rho) };
        let u = uy.atan2(ux).rem_euclid(TAU);

        let dr = rho - self.major;
        let dz = q[2];
        let dm = dr.hypot(dz);
        let v = if dm == 0.0 { 0.0 } else { dz.atan2(dr).rem_euclid(TAU) };
        let (sv, cv) = v.sin_cos();

        let rho_hit = self.major + self.minor * cv;
        let z_hit = self.minor * sv;
        let hit_p = self.pose.apply([rho_hit * ux, rho_hit * uy, z_hit]);

        let sign = if self.inward { -1.0 } else { 1.0 };
        let n = self.pose.apply_dir([sign * cv * ux, sign * cv * uy, sign * sv]);
        let k1 = if self.minor > 0.0 { sign / (self.pose.scale * self.minor) } else { 0.0 };
        let k2 = if rho_hit.abs() > 1e-15 { sign * cv / (self.pose.scale * rho_hit) } else { 0.0 };
        SurfHit3 { p: hit_p, n, uv: [u, v], k1, k2, dist: norm3(sub3(p, hit_p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        let (su, cu) = uv[0].sin_cos();
        let (sv, cv) = uv[1].sin_cos();
        let rho = self.major + self.minor * cv;
        self.pose.apply([rho * cu, rho * su, self.minor * sv])
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Surface of revolution generated by turning a CCW `(rho, z)` profile 360° around `pose`'s local Z axis.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Revolve3 {
    pub pose: Pose3,
    pub pts: Vec<V2>,
}

impl Revolve3 {
    pub fn new(pose: Pose3, pts: Vec<V2>) -> Self {
        Self { pose, pts }
    }

    fn active_segments(&self) -> Vec<(V2, V2)> {
        let n = self.pts.len();
        if n < 2 {
            return Vec::new();
        }
        let count = if n == 2 { 1 } else { n };
        let mut segs = Vec::with_capacity(count);
        for i in 0..count {
            let a = self.pts[i];
            let b = self.pts[(i + 1) % n];
            if a[0] <= 0.0 && b[0] <= 0.0 {
                continue;
            }
            if dist2(a, b) <= 0.0 {
                continue;
            }
            segs.push((a, b));
        }
        segs
    }
}

impl Surface3 for Revolve3 {
    fn kind_name(&self) -> &'static str {
        "revolve"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        let segs = self.active_segments();
        let mut best: Option<f64> = None;
        for (a, b) in segs {
            let d = sub2(b, a);
            let len = norm2(d);
            if len <= 0.0 {
                continue;
            }
            let n_rho = (d[1] / len).abs();
            if n_rho <= 1e-12 {
                continue;
            }
            let r_eff = if a[0] > 0.0 && b[0] > 0.0 { a[0].min(b[0]) } else { a[0].max(b[0]) };
            if r_eff > 0.0 {
                let rad = self.pose.scale * r_eff / n_rho;
                best = Some(best.map_or(rad, |cur| cur.min(rad)));
            }
        }
        best
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let q = self.pose.inv_apply(p);
        let q2 = [q[0].hypot(q[1]), q[2]];
        let segs = self.active_segments();
        let mut min_d = f64::INFINITY;
        for (a, b) in &segs {
            let d = sub2(*b, *a);
            let l2 = dot2(d, d);
            let t = if l2 > 0.0 { (dot2(sub2(q2, *a), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let c = add2(*a, mul2(d, t));
            min_d = min_d.min(dist2(q2, c));
        }
        if !min_d.is_finite() {
            return f64::INFINITY;
        }
        let n = self.pts.len();
        let inside = if n == 2 {
            let (a, b) = (self.pts[0], self.pts[1]);
            cross2(sub2(b, a), sub2(q2, a)) > 0.0
        } else {
            let mut ins = false;
            for i in 0..n {
                let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
                if (a[1] > q2[1]) != (b[1] > q2[1]) && q2[0] < (b[0] - a[0]) * (q2[1] - a[1]) / (b[1] - a[1]) + a[0] {
                    ins = !ins;
                }
            }
            ins
        };
        let d_world = min_d * self.pose.scale;
        if inside {
            -d_world
        } else {
            d_world
        }
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let rho = q[0].hypot(q[1]);
        let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (q[0] / rho, q[1] / rho) };
        let u = uy.atan2(ux).rem_euclid(TAU);
        let q2 = [rho, q[2]];

        let segs = self.active_segments();
        if segs.is_empty() {
            return SurfHit3 {
                p: self.pose.origin,
                n: self.pose.apply_dir([0.0, 0.0, 1.0]),
                uv: [u, 0.0],
                k1: 0.0,
                k2: 0.0,
                dist: norm3(sub3(p, self.pose.origin)),
            };
        }

        let mut best_d2 = f64::INFINITY;
        let mut best_idx = 0usize;
        let mut best_t = 0.0;
        let mut best_pt = segs[0].0;
        for (idx, &(a, b)) in segs.iter().enumerate() {
            let d = sub2(b, a);
            let l2 = dot2(d, d);
            let t = if l2 > 0.0 { (dot2(sub2(q2, a), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let c = add2(a, mul2(d, t));
            let d2 = dot2(sub2(q2, c), sub2(q2, c));
            if d2 < best_d2 {
                best_d2 = d2;
                best_idx = idx;
                best_t = t;
                best_pt = c;
            }
        }

        let (a, b) = segs[best_idx];
        let d = sub2(b, a);
        let len = norm2(d);
        // Outward 2D normal for CCW profile (interior on left): (dy, -dx) / len
        let n2d = if len > 0.0 { [d[1] / len, -d[0] / len] } else { [1.0, 0.0] };
        let hit_p = self.pose.apply([best_pt[0] * ux, best_pt[0] * uy, best_pt[1]]);
        let n = self.pose.apply_dir([n2d[0] * ux, n2d[0] * uy, n2d[1]]);
        let world_rho = best_pt[0] * self.pose.scale;
        let k2 = if world_rho > 1e-15 { n2d[0] / world_rho } else { 0.0 };
        let v = (best_idx as f64) + 0.25 + 0.5 * best_t;
        SurfHit3 { p: hit_p, n, uv: [u, v], k1: 0.0, k2, dist: norm3(sub3(p, hit_p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        let segs = self.active_segments();
        if segs.is_empty() {
            return self.pose.origin;
        }
        let raw_idx = if uv[1] <= 0.0 { 0 } else { (uv[1].floor() as usize).min(segs.len() - 1) };
        let t = ((uv[1] - (raw_idx as f64) - 0.25) * 2.0).clamp(0.0, 1.0);
        let (a, b) = segs[raw_idx];
        let rho = a[0] + (b[0] - a[0]) * t;
        let z = a[1] + (b[1] - a[1]) * t;
        let (su, cu) = uv[0].sin_cos();
        self.pose.apply([rho * cu, rho * su, z])
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Self-contained 2D generator curve for [`Extrude3`] (decoupled from 2D kernel edits).
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum ExtrudeWall2d {
    Line2 { p0: V2, p1: V2 },
    Arc2 { c: V2, r: f64, a0: f64, sweep: f64 },
    Ell2 { c: V2, a: f64, b: f64, phi: f64 },
    EllArc2 { c: V2, a: f64, b: f64, phi: f64, a0: f64, sweep: f64 },
    Quad2 { p: [V2; 3] },
    Cubic2 { p: [V2; 4] },
}

impl ExtrudeWall2d {
    pub(crate) fn eval(&self, t: f64) -> V2 {
        match *self {
            ExtrudeWall2d::Line2 { p0, p1 } => [p0[0] + t * (p1[0] - p0[0]), p0[1] + t * (p1[1] - p0[1])],
            ExtrudeWall2d::Arc2 { c, r, a0, sweep } => {
                let ang = a0 + t * sweep;
                [c[0] + r * ang.cos(), c[1] + r * ang.sin()]
            }
            ExtrudeWall2d::Ell2 { c, a, b, phi } => {
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = t.sin_cos();
                let lx = a * ct;
                let ly = b * st;
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            ExtrudeWall2d::EllArc2 { c, a, b, phi, a0, sweep } => {
                let th = a0 + t * sweep;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let lx = a * ct;
                let ly = b * st;
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            ExtrudeWall2d::Quad2 { p } => {
                let u = 1.0 - t;
                [
                    u * u * p[0][0] + 2.0 * u * t * p[1][0] + t * t * p[2][0],
                    u * u * p[0][1] + 2.0 * u * t * p[1][1] + t * t * p[2][1],
                ]
            }
            ExtrudeWall2d::Cubic2 { p } => {
                let u = 1.0 - t;
                let (u2, t2) = (u * u, t * t);
                let (b0, b1, b2, b3) = (u2 * u, 3.0 * u2 * t, 3.0 * u * t2, t2 * t);
                [
                    b0 * p[0][0] + b1 * p[1][0] + b2 * p[2][0] + b3 * p[3][0],
                    b0 * p[0][1] + b1 * p[1][1] + b2 * p[2][1] + b3 * p[3][1],
                ]
            }
        }
    }

    fn deriv(&self, t: f64) -> V2 {
        match *self {
            ExtrudeWall2d::Line2 { p0, p1 } => sub2(p1, p0),
            ExtrudeWall2d::Arc2 { r, a0, sweep, .. } => {
                let ang = a0 + t * sweep;
                [-r * sweep * ang.sin(), r * sweep * ang.cos()]
            }
            ExtrudeWall2d::Ell2 { a, b, phi, .. } => {
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = t.sin_cos();
                let lx = -a * st;
                let ly = b * ct;
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            ExtrudeWall2d::EllArc2 { a, b, phi, a0, sweep, .. } => {
                let th = a0 + t * sweep;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let lx = -a * sweep * st;
                let ly = b * sweep * ct;
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            ExtrudeWall2d::Quad2 { p } => {
                let u = 1.0 - t;
                [
                    2.0 * u * (p[1][0] - p[0][0]) + 2.0 * t * (p[2][0] - p[1][0]),
                    2.0 * u * (p[1][1] - p[0][1]) + 2.0 * t * (p[2][1] - p[1][1]),
                ]
            }
            ExtrudeWall2d::Cubic2 { p } => {
                let u = 1.0 - t;
                let (a0, a1, a2) = (3.0 * u * u, 6.0 * u * t, 3.0 * t * t);
                [
                    a0 * (p[1][0] - p[0][0]) + a1 * (p[2][0] - p[1][0]) + a2 * (p[3][0] - p[2][0]),
                    a0 * (p[1][1] - p[0][1]) + a1 * (p[2][1] - p[1][1]) + a2 * (p[3][1] - p[2][1]),
                ]
            }
        }
    }

    fn dderiv(&self, t: f64) -> V2 {
        match *self {
            ExtrudeWall2d::Line2 { .. } => [0.0, 0.0],
            ExtrudeWall2d::Arc2 { r, a0, sweep, .. } => {
                let ang = a0 + t * sweep;
                let s2 = sweep * sweep;
                [-r * s2 * ang.cos(), -r * s2 * ang.sin()]
            }
            ExtrudeWall2d::Ell2 { a, b, phi, .. } => {
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = t.sin_cos();
                let lx = -a * ct;
                let ly = -b * st;
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            ExtrudeWall2d::EllArc2 { a, b, phi, a0, sweep, .. } => {
                let th = a0 + t * sweep;
                let s2 = sweep * sweep;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let lx = -a * s2 * ct;
                let ly = -b * s2 * st;
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            ExtrudeWall2d::Quad2 { p } => {
                [2.0 * (p[2][0] - 2.0 * p[1][0] + p[0][0]), 2.0 * (p[2][1] - 2.0 * p[1][1] + p[0][1])]
            }
            ExtrudeWall2d::Cubic2 { p } => {
                let u = 1.0 - t;
                [
                    6.0 * u * (p[2][0] - 2.0 * p[1][0] + p[0][0]) + 6.0 * t * (p[3][0] - 2.0 * p[2][0] + p[1][0]),
                    6.0 * u * (p[2][1] - 2.0 * p[1][1] + p[0][1]) + 6.0 * t * (p[3][1] - 2.0 * p[2][1] + p[1][1]),
                ]
            }
        }
    }

    pub(crate) fn tangent_normal_curvature(&self, t: f64) -> (V2, V2, f64) {
        let d = self.deriv(t);
        let len = norm2(d);
        let tan = if len > 0.0 { [d[0] / len, d[1] / len] } else { [1.0, 0.0] };
        let n2 = [tan[1], -tan[0]]; // right normal (outward for CCW profile)
        let dd = self.dderiv(t);
        let kappa = if len > 1e-15 { cross2(d, dd) / (len * len * len) } else { 0.0 };
        (tan, n2, kappa)
    }

    fn closest_bezier(&self, q: V2) -> (f64, V2, bool) {
        const N: usize = 64;
        let eval_f = |t: f64| -> (f64, f64) {
            let diff = sub2(self.eval(t), q);
            let d = self.deriv(t);
            let dd = self.dderiv(t);
            (dot2(diff, d), dot2(d, d) + dot2(diff, dd))
        };
        let mut best_t = 0.0;
        let mut best_p = self.eval(0.0);
        let mut best_d2 = dot2(sub2(best_p, q), sub2(best_p, q));

        let p_end = self.eval(1.0);
        let d2_end = dot2(sub2(p_end, q), sub2(p_end, q));
        if d2_end < best_d2 {
            best_d2 = d2_end;
            best_t = 1.0;
            best_p = p_end;
        }

        let mut prev_t = 0.0;
        let mut prev_f = eval_f(0.0).0;
        for i in 1..=N {
            let ti = (i as f64) / (N as f64);
            let pi = self.eval(ti);
            let d2i = dot2(sub2(pi, q), sub2(pi, q));
            if d2i < best_d2 {
                best_d2 = d2i;
                best_t = ti;
                best_p = pi;
            }
            let fi = eval_f(ti).0;
            if prev_f == 0.0 || fi == 0.0 || (prev_f < 0.0) != (fi < 0.0) {
                let mut a = prev_t;
                let mut b = ti;
                let mut fa = prev_f;
                let mut t = 0.5 * (a + b);
                for _ in 0..48 {
                    let (f, df) = eval_f(t);
                    if f.abs() <= 1e-15 || (b - a) <= 1e-14 {
                        break;
                    }
                    if (f < 0.0) == (fa < 0.0) {
                        a = t;
                        fa = f;
                    } else {
                        b = t;
                    }
                    let next = if df.abs() > 1e-30 { t - f / df } else { 0.5 * (a + b) };
                    t = if next > a && next < b { next } else { 0.5 * (a + b) };
                }
                let pt = self.eval(t);
                let d2t = dot2(sub2(pt, q), sub2(pt, q));
                if d2t < best_d2 {
                    best_d2 = d2t;
                    best_t = t;
                    best_p = pt;
                }
            }
            prev_t = ti;
            prev_f = fi;
        }

        // Extra Newton polish from best sample in case tangent root touched without sign flip
        let mut t = best_t;
        for _ in 0..16 {
            let (f, df) = eval_f(t);
            if df.abs() <= 1e-30 {
                break;
            }
            let next = (t - f / df).clamp(0.0, 1.0);
            if (next - t).abs() < 1e-14 {
                t = next;
                break;
            }
            t = next;
        }
        let pt = self.eval(t);
        let d2t = dot2(sub2(pt, q), sub2(pt, q));
        if d2t < best_d2 {
            best_t = t;
            best_p = pt;
        }
        let interior = best_t > 1e-12 && best_t < 1.0 - 1e-12;
        (best_t, best_p, interior)
    }

    /// Returns `(t_param, closest_2d, is_interior_footpoint)`.
    fn closest(&self, q: V2) -> (f64, V2, bool) {
        match *self {
            ExtrudeWall2d::Line2 { p0, p1 } => {
                let d = sub2(p1, p0);
                let l2 = dot2(d, d);
                if l2 == 0.0 {
                    return (0.0, p0, false);
                }
                let raw = dot2(sub2(q, p0), d) / l2;
                let t = raw.clamp(0.0, 1.0);
                (t, add2(p0, mul2(d, t)), (0.0..=1.0).contains(&raw))
            }
            ExtrudeWall2d::Arc2 { c, r: _, a0, sweep } => {
                let d = sub2(q, c);
                if sweep.abs() >= TAU - 1e-12 {
                    let rho = norm2(d);
                    let ang = if rho == 0.0 { a0 } else { d[1].atan2(d[0]) };
                    let t = ((ang - a0) / sweep).rem_euclid(1.0);
                    return (t, self.eval(t), true);
                }
                let ang = if norm2(d) == 0.0 { a0 } else { d[1].atan2(d[0]) };
                let s_abs = sweep.abs();
                let mut rel = if sweep >= 0.0 { ang - a0 } else { a0 - ang };
                rel = rel.rem_euclid(TAU);
                if rel <= s_abs {
                    let t = rel / s_abs;
                    return (t, self.eval(t), true);
                }
                let p_start = self.eval(0.0);
                let p_end = self.eval(1.0);
                if dist2(q, p_start) <= dist2(q, p_end) {
                    (0.0, p_start, false)
                } else {
                    (1.0, p_end, false)
                }
            }
            ExtrudeWall2d::Ell2 { c, a, b, phi } => {
                let (sp, cp) = phi.sin_cos();
                let d = sub2(q, c);
                let ql = [cp * d[0] + sp * d[1], -sp * d[0] + cp * d[1]];
                let (theta, _) = closest_point_ellipse_2d(a, b, ql);
                (theta, self.eval(theta), true)
            }
            ExtrudeWall2d::Quad2 { .. } | ExtrudeWall2d::Cubic2 { .. } | ExtrudeWall2d::EllArc2 { .. } => {
                self.closest_bezier(q)
            }
        }
    }
}

/// Linear or tapered extrusion of a 2D boundary curve along `pose`'s local Z axis over `[z0, z1]`.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Extrude3 {
    pub pose: Pose3,
    pub seg: ExtrudeWall2d,
    pub z0: f64,
    pub z1: f64,
    pub taper_rad: f64,
    pub inward: bool,
}

impl Extrude3 {
    pub fn new(pose: Pose3, seg: ExtrudeWall2d, z0: f64, z1: f64, taper_rad: f64, inward: bool) -> Self {
        Self { pose, seg, z0, z1, taper_rad, inward }
    }

    fn clamp_z(&self, z: f64) -> f64 {
        let lo = self.z0.min(self.z1);
        let hi = self.z0.max(self.z1);
        let mut r = z;
        if lo.is_finite() {
            r = r.max(lo);
        }
        if hi.is_finite() {
            r = r.min(hi);
        }
        r
    }

    fn eval_local(&self, t: f64, z_loc: f64) -> V3 {
        let c = self.seg.eval(t);
        let (_, n2, _) = self.seg.tangent_normal_curvature(t);
        let off = (z_loc - self.z0) * self.taper_rad.tan();
        [c[0] - off * n2[0], c[1] - off * n2[1], z_loc]
    }
}

impl Surface3 for Extrude3 {
    fn kind_name(&self) -> &'static str {
        "extrude"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        let tau = self.taper_rad.tan();
        let cos_a = self.taper_rad.cos().abs().max(1e-12);
        let samples = match self.seg {
            ExtrudeWall2d::Line2 { .. } => return None,
            ExtrudeWall2d::Arc2 { .. } => 1,
            ExtrudeWall2d::Ell2 { .. }
            | ExtrudeWall2d::EllArc2 { .. }
            | ExtrudeWall2d::Quad2 { .. }
            | ExtrudeWall2d::Cubic2 { .. } => 32,
        };
        let z_vals = [self.z0, self.z1];
        let mut best: Option<f64> = None;
        for i in 0..=samples {
            let t = match self.seg {
                ExtrudeWall2d::Ell2 { .. } => (i as f64) * (TAU / (samples as f64)),
                _ => (i as f64) / (samples as f64),
            };
            let (_, _, kappa2) = self.seg.tangent_normal_curvature(t);
            if kappa2.abs() <= 1e-15 {
                continue;
            }
            for &z in &z_vals {
                if !z.is_finite() {
                    continue;
                }
                let denom = 1.0 - (z - self.z0) * tau * kappa2;
                let k2 = (cos_a * kappa2 / denom) / self.pose.scale;
                if k2.abs() > 1e-15 {
                    let r = 1.0 / k2.abs();
                    best = Some(best.map_or(r, |cur| cur.min(r)));
                }
            }
        }
        best
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let q = self.pose.inv_apply(p);
        let (t, c, interior) = self.seg.closest([q[0], q[1]]);
        let (_, n2, _) = self.seg.tangent_normal_curvature(t);
        let (sin_a, cos_a) = self.taper_rad.sin_cos();
        let delta = dot2(sub2([q[0], q[1]], c), n2);
        let d_loc = if interior {
            delta * cos_a + (q[2] - self.z0) * sin_a
        } else {
            let sign = if delta < 0.0 { -1.0 } else { 1.0 };
            let z_star = self.clamp_z(q[2] - (delta * cos_a + (q[2] - self.z0) * sin_a) * sin_a);
            let p_loc = self.eval_local(t, z_star);
            sign * norm3(sub3(q, p_loc))
        };
        let d_world = d_loc * self.pose.scale;
        if self.inward {
            -d_world
        } else {
            d_world
        }
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let (t, c, _) = self.seg.closest([q[0], q[1]]);
        let (_, n2, kappa2) = self.seg.tangent_normal_curvature(t);
        let (sin_a, cos_a) = self.taper_rad.sin_cos();
        let tau = sin_a / cos_a;
        let delta = dot2(sub2([q[0], q[1]], c), n2);
        let dz_unclamped = ((q[2] - self.z0) - delta * tau) / (1.0 + tau * tau);
        let z_loc = self.clamp_z(self.z0 + dz_unclamped);

        let q_hit = self.eval_local(t, z_loc);
        let hit_p = self.pose.apply(q_hit);
        let sign = if self.inward { -1.0 } else { 1.0 };
        let n_loc = [sign * cos_a * n2[0], sign * cos_a * n2[1], sign * sin_a];
        let n = self.pose.apply_dir(n_loc);

        let denom = 1.0 - (z_loc - self.z0) * tau * kappa2;
        let k2 = if denom.abs() > 1e-15 { sign * (cos_a * kappa2 / denom) / self.pose.scale } else { 0.0 };

        SurfHit3 { p: hit_p, n, uv: [t, z_loc], k1: 0.0, k2, dist: norm3(sub3(p, hit_p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        self.pose.apply(self.eval_local(uv[0], uv[1]))
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Parametric surface of revolution generated by sweeping a 2D meridian curve `seg`
/// in `(rho, z)` (`rho >= 0`) around `pose`'s local Z axis.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct RevolvedCurve3 {
    pub pose: Pose3,
    pub seg: ExtrudeWall2d,
    pub t_range: [f64; 2],
    pub inward: bool,
}

impl RevolvedCurve3 {
    pub fn new(pose: Pose3, seg: ExtrudeWall2d, t_range: [f64; 2], inward: bool) -> Self {
        Self { pose, seg, t_range, inward }
    }

    fn is_full_ellipse(&self) -> bool {
        matches!(self.seg, ExtrudeWall2d::Ell2 { .. }) && (self.t_range[1] - self.t_range[0]).abs() >= TAU - 1e-9
    }

    fn closest_meridian(&self, q: V2) -> (f64, V2, bool) {
        if !matches!(self.seg, ExtrudeWall2d::Ell2 { .. }) || self.is_full_ellipse() {
            return self.seg.closest(q);
        }
        let (t0, t1) = (self.t_range[0], self.t_range[1]);
        let eval_f = |t: f64| -> (f64, f64) {
            let diff = sub2(self.seg.eval(t), q);
            let d = self.seg.deriv(t);
            let dd = self.seg.dderiv(t);
            (dot2(diff, d), dot2(d, d) + dot2(diff, dd))
        };
        let mut best_t = t0;
        let mut best_p = self.seg.eval(t0);
        let mut best_d2 = dot2(sub2(best_p, q), sub2(best_p, q));
        let mut best_int = false;
        let p_end = self.seg.eval(t1);
        let d2_end = dot2(sub2(p_end, q), sub2(p_end, q));
        if d2_end < best_d2 {
            best_d2 = d2_end;
            best_t = t1;
            best_p = p_end;
        }
        const N: usize = 64;
        let mut prev_t = t0;
        let mut prev_f = eval_f(t0).0;
        for i in 1..=N {
            let ti = t0 + (t1 - t0) * ((i as f64) / (N as f64));
            let pi = self.seg.eval(ti);
            let d2i = dot2(sub2(pi, q), sub2(pi, q));
            if d2i < best_d2 {
                best_d2 = d2i;
                best_t = ti;
                best_p = pi;
                best_int = i < N;
            }
            let fi = eval_f(ti).0;
            if prev_f == 0.0 || fi == 0.0 || (prev_f < 0.0) != (fi < 0.0) {
                let mut a = prev_t;
                let mut b = ti;
                let mut fa = prev_f;
                let mut t = 0.5 * (a + b);
                for _ in 0..48 {
                    let (f, df) = eval_f(t);
                    if f.abs() <= 1e-15 || (b - a) <= 1e-14 {
                        break;
                    }
                    if (fa < 0.0) == (f < 0.0) {
                        a = t;
                        fa = f;
                    } else {
                        b = t;
                    }
                    let next = if df.abs() > 1e-30 { t - f / df } else { 0.5 * (a + b) };
                    t = if next > a && next < b { next } else { 0.5 * (a + b) };
                }
                let pt = self.seg.eval(t);
                let d2t = dot2(sub2(pt, q), sub2(pt, q));
                if d2t < best_d2 {
                    best_d2 = d2t;
                    best_t = t;
                    best_p = pt;
                    best_int = true;
                }
            }
            prev_t = ti;
            prev_f = fi;
        }
        (best_t, best_p, best_int)
    }
}

impl Surface3 for RevolvedCurve3 {
    fn kind_name(&self) -> &'static str {
        "revolve_curve"
    }

    fn min_radius_of_curvature(&self) -> Option<f64> {
        let samples = match self.seg {
            ExtrudeWall2d::Line2 { .. } => 8,
            _ => 32,
        };
        let mut best: Option<f64> = None;
        for i in 0..=samples {
            let t = self.t_range[0] + (self.t_range[1] - self.t_range[0]) * ((i as f64) / (samples as f64));
            let c = self.seg.eval(t);
            let (_, n2, kappa2) = self.seg.tangent_normal_curvature(t);
            let k1 = kappa2.abs() / self.pose.scale;
            if k1 > 1e-15 {
                let r1 = 1.0 / k1;
                best = Some(best.map_or(r1, |cur| cur.min(r1)));
            }
            let world_rho = c[0] * self.pose.scale;
            if world_rho > 1e-15 && n2[0].abs() > 1e-15 {
                let r2 = world_rho / n2[0].abs();
                best = Some(best.map_or(r2, |cur| cur.min(r2)));
            }
        }
        best
    }

    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let q = self.pose.inv_apply(p);
        let q2 = [q[0].hypot(q[1]), q[2]];
        let (t, c, interior) = self.closest_meridian(q2);
        let (_, n2, _) = self.seg.tangent_normal_curvature(t);
        let delta = dot2(sub2(q2, c), n2);
        let d_loc = if interior {
            delta
        } else {
            let sign = if delta < 0.0 { -1.0 } else { 1.0 };
            sign * dist2(q2, c)
        };
        let d_world = d_loc * self.pose.scale;
        if self.inward {
            -d_world
        } else {
            d_world
        }
    }

    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let rho = q[0].hypot(q[1]);
        let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (q[0] / rho, q[1] / rho) };
        let u = uy.atan2(ux).rem_euclid(TAU);
        let q2 = [rho, q[2]];
        let (t, c, _) = self.closest_meridian(q2);
        let (_, n2, kappa2) = self.seg.tangent_normal_curvature(t);
        let sign = if self.inward { -1.0 } else { 1.0 };
        let hit_p = self.pose.apply([c[0] * ux, c[0] * uy, c[1]]);
        let n = self.pose.apply_dir([sign * n2[0] * ux, sign * n2[0] * uy, sign * n2[1]]);
        let world_rho = c[0] * self.pose.scale;
        let k1 = sign * kappa2 / self.pose.scale;
        let k2 = if world_rho > 1e-15 { sign * n2[0] / world_rho } else { 0.0 };
        SurfHit3 { p: hit_p, n, uv: [u, t], k1, k2, dist: norm3(sub3(p, hit_p)) }
    }

    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        let c = self.seg.eval(uv[1]);
        let (su, cu) = uv[0].sin_cos();
        self.pose.apply([c[0] * cu, c[0] * su, c[1]])
    }

    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rotated_pose(origin: V3, axis: V3, angle: f64, scale: f64) -> Pose3 {
        let rot = Aff3::rotation(unit3(axis), angle, [0.0; 3]);
        Pose3 {
            origin,
            axes: [rot.apply_dir([1.0, 0.0, 0.0]), rot.apply_dir([0.0, 1.0, 0.0]), rot.apply_dir([0.0, 0.0, 1.0])],
            scale,
        }
    }

    fn verify_surface_invariants(surf: &dyn Surface3, uv: [f64; 2], offset: f64, eps: f64) {
        let p0 = surf.eval(uv);
        let h0 = surf.project(p0);
        assert!(h0.dist < 1e-10, "{} on-surface dist={}", surf.kind_name(), h0.dist);
        assert!(norm3(sub3(h0.p, p0)) < 1e-10, "{} on-surface proj mismatch", surf.kind_name());
        assert!((norm3(h0.n) - 1.0).abs() < 1e-12, "{} unit normal", surf.kind_name());

        // Check eval(project(p).uv) == project(p).p
        let p_eval_back = surf.eval(h0.uv);
        assert!(norm3(sub3(p_eval_back, h0.p)) < 1e-10, "{} uv roundtrip", surf.kind_name());

        // Normal perturbation along +offset * n projects back to p0 with signed_distance == offset
        let p_off = add3(p0, mul3(h0.n, offset));
        let h_off = surf.project(p_off);
        assert!(
            (h_off.dist - offset.abs()).abs() < 1e-9,
            "{} offset dist {} vs {}",
            surf.kind_name(),
            h_off.dist,
            offset.abs()
        );
        assert!(norm3(sub3(h_off.p, p0)) < 1e-9, "{} offset projection", surf.kind_name());
        assert!(
            (surf.signed_distance(p_off) - offset).abs() < 1e-9,
            "{} signed_distance {} vs {}",
            surf.kind_name(),
            surf.signed_distance(p_off),
            offset
        );
        assert!(norm3(sub3(surf.normal(p_off), h0.n)) < 1e-9, "{} normal()", surf.kind_name());

        // Tangents from finite differences of eval(uv) must be orthogonal to (p_off - h_off.p)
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

    #[test]
    fn plane3_at_arbitrary_pose() {
        let pose = rotated_pose([1.5, -2.0, 3.0], [1.0, 1.0, 2.0], 0.9, 1.0);
        let plane = Plane3::from_pose(pose);
        assert_eq!(plane.kind_name(), "plane");
        assert_eq!(plane.min_radius_of_curvature(), None);
        verify_surface_invariants(&plane, [0.4, -0.7], 0.5, 1e-5);
        verify_surface_invariants(&plane, [-1.2, 2.3], -0.4, 1e-5);
        let h = plane.project(plane.eval([0.1, 0.2]));
        assert_eq!((h.k1, h.k2), (0.0, 0.0));
    }

    #[test]
    fn cylinder3_circular_and_elliptic_at_arbitrary_pose() {
        let pose = rotated_pose([2.0, 1.0, -1.5], [0.3, -1.0, 0.5], 1.1, 2.0);
        let cyl = Cylinder3::circular(pose, 1.5, -1.0, 3.0, false);
        assert_eq!(cyl.kind_name(), "cylinder");
        assert!((cyl.min_radius_of_curvature().unwrap() - 3.0).abs() < 1e-12);
        verify_surface_invariants(&cyl, [0.8, 1.0], 0.25, 1e-5);
        verify_surface_invariants(&cyl, [4.2, 0.5], -0.25, 1e-5);
        let h = cyl.project(cyl.eval([0.8, 1.0]));
        assert!((h.k1 - 1.0 / 3.0).abs() < 1e-12);
        assert_eq!(h.k2, 0.0);

        // Inward elliptic cylinder
        let ell = Cylinder3::elliptic(pose, 2.0, 1.0, -1.0, 3.0, true);
        assert_eq!(ell.kind_name(), "elliptic cylinder");
        // min radius = scale * (b^2 / a) = 2.0 * (1.0 / 2.0) = 1.0
        assert!((ell.min_radius_of_curvature().unwrap() - 1.0).abs() < 1e-12);
        verify_surface_invariants(&ell, [0.7, 1.2], 0.1, 1e-5);
        verify_surface_invariants(&ell, [2.1, 0.4], -0.1, 1e-5);
        // At major apex theta = 0: local kappa = a/b^2 = 2.0, world k1 = -2.0 / 2.0 = -1.0
        let h0 = ell.project(ell.eval([0.0, 1.0]));
        assert!((h0.k1 - (-1.0)).abs() < 1e-12);
        // At minor apex theta = PI/2: local kappa = b/a^2 = 0.25, world k1 = -0.25 / 2.0 = -0.125
        let h1 = ell.project(ell.eval([std::f64::consts::FRAC_PI_2, 1.0]));
        assert!((h1.k1 - (-0.125)).abs() < 1e-12);
    }

    #[test]
    fn cone3_at_arbitrary_pose() {
        let pose = rotated_pose([-1.0, 0.5, 2.0], [1.0, -0.4, 0.2], 0.85, 1.5);
        let cone = Cone3::new(pose, 2.0, 1.0, 4.0, false);
        assert_eq!(cone.kind_name(), "cone");
        let l = 4.0_f64.hypot(1.0);
        let expected_min_r = 1.5 * 1.0 * l / 4.0;
        assert!((cone.min_radius_of_curvature().unwrap() - expected_min_r).abs() < 1e-12);
        verify_surface_invariants(&cone, [1.3, 0.5], 0.2, 1e-5);
        verify_surface_invariants(&cone, [4.5, 0.3], -0.2, 1e-5);
        let h = cone.project(cone.eval([1.3, 0.5]));
        // At v=0.5, rho_loc=1.5, world_rho = 2.25, cos_alpha = 4/sqrt(17)
        let expected_k2 = (4.0 / l) / 2.25;
        assert_eq!(h.k1, 0.0);
        assert!((h.k2 - expected_k2).abs() < 1e-12);

        // Inward sharp cone
        let sharp = Cone3::new(pose, 2.0, 0.0, 3.0, true);
        verify_surface_invariants(&sharp, [0.5, 0.4], 0.15, 1e-5);
        assert!(sharp.min_radius_of_curvature().is_some());
    }

    #[test]
    fn sphere3_outward_and_inward() {
        let s_out = Sphere3::new([1.0, -2.0, 0.5], 2.5, false);
        assert_eq!(s_out.kind_name(), "sphere");
        assert_eq!(s_out.min_radius_of_curvature(), Some(2.5));
        verify_surface_invariants(&s_out, [1.1, 0.9], 0.4, 1e-5);
        verify_surface_invariants(&s_out, [3.7, 2.1], -0.3, 1e-5);
        let h = s_out.project([5.0, -2.0, 0.5]);
        assert!((h.k1 - 0.4).abs() < 1e-12 && (h.k2 - 0.4).abs() < 1e-12);

        let s_in = Sphere3::new([1.0, -2.0, 0.5], 2.5, true);
        verify_surface_invariants(&s_in, [1.1, 0.9], 0.3, 1e-5);
        let h_in = s_in.project([5.0, -2.0, 0.5]);
        assert!((h_in.k1 - (-0.4)).abs() < 1e-12 && (h_in.k2 - (-0.4)).abs() < 1e-12);
    }

    #[test]
    fn torus3_at_arbitrary_pose_and_curvatures() {
        let pose = rotated_pose([0.5, -1.0, 2.5], [0.2, 0.9, -0.4], 1.25, 2.0);
        let tor = Torus3::new(pose, 3.0, 1.0, false);
        assert_eq!(tor.kind_name(), "torus");
        assert!((tor.min_radius_of_curvature().unwrap() - 2.0).abs() < 1e-12);
        verify_surface_invariants(&tor, [0.9, 0.4], 0.2, 1e-5);
        verify_surface_invariants(&tor, [2.2, 2.8], -0.2, 1e-5);

        // Outer equator (v = 0): k1 = 1/(2*1) = 0.5, k2 = +1/(2*(3+1)) = 0.125
        let h_out = tor.project(tor.eval([0.5, 0.0]));
        assert!((h_out.k1 - 0.5).abs() < 1e-12);
        assert!((h_out.k2 - 0.125).abs() < 1e-12);

        // Inner equator (v = PI): k1 = 0.5, k2 = -1/(2*(3-1)) = -0.25 (hyperbolic saddle)
        let h_in = tor.project(tor.eval([0.5, std::f64::consts::PI]));
        assert!((h_in.k1 - 0.5).abs() < 1e-12);
        assert!((h_in.k2 - (-0.25)).abs() < 1e-12);
    }

    #[test]
    fn revolve3_at_arbitrary_pose() {
        let pose = rotated_pose([-2.0, 3.0, 1.0], [1.0, 2.0, -1.0], 0.65, 1.5);
        // Closed CCW profile in (rho, z): frustum + bottom/top caps
        let rev = Revolve3::new(pose, vec![[0.0, 0.0], [2.0, 0.0], [1.0, 3.0], [0.0, 3.0]]);
        assert_eq!(rev.kind_name(), "revolve");
        assert!(rev.min_radius_of_curvature().is_some());
        // seg 0: bottom disk (uv[1] = 0.25 + 0.5*t)
        verify_surface_invariants(&rev, [0.8, 0.5], 0.15, 1e-5);
        // seg 1: cone wall (uv[1] = 1.25 + 0.5*t)
        verify_surface_invariants(&rev, [2.1, 1.5], 0.2, 1e-5);
        verify_surface_invariants(&rev, [2.1, 1.5], -0.2, 1e-5);
        // seg 2: top disk (uv[1] = 2.25 + 0.5*t)
        verify_surface_invariants(&rev, [1.4, 2.5], 0.15, 1e-5);
    }

    #[test]
    fn extrude3_curved_and_tapered_at_arbitrary_pose() {
        let pose = rotated_pose([1.0, -1.0, 0.5], [-0.5, 0.8, 0.3], 0.95, 1.2);
        // Tapered circular arc wall
        let arc_wall = Extrude3::new(
            pose,
            ExtrudeWall2d::Arc2 { c: [0.5, -0.5], r: 2.0, a0: 0.2, sweep: 2.0 },
            0.0,
            2.0,
            0.15,
            false,
        );
        assert_eq!(arc_wall.kind_name(), "extrude");
        assert!(arc_wall.min_radius_of_curvature().is_some());
        verify_surface_invariants(&arc_wall, [0.5, 1.0], 0.12, 1e-5);
        verify_surface_invariants(&arc_wall, [0.5, 1.0], -0.12, 1e-5);

        // Straight cubic Bezier wall
        let bez_wall = Extrude3::new(
            pose,
            ExtrudeWall2d::Cubic2 { p: [[0.0, 0.0], [1.0, 1.2], [2.0, -0.8], [3.0, 0.5]] },
            -1.0,
            2.0,
            0.0,
            false,
        );
        verify_surface_invariants(&bez_wall, [0.45, 0.5], 0.08, 1e-5);
        verify_surface_invariants(&bez_wall, [0.45, 0.5], -0.08, 1e-5);
    }

    #[test]
    fn revolved_curve3_ellipse_and_bezier_at_arbitrary_pose() {
        let pose = rotated_pose([-1.0, 2.0, 0.5], [0.4, 0.7, -0.5], 0.8, 1.5);
        let ell_rev = RevolvedCurve3::new(
            pose,
            ExtrudeWall2d::Ell2 { c: [4.0, 0.5], a: 1.2, b: 0.7, phi: 0.35 },
            [0.0, TAU],
            false,
        );
        assert_eq!(ell_rev.kind_name(), "revolve_curve");
        assert!(ell_rev.min_radius_of_curvature().is_some());
        verify_surface_invariants(&ell_rev, [1.1, 0.9], 0.08, 1e-5);
        verify_surface_invariants(&ell_rev, [1.1, 0.9], -0.08, 1e-5);

        let ell_inward = RevolvedCurve3::new(
            pose,
            ExtrudeWall2d::Ell2 { c: [4.0, 0.5], a: 1.2, b: 0.7, phi: 0.35 },
            [0.0, TAU],
            true,
        );
        verify_surface_invariants(&ell_inward, [2.3, 1.4], 0.06, 1e-5);

        let bez_rev = RevolvedCurve3::new(
            pose,
            ExtrudeWall2d::Cubic2 { p: [[2.0, 0.0], [3.2, 0.6], [2.4, 1.8], [3.5, 2.5]] },
            [0.0, 1.0],
            false,
        );
        verify_surface_invariants(&bez_rev, [0.85, 0.45], 0.05, 1e-5);
        verify_surface_invariants(&bez_rev, [0.85, 0.45], -0.05, 1e-5);
    }

    #[test]
    fn tagged_plc_watertight_and_bbox() {
        // Closed tetrahedron for region 0 against void (None)
        let mut plc = TaggedPlc {
            verts: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            tris: vec![
                PlcTri {
                    v: [0, 2, 1],
                    face_id: FaceId(0),
                    surface_id: SurfaceId(0),
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                },
                PlcTri {
                    v: [0, 1, 3],
                    face_id: FaceId(1),
                    surface_id: SurfaceId(1),
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                },
                PlcTri {
                    v: [1, 2, 3],
                    face_id: FaceId(2),
                    surface_id: SurfaceId(2),
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                },
                PlcTri {
                    v: [2, 0, 3],
                    face_id: FaceId(3),
                    surface_id: SurfaceId(3),
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                },
            ],
            creases: vec![PlcCreaseEdge { v: [0, 1], crease_id: CreaseId(0), is_periodic_twin: None }],
            corners: vec![PlcCorner { v: 0, corner_id: CornerId(0), p_exact: [0.0, 0.0, 0.0] }],
        };
        assert_eq!(plc.bbox(), Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]));
        plc.watertight_check().expect("closed tetrahedron is watertight");

        // Flip one triangle -> breaks watertight closure
        plc.tris[0].v = [0, 1, 2];
        assert!(plc.watertight_check().is_err());
    }
}

// ============================================================================
// Cold post-construction forward-mode AD (`Surface3Dual` + `DualAff3`)
// ============================================================================

#[inline]
pub fn dual_dot3(a: [Dual; 3], b: [Dual; 3]) -> Dual {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn dual_cross3(a: [Dual; 3], b: [Dual; 3]) -> [Dual; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
pub fn dual_norm3(a: [Dual; 3]) -> Dual {
    dual_dot3(a, a).sqrt()
}

#[inline]
pub fn dual_unit3(a: [Dual; 3]) -> [Dual; 3] {
    let n = dual_norm3(a);
    if n.val <= 1e-300 {
        return [Dual::constant(0.0); 3];
    }
    [a[0] / n, a[1] / n, a[2] / n]
}

/// Transform a primal local gradient `g_loc` into the world frame via `M^{-T} g_loc`
/// (exact gradient of `F(M^{-1}(p - t))` with respect to `p`).
#[inline]
pub(crate) fn world_grad_from_inv_aff(inv_aff: &Aff3, g_loc: V3) -> V3 {
    [
        g_loc[0] * inv_aff.m[0][0] + g_loc[1] * inv_aff.m[1][0] + g_loc[2] * inv_aff.m[2][0],
        g_loc[0] * inv_aff.m[0][1] + g_loc[1] * inv_aff.m[1][1] + g_loc[2] * inv_aff.m[2][1],
        g_loc[0] * inv_aff.m[0][2] + g_loc[1] * inv_aff.m[1][2] + g_loc[2] * inv_aff.m[2][2],
    ]
}

/// Dual 3D affine transformation `x -> m * p + t` carrying primal matrix/translation and exact
/// first derivatives with respect to a scalar design parameter `theta`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DualAff3 {
    pub m: [[Dual; 3]; 3],
    pub t: [Dual; 3],
}

impl DualAff3 {
    pub const ID: Self = Self {
        m: [
            [Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)],
            [Dual::constant(0.0), Dual::constant(1.0), Dual::constant(0.0)],
            [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
        ],
        t: [Dual::constant(0.0); 3],
    };

    #[inline]
    pub fn apply(&self, p: [Dual; 3]) -> [Dual; 3] {
        let row = |i: usize| self.m[i][0] * p[0] + self.m[i][1] * p[1] + self.m[i][2] * p[2] + self.t[i];
        [row(0), row(1), row(2)]
    }

    #[inline]
    pub fn apply_dir(&self, v: [Dual; 3]) -> [Dual; 3] {
        let row = |i: usize| self.m[i][0] * v[0] + self.m[i][1] * v[1] + self.m[i][2] * v[2];
        [row(0), row(1), row(2)]
    }

    #[inline]
    pub fn primal_aff3(&self) -> Aff3 {
        Aff3 {
            m: [
                [self.m[0][0].val, self.m[0][1].val, self.m[0][2].val],
                [self.m[1][0].val, self.m[1][1].val, self.m[1][2].val],
                [self.m[2][0].val, self.m[2][1].val, self.m[2][2].val],
            ],
            t: [self.t[0].val, self.t[1].val, self.t[2].val],
        }
    }

    pub fn from_pose3(p: &Pose3) -> Self {
        let s = Dual::constant(p.scale);
        let m = [
            [Dual::constant(p.axes[0][0]) * s, Dual::constant(p.axes[1][0]) * s, Dual::constant(p.axes[2][0]) * s],
            [Dual::constant(p.axes[0][1]) * s, Dual::constant(p.axes[1][1]) * s, Dual::constant(p.axes[2][1]) * s],
            [Dual::constant(p.axes[0][2]) * s, Dual::constant(p.axes[1][2]) * s, Dual::constant(p.axes[2][2]) * s],
        ];
        Self { m, t: [Dual::constant(p.origin[0]), Dual::constant(p.origin[1]), Dual::constant(p.origin[2])] }
    }

    pub fn from_frame(origin: [Dual; 3], u: [Dual; 3], v: [Dual; 3], w: [Dual; 3]) -> Self {
        Self { m: [[u[0], v[0], w[0]], [u[1], v[1], w[1]], [u[2], v[2], w[2]]], t: origin }
    }

    pub fn from_aff2_xy(m: [[Dual; 2]; 2], t: [Dual; 2]) -> Self {
        let z = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        Self { m: [[m[0][0], m[0][1], z], [m[1][0], m[1][1], z], [z, z, one]], t: [t[0], t[1], z] }
    }

    pub fn det(&self) -> Dual {
        let m = &self.m;
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }

    pub fn cofactor(&self) -> [[Dual; 3]; 3] {
        let m = &self.m;
        [
            [
                m[1][1] * m[2][2] - m[1][2] * m[2][1],
                m[1][2] * m[2][0] - m[1][0] * m[2][2],
                m[1][0] * m[2][1] - m[1][1] * m[2][0],
            ],
            [
                m[0][2] * m[2][1] - m[0][1] * m[2][2],
                m[0][0] * m[2][2] - m[0][2] * m[2][0],
                m[0][1] * m[2][0] - m[0][0] * m[2][1],
            ],
            [
                m[0][1] * m[1][2] - m[0][2] * m[1][1],
                m[0][2] * m[1][0] - m[0][0] * m[1][2],
                m[0][0] * m[1][1] - m[0][1] * m[1][0],
            ],
        ]
    }

    pub fn inverse(&self) -> Option<Self> {
        let d = self.det();
        if !d.is_finite() || d.val.abs() <= 1e-300 {
            return None;
        }
        let inv_d = Dual::constant(1.0) / d;
        let c = self.cofactor();
        let m = [
            [c[0][0] * inv_d, c[1][0] * inv_d, c[2][0] * inv_d],
            [c[0][1] * inv_d, c[1][1] * inv_d, c[2][1] * inv_d],
            [c[0][2] * inv_d, c[1][2] * inv_d, c[2][2] * inv_d],
        ];
        let inv_lin = Self { m, t: [Dual::constant(0.0); 3] };
        let t_pos = inv_lin.apply_dir(self.t);
        let t = [-t_pos[0], -t_pos[1], -t_pos[2]];
        Some(Self { m, t })
    }

    /// Maps a local normal vector through `M^{-T}` (unit-normalized in `Dual` arithmetic,
    /// preserving outward orientation under reflections via `det.val.signum()`).
    pub fn apply_normal(&self, n: [Dual; 3]) -> [Dual; 3] {
        let d = self.det();
        if !d.is_finite() || d.val == 0.0 {
            return [Dual::constant(0.0); 3];
        }
        let sgn = Dual::constant(d.val.signum());
        let c = self.cofactor();
        let v = [
            (c[0][0] * n[0] + c[0][1] * n[1] + c[0][2] * n[2]) * sgn,
            (c[1][0] * n[0] + c[1][1] * n[1] + c[1][2] * n[2]) * sgn,
            (c[2][0] * n[0] + c[2][1] * n[1] + c[2][2] * n[2]) * sgn,
        ];
        dual_unit3(v)
    }

    /// `self` applied after `o`.
    pub fn after(&self, o: &Self) -> Self {
        let mut m = [[Dual::constant(0.0); 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = self.m[i][0] * o.m[0][j] + self.m[i][1] * o.m[1][j] + self.m[i][2] * o.m[2][j];
            }
        }
        Self { m, t: self.apply(o.t) }
    }

    pub fn translate(t: [Dual; 3]) -> Self {
        Self { t, ..Self::ID }
    }

    pub fn scaling(s: Dual, about: [Dual; 3]) -> Self {
        let one_minus_s = Dual::constant(1.0) - s;
        Self {
            m: [
                [s, Dual::constant(0.0), Dual::constant(0.0)],
                [Dual::constant(0.0), s, Dual::constant(0.0)],
                [Dual::constant(0.0), Dual::constant(0.0), s],
            ],
            t: [about[0] * one_minus_s, about[1] * one_minus_s, about[2] * one_minus_s],
        }
    }

    pub fn scaling_aniso(f: [Dual; 3], about: [Dual; 3]) -> Self {
        let z = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        Self {
            m: [[f[0], z, z], [z, f[1], z], [z, z, f[2]]],
            t: [about[0] * (one - f[0]), about[1] * (one - f[1]), about[2] * (one - f[2])],
        }
    }

    pub fn mirror(axis: usize, at: Dual) -> Self {
        let mut a = Self::ID;
        a.m[axis][axis] = Dual::constant(-1.0);
        a.t[axis] = at * Dual::constant(2.0);
        a
    }

    pub fn rotation(k: V3, rad: Dual, about: [Dual; 3]) -> Self {
        let (s, c) = rad.sin_cos();
        let omc = Dual::constant(1.0) - c;
        let (kx, ky, kz) = (Dual::constant(k[0]), Dual::constant(k[1]), Dual::constant(k[2]));
        let m = [
            [c + kx * kx * omc, kx * ky * omc - kz * s, kx * kz * omc + ky * s],
            [ky * kx * omc + kz * s, c + ky * ky * omc, ky * kz * omc - kx * s],
            [kz * kx * omc - ky * s, kz * ky * omc + kx * s, c + kz * kz * omc],
        ];
        let r = Self { m, t: [Dual::constant(0.0); 3] };
        let neg_about = [-about[0], -about[1], -about[2]];
        Self::translate(about).after(&r).after(&Self::translate(neg_about))
    }

    /// Maps local `(u, v, w)` into world axes via `scene::axis_perm(axis)`.
    pub fn from_axis_perm(axis: usize) -> Self {
        let pm = crate::scene::axis_perm(axis);
        let mut m = [[Dual::constant(0.0); 3]; 3];
        for i in 0..3 {
            m[pm[i]][i] = Dual::constant(1.0);
        }
        Self { m, t: [Dual::constant(0.0); 3] }
    }

    /// Right-handed frame matching `Pose3::from_axis(origin, axis)`.
    pub fn from_right_handed_axis(origin: [Dual; 3], axis: usize) -> Self {
        let a = axis % 3;
        let b = (a + 1) % 3;
        let c = (a + 2) % 3;
        let mut m = [[Dual::constant(0.0); 3]; 3];
        m[b][0] = Dual::constant(1.0);
        m[c][1] = Dual::constant(1.0);
        m[a][2] = Dual::constant(1.0);
        Self { m, t: origin }
    }
}

/// Cold post-construction dual (forward-mode AD) evaluation interface for 3D surfaces.
///
/// Kept completely separate from [`Surface3`] so hot-path `Surface3::project` and `f64` B-rep
/// evaluation incur zero `Dual` overhead.
pub trait Surface3Dual: Send + Sync + std::fmt::Debug {
    fn kind_name(&self) -> &'static str;

    /// Evaluates `(signed_dist, unit_normal, vn_along_unit_normal)` at fixed world point `p`.
    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)>;

    /// Evaluates the dual surface point `S(uv; theta)` at `(u, v)`.
    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let _ = uv;
        None
    }

    /// Evaluates the unit dual surface normal `n(uv; theta)` at `(u, v)`.
    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let _ = uv;
        None
    }

    /// Evaluates the dual implicit residual `F(p; theta)` (`F = 0` on surface).
    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        let _ = p;
        None
    }

    /// Spatial gradient `grad_p F` of `implicit_f_dual` at primal point `p`.
    fn implicit_grad_f(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let _ = p;
        None
    }

    /// Cold primal `(uv, signed_distance)` lookup from world point `p` for parametric surfaces.
    fn project_uv_primal(&self, p: [f64; 3]) -> Option<([f64; 2], f64)> {
        let _ = p;
        None
    }

    /// Evaluates exact outward normal velocity along `outward_n` at surface point `p`.
    fn normal_velocity_along(&self, p: [f64; 3], outward_n: [f64; 3]) -> f64 {
        if let (Some(g), Some(f_d)) = (
            self.implicit_grad_f(p),
            self.implicit_f_dual([Dual::constant(p[0]), Dual::constant(p[1]), Dual::constant(p[2])]),
        ) {
            let denom = dot3(outward_n, g);
            if denom.abs() > 1e-18 {
                return -f_d.deriv / denom;
            }
        }
        let Some((_, n_s, vn)) = self.eval_raw_dual(p) else {
            return 0.0;
        };
        if dot3(n_s, outward_n) >= 0.0 {
            vn
        } else {
            -vn
        }
    }

    /// Evaluates full 3D parametric point velocity `dp/dtheta` at fixed surface `(u, v)`
    /// closest to `p`, when parametric `project_uv_primal`/`eval_dual` are available.
    fn eval_dp_at(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let (uv, _) = self.project_uv_primal(p)?;
        let pd = self.eval_dual([Dual::constant(uv[0]), Dual::constant(uv[1])])?;
        Some([pd[0].deriv, pd[1].deriv, pd[2].deriv])
    }
}

fn eval_raw_from_implicit(surf: &dyn Surface3Dual, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
    let pd = [Dual::constant(p[0]), Dual::constant(p[1]), Dual::constant(p[2])];
    let f = surf.implicit_f_dual(pd)?;
    let g_w = surf.implicit_grad_f(p)?;
    let gl = norm3(g_w);
    if gl <= 1e-30 {
        return None;
    }
    Some((f.val / gl, mul3(g_w, 1.0 / gl), -f.deriv / gl))
}

fn eval_raw_from_parametric(surf: &dyn Surface3Dual, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
    let (uv, sd) = surf.project_uv_primal(p)?;
    let uvd = [Dual::constant(uv[0]), Dual::constant(uv[1])];
    let pd = surf.eval_dual(uvd)?;
    let nd = surf.normal_dual(uvd)?;
    let n = [nd[0].val, nd[1].val, nd[2].val];
    let nl = norm3(n);
    if nl <= 1e-30 {
        return None;
    }
    let n_unit = mul3(n, 1.0 / nl);
    let dp = [pd[0].deriv, pd[1].deriv, pd[2].deriv];
    Some((sd, n_unit, dot3(dp, n_unit)))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DualPlane3 {
    pub n: [Dual; 3],
    pub d: Dual,
}

impl DualPlane3 {
    pub fn from_point_normal(origin: [Dual; 3], normal: [Dual; 3]) -> Self {
        let n = dual_unit3(normal);
        let d = dual_dot3(n, origin);
        Self { n, d }
    }

    pub fn from_local(aff: &DualAff3, q0: [Dual; 3], n0: [Dual; 3]) -> Self {
        let p_w = aff.apply(q0);
        let n_w = aff.apply_normal(n0);
        Self { n: n_w, d: dual_dot3(n_w, p_w) }
    }
}

impl Surface3Dual for DualPlane3 {
    fn kind_name(&self) -> &'static str {
        "plane"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_implicit(self, p)
    }

    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        Some(dual_dot3(self.n, p) - self.d)
    }

    fn implicit_grad_f(&self, _p: [f64; 3]) -> Option<[f64; 3]> {
        Some([self.n[0].val, self.n[1].val, self.n[2].val])
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DualCylinder3 {
    pub inv_pose: DualAff3,
    pub rx: Dual,
    pub ry: Dual,
}

impl Surface3Dual for DualCylinder3 {
    fn kind_name(&self) -> &'static str {
        "cylinder"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_implicit(self, p)
    }

    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        let q = self.inv_pose.apply(p);
        let u = q[0] / self.rx;
        let v = q[1] / self.ry;
        Some(u * u + v * v - Dual::constant(1.0))
    }

    fn implicit_grad_f(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let inv_p = self.inv_pose.primal_aff3();
        let q = inv_p.apply(p);
        let g_loc = [2.0 * q[0] / (self.rx.val * self.rx.val), 2.0 * q[1] / (self.ry.val * self.ry.val), 0.0];
        Some(world_grad_from_inv_aff(&inv_p, g_loc))
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DualCone3 {
    pub inv_pose: DualAff3,
    pub r0: Dual,
    pub r1: Dual,
    pub h: Dual,
}

impl Surface3Dual for DualCone3 {
    fn kind_name(&self) -> &'static str {
        "cone"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_implicit(self, p)
    }

    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        let q = self.inv_pose.apply(p);
        let rho = q[0].hypot(q[1]);
        if rho.val <= 1e-14 * self.r0.val.max(self.r1.val).max(1.0) {
            return None;
        }
        let slope = (self.r1 - self.r0) / self.h;
        Some(rho - (self.r0 + slope * q[2]))
    }

    fn implicit_grad_f(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let inv_p = self.inv_pose.primal_aff3();
        let q = inv_p.apply(p);
        let rho = q[0].hypot(q[1]);
        if rho <= 1e-14 * self.r0.val.max(self.r1.val).max(1.0) {
            return None;
        }
        let slope = (self.r1.val - self.r0.val) / self.h.val;
        let g_loc = [q[0] / rho, q[1] / rho, -slope];
        Some(world_grad_from_inv_aff(&inv_p, g_loc))
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DualSphere3 {
    pub inv_pose: DualAff3,
    pub center: [Dual; 3],
    pub r: Dual,
}

impl Surface3Dual for DualSphere3 {
    fn kind_name(&self) -> &'static str {
        "sphere"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_implicit(self, p)
    }

    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        let q0 = self.inv_pose.apply(p);
        let q = [q0[0] - self.center[0], q0[1] - self.center[1], q0[2] - self.center[2]];
        Some(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - self.r * self.r)
    }

    fn implicit_grad_f(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let inv_p = self.inv_pose.primal_aff3();
        let q0 = inv_p.apply(p);
        let g_loc = [
            2.0 * (q0[0] - self.center[0].val),
            2.0 * (q0[1] - self.center[1].val),
            2.0 * (q0[2] - self.center[2].val),
        ];
        Some(world_grad_from_inv_aff(&inv_p, g_loc))
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DualTorus3 {
    pub inv_pose: DualAff3,
    pub major: Dual,
    pub minor: Dual,
}

impl Surface3Dual for DualTorus3 {
    fn kind_name(&self) -> &'static str {
        "torus"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_implicit(self, p)
    }

    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        let q = self.inv_pose.apply(p);
        let rho = q[0].hypot(q[1]);
        if rho.val <= 1e-14 * self.major.val.max(1.0) {
            return None;
        }
        let dr = rho - self.major;
        Some(dr * dr + q[2] * q[2] - self.minor * self.minor)
    }

    fn implicit_grad_f(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let inv_p = self.inv_pose.primal_aff3();
        let q = inv_p.apply(p);
        let rho = q[0].hypot(q[1]);
        if rho <= 1e-14 * self.major.val.max(1.0) {
            return None;
        }
        let dr = rho - self.major.val;
        let g_loc = [2.0 * dr * (q[0] / rho), 2.0 * dr * (q[1] / rho), 2.0 * q[2]];
        Some(world_grad_from_inv_aff(&inv_p, g_loc))
    }
}

/// Cold dual 2D curve primitive aligned 1-to-1 with [`ExtrudeWall2d`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DualExtrudeWall2d {
    Line2 { p0: [Dual; 2], p1: [Dual; 2] },
    Arc2 { c: [Dual; 2], r: Dual, a0: Dual, sweep: Dual },
    Ell2 { c: [Dual; 2], a: Dual, b: Dual, phi: Dual },
    EllArc2 { c: [Dual; 2], a: Dual, b: Dual, phi: Dual, a0: Dual, sweep: Dual },
    Quad2 { p: [[Dual; 2]; 3] },
    Cubic2 { p: [[Dual; 2]; 4] },
}

impl DualExtrudeWall2d {
    pub fn primal(&self) -> ExtrudeWall2d {
        match *self {
            Self::Line2 { p0, p1 } => ExtrudeWall2d::Line2 { p0: [p0[0].val, p0[1].val], p1: [p1[0].val, p1[1].val] },
            Self::Arc2 { c, r, a0, sweep } => {
                ExtrudeWall2d::Arc2 { c: [c[0].val, c[1].val], r: r.val, a0: a0.val, sweep: sweep.val }
            }
            Self::Ell2 { c, a, b, phi } => {
                ExtrudeWall2d::Ell2 { c: [c[0].val, c[1].val], a: a.val, b: b.val, phi: phi.val }
            }
            Self::EllArc2 { c, a, b, phi, a0, sweep } => ExtrudeWall2d::EllArc2 {
                c: [c[0].val, c[1].val],
                a: a.val,
                b: b.val,
                phi: phi.val,
                a0: a0.val,
                sweep: sweep.val,
            },
            Self::Quad2 { p } => ExtrudeWall2d::Quad2 { p: p.map(|q| [q[0].val, q[1].val]) },
            Self::Cubic2 { p } => ExtrudeWall2d::Cubic2 { p: p.map(|q| [q[0].val, q[1].val]) },
        }
    }

    pub fn eval_dual(&self, t: Dual) -> [Dual; 2] {
        match *self {
            Self::Line2 { p0, p1 } => [p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t],
            Self::Arc2 { c, r, a0, sweep } => {
                let (s, cs) = (a0 + t * sweep).sin_cos();
                [c[0] + r * cs, c[1] + r * s]
            }
            Self::Ell2 { c, a, b, phi } => {
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = t.sin_cos();
                let lx = a * ct;
                let ly = b * st;
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            Self::EllArc2 { c, a, b, phi, a0, sweep } => {
                let th = a0 + t * sweep;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let lx = a * ct;
                let ly = b * st;
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            Self::Quad2 { p } => {
                let u = Dual::constant(1.0) - t;
                let (a, b, c) = (u * u, Dual::constant(2.0) * u * t, t * t);
                [a * p[0][0] + b * p[1][0] + c * p[2][0], a * p[0][1] + b * p[1][1] + c * p[2][1]]
            }
            Self::Cubic2 { p } => {
                let u = Dual::constant(1.0) - t;
                let u2 = u * u;
                let t2 = t * t;
                let (a, b, c, d) = (u2 * u, Dual::constant(3.0) * u2 * t, Dual::constant(3.0) * u * t2, t2 * t);
                [
                    a * p[0][0] + b * p[1][0] + c * p[2][0] + d * p[3][0],
                    a * p[0][1] + b * p[1][1] + c * p[2][1] + d * p[3][1],
                ]
            }
        }
    }

    pub fn deriv_dual(&self, t: Dual) -> [Dual; 2] {
        match *self {
            Self::Line2 { p0, p1 } => [p1[0] - p0[0], p1[1] - p0[1]],
            Self::Arc2 { r, a0, sweep, .. } => {
                let (s, cs) = (a0 + t * sweep).sin_cos();
                [-r * sweep * s, r * sweep * cs]
            }
            Self::Ell2 { a, b, phi, .. } => {
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = t.sin_cos();
                let lx = -a * st;
                let ly = b * ct;
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            Self::EllArc2 { a, b, phi, a0, sweep, .. } => {
                let th = a0 + t * sweep;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let lx = -a * sweep * st;
                let ly = b * sweep * ct;
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            Self::Quad2 { p } => {
                let u = Dual::constant(1.0) - t;
                let two = Dual::constant(2.0);
                [
                    two * u * (p[1][0] - p[0][0]) + two * t * (p[2][0] - p[1][0]),
                    two * u * (p[1][1] - p[0][1]) + two * t * (p[2][1] - p[1][1]),
                ]
            }
            Self::Cubic2 { p } => {
                let u = Dual::constant(1.0) - t;
                let three = Dual::constant(3.0);
                let six = Dual::constant(6.0);
                let (a0, a1, a2) = (three * u * u, six * u * t, three * t * t);
                [
                    a0 * (p[1][0] - p[0][0]) + a1 * (p[2][0] - p[1][0]) + a2 * (p[3][0] - p[2][0]),
                    a0 * (p[1][1] - p[0][1]) + a1 * (p[2][1] - p[1][1]) + a2 * (p[3][1] - p[2][1]),
                ]
            }
        }
    }

    /// Outward 2D unit normal `[dy, -dx] / ||d||` for a CCW profile.
    pub fn normal_dual(&self, t: Dual) -> [Dual; 2] {
        let d = self.deriv_dual(t);
        let len = d[0].hypot(d[1]);
        if len.val <= 1e-30 {
            return [Dual::constant(1.0), Dual::constant(0.0)];
        }
        [d[1] / len, -d[0] / len]
    }
}

/// Cold dual wrapper for [`Extrude3`], supporting arbitrary `DualAff3` transforms (including anisotropic scaling).
#[derive(Clone, Debug)]
pub struct DualExtrude3 {
    pub pose: DualAff3,
    pub seg: DualExtrudeWall2d,
    pub z0: Dual,
    pub z1: Dual,
    pub taper_rad: Dual,
    pub inward: bool,
    inv_primal_aff: Aff3,
    local_primal: Extrude3,
}

impl DualExtrude3 {
    pub fn new(
        pose: DualAff3,
        seg: DualExtrudeWall2d,
        z0: Dual,
        z1: Dual,
        taper_rad: Dual,
        inward: bool,
    ) -> Option<Self> {
        let inv_primal_aff = pose.primal_aff3().inverse()?;
        let local_primal = Extrude3::new(Pose3::ID, seg.primal(), z0.val, z1.val, taper_rad.val, inward);
        Some(Self { pose, seg, z0, z1, taper_rad, inward, inv_primal_aff, local_primal })
    }
}

impl Surface3Dual for DualExtrude3 {
    fn kind_name(&self) -> &'static str {
        "extrude"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_parametric(self, p)
    }

    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let c = self.seg.eval_dual(uv[0]);
        let n2 = self.seg.normal_dual(uv[0]);
        let off = (uv[1] - self.z0) * self.taper_rad.tan();
        Some(self.pose.apply([c[0] - off * n2[0], c[1] - off * n2[1], uv[1]]))
    }

    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let n2 = self.seg.normal_dual(uv[0]);
        let (sa, ca) = self.taper_rad.sin_cos();
        let sgn = Dual::constant(if self.inward { -1.0 } else { 1.0 });
        let n_loc = [ca * n2[0] * sgn, ca * n2[1] * sgn, sa * sgn];
        Some(self.pose.apply_normal(n_loc))
    }

    fn project_uv_primal(&self, p: [f64; 3]) -> Option<([f64; 2], f64)> {
        let q = self.inv_primal_aff.apply(p);
        let h = self.local_primal.project(q);
        let p_w = self.pose.primal_aff3().apply(h.p);
        let n_loc = h.n;
        let g_w = world_grad_from_inv_aff(&self.inv_primal_aff, n_loc);
        let gl = norm3(g_w);
        let n_w = if gl > 1e-30 { mul3(g_w, 1.0 / gl) } else { h.n };
        let sd = dot3(sub3(p, p_w), n_w);
        Some((h.uv, sd))
    }
}

/// Cold dual wrapper for [`RevolvedCurve3`], supporting arbitrary `DualAff3` transforms and curved meridians.
#[derive(Clone, Debug)]
pub struct DualRevolvedCurve3 {
    pub pose: DualAff3,
    pub seg: DualExtrudeWall2d,
    pub t_range: [f64; 2],
    pub inward: bool,
    inv_primal_aff: Aff3,
    local_primal: RevolvedCurve3,
}

impl DualRevolvedCurve3 {
    pub fn new(pose: DualAff3, seg: DualExtrudeWall2d, t_range: [f64; 2], inward: bool) -> Option<Self> {
        let inv_primal_aff = pose.primal_aff3().inverse()?;
        let local_primal = RevolvedCurve3::new(Pose3::ID, seg.primal(), t_range, inward);
        Some(Self { pose, seg, t_range, inward, inv_primal_aff, local_primal })
    }
}

impl Surface3Dual for DualRevolvedCurve3 {
    fn kind_name(&self) -> &'static str {
        "revolve_curve"
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        eval_raw_from_parametric(self, p)
    }

    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let c = self.seg.eval_dual(uv[1]);
        let (su, cu) = uv[0].sin_cos();
        Some(self.pose.apply([c[0] * cu, c[0] * su, c[1]]))
    }

    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let n2 = self.seg.normal_dual(uv[1]);
        let (su, cu) = uv[0].sin_cos();
        let sgn = Dual::constant(if self.inward { -1.0 } else { 1.0 });
        let n_loc = [n2[0] * cu * sgn, n2[0] * su * sgn, n2[1] * sgn];
        Some(self.pose.apply_normal(n_loc))
    }

    fn project_uv_primal(&self, p: [f64; 3]) -> Option<([f64; 2], f64)> {
        let q = self.inv_primal_aff.apply(p);
        let h = self.local_primal.project(q);
        let p_w = self.pose.primal_aff3().apply(h.p);
        let g_w = world_grad_from_inv_aff(&self.inv_primal_aff, h.n);
        let gl = norm3(g_w);
        let n_w = if gl > 1e-30 { mul3(g_w, 1.0 / gl) } else { h.n };
        let sd = dot3(sub3(p, p_w), n_w);
        Some((h.uv, sd))
    }
}

/// Cold dual wrapper transforming any [`Surface3Dual`] through an affine [`DualAff3`].
#[derive(Clone, Debug)]
pub struct DualTransformedSurface3 {
    pub inner: Arc<dyn Surface3Dual>,
    pub aff: DualAff3,
    pub inv_aff: DualAff3,
    inv_primal: Aff3,
}

impl DualTransformedSurface3 {
    pub fn new(inner: Arc<dyn Surface3Dual>, aff: DualAff3) -> Option<Self> {
        let inv_aff = aff.inverse()?;
        let inv_primal = inv_aff.primal_aff3();
        Some(Self { inner, aff, inv_aff, inv_primal })
    }
}

impl Surface3Dual for DualTransformedSurface3 {
    fn kind_name(&self) -> &'static str {
        self.inner.kind_name()
    }

    fn eval_raw_dual(&self, p: [f64; 3]) -> Option<(f64, [f64; 3], f64)> {
        if let Some(res) = eval_raw_from_implicit(self, p) {
            return Some(res);
        }
        eval_raw_from_parametric(self, p)
    }

    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        Some(self.aff.apply(self.inner.eval_dual(uv)?))
    }

    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        Some(self.aff.apply_normal(self.inner.normal_dual(uv)?))
    }

    fn implicit_f_dual(&self, p: [Dual; 3]) -> Option<Dual> {
        let q = self.inv_aff.apply(p);
        self.inner.implicit_f_dual(q)
    }

    fn implicit_grad_f(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let q = self.inv_primal.apply(p);
        let g_loc = self.inner.implicit_grad_f(q)?;
        Some(world_grad_from_inv_aff(&self.inv_primal, g_loc))
    }

    fn project_uv_primal(&self, p: [f64; 3]) -> Option<([f64; 2], f64)> {
        let q = self.inv_primal.apply(p);
        let (uv, _) = self.inner.project_uv_primal(q)?;
        let uvd = [Dual::constant(uv[0]), Dual::constant(uv[1])];
        let pw_d = self.eval_dual(uvd)?;
        let nw_d = self.normal_dual(uvd)?;
        let pw = [pw_d[0].val, pw_d[1].val, pw_d[2].val];
        let nw = [nw_d[0].val, nw_d[1].val, nw_d[2].val];
        let nl = norm3(nw);
        let sd = if nl > 1e-30 { dot3(sub3(p, pw), mul3(nw, 1.0 / nl)) } else { norm3(sub3(p, pw)) };
        Some((uv, sd))
    }
}
