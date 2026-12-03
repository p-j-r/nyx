// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Tier-1 exact algebraic discriminants, grazing detection, and analytic intersection curves
//! for `Plane x Plane`, `Plane x Quadric`, `Sphere x Sphere`, coaxial `{Cylinder, Cone, Torus, Revolve}`,
//! and non-coaxial DLLP quadric pairs.

use crate::curve3::{Circle3, CreaseGeom, Ellipse3, Hyperbola3, Line3, Parabola3};
use crate::error::{GeomError, GeomResult};
use crate::math::*;
use crate::surface3::{Cone3, Cylinder3, Plane3, Revolve3, Sphere3, Surface3, Torus3};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

/// Result of intersecting a Tier-1 analytic pair `(a, b)` inside region `bounds`.
#[derive(Clone, Debug)]
pub enum SsiResult {
    /// Pair does not intersect within `bounds` (and does not graze within `tol`).
    Disjoint,
    /// Surfaces coincide (or overlap over a 2D patch).
    Coincident,
    /// Exact crossing branches (empty iff `Disjoint`/`Coincident`).
    Curves(Vec<CreaseGeom>),
}

/// Generates chord-bounded world-frame seed points along a [`CreaseGeom`] (endpoints included).
pub fn seed_crease_points(crease: &CreaseGeom, delta: f64) -> Vec<V3> {
    let dev = if delta > 0.0 && delta.is_finite() {
        delta
    } else {
        (1e-4 * crease.length()).max(1e-12)
    };
    crease.discretize(dev, f64::INFINITY).into_iter().map(|(_, p)| p).collect()
}

/// True if `p` falls inside `bounds` (padded by `tol`), or if `bounds` is empty (unbounded query).
pub(crate) fn in_bounds_pad(bounds: Aabb, p: V3, tol: f64) -> bool {
    bounds.is_empty()
        || (p[0] >= bounds.lo[0] - tol
            && p[0] <= bounds.hi[0] + tol
            && p[1] >= bounds.lo[1] - tol
            && p[1] <= bounds.hi[1] + tol
            && p[2] >= bounds.lo[2] - tol
            && p[2] <= bounds.hi[2] + tol)
}

/// Exact Tier-1 surface-surface intersection & algebraic tangency oracle.
///
/// Refuses undecidable grazing/almost-tangent contacts within `tol` with `GeomErrorKind::ToleranceOrGraze`.
pub fn intersect_surface_pair(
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

    if let (Some(pa), Some(pb)) = (any_a.downcast_ref::<Plane3>(), any_b.downcast_ref::<Plane3>()) {
        return Ok(Some(intersect_plane_plane(pa, pb, bounds, tol_eff)));
    }
    if let (Some(p), Some(s)) = (any_a.downcast_ref::<Plane3>(), any_b.downcast_ref::<Sphere3>()) {
        return intersect_plane_sphere(p, s, tol_eff).map(Some);
    }
    if let (Some(s), Some(p)) = (any_a.downcast_ref::<Sphere3>(), any_b.downcast_ref::<Plane3>()) {
        return intersect_plane_sphere(p, s, tol_eff).map(Some);
    }
    if let (Some(p), Some(c)) = (any_a.downcast_ref::<Plane3>(), any_b.downcast_ref::<Cylinder3>()) {
        return intersect_plane_cylinder(p, c, bounds, tol_eff).map(Some);
    }
    if let (Some(c), Some(p)) = (any_a.downcast_ref::<Cylinder3>(), any_b.downcast_ref::<Plane3>()) {
        return intersect_plane_cylinder(p, c, bounds, tol_eff).map(Some);
    }
    if let (Some(p), Some(k)) = (any_a.downcast_ref::<Plane3>(), any_b.downcast_ref::<Cone3>()) {
        return intersect_plane_cone(p, k, bounds, tol_eff).map(Some);
    }
    if let (Some(k), Some(p)) = (any_a.downcast_ref::<Cone3>(), any_b.downcast_ref::<Plane3>()) {
        return intersect_plane_cone(p, k, bounds, tol_eff).map(Some);
    }
    if let (Some(sa), Some(sb)) = (any_a.downcast_ref::<Sphere3>(), any_b.downcast_ref::<Sphere3>()) {
        return intersect_sphere_sphere(sa, sb, tol_eff).map(Some);
    }

    if let Some((orig_a, dir_a)) = axisymmetric_frame(any_a) {
        if let Some((orig_b, dir_b)) = axisymmetric_frame(any_b) {
            if let Some(res) = intersect_coaxial_pair((any_a, orig_a, dir_a), (any_b, orig_b, dir_b), bounds, tol_eff)? {
                return Ok(Some(res));
            }
        }
    }

    crate::dllp::intersect_quadrics(a, b, bounds, tol_eff)
}

// ---- 1. Plane x Plane -------------------------------------------------------------------------------------

pub(crate) fn normalized_plane(p: &Plane3) -> (V3, f64) {
    let len = norm3(p.n);
    if len > 0.0 {
        (mul3(p.n, 1.0 / len), p.d / len)
    } else {
        ([0.0, 0.0, 1.0], 0.0)
    }
}

fn intersect_plane_plane(p1: &Plane3, p2: &Plane3, bounds: Aabb, tol: f64) -> SsiResult {
    let (n1, d1) = normalized_plane(p1);
    let (n2, d2) = normalized_plane(p2);
    let cross = cross3(n1, n2);
    let sin_ang = norm3(cross);

    if sin_ang <= 1e-11 {
        let dot12 = dot3(n1, n2);
        let d_off = if dot12 >= 0.0 { (d1 - d2).abs() } else { (d1 + d2).abs() };
        return if d_off <= tol { SsiResult::Coincident } else { SsiResult::Disjoint };
    }

    let dir = mul3(cross, 1.0 / sin_ang);
    let dot12 = dot3(n1, n2);
    let inv_s2 = 1.0 / (sin_ang * sin_ang);

    let mut p_line = bounds.center();
    for _ in 0..2 {
        let r1 = d1 - dot3(n1, p_line);
        let r2 = d2 - dot3(n2, p_line);
        let a = (r1 - dot12 * r2) * inv_s2;
        let b = (r2 - dot12 * r1) * inv_s2;
        p_line = add3(p_line, add3(mul3(n1, a), mul3(n2, b)));
    }

    let pad = 0.5 * bounds.diagonal().max(tol.max(1e-12));
    let box_pad = bounds.pad(pad);
    let Some((t0, t1)) = clip_line_aabb(p_line, dir, box_pad) else {
        return SsiResult::Disjoint;
    };
    if t1 <= t0 {
        return SsiResult::Disjoint;
    }
    let p0 = add3(p_line, mul3(dir, t0));
    SsiResult::Curves(vec![CreaseGeom::Analytic {
        curve: Arc::new(Line3 { p0, dir }),
        t0: 0.0,
        t1: t1 - t0,
    }])
}

fn clip_line_aabb(p0: V3, dir: V3, b: Aabb) -> Option<(f64, f64)> {
    let mut t_min = f64::NEG_INFINITY;
    let mut t_max = f64::INFINITY;
    for k in 0..3 {
        if dir[k].abs() <= 1e-30 {
            if p0[k] < b.lo[k] || p0[k] > b.hi[k] {
                return None;
            }
        } else {
            let inv = 1.0 / dir[k];
            let mut ta = (b.lo[k] - p0[k]) * inv;
            let mut tb = (b.hi[k] - p0[k]) * inv;
            if ta > tb {
                std::mem::swap(&mut ta, &mut tb);
            }
            t_min = t_min.max(ta);
            t_max = t_max.min(tb);
            if t_min > t_max {
                return None;
            }
        }
    }
    if t_min.is_finite() && t_max.is_finite() { Some((t_min, t_max)) } else { None }
}

// ---- 2. Plane x Sphere ------------------------------------------------------------------------------------

fn intersect_plane_sphere(p: &Plane3, s: &Sphere3, tol: f64) -> GeomResult<SsiResult> {
    let (n, d_pl) = normalized_plane(p);
    let sd = dot3(n, s.center) - d_pl;
    let d = sd.abs();
    if s.r <= 0.0 {
        return if d <= tol {
            Err(GeomError("undecidable grazing tangency between plane and degenerate sphere within tolerance".into()))
        } else {
            Ok(SsiResult::Disjoint)
        };
    }
    if (d - s.r).abs() <= tol {
        return Err(GeomError(format!(
            "undecidable grazing tangency between plane and sphere (|d - r| = {:.3e} <= tolerance {tol:.3e})",
            (d - s.r).abs()
        )));
    }
    if d > s.r + tol {
        return Ok(SsiResult::Disjoint);
    }
    let center = sub3(s.center, mul3(n, sd));
    let r = ((s.r - d) * (s.r + d)).max(0.0).sqrt();
    let (u, v) = ortho_basis(n);
    Ok(SsiResult::Curves(vec![CreaseGeom::Analytic {
        curve: Arc::new(Circle3 { center, u, v, r }),
        t0: 0.0,
        t1: TAU,
    }]))
}

// ---- 3. Plane x Cylinder (circular & elliptic) ------------------------------------------------------------

fn intersect_plane_cylinder(p: &Plane3, cyl: &Cylinder3, bounds: Aabb, tol: f64) -> GeomResult<SsiResult> {
    intersect_plane_cylinder_with_guard(p, cyl, bounds, tol, None)
}

pub(crate) fn intersect_plane_cylinder_with_guard(
    p: &Plane3,
    cyl: &Cylinder3,
    bounds: Aabb,
    tol: f64,
    graze_guard: Option<&dyn Fn(V3) -> bool>,
) -> GeomResult<SsiResult> {
    if cyl.rx <= 0.0 || cyl.ry <= 0.0 || cyl.pose.scale <= 0.0 {
        return Ok(SsiResult::Disjoint);
    }
    let (n_w, d_w) = normalized_plane(p);
    let s = cyl.pose.scale;
    let tol_loc = tol / s;
    let [a, b, c] = cyl.pose.inv_apply_dir(n_w);
    let d_loc = (d_w - dot3(n_w, cyl.pose.origin)) / s;
    let (zlo, zhi) = if cyl.z0 <= cyl.z1 { (cyl.z0, cyl.z1) } else { (cyl.z1, cyl.z0) };
    let allow_graze = |pt: V3| graze_guard.is_none_or(|g| g(pt));

    if c.abs() <= 1e-12 {
        let m = a.hypot(b);
        let nx_e = a * cyl.rx;
        let ny_e = b * cyl.ry;
        let amp2 = nx_e * nx_e + ny_e * ny_e;
        let amp = amp2.sqrt();
        let gap = (d_loc.abs() - amp) * s / m.max(1e-30);
        if gap.abs() <= tol {
            if graze_guard.is_none() {
                return Err(GeomError(format!(
                    "undecidable grazing tangency between axial plane and cylinder (gap = {:.3e} <= tolerance {tol:.3e})",
                    gap.abs()
                )));
            }
            let (z_a, z_b) = resolve_finite_z_interval(&cyl.pose, zlo, zhi, bounds, tol);
            let sgn = if d_loc >= 0.0 { 1.0 } else { -1.0 };
            let px = if amp > 0.0 { cyl.rx * sgn * nx_e / amp } else { cyl.rx };
            let py = if amp > 0.0 { cyl.ry * sgn * ny_e / amp } else { 0.0 };
            let hits = (0..=4).any(|k| {
                let z = z_a + (z_b - z_a) * (k as f64) / 4.0;
                allow_graze(cyl.pose.apply([px, py, z]))
            });
            if hits {
                return Err(GeomError(format!(
                    "undecidable grazing tangency between axial plane and cylinder (gap = {:.3e} <= tolerance {tol:.3e})",
                    gap.abs()
                )));
            }
            return Ok(SsiResult::Disjoint);
        }
        if d_loc.abs() * s > amp * s + tol * m {
            return Ok(SsiResult::Disjoint);
        }

        let (z_a, z_b) = resolve_finite_z_interval(&cyl.pose, zlo, zhi, bounds, tol);
        if z_b <= z_a + 1e-15 {
            return Ok(SsiResult::Disjoint);
        }

        let u0 = d_loc / amp2;
        let v0 = (amp2 - d_loc * d_loc).max(0.0).sqrt() / amp2;
        let mut pts_xy = [
            [cyl.rx * (nx_e * u0 + ny_e * v0), cyl.ry * (ny_e * u0 - nx_e * v0)],
            [cyl.rx * (nx_e * u0 - ny_e * v0), cyl.ry * (ny_e * u0 + nx_e * v0)],
        ];
        pts_xy.sort_by(|x, y| x[0].total_cmp(&y[0]).then_with(|| x[1].total_cmp(&y[1])));

        let dir_w = unit3(cyl.pose.apply_dir([0.0, 0.0, 1.0]));
        let len_w = s * (z_b - z_a);
        let curves = pts_xy
            .into_iter()
            .map(|[px, py]| CreaseGeom::Analytic {
                curve: Arc::new(Line3 { p0: cyl.pose.apply([px, py, z_a]), dir: dir_w }),
                t0: 0.0,
                t1: len_w,
            })
            .collect();
        return Ok(SsiResult::Curves(curves));
    }

    let z_mid = d_loc / c;
    let a_z = -a * cyl.rx / c;
    let b_z = -b * cyl.ry / c;
    let r_z = a_z.hypot(b_z);
    let z_min = z_mid - r_z;
    let z_max = z_mid + r_z;

    if (zlo.is_finite() && z_max < zlo - tol_loc) || (zhi.is_finite() && z_min > zhi + tol_loc) {
        return Ok(SsiResult::Disjoint);
    }

    if r_z > tol_loc {
        let th_max = b_z.atan2(a_z);
        let th_min = th_max + PI;
        let p_ext_min = cyl.pose.apply([cyl.rx * th_min.cos(), cyl.ry * th_min.sin(), z_min]);
        let p_ext_max = cyl.pose.apply([cyl.rx * th_max.cos(), cyl.ry * th_max.sin(), z_max]);
        let graze_lo = zlo.is_finite()
            && (((z_min - zlo).abs() <= tol_loc && in_bounds_pad(bounds, p_ext_min, tol) && allow_graze(p_ext_min))
                || ((z_max - zlo).abs() <= tol_loc
                    && in_bounds_pad(bounds, p_ext_max, tol)
                    && allow_graze(p_ext_max)));
        let graze_hi = zhi.is_finite()
            && (((z_min - zhi).abs() <= tol_loc && in_bounds_pad(bounds, p_ext_min, tol) && allow_graze(p_ext_min))
                || ((z_max - zhi).abs() <= tol_loc
                    && in_bounds_pad(bounds, p_ext_max, tol)
                    && allow_graze(p_ext_max)));
        if graze_lo || graze_hi {
            return Err(GeomError(
                "undecidable grazing tangency between tilted plane and cylinder end rim within tolerance".into(),
            ));
        }
    }

    let z_center = if r_z <= tol_loc {
        let mut zc = z_mid;
        if zlo.is_finite() {
            zc = zc.max(zlo);
        }
        if zhi.is_finite() {
            zc = zc.min(zhi);
        }
        zc
    } else {
        z_mid
    };

    let c_loc = [0.0, 0.0, z_center];
    let a_vec = [cyl.rx, 0.0, a_z];
    let b_vec = [0.0, cyl.ry, b_z];
    let (u_w, v_w, sa, sb, t_shift) = conjugate_ellipse_to_world(&cyl.pose, a_vec, b_vec);
    let center_w = cyl.pose.apply(c_loc);
    let is_circle = (sa - sb).abs() <= 1e-12 * sa.max(sb);

    if r_z <= tol_loc {
        return Ok(SsiResult::Curves(vec![build_ellipse_or_circle_crease(
            center_w, u_w, v_w, sa, sb, is_circle, 0.0, TAU,
        )]));
    }

    let theta_max = b_z.atan2(a_z);
    let c_lo = if zlo.is_finite() { (zlo - z_mid) / r_z } else { -2.0 };
    let c_hi = if zhi.is_finite() { (zhi - z_mid) / r_z } else { 2.0 };
    let intervals = clip_cosine_intervals(c_lo, c_hi);
    if intervals.is_empty() {
        return Ok(SsiResult::Disjoint);
    }

    let mut out = Vec::with_capacity(intervals.len());
    for (psi0, psi1) in intervals {
        let (t0, t1) = if (psi1 - psi0) >= TAU - 1e-12 {
            (0.0, TAU)
        } else {
            let phi0 = (psi0 + theta_max - t_shift).rem_euclid(TAU);
            (phi0, phi0 + (psi1 - psi0))
        };
        out.push(build_ellipse_or_circle_crease(center_w, u_w, v_w, sa, sb, is_circle, t0, t1));
    }
    Ok(SsiResult::Curves(out))
}

// ---- 4. Plane x Cone --------------------------------------------------------------------------------------

fn intersect_plane_cone(p: &Plane3, cone: &Cone3, bounds: Aabb, tol: f64) -> GeomResult<SsiResult> {
    intersect_plane_cone_with_guard(p, cone, bounds, tol, None)
}

pub(crate) fn intersect_plane_cone_with_guard(
    p: &Plane3,
    cone: &Cone3,
    bounds: Aabb,
    tol: f64,
    graze_guard: Option<&dyn Fn(V3) -> bool>,
) -> GeomResult<SsiResult> {
    if cone.h <= 0.0 || cone.pose.scale <= 0.0 || (cone.r0 <= 0.0 && cone.r1 <= 0.0) {
        return Ok(SsiResult::Disjoint);
    }
    let dr = cone.r1 - cone.r0;
    if dr.abs() <= 1e-12 * cone.h.max(cone.r0).max(1.0) {
        let cyl = Cylinder3::circular(cone.pose, 0.5 * (cone.r0 + cone.r1), 0.0, cone.h, cone.inward);
        return intersect_plane_cylinder_with_guard(p, &cyl, bounds, tol, graze_guard);
    }

    let (n_w, d_w) = normalized_plane(p);
    let s = cone.pose.scale;
    let tol_loc = tol / s;
    let [a, b, c] = cone.pose.inv_apply_dir(n_w);
    let d_loc = (d_w - dot3(n_w, cone.pose.origin)) / s;
    let k = dr / cone.h;
    let z_apex = -cone.r0 / k;
    let d_apex = d_loc - c * z_apex;
    let allow_graze = |pt: V3| graze_guard.is_none_or(|g| g(pt));

    let m = a.hypot(b);
    if m <= 1e-12 {
        let z_hit = d_loc / c;
        if z_hit < -tol_loc || z_hit > cone.h + tol_loc {
            return Ok(SsiResult::Disjoint);
        }
        let z_clamped = z_hit.clamp(0.0, cone.h);
        let r_hit = cone.r0 + k * z_clamped;
        let center_w = cone.pose.apply([0.0, 0.0, z_clamped]);
        if r_hit.abs() <= tol_loc {
            if allow_graze(center_w) {
                return Err(GeomError(
                    "undecidable grazing tangency between plane and sharp cone apex within tolerance".into(),
                ));
            }
            return Ok(SsiResult::Disjoint);
        }
        let (u, v) = ortho_basis(unit3(cone.pose.apply_dir([0.0, 0.0, 1.0])));
        return Ok(SsiResult::Curves(vec![CreaseGeom::Analytic {
            curve: Arc::new(Circle3 { center: center_w, u, v, r: s * r_hit.abs() }),
            t0: 0.0,
            t1: TAU,
        }]));
    }

    let e_x = [a / m, b / m, 0.0];
    let e_y = [-b / m, a / m, 0.0];
    let e_z = [0.0, 0.0, 1.0];

    // Slant-generatrix grazing: plane lies within tol along an entire extreme generatrix of [0, h].
    let sd_plus0 = s * (m * cone.r0 - d_loc);
    let sd_plush = s * (m * cone.r1 + c * cone.h - d_loc);
    let sd_minus0 = s * (-m * cone.r0 - d_loc);
    let sd_minush = s * (-m * cone.r1 + c * cone.h - d_loc);
    let check_gen = |sgn: f64| -> bool {
        if graze_guard.is_none() {
            return true;
        }
        (0..=4).any(|idx| {
            let f = (idx as f64) / 4.0;
            let r = cone.r0 + (cone.r1 - cone.r0) * f;
            let z = cone.h * f;
            allow_graze(cone.pose.apply(add3(mul3(e_x, sgn * r), mul3(e_z, z))))
        })
    };
    if (sd_plus0.abs().max(sd_plush.abs()) <= tol && check_gen(1.0))
        || (sd_minus0.abs().max(sd_minush.abs()) <= tol && check_gen(-1.0))
    {
        return Err(GeomError(
            "undecidable almost tangent plane along cone slant generatrix within tolerance".into(),
        ));
    }

    let disc_a = m * m * k * k - c * c;
    let r_scale = cone.r0.max(cone.r1).max(cone.h).max(1.0);
    let sharp_pt_w = || -> V3 {
        if cone.r0 <= cone.r1 {
            cone.pose.apply([0.0, 0.0, 0.0])
        } else {
            cone.pose.apply([0.0, 0.0, cone.h])
        }
    };

    // Apex-plane regime: |d_apex| negligible.
    if d_apex.abs() <= 1e-12 * r_scale {
        if disc_a < -1e-10 {
            let touches_sharp = (cone.r0 <= tol_loc && d_loc.abs() <= tol_loc)
                || (cone.r1 <= tol_loc && (d_loc - c * cone.h).abs() <= tol_loc);
            return if touches_sharp && allow_graze(sharp_pt_w()) {
                Err(GeomError("undecidable grazing tangency at sharp cone apex within tolerance".into()))
            } else {
                Ok(SsiResult::Disjoint)
            };
        }
        if disc_a.abs() <= 1e-10 * (1.0 + k * k) {
            if check_gen(if c >= 0.0 { -1.0 } else { 1.0 }) {
                return Err(GeomError(
                    "undecidable almost tangent plane along cone generatrix within tolerance".into(),
                ));
            }
            return Ok(SsiResult::Disjoint);
        }
        // Two apex-through generatrix lines across z in [0, h].
        let zeta0 = cone.r0 / k;
        let zeta1 = cone.r1 / k;
        let y_coef = disc_a.sqrt() / m;
        let mut lines = Vec::with_capacity(2);
        for sg in [-1.0_f64, 1.0_f64] {
            let p0_loc = add3(mul3(e_x, -(c / m) * zeta0), mul3(e_y, sg * y_coef * zeta0.abs()));
            let p1_loc = add3(
                add3(mul3(e_x, -(c / m) * zeta1), mul3(e_y, sg * y_coef * zeta1.abs())),
                mul3(e_z, cone.h),
            );
            let p0_w = cone.pose.apply(p0_loc);
            let p1_w = cone.pose.apply(p1_loc);
            let delta = sub3(p1_w, p0_w);
            let len = norm3(delta);
            if len > 1e-15 {
                lines.push(CreaseGeom::Analytic {
                    curve: Arc::new(Line3 { p0: p0_w, dir: mul3(delta, 1.0 / len) }),
                    t0: 0.0,
                    t1: len,
                });
            }
        }
        return Ok(if lines.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(lines) });
    }

    // Sharp apex near-tip grazing when non-zero d_apex falls inside tol at a sharp apex.
    if d_apex.abs() <= tol_loc && (cone.r0 <= tol_loc || cone.r1 <= tol_loc) && allow_graze(sharp_pt_w()) {
        return Err(GeomError(
            "undecidable grazing tangency near sharp cone apex within tolerance".into(),
        ));
    }

    // Parabola regime: |disc_a| <= 1e-10 * (1 + k^2)
    if disc_a.abs() <= 1e-10 * (1.0 + k * k) {
        if k * c * d_apex <= 0.0 {
            return Ok(SsiResult::Disjoint);
        }
        let zeta_v = d_apex / (2.0 * c);
        let z_v = z_apex + zeta_v;
        let x_v = d_apex / (2.0 * m);
        let s_dir = (c * d_apex).signum(); // equals k.signum()
        let focal_loc = (c * d_apex).abs() / (2.0 * m);
        let u_loc = add3(mul3(e_x, -c * s_dir), mul3(e_z, m * s_dir));
        let v_loc = e_y;
        let vertex_loc = add3(mul3(e_x, x_v), mul3(e_z, z_v));

        let vertex_w = cone.pose.apply(vertex_loc);
        let u_w = unit3(cone.pose.apply_dir(u_loc));
        let v_w = unit3(cone.pose.apply_dir(v_loc));
        let curve = Arc::new(Parabola3 { vertex: vertex_w, u: u_w, v: v_w, focal: s * focal_loc });

        let dz_coef = focal_loc * m * s_dir;
        if ((z_v - 0.0).abs() <= tol_loc || (z_v - cone.h).abs() <= tol_loc)
            && in_bounds_pad(bounds, vertex_w, tol)
            && allow_graze(vertex_w)
        {
            return Err(GeomError(
                "undecidable grazing tangency between parabolic cut and cone end rim within tolerance".into(),
            ));
        }
        if (s_dir > 0.0 && z_v > cone.h + tol_loc) || (s_dir < 0.0 && z_v < -tol_loc) {
            return Ok(SsiResult::Disjoint);
        }
        let mut out = Vec::new();
        if s_dir > 0.0 {
            let t_max = ((cone.h - z_v) / dz_coef).max(0.0).sqrt();
            if z_v >= 0.0 {
                if t_max > 1e-15 {
                    out.push(CreaseGeom::Analytic { curve, t0: -t_max, t1: t_max });
                }
            } else {
                let t_min = ((0.0 - z_v) / dz_coef).max(0.0).sqrt();
                if t_max > t_min + 1e-15 {
                    out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: -t_max, t1: -t_min });
                    out.push(CreaseGeom::Analytic { curve, t0: t_min, t1: t_max });
                }
            }
        } else {
            let t_max = ((0.0 - z_v) / dz_coef).max(0.0).sqrt();
            if z_v <= cone.h {
                if t_max > 1e-15 {
                    out.push(CreaseGeom::Analytic { curve, t0: -t_max, t1: t_max });
                }
            } else {
                let t_min = ((cone.h - z_v) / dz_coef).max(0.0).sqrt();
                if t_max > t_min + 1e-15 {
                    out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: -t_max, t1: -t_min });
                    out.push(CreaseGeom::Analytic { curve, t0: t_min, t1: t_max });
                }
            }
        }
        return Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) });
    }

    // Ellipse regime: disc_a < 0
    if disc_a < 0.0 {
        if k * c * d_apex <= 0.0 {
            return Ok(SsiResult::Disjoint);
        }
        let p_ell = -disc_a;
        let zeta_c = c * d_apex / p_ell;
        let zeta_h = (k * m * d_apex).abs() / p_ell;
        let x_c = -m * k * k * d_apex / p_ell;
        let z_mid = z_apex + zeta_c;
        let z_min = z_mid - zeta_h;
        let z_max = z_mid + zeta_h;

        if z_max < -tol_loc || z_min > cone.h + tol_loc {
            return Ok(SsiResult::Disjoint);
        }
        let cone_ext_w = |z_ext: f64| -> V3 {
            cone.pose.apply(add3(mul3(e_x, (d_loc - c * z_ext) / m), mul3(e_z, z_ext)))
        };
        let ell_graze_min = ((z_min - 0.0).abs() <= tol_loc || (z_min - cone.h).abs() <= tol_loc)
            && in_bounds_pad(bounds, cone_ext_w(z_min), tol)
            && allow_graze(cone_ext_w(z_min));
        let ell_graze_max = ((z_max - 0.0).abs() <= tol_loc || (z_max - cone.h).abs() <= tol_loc)
            && in_bounds_pad(bounds, cone_ext_w(z_max), tol)
            && allow_graze(cone_ext_w(z_max));
        if ell_graze_min || ell_graze_max {
            return Err(GeomError(
                "undecidable grazing tangency between elliptic cut and cone end rim within tolerance".into(),
            ));
        }

        let u_loc = add3(mul3(e_x, -c), mul3(e_z, m));
        let v_loc = e_y;
        let c_loc = add3(mul3(e_x, x_c), mul3(e_z, z_mid));
        let a_w = s * (k * d_apex).abs() / p_ell;
        let b_w = s * (k * d_apex).abs() / p_ell.sqrt();
        let center_w = cone.pose.apply(c_loc);
        let u_w = unit3(cone.pose.apply_dir(u_loc));
        let v_w = unit3(cone.pose.apply_dir(v_loc));
        let is_circle = (a_w - b_w).abs() <= 1e-12 * a_w.max(b_w);

        let intervals = clip_cosine_intervals(-z_mid / zeta_h, (cone.h - z_mid) / zeta_h);
        if intervals.is_empty() {
            return Ok(SsiResult::Disjoint);
        }
        let out = intervals
            .into_iter()
            .map(|(t0, t1)| {
                let (a0, a1) = if (t1 - t0) >= TAU - 1e-12 {
                    (0.0, TAU)
                } else {
                    let s0 = t0.rem_euclid(TAU);
                    (s0, s0 + (t1 - t0))
                };
                build_ellipse_or_circle_crease(center_w, u_w, v_w, a_w, b_w, is_circle, a0, a1)
            })
            .collect();
        return Ok(SsiResult::Curves(out));
    }

    // Hyperbola regime: disc_a > 0
    let zeta_c = -c * d_apex / disc_a;
    let zeta_h = (k * m * d_apex).abs() / disc_a;
    let x_c = m * k * k * d_apex / disc_a;
    let z_mid = z_apex + zeta_c;

    let u_loc = add3(mul3(e_x, -c), mul3(e_z, m));
    let v_loc = e_y;
    let c_loc = add3(mul3(e_x, x_c), mul3(e_z, z_mid));
    let a_w = s * (k * d_apex).abs() / disc_a;
    let b_w = s * (k * d_apex).abs() / disc_a.sqrt();
    let center_w = cone.pose.apply(c_loc);
    let u_w = unit3(cone.pose.apply_dir(u_loc));
    let v_w = unit3(cone.pose.apply_dir(v_loc));

    let mut out = Vec::new();
    for branch in [1.0_f64, -1.0_f64] {
        let z_amp = branch * zeta_h;
        let z_vertex = z_mid + z_amp;
        if (branch > 0.0 && z_vertex > cone.h + tol_loc) || (branch < 0.0 && z_vertex < -tol_loc) {
            continue;
        }
        let hyp_ext_w = cone.pose.apply(add3(mul3(e_x, (d_loc - c * z_vertex) / m), mul3(e_z, z_vertex)));
        if ((z_vertex - 0.0).abs() <= tol_loc || (z_vertex - cone.h).abs() <= tol_loc)
            && in_bounds_pad(bounds, hyp_ext_w, tol)
            && allow_graze(hyp_ext_w)
        {
            return Err(GeomError(
                "undecidable grazing tangency between hyperbolic cut and cone end rim within tolerance".into(),
            ));
        }
        let curve = Arc::new(Hyperbola3 { center: center_w, u: u_w, v: v_w, a: a_w, b: b_w, branch });
        if z_amp > 0.0 {
            let ch_lo = ((0.0 - z_mid) / z_amp).max(1.0);
            let ch_hi = ((cone.h - z_mid) / z_amp).max(1.0);
            if ch_hi <= 1.0 + 1e-15 {
                continue;
            }
            let t_min = ch_lo.acosh();
            let t_max = ch_hi.acosh();
            if t_min <= 1e-15 {
                out.push(CreaseGeom::Analytic { curve, t0: -t_max, t1: t_max });
            } else if t_max > t_min + 1e-15 {
                out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: -t_max, t1: -t_min });
                out.push(CreaseGeom::Analytic { curve, t0: t_min, t1: t_max });
            }
        } else {
            let ch_lo = ((cone.h - z_mid) / z_amp).max(1.0);
            let ch_hi = ((0.0 - z_mid) / z_amp).max(1.0);
            if ch_hi <= 1.0 + 1e-15 {
                continue;
            }
            let t_min = ch_lo.acosh();
            let t_max = ch_hi.acosh();
            if t_min <= 1e-15 {
                out.push(CreaseGeom::Analytic { curve, t0: -t_max, t1: t_max });
            } else if t_max > t_min + 1e-15 {
                out.push(CreaseGeom::Analytic { curve: curve.clone(), t0: -t_max, t1: -t_min });
                out.push(CreaseGeom::Analytic { curve, t0: t_min, t1: t_max });
            }
        }
    }
    Ok(if out.is_empty() { SsiResult::Disjoint } else { SsiResult::Curves(out) })
}

// ---- 5. Sphere x Sphere -----------------------------------------------------------------------------------

fn intersect_sphere_sphere(s1: &Sphere3, s2: &Sphere3, tol: f64) -> GeomResult<SsiResult> {
    let delta = sub3(s2.center, s1.center);
    let d = norm3(delta);
    let sum_r = s1.r + s2.r;
    let diff_r = (s1.r - s2.r).abs();

    if d <= tol && diff_r <= tol {
        return Ok(SsiResult::Coincident);
    }
    if (d - sum_r).abs() <= tol || (d - diff_r).abs() <= tol {
        return Err(GeomError(format!(
            "undecidable grazing tangency between spheres (d={d:.6e}, sum={sum_r:.6e}, diff={diff_r:.6e}, tolerance={tol:.3e})"
        )));
    }
    if d > sum_r + tol || d < diff_r - tol {
        return Ok(SsiResult::Disjoint);
    }

    let axis = mul3(delta, 1.0 / d);
    let x = 0.5 * (d + (s1.r - s2.r) * (s1.r + s2.r) / d);
    let center = add3(s1.center, mul3(axis, x));
    let r = ((s1.r - x) * (s1.r + x)).max(0.0).sqrt();
    let (u, v) = ortho_basis(axis);
    Ok(SsiResult::Curves(vec![CreaseGeom::Analytic {
        curve: Arc::new(Circle3 { center, u, v, r }),
        t0: 0.0,
        t1: TAU,
    }]))
}

// ---- 6. Coaxial {Cylinder3, Cone3, Torus3, Revolve3} Pairs -----------------------------------------------

#[derive(Clone, Copy, Debug)]
enum GenPrim {
    Seg(V2, V2),
    Circle { rc: f64, zc: f64, r: f64 },
}

fn axisymmetric_frame(any: &dyn std::any::Any) -> Option<(V3, V3)> {
    if let Some(c) = any.downcast_ref::<Cylinder3>() {
        if c.is_circular() && c.pose.scale > 0.0 {
            return Some((c.pose.origin, unit3(c.pose.axes[2])));
        }
        return None;
    }
    if let Some(k) = any.downcast_ref::<Cone3>() {
        return (k.pose.scale > 0.0).then(|| (k.pose.origin, unit3(k.pose.axes[2])));
    }
    if let Some(t) = any.downcast_ref::<Torus3>() {
        return (t.pose.scale > 0.0).then(|| (t.pose.origin, unit3(t.pose.axes[2])));
    }
    if let Some(r) = any.downcast_ref::<Revolve3>() {
        return (r.pose.scale > 0.0).then(|| (r.pose.origin, unit3(r.pose.axes[2])));
    }
    None
}

fn extract_generators(
    any: &dyn std::any::Any,
    shared_orig: V3,
    shared_axis: V3,
    bounds: Aabb,
    tol: f64,
) -> Vec<GenPrim> {
    let z_map = |pose: &Pose3, z_loc: f64| -> f64 {
        let dir = unit3(pose.axes[2]);
        let sgn = if dot3(dir, shared_axis) >= 0.0 { 1.0 } else { -1.0 };
        dot3(sub3(pose.origin, shared_orig), shared_axis) + sgn * pose.scale * z_loc
    };

    if let Some(c) = any.downcast_ref::<Cylinder3>() {
        let (zlo, zhi) = if c.z0 <= c.z1 { (c.z0, c.z1) } else { (c.z1, c.z0) };
        let (za_loc, zb_loc) = resolve_finite_z_interval(&c.pose, zlo, zhi, bounds, tol);
        let za = z_map(&c.pose, za_loc);
        let zb = z_map(&c.pose, zb_loc);
        let r = c.pose.scale * 0.5 * (c.rx + c.ry);
        return vec![GenPrim::Seg([r, za.min(zb)], [r, za.max(zb)])];
    }
    if let Some(k) = any.downcast_ref::<Cone3>() {
        let p0 = [k.pose.scale * k.r0, z_map(&k.pose, 0.0)];
        let p1 = [k.pose.scale * k.r1, z_map(&k.pose, k.h)];
        return vec![GenPrim::Seg(p0, p1)];
    }
    if let Some(t) = any.downcast_ref::<Torus3>() {
        return vec![GenPrim::Circle {
            rc: t.pose.scale * t.major,
            zc: z_map(&t.pose, 0.0),
            r: t.pose.scale * t.minor,
        }];
    }
    if let Some(rev) = any.downcast_ref::<Revolve3>() {
        let n = rev.pts.len();
        if n < 2 {
            return Vec::new();
        }
        let count = if n == 2 { 1 } else { n };
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            let a = rev.pts[i];
            let b = rev.pts[(i + 1) % n];
            if a[0] <= 0.0 && b[0] <= 0.0 {
                continue;
            }
            if dist2(a, b) <= 0.0 {
                continue;
            }
            out.push(GenPrim::Seg(
                [rev.pose.scale * a[0], z_map(&rev.pose, a[1])],
                [rev.pose.scale * b[0], z_map(&rev.pose, b[1])],
            ));
        }
        return out;
    }
    Vec::new()
}

fn intersect_coaxial_pair(
    (any_a, orig_a, dir_a): (&dyn std::any::Any, V3, V3),
    (any_b, orig_b, dir_b): (&dyn std::any::Any, V3, V3),
    bounds: Aabb,
    tol: f64,
) -> GeomResult<Option<SsiResult>> {
    if norm3(cross3(dir_a, dir_b)) > 1e-11 {
        return Ok(None);
    }
    let delta_o = sub3(orig_b, orig_a);
    let perp = sub3(delta_o, mul3(dir_a, dot3(delta_o, dir_a)));
    if norm3(perp) > tol {
        return Ok(None);
    }

    let gens_a = extract_generators(any_a, orig_a, dir_a, bounds, tol);
    let gens_b = extract_generators(any_b, orig_a, dir_a, bounds, tol);
    if gens_a.is_empty() || gens_b.is_empty() {
        return Ok(Some(SsiResult::Disjoint));
    }

    let mut crossings: Vec<V2> = Vec::new();
    let mut has_coincident = false;

    for &ga in &gens_a {
        for &gb in &gens_b {
            match (ga, gb) {
                (GenPrim::Seg(a0, a1), GenPrim::Seg(b0, b1)) => {
                    intersect_gen_seg_seg(a0, a1, b0, b1, tol, &mut crossings, &mut has_coincident)?;
                }
                (GenPrim::Seg(a0, a1), GenPrim::Circle { rc, zc, r })
                | (GenPrim::Circle { rc, zc, r }, GenPrim::Seg(a0, a1)) => {
                    intersect_gen_seg_circle(a0, a1, [rc, zc], r, tol, &mut crossings)?;
                }
                (
                    GenPrim::Circle { rc: rc1, zc: zc1, r: r1 },
                    GenPrim::Circle { rc: rc2, zc: zc2, r: r2 },
                ) => {
                    intersect_gen_circle_circle([rc1, zc1], r1, [rc2, zc2], r2, tol, &mut crossings, &mut has_coincident)?;
                }
            }
        }
    }

    // Deduplicate crossing (r, z) points within tol, and keep strictly r > tol.
    crossings.sort_by(|x, y| x[1].total_cmp(&y[1]).then_with(|| x[0].total_cmp(&y[0])));
    let mut unique: Vec<V2> = Vec::with_capacity(crossings.len());
    for pt in crossings {
        if pt[0] <= tol {
            continue;
        }
        if unique.iter().all(|&q| dist2(pt, q) > tol) {
            unique.push(pt);
        }
    }

    if unique.is_empty() {
        return Ok(Some(if has_coincident { SsiResult::Coincident } else { SsiResult::Disjoint }));
    }

    if has_coincident && gens_a.len() == 1 && gens_b.len() == 1 {
        return Ok(Some(SsiResult::Coincident));
    }

    let (u, v) = ortho_basis(dir_a);
    let curves = unique
        .into_iter()
        .map(|[r_hit, z_hit]| CreaseGeom::Analytic {
            curve: Arc::new(Circle3 { center: add3(orig_a, mul3(dir_a, z_hit)), u, v, r: r_hit }),
            t0: 0.0,
            t1: TAU,
        })
        .collect();
    Ok(Some(SsiResult::Curves(curves)))
}

fn intersect_gen_seg_seg(
    a0: V2,
    a1: V2,
    b0: V2,
    b1: V2,
    tol: f64,
    out: &mut Vec<V2>,
    has_coincident: &mut bool,
) -> GeomResult<()> {
    let da = sub2(a1, a0);
    let db = sub2(b1, b0);
    let la = norm2(da);
    let lb = norm2(db);
    if la <= 0.0 || lb <= 0.0 {
        return Ok(());
    }
    let det = cross2(da, db);
    let sin_ang = det.abs() / (la * lb);
    let mach = 1e-11 * la.max(lb).max(1.0);

    if sin_ang <= 1e-10 {
        let ua = [da[0] / la, da[1] / la];
        let d_perp = cross2(ua, sub2(b0, a0)).abs();
        let tb0 = dot2(sub2(b0, a0), ua);
        let tb1 = dot2(sub2(b1, a0), ua);
        let ov_lo = 0.0_f64.max(tb0.min(tb1));
        let ov_hi = la.min(tb0.max(tb1));
        let ov_len = ov_hi - ov_lo;
        if d_perp <= tol && ov_len > tol {
            if d_perp <= mach {
                *has_coincident = true;
            } else {
                return Err(GeomError(format!(
                    "undecidable grazing coaxial collinear meridian within tolerance (gap = {d_perp:.3e} <= {tol:.3e})"
                )));
            }
        }
        return Ok(());
    }

    let d0 = sub2(b0, a0);
    let s = cross2(d0, db) / det;
    let u = cross2(d0, da) / det;
    let ds_out = if s < 0.0 { -s * la } else if s > 1.0 { (s - 1.0) * la } else { 0.0 };
    let du_out = if u < 0.0 { -u * lb } else if u > 1.0 { (u - 1.0) * lb } else { 0.0 };

    if ds_out > tol || du_out > tol {
        return Ok(());
    }
    // Near-miss tip grazing: projected intersection lies just outside a segment end within (mach, tol].
    if (ds_out > mach && ds_out <= tol) || (du_out > mach && du_out <= tol) {
        return Err(GeomError(
            "undecidable grazing coaxial segment endpoint within tolerance".into(),
        ));
    }
    out.push(add2(a0, mul2(da, s.clamp(0.0, 1.0))));
    Ok(())
}

fn intersect_gen_seg_circle(
    a0: V2,
    a1: V2,
    c: V2,
    r: f64,
    tol: f64,
    out: &mut Vec<V2>,
) -> GeomResult<()> {
    let da = sub2(a1, a0);
    let la = norm2(da);
    if la <= 0.0 || r <= 0.0 {
        return Ok(());
    }
    let ua = [da[0] / la, da[1] / la];
    let t_closest = dot2(sub2(c, a0), ua);
    let q_closest = add2(a0, mul2(ua, t_closest));
    let d_perp = dist2(c, q_closest);
    let mach = 1e-11 * la.max(r).max(1.0);

    if (d_perp - r).abs() <= tol && t_closest >= -tol && t_closest <= la + tol {
        return Err(GeomError(
            "undecidable grazing tangency between coaxial generator and torus within tolerance".into(),
        ));
    }
    if d_perp > r + tol {
        return Ok(());
    }

    let h = ((r - d_perp) * (r + d_perp)).max(0.0).sqrt();
    for t in [t_closest - h, t_closest + h] {
        let out_dist = if t < 0.0 { -t } else if t > la { t - la } else { 0.0 };
        if out_dist > tol {
            continue;
        }
        if out_dist > mach && out_dist <= tol {
            return Err(GeomError(
                "undecidable grazing coaxial endpoint against torus within tolerance".into(),
            ));
        }
        out.push(add2(a0, mul2(ua, t.clamp(0.0, la))));
    }
    Ok(())
}

fn intersect_gen_circle_circle(
    c1: V2,
    r1: f64,
    c2: V2,
    r2: f64,
    tol: f64,
    out: &mut Vec<V2>,
    has_coincident: &mut bool,
) -> GeomResult<()> {
    let d = dist2(c1, c2);
    let sum_r = r1 + r2;
    let diff_r = (r1 - r2).abs();
    let mach = 1e-11 * r1.max(r2).max(1.0);

    if d <= tol && diff_r <= tol {
        if d <= mach && diff_r <= mach {
            *has_coincident = true;
            return Ok(());
        }
        return Err(GeomError(
            "undecidable nearly coincident coaxial tori within tolerance".into(),
        ));
    }
    if (d - sum_r).abs() <= tol || (d - diff_r).abs() <= tol {
        return Err(GeomError(
            "undecidable grazing tangency between coaxial tori within tolerance".into(),
        ));
    }
    if d > sum_r + tol || d < diff_r - tol {
        return Ok(());
    }
    let ux = (c2[0] - c1[0]) / d;
    let uy = (c2[1] - c1[1]) / d;
    let x = 0.5 * (d + (r1 - r2) * (r1 + r2) / d);
    let h = ((r1 - x) * (r1 + x)).max(0.0).sqrt();
    out.push([c1[0] + x * ux - h * uy, c1[1] + x * uy + h * ux]);
    out.push([c1[0] + x * ux + h * uy, c1[1] + x * uy - h * ux]);
    Ok(())
}

// ---- Shared Geometry Helpers ------------------------------------------------------------------------------

pub(crate) fn ortho_basis(n: V3) -> (V3, V3) {
    let nu = unit3(n);
    let ref_v = if nu[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit3(cross3(nu, ref_v));
    let v = cross3(nu, u);
    (u, v)
}

fn conjugate_ellipse_to_world(pose: &Pose3, a_loc: V3, b_loc: V3) -> (V3, V3, f64, f64, f64) {
    let m2 = dot3(a_loc, a_loc) - dot3(b_loc, b_loc);
    let n2 = 2.0 * dot3(a_loc, b_loc);
    let mut t_shift = 0.5 * n2.atan2(m2);
    let (st, ct) = t_shift.sin_cos();
    let mut a_p = add3(mul3(a_loc, ct), mul3(b_loc, st));
    let mut b_p = add3(mul3(a_loc, -st), mul3(b_loc, ct));
    let mut len_a = norm3(a_p);
    let mut len_b = norm3(b_p);
    if len_a < len_b {
        std::mem::swap(&mut len_a, &mut len_b);
        let old_a = a_p;
        a_p = b_p;
        b_p = mul3(old_a, -1.0);
        t_shift += FRAC_PI_2;
    }
    let u_w = unit3(pose.apply_dir(a_p));
    let v_w = unit3(pose.apply_dir(b_p));
    (u_w, v_w, pose.scale * len_a, pose.scale * len_b, t_shift)
}

#[allow(clippy::too_many_arguments)]
fn build_ellipse_or_circle_crease(
    center: V3,
    u: V3,
    v: V3,
    a: f64,
    b: f64,
    is_circle: bool,
    t0: f64,
    t1: f64,
) -> CreaseGeom {
    if is_circle {
        CreaseGeom::Analytic {
            curve: Arc::new(Circle3 { center, u, v, r: 0.5 * (a + b) }),
            t0,
            t1,
        }
    } else {
        CreaseGeom::Analytic {
            curve: Arc::new(Ellipse3 { center, u, v, a, b }),
            t0,
            t1,
        }
    }
}

/// Solves `{ psi in [-PI, PI] : c_lo <= cos(psi) <= c_hi }`, returning ordered `(psi0, psi1)` intervals.
pub(crate) fn clip_cosine_intervals(c_lo: f64, c_hi: f64) -> Vec<(f64, f64)> {
    if c_lo > 1.0 || c_hi < -1.0 || c_lo > c_hi {
        return Vec::new();
    }
    if c_lo <= -1.0 && c_hi >= 1.0 {
        return vec![(0.0, TAU)];
    }
    let alpha_hi = if c_hi >= 1.0 { 0.0 } else { c_hi.clamp(-1.0, 1.0).acos() };
    let alpha_lo = if c_lo <= -1.0 { PI } else { c_lo.clamp(-1.0, 1.0).acos() };
    if alpha_lo <= alpha_hi + 1e-15 {
        return Vec::new();
    }
    if alpha_hi == 0.0 {
        vec![(-alpha_lo, alpha_lo)]
    } else if alpha_lo >= PI - 1e-15 {
        vec![(alpha_hi, TAU - alpha_hi)]
    } else {
        vec![(alpha_hi, alpha_lo), (TAU - alpha_lo, TAU - alpha_hi)]
    }
}

pub(crate) fn resolve_finite_z_interval(pose: &Pose3, zlo: f64, zhi: f64, bounds: Aabb, tol: f64) -> (f64, f64) {
    if zlo.is_finite() && zhi.is_finite() {
        return (zlo, zhi);
    }
    let pad = 0.5 * bounds.diagonal().max(tol.max(1e-12));
    let b = bounds.pad(pad);
    let mut b_lo = f64::INFINITY;
    let mut b_hi = f64::NEG_INFINITY;
    for ix in [b.lo[0], b.hi[0]] {
        for iy in [b.lo[1], b.hi[1]] {
            for iz in [b.lo[2], b.hi[2]] {
                let z = pose.inv_apply([ix, iy, iz])[2];
                b_lo = b_lo.min(z);
                b_hi = b_hi.max(z);
            }
        }
    }
    let a = if zlo.is_finite() { zlo } else { b_lo };
    let b = if zhi.is_finite() { zhi } else { b_hi };
    (a.min(b), a.max(b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::GeomErrorKind;

    fn rotated_pose(origin: V3, axis: V3, angle: f64, scale: f64) -> Pose3 {
        let rot = Aff3::rotation(unit3(axis), angle, [0.0; 3]);
        Pose3 {
            origin,
            axes: [rot.apply_dir([1.0, 0.0, 0.0]), rot.apply_dir([0.0, 1.0, 0.0]), rot.apply_dir([0.0, 0.0, 1.0])],
            scale,
        }
    }

    fn verify_curves_on_both_surfaces(
        sa: &dyn Surface3,
        sb: &dyn Surface3,
        curves: &[CreaseGeom],
        tol: f64,
    ) {
        assert!(!curves.is_empty());
        for c in curves {
            for k in 0..=8 {
                let p = c.eval((k as f64) / 8.0);
                assert!(
                    sa.signed_distance(p).abs() <= tol,
                    "{} residual {} > {}",
                    sa.kind_name(),
                    sa.signed_distance(p).abs(),
                    tol
                );
                assert!(
                    sb.signed_distance(p).abs() <= tol,
                    "{} residual {} > {}",
                    sb.kind_name(),
                    sb.signed_distance(p).abs(),
                    tol
                );
            }
        }
    }

    #[test]
    fn plane_plane_coincident_thin_film_disjoint_and_line() {
        let bounds = Aabb::new([-5.0; 3], [5.0; 3]);
        let p1: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]));
        let p_coinc: Arc<dyn Surface3> = Arc::new(Plane3::new([1.0, 2.0, 0.5e-10], [0.0, 0.0, -1.0]));
        assert!(matches!(
            intersect_surface_pair(&p1, &p_coinc, bounds, 1e-9).unwrap().unwrap(),
            SsiResult::Coincident
        ));

        // 1 nm thin film at tol = 1e-11 (100*tol) must be cleanly Disjoint, NEVER false-rejected!
        let p_film: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 1e-9], [0.0, 0.0, 1.0]));
        assert!(matches!(
            intersect_surface_pair(&p1, &p_film, bounds, 1e-11).unwrap().unwrap(),
            SsiResult::Disjoint
        ));

        let p_tilted: Arc<dyn Surface3> = Arc::new(Plane3::new([1.0, 0.0, 0.0], unit3([1.0, 0.0, 1.0])));
        let SsiResult::Curves(cs) = intersect_surface_pair(&p1, &p_tilted, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected transverse line");
        };
        assert_eq!(cs.len(), 1);
        verify_curves_on_both_surfaces(p1.as_ref(), p_tilted.as_ref(), &cs, 1e-13);

        // Transverse line outside padded bounds -> Disjoint
        let small = Aabb::new([10.0, 10.0, 10.0], [11.0, 11.0, 11.0]);
        assert!(matches!(
            intersect_surface_pair(&p1, &p_tilted, small, 1e-9).unwrap().unwrap(),
            SsiResult::Disjoint
        ));
    }

    #[test]
    fn plane_sphere_and_sphere_sphere_transverse_and_graze() {
        let bounds = Aabb::new([-5.0; 3], [5.0; 3]);
        let pl: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 1.2], [0.0, 0.0, 1.0]));
        let sp: Arc<dyn Surface3> = Arc::new(Sphere3::new([0.0, 0.0, 0.0], 2.0, false));
        let SsiResult::Curves(cs) = intersect_surface_pair(&pl, &sp, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected circle");
        };
        assert_eq!(cs.len(), 1);
        verify_curves_on_both_surfaces(pl.as_ref(), sp.as_ref(), &cs, 1e-13);
        let CreaseGeom::Analytic { curve, .. } = &cs[0] else { panic!() };
        assert_eq!(curve.kind_name(), "circle");
        assert!((curve.as_any().downcast_ref::<Circle3>().unwrap().r - 1.6).abs() < 1e-13);

        // Grazing plane-sphere within tol -> ToleranceOrGraze
        let pl_graze: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 2.0 - 0.5e-9], [0.0, 0.0, 1.0]));
        let err = intersect_surface_pair(&pl_graze, &sp, bounds, 1e-9).unwrap_err();
        assert_eq!(err.kind(), GeomErrorKind::ToleranceOrGraze);

        // Sphere x Sphere: coincident, grazing, disjoint, transverse
        let sp2: Arc<dyn Surface3> = Arc::new(Sphere3::new([2.5, 0.0, 0.0], 1.5, false));
        let SsiResult::Curves(cs_ss) = intersect_surface_pair(&sp, &sp2, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected sphere-sphere circle");
        };
        verify_curves_on_both_surfaces(sp.as_ref(), sp2.as_ref(), &cs_ss, 1e-13);

        let sp_g: Arc<dyn Surface3> = Arc::new(Sphere3::new([3.5 + 0.5e-9, 0.0, 0.0], 1.5, false));
        assert_eq!(
            intersect_surface_pair(&sp, &sp_g, bounds, 1e-9).unwrap_err().kind(),
            GeomErrorKind::ToleranceOrGraze
        );
        let sp_same: Arc<dyn Surface3> = Arc::new(Sphere3::new([0.0; 3], 2.0, true));
        assert!(matches!(
            intersect_surface_pair(&sp, &sp_same, bounds, 1e-9).unwrap().unwrap(),
            SsiResult::Coincident
        ));
    }

    #[test]
    fn plane_cylinder_circular_elliptic_clipped_and_axial() {
        let bounds = Aabb::new([-10.0; 3], [10.0; 3]);
        let pose = rotated_pose([1.0, -0.5, 0.25], [0.3, 0.8, -0.2], 0.5, 1.5);
        let ell_cyl: Arc<dyn Surface3> = Arc::new(Cylinder3::elliptic(pose, 2.0, 1.0, -3.0, 3.0, false));

        // 1. Tilted closed ellipse inside [-3, 3]
        let pl_dir = unit3(pose.apply_dir([0.2, -0.3, 1.0]));
        let pl: Arc<dyn Surface3> = Arc::new(Plane3::new(pose.apply([0.0, 0.0, 0.2]), pl_dir));
        let SsiResult::Curves(cs) = intersect_surface_pair(&pl, &ell_cyl, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected ellipse");
        };
        assert_eq!(cs.len(), 1);
        verify_curves_on_both_surfaces(pl.as_ref(), ell_cyl.as_ref(), &cs, 1e-12);
        let seeds = seed_crease_points(&cs[0], 1e-3);
        assert!(seeds.len() >= 8);

        // 2. Tilted plane clipped across bottom end z = -3 -> 1 open arc
        let pl_clip: Arc<dyn Surface3> = Arc::new(Plane3::new(
            pose.apply([0.0, 0.0, -2.8]),
            unit3(pose.apply_dir([0.5, 0.0, 0.5])),
        ));
        let SsiResult::Curves(cs_clip) =
            intersect_surface_pair(&pl_clip, &ell_cyl, bounds, 1e-9).unwrap().unwrap()
        else {
            panic!("expected clipped ellipse arc");
        };
        assert_eq!(cs_clip.len(), 1);
        verify_curves_on_both_surfaces(pl_clip.as_ref(), ell_cyl.as_ref(), &cs_clip, 1e-12);

        // 3. Axial plane -> 2 Line3s
        let pl_ax: Arc<dyn Surface3> = Arc::new(Plane3::new(
            pose.apply([0.5, 0.0, 0.0]),
            unit3(pose.apply_dir([1.0, 0.4, 0.0])),
        ));
        let SsiResult::Curves(cs_ax) = intersect_surface_pair(&pl_ax, &ell_cyl, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected 2 axial lines");
        };
        assert_eq!(cs_ax.len(), 2);
        verify_curves_on_both_surfaces(pl_ax.as_ref(), ell_cyl.as_ref(), &cs_ax, 1e-12);

        // 4. Axial plane grazing elliptic cylinder -> ToleranceOrGraze
        let pl_ax_gr: Arc<dyn Surface3> = Arc::new(Plane3::new(
            pose.apply([2.0 - 0.3e-9, 0.0, 0.0]),
            unit3(pose.apply_dir([1.0, 0.0, 0.0])),
        ));
        assert_eq!(
            intersect_surface_pair(&pl_ax_gr, &ell_cyl, bounds, 1e-9).unwrap_err().kind(),
            GeomErrorKind::ToleranceOrGraze
        );

        // 5. Tilted plane grazing cylinder bottom rim -> ToleranceOrGraze
        // z_mid = -1.0, R_z = 2.0 -> z_min = -3.0 right on z0 = -3.0!
        let pl_rim_gr: Arc<dyn Surface3> = Arc::new(Plane3::new(
            pose.apply([0.0, 0.0, -1.0]),
            unit3(pose.apply_dir([1.0, 0.0, 1.0])),
        ));
        assert_eq!(
            intersect_surface_pair(&pl_rim_gr, &ell_cyl, bounds, 1e-9).unwrap_err().kind(),
            GeomErrorKind::ToleranceOrGraze
        );
    }

    #[test]
    fn plane_cone_all_conics_and_generatrix_graze() {
        let bounds = Aabb::new([-10.0; 3], [10.0; 3]);
        // Sharp cone at origin: r0 = 0, r1 = 2, h = 2 => k = 1 (45 deg half-angle), z in [0, 2]
        let pose = rotated_pose([0.5, -1.0, 0.2], [0.0, 1.0, 0.5], 0.6, 1.25);
        let cone: Arc<dyn Surface3> = Arc::new(Cone3::new(pose, 0.0, 2.0, 2.0, false));

        // 1. Circle (perpendicular to axis at z = 1.0)
        let p_circ: Arc<dyn Surface3> =
            Arc::new(Plane3::new(pose.apply([0.0, 0.0, 1.0]), unit3(pose.apply_dir([0.0, 0.0, 1.0]))));
        let SsiResult::Curves(c1) = intersect_surface_pair(&p_circ, &cone, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c1.len(), 1);
        verify_curves_on_both_surfaces(p_circ.as_ref(), cone.as_ref(), &c1, 1e-12);

        // 2. Ellipse (|c| > |k|*m => tilt < 45 deg, say n_loc = unit([0.3, 0, 1]))
        let p_ell: Arc<dyn Surface3> =
            Arc::new(Plane3::new(pose.apply([0.0, 0.0, 1.0]), unit3(pose.apply_dir([0.3, 0.0, 1.0]))));
        let SsiResult::Curves(c2) = intersect_surface_pair(&p_ell, &cone, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c2.len(), 1);
        let CreaseGeom::Analytic { curve, .. } = &c2[0] else { panic!() };
        assert_eq!(curve.kind_name(), "ellipse");
        verify_curves_on_both_surfaces(p_ell.as_ref(), cone.as_ref(), &c2, 1e-12);

        // 3. Parabola (|c| == |k|*m => n_loc = unit([1, 0, -1]), passing through [0, 0, 1])
        let p_par: Arc<dyn Surface3> =
            Arc::new(Plane3::new(pose.apply([0.0, 0.0, 1.0]), unit3(pose.apply_dir([1.0, 0.0, -1.0]))));
        let SsiResult::Curves(c3) = intersect_surface_pair(&p_par, &cone, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c3.len(), 1);
        let CreaseGeom::Analytic { curve, .. } = &c3[0] else { panic!() };
        assert_eq!(curve.kind_name(), "parabola");
        verify_curves_on_both_surfaces(p_par.as_ref(), cone.as_ref(), &c3, 1e-12);

        // 4. Hyperbola (|c| < |k|*m => vertical plane x = 0.5 in local frame)
        let p_hyp: Arc<dyn Surface3> =
            Arc::new(Plane3::new(pose.apply([0.5, 0.0, 1.0]), unit3(pose.apply_dir([1.0, 0.0, 0.0]))));
        let SsiResult::Curves(c4) = intersect_surface_pair(&p_hyp, &cone, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c4.len(), 1);
        let CreaseGeom::Analytic { curve, .. } = &c4[0] else { panic!() };
        assert_eq!(curve.kind_name(), "hyperbola");
        verify_curves_on_both_surfaces(p_hyp.as_ref(), cone.as_ref(), &c4, 1e-12);

        // 5. Apex-through Line3 pair (x = 0 vertical plane through apex)
        let p_lines: Arc<dyn Surface3> =
            Arc::new(Plane3::new(pose.apply([0.0, 0.0, 1.0]), unit3(pose.apply_dir([1.0, 0.0, 0.0]))));
        let SsiResult::Curves(c5) = intersect_surface_pair(&p_lines, &cone, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c5.len(), 2);
        verify_curves_on_both_surfaces(p_lines.as_ref(), cone.as_ref(), &c5, 1e-12);

        // 6. Plane tangent to slant generatrix x = z (passing through origin with normal [1, 0, -1]) -> ToleranceOrGraze
        let p_tan: Arc<dyn Surface3> =
            Arc::new(Plane3::new(pose.apply([0.0, 0.0, 0.0]), unit3(pose.apply_dir([1.0, 0.0, -1.0]))));
        assert_eq!(
            intersect_surface_pair(&p_tan, &cone, bounds, 1e-9).unwrap_err().kind(),
            GeomErrorKind::ToleranceOrGraze
        );
    }

    #[test]
    fn coaxial_pairs_lift_circles_and_refuse_grazing() {
        let bounds = Aabb::new([-10.0; 3], [10.0; 3]);
        let pose = rotated_pose([0.0, 1.0, -1.0], [1.0, 1.0, 0.0], 0.4, 1.0);
        let cyl: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(pose, 1.5, -2.0, 5.0, false));
        let cone: Arc<dyn Surface3> = Arc::new(Cone3::new(pose, 0.5, 2.5, 4.0, false));
        let tor: Arc<dyn Surface3> = Arc::new(Torus3::new(
            Pose3 { origin: pose.apply([0.0, 0.0, 2.0]), ..pose },
            1.5,
            0.5,
            false,
        ));
        let rev: Arc<dyn Surface3> = Arc::new(Revolve3::new(
            pose,
            vec![[0.0, 0.0], [2.5, 0.0], [2.5, 1.5], [1.0, 3.0], [0.0, 3.0]],
        ));

        // 1. Cylinder x Cone: r_cone(z) = 0.5 + 0.5*z == 1.5 at z = 2.0
        let SsiResult::Curves(c_ck) = intersect_surface_pair(&cyl, &cone, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c_ck.len(), 1);
        verify_curves_on_both_surfaces(cyl.as_ref(), cone.as_ref(), &c_ck, 1e-12);

        // 2. Cylinder(r=1.5) x Torus(major=1.5, minor=0.5, z_c=2.0): crosses top & bottom crowns at (1.5, 1.5) and (1.5, 2.5)
        let SsiResult::Curves(c_ct) = intersect_surface_pair(&cyl, &tor, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c_ct.len(), 2);
        verify_curves_on_both_surfaces(cyl.as_ref(), tor.as_ref(), &c_ct, 1e-12);

        // 3. Cylinder(r=1.5) x Revolve: crosses bottom disk (1.5, 0.0) and slanted shoulder at z=2.5 (1.5, 2.5)
        let SsiResult::Curves(c_cr) = intersect_surface_pair(&cyl, &rev, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c_cr.len(), 2);
        verify_curves_on_both_surfaces(cyl.as_ref(), rev.as_ref(), &c_cr, 1e-12);

        // 4. Coaxial tangent cylinder(r=2.0 + 0.3e-9) vs Torus(outer=2.0) -> ToleranceOrGraze
        let cyl_g: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(pose, 2.0 + 0.3e-9, -2.0, 5.0, false));
        assert_eq!(
            intersect_surface_pair(&cyl_g, &tor, bounds, 1e-9).unwrap_err().kind(),
            GeomErrorKind::ToleranceOrGraze
        );

        // 5. Coaxial collinear nearly coincident cylinders -> ToleranceOrGraze
        let cyl_near: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(pose, 1.5 + 0.5e-9, 0.0, 3.0, false));
        assert_eq!(
            intersect_surface_pair(&cyl, &cyl_near, bounds, 1e-9).unwrap_err().kind(),
            GeomErrorKind::ToleranceOrGraze
        );

        // 6. Parallel offset cylinder pair now resolves via DLLP (2 axial lines), while non-coaxial torus falls back to Tier-2
        let pose_off = Pose3 { origin: [0.5, 0.0, 0.0], ..pose };
        let cyl_off: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(pose_off, 1.0, -2.0, 5.0, false));
        let SsiResult::Curves(c_off) = intersect_surface_pair(&cyl, &cyl_off, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected DLLP lines for parallel offset cylinders");
        };
        verify_curves_on_both_surfaces(cyl.as_ref(), cyl_off.as_ref(), &c_off, 1e-12);
        let tor_off: Arc<dyn Surface3> = Arc::new(Torus3::new(pose_off, 1.5, 0.5, false));
        assert!(intersect_surface_pair(&cyl, &tor_off, bounds, 1e-9).unwrap().is_none());

        // 7. Torus x Torus coaxial crossing (opposite-shifted along shared axis)
        let tor2: Arc<dyn Surface3> = Arc::new(Torus3::new(
            Pose3 { origin: pose.apply([0.0, 0.0, 2.6]), ..pose },
            1.5,
            0.5,
            false,
        ));
        let SsiResult::Curves(c_tt) = intersect_surface_pair(&tor, &tor2, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c_tt.len(), 2);
        verify_curves_on_both_surfaces(tor.as_ref(), tor2.as_ref(), &c_tt, 1e-12);

        // 8. Cone x Cone coaxial crossing (opposite tapers, reversed Z axis)
        let pose_rev = Pose3 {
            origin: pose.apply([0.0, 0.0, 4.0]),
            axes: [pose.axes[0], mul3(pose.axes[1], -1.0), mul3(pose.axes[2], -1.0)],
            scale: 1.0,
        };
        let cone2: Arc<dyn Surface3> = Arc::new(Cone3::new(pose_rev, 0.5, 2.5, 4.0, false));
        let SsiResult::Curves(c_kk) = intersect_surface_pair(&cone, &cone2, bounds, 1e-9).unwrap().unwrap() else {
            panic!();
        };
        assert_eq!(c_kk.len(), 1);
        verify_curves_on_both_surfaces(cone.as_ref(), cone2.as_ref(), &c_kk, 1e-12);
    }

    #[test]
    fn symmetric_dispatch_and_unhandled_pair_returns_none() {
        let bounds = Aabb::new([-10.0; 3], [10.0; 3]);
        let pl: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]));
        let sp: Arc<dyn Surface3> = Arc::new(Sphere3::new([0.0; 3], 1.0, false));
        let cyl: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(Pose3::ID, 1.0, -2.0, 2.0, false));
        let cone: Arc<dyn Surface3> = Arc::new(Cone3::new(Pose3::ID, 2.0, 0.5, 2.0, false));

        assert!(matches!(intersect_surface_pair(&sp, &pl, bounds, 1e-9).unwrap(), Some(SsiResult::Curves(_))));
        assert!(matches!(intersect_surface_pair(&cyl, &pl, bounds, 1e-9).unwrap(), Some(SsiResult::Curves(_))));
        assert!(matches!(intersect_surface_pair(&cone, &pl, bounds, 1e-9).unwrap(), Some(SsiResult::Curves(_))));
        // Non-DLLP pair: EllipticCylinder x Sphere and Sphere x Torus -> None
        let ell_cyl: Arc<dyn Surface3> = Arc::new(Cylinder3::elliptic(Pose3::ID, 2.0, 1.0, -2.0, 2.0, false));
        let tor: Arc<dyn Surface3> = Arc::new(Torus3::new(Pose3::ID, 2.0, 0.5, false));
        assert!(intersect_surface_pair(&sp, &ell_cyl, bounds, 1e-9).unwrap().is_none());
        assert!(intersect_surface_pair(&sp, &tor, bounds, 1e-9).unwrap().is_none());

        // Cylinder clipped across BOTH z0 and z1 -> 2 symmetric open arcs
        let pl_two: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 0.0], unit3([2.0, 0.0, 0.5])));
        let SsiResult::Curves(c_two) = intersect_surface_pair(&pl_two, &cyl, bounds, 1e-9).unwrap().unwrap() else {
            panic!("expected 2 clipped arcs");
        };
        assert_eq!(c_two.len(), 2);
        verify_curves_on_both_surfaces(pl_two.as_ref(), cyl.as_ref(), &c_two, 1e-12);

        // Inverted cone frustum (r0=2 > r1=0.5) parabolic + hyperbolic cuts
        let cone_inv: Arc<dyn Surface3> = Arc::new(Cone3::new(Pose3::ID, 2.0, 0.5, 1.5, false));
        let p_inv_par: Arc<dyn Surface3> = Arc::new(Plane3::new([0.0, 0.0, 0.8], unit3([1.0, 0.0, 1.0])));
        let SsiResult::Curves(c_ip) =
            intersect_surface_pair(&p_inv_par, &cone_inv, bounds, 1e-9).unwrap().unwrap()
        else {
            panic!("expected parabola on inverted cone");
        };
        verify_curves_on_both_surfaces(p_inv_par.as_ref(), cone_inv.as_ref(), &c_ip, 1e-12);

        let p_inv_hyp: Arc<dyn Surface3> = Arc::new(Plane3::new([0.8, 0.0, 0.5], unit3([1.0, 0.0, 0.0])));
        let SsiResult::Curves(c_ih) =
            intersect_surface_pair(&p_inv_hyp, &cone_inv, bounds, 1e-9).unwrap().unwrap()
        else {
            panic!("expected hyperbola on inverted cone");
        };
        verify_curves_on_both_surfaces(p_inv_hyp.as_ref(), cone_inv.as_ref(), &c_ih, 1e-12);
    }
}
