// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Phase 3 Track 3B: Post-construction analytic boundary design velocities (`v_n` and `dp/dtheta`)
//! for shape sensitivity analysis and mesh morphing.
//!
//! B-rep construction stays strictly `f64`. Post-construction, this module propagates forward-mode
//! [`Dual`] sensitivities through `FeatureList::params`, primitive dimensions, `Transform`/`Pattern`
//! pose chains, `Extrude` taper angles, `Cut` half-spaces, and `Sheet` planes to evaluate exact
//! analytical normal velocities
//!
//! `v_n(p) = n(p) . (dx_surf(p; theta) / dtheta) = -(dF(p; theta) / dtheta) / ||grad_p F(p; theta)||`
//!
//! on every 3D face and solves the exact linear intersection system (`Rank 3`, `Rank 2`, `Rank 1`)
//! for crease/corner vertex velocities `dp/dtheta` at every vertex in `Complex::vertices`.

use crate::cad3::{
    analyze_chamfer_plan, analyze_fillet_plan, extract_shellable_base, integrate_region_boundary, shell_open_planes,
    ShellBaseShape,
};
use crate::complex::{Complex, FaceGeom, Prov};
use crate::eval::Evaluated;
use crate::expr::{Dual, Env, Expr};
use crate::math::*;
use crate::model::{Axis, ContourSeg, Feature, FeatureId, FeatureList, OffsetJoin, Op, PatternKind, SpineSeg, TStep};
use crate::prim::polygon_area;
use crate::scene::{axis_handedness, axis_perm, cap_role, stack_axis};
use crate::select::Selector;
use crate::surface3::{
    dual_cross3, dual_dot3, dual_norm3, dual_unit3, world_grad_from_inv_aff, DualExtrude3, DualExtrudeWall2d,
    DualPlane3, DualRevolvedCurve3, DualTransformedSurface3, Plane3, Surface3Dual,
};
use crate::sweep_loft::{
    build_dual_loft_patches, build_dual_sweep_patches, DualLoftSectionInput, DualProfileSeg2, DualSolidPatches,
    DualSpineSeg3,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

pub use crate::surface3::DualAff3;

/// 16-point Gauss-Legendre nodes and weights on `[-1, 1]` for curved-face normal-velocity integration.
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

/// Exact analytical surface velocity kernel for one parametric 2D/3D boundary carrier.
#[derive(Clone, Debug)]
pub enum SurfaceVelocity {
    /// Stationary surface (`v_n(p) == 0` everywhere).
    Zero,
    /// Moving/rotating plane `n(theta) . p - d(theta) = 0` with unit normal `n`.
    Plane { n: [Dual; 3], d: Dual },
    /// Moving/scaling/rotating circular or elliptic cylinder in local coordinates of `inv_pose`.
    Cylinder { inv_pose: DualAff3, rx: Dual, ry: Dual },
    /// Moving/scaling sphere in local coordinates of `inv_pose` centered at `c` with radius `r`.
    Sphere { inv_pose: DualAff3, c: [Dual; 3], r: Dual },
    /// Moving/scaling/rotating cone frustum in local coordinates of `inv_pose` (`z in [0, h]`, `r(0)=r0`, `r(h)=r1`).
    Cone { inv_pose: DualAff3, r0: Dual, r1: Dual, h: Dual },
    /// Moving/scaling/rotating torus in local coordinates of `inv_pose` (`major`, `minor`).
    Torus { inv_pose: DualAff3, major: Dual, minor: Dual },
    /// Cold general parametric/transformed [`Surface3Dual`] law (`Sweep3`, `Loft3`, `RevolvedCurve3`, curved extrusions).
    DualSurface(Arc<dyn Surface3Dual>),
}

impl PartialEq for SurfaceVelocity {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Zero, Self::Zero) => true,
            (Self::Plane { n: n1, d: d1 }, Self::Plane { n: n2, d: d2 }) => n1 == n2 && d1 == d2,
            (Self::Cylinder { inv_pose: p1, rx: x1, ry: y1 }, Self::Cylinder { inv_pose: p2, rx: x2, ry: y2 }) => {
                p1 == p2 && x1 == x2 && y1 == y2
            }
            (Self::Sphere { inv_pose: p1, c: c1, r: r1 }, Self::Sphere { inv_pose: p2, c: c2, r: r2 }) => {
                p1 == p2 && c1 == c2 && r1 == r2
            }
            (
                Self::Cone { inv_pose: p1, r0: a1, r1: b1, h: h1 },
                Self::Cone { inv_pose: p2, r0: a2, r1: b2, h: h2 },
            ) => p1 == p2 && a1 == a2 && b1 == b2 && h1 == h2,
            (
                Self::Torus { inv_pose: p1, major: ma1, minor: mi1 },
                Self::Torus { inv_pose: p2, major: ma2, minor: mi2 },
            ) => p1 == p2 && ma1 == ma2 && mi1 == mi2,
            (Self::DualSurface(a), Self::DualSurface(b)) => Arc::ptr_eq(a, b),
            _ => false,
        }
    }
}

impl SurfaceVelocity {
    /// Builds a world-frame `SurfaceVelocity::Plane` from a local point `q0`, local unit normal `n0`,
    /// and a `DualAff3` mapping local coordinates to world coordinates.
    pub fn plane_from_local(aff: &DualAff3, q0: [Dual; 3], n0: [Dual; 3]) -> Self {
        let p_w = aff.apply(q0);
        let n_w = aff.apply_normal(n0);
        let d_w = dual_dot3(n_w, p_w);
        Self::Plane { n: n_w, d: d_w }
    }

    /// Evaluates `(signed_dist, unit_normal, vn_along_unit_normal)` at fixed world point `p`.
    /// Returns `None` only if the surface gradient is degenerate at `p`.
    pub fn eval_raw(&self, p: V3) -> Option<(f64, V3, f64)> {
        let pd = [Dual::constant(p[0]), Dual::constant(p[1]), Dual::constant(p[2])];
        match self {
            Self::Zero => None,
            Self::DualSurface(s) => s.eval_raw_dual(p),
            Self::Plane { n, d } => {
                let nv = [n[0].val, n[1].val, n[2].val];
                let nl = norm3(nv);
                if nl <= 1e-30 {
                    return None;
                }
                let f = dual_dot3(*n, pd) - *d;
                let sd = f.val / nl;
                let vn = -f.deriv / nl;
                Some((sd, mul3(nv, 1.0 / nl), vn))
            }
            Self::Cylinder { inv_pose, rx, ry } => {
                let q = inv_pose.apply(pd);
                let u = q[0] / *rx;
                let v = q[1] / *ry;
                let f = u * u + v * v - Dual::constant(1.0);
                let g_loc = [2.0 * q[0].val / (rx.val * rx.val), 2.0 * q[1].val / (ry.val * ry.val), 0.0];
                let inv_p = inv_pose.primal_aff3();
                let g_w = world_grad_from_inv_aff(&inv_p, g_loc);
                let gl = norm3(g_w);
                if gl <= 1e-30 {
                    return None;
                }
                let sd = f.val / gl;
                let vn = -f.deriv / gl;
                Some((sd, mul3(g_w, 1.0 / gl), vn))
            }
            Self::Sphere { inv_pose, c, r } => {
                let q0 = inv_pose.apply(pd);
                let q = [q0[0] - c[0], q0[1] - c[1], q0[2] - c[2]];
                let f = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - *r * *r;
                let g_loc = [2.0 * q[0].val, 2.0 * q[1].val, 2.0 * q[2].val];
                let inv_p = inv_pose.primal_aff3();
                let g_w = world_grad_from_inv_aff(&inv_p, g_loc);
                let gl = norm3(g_w);
                if gl <= 1e-30 {
                    return None;
                }
                let sd = f.val / gl;
                let vn = -f.deriv / gl;
                Some((sd, mul3(g_w, 1.0 / gl), vn))
            }
            Self::Cone { inv_pose, r0, r1, h } => {
                let q = inv_pose.apply(pd);
                let rho = q[0].hypot(q[1]);
                let slope = (*r1 - *r0) / *h;
                let r_at_z = *r0 + slope * q[2];
                let f = rho - r_at_z;
                let inv_p = inv_pose.primal_aff3();
                if rho.val <= 1e-14 * r0.val.max(r1.val).max(1.0) {
                    return None;
                }
                let g_loc = [q[0].val / rho.val, q[1].val / rho.val, -slope.val];
                let g_w = world_grad_from_inv_aff(&inv_p, g_loc);
                let gl = norm3(g_w);
                if gl <= 1e-30 {
                    return None;
                }
                let sd = f.val / gl;
                let vn = -f.deriv / gl;
                Some((sd, mul3(g_w, 1.0 / gl), vn))
            }
            Self::Torus { inv_pose, major, minor } => {
                let q = inv_pose.apply(pd);
                let rho = q[0].hypot(q[1]);
                if rho.val <= 1e-14 * major.val.max(1.0) {
                    return None;
                }
                let dr = rho - *major;
                let f = dr * dr + q[2] * q[2] - *minor * *minor;
                let g_loc = [2.0 * dr.val * (q[0].val / rho.val), 2.0 * dr.val * (q[1].val / rho.val), 2.0 * q[2].val];
                let inv_p = inv_pose.primal_aff3();
                let g_w = world_grad_from_inv_aff(&inv_p, g_loc);
                let gl = norm3(g_w);
                if gl <= 1e-30 {
                    return None;
                }
                let sd = f.val / gl;
                let vn = -f.deriv / gl;
                Some((sd, mul3(g_w, 1.0 / gl), vn))
            }
        }
    }

    /// Evaluates the scalar normal velocity at world point `p` projected along the specified
    /// outward unit normal `outward_n` of a B-rep face (or lifted 2D edge).
    pub fn normal_velocity_along(&self, p: V3, outward_n: V3) -> f64 {
        if let Self::DualSurface(s) = self {
            return s.normal_velocity_along(p, outward_n);
        }
        let Some((_, n_surf, vn_surf)) = self.eval_raw(p) else {
            return 0.0;
        };
        let d = dot3(n_surf, outward_n);
        if d >= 0.0 {
            vn_surf
        } else {
            -vn_surf
        }
    }
}

/// Boundary design velocity field for one scalar design parameter `param`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DesignVelocityField {
    pub param: String,
    /// Outward scalar normal velocity `v_n = -(dF/dtheta) / ||grad F||` per 3D face (or 2D edge) index
    /// (measure-weighted mean so `sum_i v_{n,i} m_i` gives exact volume/area sensitivity).
    pub face_vn: Vec<f64>,
    /// Exact crease/corner vertex velocity vectors `dp/dtheta` indexed by `Complex::vertices`.
    pub vertex_dp: Vec<V3>,
    /// Exact analytical spatial velocity law per 3D face (or 2D edge) index.
    pub face_laws: BTreeMap<u32, SurfaceVelocity>,
}

impl DesignVelocityField {
    /// Evaluates the exact spatially varying outward scalar normal velocity `v_n(p)` at point `p`
    /// on 3D face (or 2D edge) `fi`, aligned with `Complex`'s outward normal convention.
    pub fn face_normal_velocity(&self, ev: &Evaluated, fi: u32, p: V3) -> f64 {
        let Some(cx) = ev.complex.as_ref() else {
            return self.face_vn.get(fi as usize).copied().unwrap_or(0.0);
        };
        if cx.dim == 2 {
            if (fi as usize) >= cx.edges.len() {
                return 0.0;
            }
            if let Some(law) = self.face_laws.get(&fi) {
                if let Some(n_out) = edge_outward_normal_at(cx, fi, p) {
                    return law.normal_velocity_along(p, n_out);
                }
            }
            return self.face_vn.get(fi as usize).copied().unwrap_or(0.0);
        }
        if cx.dim != 3 || (fi as usize) >= cx.faces.len() {
            return 0.0;
        }
        if let Some(law) = self.face_laws.get(&fi) {
            if let Some(n_out) = face_outward_normal_at(cx, fi, p) {
                return law.normal_velocity_along(p, n_out);
            }
        }
        self.face_vn.get(fi as usize).copied().unwrap_or(0.0)
    }

    /// Evaluates the exact outward scalar normal velocity `v_n(t)` on 2D edge `ei` at curve parameter `t`.
    pub fn edge_normal_velocity(&self, ev: &Evaluated, ei: u32, t: f64) -> f64 {
        let p = ev.edge_eval(ei, t);
        self.face_normal_velocity(ev, ei, p)
    }

    /// Computes the exact Reynolds transport volume sensitivity `dV_r / dtheta = sum_{i in dOmega_r} s_i v_{n,i} A_i`
    /// (or 2D area sensitivity `dA_r / dtheta = sum_{e in dOmega_r} s_e v_{n,e} L_e` when `dim == 2`).
    pub fn region_volume_sensitivity(&self, ev: &Evaluated, region_idx: u32) -> f64 {
        let Some(cx) = ev.complex.as_ref() else {
            return 0.0;
        };
        if cx.dim == 2 {
            let mut sum = 0.0;
            for (ei, e) in cx.edges.iter().enumerate() {
                if e.left == e.right {
                    continue;
                }
                let vn = self.face_vn.get(ei).copied().unwrap_or(0.0);
                if e.left == Some(region_idx) {
                    sum += vn * e.length;
                } else if e.right == Some(region_idx) {
                    let sgn = if e.left.is_none() { 1.0 } else { -1.0 };
                    sum += sgn * vn * e.length;
                }
            }
            return sum;
        }
        if cx.dim != 3 {
            return 0.0;
        }
        let mut sum = 0.0;
        for (fi, f) in cx.faces.iter().enumerate() {
            if f.first == f.second {
                continue;
            }
            let vn = self.face_vn.get(fi).copied().unwrap_or(0.0);
            if f.first == Some(region_idx) {
                // Outward normal points from `first` to `second` (out of `region_idx`).
                sum += vn * f.area;
            } else if f.second == Some(region_idx) {
                // When `first == None`, `face_vn` uses outward-toward-void normal (out of `second`!).
                // When `first == Some(_)`, `face_vn` points from `first` into `second` (inward to `second`).
                let sgn = if f.first.is_none() { 1.0 } else { -1.0 };
                sum += sgn * vn * f.area;
            }
        }
        sum
    }

    /// Alias for [`Self::region_volume_sensitivity`] on 2D planar regions (`dA_r / dtheta`).
    pub fn region_area_sensitivity(&self, ev: &Evaluated, region_idx: u32) -> f64 {
        self.region_volume_sensitivity(ev, region_idx)
    }

    /// Computes exact curved-boundary analytic volume sensitivity `dV_analytic / dtheta = int_{dOmega_r} v_n dS`
    /// using high-order 12x12 Gauss-Legendre quadrature matching [`Evaluated::analytic_volume`].
    pub fn region_analytic_volume_sensitivity(&self, ev: &Evaluated, region_idx: u32) -> f64 {
        let Some(cx) = ev.complex.as_ref() else {
            return 0.0;
        };
        if cx.dim == 2 {
            return self.region_volume_sensitivity(ev, region_idx);
        }
        if cx.dim != 3 {
            return 0.0;
        }
        let has_plc = cx.complex3().is_some_and(|c3| c3.tagged_plc.is_some());
        if !has_plc {
            return self.region_volume_sensitivity(ev, region_idx);
        }
        let mut sum = 0.0;
        integrate_region_boundary(ev, region_idx, |fi, p_cen, n_out, da| {
            let vn = self.face_laws.get(&fi).map_or_else(
                || self.face_vn.get(fi as usize).copied().unwrap_or(0.0),
                |law| law.normal_velocity_along(p_cen, n_out),
            );
            sum += vn * da;
        });
        sum
    }
}

/// Forward-mode dual parameter environment with chain-rule propagation across `FeatureList::params`.
#[derive(Clone, Debug, Default)]
pub(crate) struct DualParamEnv {
    pub env: Env,
    pub derivs: BTreeMap<String, f64>,
}

impl DualParamEnv {
    pub fn eval_dual(&self, e: &Expr, what: &str) -> Result<Dual, String> {
        self.env.eval_dual_with(e, &self.derivs, what).map_err(|err| err.0)
    }

    pub fn eval2_dual(&self, e: &[Expr; 2], what: &str) -> Result<[Dual; 2], String> {
        Ok([self.eval_dual(&e[0], what)?, self.eval_dual(&e[1], what)?])
    }

    pub fn eval3_dual(&self, e: &[Expr; 3], what: &str) -> Result<[Dual; 3], String> {
        Ok([self.eval_dual(&e[0], what)?, self.eval_dual(&e[1], what)?, self.eval_dual(&e[2], what)?])
    }
}

/// Evaluates `list.params` in order, seeding `param` with derivative `1.0` and propagating exact
/// chain-rule derivatives to all dependent parameters.
pub(crate) fn build_param_dual_env(list: &FeatureList, param: &str) -> Option<DualParamEnv> {
    let mut env = Env::default();
    let mut derivs: BTreeMap<String, f64> = BTreeMap::new();
    for p in &list.params {
        let d = env.eval_dual_with(&p.value, &derivs, &p.name).ok()?;
        env.vars.push((p.name.clone(), d.val));
        let deriv = if p.name == param { 1.0 } else { d.deriv };
        derivs.insert(p.name.clone(), deriv);
    }
    Some(DualParamEnv { env, derivs })
}

#[derive(Clone, Debug)]
struct DualSurfaceEntry {
    /// Associated `(FeatureId, instance_name)` tags (includes both Extrude and Profile IDs for extrusions).
    owners: Vec<(FeatureId, String)>,
    /// Canonical face/edge role.
    role: String,
    surf: SurfaceVelocity,
}

#[derive(Clone, Debug)]
struct DualCircularSeam {
    center: [Dual; 3],
    u_ax: [Dual; 3],
    v_ax: [Dual; 3],
    radius: Dual,
}

#[derive(Clone, Debug, Default)]
struct CollectedDualModel {
    entries: Vec<DualSurfaceEntry>,
    point_hints: Vec<(V3, V3)>,
    circle_hints: Vec<DualCircularSeam>,
    curve_dp_hints: Vec<Arc<dyn Surface3Dual>>,
}

// ----------------------------------------------------------------------------
// 2D Dual Affine & Profile Geometry Engine (shared by dim==2, Extrude, Revolve, Sweep, Loft)
// ----------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct DualAff2 {
    m: [[Dual; 2]; 2],
    t: [Dual; 2],
}

impl DualAff2 {
    const ID: Self = Self {
        m: [[Dual::constant(1.0), Dual::constant(0.0)], [Dual::constant(0.0), Dual::constant(1.0)]],
        t: [Dual::constant(0.0); 2],
    };

    #[inline]
    fn apply(&self, p: [Dual; 2]) -> [Dual; 2] {
        [self.m[0][0] * p[0] + self.m[0][1] * p[1] + self.t[0], self.m[1][0] * p[0] + self.m[1][1] * p[1] + self.t[1]]
    }

    #[inline]
    fn apply_dir(&self, v: [Dual; 2]) -> [Dual; 2] {
        [self.m[0][0] * v[0] + self.m[0][1] * v[1], self.m[1][0] * v[0] + self.m[1][1] * v[1]]
    }

    fn after(&self, o: &Self) -> Self {
        Self {
            m: [
                [
                    self.m[0][0] * o.m[0][0] + self.m[0][1] * o.m[1][0],
                    self.m[0][0] * o.m[0][1] + self.m[0][1] * o.m[1][1],
                ],
                [
                    self.m[1][0] * o.m[0][0] + self.m[1][1] * o.m[1][0],
                    self.m[1][0] * o.m[0][1] + self.m[1][1] * o.m[1][1],
                ],
            ],
            t: self.apply(o.t),
        }
    }

    fn det(&self) -> Dual {
        self.m[0][0] * self.m[1][1] - self.m[0][1] * self.m[1][0]
    }

    fn is_similarity(&self) -> Option<(Dual, bool)> {
        let c0 = [self.m[0][0], self.m[1][0]];
        let c1 = [self.m[0][1], self.m[1][1]];
        let n0 = c0[0].hypot(c0[1]);
        let n1 = c1[0].hypot(c1[1]);
        let max_n = n0.val.max(n1.val).max(1e-30);
        let dot = c0[0] * c1[0] + c0[1] * c1[1];
        if (n0.val - n1.val).abs() <= 1e-12 * max_n && dot.val.abs() <= 1e-12 * max_n * max_n {
            Some((n0, self.det().val < 0.0))
        } else {
            None
        }
    }

    fn is_axis_aligned(&self) -> bool {
        let max_e = self.m[0][0]
            .val
            .abs()
            .max(self.m[0][1].val.abs())
            .max(self.m[1][0].val.abs())
            .max(self.m[1][1].val.abs())
            .max(1e-30);
        let tol = 1e-12 * max_e;
        (self.m[0][0].val.abs() <= tol || self.m[1][0].val.abs() <= tol)
            && (self.m[0][1].val.abs() <= tol || self.m[1][1].val.abs() <= tol)
    }

    fn translate(t: [Dual; 2]) -> Self {
        Self { t, ..Self::ID }
    }

    fn rotate(rad: Dual, about: [Dual; 2]) -> Self {
        let (s, c) = rad.sin_cos();
        let r = Self { m: [[c, -s], [s, c]], t: [Dual::constant(0.0); 2] };
        let neg = [-about[0], -about[1]];
        Self::translate(about).after(&r).after(&Self::translate(neg))
    }

    fn mirror(ax2: usize, at: Dual) -> Self {
        let mut a = Self::ID;
        a.m[ax2][ax2] = Dual::constant(-1.0);
        a.t[ax2] = at * Dual::constant(2.0);
        a
    }

    fn scale_aniso(fx: Dual, fy: Dual, about: [Dual; 2]) -> Self {
        let z = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        Self { m: [[fx, z], [z, fy]], t: [about[0] * (one - fx), about[1] * (one - fy)] }
    }
}

#[inline]
fn dual_cross2(a: [Dual; 2], b: [Dual; 2]) -> Dual {
    a[0] * b[1] - a[1] * b[0]
}

#[inline]
fn dual_dot2(a: [Dual; 2], b: [Dual; 2]) -> Dual {
    a[0] * b[0] + a[1] * b[1]
}

#[inline]
fn dual_norm2(a: [Dual; 2]) -> Dual {
    a[0].hypot(a[1])
}

/// CCW sweep angle in `(0, TAU]` or CW sweep in `[-TAU, 0)` from angles `a0` to `a1` without wrap jump in `.deriv`.
fn dual_arc_sweep(a0: Dual, a1: Dual, ccw: bool) -> Dual {
    let diff_d = a1.deriv - a0.deriv;
    let d_raw = (a1.val - a0.val).rem_euclid(TAU);
    let val = if ccw {
        if d_raw <= 1e-12 {
            TAU
        } else {
            d_raw
        }
    } else if TAU - d_raw <= 1e-12 {
        -TAU
    } else {
        -(TAU - d_raw)
    };
    Dual { val, deriv: diff_d }
}

#[derive(Clone, Debug)]
enum DualSegGeom2 {
    Line { p0: [Dual; 2], p1: [Dual; 2] },
    Arc { c: [Dual; 2], r: Dual, a0: Dual, sweep: Dual, aff: DualAff2 },
    EllArc { c: [Dual; 2], a: Dual, b: Dual, phi: Dual, t0: Dual, t1: Dual, aff: DualAff2 },
    QuadBezier { p: [[Dual; 2]; 3] },
    CubicBezier { p: [[Dual; 2]; 4] },
    OffsetCurve { base: Box<DualSegGeom2>, delta: Dual },
}

#[derive(Clone, Debug)]
struct DualSeg2 {
    geom: DualSegGeom2,
    role: String,
    owners: Vec<(FeatureId, String)>,
}

impl DualSegGeom2 {
    fn wall_2d_with_aff(&self) -> Option<(DualExtrudeWall2d, [f64; 2], DualAff2)> {
        match self {
            Self::Line { p0, p1 } => Some((DualExtrudeWall2d::Line2 { p0: *p0, p1: *p1 }, [0.0, 1.0], DualAff2::ID)),
            Self::Arc { c, r, a0, sweep, aff } => {
                Some((DualExtrudeWall2d::Arc2 { c: *c, r: *r, a0: *a0, sweep: *sweep }, [0.0, 1.0], *aff))
            }
            Self::EllArc { c, a, b, phi, t0, t1, aff } => {
                if t0.val.abs() <= 1e-12 && t0.deriv == 0.0 && (t1.val - t0.val - TAU).abs() <= 1e-12 && t1.deriv == 0.0
                {
                    Some((DualExtrudeWall2d::Ell2 { c: *c, a: *a, b: *b, phi: *phi }, [t0.val, t1.val], *aff))
                } else {
                    Some((
                        DualExtrudeWall2d::EllArc2 { c: *c, a: *a, b: *b, phi: *phi, a0: *t0, sweep: *t1 - *t0 },
                        [0.0, 1.0],
                        *aff,
                    ))
                }
            }
            Self::QuadBezier { p } => Some((DualExtrudeWall2d::Quad2 { p: *p }, [0.0, 1.0], DualAff2::ID)),
            Self::CubicBezier { p } => Some((DualExtrudeWall2d::Cubic2 { p: *p }, [0.0, 1.0], DualAff2::ID)),
            Self::OffsetCurve { .. } => None,
        }
    }

    fn collapse_similarity(&self) -> Self {
        match self {
            Self::Arc { c, r, a0, sweep, aff } => {
                if let Some((scale_d, mirrored)) = aff.is_similarity() {
                    let c_new = aff.apply(*c);
                    let r_new = *r * scale_d;
                    let (sa, ca) = a0.sin_cos();
                    let p0_loc = [c[0] + *r * ca, c[1] + *r * sa];
                    let p0_new = aff.apply(p0_loc);
                    let a0_new = (p0_new[1] - c_new[1]).atan2(p0_new[0] - c_new[0]);
                    let sweep_new = if mirrored { -*sweep } else { *sweep };
                    return Self::Arc { c: c_new, r: r_new, a0: a0_new, sweep: sweep_new, aff: DualAff2::ID };
                }
                self.clone()
            }
            Self::EllArc { c, a, b, phi, t0, t1, aff } => {
                if let Some((scale_d, mirrored)) = aff.is_similarity() {
                    if !mirrored {
                        let c_new = aff.apply(*c);
                        let dir0 = aff.apply_dir([phi.cos(), phi.sin()]);
                        let phi_new = dir0[1].atan2(dir0[0]);
                        return Self::EllArc {
                            c: c_new,
                            a: *a * scale_d,
                            b: *b * scale_d,
                            phi: phi_new,
                            t0: *t0,
                            t1: *t1,
                            aff: DualAff2::ID,
                        };
                    }
                }
                self.clone()
            }
            _ => self.clone(),
        }
    }

    fn transform(&self, step: &DualAff2) -> Self {
        match self {
            Self::Line { p0, p1 } => Self::Line { p0: step.apply(*p0), p1: step.apply(*p1) },
            Self::QuadBezier { p } => Self::QuadBezier { p: p.map(|q| step.apply(q)) },
            Self::CubicBezier { p } => Self::CubicBezier { p: p.map(|q| step.apply(q)) },
            Self::Arc { c, r, a0, sweep, aff } => {
                let next_aff = step.after(aff);
                let out = Self::Arc { c: *c, r: *r, a0: *a0, sweep: *sweep, aff: next_aff };
                out.collapse_similarity()
            }
            Self::EllArc { c, a, b, phi, t0, t1, aff } => {
                let next_aff = step.after(aff);
                let out = Self::EllArc { c: *c, a: *a, b: *b, phi: *phi, t0: *t0, t1: *t1, aff: next_aff };
                out.collapse_similarity()
            }
            Self::OffsetCurve { base, delta } => {
                // Re-transform base linearly; if step is similarity `scale` multiplies offset `delta` cleanly.
                let new_base = Box::new(base.transform(step));
                if let Some((sc, mirrored)) = step.is_similarity() {
                    let sgn = Dual::constant(if mirrored { -1.0 } else { 1.0 });
                    Self::OffsetCurve { base: new_base, delta: *delta * sc * sgn }
                } else {
                    Self::OffsetCurve { base: new_base, delta: *delta }
                }
            }
        }
    }

    fn eval_u_dual(&self, u: Dual) -> [Dual; 2] {
        match self {
            Self::Line { p0, p1 } => [p0[0] + (p1[0] - p0[0]) * u, p0[1] + (p1[1] - p0[1]) * u],
            Self::Arc { c, r, a0, sweep, aff } => {
                let (s, cs) = (*a0 + u * *sweep).sin_cos();
                aff.apply([c[0] + *r * cs, c[1] + *r * s])
            }
            Self::EllArc { c, a, b, phi, t0, t1, aff } => {
                let th = *t0 + u * (*t1 - *t0);
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (*a * ct, *b * st);
                aff.apply([c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly])
            }
            Self::QuadBezier { p } => {
                let w = Dual::constant(1.0) - u;
                let (a, b, c) = (w * w, Dual::constant(2.0) * w * u, u * u);
                [a * p[0][0] + b * p[1][0] + c * p[2][0], a * p[0][1] + b * p[1][1] + c * p[2][1]]
            }
            Self::CubicBezier { p } => {
                let w = Dual::constant(1.0) - u;
                let (w2, u2) = (w * w, u * u);
                let three = Dual::constant(3.0);
                let (a, b, c, d) = (w2 * w, three * w2 * u, three * w * u2, u2 * u);
                [
                    a * p[0][0] + b * p[1][0] + c * p[2][0] + d * p[3][0],
                    a * p[0][1] + b * p[1][1] + c * p[2][1] + d * p[3][1],
                ]
            }
            Self::OffsetCurve { base, delta } => {
                let p = base.eval_u_dual(u);
                let t = base.unit_tangent_u_dual(u);
                let n_out = [t[1], -t[0]];
                [p[0] + *delta * n_out[0], p[1] + *delta * n_out[1]]
            }
        }
    }

    fn deriv_u_dual(&self, u: Dual) -> [Dual; 2] {
        match self {
            Self::Line { p0, p1 } => [p1[0] - p0[0], p1[1] - p0[1]],
            Self::Arc { r, sweep, a0, aff, .. } => {
                let (s, cs) = (*a0 + u * *sweep).sin_cos();
                aff.apply_dir([-(*r) * *sweep * s, *r * *sweep * cs])
            }
            Self::EllArc { a, b, phi, t0, t1, aff, .. } => {
                let dt = *t1 - *t0;
                let th = *t0 + u * dt;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-(*a) * dt * st, *b * dt * ct);
                aff.apply_dir([cp * lx - sp * ly, sp * lx + cp * ly])
            }
            Self::QuadBezier { p } => {
                let w = Dual::constant(1.0) - u;
                let two = Dual::constant(2.0);
                [
                    two * w * (p[1][0] - p[0][0]) + two * u * (p[2][0] - p[1][0]),
                    two * w * (p[1][1] - p[0][1]) + two * u * (p[2][1] - p[1][1]),
                ]
            }
            Self::CubicBezier { p } => {
                let w = Dual::constant(1.0) - u;
                let three = Dual::constant(3.0);
                let six = Dual::constant(6.0);
                let (a0, a1, a2) = (three * w * w, six * w * u, three * u * u);
                [
                    a0 * (p[1][0] - p[0][0]) + a1 * (p[2][0] - p[1][0]) + a2 * (p[3][0] - p[2][0]),
                    a0 * (p[1][1] - p[0][1]) + a1 * (p[2][1] - p[1][1]) + a2 * (p[3][1] - p[2][1]),
                ]
            }
            Self::OffsetCurve { base, delta } => {
                let d1 = base.deriv_u_dual(u);
                let k = Dual::constant(base.curvature_u_primal(u.val));
                let fac = Dual::constant(1.0) + *delta * k;
                [d1[0] * fac, d1[1] * fac]
            }
        }
    }

    fn dderiv_u_primal(&self, u: f64) -> V2 {
        match self {
            Self::Line { .. } | Self::OffsetCurve { .. } => [0.0, 0.0],
            Self::Arc { r, sweep, a0, aff, .. } => {
                let ang = a0.val + u * sweep.val;
                let s2 = sweep.val * sweep.val;
                let lx = -r.val * s2 * ang.cos();
                let ly = -r.val * s2 * ang.sin();
                [aff.m[0][0].val * lx + aff.m[0][1].val * ly, aff.m[1][0].val * lx + aff.m[1][1].val * ly]
            }
            Self::EllArc { a, b, phi, t0, t1, aff, .. } => {
                let dt = t1.val - t0.val;
                let dt2 = dt * dt;
                let th = t0.val + u * dt;
                let (sp, cp) = phi.val.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-a.val * dt2 * ct, -b.val * dt2 * st);
                let d = [cp * lx - sp * ly, sp * lx + cp * ly];
                [aff.m[0][0].val * d[0] + aff.m[0][1].val * d[1], aff.m[1][0].val * d[0] + aff.m[1][1].val * d[1]]
            }
            Self::QuadBezier { p } => [
                2.0 * (p[2][0].val - 2.0 * p[1][0].val + p[0][0].val),
                2.0 * (p[2][1].val - 2.0 * p[1][1].val + p[0][1].val),
            ],
            Self::CubicBezier { p } => {
                let w = 1.0 - u;
                [
                    6.0 * w * (p[2][0].val - 2.0 * p[1][0].val + p[0][0].val)
                        + 6.0 * u * (p[3][0].val - 2.0 * p[2][0].val + p[1][0].val),
                    6.0 * w * (p[2][1].val - 2.0 * p[1][1].val + p[0][1].val)
                        + 6.0 * u * (p[3][1].val - 2.0 * p[2][1].val + p[1][1].val),
                ]
            }
        }
    }

    fn unit_tangent_u_dual(&self, u: Dual) -> [Dual; 2] {
        let d = self.deriv_u_dual(u);
        let len = dual_norm2(d);
        if len.val <= 1e-30 {
            [Dual::constant(1.0), Dual::constant(0.0)]
        } else {
            [d[0] / len, d[1] / len]
        }
    }

    fn curvature_u_primal(&self, u: f64) -> f64 {
        let d_d = self.deriv_u_dual(Dual::constant(u));
        let d = [d_d[0].val, d_d[1].val];
        let l = norm2(d);
        if l <= 1e-24 {
            return 0.0;
        }
        let dd = self.dderiv_u_primal(u);
        cross2(d, dd) / (l * l * l)
    }

    fn arc_length_dual(&self, u0: Dual, u1: Dual) -> Dual {
        if (u1.val - u0.val).abs() <= 0.0 && (u1.deriv - u0.deriv).abs() <= 0.0 {
            return Dual::constant(0.0);
        }
        match self {
            Self::Line { p0, p1 } => dual_norm2([p1[0] - p0[0], p1[1] - p0[1]]) * (u1 - u0),
            Self::Arc { r, sweep, aff, .. } if aff.is_similarity().is_some() => {
                let (sc, _) = aff.is_similarity().unwrap();
                *r * sc * Dual::constant(sweep.val.signum()) * *sweep * (u1 - u0)
            }
            _ => {
                let half = Dual::constant(0.5) * (u1 - u0);
                let mid = Dual::constant(0.5) * (u0 + u1);
                let mut s = Dual::constant(0.0);
                for (node, w) in GL16 {
                    let pt = mid + half * Dual::constant(node);
                    s = s + Dual::constant(w) * dual_norm2(self.deriv_u_dual(pt));
                }
                s * half
            }
        }
    }

    fn invert_arc_length_dual(&self, s_target: Dual) -> Dual {
        if let Self::Line { p0, p1 } = self {
            let l = dual_norm2([p1[0] - p0[0], p1[1] - p0[1]]);
            if l.val <= 1e-30 {
                return Dual::constant(0.0);
            }
            let raw = s_target / l;
            return Dual { val: raw.val.clamp(0.0, 1.0), deriv: raw.deriv };
        }
        let Some(dg) = self.to_primal_dgeom() else {
            return Dual::constant(0.5);
        };
        let total = dg.length();
        let u_primal = dg.param_at_arc_length(s_target.val.clamp(0.0, total));
        let s_at_u = self.arc_length_dual(Dual::constant(0.0), Dual::constant(u_primal));
        let spd = dual_norm2(self.deriv_u_dual(Dual::constant(u_primal))).val.max(1e-24);
        Dual { val: u_primal, deriv: (s_target.deriv - s_at_u.deriv) / spd }
    }

    fn trim_u_dual(&self, u0: Dual, u1: Dual) -> Option<Self> {
        if u1.val - u0.val <= 1e-12 {
            return None;
        }
        Some(match self {
            Self::Line { .. } => Self::Line { p0: self.eval_u_dual(u0), p1: self.eval_u_dual(u1) },
            Self::Arc { c, r, a0, sweep, aff } => {
                Self::Arc { c: *c, r: *r, a0: *a0 + u0 * *sweep, sweep: (u1 - u0) * *sweep, aff: *aff }
            }
            Self::EllArc { c, a, b, phi, t0, t1, aff } => {
                let dt = *t1 - *t0;
                Self::EllArc { c: *c, a: *a, b: *b, phi: *phi, t0: *t0 + u0 * dt, t1: *t0 + u1 * dt, aff: *aff }
            }
            Self::QuadBezier { p } => {
                let split_q = |pts: [[Dual; 2]; 3], t: Dual| -> ([[Dual; 2]; 3], [[Dual; 2]; 3]) {
                    let q0 = [pts[0][0] + (pts[1][0] - pts[0][0]) * t, pts[0][1] + (pts[1][1] - pts[0][1]) * t];
                    let q1 = [pts[1][0] + (pts[2][0] - pts[1][0]) * t, pts[1][1] + (pts[2][1] - pts[1][1]) * t];
                    let r = [q0[0] + (q1[0] - q0[0]) * t, q0[1] + (q1[1] - q0[1]) * t];
                    ([pts[0], q0, r], [r, q1, pts[2]])
                };
                let (_, right) = split_q(*p, u0);
                let rel = if (1.0 - u0.val).abs() > 1e-15 {
                    (u1 - u0) / (Dual::constant(1.0) - u0)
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
                let (_, right) = split_c(*p, u0);
                let rel = if (1.0 - u0.val).abs() > 1e-15 {
                    (u1 - u0) / (Dual::constant(1.0) - u0)
                } else {
                    Dual::constant(1.0)
                };
                let (mid, _) = split_c(right, rel);
                Self::CubicBezier { p: mid }
            }
            Self::OffsetCurve { base, delta } => {
                let b_trim = base.trim_u_dual(u0, u1)?;
                Self::OffsetCurve { base: Box::new(b_trim), delta: *delta }
            }
        })
    }

    fn reversed(&self) -> Self {
        match self {
            Self::Line { p0, p1 } => Self::Line { p0: *p1, p1: *p0 },
            Self::Arc { c, r, a0, sweep, aff } => {
                Self::Arc { c: *c, r: *r, a0: *a0 + *sweep, sweep: -*sweep, aff: *aff }
            }
            Self::EllArc { c, a, b, phi, t0, t1, aff } => {
                Self::EllArc { c: *c, a: *a, b: *b, phi: *phi, t0: *t1, t1: *t0, aff: *aff }
            }
            Self::QuadBezier { p } => Self::QuadBezier { p: [p[2], p[1], p[0]] },
            Self::CubicBezier { p } => Self::CubicBezier { p: [p[3], p[2], p[1], p[0]] },
            Self::OffsetCurve { base, delta } => Self::OffsetCurve { base: Box::new(base.reversed()), delta: -*delta },
        }
    }

    fn to_primal_dgeom(&self) -> Option<crate::prim::DGeom> {
        let s = self.collapse_similarity();
        match s {
            Self::Line { p0, p1 } => {
                Some(crate::prim::DGeom::Line { p0: [p0[0].val, p0[1].val], p1: [p1[0].val, p1[1].val] })
            }
            Self::Arc { c, r, a0, sweep, .. } => {
                Some(crate::prim::DGeom::Arc { c: [c[0].val, c[1].val], r: r.val, a0: a0.val, sweep: sweep.val })
            }
            Self::EllArc { c, a, b, phi, t0, t1, .. } => {
                let sweep = t1.val - t0.val;
                if t0.val.abs() <= 1e-12 && sweep.abs() >= TAU - 1e-12 {
                    Some(crate::prim::DGeom::Ell { c: [c[0].val, c[1].val], a: a.val, b: b.val, phi: phi.val })
                } else {
                    Some(crate::prim::DGeom::EllArc {
                        c: [c[0].val, c[1].val],
                        a: a.val,
                        b: b.val,
                        phi: phi.val,
                        a0: t0.val,
                        sweep,
                    })
                }
            }
            Self::QuadBezier { p } => Some(crate::prim::DGeom::QuadBezier {
                p0: [p[0][0].val, p[0][1].val],
                p1: [p[1][0].val, p[1][1].val],
                p2: [p[2][0].val, p[2][1].val],
            }),
            Self::CubicBezier { p } => Some(crate::prim::DGeom::CubicBezier {
                p0: [p[0][0].val, p[0][1].val],
                p1: [p[1][0].val, p[1][1].val],
                p2: [p[2][0].val, p[2][1].val],
                p3: [p[3][0].val, p[3][1].val],
            }),
            Self::OffsetCurve { .. } => None,
        }
    }

    fn to_profile_seg2(&self) -> Option<DualProfileSeg2> {
        let s = self.collapse_similarity();
        match s {
            Self::Line { p0, p1 } => Some(DualProfileSeg2::Line { p0, p1 }),
            Self::Arc { c, r, a0, sweep, .. } => Some(DualProfileSeg2::Arc { c, r, a0, sweep }),
            Self::EllArc { c, a, b, phi, t0, t1, .. } => Some(DualProfileSeg2::EllArc { c, a, b, phi, t0, t1 }),
            Self::QuadBezier { p } => Some(DualProfileSeg2::QuadBezier { p }),
            Self::CubicBezier { p } => Some(DualProfileSeg2::CubicBezier { p }),
            Self::OffsetCurve { .. } => None,
        }
    }
}

/// Cold [`Surface3Dual`] evaluator for curved offset walls (`Offset2d` on Beziers/Ellipses).
#[derive(Clone, Debug)]
struct DualOffsetWallSurface3 {
    aff3: DualAff3,
    inv_primal_aff: Aff3,
    base: DualExtrudeWall2d,
    t_range: [f64; 2],
    delta: Dual,
    z0: Dual,
    taper_rad: Dual,
}

impl DualOffsetWallSurface3 {
    fn new(
        aff3: DualAff3,
        base: DualExtrudeWall2d,
        t_range: [f64; 2],
        delta: Dual,
        z0: Dual,
        taper_rad: Dual,
    ) -> Option<Self> {
        let inv_primal_aff = aff3.primal_aff3().inverse()?;
        Some(Self { aff3, inv_primal_aff, base, t_range, delta, z0, taper_rad })
    }

    fn project_u(&self, q2: V2) -> f64 {
        let pr = self.base.primal();
        let (ta, tb) = (self.t_range[0], self.t_range[1]);
        let off_pt = |t: f64| -> V2 {
            let p = pr.eval(t);
            let (_, n2, _) = pr.tangent_normal_curvature(t);
            [p[0] + self.delta.val * n2[0], p[1] + self.delta.val * n2[1]]
        };
        const N: usize = 64;
        let mut best_t = ta;
        let mut best_d2 = f64::INFINITY;
        for i in 0..=N {
            let t = ta + (tb - ta) * (i as f64) / (N as f64);
            let p = off_pt(t);
            let d2 = dot2(sub2(p, q2), sub2(p, q2));
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = t;
            }
        }
        let mut t = best_t;
        let dt = (tb - ta) / (N as f64);
        let lo = (best_t - dt).max(ta);
        let hi = (best_t + dt).min(tb);
        let eps = 1e-6 * (tb - ta);
        for _ in 0..16 {
            let p = off_pt(t);
            let pp = off_pt((t + eps).min(tb));
            let pm = off_pt((t - eps).max(ta));
            let dp = mul2(sub2(pp, pm), 1.0 / ((t + eps).min(tb) - (t - eps).max(ta)).max(1e-18));
            let d2p = dot2(dp, dp);
            if d2p <= 1e-24 {
                break;
            }
            let step = dot2(sub2(p, q2), dp) / d2p;
            let next = (t - step).clamp(lo, hi);
            if (next - t).abs() <= 1e-13 * (tb - ta) {
                t = next;
                break;
            }
            t = next;
        }
        t
    }
}

impl Surface3Dual for DualOffsetWallSurface3 {
    fn kind_name(&self) -> &'static str {
        "offset_extrude"
    }

    fn eval_raw_dual(&self, p: V3) -> Option<(f64, V3, f64)> {
        let q = self.inv_primal_aff.apply(p);
        let u = self.project_u([q[0], q[1]]);
        let uv = [Dual::constant(u), Dual::constant(q[2])];
        let pd = self.eval_dual(uv)?;
        let nd = self.normal_dual(uv)?;
        let pw = [pd[0].val, pd[1].val, pd[2].val];
        let nw = [nd[0].val, nd[1].val, nd[2].val];
        let nl = norm3(nw);
        if nl <= 1e-30 {
            return None;
        }
        let n_unit = mul3(nw, 1.0 / nl);
        let sd = dot3(sub3(p, pw), n_unit);
        Some((sd, n_unit, dot3([pd[0].deriv, pd[1].deriv, pd[2].deriv], n_unit)))
    }

    fn eval_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let c = self.base.eval_dual(uv[0]);
        let n2 = self.base.normal_dual(uv[0]);
        let off = (uv[1] - self.z0) * self.taper_rad.tan();
        let rad_shift = self.delta - off;
        Some(self.aff3.apply([c[0] + rad_shift * n2[0], c[1] + rad_shift * n2[1], uv[1]]))
    }

    fn normal_dual(&self, uv: [Dual; 2]) -> Option<[Dual; 3]> {
        let n2 = self.base.normal_dual(uv[0]);
        let (sa, ca) = self.taper_rad.sin_cos();
        Some(self.aff3.apply_normal([ca * n2[0], ca * n2[1], sa]))
    }

    fn project_uv_primal(&self, p: V3) -> Option<([f64; 2], f64)> {
        let q = self.inv_primal_aff.apply(p);
        let u = self.project_u([q[0], q[1]]);
        let uv = [Dual::constant(u), Dual::constant(q[2])];
        let pd = self.eval_dual(uv)?;
        let pw = [pd[0].val, pd[1].val, pd[2].val];
        Some(([u, q[2]], norm3(sub3(p, pw))))
    }
}

fn orient_ccw_dual_segs(segs: &mut [DualSeg2]) {
    if segs.is_empty() {
        return;
    }
    let mut pts = Vec::with_capacity(segs.len() * 4);
    for s in segs.iter() {
        for k in 0..4 {
            let q = s.geom.eval_u_dual(Dual::constant((k as f64) * 0.25));
            pts.push([q[0].val, q[1].val]);
        }
    }
    if polygon_area(&pts) < 0.0 {
        for s in segs.iter_mut() {
            s.geom = s.geom.reversed();
        }
        segs.reverse();
    }
}

fn solve_fillet_corner_dual(prev: &DualSegGeom2, next: &DualSegGeom2, r: Dual) -> Option<(Dual, Dual, DualSegGeom2)> {
    let t_prev = prev.unit_tangent_u_dual(Dual::constant(1.0));
    let t_next = next.unit_tangent_u_dual(Dual::constant(0.0));
    let cr = dual_cross2(t_prev, t_next);
    let dp = dual_dot2(t_prev, t_next);
    if cr.val.abs() <= 1e-10 && dp.val > 0.0 {
        return None;
    }
    if cr.val.abs() <= 1e-10 && dp.val < 0.0 {
        return None;
    }

    if let (DualSegGeom2::Line { p0: _, p1: vertex }, DualSegGeom2::Line { .. }) = (prev, next) {
        let lp = dual_norm2(prev.deriv_u_dual(Dual::constant(0.5)));
        let ln = dual_norm2(next.deriv_u_dual(Dual::constant(0.5)));
        let d1 = [-t_prev[0], -t_prev[1]];
        let d2 = t_next;
        let cos_a = dual_dot2(d1, d2);
        let cr12 = dual_cross2(d1, d2);
        let sin_a = if cr12.val >= 0.0 { cr12 } else { -cr12 };
        if 1.0 + cos_a.val <= 1e-12 {
            return None;
        }
        let tan_half = if cos_a.val >= 0.0 {
            sin_a / (Dual::constant(1.0) + cos_a)
        } else {
            (Dual::constant(1.0) - cos_a) / sin_a
        };
        let d_trim = r / tan_half;
        let bis_sum = [d1[0] + d2[0], d1[1] + d2[1]];
        let bl = dual_norm2(bis_sum);
        if bl.val <= 1e-30 {
            return None;
        }
        let bis = [bis_sum[0] / bl, bis_sum[1] / bl];
        let dist_c = r.hypot(d_trim);
        let center = [vertex[0] + bis[0] * dist_c, vertex[1] + bis[1] * dist_c];
        let p_start = [vertex[0] + d1[0] * d_trim, vertex[1] + d1[1] * d_trim];
        let a0 = (p_start[1] - center[1]).atan2(p_start[0] - center[0]);
        let cos_clamped = Dual { val: cos_a.val.clamp(-1.0 + 1e-14, 1.0 - 1e-14), deriv: cos_a.deriv };
        let sweep_mag = Dual::constant(PI) - cos_clamped.acos();
        let sweep = if cr12.val < 0.0 { sweep_mag } else { -sweep_mag };
        let u_from_end = d_trim / lp;
        let v_from_start = d_trim / ln;
        return Some((
            Dual { val: u_from_end.val.clamp(0.0, 1.0), deriv: u_from_end.deriv },
            Dual { val: v_from_start.val.clamp(0.0, 1.0), deriv: v_from_start.deriv },
            DualSegGeom2::Arc { c: center, r, a0, sweep, aff: DualAff2::ID },
        ));
    }

    // General curved/mixed corner: primal Newton + analytical 2x2 Implicit Function Theorem!
    let sign = if cr.val >= 0.0 { 1.0 } else { -1.0 };
    let gp = prev.to_primal_dgeom()?;
    let gn = next.to_primal_dgeom()?;
    let lp = gp.length().max(1e-30);
    let ln = gn.length().max(1e-30);
    let offset_p = |g: &crate::prim::DGeom, u: f64| -> V2 {
        let p = g.eval_u(u);
        let t = g.unit_tangent_u(u);
        [p[0] + sign * r.val * (-t[1]), p[1] + sign * r.val * t[0]]
    };
    let cos_init = (-dot2([t_prev[0].val, t_prev[1].val], [t_next[0].val, t_next[1].val])).clamp(-1.0, 1.0);
    let sin_init = cross2([t_prev[0].val, t_prev[1].val], [t_next[0].val, t_next[1].val]).abs().max(1e-6);
    let tan_half_init = if cos_init >= 0.0 { sin_init / (1.0 + cos_init) } else { (1.0 - cos_init) / sin_init };
    let d_init = (r.val / tan_half_init).min(0.45 * lp.min(ln));
    let mut u = (1.0 - d_init / lp).clamp(0.01, 0.99);
    let mut v = (d_init / ln).clamp(0.01, 0.99);
    let eps = 1e-6;
    for _ in 0..40 {
        let f = sub2(offset_p(&gp, u), offset_p(&gn, v));
        let err = norm2(f);
        if err <= 1e-13 * r.val.max(1e-6) {
            break;
        }
        let du = mul2(
            sub2(offset_p(&gp, (u + eps).min(1.0)), offset_p(&gp, (u - eps).max(0.0))),
            1.0 / ((u + eps).min(1.0) - (u - eps).max(0.0)).max(1e-12),
        );
        let dv = mul2(
            sub2(offset_p(&gn, (v + eps).min(1.0)), offset_p(&gn, (v - eps).max(0.0))),
            -1.0 / ((v + eps).min(1.0) - (v - eps).max(0.0)).max(1e-12),
        );
        let det = cross2(du, dv);
        if det.abs() <= 1e-24 {
            break;
        }
        let su = -cross2(f, dv) / det;
        let sv = -cross2(du, f) / det;
        let mut alpha = 1.0;
        let mut ok = false;
        while alpha >= 1e-4 {
            let nu = (u + alpha * su).clamp(0.0, 1.0);
            let nv = (v + alpha * sv).clamp(0.0, 1.0);
            if norm2(sub2(offset_p(&gp, nu), offset_p(&gn, nv))) < err {
                u = nu;
                v = nv;
                ok = true;
                break;
            }
            alpha *= 0.5;
        }
        if !ok {
            break;
        }
    }

    // IFT Jacobian: d(P_off(u) - Q_off(v))/d(u, v) using Frenet identity dN_L/ds = -kappa * T.
    let n_left_d = |t: [Dual; 2]| [-t[1], t[0]];
    let offset_d = |g: &DualSegGeom2, uu: Dual| -> [Dual; 2] {
        let p = g.eval_u_dual(uu);
        let nl = n_left_d(g.unit_tangent_u_dual(uu));
        let sr = Dual::constant(sign) * r;
        [p[0] + sr * nl[0], p[1] + sr * nl[1]]
    };
    let f_theta = {
        let a = offset_d(prev, Dual::constant(u));
        let b = offset_d(next, Dual::constant(v));
        [a[0] - b[0], a[1] - b[1]]
    };
    let dp_u = prev.deriv_u_dual(Dual::constant(u));
    let kp = prev.curvature_u_primal(u);
    let fac_p = 1.0 - sign * r.val * kp;
    let df_du = [dp_u[0].val * fac_p, dp_u[1].val * fac_p];
    let dn_v = next.deriv_u_dual(Dual::constant(v));
    let kn = next.curvature_u_primal(v);
    let fac_n = 1.0 - sign * r.val * kn;
    let df_dv = [-dn_v[0].val * fac_n, -dn_v[1].val * fac_n];
    let det = cross2(df_du, df_dv);
    let (du_dt, dv_dt) = if det.abs() > 1e-24 {
        let ft = [f_theta[0].deriv, f_theta[1].deriv];
        (-cross2(ft, df_dv) / det, -cross2(df_du, ft) / det)
    } else {
        (0.0, 0.0)
    };
    let u_d = Dual { val: u, deriv: du_dt };
    let v_d = Dual { val: v, deriv: dv_dt };
    let c1 = offset_d(prev, u_d);
    let c2 = offset_d(next, v_d);
    let center = [(c1[0] + c2[0]) * Dual::constant(0.5), (c1[1] + c2[1]) * Dual::constant(0.5)];
    let p_start = prev.eval_u_dual(u_d);
    let p_end = next.eval_u_dual(v_d);
    let tu = prev.unit_tangent_u_dual(u_d);
    let tv = next.unit_tangent_u_dual(v_d);
    let a0 = (p_start[1] - center[1]).atan2(p_start[0] - center[0]);
    let a1 = (p_end[1] - center[1]).atan2(p_end[0] - center[0]);
    let sweep = dual_arc_sweep(a0, a1, dual_cross2(tu, tv).val >= 0.0);
    Some((Dual::constant(1.0) - u_d, v_d, DualSegGeom2::Arc { c: center, r, a0, sweep, aff: DualAff2::ID }))
}

#[derive(Clone, Copy)]
struct DualExtrudeCtx {
    extrude_id: FeatureId,
    extrude_name_idx: usize,
    axis: usize,
    zlo: Dual,
    zhi: Dual,
    taper_rad: Dual,
}

#[derive(Clone, Copy)]
struct DualSheetCtx {
    sheet_id: FeatureId,
    sheet_name_idx: usize,
    axis: usize,
    zlo: Dual,
    zhi: Dual,
}

struct DualSurfaceCollector<'a> {
    list: &'a FeatureList,
    param: &'a str,
    denv: &'a DualParamEnv,
    index: BTreeMap<FeatureId, usize>,
    entries: Vec<DualSurfaceEntry>,
    point_hints: Vec<(V3, V3)>,
    circle_hints: Vec<DualCircularSeam>,
    curve_dp_hints: Vec<Arc<dyn Surface3Dual>>,
    depth: usize,
    extrude: Option<DualExtrudeCtx>,
    sheet: Option<DualSheetCtx>,
    names: Vec<String>,
}

impl<'a> DualSurfaceCollector<'a> {
    fn intern_name(&mut self, s: String) -> usize {
        let idx = self.names.len();
        self.names.push(s);
        idx
    }

    fn push(&mut self, owners: Vec<(FeatureId, String)>, role: String, surf: SurfaceVelocity) {
        self.entries.push(DualSurfaceEntry { owners, role, surf });
    }

    fn push_hint3(&mut self, p_d: [Dual; 3]) {
        self.point_hints.push(([p_d[0].val, p_d[1].val, p_d[2].val], [p_d[0].deriv, p_d[1].deriv, p_d[2].deriv]));
    }

    fn push_circle_hint(&mut self, center: [Dual; 3], u_ax: [Dual; 3], v_ax: [Dual; 3], radius: Dual) {
        self.circle_hints.push(DualCircularSeam { center, u_ax, v_ax, radius });
    }

    fn step_aff(&self, s: &TStep) -> Option<DualAff3> {
        let axis_vec = |a: Axis| match a {
            Axis::X => [1.0, 0.0, 0.0],
            Axis::Y => [0.0, 1.0, 0.0],
            Axis::Z => [0.0, 0.0, 1.0],
        };
        Some(match s {
            TStep::Translate(v) => DualAff3::translate(self.denv.eval3_dual(v, "translation").ok()?),
            TStep::Rotate { axis, deg, about } => {
                let rad = self.denv.eval_dual(deg, "rotation angle").ok()?.to_radians();
                let c = self.denv.eval3_dual(about, "rotation centre").ok()?;
                DualAff3::rotation(axis_vec(*axis), rad, c)
            }
            TStep::Mirror { axis, at } => {
                DualAff3::mirror(axis.index(), self.denv.eval_dual(at, "mirror position").ok()?)
            }
            TStep::Scale { factor, about } => {
                let k = self.denv.eval_dual(factor, "scale factor").ok()?;
                if k.val <= 0.0 {
                    return None;
                }
                let c = self.denv.eval3_dual(about, "scale centre").ok()?;
                DualAff3::scaling(k, c)
            }
            TStep::ScaleAniso { factors, about } => {
                let f = self.denv.eval3_dual(factors, "scale factors").ok()?;
                if f[0].val <= 0.0 || f[1].val <= 0.0 || f[2].val <= 0.0 {
                    return None;
                }
                let c = self.denv.eval3_dual(about, "scale centre").ok()?;
                DualAff3::scaling_aniso(f, c)
            }
        })
    }

    fn step_aff2(&self, s: &TStep, perm_axis: usize) -> Option<DualAff2> {
        let pm = axis_perm(perm_axis);
        let (u, v, w) = (pm[0], pm[1], pm[2]);
        Some(match s {
            TStep::Translate(vec) => {
                DualAff2::translate([self.denv.eval_dual(&vec[u], "u").ok()?, self.denv.eval_dual(&vec[v], "v").ok()?])
            }
            TStep::Rotate { deg, about, .. } => {
                let ang = self.denv.eval_dual(deg, "angle").ok()?.to_radians() * Dual::constant(axis_handedness(w));
                let c = [self.denv.eval_dual(&about[u], "u").ok()?, self.denv.eval_dual(&about[v], "v").ok()?];
                DualAff2::rotate(ang, c)
            }
            TStep::Mirror { axis, at } => {
                let k = [u, v].iter().position(|&ax| ax == axis.index())?;
                DualAff2::mirror(k, self.denv.eval_dual(at, "at").ok()?)
            }
            TStep::Scale { factor, about } => {
                let k = self.denv.eval_dual(factor, "factor").ok()?;
                if k.val <= 0.0 {
                    return None;
                }
                let c = [self.denv.eval_dual(&about[u], "u").ok()?, self.denv.eval_dual(&about[v], "v").ok()?];
                DualAff2::scale_aniso(k, k, c)
            }
            TStep::ScaleAniso { factors, about } => {
                let fx = self.denv.eval_dual(&factors[u], "sx").ok()?;
                let fy = self.denv.eval_dual(&factors[v], "sy").ok()?;
                if fx.val <= 0.0 || fy.val <= 0.0 {
                    return None;
                }
                let c = [self.denv.eval_dual(&about[u], "u").ok()?, self.denv.eval_dual(&about[v], "v").ok()?];
                DualAff2::scale_aniso(fx, fy, c)
            }
        })
    }

    fn emit_profile_owners(&self, f: &Feature, suffix: &str) -> Vec<(FeatureId, String)> {
        let mut owners = vec![(f.id, format!("{}{suffix}", f.name))];
        if let Some(ec) = self.extrude {
            owners.push((ec.extrude_id, format!("{}{suffix}", self.names[ec.extrude_name_idx])));
        }
        if let Some(sc) = self.sheet {
            owners.push((sc.sheet_id, self.names[sc.sheet_name_idx].clone()));
        }
        owners
    }

    /// Recursively collects dual 2D segments and exact 2D tangent corner hints for any 2D feature graph.
    #[allow(clippy::too_many_arguments)]
    fn collect_2d_segs(
        &self,
        id: FeatureId,
        aff2: &DualAff2,
        perm_axis: usize,
        suffix: &str,
        extra_owners: &[(FeatureId, String)],
        out_segs: &mut Vec<DualSeg2>,
        out_hints: &mut Vec<[Dual; 2]>,
    ) {
        let Some(&fi) = self.index.get(&id) else {
            return;
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return;
        }
        let mut owners = vec![(f.id, format!("{}{suffix}", f.name))];
        owners.extend_from_slice(extra_owners);

        let push_seg = |out: &mut Vec<DualSeg2>, geom: DualSegGeom2, role: String, ow: Vec<(FeatureId, String)>| {
            out.push(DualSeg2 { geom: geom.transform(aff2), role, owners: ow });
        };

        match &f.op {
            Op::Rect { min, max } => {
                let (Ok(a), Ok(b)) = (self.denv.eval2_dual(min, "min"), self.denv.eval2_dual(max, "max")) else {
                    return;
                };
                let lo = [a[0].min(b[0]), a[1].min(b[1])];
                let hi = [a[0].max(b[0]), a[1].max(b[1])];
                let pts = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
                let roles = ["bottom", "right", "top", "left"];
                for i in 0..4 {
                    push_seg(
                        out_segs,
                        DualSegGeom2::Line { p0: pts[i], p1: pts[(i + 1) % 4] },
                        roles[i].to_string(),
                        owners.clone(),
                    );
                }
            }
            Op::RoundedRect { min, max, r } => {
                let (Ok(a), Ok(b), Ok(rv)) =
                    (self.denv.eval2_dual(min, "min"), self.denv.eval2_dual(max, "max"), self.denv.eval_dual(r, "r"))
                else {
                    return;
                };
                let lo = [a[0].min(b[0]), a[1].min(b[1])];
                let hi = [a[0].max(b[0]), a[1].max(b[1])];
                let h = Dual::constant(std::f64::consts::FRAC_PI_2);
                let zero = Dual::constant(0.0);
                let line = |out: &mut Vec<DualSeg2>, p0: [Dual; 2], p1: [Dual; 2], r: &str| {
                    if dual_norm2([p1[0] - p0[0], p1[1] - p0[1]]).val > 0.0 {
                        push_seg(out, DualSegGeom2::Line { p0, p1 }, r.to_string(), owners.clone());
                    }
                };
                let mut arc = |out: &mut Vec<DualSeg2>, c: [Dual; 2], a0: Dual, r: &str| {
                    let g = DualSegGeom2::Arc { c, r: rv, a0, sweep: h, aff: DualAff2::ID };
                    let p0 = g.eval_u_dual(Dual::constant(0.0));
                    let p1 = g.eval_u_dual(Dual::constant(1.0));
                    out_hints.push(aff2.apply(p0));
                    out_hints.push(aff2.apply(p1));
                    push_seg(out, g, r.to_string(), owners.clone());
                };
                line(out_segs, [lo[0] + rv, lo[1]], [hi[0] - rv, lo[1]], "bottom");
                if rv.val > 0.0 {
                    arc(out_segs, [hi[0] - rv, lo[1] + rv], -h, "c_br");
                }
                line(out_segs, [hi[0], lo[1] + rv], [hi[0], hi[1] - rv], "right");
                if rv.val > 0.0 {
                    arc(out_segs, [hi[0] - rv, hi[1] - rv], zero, "c_tr");
                }
                line(out_segs, [hi[0] - rv, hi[1]], [lo[0] + rv, hi[1]], "top");
                if rv.val > 0.0 {
                    arc(out_segs, [lo[0] + rv, hi[1] - rv], h, "c_tl");
                }
                line(out_segs, [lo[0], hi[1] - rv], [lo[0], lo[1] + rv], "left");
                if rv.val > 0.0 {
                    arc(out_segs, [lo[0] + rv, lo[1] + rv], Dual::constant(PI), "c_bl");
                }
            }
            Op::Circle { center, r } => {
                let (Ok(c), Ok(rv)) = (self.denv.eval2_dual(center, "center"), self.denv.eval_dual(r, "r")) else {
                    return;
                };
                if aff2.is_similarity().is_some() {
                    let g = DualSegGeom2::Arc {
                        c,
                        r: rv,
                        a0: Dual::constant(0.0),
                        sweep: Dual::constant(TAU),
                        aff: DualAff2::ID,
                    };
                    out_hints.push(aff2.apply(g.eval_u_dual(Dual::constant(0.0))));
                    push_seg(out_segs, g, "edge".to_string(), owners);
                } else if aff2.is_axis_aligned() {
                    let c2 = aff2.apply(c);
                    let sx = aff2.m[0][0].abs() + aff2.m[0][1].abs();
                    let sy = aff2.m[1][0].abs() + aff2.m[1][1].abs();
                    let g = DualSegGeom2::EllArc {
                        c: c2,
                        a: rv * sx,
                        b: rv * sy,
                        phi: Dual::constant(0.0),
                        t0: Dual::constant(0.0),
                        t1: Dual::constant(TAU),
                        aff: DualAff2::ID,
                    };
                    out_hints.push(g.eval_u_dual(Dual::constant(0.0)));
                    out_segs.push(DualSeg2 { geom: g, role: "edge".to_string(), owners });
                } else {
                    let g = DualSegGeom2::Arc {
                        c,
                        r: rv,
                        a0: Dual::constant(0.0),
                        sweep: Dual::constant(TAU),
                        aff: DualAff2::ID,
                    };
                    out_hints.push(aff2.apply(g.eval_u_dual(Dual::constant(0.0))));
                    push_seg(out_segs, g, "edge".to_string(), owners);
                }
            }
            Op::Ellipse { center, radii, angle_deg } => {
                let (Ok(c), Ok(ab), Ok(ang)) = (
                    self.denv.eval2_dual(center, "center"),
                    self.denv.eval2_dual(radii, "radii"),
                    self.denv.eval_dual(angle_deg, "angle"),
                ) else {
                    return;
                };
                let g = DualSegGeom2::EllArc {
                    c,
                    a: ab[0],
                    b: ab[1],
                    phi: ang.to_radians(),
                    t0: Dual::constant(0.0),
                    t1: Dual::constant(TAU),
                    aff: DualAff2::ID,
                };
                out_hints.push(aff2.apply(g.eval_u_dual(Dual::constant(0.0))));
                push_seg(out_segs, g, "edge".to_string(), owners);
            }
            Op::Polygon { pts, names } => {
                let Ok(raw_pts) = pts.iter().map(|q| self.denv.eval2_dual(q, "point")).collect::<Result<Vec<_>, _>>()
                else {
                    return;
                };
                if raw_pts.len() < 2 {
                    return;
                }
                let is_open_wire = !names.is_empty() && names.len() + 1 == raw_pts.len();
                if is_open_wire {
                    for i in 0..raw_pts.len() - 1 {
                        push_seg(
                            out_segs,
                            DualSegGeom2::Line { p0: raw_pts[i], p1: raw_pts[i + 1] },
                            names[i].clone(),
                            owners.clone(),
                        );
                    }
                    out_hints.push(aff2.apply(raw_pts[0]));
                    out_hints.push(aff2.apply(raw_pts[raw_pts.len() - 1]));
                    return;
                }
                if raw_pts.len() < 3 {
                    return;
                }
                let nm: Vec<String> = if names.is_empty() {
                    (0..raw_pts.len()).map(|i| format!("e{i}")).collect()
                } else {
                    names.clone()
                };
                if nm.len() != raw_pts.len() {
                    return;
                }
                let (pts_ccw, roles_ccw) = ccw_dual_polygon(&raw_pts, &nm);
                let n = pts_ccw.len();
                for i in 0..n {
                    push_seg(
                        out_segs,
                        DualSegGeom2::Line { p0: pts_ccw[i], p1: pts_ccw[(i + 1) % n] },
                        roles_ccw[i].clone(),
                        owners.clone(),
                    );
                }
            }
            Op::Polygons { polygons, holes, .. } => {
                for ring in polygons.iter().chain(holes.iter()) {
                    let Ok(raw_pts) =
                        ring.iter().map(|q| self.denv.eval2_dual(q, "point")).collect::<Result<Vec<_>, _>>()
                    else {
                        continue;
                    };
                    if raw_pts.len() < 3 {
                        continue;
                    }
                    let nm: Vec<String> = (0..raw_pts.len()).map(|i| format!("e{i}")).collect();
                    let (pts_ccw, roles_ccw) = ccw_dual_polygon(&raw_pts, &nm);
                    let n = pts_ccw.len();
                    for i in 0..n {
                        push_seg(
                            out_segs,
                            DualSegGeom2::Line { p0: pts_ccw[i], p1: pts_ccw[(i + 1) % n] },
                            roles_ccw[i].clone(),
                            owners.clone(),
                        );
                    }
                }
            }
            Op::Contour { segs } => {
                let mut local_segs = Vec::with_capacity(segs.len());
                for (i, seg) in segs.iter().enumerate() {
                    let role = seg.role().map(str::to_string).unwrap_or_else(|| format!("e{i}"));
                    let g_opt = (|| -> Option<DualSegGeom2> {
                        match seg {
                            ContourSeg::Line { p0, p1, .. } => Some(DualSegGeom2::Line {
                                p0: self.denv.eval2_dual(p0, "contour line start").ok()?,
                                p1: self.denv.eval2_dual(p1, "contour line end").ok()?,
                            }),
                            ContourSeg::Arc { center, r, a0_deg, sweep_deg, .. } => {
                                let c = self.denv.eval2_dual(center, "contour arc center").ok()?;
                                let rv = self.denv.eval_dual(r, "contour arc radius").ok()?;
                                let a0 = self.denv.eval_dual(a0_deg, "contour arc start angle").ok()?.to_radians();
                                let sweep =
                                    self.denv.eval_dual(sweep_deg, "contour arc sweep angle").ok()?.to_radians();
                                Some(DualSegGeom2::Arc { c, r: rv, a0, sweep, aff: DualAff2::ID })
                            }
                            ContourSeg::EllArc { center, radii, angle_deg, a0_deg, sweep_deg, .. } => {
                                let c = self.denv.eval2_dual(center, "contour ell arc center").ok()?;
                                let ab = self.denv.eval2_dual(radii, "contour ell arc radii").ok()?;
                                let phi = self.denv.eval_dual(angle_deg, "contour ell arc angle").ok()?.to_radians();
                                let a0 = self.denv.eval_dual(a0_deg, "contour ell arc start angle").ok()?.to_radians();
                                let sweep =
                                    self.denv.eval_dual(sweep_deg, "contour ell arc sweep angle").ok()?.to_radians();
                                Some(DualSegGeom2::EllArc {
                                    c,
                                    a: ab[0],
                                    b: ab[1],
                                    phi,
                                    t0: a0,
                                    t1: a0 + sweep,
                                    aff: DualAff2::ID,
                                })
                            }
                            ContourSeg::QuadBezier { p0, p1, p2, .. } => Some(DualSegGeom2::QuadBezier {
                                p: [
                                    self.denv.eval2_dual(p0, "quad p0").ok()?,
                                    self.denv.eval2_dual(p1, "quad p1").ok()?,
                                    self.denv.eval2_dual(p2, "quad p2").ok()?,
                                ],
                            }),
                            ContourSeg::CubicBezier { p0, p1, p2, p3, .. } => Some(DualSegGeom2::CubicBezier {
                                p: [
                                    self.denv.eval2_dual(p0, "cubic p0").ok()?,
                                    self.denv.eval2_dual(p1, "cubic p1").ok()?,
                                    self.denv.eval2_dual(p2, "cubic p2").ok()?,
                                    self.denv.eval2_dual(p3, "cubic p3").ok()?,
                                ],
                            }),
                        }
                    })();
                    if let Some(g) = g_opt {
                        let p0 = g.eval_u_dual(Dual::constant(0.0));
                        let p1 = g.eval_u_dual(Dual::constant(1.0));
                        out_hints.push(aff2.apply(p0));
                        out_hints.push(aff2.apply(p1));
                        local_segs.push(DualSeg2 { geom: g, role, owners: owners.clone() });
                    }
                }
                orient_ccw_dual_segs(&mut local_segs);
                for s in local_segs {
                    push_seg(out_segs, s.geom, s.role, s.owners);
                }
            }
            Op::Fillet2d { target, radius, corners } => {
                let Ok(r_d) = self.denv.eval_dual(radius, "radius") else {
                    return;
                };
                let mut base = Vec::new();
                let mut base_hints = Vec::new();
                self.collect_2d_segs(*target, &DualAff2::ID, perm_axis, suffix, &owners, &mut base, &mut base_hints);
                orient_ccw_dual_segs(&mut base);
                let n = base.len();
                if n < 2 {
                    for s in base {
                        push_seg(out_segs, s.geom, s.role, s.owners);
                    }
                    return;
                }
                let mut active = vec![corners.is_empty(); n];
                for &c in corners {
                    if c < n {
                        active[c] = true;
                    }
                }
                let mut trim_end = vec![Dual::constant(0.0); n];
                let mut trim_start = vec![Dual::constant(0.0); n];
                let mut arcs: Vec<Option<DualSegGeom2>> = vec![None; n];
                for k in 0..n {
                    if !active[k] {
                        continue;
                    }
                    let ip = (k + n - 1) % n;
                    if let Some((u_end, v_start, arc_g)) = solve_fillet_corner_dual(&base[ip].geom, &base[k].geom, r_d)
                    {
                        trim_end[ip] = u_end;
                        trim_start[k] = v_start;
                        out_hints.push(aff2.apply(arc_g.eval_u_dual(Dual::constant(0.0))));
                        out_hints.push(aff2.apply(arc_g.eval_u_dual(Dual::constant(1.0))));
                        arcs[k] = Some(arc_g);
                    }
                }
                for i in 0..n {
                    if let Some(arc_g) = arcs[i].take() {
                        push_seg(out_segs, arc_g, format!("fillet_{i}"), owners.clone());
                    }
                    if let Some(trimmed) = base[i].geom.trim_u_dual(trim_start[i], Dual::constant(1.0) - trim_end[i]) {
                        push_seg(out_segs, trimmed, base[i].role.clone(), base[i].owners.clone());
                    }
                }
            }
            Op::Chamfer2d { target, dist, corners } => {
                let Ok(dist_d) = self.denv.eval_dual(dist, "dist") else {
                    return;
                };
                let mut base = Vec::new();
                let mut base_hints = Vec::new();
                self.collect_2d_segs(*target, &DualAff2::ID, perm_axis, suffix, &owners, &mut base, &mut base_hints);
                orient_ccw_dual_segs(&mut base);
                let n = base.len();
                if n < 2 {
                    for s in base {
                        push_seg(out_segs, s.geom, s.role, s.owners);
                    }
                    return;
                }
                let mut active = vec![corners.is_empty(); n];
                for &c in corners {
                    if c < n {
                        active[c] = true;
                    }
                }
                let lens: Vec<Dual> =
                    base.iter().map(|s| s.geom.arc_length_dual(Dual::constant(0.0), Dual::constant(1.0))).collect();
                let mut trim_end = vec![Dual::constant(0.0); n];
                let mut trim_start = vec![Dual::constant(0.0); n];
                let mut bevels: Vec<Option<DualSegGeom2>> = vec![None; n];
                for k in 0..n {
                    if !active[k] {
                        continue;
                    }
                    let ip = (k + n - 1) % n;
                    let tp = base[ip].geom.unit_tangent_u_dual(Dual::constant(1.0));
                    let tn = base[k].geom.unit_tangent_u_dual(Dual::constant(0.0));
                    if dual_cross2(tp, tn).val.abs() <= 1e-10 && dual_dot2(tp, tn).val > 0.0 {
                        continue;
                    }
                    let u_prev = base[ip].geom.invert_arc_length_dual(lens[ip] - dist_d);
                    let u_next = base[k].geom.invert_arc_length_dual(dist_d);
                    let p0 = base[ip].geom.eval_u_dual(u_prev);
                    let p1 = base[k].geom.eval_u_dual(u_next);
                    out_hints.push(aff2.apply(p0));
                    out_hints.push(aff2.apply(p1));
                    trim_end[ip] = Dual::constant(1.0) - u_prev;
                    trim_start[k] = u_next;
                    bevels[k] = Some(DualSegGeom2::Line { p0, p1 });
                }
                for i in 0..n {
                    if let Some(bev) = bevels[i].take() {
                        push_seg(out_segs, bev, format!("chamfer_{i}"), owners.clone());
                    }
                    if let Some(trimmed) = base[i].geom.trim_u_dual(trim_start[i], Dual::constant(1.0) - trim_end[i]) {
                        push_seg(out_segs, trimmed, base[i].role.clone(), base[i].owners.clone());
                    }
                }
            }
            Op::Offset2d { target, delta, join } => {
                let Ok(delta_d) = self.denv.eval_dual(delta, "delta") else {
                    return;
                };
                let mut base = Vec::new();
                let mut base_hints = Vec::new();
                self.collect_2d_segs(*target, &DualAff2::ID, perm_axis, suffix, &owners, &mut base, &mut base_hints);
                orient_ccw_dual_segs(&mut base);
                if delta_d.val == 0.0 && delta_d.deriv == 0.0 {
                    for s in base {
                        push_seg(out_segs, s.geom, s.role, s.owners);
                    }
                    return;
                }
                // Analytic fast path: single circle
                if base.len() == 1 {
                    if let DualSegGeom2::Arc { c, r, a0, sweep, aff } = &base[0].geom {
                        if aff.is_similarity().is_some() && sweep.val.abs() >= TAU - 1e-12 {
                            let sgn = Dual::constant(if sweep.val >= 0.0 { 1.0 } else { -1.0 });
                            let g = DualSegGeom2::Arc {
                                c: *c,
                                r: *r + delta_d * sgn,
                                a0: *a0,
                                sweep: *sweep,
                                aff: DualAff2::ID,
                            };
                            push_seg(out_segs, g, base[0].role.clone(), owners);
                            return;
                        }
                    }
                }
                let n = base.len();
                let n_out = |t: [Dual; 2]| [t[1], -t[0]];
                struct OffSpan {
                    t0: [Dual; 2],
                    t1: [Dual; 2],
                    v_end: [Dual; 2],
                    q0: [Dual; 2],
                    q1: [Dual; 2],
                }
                let mut spans = Vec::with_capacity(n);
                for s in &base {
                    let v0 = s.geom.eval_u_dual(Dual::constant(0.0));
                    let v1 = s.geom.eval_u_dual(Dual::constant(1.0));
                    let t0 = s.geom.unit_tangent_u_dual(Dual::constant(0.0));
                    let t1 = s.geom.unit_tangent_u_dual(Dual::constant(1.0));
                    let n0 = n_out(t0);
                    let n1 = n_out(t1);
                    let q0 = [v0[0] + delta_d * n0[0], v0[1] + delta_d * n0[1]];
                    let q1 = [v1[0] + delta_d * n1[0], v1[1] + delta_d * n1[1]];
                    match &s.geom {
                        DualSegGeom2::Line { .. } => {
                            push_seg(out_segs, DualSegGeom2::Line { p0: q0, p1: q1 }, s.role.clone(), owners.clone());
                        }
                        DualSegGeom2::Arc { c, r, a0, sweep, aff } => {
                            let r_off = if sweep.val >= 0.0 { *r + delta_d } else { *r - delta_d };
                            if r_off.val > 0.0 {
                                push_seg(
                                    out_segs,
                                    DualSegGeom2::Arc { c: *c, r: r_off, a0: *a0, sweep: *sweep, aff: *aff },
                                    s.role.clone(),
                                    owners.clone(),
                                );
                            }
                        }
                        other => {
                            let og = DualSegGeom2::OffsetCurve { base: Box::new(other.clone()), delta: delta_d };
                            push_seg(out_segs, og, s.role.clone(), owners.clone());
                        }
                    }
                    spans.push(OffSpan { t0, t1, v_end: v1, q0, q1 });
                }
                for i in 0..n {
                    if n == 1 && matches!(base[0].geom, DualSegGeom2::EllArc { .. }) {
                        continue;
                    }
                    let j = (i + 1) % n;
                    let q0 = spans[i].q1;
                    let q1 = spans[j].q0;
                    if (q0[0].val - q1[0].val).hypot(q0[1].val - q1[1].val) <= 1e-12 {
                        continue;
                    }
                    let t0 = spans[i].t1;
                    let t1 = spans[j].t0;
                    let tc = dual_cross2(t0, t1);
                    if delta_d.val * tc.val > 1e-10 {
                        match join {
                            OffsetJoin::Round => {
                                let vtx = spans[i].v_end;
                                let a0 = (q0[1] - vtx[1]).atan2(q0[0] - vtx[0]);
                                let a1 = (q1[1] - vtx[1]).atan2(q1[0] - vtx[0]);
                                let sweep = dual_arc_sweep(a0, a1, tc.val >= 0.0);
                                let r_abs = if delta_d.val >= 0.0 { delta_d } else { -delta_d };
                                let arc_g = DualSegGeom2::Arc { c: vtx, r: r_abs, a0, sweep, aff: DualAff2::ID };
                                out_hints.push(aff2.apply(q0));
                                out_hints.push(aff2.apply(q1));
                                push_seg(out_segs, arc_g, format!("join_{j}"), owners.clone());
                            }
                            OffsetJoin::Bevel => {
                                push_seg(
                                    out_segs,
                                    DualSegGeom2::Line { p0: q0, p1: q1 },
                                    format!("join_{j}"),
                                    owners.clone(),
                                );
                            }
                            OffsetJoin::Miter => {
                                if tc.val.abs() > 1e-10 {
                                    let s_par = dual_cross2([q1[0] - q0[0], q1[1] - q0[1]], t1) / tc;
                                    let m = [q0[0] + t0[0] * s_par, q0[1] + t0[1] * s_par];
                                    push_seg(
                                        out_segs,
                                        DualSegGeom2::Line { p0: q0, p1: m },
                                        format!("miter_{j}_0"),
                                        owners.clone(),
                                    );
                                    push_seg(
                                        out_segs,
                                        DualSegGeom2::Line { p0: m, p1: q1 },
                                        format!("miter_{j}_1"),
                                        owners.clone(),
                                    );
                                } else {
                                    push_seg(
                                        out_segs,
                                        DualSegGeom2::Line { p0: q0, p1: q1 },
                                        format!("join_{j}"),
                                        owners.clone(),
                                    );
                                }
                            }
                        }
                    } else {
                        push_seg(out_segs, DualSegGeom2::Line { p0: q0, p1: q1 }, format!("fold_{j}"), owners.clone());
                    }
                }
            }
            Op::Transform { input, steps } => {
                let mut t = DualAff2::ID;
                for s in steps {
                    let Some(st) = self.step_aff2(s, perm_axis) else {
                        return;
                    };
                    t = st.after(&t);
                }
                let next = aff2.after(&t);
                self.collect_2d_segs(*input, &next, perm_axis, suffix, extra_owners, out_segs, out_hints);
            }
            Op::Pattern { input, kind, n } => {
                let Ok(nn_d) = self.denv.eval_dual(n, "count") else {
                    return;
                };
                let nn = nn_d.val.round() as usize;
                if nn == 0 || nn > 100_000 {
                    return;
                }
                let pm = axis_perm(perm_axis);
                let (u, v, w) = (pm[0], pm[1], pm[2]);
                for i in 0..nn {
                    let t = match kind {
                        PatternKind::Linear { step } => {
                            let (Ok(sx), Ok(sy)) =
                                (self.denv.eval_dual(&step[u], "step u"), self.denv.eval_dual(&step[v], "step v"))
                            else {
                                return;
                            };
                            let k = Dual::constant(i as f64);
                            DualAff2::translate([sx * k, sy * k])
                        }
                        PatternKind::Polar { center, total_deg, .. } => {
                            let (Ok(cx2), Ok(cy2), Ok(tot)) = (
                                self.denv.eval_dual(&center[u], "c u"),
                                self.denv.eval_dual(&center[v], "c v"),
                                self.denv.eval_dual(total_deg, "angle"),
                            ) else {
                                return;
                            };
                            let ang = (tot * Dual::constant((i as f64) / (nn as f64))).to_radians()
                                * Dual::constant(axis_handedness(w));
                            DualAff2::rotate(ang, [cx2, cy2])
                        }
                    };
                    let next = aff2.after(&t);
                    self.collect_2d_segs(
                        *input,
                        &next,
                        perm_axis,
                        &format!("{suffix}[{i}]"),
                        extra_owners,
                        out_segs,
                        out_hints,
                    );
                }
            }
            Op::Union { ids } | Op::Intersect { ids } => {
                for &child in ids {
                    self.collect_2d_segs(child, aff2, perm_axis, suffix, extra_owners, out_segs, out_hints);
                }
            }
            Op::Difference { a, b } => {
                self.collect_2d_segs(*a, aff2, perm_axis, suffix, extra_owners, out_segs, out_hints);
                for &child in b {
                    self.collect_2d_segs(child, aff2, perm_axis, suffix, extra_owners, out_segs, out_hints);
                }
            }
            Op::Imprint { target, tool } | Op::Split { target, tool } => {
                self.collect_2d_segs(*target, aff2, perm_axis, suffix, extra_owners, out_segs, out_hints);
                self.collect_2d_segs(*tool, aff2, perm_axis, suffix, extra_owners, out_segs, out_hints);
            }
            Op::Sheet { input, .. } => {
                self.collect_2d_segs(*input, aff2, perm_axis, suffix, extra_owners, out_segs, out_hints);
            }
            _ => {}
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_2d_segs_extruded(
        &mut self,
        segs: &[DualSeg2],
        hints_2d: &[[Dual; 2]],
        world_aff: &DualAff3,
        axis: usize,
        zlo: Dual,
        zhi: Dual,
        taper_rad: Dual,
        role_override: Option<&str>,
        is_2d_flat: bool,
    ) {
        let leaf_aff = world_aff.after(&DualAff3::from_axis_perm(axis));
        if !is_2d_flat && !segs.is_empty() {
            // Emit bottom & top planar caps using an interior point from segment 0
            let p_cap = segs[0].geom.eval_u_dual(Dual::constant(0.0));
            let bot_role = role_override.map_or_else(|| cap_role(axis, false), str::to_string);
            let top_role = role_override.map_or_else(|| cap_role(axis, true), str::to_string);
            self.push(
                segs[0].owners.clone(),
                bot_role,
                SurfaceVelocity::plane_from_local(
                    &leaf_aff,
                    [p_cap[0], p_cap[1], zlo],
                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                ),
            );
            self.push(
                segs[0].owners.clone(),
                top_role,
                SurfaceVelocity::plane_from_local(
                    &leaf_aff,
                    [p_cap[0], p_cap[1], zhi],
                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                ),
            );
        }

        // Lift 2D tangent corner hints AND transformed segment endpoints
        let zero = Dual::constant(0.0);
        let one = Dual::constant(1.0);
        for h2 in hints_2d {
            if is_2d_flat {
                self.push_hint3(leaf_aff.apply([h2[0], h2[1], zero]));
            } else {
                self.push_hint3(leaf_aff.apply([h2[0], h2[1], zlo]));
                self.push_hint3(leaf_aff.apply([h2[0], h2[1], zhi]));
            }
        }
        for s in segs {
            for u_end in [zero, one] {
                let pt = s.geom.eval_u_dual(u_end);
                if is_2d_flat {
                    self.push_hint3(leaf_aff.apply([pt[0], pt[1], zero]));
                } else {
                    self.push_hint3(leaf_aff.apply([pt[0], pt[1], zlo]));
                    self.push_hint3(leaf_aff.apply([pt[0], pt[1], zhi]));
                }
            }
        }

        let (sin_a, cos_a) = taper_rad.sin_cos();
        for s in segs {
            let rname = if is_2d_flat {
                s.role.clone()
            } else {
                role_override.map_or_else(|| format!("side:{}", s.role), str::to_string)
            };
            match &s.geom {
                DualSegGeom2::Line { p0, p1 } => {
                    let dx = p1[0] - p0[0];
                    let dy = p1[1] - p0[1];
                    let len = dx.hypot(dy);
                    if len.val <= 1e-30 {
                        continue;
                    }
                    let n2x = dy / len;
                    let n2y = -dx / len;
                    let n_loc = [cos_a * n2x, cos_a * n2y, sin_a];
                    self.push(
                        s.owners.clone(),
                        rname,
                        SurfaceVelocity::plane_from_local(&leaf_aff, [p0[0], p0[1], zlo], n_loc),
                    );
                }
                DualSegGeom2::Arc { c, r, a0, sweep, aff } if taper_rad.val == 0.0 && taper_rad.deriv == 0.0 => {
                    let c_aff = leaf_aff
                        .after(&DualAff3::from_aff2_xy(aff.m, aff.t))
                        .after(&DualAff3::translate([c[0], c[1], zero]));
                    if let Some(inv_pose) = c_aff.inverse() {
                        self.push(s.owners.clone(), rname, SurfaceVelocity::Cylinder { inv_pose, rx: *r, ry: *r });
                    }
                    if let Some((wall, _, aff2)) = s.geom.wall_2d_with_aff() {
                        let total_aff = leaf_aff.after(&DualAff3::from_aff2_xy(aff2.m, aff2.t));
                        let (ze0, ze1) =
                            if is_2d_flat { (Dual::constant(-1.0), Dual::constant(1.0)) } else { (zlo, zhi) };
                        if let Some(es) = DualExtrude3::new(total_aff, wall, ze0, ze1, taper_rad, false) {
                            self.curve_dp_hints.push(Arc::new(es));
                        }
                    }
                    let _ = (a0, sweep);
                }
                DualSegGeom2::Arc { c, r, a0: _, sweep: _, aff } if aff.is_similarity().is_some() => {
                    let (sc, _) = aff.is_similarity().unwrap();
                    let off = (zhi - zlo) * taper_rad.tan();
                    let c_aff = leaf_aff
                        .after(&DualAff3::from_aff2_xy(aff.m, aff.t))
                        .after(&DualAff3::translate([c[0], c[1], zlo]));
                    if let Some(inv_pose) = c_aff.inverse() {
                        let r0_s = *r * sc;
                        let r1_s = r0_s - off;
                        self.push(
                            s.owners.clone(),
                            rname,
                            SurfaceVelocity::Cone { inv_pose, r0: r0_s, r1: r1_s, h: zhi - zlo },
                        );
                    }
                    if let Some((wall, _, aff2)) = s.geom.wall_2d_with_aff() {
                        let total_aff = leaf_aff.after(&DualAff3::from_aff2_xy(aff2.m, aff2.t));
                        let (ze0, ze1) =
                            if is_2d_flat { (Dual::constant(-1.0), Dual::constant(1.0)) } else { (zlo, zhi) };
                        if let Some(es) = DualExtrude3::new(total_aff, wall, ze0, ze1, taper_rad, false) {
                            self.curve_dp_hints.push(Arc::new(es));
                        }
                    }
                }
                DualSegGeom2::EllArc { c, a, b, phi, aff, .. } if taper_rad.val == 0.0 && taper_rad.deriv == 0.0 => {
                    let ell_aff = leaf_aff
                        .after(&DualAff3::from_aff2_xy(aff.m, aff.t))
                        .after(&DualAff3::translate([c[0], c[1], zero]))
                        .after(&DualAff3::rotation([0.0, 0.0, 1.0], *phi, [zero; 3]));
                    if let Some(inv_pose) = ell_aff.inverse() {
                        self.push(s.owners.clone(), rname, SurfaceVelocity::Cylinder { inv_pose, rx: *a, ry: *b });
                    }
                    if let Some((wall, _, aff2)) = s.geom.wall_2d_with_aff() {
                        let total_aff = leaf_aff.after(&DualAff3::from_aff2_xy(aff2.m, aff2.t));
                        let (ze0, ze1) =
                            if is_2d_flat { (Dual::constant(-1.0), Dual::constant(1.0)) } else { (zlo, zhi) };
                        if let Some(es) = DualExtrude3::new(total_aff, wall, ze0, ze1, taper_rad, false) {
                            self.curve_dp_hints.push(Arc::new(es));
                        }
                    }
                }
                DualSegGeom2::OffsetCurve { base, delta } => {
                    if let Some((wall, t_range, aff2)) = base.wall_2d_with_aff() {
                        let total_aff = leaf_aff.after(&DualAff3::from_aff2_xy(aff2.m, aff2.t));
                        if let Some(os) = DualOffsetWallSurface3::new(total_aff, wall, t_range, *delta, zlo, taper_rad)
                        {
                            let arc_os: Arc<dyn Surface3Dual> = Arc::new(os);
                            self.curve_dp_hints.push(Arc::clone(&arc_os));
                            self.push(s.owners.clone(), rname, SurfaceVelocity::DualSurface(arc_os));
                        }
                    }
                }
                other => {
                    if let Some((wall, _, aff2)) = other.wall_2d_with_aff() {
                        let total_aff = leaf_aff.after(&DualAff3::from_aff2_xy(aff2.m, aff2.t));
                        let (ze0, ze1) =
                            if is_2d_flat { (Dual::constant(-1.0), Dual::constant(1.0)) } else { (zlo, zhi) };
                        if let Some(es) = DualExtrude3::new(total_aff, wall, ze0, ze1, taper_rad, false) {
                            let arc_es: Arc<dyn Surface3Dual> = Arc::new(es);
                            if !matches!(other, DualSegGeom2::Line { .. }) {
                                self.curve_dp_hints.push(Arc::clone(&arc_es));
                            }
                            self.push(s.owners.clone(), rname, SurfaceVelocity::DualSurface(arc_es));
                        }
                    }
                }
            }
        }
    }

    fn collect_feature(&mut self, id: FeatureId, aff: &DualAff3, suffix: &str) {
        let Some(&fi) = self.index.get(&id) else {
            return;
        };
        let f = &self.list.features[fi];
        if f.suppressed || self.depth > 256 {
            return;
        }
        self.depth += 1;
        self.collect_op(f, aff, suffix);
        self.depth -= 1;
    }

    fn collect_cad3_chamfer(
        &mut self,
        f: &Feature,
        target: FeatureId,
        edges: &Selector,
        dist: &Expr,
        aff: &DualAff3,
        inst_name: &str,
    ) {
        let Ok(dist_d) = self.denv.eval_dual(dist, "dist") else {
            return;
        };
        let Ok(plan) = analyze_chamfer_plan(self.list, f, target, edges, dist_d.val, &self.denv.env) else {
            return;
        };
        let tvel = eval_surface_velocity_map(&plan.ev, self.param);
        let owners = vec![(f.id, inst_name.to_string())];
        let plane_aligned = |fid: u32, p_primal: &Plane3| -> Option<DualPlane3> {
            let SurfaceVelocity::Plane { n, d } = *tvel.get(&fid)? else { return None };
            let s = Dual::constant(if dot3([n[0].val, n[1].val, n[2].val], p_primal.n) >= 0.0 { 1.0 } else { -1.0 });
            Some(DualPlane3 { n: [n[0] * s, n[1] * s, n[2] * s], d: d * s })
        };
        let solve_end_pt = |v_plc: u32,
                            fa: u32,
                            fb: u32,
                            pa_d: &DualPlane3,
                            pb_d: &DualPlane3,
                            p_fallback: V3,
                            sign_dir: f64,
                            t_hat_p: V3|
         -> [Dual; 3] {
            if let Some(inc) = plan.vert_edges.get(&v_plc) {
                for &oe in inc {
                    for &fc in &plan.brep.edges3[oe as usize].faces {
                        if fc != fa && fc != fb {
                            if let Some(pc_p) = plan.brep.faces[fc as usize].surface.as_any().downcast_ref::<Plane3>() {
                                if dot3(pc_p.n, mul3(t_hat_p, sign_dir)).abs() > 1e-4 {
                                    if let Some(pc_d) = plane_aligned(fc, pc_p) {
                                        if let Some(pt) =
                                            solve_3_planes_dual((pa_d.n, pa_d.d), (pb_d.n, pb_d.d), (pc_d.n, pc_d.d))
                                        {
                                            return pt;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            [Dual::constant(p_fallback[0]), Dual::constant(p_fallback[1]), Dual::constant(p_fallback[2])]
        };

        for sp in &plan.specs {
            let (Some(pa_d), Some(pb_d)) = (plane_aligned(sp.fa, &sp.pa), plane_aligned(sp.fb, &sp.pb)) else {
                continue;
            };
            let t_hat_p = unit3(sub3(sp.p1, sp.p0));
            let p0_d = solve_end_pt(sp.v0_plc, sp.fa, sp.fb, &pa_d, &pb_d, sp.p0, -1.0, t_hat_p);
            let p1_d = solve_end_pt(sp.v1_plc, sp.fa, sp.fb, &pa_d, &pb_d, sp.p1, 1.0, t_hat_p);
            let edge_dir = dual_unit3([p1_d[0] - p0_d[0], p1_d[1] - p0_d[1], p1_d[2] - p0_d[2]]);
            let fa_dir = [
                edge_dir[0] * Dual::constant(sp.fa_dir_sign),
                edge_dir[1] * Dual::constant(sp.fa_dir_sign),
                edge_dir[2] * Dual::constant(sp.fa_dir_sign),
            ];
            let in_a_d = dual_unit3(dual_cross3(pa_d.n, fa_dir));
            let bev_n_d = dual_unit3([pa_d.n[0] + pb_d.n[0], pa_d.n[1] + pb_d.n[1], pa_d.n[2] + pb_d.n[2]]);
            let bev_pt_d = [p0_d[0] + in_a_d[0] * dist_d, p0_d[1] + in_a_d[1] * dist_d, p0_d[2] + in_a_d[2] * dist_d];
            self.push(owners.clone(), "chamfer".to_string(), SurfaceVelocity::plane_from_local(aff, bev_pt_d, bev_n_d));
        }
    }

    fn collect_cad3_fillet(
        &mut self,
        f: &Feature,
        target: FeatureId,
        edges: &Selector,
        radius: &Expr,
        aff: &DualAff3,
        inst_name: &str,
    ) {
        let Ok(r_d) = self.denv.eval_dual(radius, "radius") else {
            return;
        };
        let Ok(plan) = analyze_fillet_plan(self.list, f, target, edges, r_d.val, &self.denv.env) else {
            return;
        };
        let tvel = eval_surface_velocity_map(&plan.ev, self.param);
        let owners = vec![(f.id, inst_name.to_string())];

        // Clone retained parent face laws under `f.id` so tier-0 provenance matches cleanly.
        for (fi, law) in &tvel {
            let role = plan.brep.faces[*fi as usize].role.clone();
            let mapped = transform_surface_velocity(law, aff);
            self.push(owners.clone(), role, mapped);
        }

        let plane_aligned = |fid: u32| -> Option<DualPlane3> {
            let p_primal = plan.brep.faces[fid as usize].surface.as_any().downcast_ref::<Plane3>()?;
            let SurfaceVelocity::Plane { n, d } = *tvel.get(&fid)? else { return None };
            let s = Dual::constant(if dot3([n[0].val, n[1].val, n[2].val], p_primal.n) >= 0.0 { 1.0 } else { -1.0 });
            Some(DualPlane3 { n: [n[0] * s, n[1] * s, n[2] * s], d: d * s })
        };

        let solve_end_pt =
            |v_plc: u32, fa: u32, fb: u32, pa_d: &DualPlane3, pb_d: &DualPlane3, p_fallback: V3| -> [Dual; 3] {
                if let Some(inc) = plan.vert_edges.get(&v_plc) {
                    for &oe in inc {
                        for &fc in &plan.brep.edges3[oe as usize].faces {
                            if fc != fa && fc != fb {
                                if let Some(pc_d) = plane_aligned(fc) {
                                    if let Some(pt) =
                                        solve_3_planes_dual((pa_d.n, pa_d.d), (pb_d.n, pb_d.d), (pc_d.n, pc_d.d))
                                    {
                                        return pt;
                                    }
                                }
                            }
                        }
                    }
                }
                [Dual::constant(p_fallback[0]), Dual::constant(p_fallback[1]), Dual::constant(p_fallback[2])]
            };

        // 1. CornerSphere (`Sphere3`) + exact 3-tangency hints
        let mut cs_centers_d: BTreeMap<u32, ([Dual; 3], [DualPlane3; 3])> = BTreeMap::new();
        for (&v_plc, cs) in &plan.corner_spheres {
            let (Some(p0), Some(p1), Some(p2)) =
                (plane_aligned(cs.faces[0]), plane_aligned(cs.faces[1]), plane_aligned(cs.faces[2]))
            else {
                continue;
            };
            let Some(center_d) = solve_3_planes_dual((p0.n, p0.d - r_d), (p1.n, p1.d - r_d), (p2.n, p2.d - r_d)) else {
                continue;
            };
            if let Some(inv_pose) = aff.inverse() {
                self.push(
                    owners.clone(),
                    "corner".to_string(),
                    SurfaceVelocity::Sphere { inv_pose, c: center_d, r: r_d },
                );
            }
            for pd in [&p0, &p1, &p2] {
                let pt = [center_d[0] + pd.n[0] * r_d, center_d[1] + pd.n[1] * r_d, center_d[2] + pd.n[2] * r_d];
                self.push_hint3(aff.apply(pt));
            }
            cs_centers_d.insert(v_plc, (center_d, [p0, p1, p2]));
        }

        // 2. CornerMiter hints
        let mut miter_d: BTreeMap<u32, ([Dual; 3], [Dual; 3])> = BTreeMap::new();
        for &v_plc in plan.corner_miters.keys() {
            let inc = plan.vert_edges.get(&v_plc).cloned().unwrap_or_default();
            let sel_at_v: Vec<u32> = inc.iter().copied().filter(|id| plan.linear_specs.contains_key(id)).collect();
            if sel_at_v.len() == 2 {
                let s1 = &plan.linear_specs[&sel_at_v[0]];
                let s2 = &plan.linear_specs[&sel_at_v[1]];
                let f_com = if s1.fa == s2.fa || s1.fa == s2.fb { s1.fa } else { s1.fb };
                let f_s1 = if s1.fa == f_com { s1.fb } else { s1.fa };
                let f_s2 = if s2.fa == f_com { s2.fb } else { s2.fa };
                if let (Some(pc), Some(ps1), Some(ps2)) =
                    (plane_aligned(f_com), plane_aligned(f_s1), plane_aligned(f_s2))
                {
                    if let Some(cv_d) =
                        solve_3_planes_dual((pc.n, pc.d - r_d), (ps1.n, ps1.d - r_d), (ps2.n, ps2.d - r_d))
                    {
                        let pa1 = plane_aligned(s1.fa).unwrap();
                        let pb1 = plane_aligned(s1.fb).unwrap();
                        let e1_0 = solve_end_pt(s1.v0, s1.fa, s1.fb, &pa1, &pb1, s1.p0);
                        let e1_1 = solve_end_pt(s1.v1, s1.fa, s1.fb, &pa1, &pb1, s1.p1);
                        let u1 = dual_unit3(if s1.v0 == v_plc {
                            [e1_1[0] - e1_0[0], e1_1[1] - e1_0[1], e1_1[2] - e1_0[2]]
                        } else {
                            [e1_0[0] - e1_1[0], e1_0[1] - e1_1[1], e1_0[2] - e1_1[2]]
                        });
                        let pa2 = plane_aligned(s2.fa).unwrap();
                        let pb2 = plane_aligned(s2.fb).unwrap();
                        let e2_0 = solve_end_pt(s2.v0, s2.fa, s2.fb, &pa2, &pb2, s2.p0);
                        let e2_1 = solve_end_pt(s2.v1, s2.fa, s2.fb, &pa2, &pb2, s2.p1);
                        let u2 = dual_unit3(if s2.v0 == v_plc {
                            [e2_1[0] - e2_0[0], e2_1[1] - e2_0[1], e2_1[2] - e2_0[2]]
                        } else {
                            [e2_0[0] - e2_1[0], e2_0[1] - e2_1[1], e2_0[2] - e2_1[2]]
                        });
                        let m_hat = dual_unit3([u1[0] - u2[0], u1[1] - u2[1], u1[2] - u2[2]]);
                        let p_com_pt = [cv_d[0] + pc.n[0] * r_d, cv_d[1] + pc.n[1] * r_d, cv_d[2] + pc.n[2] * r_d];
                        self.push_hint3(aff.apply(p_com_pt));
                        let denom1 = dual_dot3(u1, m_hat);
                        if denom1.val.abs() > 1e-12 {
                            let s_end1 = (-r_d * dual_dot3(ps1.n, m_hat)) / denom1;
                            let p_e3 = [
                                cv_d[0] + u1[0] * s_end1 + ps1.n[0] * r_d,
                                cv_d[1] + u1[1] * s_end1 + ps1.n[1] * r_d,
                                cv_d[2] + u1[2] * s_end1 + ps1.n[2] * r_d,
                            ];
                            self.push_hint3(aff.apply(p_e3));
                        }
                        miter_d.insert(v_plc, (cv_d, m_hat));
                    }
                }
            }
        }

        // 3. LinearEdgeSpec (`Cylinder3`) + seam endpoint hints
        for sp in plan.linear_specs.values() {
            let (Some(pa_d), Some(pb_d)) = (plane_aligned(sp.fa), plane_aligned(sp.fb)) else {
                continue;
            };
            let p0_d = solve_end_pt(sp.v0, sp.fa, sp.fb, &pa_d, &pb_d, sp.p0);
            let p1_d = solve_end_pt(sp.v1, sp.fa, sp.fb, &pa_d, &pb_d, sp.p1);
            let t_hat_d = dual_unit3([p1_d[0] - p0_d[0], p1_d[1] - p0_d[1], p1_d[2] - p0_d[2]]);
            let fa_dir_d = [
                t_hat_d[0] * Dual::constant(sp.fa_dir_sign),
                t_hat_d[1] * Dual::constant(sp.fa_dir_sign),
                t_hat_d[2] * Dual::constant(sp.fa_dir_sign),
            ];
            let in_a_d = dual_unit3(dual_cross3(pa_d.n, fa_dir_d));
            let s_conv = Dual::constant(if sp.concave { -1.0 } else { 1.0 });
            let c_dot_raw = dual_dot3(pa_d.n, pb_d.n);
            let c_dot_d = Dual { val: c_dot_raw.val.clamp(-1.0 + 1e-12, 1.0 - 1e-12), deriv: c_dot_raw.deriv };
            let setback_d = r_d * ((Dual::constant(1.0) - c_dot_d) / (Dual::constant(1.0) + c_dot_d)).sqrt();
            let c0_d = [
                p0_d[0] - pa_d.n[0] * (s_conv * r_d) + in_a_d[0] * setback_d,
                p0_d[1] - pa_d.n[1] * (s_conv * r_d) + in_a_d[1] * setback_d,
                p0_d[2] - pa_d.n[2] * (s_conv * r_d) + in_a_d[2] * setback_d,
            ];
            let w_start = [pa_d.n[0] * s_conv, pa_d.n[1] * s_conv, pa_d.n[2] * s_conv];
            let w_end = [pb_d.n[0] * s_conv, pb_d.n[1] * s_conv, pb_d.n[2] * s_conv];
            let e0_d = dual_unit3(w_start);
            let e2_d = t_hat_d;
            let e1_d = dual_unit3(dual_cross3(e2_d, e0_d));
            let cyl_pose = aff.after(&DualAff3::from_frame(c0_d, e0_d, e1_d, e2_d));
            if let Some(inv_pose) = cyl_pose.inverse() {
                self.push(
                    owners.clone(),
                    "fillet".to_string(),
                    SurfaceVelocity::Cylinder { inv_pose, rx: r_d, ry: r_d },
                );
            }
            for (v_plc, cap_face) in [(sp.v0, sp.cap0_face), (sp.v1, sp.cap1_face)] {
                for w in [w_start, w_end] {
                    let s_end = if let Some((cs_c, _)) = cs_centers_d.get(&v_plc) {
                        dual_dot3([cs_c[0] - c0_d[0], cs_c[1] - c0_d[1], cs_c[2] - c0_d[2]], t_hat_d)
                    } else if let Some((cv_d, m_hat_d)) = miter_d.get(&v_plc) {
                        let denom = dual_dot3(t_hat_d, *m_hat_d);
                        if denom.val.abs() > 1e-9 {
                            dual_dot3(
                                [
                                    cv_d[0] - c0_d[0] - w[0] * r_d,
                                    cv_d[1] - c0_d[1] - w[1] * r_d,
                                    cv_d[2] - c0_d[2] - w[2] * r_d,
                                ],
                                *m_hat_d,
                            ) / denom
                        } else {
                            continue;
                        }
                    } else if let Some(fc) = cap_face {
                        if let Some(pc_d) = plane_aligned(fc) {
                            let denom = dual_dot3(pc_d.n, t_hat_d);
                            if denom.val.abs() > 1e-6 {
                                let p_on = [c0_d[0] + w[0] * r_d, c0_d[1] + w[1] * r_d, c0_d[2] + w[2] * r_d];
                                (pc_d.d - dual_dot3(pc_d.n, p_on)) / denom
                            } else {
                                continue;
                            }
                        } else {
                            continue;
                        }
                    } else {
                        continue;
                    };
                    let pt = [
                        c0_d[0] + t_hat_d[0] * s_end + w[0] * r_d,
                        c0_d[1] + t_hat_d[1] * s_end + w[1] * r_d,
                        c0_d[2] + t_hat_d[2] * s_end + w[2] * r_d,
                    ];
                    self.push_hint3(aff.apply(pt));
                }
            }
        }

        // 4. RimSpec (`Torus3`) + plane/cyl circular rim seam hints
        for rim in plan.sel_rims.values() {
            let Some(pl_d) = plane_aligned(rim.f_plane) else { continue };
            let Some(SurfaceVelocity::Cylinder { inv_pose: cyl_inv_d, rx, ry }) = tvel.get(&rim.f_cyl) else {
                continue;
            };
            let Some(cyl_pose_d) = cyl_inv_d.inverse() else { continue };
            let c_cyl_d = cyl_pose_d.apply([Dual::constant(0.0); 3]);
            let ax_raw = cyl_pose_d.apply_dir([Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)]);
            let a_dir_sgn =
                Dual::constant(if dot3([ax_raw[0].val, ax_raw[1].val, ax_raw[2].val], rim.cyl.pose.axes[2]) >= 0.0 {
                    1.0
                } else {
                    -1.0
                });
            let a_hat_d = dual_unit3([ax_raw[0] * a_dir_sgn, ax_raw[1] * a_dir_sgn, ax_raw[2] * a_dir_sgn]);
            let cyl_scale_d =
                dual_norm3(cyl_pose_d.apply_dir([Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)]));
            let r_cyl_d = Dual::constant(0.5) * (*rx + *ry) * cyl_scale_d;

            let denom = dual_dot3(pl_d.n, a_hat_d);
            if denom.val.abs() <= 1e-9 {
                continue;
            }
            let t_hit = (pl_d.d - dual_dot3(pl_d.n, c_cyl_d)) / denom;
            let rim_center_d =
                [c_cyl_d[0] + a_hat_d[0] * t_hit, c_cyl_d[1] + a_hat_d[1] * t_hit, c_cyl_d[2] + a_hat_d[2] * t_hit];
            let e2_d = pl_d.n;
            let pu_cst =
                [Dual::constant(rim.plane.u[0]), Dual::constant(rim.plane.u[1]), Dual::constant(rim.plane.u[2])];
            let u_proj = dual_dot3(pu_cst, e2_d);
            let e0_d =
                dual_unit3([pu_cst[0] - e2_d[0] * u_proj, pu_cst[1] - e2_d[1] * u_proj, pu_cst[2] - e2_d[2] * u_proj]);
            let e1_d = dual_unit3(dual_cross3(e2_d, e0_d));
            let r_maj_d = if rim.shrink_rad { r_cyl_d - r_d } else { r_cyl_d + r_d };
            let z_c_rel_d = if rim.cyl_above_plane { r_d } else { -r_d };
            let torus_center_d = [
                rim_center_d[0] + e2_d[0] * z_c_rel_d,
                rim_center_d[1] + e2_d[1] * z_c_rel_d,
                rim_center_d[2] + e2_d[2] * z_c_rel_d,
            ];
            let torus_pose = aff.after(&DualAff3::from_frame(torus_center_d, e0_d, e1_d, e2_d));
            if let Some(inv_pose) = torus_pose.inverse() {
                self.push(
                    owners.clone(),
                    "fillet".to_string(),
                    SurfaceVelocity::Torus { inv_pose, major: r_maj_d, minor: r_d },
                );
            }
            let u_w = aff.apply_dir(e0_d);
            let v_w = aff.apply_dir(e1_d);
            let scale_aff = dual_norm3(aff.apply_dir([Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)]));
            // Circular rim seams: Plane-Torus seam (radius r_maj) & Cylinder-Torus seam (radius r_cyl)
            self.push_circle_hint(aff.apply(rim_center_d), dual_unit3(u_w), dual_unit3(v_w), r_maj_d * scale_aff);
            self.push_circle_hint(aff.apply(torus_center_d), dual_unit3(u_w), dual_unit3(v_w), r_cyl_d * scale_aff);
        }
    }

    fn collect_cad3_shell(
        &mut self,
        f: &Feature,
        target: FeatureId,
        thickness: &Expr,
        open_faces: Option<&Selector>,
        aff: &DualAff3,
        inst_name: &str,
    ) {
        let Ok(t_world_d) = self.denv.eval_dual(thickness, "thickness") else {
            return;
        };
        let ctx = format!("Shell '{}'", f.name);
        let Ok((base_pose, base_shape, _base_fid, _base_name)) =
            extract_shellable_base(self.list, target, &self.denv.env, &ctx)
        else {
            return;
        };
        let Ok(open_planes) = shell_open_planes(self.list, target, open_faces, &base_pose, &self.denv.env, &ctx) else {
            return;
        };

        // Walk transform chain from `target` down to the shellable base feature in Dual arithmetic.
        let mut cur_id = target;
        let mut t_affs: Vec<DualAff3> = Vec::new();
        let mut base_feat_id = target;
        for _ in 0..256 {
            let Some(&fi) = self.index.get(&cur_id) else { return };
            let cf = &self.list.features[fi];
            if cf.suppressed {
                return;
            }
            if let Op::Transform { input, steps } = &cf.op {
                let mut tf = DualAff3::ID;
                for s in steps {
                    let Some(st) = self.step_aff(s) else { return };
                    tf = st.after(&tf);
                }
                t_affs.push(tf);
                cur_id = *input;
            } else {
                base_feat_id = cur_id;
                break;
            }
        }
        let base_aff = t_affs.into_iter().rev().fold(DualAff3::ID, |acc, p| p.after(&acc));
        let full_aff = aff.after(&base_aff);
        let base_scale_d =
            dual_norm3(base_aff.apply_dir([Dual::constant(1.0), Dual::constant(0.0), Dual::constant(0.0)]));
        let t_d = t_world_d / base_scale_d;

        let owners = vec![(f.id, inst_name.to_string()), (f.id, format!("{inst_name}_inner"))];
        let diag_local = match &base_shape {
            ShellBaseShape::Box { lo, hi } => norm3(sub3(*hi, *lo)),
            ShellBaseShape::Sphere { r, .. } => 2.0 * *r,
            ShellBaseShape::Cylinder { r, z0, z1, .. } => (2.0 * *r).hypot(z1 - z0),
            ShellBaseShape::Cone { r0, r1, h, .. } => (2.0 * r0.max(*r1)).hypot(h.abs()),
            ShellBaseShape::RoundedRect { lo, hi, z0, z1, .. } => (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(z1 - z0),
            ShellBaseShape::ConvexPolygon { pts, z0, z1, .. } => {
                let (mut x0, mut x1, mut y0, mut y1) =
                    (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
                for p in pts {
                    x0 = x0.min(p[0]);
                    x1 = x1.max(p[0]);
                    y0 = y0.min(p[1]);
                    y1 = y1.max(p[1]);
                }
                (x1 - x0).hypot(y1 - y0).hypot(z1 - z0)
            }
        }
        .max(1e-30);
        let matches_open = |pt: V3, n: V3| -> bool {
            open_planes.iter().any(|&(op, on)| dot3(n, on) > 0.999 && dot3(sub3(pt, op), n).abs() < 1e-5 * diag_local)
        };

        let Some(&bfi) = self.index.get(&base_feat_id) else { return };
        let bf = &self.list.features[bfi];
        match &bf.op {
            Op::Box { min, max } => {
                let (Ok(a), Ok(b)) = (self.denv.eval3_dual(min, "min"), self.denv.eval3_dual(max, "max")) else {
                    return;
                };
                let lo = [a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])];
                let hi = [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])];
                let lo_p = [lo[0].val, lo[1].val, lo[2].val];
                let hi_p = [hi[0].val, hi[1].val, hi[2].val];
                let mid = mul3(add3(lo_p, hi_p), 0.5);
                let face_pts = [
                    ([lo_p[0], mid[1], mid[2]], [-1.0, 0.0, 0.0]),
                    ([hi_p[0], mid[1], mid[2]], [1.0, 0.0, 0.0]),
                    ([mid[0], lo_p[1], mid[2]], [0.0, -1.0, 0.0]),
                    ([mid[0], hi_p[1], mid[2]], [0.0, 1.0, 0.0]),
                    ([mid[0], mid[1], lo_p[2]], [0.0, 0.0, -1.0]),
                    ([mid[0], mid[1], hi_p[2]], [0.0, 0.0, 1.0]),
                ];
                let open_flags: [bool; 6] = std::array::from_fn(|k| matches_open(face_pts[k].0, face_pts[k].1));
                let mut in_lo = [Dual::constant(0.0); 3];
                let mut in_hi = [Dual::constant(0.0); 3];
                for ax in 0..3 {
                    in_lo[ax] = if open_flags[2 * ax] { lo[ax] - t_d } else { lo[ax] + t_d };
                    in_hi[ax] = if open_flags[2 * ax + 1] { hi[ax] + t_d } else { hi[ax] - t_d };
                }
                let faces = [
                    ("xmin", [in_lo[0], in_lo[1], in_lo[2]], [-1.0, 0.0, 0.0]),
                    ("xmax", [in_hi[0], in_lo[1], in_lo[2]], [1.0, 0.0, 0.0]),
                    ("ymin", [in_lo[0], in_lo[1], in_lo[2]], [0.0, -1.0, 0.0]),
                    ("ymax", [in_lo[0], in_hi[1], in_lo[2]], [0.0, 1.0, 0.0]),
                    ("zmin", [in_lo[0], in_lo[1], in_lo[2]], [0.0, 0.0, -1.0]),
                    ("zmax", [in_lo[0], in_lo[1], in_hi[2]], [0.0, 0.0, 1.0]),
                ];
                for (k, (role, q0, n0)) in faces.into_iter().enumerate() {
                    if !open_flags[k] {
                        let n0d = [Dual::constant(n0[0]), Dual::constant(n0[1]), Dual::constant(n0[2])];
                        self.push(
                            owners.clone(),
                            role.to_string(),
                            SurfaceVelocity::plane_from_local(&full_aff, q0, n0d),
                        );
                    }
                }
            }
            Op::Sphere { center, r } => {
                let (Ok(cw), Ok(rv)) = (self.denv.eval3_dual(center, "center"), self.denv.eval_dual(r, "r")) else {
                    return;
                };
                if let Some(inv_pose) = full_aff.inverse() {
                    self.push(owners, "surface".to_string(), SurfaceVelocity::Sphere { inv_pose, c: cw, r: rv - t_d });
                }
            }
            Op::Cylinder { base, axis, r, h } => {
                let (Ok(bw), Ok(rv), Ok(hv)) =
                    (self.denv.eval3_dual(base, "base"), self.denv.eval_dual(r, "r"), self.denv.eval_dual(h, "h"))
                else {
                    return;
                };
                let ax = axis.index();
                let pm = axis_perm(ax);
                let c2 = [bw[pm[0]], bw[pm[1]]];
                let zb = bw[pm[2]];
                let z_other = zb + hv;
                let (zlo, zhi) = (zb.min(z_other), zb.max(z_other));
                let mut pt_bot = [0.0; 3];
                let mut n_bot = [0.0; 3];
                pt_bot[pm[0]] = c2[0].val;
                pt_bot[pm[1]] = c2[1].val;
                pt_bot[pm[2]] = zlo.val;
                n_bot[pm[2]] = -1.0;
                let mut pt_top = pt_bot;
                pt_top[pm[2]] = zhi.val;
                let mut n_top = [0.0; 3];
                n_top[pm[2]] = 1.0;
                let open_bot = matches_open(pt_bot, n_bot);
                let open_top = matches_open(pt_top, n_top);
                let z0_in = if open_bot { zlo - t_d } else { zlo + t_d };
                let z1_in = if open_top { zhi + t_d } else { zhi - t_d };
                let leaf_aff = full_aff.after(&DualAff3::from_axis_perm(ax));
                let cyl_aff = leaf_aff.after(&DualAff3::translate([c2[0], c2[1], Dual::constant(0.0)]));
                let r_in = rv - t_d;
                if let Some(inv_pose) = cyl_aff.inverse() {
                    self.push(
                        owners.clone(),
                        "inner_side".to_string(),
                        SurfaceVelocity::Cylinder { inv_pose, rx: r_in, ry: r_in },
                    );
                }
                if !open_bot {
                    let bot_p = SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c2[0], c2[1], z0_in],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                    );
                    self.push(owners.clone(), "inner_bottom".to_string(), bot_p.clone());
                    self.push(owners.clone(), cap_role(ax, false), bot_p);
                }
                if !open_top {
                    let top_p = SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c2[0], c2[1], z1_in],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                    );
                    self.push(owners.clone(), "inner_top".to_string(), top_p.clone());
                    self.push(owners, cap_role(ax, true), top_p);
                }
            }
            Op::Cone { base, axis, r0, r1, h } => {
                let (Ok(bw), Ok(a), Ok(b), Ok(hh)) = (
                    self.denv.eval3_dual(base, "base"),
                    self.denv.eval_dual(r0, "r0"),
                    self.denv.eval_dual(r1, "r1"),
                    self.denv.eval_dual(h, "h"),
                ) else {
                    return;
                };
                let ax = axis.index();
                let mut base_eff = bw;
                let (ra, rb, h_abs) = if hh.val >= 0.0 {
                    (a, b, hh)
                } else {
                    base_eff[ax] = base_eff[ax] + hh;
                    (b, a, -hh)
                };
                let pm = axis_perm(ax);
                let mut ax_p = [[0.0; 3]; 3];
                for (k, row) in ax_p.iter_mut().enumerate() {
                    row[pm[k]] = 1.0;
                }
                let base_v3 = [base_eff[0].val, base_eff[1].val, base_eff[2].val];
                let open_bot = matches_open(base_v3, mul3(ax_p[2], -1.0));
                let open_top = matches_open(add3(base_v3, mul3(ax_p[2], h_abs.val)), ax_p[2]);
                let slant = (rb - ra).hypot(h_abs);
                let dr_perp = (t_d * slant) / h_abs;
                let r_at = |z: Dual| ra + (rb - ra) * (z / h_abs) - dr_perp;
                let tol = 1e-10 * t_d.val.min(diag_local).max(1e-30);
                let mut z0_in = if open_bot {
                    if rb.val >= ra.val {
                        let r0_shifted = r_at(Dual::constant(0.0));
                        let max_ext = if rb.val > ra.val {
                            ((r0_shifted - Dual::constant(tol)) * h_abs / (rb - ra)) * Dual::constant(0.5)
                        } else {
                            t_d
                        };
                        if max_ext.val > t_d.val {
                            -t_d
                        } else if max_ext.val > 0.0 {
                            -max_ext
                        } else {
                            Dual::constant(0.0)
                        }
                    } else {
                        -t_d
                    }
                } else {
                    t_d
                };
                let mut z1_in = if open_top {
                    if ra.val > rb.val {
                        let r1_shifted = r_at(h_abs);
                        let max_ext = ((r1_shifted - Dual::constant(tol)) * h_abs / (ra - rb)) * Dual::constant(0.5);
                        h_abs + if max_ext.val < t_d.val && max_ext.val > 0.0 { max_ext } else { t_d }
                    } else {
                        h_abs + t_d
                    }
                } else {
                    h_abs - t_d
                };
                let mut r0_in = r_at(z0_in);
                let mut r1_in = r_at(z1_in);
                if r1_in.val <= 0.0 && !open_top && ra.val > rb.val {
                    z1_in = ((ra - dr_perp) * h_abs) / (ra - rb);
                    r1_in = Dual::constant(0.0);
                }
                if r0_in.val <= 0.0 && !open_bot && rb.val > ra.val {
                    z0_in = ((dr_perp - ra) * h_abs) / (rb - ra);
                    r0_in = Dual::constant(0.0);
                }
                let cone_aff = full_aff.after(&DualAff3::from_right_handed_axis(base_eff, ax));
                let shifted_aff =
                    cone_aff.after(&DualAff3::translate([Dual::constant(0.0), Dual::constant(0.0), z0_in]));
                if let Some(inv_pose) = shifted_aff.inverse() {
                    self.push(
                        owners.clone(),
                        "side".to_string(),
                        SurfaceVelocity::Cone { inv_pose, r0: r0_in, r1: r1_in, h: z1_in - z0_in },
                    );
                }
                if !open_bot && r0_in.val > 0.0 {
                    self.push(
                        owners.clone(),
                        "bottom".to_string(),
                        SurfaceVelocity::plane_from_local(
                            &shifted_aff,
                            [Dual::constant(0.0); 3],
                            [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                        ),
                    );
                }
                if !open_top && r1_in.val > 0.0 {
                    self.push(
                        owners,
                        "top".to_string(),
                        SurfaceVelocity::plane_from_local(
                            &shifted_aff,
                            [Dual::constant(0.0), Dual::constant(0.0), z1_in - z0_in],
                            [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                        ),
                    );
                }
            }
            Op::Extrude { profile, axis, from, to, .. } => {
                let (Ok(fz), Ok(tz)) = (self.denv.eval_dual(from, "from"), self.denv.eval_dual(to, "to")) else {
                    return;
                };
                let (zlo, zhi) = (fz.min(tz), fz.max(tz));
                let ax = axis.index();
                let mut segs = Vec::new();
                let mut hints = Vec::new();
                self.collect_2d_segs(*profile, &DualAff2::ID, ax, "", &owners, &mut segs, &mut hints);
                orient_ccw_dual_segs(&mut segs);
                let leaf_aff = full_aff.after(&DualAff3::from_axis_perm(ax));
                let pm = axis_perm(ax);
                match base_shape {
                    ShellBaseShape::Cylinder { base, r, z0, z1, .. } => {
                        let mut pt_bot = [0.0; 3];
                        let mut n_bot = [0.0; 3];
                        pt_bot[pm[0]] = base[0];
                        pt_bot[pm[1]] = base[1];
                        pt_bot[pm[2]] = z0;
                        n_bot[pm[2]] = -1.0;
                        let mut pt_top = pt_bot;
                        pt_top[pm[2]] = z1;
                        let mut n_top = [0.0; 3];
                        n_top[pm[2]] = 1.0;
                        let open_bot = matches_open(pt_bot, n_bot);
                        let open_top = matches_open(pt_top, n_top);
                        let z0_in = if open_bot { zlo - t_d } else { zlo + t_d };
                        let z1_in = if open_top { zhi + t_d } else { zhi - t_d };
                        if let Some(DualSegGeom2::Arc { c, r: rv, .. }) = segs.first().map(|s| &s.geom) {
                            let cyl_aff = leaf_aff.after(&DualAff3::translate([c[0], c[1], Dual::constant(0.0)]));
                            let r_in = *rv - t_d;
                            if let Some(inv_pose) = cyl_aff.inverse() {
                                self.push(
                                    owners.clone(),
                                    "inner_side".to_string(),
                                    SurfaceVelocity::Cylinder { inv_pose, rx: r_in, ry: r_in },
                                );
                            }
                            if !open_bot {
                                let bp = SurfaceVelocity::plane_from_local(
                                    &leaf_aff,
                                    [c[0], c[1], z0_in],
                                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                                );
                                self.push(owners.clone(), "inner_bottom".to_string(), bp.clone());
                                self.push(owners.clone(), cap_role(ax, false), bp);
                            }
                            if !open_top {
                                let tp = SurfaceVelocity::plane_from_local(
                                    &leaf_aff,
                                    [c[0], c[1], z1_in],
                                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                                );
                                self.push(owners.clone(), "inner_top".to_string(), tp.clone());
                                self.push(owners, cap_role(ax, true), tp);
                            }
                        }
                        let _ = r;
                    }
                    ShellBaseShape::RoundedRect { lo: lo_p, hi: hi_p, r: rp, z0, z1, .. } => {
                        let (mut pt_bot, mut n_bot, mut n_top) = ([0.0; 3], [0.0; 3], [0.0; 3]);
                        pt_bot[pm[0]] = 0.5 * (lo_p[0] + hi_p[0]);
                        pt_bot[pm[1]] = 0.5 * (lo_p[1] + hi_p[1]);
                        pt_bot[pm[2]] = z0;
                        let mut pt_top = pt_bot;
                        pt_top[pm[2]] = z1;
                        n_bot[pm[2]] = -1.0;
                        n_top[pm[2]] = 1.0;
                        let open_bot = matches_open(pt_bot, n_bot);
                        let open_top = matches_open(pt_top, n_top);
                        let z0_in = if open_bot { zlo - t_d } else { zlo + t_d };
                        let z1_in = if open_top { zhi + t_d } else { zhi - t_d };
                        if let Some(&pf_idx) = self.index.get(profile) {
                            if let Op::RoundedRect { min, max, r: rr_e } = &self.list.features[pf_idx].op {
                                if let (Ok(a), Ok(b), Ok(rr_d)) = (
                                    self.denv.eval2_dual(min, "min"),
                                    self.denv.eval2_dual(max, "max"),
                                    self.denv.eval_dual(rr_e, "r"),
                                ) {
                                    let lo_d = [a[0].min(b[0]) + t_d, a[1].min(b[1]) + t_d];
                                    let hi_d = [a[0].max(b[0]) - t_d, a[1].max(b[1]) - t_d];
                                    let in_pts = [lo_d, [hi_d[0], lo_d[1]], hi_d, [lo_d[0], hi_d[1]]];
                                    let in_segs: Vec<DualSeg2> = (0..4)
                                        .map(|i| DualSeg2 {
                                            geom: DualSegGeom2::Line { p0: in_pts[i], p1: in_pts[(i + 1) % 4] },
                                            role: ["bottom", "right", "top", "left"][i].to_string(),
                                            owners: owners.clone(),
                                        })
                                        .collect();
                                    self.emit_2d_segs_extruded(
                                        &in_segs,
                                        &[],
                                        &full_aff,
                                        ax,
                                        z0_in,
                                        z1_in,
                                        Dual::constant(0.0),
                                        None,
                                        false,
                                    );
                                    if rp > t_d.val + 1e-10 {
                                        let r_in = rr_d - t_d;
                                        let corners = [
                                            ([hi_d[0] - r_in, lo_d[1] + r_in], "c0"),
                                            ([hi_d[0] - r_in, hi_d[1] - r_in], "c1"),
                                            ([lo_d[0] + r_in, hi_d[1] - r_in], "c2"),
                                            ([lo_d[0] + r_in, lo_d[1] + r_in], "c3"),
                                        ];
                                        for (c, cn) in corners {
                                            let ca =
                                                leaf_aff.after(&DualAff3::translate([c[0], c[1], Dual::constant(0.0)]));
                                            if let Some(inv_pose) = ca.inverse() {
                                                self.push(
                                                    owners.clone(),
                                                    format!("side:{cn}"),
                                                    SurfaceVelocity::Cylinder { inv_pose, rx: r_in, ry: r_in },
                                                );
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    ShellBaseShape::ConvexPolygon { pts, z0, z1, .. } => {
                        let cx_2 = pts.iter().map(|q| q[0]).sum::<f64>() / (pts.len() as f64);
                        let cy_2 = pts.iter().map(|q| q[1]).sum::<f64>() / (pts.len() as f64);
                        let (mut p_bot, mut n_bot, mut n_top) = ([0.0; 3], [0.0; 3], [0.0; 3]);
                        p_bot[pm[0]] = cx_2;
                        p_bot[pm[1]] = cy_2;
                        p_bot[pm[2]] = z0;
                        let mut p_top = p_bot;
                        p_top[pm[2]] = z1;
                        n_bot[pm[2]] = -1.0;
                        n_top[pm[2]] = 1.0;
                        let open_bot = matches_open(p_bot, n_bot);
                        let open_top = matches_open(p_top, n_top);
                        let z0_in = if open_bot { zlo - t_d } else { zlo + t_d };
                        let z1_in = if open_top { zhi + t_d } else { zhi - t_d };
                        let z_mid = 0.5 * (z0 + z1);
                        if !open_bot {
                            self.push(
                                owners.clone(),
                                cap_role(ax, false),
                                SurfaceVelocity::plane_from_local(
                                    &leaf_aff,
                                    [Dual::constant(cx_2), Dual::constant(cy_2), z0_in],
                                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                                ),
                            );
                        }
                        if !open_top {
                            self.push(
                                owners.clone(),
                                cap_role(ax, true),
                                SurfaceVelocity::plane_from_local(
                                    &leaf_aff,
                                    [Dual::constant(cx_2), Dual::constant(cy_2), z1_in],
                                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                                ),
                            );
                        }
                        for (k, s) in segs.iter().enumerate() {
                            if let DualSegGeom2::Line { p0, p1 } = s.geom {
                                let d = [p1[0] - p0[0], p1[1] - p0[1]];
                                let l = dual_norm2(d);
                                if l.val <= 1e-30 {
                                    continue;
                                }
                                let out_n2 = [d[1] / l, -d[0] / l];
                                let mut mid3 = [0.0; 3];
                                mid3[pm[0]] = 0.5 * (p0[0].val + p1[0].val);
                                mid3[pm[1]] = 0.5 * (p0[1].val + p1[1].val);
                                mid3[pm[2]] = z_mid;
                                let mut n3 = [0.0; 3];
                                n3[pm[0]] = out_n2[0].val;
                                n3[pm[1]] = out_n2[1].val;
                                let shift = if matches_open(mid3, n3) { t_d } else { -t_d };
                                let p_sh = [p0[0] + shift * out_n2[0], p0[1] + shift * out_n2[1]];
                                self.push(
                                    owners.clone(),
                                    format!("side:inner_{k}"),
                                    SurfaceVelocity::plane_from_local(
                                        &leaf_aff,
                                        [p_sh[0], p_sh[1], z0_in],
                                        [out_n2[0], out_n2[1], Dual::constant(0.0)],
                                    ),
                                );
                            }
                        }
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }

    fn collect_op(&mut self, f: &Feature, aff: &DualAff3, suffix: &str) {
        let inst_name = format!("{}{suffix}", f.name);
        match &f.op {
            Op::Box { min, max } => {
                let (Ok(a), Ok(b)) = (self.denv.eval3_dual(min, "min corner"), self.denv.eval3_dual(max, "max corner"))
                else {
                    return;
                };
                let lo = [a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])];
                let hi = [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])];
                let owners = vec![(f.id, inst_name)];
                let faces = [
                    ("xmin", [lo[0], lo[1], lo[2]], [-1.0, 0.0, 0.0]),
                    ("xmax", [hi[0], lo[1], lo[2]], [1.0, 0.0, 0.0]),
                    ("ymin", [lo[0], lo[1], lo[2]], [0.0, -1.0, 0.0]),
                    ("ymax", [lo[0], hi[1], lo[2]], [0.0, 1.0, 0.0]),
                    ("zmin", [lo[0], lo[1], lo[2]], [0.0, 0.0, -1.0]),
                    ("zmax", [lo[0], lo[1], hi[2]], [0.0, 0.0, 1.0]),
                ];
                for (role, q0, n0) in faces {
                    let n0d = [Dual::constant(n0[0]), Dual::constant(n0[1]), Dual::constant(n0[2])];
                    self.push(owners.clone(), role.to_string(), SurfaceVelocity::plane_from_local(aff, q0, n0d));
                }
            }
            Op::Cylinder { base, axis, r, h } => {
                let (Ok(bw), Ok(rv), Ok(hv)) = (
                    self.denv.eval3_dual(base, "base"),
                    self.denv.eval_dual(r, "radius"),
                    self.denv.eval_dual(h, "height"),
                ) else {
                    return;
                };
                let ax = axis.index();
                let pm = axis_perm(ax);
                let c2 = [bw[pm[0]], bw[pm[1]]];
                let zb = bw[pm[2]];
                let z_other = zb + hv;
                let (zlo, zhi) = (zb.min(z_other), zb.max(z_other));
                let leaf_aff = aff.after(&DualAff3::from_axis_perm(ax));
                let cyl_aff = leaf_aff.after(&DualAff3::translate([c2[0], c2[1], Dual::constant(0.0)]));
                let owners = vec![(f.id, inst_name)];
                if let Some(inv_pose) = cyl_aff.inverse() {
                    self.push(
                        owners.clone(),
                        "side".to_string(),
                        SurfaceVelocity::Cylinder { inv_pose, rx: rv, ry: rv },
                    );
                }
                self.push(
                    owners.clone(),
                    cap_role(ax, false),
                    SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c2[0], c2[1], zlo],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                    ),
                );
                self.push(
                    owners,
                    cap_role(ax, true),
                    SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c2[0], c2[1], zhi],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                    ),
                );
            }
            Op::Sphere { center, r } => {
                let (Ok(cw), Ok(rv)) = (self.denv.eval3_dual(center, "centre"), self.denv.eval_dual(r, "radius"))
                else {
                    return;
                };
                if let Some(inv_pose) = aff.inverse() {
                    self.push(
                        vec![(f.id, inst_name)],
                        "surface".to_string(),
                        SurfaceVelocity::Sphere { inv_pose, c: cw, r: rv },
                    );
                }
            }
            Op::Cone { base, axis, r0, r1, h } => {
                let (Ok(bw), Ok(a), Ok(b), Ok(hh)) = (
                    self.denv.eval3_dual(base, "base"),
                    self.denv.eval_dual(r0, "bottom radius"),
                    self.denv.eval_dual(r1, "top radius"),
                    self.denv.eval_dual(h, "height"),
                ) else {
                    return;
                };
                let ax = axis.index();
                let mut base_eff = bw;
                let (ra, rb, h_eff) = if hh.val >= 0.0 {
                    (a, b, hh)
                } else {
                    base_eff[ax] = base_eff[ax] + hh;
                    (b, a, -hh)
                };
                let c_aff = aff.after(&DualAff3::from_right_handed_axis(base_eff, ax));
                let owners = vec![(f.id, inst_name)];
                if let Some(inv_pose) = c_aff.inverse() {
                    self.push(
                        owners.clone(),
                        "side".to_string(),
                        SurfaceVelocity::Cone { inv_pose, r0: ra, r1: rb, h: h_eff },
                    );
                }
                if ra.val > 0.0 {
                    self.push(
                        owners.clone(),
                        "bottom".to_string(),
                        SurfaceVelocity::plane_from_local(
                            &c_aff,
                            [Dual::constant(0.0); 3],
                            [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                        ),
                    );
                }
                if rb.val > 0.0 {
                    self.push(
                        owners,
                        "top".to_string(),
                        SurfaceVelocity::plane_from_local(
                            &c_aff,
                            [Dual::constant(0.0), Dual::constant(0.0), h_eff],
                            [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                        ),
                    );
                }
            }
            Op::Torus { center, axis, major, minor } => {
                let (Ok(cw), Ok(big), Ok(small)) = (
                    self.denv.eval3_dual(center, "centre"),
                    self.denv.eval_dual(major, "major radius"),
                    self.denv.eval_dual(minor, "minor radius"),
                ) else {
                    return;
                };
                let t_aff = aff.after(&DualAff3::from_right_handed_axis(cw, axis.index()));
                if let Some(inv_pose) = t_aff.inverse() {
                    self.push(
                        vec![(f.id, inst_name)],
                        "surface".to_string(),
                        SurfaceVelocity::Torus { inv_pose, major: big, minor: small },
                    );
                }
            }
            Op::Revolve { profile, axis, center, angle_deg, start_deg } => {
                let (Ok(cw), Ok(ang_deg), Ok(st_deg)) = (
                    self.denv.eval3_dual(center, "centre"),
                    self.denv.eval_dual(angle_deg, "angle_deg"),
                    self.denv.eval_dual(start_deg, "start_deg"),
                ) else {
                    return;
                };
                let start_rad = st_deg.to_radians();
                let sweep_raw = ang_deg.to_radians();
                let sweep_rad =
                    if sweep_raw.val.abs() > TAU { Dual::constant(sweep_raw.val.signum() * TAU) } else { sweep_raw };
                let is_full = sweep_rad.val.abs() >= TAU - 1e-12;
                let (s_rad, w_rad) =
                    if sweep_rad.val >= 0.0 { (start_rad, sweep_rad) } else { (start_rad + sweep_rad, -sweep_rad) };
                let a_lo = s_rad;
                let a_hi = s_rad + w_rad;

                let r_aff = aff.after(&DualAff3::from_right_handed_axis(cw, axis.index()));
                let owners = vec![(f.id, inst_name)];

                if !is_full {
                    let (sa0, ca0) = a_lo.sin_cos();
                    let (sa1, ca1) = a_hi.sin_cos();
                    self.push(
                        owners.clone(),
                        "start".to_string(),
                        SurfaceVelocity::plane_from_local(
                            &r_aff,
                            [ca0, sa0, Dual::constant(0.0)],
                            [sa0, -ca0, Dual::constant(0.0)],
                        ),
                    );
                    self.push(
                        owners.clone(),
                        "end".to_string(),
                        SurfaceVelocity::plane_from_local(
                            &r_aff,
                            [ca1, sa1, Dual::constant(0.0)],
                            [-sa1, ca1, Dual::constant(0.0)],
                        ),
                    );
                }

                let mut segs = Vec::new();
                let mut hints2 = Vec::new();
                self.collect_2d_segs(*profile, &DualAff2::ID, 2, suffix, &owners, &mut segs, &mut hints2);
                orient_ccw_dual_segs(&mut segs);

                let flip_pose = r_aff.det().val < 0.0;
                let z_sgn = Dual::constant(if flip_pose { -1.0 } else { 1.0 });
                let col0 = [r_aff.m[0][0], r_aff.m[1][0], r_aff.m[2][0]];
                let col1 = [r_aff.m[0][1], r_aff.m[1][1], r_aff.m[2][1]];
                let e0 = dual_unit3(col0);
                let e1 = dual_unit3(col1);
                let e2_rh = dual_unit3(dual_cross3(e0, e1));
                let scale_r = dual_norm3(col0);
                let rh_aff = DualAff3::from_frame(
                    r_aff.t,
                    [e0[0] * scale_r, e0[1] * scale_r, e0[2] * scale_r],
                    [e1[0] * scale_r, e1[1] * scale_r, e1[2] * scale_r],
                    [e2_rh[0] * scale_r, e2_rh[1] * scale_r, e2_rh[2] * scale_r],
                );
                let aniso = DualAff3::from_right_handed_axis(cw, axis.index());
                let is_rigid_scale = {
                    let c0 = [r_aff.m[0][0].val, r_aff.m[1][0].val, r_aff.m[2][0].val];
                    let c1 = [r_aff.m[0][1].val, r_aff.m[1][1].val, r_aff.m[2][1].val];
                    let c2 = [r_aff.m[0][2].val, r_aff.m[1][2].val, r_aff.m[2][2].val];
                    let (n0, n1, n2) = (norm3(c0), norm3(c1), norm3(c2));
                    let mx = n0.max(n1).max(n2).max(1e-30);
                    (n0 - n1).abs() <= 1e-10 * mx
                        && (n1 - n2).abs() <= 1e-10 * mx
                        && dot3(c0, c1).abs() <= 1e-10 * mx * mx
                        && dot3(c0, c2).abs() <= 1e-10 * mx * mx
                };
                let _ = aniso;

                // Axis-crossing points & non-full tangent corners as exact 3D hints
                for h2 in &hints2 {
                    if h2[0].val.abs() <= 1e-11 {
                        self.push_hint3(r_aff.apply([Dual::constant(0.0), Dual::constant(0.0), h2[1]]));
                    } else if !is_full {
                        let (sa0, ca0) = a_lo.sin_cos();
                        let (sa1, ca1) = a_hi.sin_cos();
                        self.push_hint3(r_aff.apply([h2[0] * ca0, h2[0] * sa0, h2[1]]));
                        self.push_hint3(r_aff.apply([h2[0] * ca1, h2[0] * sa1, h2[1]]));
                    }
                }

                for s in &segs {
                    let role = format!("swept:{}", s.role);
                    match &s.geom {
                        DualSegGeom2::Line { p0: a, p1: b } => {
                            if a[0].val <= 0.0 && b[0].val <= 0.0 {
                                continue;
                            }
                            let dr = b[0] - a[0];
                            let dz = b[1] - a[1];
                            let seg_len = dr.hypot(dz).val;
                            if seg_len <= 1e-30 {
                                continue;
                            }
                            if dz.val.abs() <= 1e-13 * seg_len {
                                let sgn = if dr.val < 0.0 { 1.0 } else { -1.0 };
                                self.push(
                                    owners.clone(),
                                    role,
                                    SurfaceVelocity::plane_from_local(
                                        &r_aff,
                                        [Dual::constant(0.0), Dual::constant(0.0), a[1]],
                                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(sgn)],
                                    ),
                                );
                            } else if dr.val.abs() <= 1e-13 * seg_len && dr.deriv.abs() <= 1e-15 {
                                if let Some(inv_pose) = r_aff.inverse() {
                                    self.push(
                                        owners.clone(),
                                        role,
                                        SurfaceVelocity::Cylinder { inv_pose, rx: a[0], ry: a[0] },
                                    );
                                }
                            } else {
                                let (r0_s, r1_s, z0_s, h_s) =
                                    if dz.val >= 0.0 { (a[0], b[0], a[1], dz) } else { (b[0], a[0], b[1], -dz) };
                                let seg_aff =
                                    r_aff.after(&DualAff3::translate([Dual::constant(0.0), Dual::constant(0.0), z0_s]));
                                if let Some(inv_pose) = seg_aff.inverse() {
                                    self.push(
                                        owners.clone(),
                                        role,
                                        SurfaceVelocity::Cone { inv_pose, r0: r0_s, r1: r1_s, h: h_s },
                                    );
                                }
                            }
                        }
                        DualSegGeom2::Arc { c, r, a0, sweep, .. } if is_rigid_scale => {
                            let s_sim = s.geom.collapse_similarity();
                            if let DualSegGeom2::Arc { c: cc, r: rr, a0: aa0, sweep: swp, .. } = s_sim {
                                if cc[0].val.abs() <= 1e-11 && cc[0].deriv.abs() <= 1e-15 {
                                    if let Some(inv_pose) = r_aff.inverse() {
                                        self.push(
                                            owners.clone(),
                                            role,
                                            SurfaceVelocity::Sphere {
                                                inv_pose,
                                                c: [Dual::constant(0.0), Dual::constant(0.0), cc[1]],
                                                r: rr,
                                            },
                                        );
                                    }
                                } else if cc[0].val > 1e-11 {
                                    let t_aff = r_aff.after(&DualAff3::translate([
                                        Dual::constant(0.0),
                                        Dual::constant(0.0),
                                        cc[1],
                                    ]));
                                    if let Some(inv_pose) = t_aff.inverse() {
                                        self.push(
                                            owners.clone(),
                                            role,
                                            SurfaceVelocity::Torus { inv_pose, major: cc[0], minor: rr },
                                        );
                                    }
                                } else {
                                    let wall = DualExtrudeWall2d::Arc2 {
                                        c: [cc[0], cc[1] * z_sgn],
                                        r: rr,
                                        a0: aa0 * z_sgn,
                                        sweep: swp * z_sgn,
                                    };
                                    if let Some(rc) =
                                        DualRevolvedCurve3::new(rh_aff, wall, [0.0, 1.0], (swp.val < 0.0) ^ flip_pose)
                                    {
                                        self.push(owners.clone(), role, SurfaceVelocity::DualSurface(Arc::new(rc)));
                                    }
                                }
                            }
                            let _ = (c, r, a0, sweep);
                        }
                        other => {
                            if let Some((wall_raw, t_range, aff2)) = other.wall_2d_with_aff() {
                                let wall = match wall_raw {
                                    DualExtrudeWall2d::Arc2 { c, r, a0, sweep } => DualExtrudeWall2d::Arc2 {
                                        c: [c[0], c[1] * z_sgn],
                                        r,
                                        a0: a0 * z_sgn,
                                        sweep: sweep * z_sgn,
                                    },
                                    DualExtrudeWall2d::Ell2 { c, a, b, phi } => {
                                        DualExtrudeWall2d::Ell2 { c: [c[0], c[1] * z_sgn], a, b, phi: phi * z_sgn }
                                    }
                                    DualExtrudeWall2d::EllArc2 { c, a, b, phi, a0, sweep } => {
                                        DualExtrudeWall2d::EllArc2 {
                                            c: [c[0], c[1] * z_sgn],
                                            a,
                                            b,
                                            phi: phi * z_sgn,
                                            a0: a0 * z_sgn,
                                            sweep: sweep * z_sgn,
                                        }
                                    }
                                    DualExtrudeWall2d::Quad2 { p } => {
                                        DualExtrudeWall2d::Quad2 { p: p.map(|q| [q[0], q[1] * z_sgn]) }
                                    }
                                    DualExtrudeWall2d::Cubic2 { p } => {
                                        DualExtrudeWall2d::Cubic2 { p: p.map(|q| [q[0], q[1] * z_sgn]) }
                                    }
                                    DualExtrudeWall2d::Line2 { p0, p1 } => DualExtrudeWall2d::Line2 {
                                        p0: [p0[0], p0[1] * z_sgn],
                                        p1: [p1[0], p1[1] * z_sgn],
                                    },
                                };
                                let _ = aff2;
                                if let Some(rc) = DualRevolvedCurve3::new(rh_aff, wall, t_range, flip_pose) {
                                    self.push(owners.clone(), role, SurfaceVelocity::DualSurface(Arc::new(rc)));
                                }
                            }
                        }
                    }
                }
            }
            Op::Extrude { profile, axis, from: z0, to: z1, taper_deg } => {
                let (Ok(a), Ok(b)) = (self.denv.eval_dual(z0, "z0"), self.denv.eval_dual(z1, "z1")) else {
                    return;
                };
                let taper_rad = match taper_deg {
                    Some(t) => match self.denv.eval_dual(t, "taper angle") {
                        Ok(d) => d.to_radians(),
                        Err(_) => return,
                    },
                    None => Dual::constant(0.0),
                };
                let (zlo, zhi) = (a.min(b), a.max(b));
                let ax = axis.index();
                let ext_owners = vec![(f.id, inst_name)];
                let mut segs = Vec::new();
                let mut hints = Vec::new();
                self.collect_2d_segs(*profile, &DualAff2::ID, ax, suffix, &ext_owners, &mut segs, &mut hints);
                orient_ccw_dual_segs(&mut segs);
                self.emit_2d_segs_extruded(&segs, &hints, aff, ax, zlo, zhi, taper_rad, None, false);
            }
            Op::Sweep { profile, spine, up, closed } => {
                let mut spine_d = Vec::with_capacity(spine.len());
                for seg in spine {
                    let s = match seg {
                        SpineSeg::Line { p0, p1 } => DualSpineSeg3::Line {
                            p0: match self.denv.eval3_dual(p0, "spine p0") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                            p1: match self.denv.eval3_dual(p1, "spine p1") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                        },
                        SpineSeg::Arc { center, start, axis, angle_deg } => {
                            let (Ok(c), Ok(s), Ok(ax), Ok(deg)) = (
                                self.denv.eval3_dual(center, "arc center"),
                                self.denv.eval3_dual(start, "arc start"),
                                self.denv.eval3_dual(axis, "arc axis"),
                                self.denv.eval_dual(angle_deg, "angle_deg"),
                            ) else {
                                return;
                            };
                            let Some(arc) = DualSpineSeg3::arc_from_points(c, s, ax, deg.to_radians()) else {
                                return;
                            };
                            arc
                        }
                        SpineSeg::QuadBezier { p0, p1, p2 } => DualSpineSeg3::QuadBezier {
                            p0: match self.denv.eval3_dual(p0, "quad p0") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                            p1: match self.denv.eval3_dual(p1, "quad p1") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                            p2: match self.denv.eval3_dual(p2, "quad p2") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                        },
                        SpineSeg::CubicBezier { p0, p1, p2, p3 } => DualSpineSeg3::CubicBezier {
                            p0: match self.denv.eval3_dual(p0, "cubic p0") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                            p1: match self.denv.eval3_dual(p1, "cubic p1") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                            p2: match self.denv.eval3_dual(p2, "cubic p2") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                            p3: match self.denv.eval3_dual(p3, "cubic p3") {
                                Ok(v) => v,
                                Err(_) => return,
                            },
                        },
                    };
                    spine_d.push(s);
                }
                let up_d = match up {
                    Some(u) => self.denv.eval3_dual(u, "up").ok(),
                    None => None,
                };
                let owners = vec![(f.id, inst_name)];
                let mut segs2 = Vec::new();
                let mut hints2 = Vec::new();
                self.collect_2d_segs(*profile, &DualAff2::ID, 2, suffix, &owners, &mut segs2, &mut hints2);
                orient_ccw_dual_segs(&mut segs2);
                let prof_p: Vec<(DualProfileSeg2, String)> =
                    segs2.iter().filter_map(|s| Some((s.geom.to_profile_seg2()?, s.role.clone()))).collect();
                if let Some(DualSolidPatches { patches, hints }) =
                    build_dual_sweep_patches(&spine_d, up_d, &prof_p, *closed, aff)
                {
                    for p in patches {
                        self.push(owners.clone(), p.role, SurfaceVelocity::DualSurface(p.surface));
                    }
                    self.point_hints.extend(hints);
                }
            }
            Op::Loft { sections, axis, interp } => {
                let owners = vec![(f.id, inst_name)];
                let mut sec_inputs = Vec::with_capacity(sections.len());
                for sec in sections {
                    let Ok(origin) = self.denv.eval3_dual(&sec.origin, "loft origin") else {
                        return;
                    };
                    let normal = sec.normal.as_ref().and_then(|n| self.denv.eval3_dual(n, "loft normal").ok());
                    let up = sec.up.as_ref().and_then(|u| self.denv.eval3_dual(u, "loft up").ok());
                    let mut segs2 = Vec::new();
                    let mut hints2 = Vec::new();
                    self.collect_2d_segs(sec.profile, &DualAff2::ID, 2, suffix, &owners, &mut segs2, &mut hints2);
                    orient_ccw_dual_segs(&mut segs2);
                    let p_segs: Vec<(DualProfileSeg2, String)> =
                        segs2.iter().filter_map(|s| Some((s.geom.to_profile_seg2()?, s.role.clone()))).collect();
                    if p_segs.is_empty() {
                        return;
                    }
                    sec_inputs.push(DualLoftSectionInput { segs: p_segs, origin, normal, up });
                }
                if let Some(DualSolidPatches { patches, hints }) =
                    build_dual_loft_patches(&sec_inputs, *axis, *interp, aff)
                {
                    for p in patches {
                        self.push(owners.clone(), p.role, SurfaceVelocity::DualSurface(p.surface));
                    }
                    self.point_hints.extend(hints);
                }
            }
            Op::Rect { .. }
            | Op::RoundedRect { .. }
            | Op::Circle { .. }
            | Op::Ellipse { .. }
            | Op::Polygon { .. }
            | Op::Polygons { .. }
            | Op::Contour { .. }
            | Op::Fillet2d { .. }
            | Op::Chamfer2d { .. }
            | Op::Offset2d { .. } => {
                let owners = self.emit_profile_owners(f, suffix);
                let active_span = self
                    .extrude
                    .map(|ec| (ec.axis, ec.zlo, ec.zhi, ec.taper_rad))
                    .or_else(|| self.sheet.map(|sc| (sc.axis, sc.zlo, sc.zhi, Dual::constant(0.0))));
                if let Some((axis, zlo, zhi, taper_rad)) = active_span {
                    let mut segs = Vec::new();
                    let mut hints = Vec::new();
                    self.collect_2d_segs(f.id, &DualAff2::ID, axis, suffix, &owners, &mut segs, &mut hints);
                    if !matches!(f.op, Op::Polygon { .. }) || segs.len() >= 3 {
                        orient_ccw_dual_segs(&mut segs);
                    }
                    self.emit_2d_segs_extruded(&segs, &hints, aff, axis, zlo, zhi, taper_rad, None, false);
                } else {
                    // 2D `dim == 2` model lifted into `(x, 0, z)` (`axis = 1`)
                    let mut segs = Vec::new();
                    let mut hints = Vec::new();
                    self.collect_2d_segs(f.id, &DualAff2::ID, 1, suffix, &[], &mut segs, &mut hints);
                    self.emit_2d_segs_extruded(
                        &segs,
                        &hints,
                        aff,
                        1,
                        Dual::constant(0.0),
                        Dual::constant(0.0),
                        Dual::constant(0.0),
                        None,
                        true,
                    );
                }
            }
            Op::Sheet { input, z, thickness, etch_depth } => {
                let (Ok(z0), Ok(t_m), Ok(t_e)) = (
                    self.denv.eval_dual(z, "z"),
                    self.denv.eval_dual(thickness, "thickness"),
                    self.denv.eval_dual(etch_depth, "etch_depth"),
                ) else {
                    return;
                };
                let default_ax = stack_axis(self.list).unwrap_or(2);
                let sheet_aff = aff.after(&DualAff3::from_axis_perm(default_ax));
                let owners = vec![(f.id, inst_name.clone())];
                self.push(
                    owners.clone(),
                    "sheet".to_string(),
                    SurfaceVelocity::plane_from_local(
                        &sheet_aff,
                        [Dual::constant(0.0), Dual::constant(0.0), z0],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                    ),
                );
                if t_m.val > 0.0 {
                    let name_idx = self.intern_name(inst_name.clone());
                    let saved = self.sheet.replace(DualSheetCtx {
                        sheet_id: f.id,
                        sheet_name_idx: name_idx,
                        axis: default_ax,
                        zlo: z0,
                        zhi: z0 + t_m,
                    });
                    self.collect_feature(*input, aff, suffix);
                    self.sheet = saved;
                }
                if t_e.val > 0.0 {
                    let name_idx = self.intern_name(inst_name.clone());
                    let saved = self.sheet.replace(DualSheetCtx {
                        sheet_id: f.id,
                        sheet_name_idx: name_idx,
                        axis: default_ax,
                        zlo: z0 - t_e,
                        zhi: z0,
                    });
                    self.collect_feature(*input, aff, suffix);
                    self.sheet = saved;
                }
            }
            Op::Transform { input, steps } => {
                let mut t = DualAff3::ID;
                for s in steps {
                    let Some(st) = self.step_aff(s) else {
                        return;
                    };
                    t = st.after(&t);
                }
                let next = aff.after(&t);
                self.collect_feature(*input, &next, suffix);
            }
            Op::Pattern { input, kind, n } => {
                let Ok(nn_d) = self.denv.eval_dual(n, "count") else {
                    return;
                };
                let nn = nn_d.val.round() as usize;
                if nn == 0 || nn > 100_000 {
                    return;
                }
                for i in 0..nn {
                    let t = match kind {
                        PatternKind::Linear { step } => {
                            let Ok(s) = self.denv.eval3_dual(step, "step") else {
                                return;
                            };
                            let k = Dual::constant(i as f64);
                            DualAff3::translate([s[0] * k, s[1] * k, s[2] * k])
                        }
                        PatternKind::Polar { axis, center, total_deg } => {
                            let (Ok(c), Ok(tot)) =
                                (self.denv.eval3_dual(center, "centre"), self.denv.eval_dual(total_deg, "angle"))
                            else {
                                return;
                            };
                            let ang = (tot * Dual::constant((i as f64) / (nn as f64))).to_radians();
                            let av = match axis {
                                Axis::X => [1.0, 0.0, 0.0],
                                Axis::Y => [0.0, 1.0, 0.0],
                                Axis::Z => [0.0, 0.0, 1.0],
                            };
                            DualAff3::rotation(av, ang, c)
                        }
                    };
                    let next = aff.after(&t);
                    self.collect_feature(*input, &next, &format!("{suffix}[{i}]"));
                }
            }
            Op::Union { ids } | Op::Intersect { ids } => {
                for &child in ids {
                    self.collect_feature(child, aff, suffix);
                }
            }
            Op::Difference { a, b } => {
                self.collect_feature(*a, aff, suffix);
                for &child in b {
                    self.collect_feature(child, aff, suffix);
                }
            }
            Op::Imprint { target, tool } | Op::Split { target, tool } => {
                self.collect_feature(*target, aff, suffix);
                if self.list.dim == 2 {
                    let mut segs = Vec::new();
                    let mut hints = Vec::new();
                    self.collect_2d_segs(*tool, &DualAff2::ID, 1, suffix, &[], &mut segs, &mut hints);
                    self.emit_2d_segs_extruded(
                        &segs,
                        &hints,
                        aff,
                        1,
                        Dual::constant(0.0),
                        Dual::constant(0.0),
                        Dual::constant(0.0),
                        None,
                        true,
                    );
                } else {
                    let default_ax = stack_axis(self.list).unwrap_or(2);
                    let is_lamina = is_2d_lamina_tree(*tool, &self.index, self.list, 0);
                    if is_lamina && self.sheet.is_none() {
                        let name_idx = self.intern_name(inst_name.clone());
                        let saved = self.sheet.replace(DualSheetCtx {
                            sheet_id: f.id,
                            sheet_name_idx: name_idx,
                            axis: default_ax,
                            zlo: Dual::constant(0.0),
                            zhi: Dual::constant(0.0),
                        });
                        let sheet_aff = aff.after(&DualAff3::from_axis_perm(default_ax));
                        self.push(
                            vec![(f.id, inst_name)],
                            "sheet".to_string(),
                            SurfaceVelocity::plane_from_local(
                                &sheet_aff,
                                [Dual::constant(0.0); 3],
                                [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                            ),
                        );
                        self.collect_feature(*tool, aff, suffix);
                        self.sheet = saved;
                    } else {
                        self.collect_feature(*tool, aff, suffix);
                    }
                }
            }
            Op::Chamfer3d { target, edges, dist } => {
                self.collect_feature(*target, aff, suffix);
                self.collect_cad3_chamfer(f, *target, edges, dist, aff, &inst_name);
            }
            Op::Fillet3d { target, edges, radius } => {
                self.collect_feature(*target, aff, suffix);
                self.collect_cad3_fillet(f, *target, edges, radius, aff, &inst_name);
            }
            Op::Shell { target, thickness, open_faces } => {
                self.collect_feature(*target, aff, suffix);
                self.collect_cad3_shell(f, *target, thickness, open_faces.as_ref(), aff, &inst_name);
            }
            _ => {}
        }
    }
}

fn transform_surface_velocity(law: &SurfaceVelocity, aff: &DualAff3) -> SurfaceVelocity {
    let is_id = aff.primal_aff3().m == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        && aff.primal_aff3().t == [0.0, 0.0, 0.0]
        && aff.t.iter().all(|x| x.deriv == 0.0)
        && aff.m.iter().flatten().all(|x| x.deriv == 0.0);
    if is_id {
        return law.clone();
    }
    let Some(inv) = aff.inverse() else {
        return law.clone();
    };
    match law {
        SurfaceVelocity::Zero => SurfaceVelocity::Zero,
        SurfaceVelocity::Plane { n, d } => {
            let p0 = [n[0] * *d, n[1] * *d, n[2] * *d];
            SurfaceVelocity::plane_from_local(aff, p0, *n)
        }
        SurfaceVelocity::Cylinder { inv_pose, rx, ry } => {
            SurfaceVelocity::Cylinder { inv_pose: inv_pose.after(&inv), rx: *rx, ry: *ry }
        }
        SurfaceVelocity::Sphere { inv_pose, c, r } => {
            SurfaceVelocity::Sphere { inv_pose: inv_pose.after(&inv), c: *c, r: *r }
        }
        SurfaceVelocity::Cone { inv_pose, r0, r1, h } => {
            SurfaceVelocity::Cone { inv_pose: inv_pose.after(&inv), r0: *r0, r1: *r1, h: *h }
        }
        SurfaceVelocity::Torus { inv_pose, major, minor } => {
            SurfaceVelocity::Torus { inv_pose: inv_pose.after(&inv), major: *major, minor: *minor }
        }
        SurfaceVelocity::DualSurface(s) => {
            if let Some(tw) = DualTransformedSurface3::new(s.clone(), *aff) {
                SurfaceVelocity::DualSurface(Arc::new(tw))
            } else {
                law.clone()
            }
        }
    }
}

fn is_2d_lamina_tree(id: FeatureId, index: &BTreeMap<FeatureId, usize>, list: &FeatureList, depth: usize) -> bool {
    if depth > 256 {
        return false;
    }
    let Some(&fi) = index.get(&id) else {
        return false;
    };
    let f = &list.features[fi];
    if f.suppressed {
        return false;
    }
    match &f.op {
        Op::Rect { .. }
        | Op::Circle { .. }
        | Op::Ellipse { .. }
        | Op::Polygon { .. }
        | Op::Polygons { .. }
        | Op::RoundedRect { .. }
        | Op::Contour { .. }
        | Op::Fillet2d { .. }
        | Op::Chamfer2d { .. }
        | Op::Offset2d { .. }
        | Op::Sheet { .. } => true,
        Op::Transform { input, .. } | Op::Pattern { input, .. } => is_2d_lamina_tree(*input, index, list, depth + 1),
        Op::Union { ids } | Op::Intersect { ids } => {
            !ids.is_empty() && ids.iter().all(|&c| is_2d_lamina_tree(c, index, list, depth + 1))
        }
        Op::Difference { a, .. } => is_2d_lamina_tree(*a, index, list, depth + 1),
        _ => false,
    }
}

fn ccw_dual_polygon(pts: &[[Dual; 2]], names: &[String]) -> (Vec<[Dual; 2]>, Vec<String>) {
    let primal: Vec<V2> = pts.iter().map(|p| [p[0].val, p[1].val]).collect();
    if polygon_area(&primal) >= 0.0 {
        return (pts.to_vec(), names.to_vec());
    }
    let n = pts.len();
    let q: Vec<[Dual; 2]> = pts.iter().rev().copied().collect();
    let nm: Vec<String> = (0..n).map(|j| names[(2 * n - 2 - j) % n].clone()).collect();
    (q, nm)
}

fn collect_dual_surfaces(list: &FeatureList, param: &str, denv: &DualParamEnv) -> CollectedDualModel {
    let Some(ov_pos) = list.features.iter().position(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) else {
        return CollectedDualModel::default();
    };
    let Op::Overlay { regions, .. } = &list.features[ov_pos].op else {
        unreachable!();
    };
    let index: BTreeMap<FeatureId, usize> = list.features.iter().enumerate().map(|(i, f)| (f.id, i)).collect();
    let mut col = DualSurfaceCollector {
        list,
        param,
        denv,
        index,
        entries: Vec::new(),
        point_hints: Vec::new(),
        circle_hints: Vec::new(),
        curve_dp_hints: Vec::new(),
        depth: 0,
        extrude: None,
        sheet: None,
        names: Vec::new(),
    };

    for r in regions {
        if list.dim == 2 {
            let mut segs = Vec::new();
            let mut hints = Vec::new();
            col.collect_2d_segs(r.input, &DualAff2::ID, 1, "", &[], &mut segs, &mut hints);
            col.emit_2d_segs_extruded(
                &segs,
                &hints,
                &DualAff3::ID,
                1,
                Dual::constant(0.0),
                Dual::constant(0.0),
                Dual::constant(0.0),
                None,
                true,
            );
        } else {
            col.collect_feature(r.input, &DualAff3::ID, "");
        }
    }

    if list.dim == 3 {
        let default_sheet_axis = stack_axis(list).unwrap_or(2);
        for f in list.features.iter().filter(|f| !f.suppressed) {
            let Op::Sheet { input, z, thickness, etch_depth } = &f.op else { continue };
            let (Ok(z0), Ok(t_m), Ok(t_e)) = (
                denv.eval_dual(z, "z"),
                denv.eval_dual(thickness, "thickness"),
                denv.eval_dual(etch_depth, "etch_depth"),
            ) else {
                continue;
            };
            let sheet_aff = DualAff3::from_axis_perm(default_sheet_axis);
            let owners = vec![(f.id, f.name.clone())];
            col.push(
                owners.clone(),
                "sheet".to_string(),
                SurfaceVelocity::plane_from_local(
                    &sheet_aff,
                    [Dual::constant(0.0), Dual::constant(0.0), z0],
                    [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                ),
            );
            if t_m.val > 0.0 {
                let name_idx = col.intern_name(f.name.clone());
                col.sheet = Some(DualSheetCtx {
                    sheet_id: f.id,
                    sheet_name_idx: name_idx,
                    axis: default_sheet_axis,
                    zlo: z0,
                    zhi: z0 + t_m,
                });
                col.collect_feature(*input, &DualAff3::ID, "");
                col.sheet = None;
            }
            if t_e.val > 0.0 {
                let name_idx = col.intern_name(f.name.clone());
                col.sheet = Some(DualSheetCtx {
                    sheet_id: f.id,
                    sheet_name_idx: name_idx,
                    axis: default_sheet_axis,
                    zlo: z0 - t_e,
                    zhi: z0,
                });
                col.collect_feature(*input, &DualAff3::ID, "");
                col.sheet = None;
            }
        }

        for f in list.features[ov_pos + 1..].iter().filter(|f| !f.suppressed) {
            let Op::Cut { normal, offset, .. } = &f.op else { continue };
            let (Ok(n_raw), Ok(off_raw)) = (denv.eval3_dual(normal, "normal"), denv.eval_dual(offset, "offset")) else {
                continue;
            };
            let nl = dual_norm3(n_raw);
            if nl.val < 1e-12 {
                continue;
            }
            let n = [n_raw[0] / nl, n_raw[1] / nl, n_raw[2] / nl];
            let d = off_raw / nl;
            col.push(vec![(f.id, f.name.clone())], "cut".to_string(), SurfaceVelocity::Plane { n, d });
        }
    }

    CollectedDualModel {
        entries: col.entries,
        point_hints: col.point_hints,
        circle_hints: col.circle_hints,
        curve_dp_hints: col.curve_dp_hints,
    }
}

fn solve_3_planes_dual(p1: ([Dual; 3], Dual), p2: ([Dual; 3], Dual), p3: ([Dual; 3], Dual)) -> Option<[Dual; 3]> {
    let (n1, d1) = p1;
    let (n2, d2) = p2;
    let (n3, d3) = p3;
    let c23 = dual_cross3(n2, n3);
    let det = dual_dot3(n1, c23);
    if det.val.abs() <= 1e-9 {
        return None;
    }
    let c31 = dual_cross3(n3, n1);
    let c12 = dual_cross3(n1, n2);
    let inv = Dual::constant(1.0) / det;
    Some([
        (c23[0] * d1 + c31[0] * d2 + c12[0] * d3) * inv,
        (c23[1] * d1 + c31[1] * d2 + c12[1] * d3) * inv,
        (c23[2] * d1 + c31[2] * d2 + c12[2] * d3) * inv,
    ])
}

/// Computes exact unit outward normal of a 2D edge `ei` at world point `p`.
fn edge_outward_normal_at(cx: &Complex, ei: u32, p: V3) -> Option<V3> {
    if cx.dim != 2 || (ei as usize) >= cx.edges.len() {
        return None;
    }
    let pi = cx.iv(p);
    let (t, _) = cx.edge_closest(ei, [pi[0], pi[1]]);
    let n2 = cx.outward_normal(ei, t);
    let nw = cx.wv([n2[0], n2[1], 0.0]);
    let nl = norm3(nw);
    if nl <= 1e-30 {
        None
    } else {
        Some(mul3(nw, 1.0 / nl))
    }
}

/// Computes the exact outward unit normal of 3D face `fi` at world point `p`, consistent with
/// `Complex::facet_normals` (outward toward void for boundary faces, from `first` to `second` for interfaces).
fn face_outward_normal_at(cx: &Complex, fi: u32, p: V3) -> Option<V3> {
    if cx.dim != 3 {
        return None;
    }
    let f = cx.faces.get(fi as usize)?;
    let sign = if f.first.is_none() { -1.0 } else { 1.0 };

    // TaggedPlc (`plc3`) backend
    if cx.stack.is_none() && cx.planar.is_empty() {
        let cx3 = cx.complex3.as_deref()?;
        let surf = cx3.surface_of(fi)?;
        let mut s_align = 1.0;
        if let Some(plc) = &cx3.tagged_plc {
            for t in plc.tris.iter().filter(|t| t.face_id.0 == fi) {
                let p0 = plc.verts[t.v[0] as usize];
                let p1 = plc.verts[t.v[1] as usize];
                let p2 = plc.verts[t.v[2] as usize];
                let cr = cross3(sub3(p1, p0), sub3(p2, p0));
                if norm3(cr) > 1e-30 {
                    let tri_n = unit3(cr);
                    let cen = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);
                    if dot3(surf.normal(cen), tri_n) < 0.0 {
                        s_align = -1.0;
                    }
                    break;
                }
            }
        }
        let n = unit3(surf.normal(p));
        if norm3(n) <= 0.5 {
            return None;
        }
        return Some(mul3(n, s_align * sign));
    }

    match f.geom {
        FaceGeom::Planar { plane, .. } => {
            let pd = cx.planar.get(plane as usize)?;
            Some(unit3(cx.wv(mul3(pd.n, sign))))
        }
        FaceGeom::Cap { .. } => Some(unit3(cx.wv([0.0, 0.0, sign]))),
        FaceGeom::Lateral { edge, .. } => {
            let ov = &cx.stack.as_ref()?.overlay;
            let pi = cx.iv(p);
            let (t, _) = ov.edge_closest(edge, [pi[0], pi[1]]);
            let n2 = ov.edge_normal(edge, t);
            Some(unit3(cx.wv([sign * n2[0], sign * n2[1], 0.0])))
        }
        FaceGeom::Quadric(b) => {
            let pi = cx.iv(p);
            let n = b.normal(pi);
            if norm3(n) <= 1e-30 {
                return None;
            }
            Some(unit3(cx.wv(mul3(n, sign))))
        }
    }
}

fn roles_compatible(face_role: &str, entry_role: &str) -> bool {
    if face_role == entry_role {
        return true;
    }
    let a = face_role.strip_prefix("side:").unwrap_or(face_role);
    let b = entry_role.strip_prefix("side:").unwrap_or(entry_role);
    a == b
}

fn prov_matches_entry(provs: &[Prov], entry: &DualSurfaceEntry) -> (bool, bool) {
    let mut feat_inst_match = false;
    let mut role_match = false;
    for pr in provs {
        for (fid, inst) in &entry.owners {
            if pr.feature == *fid && pr.instance == *inst {
                feat_inst_match = true;
                if roles_compatible(&pr.role, &entry.role) {
                    role_match = true;
                }
            }
        }
    }
    (feat_inst_match, role_match)
}

fn match_best_surface_entry(
    provs: &[Prov],
    sample_pairs: &[(V3, V3)],
    entries: &[DualSurfaceEntry],
    diag: f64,
    dist_tol: f64,
    norm_tol: f64,
) -> Option<SurfaceVelocity> {
    // Priority tiers:
    // 0 = exact (feature, instance, role) match + geometric coincidence
    // 1 = (feature, instance) match + geometric coincidence
    // 2 = geometric coincidence fallback (e.g. merged/interface/normalized faces)
    let mut best: Option<(u8, f64, SurfaceVelocity)> = None;
    for entry in entries {
        let (fi_match, r_match) = prov_matches_entry(provs, entry);
        let tier: u8 = if fi_match && r_match {
            0
        } else if fi_match {
            1
        } else {
            2
        };
        if let Some((best_tier, _, _)) = &best {
            if tier > *best_tier {
                continue;
            }
        }

        let mut max_dist = 0.0_f64;
        let mut min_align = 1.0_f64;
        let mut sign_ref: Option<f64> = None;
        let mut valid = true;
        for &(p, n_face) in sample_pairs {
            let Some((sd, n_surf, _)) = entry.surf.eval_raw(p) else {
                valid = false;
                break;
            };
            max_dist = max_dist.max(sd.abs());
            if max_dist > dist_tol {
                valid = false;
                break;
            }
            let d = dot3(n_surf, n_face);
            let align = d.abs();
            if align < norm_tol {
                valid = false;
                break;
            }
            let s = if d >= 0.0 { 1.0 } else { -1.0 };
            if let Some(sr) = sign_ref {
                if sr != s {
                    valid = false;
                    break;
                }
            } else {
                sign_ref = Some(s);
            }
            min_align = min_align.min(align);
        }
        if !valid {
            continue;
        }
        let score = max_dist + (1.0 - min_align) * diag;
        let replace = match &best {
            None => true,
            Some((bt, bs, _)) => tier < *bt || (tier == *bt && score < *bs),
        };
        if replace {
            best = Some((tier, score, entry.surf.clone()));
        }
    }
    best.map(|(_, _, surf)| surf)
}

fn eval_surface_velocity_map_with_collected(
    ev: &Evaluated,
    collected: &CollectedDualModel,
) -> BTreeMap<u32, SurfaceVelocity> {
    let mut out = BTreeMap::new();
    let Some(cx) = ev.complex.as_ref() else {
        return out;
    };
    let entries = &collected.entries;
    let diag = ev.bounds().diagonal().max(1.0);
    let dist_tol = 2e-4 * diag;
    let norm_tol = 1.0 - 2e-3;

    if cx.dim == 2 {
        for ei in 0..cx.edges.len() as u32 {
            let e = &cx.edges[ei as usize];
            let (c, t0, t1) = cx.curve_of(ei);
            let mut sample_pairs: Vec<(V3, V3)> = Vec::new();
            for &u in &[0.125, 0.375, 0.625, 0.875] {
                let t = t0 + (t1 - t0) * u;
                let q2 = c.eval(t);
                let pw = cx.wv([q2[0], q2[1], 0.0]);
                let n2 = cx.outward_normal(ei, t);
                let nw = cx.wv([n2[0], n2[1], 0.0]);
                let nl = norm3(nw);
                if nl > 1e-12 {
                    sample_pairs.push((pw, mul3(nw, 1.0 / nl)));
                }
            }
            if sample_pairs.is_empty() {
                continue;
            }
            let surf = match_best_surface_entry(&e.prov, &sample_pairs, entries, diag, dist_tol, norm_tol)
                .unwrap_or(SurfaceVelocity::Zero);
            out.insert(ei, surf);
        }
        return out;
    }

    if cx.dim != 3 || cx.faces.is_empty() {
        return out;
    }

    for fi in 0..cx.faces.len() as u32 {
        let f = &cx.faces[fi as usize];
        let mut samples = cx.facet_samples(fi);
        if samples.is_empty() {
            samples.push(f.bbox.center());
        }
        let surf_opt = if cx.stack.is_none() && cx.planar.is_empty() {
            cx.complex3.as_deref().and_then(|c3| c3.surface_of(fi))
        } else {
            None
        };
        // Keep a compact representative subset of sample points projected onto any exact Surface3.
        let mut sample_pairs: Vec<(V3, V3)> = Vec::new();
        for &p_raw in samples.iter().take(12) {
            let p = surf_opt.map_or(p_raw, |s| s.project(p_raw).p);
            if let Some(n) = face_outward_normal_at(cx, fi, p) {
                sample_pairs.push((p, n));
            }
        }
        if sample_pairs.is_empty() {
            continue;
        }
        let surf = match_best_surface_entry(&f.prov, &sample_pairs, entries, diag, dist_tol, norm_tol)
            .unwrap_or(SurfaceVelocity::Zero);
        out.insert(fi, surf);
    }
    out
}

/// Evaluates the exact spatial [`SurfaceVelocity`] law for every 3D face (or 2D edge) index in `ev`.
pub fn eval_surface_velocity_map(ev: &Evaluated, param: &str) -> BTreeMap<u32, SurfaceVelocity> {
    let Some(cx) = ev.complex.as_ref() else {
        return BTreeMap::new();
    };
    if (cx.dim != 2 && cx.dim != 3) || (cx.dim == 2 && cx.edges.is_empty()) || (cx.dim == 3 && cx.faces.is_empty()) {
        return BTreeMap::new();
    }
    let Some(denv) = build_param_dual_env(&ev.list, param) else {
        return BTreeMap::new();
    };
    let collected = collect_dual_surfaces(&ev.list, param, &denv);
    eval_surface_velocity_map_with_collected(ev, &collected)
}

/// Computes the length-weighted mean outward normal velocity over 2D edge `ei`.
fn integrate_edge_vn_2d(cx: &Complex, ei: u32, law: &SurfaceVelocity) -> f64 {
    if matches!(law, SurfaceVelocity::Zero) || (ei as usize) >= cx.edges.len() {
        return 0.0;
    }
    let (c, t0, t1) = cx.curve_of(ei);
    let mut sum_vn = 0.0;
    let mut sum_w = 0.0;
    let is_full_periodic = matches!(c, crate::curve::Curve::Circle { .. } | crate::curve::Curve::Ellipse { .. })
        && ((t1 - t0).abs() - TAU).abs() <= 1e-10;
    if is_full_periodic {
        const N_PER: usize = 32;
        for k in 0..N_PER {
            let t = t0 + (t1 - t0) * ((k as f64) + 0.5) / (N_PER as f64);
            let q2 = c.eval(t);
            let w = norm2(c.deriv(t));
            let pw = cx.wv([q2[0], q2[1], 0.0]);
            let n2 = cx.outward_normal(ei, t);
            let nw = cx.wv([n2[0], n2[1], 0.0]);
            let nl = norm3(nw);
            if nl > 1e-30 && w > 0.0 {
                sum_vn += w * law.normal_velocity_along(pw, mul3(nw, 1.0 / nl));
                sum_w += w;
            }
        }
    } else {
        let t_mid = 0.5 * (t0 + t1);
        let t_half = 0.5 * (t1 - t0);
        for &(xi, wi) in &GL16 {
            let t = t_mid + t_half * xi;
            let q2 = c.eval(t);
            let w = wi * norm2(c.deriv(t));
            let pw = cx.wv([q2[0], q2[1], 0.0]);
            let n2 = cx.outward_normal(ei, t);
            let nw = cx.wv([n2[0], n2[1], 0.0]);
            let nl = norm3(nw);
            if nl > 1e-30 && w > 0.0 {
                sum_vn += w * law.normal_velocity_along(pw, mul3(nw, 1.0 / nl));
                sum_w += w;
            }
        }
    }
    if sum_w > 0.0 {
        sum_vn / sum_w
    } else {
        let tm = 0.5 * (t0 + t1);
        let q2 = c.eval(tm);
        let pw = cx.wv([q2[0], q2[1], 0.0]);
        edge_outward_normal_at(cx, ei, pw).map_or(0.0, |n| law.normal_velocity_along(pw, n))
    }
}

/// Computes the exact 2D area centroid of a region `cell` in a 2D `Complex` (planar face or stack overlay).
fn complex_region_centroid_2d(cx2: &Complex, cell: u32) -> Option<V2> {
    let reg = cx2.regions.get(cell as usize)?;
    let mut area2 = 0.0;
    let mut cx_acc = 0.0;
    let mut cy_acc = 0.0;
    for &li in &reg.loops {
        let lp = &cx2.loops[li as usize];
        for &(ei, fwd) in &lp.edges {
            let (c, t0, t1) = cx2.curve_of(ei);
            let n_seg: usize = match c {
                crate::curve::Curve::Line { .. } => 1,
                _ => 32,
            };
            let (ta, tb) = if fwd { (t0, t1) } else { (t1, t0) };
            let mut prev = c.eval(ta);
            for k in 1..=n_seg {
                let t = ta + (tb - ta) * (k as f64) / (n_seg as f64);
                let cur = c.eval(t);
                let cr = prev[0] * cur[1] - cur[0] * prev[1];
                area2 += cr;
                cx_acc += (prev[0] + cur[0]) * cr;
                cy_acc += (prev[1] + cur[1]) * cr;
                prev = cur;
            }
        }
    }
    if area2.abs() <= 1e-30 {
        None
    } else {
        Some([cx_acc / (3.0 * area2), cy_acc / (3.0 * area2)])
    }
}

/// Computes the area-weighted mean outward normal velocity over face `fi` so `face_vn[fi] * area`
/// equals the exact Reynolds transport flux `integral_{F_i} v_n(p) dA`.
fn integrate_face_vn(cx: &Complex, fi: u32, law: &SurfaceVelocity) -> f64 {
    if matches!(law, SurfaceVelocity::Zero) {
        return 0.0;
    }
    let f = &cx.faces[fi as usize];

    // 1. TaggedPlc (`plc3`): exact triangle-area-weighted integration over the face's triangles.
    if cx.stack.is_none() && cx.planar.is_empty() {
        if let Some(cx3) = cx.complex3.as_deref() {
            if let Some(plc) = &cx3.tagged_plc {
                let surf = cx3.surface_of(fi);
                let mut sum_vn_a = 0.0;
                let mut sum_a = 0.0;
                for t in plc.tris.iter().filter(|t| t.face_id.0 == fi) {
                    let p0 = plc.verts[t.v[0] as usize];
                    let p1 = plc.verts[t.v[1] as usize];
                    let p2 = plc.verts[t.v[2] as usize];
                    let area = 0.5 * norm3(cross3(sub3(p1, p0), sub3(p2, p0)));
                    if area <= 0.0 {
                        continue;
                    }
                    let cen_raw = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);
                    let cen = surf.map_or(cen_raw, |s| s.project(cen_raw).p);
                    if let Some(n_out) = face_outward_normal_at(cx, fi, cen) {
                        sum_vn_a += area * law.normal_velocity_along(cen, n_out);
                        sum_a += area;
                    }
                }
                if sum_a > 0.0 {
                    return sum_vn_a / sum_a;
                }
            }
        }
    }

    // 2. Planar / LayerStack exact analytic quadrature
    match f.geom {
        FaceGeom::Planar { plane, cell } if !cx.planar.is_empty() => {
            if let Some(pd) = cx.planar.get(plane as usize) {
                let q2 = complex_region_centroid_2d(&pd.cx, cell)
                    .unwrap_or_else(|| pd.cx.regions[cell as usize].bbox.center()[0..2].try_into().unwrap());
                let p = cx.wv(cx.plane_lift(plane, q2));
                if let Some(n_out) = face_outward_normal_at(cx, fi, p) {
                    return law.normal_velocity_along(p, n_out);
                }
            }
        }
        FaceGeom::Cap { cell, z } if cx.stack.is_some() => {
            let ov = &cx.stack.as_ref().unwrap().overlay;
            let q2 = complex_region_centroid_2d(ov, cell).unwrap_or_else(|| {
                [ov.regions[cell as usize].bbox.center()[0], ov.regions[cell as usize].bbox.center()[1]]
            });
            let p = cx.wv([q2[0], q2[1], z]);
            if let Some(n_out) = face_outward_normal_at(cx, fi, p) {
                return law.normal_velocity_along(p, n_out);
            }
        }
        FaceGeom::Lateral { edge, z0, z1 } if cx.stack.is_some() => {
            let ov = &cx.stack.as_ref().unwrap().overlay;
            let (c, t0, t1) = ov.curve_of(edge);
            let z_mid = 0.5 * (z0 + z1);
            let z_half = 0.5 * (z1 - z0);
            let z_nodes = [z_mid - z_half / 3.0_f64.sqrt(), z_mid + z_half / 3.0_f64.sqrt()];
            let mut sum_vn = 0.0;
            let mut sum_w = 0.0;
            let is_full_periodic =
                matches!(c, crate::curve::Curve::Circle { .. } | crate::curve::Curve::Ellipse { .. })
                    && ((t1 - t0).abs() - TAU).abs() <= 1e-10;
            if is_full_periodic {
                const N_PER: usize = 32;
                for k in 0..N_PER {
                    let t = t0 + (t1 - t0) * ((k as f64) + 0.5) / (N_PER as f64);
                    let q2 = c.eval(t);
                    let w = norm2(c.deriv(t));
                    for &z in &z_nodes {
                        let p = cx.wv([q2[0], q2[1], z]);
                        if let Some(n_out) = face_outward_normal_at(cx, fi, p) {
                            sum_vn += w * law.normal_velocity_along(p, n_out);
                            sum_w += w;
                        }
                    }
                }
            } else {
                let t_mid = 0.5 * (t0 + t1);
                let t_half = 0.5 * (t1 - t0);
                for &(xi, wi) in &GL16 {
                    let t = t_mid + t_half * xi;
                    let q2 = c.eval(t);
                    let w = wi * norm2(c.deriv(t));
                    for &z in &z_nodes {
                        let p = cx.wv([q2[0], q2[1], z]);
                        if let Some(n_out) = face_outward_normal_at(cx, fi, p) {
                            sum_vn += w * law.normal_velocity_along(p, n_out);
                            sum_w += w;
                        }
                    }
                }
            }
            if sum_w > 0.0 {
                return sum_vn / sum_w;
            }
        }
        FaceGeom::Quadric(b) => {
            let mut sum_vn = 0.0;
            let mut sum_w = 0.0;
            let n_u = 16usize;
            if let crate::prim::Body::Torus { big, small, .. } = b {
                // Both u and v are periodic on [0, 1): uniform midpoint rule is spectrally exact.
                let n_v = 32usize;
                for iu in 0..n_u {
                    let u = (iu as f64 + 0.5) / (n_u as f64);
                    for iv in 0..n_v {
                        let v = (iv as f64 + 0.5) / (n_v as f64);
                        let pi = b.point_at(u, v);
                        let w = (big + small * (TAU * v).cos()).abs();
                        if w <= 0.0 {
                            continue;
                        }
                        let pw = cx.wv(pi);
                        if let Some(n_out) = face_outward_normal_at(cx, fi, pw) {
                            sum_vn += w * law.normal_velocity_along(pw, n_out);
                            sum_w += w;
                        }
                    }
                }
            } else {
                for iu in 0..n_u {
                    let u = (iu as f64 + 0.5) / (n_u as f64);
                    for &(xi, wi) in &GL16 {
                        let v = 0.5 * (xi + 1.0);
                        let pi = b.point_at(u, v);
                        let jac = match b {
                            crate::prim::Body::Sphere { .. } => (std::f64::consts::PI * v).sin(),
                            crate::prim::Body::Torus { .. } => unreachable!(),
                            crate::prim::Body::Cone { r0, r1, .. } | crate::prim::Body::ConeSide { r0, r1, .. } => {
                                r0 + (r1 - r0) * v
                            }
                            crate::prim::Body::Disk { r, .. } => r * v,
                            crate::prim::Body::Annulus { r_in, r_out, .. } => r_in + (r_out - r_in) * v,
                            crate::prim::Body::CylSide { .. } => 1.0,
                        };
                        let w = wi * jac.abs();
                        if w <= 0.0 {
                            continue;
                        }
                        let pw = cx.wv(pi);
                        if let Some(n_out) = face_outward_normal_at(cx, fi, pw) {
                            sum_vn += w * law.normal_velocity_along(pw, n_out);
                            sum_w += w;
                        }
                    }
                }
            }
            if sum_w > 0.0 {
                return sum_vn / sum_w;
            }
        }
        _ => {}
    }

    // Fallback: evaluate at face bbox center.
    let p = f.bbox.center();
    face_outward_normal_at(cx, fi, p).map_or(0.0, |n| law.normal_velocity_along(p, n))
}

/// Solves a 3x3 linear system `a * x = b` via partial-pivoted Gaussian elimination.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<V3> {
    for col in 0..3 {
        let mut piv = col;
        let mut max_v = a[col][col].abs();
        for (row, rdata) in a.iter().enumerate().skip(col + 1) {
            let v = rdata[col].abs();
            if v > max_v {
                max_v = v;
                piv = row;
            }
        }
        if !max_v.is_finite() || max_v <= 1e-13 {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let diag = a[col][col];
        let pivot_row = a[col];
        for row in (col + 1)..3 {
            let f = a[row][col] / diag;
            a[row][col] = 0.0;
            for (dst, &src) in a[row][(col + 1)..3].iter_mut().zip(&pivot_row[(col + 1)..3]) {
                *dst -= f * src;
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut rhs = b[i];
        for j in (i + 1)..3 {
            rhs -= a[i][j] * x[j];
        }
        let d = a[i][i];
        if d.abs() <= 1e-13 {
            return None;
        }
        x[i] = rhs / d;
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}

fn match_vertex_hint(p: V3, collected: &CollectedDualModel, diag: f64) -> Option<V3> {
    let pt_tol = 1e-4 * diag;
    let mut best_pt: Option<(f64, V3)> = None;
    for &(hp, hdp) in &collected.point_hints {
        let d = norm3(sub3(p, hp));
        if d <= pt_tol && best_pt.is_none_or(|(bd, _)| d < bd) {
            best_pt = Some((d, hdp));
        }
    }
    if let Some((_, hdp)) = best_pt {
        return Some(hdp);
    }

    let c_tol = 5e-4 * diag;
    let mut best_c: Option<(f64, V3)> = None;
    for ch in &collected.circle_hints {
        let c_val = [ch.center[0].val, ch.center[1].val, ch.center[2].val];
        let u_val = [ch.u_ax[0].val, ch.u_ax[1].val, ch.u_ax[2].val];
        let v_val = [ch.v_ax[0].val, ch.v_ax[1].val, ch.v_ax[2].val];
        let n_val = unit3(cross3(u_val, v_val));
        if norm3(n_val) <= 0.5 {
            continue;
        }
        let rel = sub3(p, c_val);
        let plane_err = dot3(rel, n_val).abs();
        let cu = dot3(rel, u_val);
        let cv = dot3(rel, v_val);
        let rho = cu.hypot(cv);
        let rad_err = (rho - ch.radius.val).abs();
        let err = plane_err.max(rad_err);
        if err <= c_tol && rho > 1e-12 && best_c.is_none_or(|(be, _)| err < be) {
            let cos_phi = cu / rho;
            let sin_phi = cv / rho;
            let r_u = Dual::constant(cos_phi) * ch.radius;
            let r_v = Dual::constant(sin_phi) * ch.radius;
            let hdp = [
                ch.center[0].deriv + (ch.u_ax[0] * r_u + ch.v_ax[0] * r_v).deriv,
                ch.center[1].deriv + (ch.u_ax[1] * r_u + ch.v_ax[1] * r_v).deriv,
                ch.center[2].deriv + (ch.u_ax[2] * r_u + ch.v_ax[2] * r_v).deriv,
            ];
            best_c = Some((err, hdp));
        }
    }
    if let Some((_, hdp)) = best_c {
        return Some(hdp);
    }

    let cv_tol = 2e-4 * diag;
    let mut best_cv: Option<(f64, V3)> = None;
    for s in &collected.curve_dp_hints {
        let Some((uv, _)) = s.project_uv_primal(p) else {
            continue;
        };
        let Some(pd) = s.eval_dual([Dual::constant(uv[0]), Dual::constant(uv[1])]) else {
            continue;
        };
        let d = norm3(sub3(p, [pd[0].val, pd[1].val, pd[2].val]));
        if d <= cv_tol && best_cv.is_none_or(|(bd, _)| d < bd) {
            best_cv = Some((d, [pd[0].deriv, pd[1].deriv, pd[2].deriv]));
        }
    }
    best_cv.map(|(_, hdp)| hdp)
}

/// Solves the exact rank-aware vertex velocity system `n_i . dp = vn_i`, projecting an analytical
/// nullspace `hint` onto `ker(N)` whenever `rank(N) < 3` (e.g. G^1 tangent seams and corners).
fn solve_vertex_velocity_with_hint(constraints: &[(V3, f64)], hint: Option<V3>) -> V3 {
    if constraints.is_empty() {
        return hint.unwrap_or([0.0; 3]);
    }

    let rank_eps: f64 = if hint.is_some() { 1e-4 } else { 1e-6 };

    // Step 1: Merge duplicate / parallel normal constraints deterministically.
    let mut merged: Vec<(V3, f64, usize)> = Vec::new();
    for &(n_raw, vn) in constraints {
        let nl = norm3(n_raw);
        if nl <= 1e-12 || !vn.is_finite() {
            continue;
        }
        let n = mul3(n_raw, 1.0 / nl);
        let mut found = false;
        for (mn, mvn, cnt) in &mut merged {
            let d = dot3(*mn, n);
            if d.abs() >= 1.0 - 1e-8 {
                let s = if d >= 0.0 { 1.0 } else { -1.0 };
                *mvn += s * vn;
                *cnt += 1;
                found = true;
                break;
            }
        }
        if !found {
            merged.push((n, vn, 1));
        }
    }
    if merged.is_empty() {
        return hint.unwrap_or([0.0; 3]);
    }
    let rows: Vec<(V3, f64)> = merged.into_iter().map(|(n, s, c)| (n, s / (c as f64))).collect();

    // Select maximally linearly independent basis rows (r0, r1, r2).
    let r0 = 0usize;
    let q0 = rows[r0].0;

    let mut r1: Option<usize> = None;
    let mut best_p1 = 0.0_f64;
    let mut best_u1 = [0.0; 3];
    for (i, &(n, _)) in rows.iter().enumerate().skip(1) {
        let perp = sub3(n, mul3(q0, dot3(n, q0)));
        let l = norm3(perp);
        if l > best_p1 {
            best_p1 = l;
            best_u1 = perp;
            r1 = Some(i);
        }
    }
    if best_p1 <= rank_eps {
        // Rank 1: smooth single surface (or parallel coplanar faces).
        let avg_v: f64 =
            rows.iter().map(|&(n, b)| if dot3(n, q0) >= 0.0 { b } else { -b }).sum::<f64>() / (rows.len() as f64);
        let u_row = mul3(q0, avg_v);
        if let Some(h) = hint {
            let h_null = sub3(h, mul3(q0, dot3(h, q0)));
            return add3(u_row, h_null);
        }
        return u_row;
    }

    let r1 = r1.unwrap();
    let q1 = mul3(best_u1, 1.0 / best_p1);
    let q2 = unit3(cross3(q0, q1));

    let mut best_p2 = 0.0_f64;
    let mut r2: Option<usize> = None;
    for (i, &(n, _)) in rows.iter().enumerate() {
        if i == r0 || i == r1 {
            continue;
        }
        let c = dot3(n, q2).abs();
        if c > best_p2 {
            best_p2 = c;
            r2 = Some(i);
        }
    }

    if best_p2 <= rank_eps {
        // Rank 2: crease between two (or more coaxial) transverse surfaces.
        let u_row = if rows.len() == 2 {
            let (n0, b0) = rows[0];
            let (n1, b1) = rows[1];
            let c = dot3(n0, n1);
            let det = 1.0 - c * c;
            if det.abs() > 1e-14 {
                let y0 = (b0 - c * b1) / det;
                let y1 = (b1 - c * b0) / det;
                add3(mul3(n0, y0), mul3(n1, y1))
            } else {
                mul3(q0, b0)
            }
        } else {
            let mut g00 = 0.0;
            let mut g01 = 0.0;
            let mut g11 = 0.0;
            let mut rhs0 = 0.0;
            let mut rhs1 = 0.0;
            for &(n, b) in &rows {
                let a0 = dot3(n, q0);
                let a1 = dot3(n, q1);
                g00 += a0 * a0;
                g01 += a0 * a1;
                g11 += a1 * a1;
                rhs0 += a0 * b;
                rhs1 += a1 * b;
            }
            let det = g00 * g11 - g01 * g01;
            if det.abs() <= 1e-14 {
                mul3(q0, rows[r0].1)
            } else {
                let u0 = (g11 * rhs0 - g01 * rhs1) / det;
                let u1 = (g00 * rhs1 - g01 * rhs0) / det;
                add3(mul3(q0, u0), mul3(q1, u1))
            }
        };
        if let Some(h) = hint {
            return add3(u_row, mul3(q2, dot3(h, q2)));
        }
        return u_row;
    }

    // Rank 3: exact 3x3 partial-pivoted solve on the 3 best-conditioned independent faces.
    let r2 = r2.unwrap();
    let a = [rows[r0].0, rows[r1].0, rows[r2].0];
    let b = [rows[r0].1, rows[r1].1, rows[r2].1];
    if let Some(x) = solve_3x3(a, b) {
        if rows.len() == 3 {
            return x;
        }
        let max_res = rows.iter().map(|&(n, bi)| (dot3(n, x) - bi).abs()).fold(0.0_f64, f64::max);
        let scale = rows.iter().map(|&(_, bi)| bi.abs()).fold(1.0_f64, f64::max);
        if max_res <= 1e-10 * scale {
            return x;
        }
    }

    let mut ata = [[0.0; 3]; 3];
    let mut atb = [0.0; 3];
    for &(n, bi) in &rows {
        for i in 0..3 {
            atb[i] += n[i] * bi;
            for j in 0..3 {
                ata[i][j] += n[i] * n[j];
            }
        }
    }
    solve_3x3(ata, atb).unwrap_or_else(|| hint.unwrap_or([0.0; 3]))
}

/// Computes exact post-construction design velocities (`face_vn`, `vertex_dp`, and spatially
/// varying `face_laws`) for design parameter `param`.
pub fn compute_design_velocities(ev: &Evaluated, param: &str) -> DesignVelocityField {
    let Some(cx) = ev.complex.as_ref() else {
        return DesignVelocityField { param: param.to_string(), ..Default::default() };
    };
    if cx.dim != 2 && cx.dim != 3 {
        return DesignVelocityField { param: param.to_string(), ..Default::default() };
    }
    let Some(denv) = build_param_dual_env(&ev.list, param) else {
        let nf = if cx.dim == 2 { cx.edges.len() } else { cx.faces.len() };
        return DesignVelocityField {
            param: param.to_string(),
            face_vn: vec![0.0; nf],
            vertex_dp: vec![[0.0; 3]; cx.vertices.len()],
            face_laws: BTreeMap::new(),
        };
    };

    let collected = collect_dual_surfaces(&ev.list, param, &denv);
    let face_laws = eval_surface_velocity_map_with_collected(ev, &collected);
    let diag = ev.bounds().diagonal().max(1.0);

    if cx.dim == 2 {
        let ne = cx.edges.len();
        let mut face_vn = vec![0.0; ne];
        for ei in 0..ne as u32 {
            if let Some(law) = face_laws.get(&ei) {
                face_vn[ei as usize] = integrate_edge_vn_2d(cx, ei, law);
            }
        }
        let nv = cx.vertices.len();
        let mut vert_edges: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); nv];
        for (ei, e) in cx.edges.iter().enumerate() {
            let v0 = e.v0 as usize;
            let v1 = e.v1 as usize;
            if v0 < nv {
                vert_edges[v0].insert(ei as u32);
            }
            if v1 < nv {
                vert_edges[v1].insert(ei as u32);
            }
        }
        let plane_n = unit3(cx.wv([0.0, 0.0, 1.0]));
        let mut vertex_dp = vec![[0.0; 3]; nv];
        for vi in 0..nv {
            let p = cx.vertices[vi].p;
            let mut constraints: Vec<(V3, f64)> = Vec::with_capacity(vert_edges[vi].len() + 1);
            constraints.push((plane_n, 0.0));
            let inc_edges: Vec<u32> = vert_edges[vi].iter().copied().collect();
            let first_curved_law = inc_edges.first().and_then(|ei| face_laws.get(ei)).filter(|l| {
                !matches!(l, SurfaceVelocity::Zero | SurfaceVelocity::Plane { .. })
                    && inc_edges.iter().all(|ej| face_laws.get(ej) == Some(*l))
            });
            if let Some(law) = first_curved_law {
                if let Some((_, n_s, vn_s)) = law.eval_raw(p) {
                    constraints.push((n_s, vn_s));
                }
            } else {
                for &ei in &inc_edges {
                    let e = &cx.edges[ei as usize];
                    let t_v = if e.v0 as usize == vi {
                        e.t0
                    } else if e.v1 as usize == vi {
                        e.t1
                    } else {
                        let pi = cx.iv(p);
                        cx.edge_closest(ei, [pi[0], pi[1]]).0
                    };
                    let n2 = cx.outward_normal(ei, t_v);
                    let nw = cx.wv([n2[0], n2[1], 0.0]);
                    let nl = norm3(nw);
                    if nl > 1e-30 {
                        let n_out = mul3(nw, 1.0 / nl);
                        let vn =
                            face_laws.get(&ei).map_or(face_vn[ei as usize], |law| law.normal_velocity_along(p, n_out));
                        constraints.push((n_out, vn));
                    }
                }
            }
            let hint = match_vertex_hint(p, &collected, diag);
            vertex_dp[vi] = solve_vertex_velocity_with_hint(&constraints, hint);
        }
        return DesignVelocityField { param: param.to_string(), face_vn, vertex_dp, face_laws };
    }

    let nf = cx.faces.len();
    let mut face_vn = vec![0.0; nf];
    for fi in 0..nf as u32 {
        if let Some(law) = face_laws.get(&fi) {
            face_vn[fi as usize] = integrate_face_vn(cx, fi, law);
        }
    }

    let nv = cx.vertices.len();
    let mut vert_faces: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); nv];
    for e in &cx.edges3 {
        let v0 = e.v0 as usize;
        let v1 = e.v1 as usize;
        for &fi in &e.faces {
            if v0 < nv {
                vert_faces[v0].insert(fi);
            }
            if v1 < nv {
                vert_faces[v1].insert(fi);
            }
        }
    }

    // Map each 2D LayerStack overlay edge to one of its extruded 3D lateral faces so overlay-imprint
    // T-junction vertices at other z levels inherit their exact lateral motion for conforming Morphing.
    let mut ov_edge_to_lat: BTreeMap<u32, u32> = BTreeMap::new();
    if cx.stack.is_some() {
        for (fi, f) in cx.faces.iter().enumerate() {
            if let FaceGeom::Lateral { edge, .. } = f.geom {
                ov_edge_to_lat.entry(edge).or_insert(fi as u32);
            }
        }
    }

    let mut vertex_dp = vec![[0.0; 3]; nv];
    for vi in 0..nv {
        let p = cx.vertices[vi].p;
        if vert_faces[vi].is_empty() {
            // Isolated vertex (no incident crease edges): find faces passing through `p`.
            for fi in 0..nf as u32 {
                if let Some(law) = face_laws.get(&fi) {
                    if let Some((sd, _, _)) = law.eval_raw(p) {
                        if sd.abs() <= 1e-5 * diag {
                            vert_faces[vi].insert(fi);
                        }
                    }
                }
            }
        }
        // For LayerStack vertices, also include lateral faces from incident 2D overlay edges so
        // overlay-imprint vertices (e.g. on substrate/cladding caps above/below an interior ridge)
        // receive their exact 2D overlay displacement.
        if let Some(st) = cx.stack.as_deref() {
            let pi = cx.iv(p);
            let p2 = [pi[0], pi[1]];
            let ov = &st.overlay;
            let vtol = (1e-6 * diag).max(10.0 * cx.tol);
            if let Some(ov_v) = ov.vertices.iter().find(|v| dist2([v.p[0], v.p[1]], p2) <= vtol) {
                for &oe in &ov_v.edges {
                    if let Some(&lat_fi) = ov_edge_to_lat.get(&oe) {
                        vert_faces[vi].insert(lat_fi);
                    }
                }
            }
        }
        let mut constraints: Vec<(V3, f64)> = Vec::with_capacity(vert_faces[vi].len());
        for &fi in &vert_faces[vi] {
            if let Some(n_out) = face_outward_normal_at(cx, fi, p) {
                let vn = face_laws.get(&fi).map_or(face_vn[fi as usize], |law| law.normal_velocity_along(p, n_out));
                constraints.push((n_out, vn));
            }
        }
        let hint = match_vertex_hint(p, &collected, diag);
        vertex_dp[vi] = solve_vertex_velocity_with_hint(&constraints, hint);
    }

    DesignVelocityField { param: param.to_string(), face_vn, vertex_dp, face_laws }
}
