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

use crate::complex::{Complex, FaceGeom, Prov};
use crate::eval::Evaluated;
use crate::expr::{Dual, Env, Expr};
use crate::math::*;
use crate::model::{Axis, Feature, FeatureId, FeatureList, Op, PatternKind, TStep};
use crate::scene::{axis_perm, cap_role, stack_axis};
use std::collections::{BTreeMap, BTreeSet};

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
        let pm = axis_perm(axis);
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

#[inline]
fn dual_dot3(a: [Dual; 3], b: [Dual; 3]) -> Dual {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn dual_norm3(a: [Dual; 3]) -> Dual {
    dual_dot3(a, a).sqrt()
}

#[inline]
fn dual_unit3(a: [Dual; 3]) -> [Dual; 3] {
    let n = dual_norm3(a);
    if n.val <= 1e-300 {
        return [Dual::constant(0.0); 3];
    }
    [a[0] / n, a[1] / n, a[2] / n]
}

/// Transform a primal local gradient `g_loc` into the world frame via `M^{-T} g_loc`
/// (exact gradient of `F(M^{-1}(p - t))` with respect to `p`).
#[inline]
fn world_grad_from_inv_aff(inv_aff: &Aff3, g_loc: V3) -> V3 {
    // q = M^{-1} p + t_inv  =>  dq_j / dp_i = inv_aff.m[j][i]
    // dF / dp_i = sum_j g_loc[j] * inv_aff.m[j][i]
    [
        g_loc[0] * inv_aff.m[0][0] + g_loc[1] * inv_aff.m[1][0] + g_loc[2] * inv_aff.m[2][0],
        g_loc[0] * inv_aff.m[0][1] + g_loc[1] * inv_aff.m[1][1] + g_loc[2] * inv_aff.m[2][1],
        g_loc[0] * inv_aff.m[0][2] + g_loc[1] * inv_aff.m[1][2] + g_loc[2] * inv_aff.m[2][2],
    ]
}

/// Exact analytical surface velocity kernel for one parametric 3D surface carrier.
#[derive(Clone, Copy, Debug, PartialEq)]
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
        match *self {
            Self::Zero => None,
            Self::Plane { n, d } => {
                let nv = [n[0].val, n[1].val, n[2].val];
                let nl = norm3(nv);
                if nl <= 1e-30 {
                    return None;
                }
                let f = dual_dot3(n, pd) - d;
                let sd = f.val / nl;
                let vn = -f.deriv / nl;
                Some((sd, mul3(nv, 1.0 / nl), vn))
            }
            Self::Cylinder { inv_pose, rx, ry } => {
                let q = inv_pose.apply(pd);
                let u = q[0] / rx;
                let v = q[1] / ry;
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
                let f = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - r * r;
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
                let slope = (r1 - r0) / h;
                let r_at_z = r0 + slope * q[2];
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
                let dr = rho - major;
                let f = dr * dr + q[2] * q[2] - minor * minor;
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
    /// outward unit normal `outward_n` of a B-rep face.
    pub fn normal_velocity_along(&self, p: V3, outward_n: V3) -> f64 {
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
    /// Outward scalar normal velocity `v_n = -(dF/dtheta) / ||grad F||` per 3D face index
    /// (area-weighted mean over the face so `sum_i v_{n,i} A_i` gives exact volume sensitivity).
    pub face_vn: Vec<f64>,
    /// Exact crease/corner vertex velocity vectors `dp/dtheta` indexed by `Complex::vertices`.
    pub vertex_dp: Vec<V3>,
    /// Exact analytical spatial velocity law per 3D face index (for curved/rotated faces).
    pub face_laws: BTreeMap<u32, SurfaceVelocity>,
}

impl DesignVelocityField {
    /// Evaluates the exact spatially varying outward scalar normal velocity `v_n(p)` at point `p`
    /// on 3D face `fi` (aligned with `Complex`'s outward normal convention).
    pub fn face_normal_velocity(&self, ev: &Evaluated, fi: u32, p: V3) -> f64 {
        let Some(cx) = ev.complex.as_ref() else {
            return self.face_vn.get(fi as usize).copied().unwrap_or(0.0);
        };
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

    /// Computes the exact Reynolds transport volume sensitivity `dV_r / dtheta = sum_{i in dOmega_r} s_i v_{n,i} A_i`
    /// for 3D region index `region_idx`.
    pub fn region_volume_sensitivity(&self, ev: &Evaluated, region_idx: u32) -> f64 {
        let Some(cx) = ev.complex.as_ref() else {
            return 0.0;
        };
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
    /// Canonical face role (e.g. `"xmin"`, `"side"`, `"side:left"`, `"bottom"`, `"top"`, `"surface"`, `"cut"`, `"sheet"`).
    role: String,
    surf: SurfaceVelocity,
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
    denv: &'a DualParamEnv,
    index: BTreeMap<FeatureId, usize>,
    entries: Vec<DualSurfaceEntry>,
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
                let z = Dual::constant(0.0);
                let one = Dual::constant(1.0);
                DualAff3 {
                    m: [[f[0], z, z], [z, f[1], z], [z, z, f[2]]],
                    t: [c[0] * (one - f[0]), c[1] * (one - f[1]), c[2] * (one - f[2])],
                }
            }
        })
    }

    fn emit_tapered_polygon(
        &mut self,
        owners: &[(FeatureId, String)],
        pts: &[[Dual; 2]],
        roles: &[String],
        (zlo, zhi, taper_rad, axis): (Dual, Dual, Dual, usize),
        world_aff: &DualAff3,
        role_override: Option<&str>,
    ) {
        let leaf_aff = world_aff.after(&DualAff3::from_axis_perm(axis));
        // Bottom and top caps
        let bot_role = role_override.map_or_else(|| cap_role(axis, false), str::to_string);
        let top_role = role_override.map_or_else(|| cap_role(axis, true), str::to_string);
        self.push(
            owners.to_vec(),
            bot_role,
            SurfaceVelocity::plane_from_local(
                &leaf_aff,
                [Dual::constant(0.0), Dual::constant(0.0), zlo],
                [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
            ),
        );
        self.push(
            owners.to_vec(),
            top_role,
            SurfaceVelocity::plane_from_local(
                &leaf_aff,
                [Dual::constant(0.0), Dual::constant(0.0), zhi],
                [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
            ),
        );

        // Side wall planes (exact for both straight and tapered extrusions!)
        let (sin_a, cos_a) = taper_rad.sin_cos();
        let n = pts.len();
        for i in 0..n {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let len = dx.hypot(dy);
            if len.val <= 1e-30 {
                continue;
            }
            // Outward 2D normal for CCW edge `a -> b`: (dy, -dx) / len
            let n2x = dy / len;
            let n2y = -dx / len;
            let n_loc = [cos_a * n2x, cos_a * n2y, sin_a];
            let q0 = [a[0], a[1], zlo];
            let rname = role_override.map_or_else(|| format!("side:{}", roles[i]), str::to_string);
            self.push(owners.to_vec(), rname, SurfaceVelocity::plane_from_local(&leaf_aff, q0, n_loc));
        }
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

    fn active_profile_span(&self) -> Option<(usize, Dual, Dual, Dual, Option<&'static str>)> {
        if let Some(ec) = self.extrude {
            Some((ec.axis, ec.zlo, ec.zhi, ec.taper_rad, None))
        } else if let Some(sc) = self.sheet {
            Some((sc.axis, sc.zlo, sc.zhi, Dual::constant(0.0), Some("sheet")))
        } else {
            None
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
            Op::Revolve { profile, axis, center, .. } => {
                let Ok(cw) = self.denv.eval3_dual(center, "centre") else {
                    return;
                };
                let Some((pts, roles)) = self.dual_profile_raw(*profile) else {
                    return;
                };
                let r_aff = aff.after(&DualAff3::from_right_handed_axis(cw, axis.index()));
                let owners = vec![(f.id, inst_name)];
                let n = pts.len();
                for i in 0..n {
                    let a = pts[i];
                    let b = pts[(i + 1) % n];
                    if a[0].val <= 0.0 && b[0].val <= 0.0 {
                        continue;
                    }
                    let dr = b[0] - a[0];
                    let dz = b[1] - a[1];
                    let seg_len = dr.hypot(dz).val;
                    if seg_len <= 1e-30 {
                        continue;
                    }
                    let role = format!("swept:{}", roles[i]);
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
                            self.push(owners.clone(), role, SurfaceVelocity::Cylinder { inv_pose, rx: a[0], ry: a[0] });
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
                let name_idx = self.intern_name(f.name.clone());
                let saved = self.extrude.replace(DualExtrudeCtx {
                    extrude_id: f.id,
                    extrude_name_idx: name_idx,
                    axis: axis.index(),
                    zlo,
                    zhi,
                    taper_rad,
                });
                self.collect_feature(*profile, aff, suffix);
                self.extrude = saved;
            }
            Op::Rect { min, max } => {
                let Some((axis, zlo, zhi, taper_rad, role_override)) = self.active_profile_span() else {
                    return;
                };
                let (Ok(a), Ok(b)) = (self.denv.eval2_dual(min, "min"), self.denv.eval2_dual(max, "max")) else {
                    return;
                };
                let lo = [a[0].min(b[0]), a[1].min(b[1])];
                let hi = [a[0].max(b[0]), a[1].max(b[1])];
                let pts = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
                let roles = ["bottom", "right", "top", "left"].map(String::from);
                let owners = self.emit_profile_owners(f, suffix);
                self.emit_tapered_polygon(&owners, &pts, &roles, (zlo, zhi, taper_rad, axis), aff, role_override);
            }
            Op::RoundedRect { min, max, r } => {
                let Some((axis, zlo, zhi, taper_rad, role_override)) = self.active_profile_span() else {
                    return;
                };
                let (Ok(a), Ok(b), Ok(rv)) = (
                    self.denv.eval2_dual(min, "min"),
                    self.denv.eval2_dual(max, "max"),
                    self.denv.eval_dual(r, "corner radius"),
                ) else {
                    return;
                };
                let lo = [a[0].min(b[0]), a[1].min(b[1])];
                let hi = [a[0].max(b[0]), a[1].max(b[1])];
                let pts = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
                let roles = ["bottom", "right", "top", "left"].map(String::from);
                let owners = self.emit_profile_owners(f, suffix);
                self.emit_tapered_polygon(&owners, &pts, &roles, (zlo, zhi, taper_rad, axis), aff, role_override);
                if rv.val > 0.0 {
                    let leaf_aff = aff.after(&DualAff3::from_axis_perm(axis));
                    let corners = [
                        ([hi[0] - rv, lo[1] + rv], "c0"),
                        ([hi[0] - rv, hi[1] - rv], "c1"),
                        ([lo[0] + rv, hi[1] - rv], "c2"),
                        ([lo[0] + rv, lo[1] + rv], "c3"),
                    ];
                    let off = (zhi - zlo) * taper_rad.tan();
                    for (c, cname) in corners {
                        let rname = role_override.map_or_else(|| format!("side:{cname}"), str::to_string);
                        if taper_rad.val == 0.0 && taper_rad.deriv == 0.0 {
                            let c_aff = leaf_aff.after(&DualAff3::translate([c[0], c[1], Dual::constant(0.0)]));
                            if let Some(inv_pose) = c_aff.inverse() {
                                self.push(
                                    owners.clone(),
                                    rname,
                                    SurfaceVelocity::Cylinder { inv_pose, rx: rv, ry: rv },
                                );
                            }
                        } else {
                            let c_aff = leaf_aff.after(&DualAff3::translate([c[0], c[1], zlo]));
                            if let Some(inv_pose) = c_aff.inverse() {
                                self.push(
                                    owners.clone(),
                                    rname,
                                    SurfaceVelocity::Cone { inv_pose, r0: rv, r1: rv - off, h: zhi - zlo },
                                );
                            }
                        }
                    }
                }
            }
            Op::Circle { center, r } => {
                let Some((axis, zlo, zhi, taper_rad, role_override)) = self.active_profile_span() else {
                    return;
                };
                let (Ok(c), Ok(rv)) = (self.denv.eval2_dual(center, "centre"), self.denv.eval_dual(r, "radius")) else {
                    return;
                };
                let leaf_aff = aff.after(&DualAff3::from_axis_perm(axis));
                let owners = self.emit_profile_owners(f, suffix);
                let bot_role = role_override.map_or_else(|| cap_role(axis, false), str::to_string);
                let top_role = role_override.map_or_else(|| cap_role(axis, true), str::to_string);
                self.push(
                    owners.clone(),
                    bot_role,
                    SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c[0], c[1], zlo],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                    ),
                );
                self.push(
                    owners.clone(),
                    top_role,
                    SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c[0], c[1], zhi],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                    ),
                );
                let side_role = role_override.map_or_else(|| "side".to_string(), str::to_string);
                if taper_rad.val == 0.0 && taper_rad.deriv == 0.0 {
                    let c_aff = leaf_aff.after(&DualAff3::translate([c[0], c[1], Dual::constant(0.0)]));
                    if let Some(inv_pose) = c_aff.inverse() {
                        self.push(owners, side_role, SurfaceVelocity::Cylinder { inv_pose, rx: rv, ry: rv });
                    }
                } else {
                    let off = (zhi - zlo) * taper_rad.tan();
                    let c_aff = leaf_aff.after(&DualAff3::translate([c[0], c[1], zlo]));
                    if let Some(inv_pose) = c_aff.inverse() {
                        self.push(
                            owners,
                            side_role,
                            SurfaceVelocity::Cone { inv_pose, r0: rv, r1: rv - off, h: zhi - zlo },
                        );
                    }
                }
            }
            Op::Ellipse { center, radii, angle_deg } => {
                let Some((axis, zlo, zhi, _taper_rad, role_override)) = self.active_profile_span() else {
                    return;
                };
                let (Ok(c), Ok(ab), Ok(ang)) = (
                    self.denv.eval2_dual(center, "centre"),
                    self.denv.eval2_dual(radii, "radii"),
                    self.denv.eval_dual(angle_deg, "angle"),
                ) else {
                    return;
                };
                let leaf_aff = aff.after(&DualAff3::from_axis_perm(axis));
                let ell_local = DualAff3::translate([c[0], c[1], Dual::constant(0.0)]).after(&DualAff3::rotation(
                    [0.0, 0.0, 1.0],
                    ang.to_radians(),
                    [Dual::constant(0.0); 3],
                ));
                let ell_aff = leaf_aff.after(&ell_local);
                let owners = self.emit_profile_owners(f, suffix);
                let bot_role = role_override.map_or_else(|| cap_role(axis, false), str::to_string);
                let top_role = role_override.map_or_else(|| cap_role(axis, true), str::to_string);
                self.push(
                    owners.clone(),
                    bot_role,
                    SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c[0], c[1], zlo],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(-1.0)],
                    ),
                );
                self.push(
                    owners.clone(),
                    top_role,
                    SurfaceVelocity::plane_from_local(
                        &leaf_aff,
                        [c[0], c[1], zhi],
                        [Dual::constant(0.0), Dual::constant(0.0), Dual::constant(1.0)],
                    ),
                );
                if let Some(inv_pose) = ell_aff.inverse() {
                    let side_role = role_override.map_or_else(|| "side".to_string(), str::to_string);
                    self.push(owners, side_role, SurfaceVelocity::Cylinder { inv_pose, rx: ab[0], ry: ab[1] });
                }
            }
            Op::Polygon { pts, names } => {
                let Some((axis, zlo, zhi, taper_rad, role_override)) = self.active_profile_span() else {
                    return;
                };
                let Ok(raw_pts) = pts.iter().map(|q| self.denv.eval2_dual(q, "point")).collect::<Result<Vec<_>, _>>()
                else {
                    return;
                };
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
                let owners = self.emit_profile_owners(f, suffix);
                self.emit_tapered_polygon(
                    &owners,
                    &pts_ccw,
                    &roles_ccw,
                    (zlo, zhi, taper_rad, axis),
                    aff,
                    role_override,
                );
            }
            Op::Polygons { polygons, holes, .. } => {
                let Some((axis, zlo, zhi, taper_rad, role_override)) = self.active_profile_span() else {
                    return;
                };
                let owners = self.emit_profile_owners(f, suffix);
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
                    self.emit_tapered_polygon(
                        &owners,
                        &pts_ccw,
                        &roles_ccw,
                        (zlo, zhi, taper_rad, axis),
                        aff,
                        role_override,
                    );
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
            Op::Imprint { target, .. } | Op::Split { target, .. } => {
                self.collect_feature(*target, aff, suffix);
            }
            _ => {}
        }
    }

    fn dual_profile_raw(&self, id: FeatureId) -> Option<(Vec<[Dual; 2]>, Vec<String>)> {
        let &fi = self.index.get(&id)?;
        let f = &self.list.features[fi];
        match &f.op {
            Op::Rect { min, max } => {
                let a = self.denv.eval2_dual(min, "min").ok()?;
                let b = self.denv.eval2_dual(max, "max").ok()?;
                let lo = [a[0].min(b[0]), a[1].min(b[1])];
                let hi = [a[0].max(b[0]), a[1].max(b[1])];
                Some((
                    vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]],
                    ["bottom", "right", "top", "left"].map(String::from).to_vec(),
                ))
            }
            Op::Polygon { pts, names } => {
                let raw: Vec<[Dual; 2]> =
                    pts.iter().map(|q| self.denv.eval2_dual(q, "point")).collect::<Result<_, _>>().ok()?;
                let nm: Vec<String> =
                    if names.is_empty() { (0..raw.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
                if raw.len() < 3 || nm.len() != raw.len() {
                    return None;
                }
                Some(ccw_dual_polygon(&raw, &nm))
            }
            _ => None,
        }
    }
}

fn ccw_dual_polygon(pts: &[[Dual; 2]], names: &[String]) -> (Vec<[Dual; 2]>, Vec<String>) {
    let primal: Vec<V2> = pts.iter().map(|p| [p[0].val, p[1].val]).collect();
    if crate::prim::polygon_area(&primal) >= 0.0 {
        return (pts.to_vec(), names.to_vec());
    }
    let n = pts.len();
    let q: Vec<[Dual; 2]> = pts.iter().rev().copied().collect();
    let nm: Vec<String> = (0..n).map(|j| names[(2 * n - 2 - j) % n].clone()).collect();
    (q, nm)
}

fn collect_dual_surfaces(list: &FeatureList, denv: &DualParamEnv) -> Vec<DualSurfaceEntry> {
    let Some(ov_pos) = list.features.iter().position(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) else {
        return Vec::new();
    };
    let Op::Overlay { regions, .. } = &list.features[ov_pos].op else {
        unreachable!();
    };
    let index: BTreeMap<FeatureId, usize> = list.features.iter().enumerate().map(|(i, f)| (f.id, i)).collect();
    let mut col = DualSurfaceCollector {
        list,
        denv,
        index,
        entries: Vec::new(),
        depth: 0,
        extrude: None,
        sheet: None,
        names: Vec::new(),
    };

    for r in regions {
        col.collect_feature(r.input, &DualAff3::ID, "");
    }

    let default_sheet_axis = stack_axis(list).unwrap_or(2);
    for f in list.features.iter().filter(|f| !f.suppressed) {
        let Op::Sheet { input, z, thickness, etch_depth } = &f.op else { continue };
        let (Ok(z0), Ok(t_m), Ok(t_e)) =
            (denv.eval_dual(z, "z"), denv.eval_dual(thickness, "thickness"), denv.eval_dual(etch_depth, "etch_depth"))
        else {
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

    col.entries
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

/// Evaluates the exact spatial [`SurfaceVelocity`] law for every 3D face index in `ev`.
pub fn eval_surface_velocity_map(ev: &Evaluated, param: &str) -> BTreeMap<u32, SurfaceVelocity> {
    let mut out = BTreeMap::new();
    let Some(cx) = ev.complex.as_ref() else {
        return out;
    };
    if cx.dim != 3 || cx.faces.is_empty() {
        return out;
    }
    let Some(denv) = build_param_dual_env(&ev.list, param) else {
        return out;
    };
    let entries = collect_dual_surfaces(&ev.list, &denv);
    let diag = ev.bounds().diagonal().max(1.0);
    let dist_tol = 1e-4 * diag;
    let norm_tol = 1.0 - 1e-3;

    for fi in 0..cx.faces.len() as u32 {
        let f = &cx.faces[fi as usize];
        let mut samples = cx.facet_samples(fi);
        if samples.is_empty() {
            samples.push(f.bbox.center());
        }
        // Keep a compact representative subset of sample points with valid normals.
        let mut sample_pairs: Vec<(V3, V3)> = Vec::new();
        for &p in samples.iter().take(12) {
            if let Some(n) = face_outward_normal_at(cx, fi, p) {
                sample_pairs.push((p, n));
            }
        }
        if sample_pairs.is_empty() {
            continue;
        }

        // Priority tiers:
        // 0 = exact (feature, instance, role) match + geometric coincidence
        // 1 = (feature, instance) match + geometric coincidence
        // 2 = geometric coincidence fallback (e.g. merged/interface/normalized faces)
        let mut best: Option<(u8, f64, SurfaceVelocity)> = None;
        for entry in &entries {
            let (fi_match, r_match) = prov_matches_entry(&f.prov, entry);
            let tier: u8 = if fi_match && r_match {
                0
            } else if fi_match {
                1
            } else {
                2
            };
            if let Some((best_tier, _, _)) = best {
                if tier > best_tier {
                    continue;
                }
            }

            let mut max_dist = 0.0_f64;
            let mut min_align = 1.0_f64;
            let mut sign_ref: Option<f64> = None;
            let mut valid = true;
            for &(p, n_face) in &sample_pairs {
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
            let replace = match best {
                None => true,
                Some((bt, bs, _)) => tier < bt || (tier == bt && score < bs),
            };
            if replace {
                best = Some((tier, score, entry.surf));
            }
        }

        if let Some((_, _, surf)) = best {
            out.insert(fi, surf);
        } else {
            out.insert(fi, SurfaceVelocity::Zero);
        }
    }
    out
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

/// Solves the exact rank-aware vertex velocity system `n_i . dp = vn_i` at a 3D vertex:
/// - Rank 3: exact 3x3 partial-pivoted solve (with least-squares fallback if >3 inconsistent planes)
/// - Rank 2: exact minimum-norm 2x2 Gram normal-plane solve `N N^T y = b, dp = N^T y`
/// - Rank 1: `dp = v_n * n`
fn solve_vertex_velocity(constraints: &[(V3, f64)]) -> V3 {
    if constraints.is_empty() {
        return [0.0; 3];
    }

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
        return [0.0; 3];
    }
    let rows: Vec<(V3, f64)> = merged.into_iter().map(|(n, s, c)| (n, s / (c as f64))).collect();

    const RANK_EPS: f64 = 1e-6;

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
    if best_p1 <= RANK_EPS {
        // Rank 1: smooth single surface (or parallel coplanar faces).
        let avg_v: f64 =
            rows.iter().map(|&(n, b)| if dot3(n, q0) >= 0.0 { b } else { -b }).sum::<f64>() / (rows.len() as f64);
        return mul3(q0, avg_v);
    }

    let r1 = r1.unwrap();
    let q1 = mul3(best_u1, 1.0 / best_p1);
    let q2 = unit3(cross3(q0, q1));

    let mut r2: Option<usize> = None;
    let mut best_p2 = 0.0_f64;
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

    if best_p2 <= RANK_EPS {
        // Rank 2: crease between two (or more coaxial) transverse surfaces.
        if rows.len() == 2 {
            // Exact 2x2 Gram system N N^T y = b, dp = N^T y
            let (n0, b0) = rows[0];
            let (n1, b1) = rows[1];
            let c = dot3(n0, n1);
            let det = 1.0 - c * c;
            if det.abs() > 1e-14 {
                let y0 = (b0 - c * b1) / det;
                let y1 = (b1 - c * b0) / det;
                return add3(mul3(n0, y0), mul3(n1, y1));
            }
        }
        // Overdetermined Rank-2 least-squares in normal plane span(q0, q1).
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
            return mul3(q0, rows[r0].1);
        }
        let u0 = (g11 * rhs0 - g01 * rhs1) / det;
        let u1 = (g00 * rhs1 - g01 * rhs0) / det;
        return add3(mul3(q0, u0), mul3(q1, u1));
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

    // Symmetric normal equations N^T N x = N^T b for >3 faces with slight inconsistency.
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
    solve_3x3(ata, atb).unwrap_or([0.0; 3])
}

/// Computes exact post-construction design velocities (`face_vn`, `vertex_dp`, and spatially
/// varying `face_laws`) for design parameter `param`.
pub fn compute_design_velocities(ev: &Evaluated, param: &str) -> DesignVelocityField {
    let Some(cx) = ev.complex.as_ref() else {
        return DesignVelocityField { param: param.to_string(), ..Default::default() };
    };
    if cx.dim != 3 {
        return DesignVelocityField { param: param.to_string(), ..Default::default() };
    }

    let face_laws = eval_surface_velocity_map(ev, param);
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

    let diag = ev.bounds().diagonal().max(1.0);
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
        vertex_dp[vi] = solve_vertex_velocity(&constraints);
    }

    DesignVelocityField { param: param.to_string(), face_vn, vertex_dp, face_laws }
}
