// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 2D layered-dielectric boundary-element method (`formulation = "planar_bem"`) for zero-thickness planar conductor sheets.
//!
//! Extracts planar conductor sheet triangles on `z = z_sheet` (from 3D `sheet3d` interior conductor facets or a 2D mesh),
//! evaluates the layered-dielectric reflection image series Green's function `G(rho)` with exact analytical polar triangle
//! integration on self and near panel pairs, assembles the symmetric positive definite elastance matrix `P`, factors via
//! dense eigendecomposition / Cholesky, computes `C = K^T P^-1 K`, and optionally performs 1->4 panel subdivision with
//! log-space SPD Richardson extrapolation (`richardson = true`).

use crate::common::check_bcs_active_simplex;
use crate::diag::DfsDiag;
use crate::electro::EPS0;
use crate::problem::{BcKind, Problem};
use femcore::linalg::driver::dense_eigh;
use femcore::linalg::hmat2d::{dense_cholesky_solve_many, HMatrix2d, HMatrix2dOptions};
use femcore::linalg::linop::LinearOperator;
use femcore::linalg::scalar::{Scalar as _, C64};
use femcore::material;
use femcore::planar::stack::{aniso_equiv_eps, aniso_schur_2x2, tensor_is_anisotropic};
use femcore::planar::wilton::triangle_potentials_at;
use femcore::planar::{LayeredStack as CoreLayeredStack, PlanarModel, StaticGreenTable};
use nyx_physics::{
    CapacitanceMatrixData, DiagnosticSeverity, Discretisation, Scalar, Solution, SolveResult, SpatialErrorEstimate,
    TlsMeta,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::time::Instant;

const E_CHARGE: f64 = 1.602_176_634e-19;
const PLANCK_H: f64 = 6.626_070_15e-34;
const MAX_IMAGES: usize = 64;
const IMAGE_TOL: f64 = 1e-10;

type QPt = (i64, i64);
type QEdge = (QPt, QPt);
type Matrix = Vec<Vec<f64>>;

/// Three-layer planar dielectric stack around a conductor sheet plane `z = z_sheet`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayeredStack {
    /// Relative permittivity of the upper half-space `z > z_sheet` (`eps_1`).
    pub eps_top: f64,
    /// Relative permittivity of the substrate layer `z_sheet - t_sub < z < z_sheet` (`eps_2`).
    pub eps_sub: f64,
    /// Relative permittivity of the lower half-space `z < z_sheet - t_sub` (`eps_3`).
    pub eps_bot: f64,
    /// Substrate thickness `t_sub` (m); `f64::INFINITY` for a semi-infinite substrate.
    pub t_sub: f64,
    /// Whether the bottom of the substrate (`z = z_sheet - t_sub`) is a conducting ground plane (`k_23 = -1`).
    pub grounded_backplane: bool,
}

impl LayeredStack {
    /// Effective half-space relative permittivity `eps_eff = (eps_1 + eps_2) / 2`.
    pub fn eps_eff(&self) -> f64 {
        0.5 * (self.eps_top + self.eps_sub)
    }

    /// Reflection coefficient `k_21 = (eps_2 - eps_1) / (eps_2 + eps_1)`.
    pub fn k21(&self) -> f64 {
        (self.eps_sub - self.eps_top) / (self.eps_sub + self.eps_top)
    }

    /// Reflection coefficient `k_23 = -1` for a grounded backplane, or `(eps_2 - eps_3) / (eps_2 + eps_3)`.
    pub fn k23(&self) -> f64 {
        if self.grounded_backplane {
            -1.0
        } else {
            (self.eps_sub - self.eps_bot) / (self.eps_sub + self.eps_bot)
        }
    }

    /// Precomputed image weights and vertical image depths `(w_n, d_n = 2*n*t_sub)` for `n = 1..=N`,
    /// where `G(rho) = 1 / (4*pi*eps0*eps_eff) * [ 1/rho + sum_n w_n / sqrt(rho^2 + d_n^2) ]`.
    pub fn images(&self) -> Vec<(f64, f64)> {
        if !self.t_sub.is_finite() || self.t_sub <= 0.0 {
            return Vec::new();
        }
        let k21 = self.k21();
        let k23 = self.k23();
        if k23.abs() < 1e-15 {
            return Vec::new();
        }
        let scale = 2.0 * self.eps_sub / (self.eps_top + self.eps_sub);
        let mut out = Vec::new();
        let mut coeff = k23;
        let mut last_n = 0usize;
        for n in 1..=MAX_IMAGES {
            if coeff.abs() < IMAGE_TOL {
                break;
            }
            out.push((scale * coeff, 2.0 * (n as f64) * self.t_sub));
            last_n = n;
            coeff *= k21 * k23;
        }
        // If truncated at MAX_IMAGES with a non-negligible geometric tail (e.g. near t_sub -> 0),
        // append the exact geometric series remainder at depth 2*(MAX_IMAGES + 1)*t_sub so the
        // t_sub -> 0 limit converges to machine precision.
        let r = k21 * k23;
        if last_n == MAX_IMAGES && coeff.abs() >= IMAGE_TOL && (1.0 - r).abs() > 1e-12 {
            out.push((scale * coeff / (1.0 - r), 2.0 * ((MAX_IMAGES + 1) as f64) * self.t_sub));
        }
        out
    }

    /// Converts this 3-layer stack summary into a generalized [`femcore::planar::LayeredStack`].
    pub fn to_femcore(&self) -> CoreLayeredStack {
        CoreLayeredStack::three_layer(self.eps_top, self.eps_sub, self.eps_bot, self.t_sub, self.grounded_backplane)
    }
}

/// Evaluates the exact layered-dielectric reflection image Green's function `G(rho)` on `z = z' = z_sheet`
/// for horizontal distance `rho > 0`.
pub fn layered_greens_function(rho: f64, stack: &LayeredStack) -> f64 {
    assert!(rho > 0.0, "rho must be positive");
    let c0 = 1.0 / (4.0 * PI * EPS0 * stack.eps_eff());
    let mut s = 1.0 / rho;
    for (w_n, d_n) in stack.images() {
        s += w_n / (rho * rho + d_n * d_n).sqrt();
    }
    c0 * s
}

#[derive(Clone, Debug)]
struct Panel {
    v: [[f64; 2]; 3],
    area: f64,
    center: [f64; 2],
    radius: f64,
    /// `Some(term_idx)` for an excited terminal panel, `None` for a passive grounded sheet panel.
    terminal: Option<usize>,
    /// True if panel has at least one vertex on the outer perimeter rim of its conductor island.
    is_rim: bool,
    /// Effective edge-singularity weight multiplier (> 1 on rim panels to account for `(d)^(-1/2)` charge crowding).
    q_pts_4: [[f64; 2]; 4],
    q_pts_6: [[f64; 2]; 6],
}

// 3-point symmetric positive degree-2 quadrature on a triangle
const QUAD3_BARY: [[f64; 3]; 3] =
    [[2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0], [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0], [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0]];
const QUAD3_W: [f64; 3] = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0];

// 4-point symmetric degree-3 quadrature on a triangle (barycentric coordinates and weights summing to 1)
const QUAD4_BARY: [[f64; 3]; 4] =
    [[1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], [0.6, 0.2, 0.2], [0.2, 0.6, 0.2], [0.2, 0.2, 0.6]];
const QUAD4_W: [f64; 4] = [-27.0 / 48.0, 25.0 / 48.0, 25.0 / 48.0, 25.0 / 48.0];

// 6-point Dunavant degree-4 positive-weight quadrature on a triangle
const QUAD6_BARY: [[f64; 3]; 6] = [
    [0.108103018168070, 0.445948490915965, 0.445948490915965],
    [0.445948490915965, 0.108103018168070, 0.445948490915965],
    [0.445948490915965, 0.445948490915965, 0.108103018168070],
    [0.816847572980459, 0.091576213509771, 0.091576213509771],
    [0.091576213509771, 0.816847572980459, 0.091576213509771],
    [0.091576213509771, 0.091576213509771, 0.816847572980459],
];
const QUAD6_W: [f64; 6] =
    [0.223381589678011, 0.223381589678011, 0.223381589678011, 0.109951743655322, 0.109951743655322, 0.109951743655322];

impl Panel {
    fn new(mut v: [[f64; 2]; 3], terminal: Option<usize>, is_rim: bool) -> Option<Self> {
        let det = (v[1][0] - v[0][0]) * (v[2][1] - v[0][1]) - (v[1][1] - v[0][1]) * (v[2][0] - v[0][0]);
        if det.abs() <= 1e-30 {
            return None;
        }
        if det < 0.0 {
            v.swap(1, 2);
        }
        let area = 0.5 * det.abs();
        let center = [(v[0][0] + v[1][0] + v[2][0]) / 3.0, (v[0][1] + v[1][1] + v[2][1]) / 3.0];
        let radius = (0..3).map(|i| (v[i][0] - center[0]).hypot(v[i][1] - center[1])).fold(0.0_f64, f64::max);
        let interp = |l: &[f64; 3]| -> [f64; 2] {
            [l[0] * v[0][0] + l[1] * v[1][0] + l[2] * v[2][0], l[0] * v[0][1] + l[1] * v[1][1] + l[2] * v[2][1]]
        };
        let q_pts_4 = [interp(&QUAD4_BARY[0]), interp(&QUAD4_BARY[1]), interp(&QUAD4_BARY[2]), interp(&QUAD4_BARY[3])];
        let q_pts_6 = [
            interp(&QUAD6_BARY[0]),
            interp(&QUAD6_BARY[1]),
            interp(&QUAD6_BARY[2]),
            interp(&QUAD6_BARY[3]),
            interp(&QUAD6_BARY[4]),
            interp(&QUAD6_BARY[5]),
        ];
        Some(Panel { v, area, center, radius, terminal, is_rim, q_pts_4, q_pts_6 })
    }
}

/// Subdivides each panel 1->4 by connecting its edge midpoints. If a panel edge lies on the open
/// boundary of a nearly circular conductor disk centered at `(cx, cy)` of radius `R`, projects the
/// boundary midpoint onto the circle so curved disk boundaries converge without polygon-chord locking.
fn subdivide_panels_1_to_4(panels: &[Panel]) -> Vec<Panel> {
    // Detect if the outer perimeter vertices of each terminal form a circle: if all perimeter vertices
    // of a terminal have equal distance R from their centroid within 1e-3 * R, record (center, R) for arc midpoint projection.
    let q_scale = panels.iter().map(|p| p.radius).fold(0.0_f64, f64::max).max(1e-30) * 1e-7;
    let qpt = |p: [f64; 2]| -> QPt { ((p[0] / q_scale).round() as i64, (p[1] / q_scale).round() as i64) };
    let mut edge_counts: BTreeMap<QEdge, usize> = BTreeMap::new();
    for p in panels {
        for i in 0..3 {
            let a = qpt(p.v[i]);
            let b = qpt(p.v[(i + 1) % 3]);
            let key = if a <= b { (a, b) } else { (b, a) };
            *edge_counts.entry(key).or_insert(0) += 1;
        }
    }
    let mut rim_pts_by_term: BTreeMap<Option<usize>, Vec<[f64; 2]>> = BTreeMap::new();
    for p in panels {
        for i in 0..3 {
            let a = qpt(p.v[i]);
            let b = qpt(p.v[(i + 1) % 3]);
            let key = if a <= b { (a, b) } else { (b, a) };
            if edge_counts.get(&key).copied().unwrap_or(0) == 1 {
                let entry = rim_pts_by_term.entry(p.terminal).or_default();
                entry.push(p.v[i]);
                entry.push(p.v[(i + 1) % 3]);
            }
        }
    }
    let mut circle_by_term: BTreeMap<Option<usize>, ([f64; 2], f64)> = BTreeMap::new();
    for (term, pts) in &rim_pts_by_term {
        if pts.len() >= 16 {
            let (mut xmin, mut xmax) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut ymin, mut ymax) = (f64::INFINITY, f64::NEG_INFINITY);
            for pt in pts {
                xmin = xmin.min(pt[0]);
                xmax = xmax.max(pt[0]);
                ymin = ymin.min(pt[1]);
                ymax = ymax.max(pt[1]);
            }
            let c = [0.5 * (xmin + xmax), 0.5 * (ymin + ymax)];
            let r_mean = pts.iter().map(|pt| (pt[0] - c[0]).hypot(pt[1] - c[1])).sum::<f64>() / pts.len() as f64;
            if r_mean > 0.0 && pts.iter().all(|pt| ((pt[0] - c[0]).hypot(pt[1] - c[1]) - r_mean).abs() < 2e-3 * r_mean)
            {
                circle_by_term.insert(*term, (c, r_mean));
            }
        }
    }

    let mut out = Vec::with_capacity(panels.len() * 4);
    for p in panels {
        let [v0, v1, v2] = p.v;
        let mid_edge = |a: [f64; 2], b: [f64; 2]| -> [f64; 2] {
            let mut m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            let qa = qpt(a);
            let qb = qpt(b);
            let key = if qa <= qb { (qa, qb) } else { (qb, qa) };
            if edge_counts.get(&key).copied().unwrap_or(0) == 1 {
                if let Some(&(c, r)) = circle_by_term.get(&p.terminal) {
                    let dm = (m[0] - c[0]).hypot(m[1] - c[1]);
                    if dm > 1e-30 {
                        m = [c[0] + (m[0] - c[0]) * (r / dm), c[1] + (m[1] - c[1]) * (r / dm)];
                    }
                }
            }
            m
        };
        let m01 = mid_edge(v0, v1);
        let m12 = mid_edge(v1, v2);
        let m20 = mid_edge(v2, v0);
        for sub in [[v0, m01, m20], [m01, v1, m12], [m20, m12, v2], [m01, m12, m20]] {
            if let Some(sp) = Panel::new(sub, p.terminal, p.is_rim) {
                out.push(sp);
            }
        }
    }
    out
}

#[derive(Clone, Copy, Debug)]
struct AnisoInterfaceKernel {
    a_top: [[f64; 2]; 2],
    a_bot: [[f64; 2]; 2],
}

impl AnisoInterfaceKernel {
    #[inline]
    fn from_tensors(m_top: [[f64; 3]; 3], m_bot: [[f64; 3]; 3]) -> Self {
        Self { a_top: aniso_schur_2x2(m_top), a_bot: aniso_schur_2x2(m_bot) }
    }

    #[inline]
    fn iso_tensor(eps_r: f64) -> [[f64; 3]; 3] {
        [[eps_r, 0.0, 0.0], [0.0, eps_r, 0.0], [0.0, 0.0, eps_r]]
    }

    /// Evaluates the exact anisotropic half-space electrostatic Green's function
    /// $G(\Delta x, \Delta y) = \frac{1}{2\pi\varepsilon_0 (\sqrt{\mathbf{r}_\perp^T \mathbf{A}_+ \mathbf{r}_\perp} + \sqrt{\mathbf{r}_\perp^T \mathbf{A}_- \mathbf{r}_\perp})}$, $\mathbf{r}_\perp = (-\Delta y, \Delta x)$.
    #[inline]
    fn eval_hs(&self, dx: f64, dy: f64) -> f64 {
        let rpx = -dy;
        let rpy = dx;
        let qt = (rpx * (self.a_top[0][0] * rpx + self.a_top[0][1] * rpy)
            + rpy * (self.a_top[1][0] * rpx + self.a_top[1][1] * rpy))
            .max(1.0e-30);
        let qb = (rpx * (self.a_bot[0][0] * rpx + self.a_bot[0][1] * rpy)
            + rpy * (self.a_bot[1][0] * rpx + self.a_bot[1][1] * rpy))
            .max(1.0e-30);
        let denom = qt.sqrt() + qb.sqrt();
        1.0 / (2.0 * PI * EPS0 * denom.max(1.0e-30))
    }

    /// Evaluates $\frac{1}{\text{area}} \int_T G_{\mathrm{aniso}}^{\mathrm{HS}}(\mathbf{x}' - \mathbf{x}_0)\,dS'$
    /// via the divergence theorem and edge-by-edge `asinh` 8-point Gauss-Legendre polar quadrature.
    fn eval_tri_integral(&self, x0: [f64; 2], mut verts: [[f64; 2]; 3], area: f64) -> f64 {
        const GL8_X: [f64; 4] =
            [0.183_434_642_495_649_8, 0.525_532_409_916_329, 0.796_666_477_413_626_7, 0.960_289_856_497_536_2];
        const GL8_W: [f64; 4] =
            [0.362_683_783_378_362, 0.313_706_645_877_887_3, 0.222_381_034_453_374_48, 0.101_228_536_290_376_26];
        let signed2 = (verts[1][0] - verts[0][0]) * (verts[2][1] - verts[0][1])
            - (verts[1][1] - verts[0][1]) * (verts[2][0] - verts[0][0]);
        if signed2 < 0.0 {
            verts.swap(1, 2);
        }
        let mut total = 0.0_f64;
        for k in 0..3 {
            let va = verts[k];
            let vb = verts[(k + 1) % 3];
            let ex = vb[0] - va[0];
            let ey = vb[1] - va[1];
            let len = ex.hypot(ey);
            if len <= 1.0e-30 {
                continue;
            }
            let e = [ex / len, ey / len];
            // Right-hand outward unit normal for CCW edge k.
            let n = [e[1], -e[0]];
            let rx0 = va[0] - x0[0];
            let ry0 = va[1] - x0[1];
            let dk = rx0 * n[0] + ry0 * n[1];
            if dk.abs() <= 1.0e-15 * len {
                continue;
            }
            let u0 = rx0 * e[0] + ry0 * e[1];
            let u1 = u0 + len;
            let abs_d = dk.abs();
            let t0 = (u0 / abs_d).asinh();
            let t1 = (u1 / abs_d).asinh();
            let mid = 0.5 * (t0 + t1);
            let half = 0.5 * (t1 - t0);
            let mut edge_sum = 0.0_f64;
            for (&xi, &wi) in GL8_X.iter().zip(&GL8_W) {
                for sign in [-1.0_f64, 1.0_f64] {
                    let tau = mid + half * sign * xi;
                    let u = abs_d * tau.sinh();
                    let rx = dk * n[0] + u * e[0];
                    let ry = dk * n[1] + u * e[1];
                    let r_len = rx.hypot(ry).max(1.0e-30);
                    let rpx = -ry / r_len;
                    let rpy = rx / r_len;
                    let qt = (rpx * (self.a_top[0][0] * rpx + self.a_top[0][1] * rpy)
                        + rpy * (self.a_top[1][0] * rpx + self.a_top[1][1] * rpy))
                        .max(1.0e-30);
                    let qb = (rpx * (self.a_bot[0][0] * rpx + self.a_bot[0][1] * rpy)
                        + rpy * (self.a_bot[1][0] * rpx + self.a_bot[1][1] * rpy))
                        .max(1.0e-30);
                    edge_sum += wi / (qt.sqrt() + qb.sqrt());
                }
            }
            total += (dk * half / (2.0 * PI * EPS0)) * edge_sum;
        }
        total / area.max(1.0e-30)
    }
}

/// Evaluates `P_{ij} = 1 / (A_i A_j) int_{T_i} int_{T_j} G(|r - r'|) dA' dA` for panel pair `(pi, pj)`.
fn panel_pair_elastance(
    pi: &Panel,
    pj: &Panel,
    c0: f64,
    images: &[(f64, f64)],
    same_idx: bool,
    aniso: Option<&AnisoInterfaceKernel>,
) -> f64 {
    let dist = (pi.center[0] - pj.center[0]).hypot(pi.center[1] - pj.center[1]);
    let h_pair = pi.radius + pj.radius;
    let near = same_idx || dist < 4.0 * h_pair;

    let mut direct_phys = 0.0_f64;
    let mut val = 0.0_f64;
    if let Some(ak) = aniso {
        if near {
            let eval_dir = |outer: &Panel, inner: &Panel| -> f64 {
                let mut s0 = 0.0;
                for q in 0..6 {
                    s0 += QUAD6_W[q] * ak.eval_tri_integral(outer.q_pts_6[q], inner.v, inner.area);
                }
                s0
            };
            direct_phys = if same_idx { eval_dir(pi, pj) } else { 0.5 * (eval_dir(pi, pj) + eval_dir(pj, pi)) };
        } else {
            let mut s0 = 0.0;
            for qa in 0..4 {
                let pa = pi.q_pts_4[qa];
                let wa = QUAD4_W[qa];
                for qb in 0..4 {
                    let pb = pj.q_pts_4[qb];
                    s0 += wa * QUAD4_W[qb] * ak.eval_hs(pa[0] - pb[0], pa[1] - pb[1]);
                }
            }
            direct_phys = s0;
        }
    } else if near {
        // Exact analytical polar integration over inner triangle combined with 6-point Dunavant
        // quadrature over outer triangle, symmetrized between (pi, pj) and (pj, pi).
        let eval_dir = |outer: &Panel, inner: &Panel| -> f64 {
            let mut s0 = 0.0;
            for q in 0..6 {
                let pt = outer.q_pts_6[q];
                s0 += QUAD6_W[q] * triangle_potentials_at(pt, inner.v, 0.0).0;
            }
            s0 / inner.area
        };
        val += if same_idx { eval_dir(pi, pj) } else { 0.5 * (eval_dir(pi, pj) + eval_dir(pj, pi)) };
    } else {
        // 4-point symmetric Gauss quadrature on both distant triangles
        let mut s0 = 0.0;
        for qa in 0..4 {
            let pa = pi.q_pts_4[qa];
            let wa = QUAD4_W[qa];
            for qb in 0..4 {
                let pb = pj.q_pts_4[qb];
                let rho = (pa[0] - pb[0]).hypot(pa[1] - pb[1]).max(1e-30);
                s0 += wa * QUAD4_W[qb] / rho;
            }
        }
        val += s0;
    }

    for &(w_n, d_n) in images {
        let d_eff = (dist * dist + d_n * d_n).sqrt();
        if d_eff < 3.5 * h_pair {
            let eval_img = |outer: &Panel, inner: &Panel| -> f64 {
                let mut sn = 0.0;
                for q in 0..6 {
                    let pt = outer.q_pts_6[q];
                    sn += QUAD6_W[q] * triangle_potentials_at(pt, inner.v, d_n).0;
                }
                sn / inner.area
            };
            let img = if same_idx { eval_img(pi, pj) } else { 0.5 * (eval_img(pi, pj) + eval_img(pj, pi)) };
            val += w_n * img;
        } else {
            let mut sn = 0.0;
            for qa in 0..4 {
                let pa = pi.q_pts_4[qa];
                let wa = QUAD4_W[qa];
                for qb in 0..4 {
                    let pb = pj.q_pts_4[qb];
                    let dx = pa[0] - pb[0];
                    let dy = pa[1] - pb[1];
                    let r = (dx * dx + dy * dy + d_n * d_n).sqrt().max(1e-30);
                    sn += wa * QUAD4_W[qb] / r;
                }
            }
            val += w_n * sn;
        }
    }
    direct_phys + c0 * val
}

trait BemPanel: Sync {
    fn terminal(&self) -> Option<usize>;
    fn bbox_2d(&self) -> ([f64; 2], [f64; 2]);
}

impl BemPanel for Panel {
    #[inline]
    fn terminal(&self) -> Option<usize> {
        self.terminal
    }

    #[inline]
    fn bbox_2d(&self) -> ([f64; 2], [f64; 2]) {
        let [v0, v1, v2] = self.v;
        (
            [v0[0].min(v1[0]).min(v2[0]), v0[1].min(v1[1]).min(v2[1])],
            [v0[0].max(v1[0]).max(v2[0]), v0[1].max(v1[1]).max(v2[1])],
        )
    }
}

/// Computes maximum dense backward residual `||P q_a - e_a||_2 / (||P||_F ||q_a||_2 + ||e_a||_2)` across terminals.
fn bem_dense_residual_real<P: BemPanel>(p_flat: &[f64], panels: &[P], q_cols: &[Vec<f64>]) -> f64 {
    let n = panels.len();
    let p_fro = p_flat.iter().map(|v| v * v).sum::<f64>().sqrt();
    let mut worst = 0.0_f64;
    for (t, q) in q_cols.iter().enumerate() {
        let q_norm = q.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut r2 = 0.0_f64;
        let mut b2 = 0.0_f64;
        for i in 0..n {
            let rhs_i = if panels[i].terminal() == Some(t) { 1.0 } else { 0.0 };
            b2 += rhs_i * rhs_i;
            let row = &p_flat[i * n..(i + 1) * n];
            let mut pq_i = 0.0_f64;
            for j in 0..n {
                pq_i += row[j] * q[j];
            }
            let d = pq_i - rhs_i;
            r2 += d * d;
        }
        let denom = (p_fro * q_norm + b2.sqrt()).max(1e-30);
        worst = worst.max(r2.sqrt() / denom);
    }
    worst
}

const DENSE_CHOLESKY_MAX_N: usize = 512;

fn bem_c_and_res_from_q<P: BemPanel>(panels: &[P], n_term: usize, q_cols: &[Vec<f64>]) -> Matrix {
    let mut c_mat = vec![vec![0.0_f64; n_term]; n_term];
    for a in 0..n_term {
        for (i, pan) in panels.iter().enumerate() {
            if let Some(b) = pan.terminal() {
                c_mat[b][a] += q_cols[a][i];
            }
        }
    }
    for i in 0..n_term {
        for j in (i + 1)..n_term {
            let s = 0.5 * (c_mat[i][j] + c_mat[j][i]);
            c_mat[i][j] = s;
            c_mat[j][i] = s;
        }
    }
    c_mat
}

fn bem_op_residual_real<P: BemPanel>(op: &dyn Fn(&[f64], &mut [f64]), panels: &[P], q_cols: &[Vec<f64>]) -> f64 {
    let n = panels.len();
    let mut pq = vec![0.0_f64; n];
    let mut worst = 0.0_f64;
    for (t, q) in q_cols.iter().enumerate() {
        op(q, &mut pq);
        let q_norm = q.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut r2 = 0.0_f64;
        let mut b2 = 0.0_f64;
        let mut pq_norm2 = 0.0_f64;
        for i in 0..n {
            let rhs_i = if panels[i].terminal() == Some(t) { 1.0 } else { 0.0 };
            b2 += rhs_i * rhs_i;
            pq_norm2 += pq[i] * pq[i];
            let d = pq[i] - rhs_i;
            r2 += d * d;
        }
        let denom = (pq_norm2.sqrt() + b2.sqrt() + q_norm).max(1e-30);
        worst = worst.max(r2.sqrt() / denom);
    }
    worst
}

fn solve_real_elastance_system<P, F>(
    panels: &[P],
    n_term: usize,
    hmat_threshold: usize,
    hmat_opts: HMatrix2dOptions,
    entry: F,
) -> Result<(Matrix, Matrix, f64, &'static str), String>
where
    P: BemPanel,
    F: Fn(usize, usize) -> f64 + Sync,
{
    femcore::progress::check()?;
    let n = panels.len();
    if n == 0 {
        return Err("planar_bem found zero conductor sheet triangles".into());
    }
    if n_term == 0 {
        return Ok((Vec::new(), Vec::new(), 0.0, "dense_cholesky"));
    }

    let mut rhs_cols = vec![vec![0.0_f64; n]; n_term];
    for (i, pan) in panels.iter().enumerate() {
        if let Some(t) = pan.terminal() {
            if t < n_term {
                rhs_cols[t][i] = 1.0;
            }
        }
    }

    if n <= hmat_threshold {
        let par = n >= 48 && femcore::par::threads() > 1;
        let rows: Vec<Vec<f64>> = femcore::linalg::par::chunk_map(n, par, |i| {
            let mut row_upper = Vec::with_capacity(n - i);
            for j in i..n {
                row_upper.push(entry(i, j));
            }
            row_upper
        });
        femcore::progress::check()?;

        let mut p_flat = vec![0.0; n * n];
        for i in 0..n {
            for (off, &v) in rows[i].iter().enumerate() {
                let j = i + off;
                p_flat[i * n + j] = v;
                p_flat[j * n + i] = v;
            }
        }

        if let Ok(q_cols) = dense_cholesky_solve_many(&p_flat, n, &rhs_cols) {
            let c_mat = bem_c_and_res_from_q(panels, n_term, &q_cols);
            let rel_res = bem_dense_residual_real(&p_flat, panels, &q_cols);
            return Ok((c_mat, q_cols, rel_res, "dense_cholesky"));
        }

        // Fallback if tiny near-singular geometry fails strict SPD Cholesky
        let (eigs, vecs) = dense_eigh(&p_flat, n)?;
        let lam_max = eigs.iter().copied().fold(0.0_f64, f64::max);
        if lam_max <= 0.0 {
            return Err("planar_bem elastance matrix P is not positive definite".into());
        }
        let mut c_mat = vec![vec![0.0; n_term]; n_term];
        let mut q_cols = vec![vec![0.0; n]; n_term];
        for r in 0..n {
            if eigs[r] > 1e-13 * lam_max {
                let inv_l = 1.0 / eigs[r];
                let ur = &vecs[r];
                let mut gamma = vec![0.0; n_term];
                for (i, pan) in panels.iter().enumerate() {
                    if let Some(t) = pan.terminal() {
                        gamma[t] += ur[i];
                    }
                }
                for a in 0..n_term {
                    let sc_a = inv_l * gamma[a];
                    if sc_a != 0.0 {
                        for i in 0..n {
                            q_cols[a][i] += sc_a * ur[i];
                        }
                    }
                    for b in a..n_term {
                        let v = sc_a * gamma[b];
                        c_mat[a][b] += v;
                        if a != b {
                            c_mat[b][a] += v;
                        }
                    }
                }
            }
        }
        let rel_res = bem_dense_residual_real(&p_flat, panels, &q_cols);
        return Ok((c_mat, q_cols, rel_res, "dense_eigh"));
    }

    let boxes: Vec<([f64; 2], [f64; 2])> = panels.iter().map(BemPanel::bbox_2d).collect();
    let hmat = HMatrix2d::build(&boxes, &entry, hmat_opts)?;
    let mut q_cols = Vec::with_capacity(n_term);
    let max_it = (4 * n).max(1000);
    for rhs in &rhs_cols {
        let (sol, _, _) = hmat.solve_cg(rhs, 1.0e-10, max_it)?;
        q_cols.push(sol);
    }
    let c_mat = bem_c_and_res_from_q(panels, n_term, &q_cols);
    let rel_res = bem_op_residual_real(&|x, y| hmat.apply(x, y), panels, &q_cols);
    Ok((c_mat, q_cols, rel_res, "hmat2d_cg"))
}

/// Assembles and solves the symmetric `n x n` BEM elastance system `P q_t = e_t`, using
/// `faer` dense Cholesky (`LL^T`) for `n <= hmat_threshold` and strong-admissibility `HMatrix2d`
/// + Jacobi-preconditioned `ksp::Cg` above it.
fn assemble_and_solve_bem_with_threshold(
    panels: &[Panel],
    n_term: usize,
    stack: &LayeredStack,
    hmat_threshold: usize,
    aniso: Option<&AnisoInterfaceKernel>,
) -> Result<(Matrix, Matrix, f64, &'static str), String> {
    let c0 = 1.0 / (4.0 * PI * EPS0 * stack.eps_eff());
    let images = stack.images();
    solve_real_elastance_system(panels, n_term, hmat_threshold, HMatrix2dOptions::default(), |i, j| {
        panel_pair_elastance(&panels[i], &panels[j], c0, &images, i == j, aniso)
    })
}

/// Assembles the symmetric `n x n` BEM elastance matrix `P`, solves `P q_t = e_t`, and
/// returns `(maxwell_matrix_f, panel_charges_per_terminal, max_backward_residual, solver_kind)`.
fn assemble_and_solve_bem(
    panels: &[Panel],
    n_term: usize,
    stack: &LayeredStack,
    aniso: Option<&AnisoInterfaceKernel>,
) -> Result<(Matrix, Matrix, f64, &'static str), String> {
    assemble_and_solve_bem_with_threshold(panels, n_term, stack, DENSE_CHOLESKY_MAX_N, aniso)
}

/// Applies log-space SPD Richardson extrapolation (`r = 2`, `w_1 = 2.0`) to coarse (`c0`) and
/// 1->4 subdivided fine (`c1`) Maxwell capacitance matrices.
pub fn extrapolate_spd_log_space(c0: &[Vec<f64>], c1: &[Vec<f64>], w1: f64) -> Result<Vec<Vec<f64>>, String> {
    let m = c0.len();
    if m == 0 {
        return Ok(Vec::new());
    }
    if m == 1 {
        let v0 = c0[0][0].max(1e-30);
        let v1 = c1[0][0].max(1e-30);
        let ext = (w1 * v1.ln() + (1.0 - w1) * v0.ln()).exp();
        return Ok(vec![vec![ext]]);
    }

    // Try positive physical mutual/ground component log-space extrapolation first (preserves sign of all off-diagonals
    // and strict diagonal dominance), falling back to Log-Euclidean matrix log/exp via dense_eigh if any ground sum <= 0.
    let mut g0 = vec![0.0; m];
    let mut g1 = vec![0.0; m];
    let mut all_pos = true;
    for i in 0..m {
        g0[i] = c0[i].iter().sum();
        g1[i] = c1[i].iter().sum();
        if g0[i] <= 1e-30 || g1[i] <= 1e-30 {
            all_pos = false;
        }
        for j in (i + 1)..m {
            if -c0[i][j] <= 1e-30 || -c1[i][j] <= 1e-30 {
                all_pos = false;
            }
        }
    }
    if all_pos {
        let mut ext = vec![vec![0.0; m]; m];
        for i in 0..m {
            let gi = (w1 * g1[i].ln() + (1.0 - w1) * g0[i].ln()).exp();
            ext[i][i] += gi;
            for j in (i + 1)..m {
                let m0 = -c0[i][j];
                let m1 = -c1[i][j];
                let mij = (w1 * m1.ln() + (1.0 - w1) * m0.ln()).exp();
                ext[i][j] = -mij;
                ext[j][i] = -mij;
                ext[i][i] += mij;
                ext[j][j] += mij;
            }
        }
        return Ok(ext);
    }

    // Matrix Log-Euclidean SPD extrapolation: exp(w1 * log(C1) + (1 - w1) * log(C0))
    let mat_log = |c: &[Vec<f64>]| -> Result<Vec<f64>, String> {
        let mut flat = Vec::with_capacity(m * m);
        for r in c {
            flat.extend_from_slice(r);
        }
        let (eigs, vecs) = dense_eigh(&flat, m)?;
        let lmax = eigs.iter().copied().fold(0.0_f64, f64::max).max(1e-30);
        let mut out = vec![0.0; m * m];
        for k in 0..m {
            let lk = eigs[k].max(1e-14 * lmax).ln();
            for i in 0..m {
                for j in 0..m {
                    out[i * m + j] += lk * vecs[k][i] * vecs[k][j];
                }
            }
        }
        Ok(out)
    };
    let l0 = mat_log(c0)?;
    let l1 = mat_log(c1)?;
    let l_ext: Vec<f64> = l0.iter().zip(&l1).map(|(&a, &b)| w1 * b + (1.0 - w1) * a).collect();
    let (eigs, vecs) = dense_eigh(&l_ext, m)?;
    let mut out = vec![vec![0.0; m]; m];
    for k in 0..m {
        let ek = eigs[k].exp();
        for i in 0..m {
            for j in 0..m {
                out[i][j] += ek * vecs[k][i] * vecs[k][j];
            }
        }
    }
    for i in 0..m {
        for j in (i + 1)..m {
            let s = 0.5 * (out[i][j] + out[j][i]);
            out[i][j] = s;
            out[j][i] = s;
        }
    }
    Ok(out)
}

fn domain_scalar_eps(mesh: &Discretisation, spec: &Problem) -> BTreeMap<i32, f64> {
    let mut map = BTreeMap::new();
    for d in mesh.domain_labels() {
        let eps = if let Some(t) = spec.materials.aniso.get(&d).and_then(|a| a.permittivity.as_ref()) {
            let m = material::tensor_global(t, spec.materials.aniso[&d].euler_deg);
            if tensor_is_anisotropic(m) {
                aniso_equiv_eps(m)
            } else {
                (m[0][0] + m[1][1] + m[2][2]) / 3.0
            }
        } else {
            spec.materials.get(d, "eps_r").or_else(|| spec.materials.default.get("eps_r").copied()).unwrap_or(1.0)
        };
        map.insert(d, eps);
    }
    map
}

/// Detects whether `mesh` or `spec` represents a 3D resolved finite-thickness conductor sheet
/// (`thickness > 0`) or substrate over-etch trench (`etch_depth > 0`), which cannot be reduced to
/// a zero-thickness 2D planar interface in `planar_bem`.
pub fn has_thick_sheet_or_trench_geometry(mesh: &Discretisation, spec: &Problem) -> bool {
    if spec.sheet_thickness_m.values().any(|&t| t > 0.0) || spec.sheet_etch_depth_m.values().any(|&t| t > 0.0) {
        return true;
    }
    if mesh.dim != 3 || mesh.n_cells() == 0 {
        return false;
    }
    let mut term_labels = BTreeSet::new();
    for bc in &spec.bcs {
        if matches!(bc.kind, BcKind::Terminal(_)) {
            term_labels.extend(bc.labels.iter().copied());
        }
    }
    let (lo, hi) = mesh.bbox();
    let span = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]).max(1e-30);
    let bbox_tol = 1e-7 * span;
    let is_on_outer = |p0: &[f64], p1: &[f64], p2: &[f64]| -> bool {
        (0..3).any(|ax| {
            ((p0[ax] - lo[ax]).abs() < bbox_tol
                && (p1[ax] - lo[ax]).abs() < bbox_tol
                && (p2[ax] - lo[ax]).abs() < bbox_tol)
                || ((p0[ax] - hi[ax]).abs() < bbox_tol
                    && (p1[ax] - hi[ax]).abs() < bbox_tol
                    && (p2[ax] - hi[ax]).abs() < bbox_tol)
        })
    };
    let normal_z_ratio = |p0: &[f64], p1: &[f64], p2: &[f64]| -> f64 {
        let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
        let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
        let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        let nl = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        if nl > 1e-30 {
            n[2].abs() / nl
        } else {
            1.0
        }
    };
    let exterior = mesh.exterior_facets();
    for f in 0..mesh.n_facets() {
        if term_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let (p0, p1, p2) = (mesh.point(fv[0] as usize), mesh.point(fv[1] as usize), mesh.point(fv[2] as usize));
            if normal_z_ratio(p0, p1, p2) < 0.99 || (exterior[f] && !is_on_outer(p0, p1, p2)) {
                return true;
            }
        }
    }
    let dom_eps = domain_scalar_eps(mesh, spec);
    let f2c = femcore::fem::build_face_to_cells_3d(mesh);
    for (key, cs) in &f2c {
        if cs.len() == 2 {
            let e0 = dom_eps.get(&mesh.cell_labels[cs[0].0]).copied().unwrap_or(1.0);
            let e1 = dom_eps.get(&mesh.cell_labels[cs[1].0]).copied().unwrap_or(1.0);
            if (e0 - e1).abs() > 1e-6 {
                let (p0, p1, p2) =
                    (mesh.point(key[0] as usize), mesh.point(key[1] as usize), mesh.point(key[2] as usize));
                if normal_z_ratio(p0, p1, p2) < 0.99 {
                    return true;
                }
            }
        }
    }
    false
}

/// Checks whether `mesh` and `spec` represent a planar sheet capacitance problem suitable for
/// automatic selection (`formulation = "auto"`).
pub fn can_use_planar_bem(mesh: &Discretisation, spec: &Problem) -> bool {
    if mesh.dim != 3 {
        return false;
    }
    if spec.adapt_passes > 1 {
        return false;
    }
    if spec.flux_bounds != "none" {
        return false;
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::FarField { .. } | BcKind::InfiniteElement(_))) {
        return false;
    }
    if has_thick_sheet_or_trench_geometry(mesh, spec) {
        return false;
    }
    let has_terminal = spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Terminal(_)));
    if !has_terminal {
        return false;
    }
    extract_3d_panels_and_stack(mesh, spec).is_ok()
}

#[allow(clippy::type_complexity)]
fn extract_3d_panels_and_stack(
    mesh: &Discretisation,
    spec: &Problem,
) -> Result<(Vec<(String, Vec<i32>)>, Vec<Panel>, LayeredStack, f64), String> {
    let mut terminals: Vec<(String, Vec<i32>)> = Vec::new();
    let mut ground_labels: BTreeSet<i32> = BTreeSet::new();
    for bc in &spec.bcs {
        match &bc.kind {
            BcKind::Terminal(name) => {
                let name = name.trim();
                if name.is_empty() {
                    return Err("terminal condition requires a non-empty 'name'".into());
                }
                if let Some((_, labs)) = terminals.iter_mut().find(|(n, _)| n == name) {
                    for &l in &bc.labels {
                        if !labs.contains(&l) {
                            labs.push(l);
                        }
                    }
                } else {
                    terminals.push((name.to_string(), bc.labels.clone()));
                }
            }
            BcKind::Ground => {
                ground_labels.extend(bc.labels.iter().copied());
            }
            BcKind::Potential(v) if v.abs() < 1e-15 => {
                ground_labels.extend(bc.labels.iter().copied());
            }
            _ => {}
        }
    }
    if terminals.is_empty() {
        return Err("planar_bem requires at least one terminal boundary condition".into());
    }

    let mut label_to_term: BTreeMap<i32, usize> = BTreeMap::new();
    for (idx, (_, labs)) in terminals.iter().enumerate() {
        for &l in labs {
            label_to_term.insert(l, idx);
        }
    }

    let exterior = mesh.exterior_facets();
    let (mut z_min_all, mut z_max_all) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut ext_lo, mut ext_hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in 0..mesh.n_points() {
        let p = mesh.point(v);
        z_min_all = z_min_all.min(p[2]);
        z_max_all = z_max_all.max(p[2]);
        for k in 0..3 {
            ext_lo[k] = ext_lo[k].min(p[k]);
            ext_hi[k] = ext_hi[k].max(p[k]);
        }
    }
    let extent = (ext_hi[0] - ext_lo[0]).max(ext_hi[1] - ext_lo[1]).max(ext_hi[2] - ext_lo[2]).max(1e-30);
    let z_tol = 1e-5 * extent;

    // Collect interior terminal facets to determine z_sheet
    let mut z_sum = 0.0;
    let mut z_cnt = 0usize;
    let mut term_facets: Vec<(usize, usize)> = Vec::new();
    for f in 0..mesh.n_facets() {
        let lab = mesh.facet_labels[f];
        if let Some(&t_idx) = label_to_term.get(&lab) {
            if !exterior[f] {
                let fv = mesh.facet(f);
                for &v in fv {
                    z_sum += mesh.point(v as usize)[2];
                    z_cnt += 1;
                }
                term_facets.push((f, t_idx));
            }
        }
    }
    if term_facets.is_empty() {
        // Fallback: if all terminal facets lie on a single exterior plane (e.g. a 1-sided half-box mesh), allow them
        for f in 0..mesh.n_facets() {
            let lab = mesh.facet_labels[f];
            if let Some(&t_idx) = label_to_term.get(&lab) {
                let fv = mesh.facet(f);
                for &v in fv {
                    z_sum += mesh.point(v as usize)[2];
                    z_cnt += 1;
                }
                term_facets.push((f, t_idx));
            }
        }
    }
    if term_facets.is_empty() {
        return Err("planar_bem found no facets matching the terminal boundary labels".into());
    }
    let z_sheet = z_sum / (z_cnt as f64);

    // Verify all terminal facets lie on z = z_sheet
    for &(f, _) in &term_facets {
        for &v in mesh.facet(f) {
            let z = mesh.point(v as usize)[2];
            if (z - z_sheet).abs() > z_tol {
                return Err(format!(
                    "planar_bem requires coplanar terminal sheets on a single z plane (found z = {z:.3e} vs z_sheet = {z_sheet:.3e})"
                ));
            }
        }
    }

    // Also include any interior coplanar ground facets lying on z = z_sheet
    let mut coplanar_ground_facets: Vec<usize> = Vec::new();
    for f in 0..mesh.n_facets() {
        let lab = mesh.facet_labels[f];
        if !exterior[f] && ground_labels.contains(&lab) && !label_to_term.contains_key(&lab) {
            let fv = mesh.facet(f);
            if fv.iter().all(|&v| (mesh.point(v as usize)[2] - z_sheet).abs() <= z_tol) {
                coplanar_ground_facets.push(f);
            }
        }
    }

    // Identify perimeter rim vertices of the sheet facets on z = z_sheet
    let mut edge_count: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for &(f, _) in &term_facets {
        let fv = mesh.facet(f);
        for &(a, b) in &[(fv[0], fv[1]), (fv[1], fv[2]), (fv[2], fv[0])] {
            *edge_count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    for &f in &coplanar_ground_facets {
        let fv = mesh.facet(f);
        for &(a, b) in &[(fv[0], fv[1]), (fv[1], fv[2]), (fv[2], fv[0])] {
            *edge_count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    let mut rim_verts = vec![false; mesh.n_points()];
    for (&(a, b), &cnt) in &edge_count {
        if cnt == 1 {
            rim_verts[a as usize] = true;
            rim_verts[b as usize] = true;
        }
    }

    let mut panels = Vec::with_capacity(term_facets.len() + coplanar_ground_facets.len());
    for &(f, t_idx) in &term_facets {
        let fv = mesh.facet(f);
        let p0 = mesh.point(fv[0] as usize);
        let p1 = mesh.point(fv[1] as usize);
        let p2 = mesh.point(fv[2] as usize);
        let is_rim = rim_verts[fv[0] as usize] || rim_verts[fv[1] as usize] || rim_verts[fv[2] as usize];
        if let Some(pan) = Panel::new([[p0[0], p0[1]], [p1[0], p1[1]], [p2[0], p2[1]]], Some(t_idx), is_rim) {
            panels.push(pan);
        }
    }
    for &f in &coplanar_ground_facets {
        let fv = mesh.facet(f);
        let p0 = mesh.point(fv[0] as usize);
        let p1 = mesh.point(fv[1] as usize);
        let p2 = mesh.point(fv[2] as usize);
        let is_rim = rim_verts[fv[0] as usize] || rim_verts[fv[1] as usize] || rim_verts[fv[2] as usize];
        if let Some(pan) = Panel::new([[p0[0], p0[1]], [p1[0], p1[1]], [p2[0], p2[1]]], None, is_rim) {
            panels.push(pan);
        }
    }

    // Auto-detect dielectric stack above and below z_sheet from mesh domains
    let dom_eps = domain_scalar_eps(mesh, spec);
    let mut dom_z_range: BTreeMap<i32, (f64, f64, f64, usize)> = BTreeMap::new();
    for c in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[c];
        let cv = mesh.cell(c);
        let (mut z0, mut z1, mut zc) = (f64::INFINITY, f64::NEG_INFINITY, 0.0);
        for &v in cv {
            let z = mesh.point(v as usize)[2];
            z0 = z0.min(z);
            z1 = z1.max(z);
            zc += 0.25 * z;
        }
        let e = dom_z_range.entry(dom).or_insert((f64::INFINITY, f64::NEG_INFINITY, 0.0, 0));
        e.0 = e.0.min(z0);
        e.1 = e.1.max(z1);
        e.2 += zc;
        e.3 += 1;
    }

    let mut above_doms: Vec<(i32, f64, f64, f64)> = Vec::new();
    let mut below_doms: Vec<(i32, f64, f64, f64)> = Vec::new();
    for (&dom, &(z0, z1, zsum, cnt)) in &dom_z_range {
        let z_mean = zsum / (cnt.max(1) as f64);
        if z_mean > z_sheet {
            above_doms.push((dom, z0, z1, z_mean));
        } else {
            below_doms.push((dom, z0, z1, z_mean));
        }
    }
    // Sort above domains by increasing z_mean (closest to z_sheet first), below domains by decreasing z_mean
    above_doms.sort_by(|a, b| a.3.partial_cmp(&b.3).unwrap_or(std::cmp::Ordering::Equal));
    below_doms.sort_by(|a, b| b.3.partial_cmp(&a.3).unwrap_or(std::cmp::Ordering::Equal));

    let eps_top = above_doms.first().and_then(|(d, _, _, _)| dom_eps.get(d).copied()).unwrap_or(1.0);
    let (sub_dom_opt, z_sub_bot, eps_sub) = match below_doms.first() {
        Some(&(d, z0, _, _)) => (Some(d), z0, dom_eps.get(&d).copied().unwrap_or(1.0)),
        None => (None, z_sheet, eps_top),
    };
    let t_sub = if sub_dom_opt.is_some() { (z_sheet - z_sub_bot).max(0.0) } else { f64::INFINITY };

    // Check if the plane z = z_sub_bot carries Ground facets (and whether top z = z_max_all is also grounded)
    let mut bot_grounded = false;
    let mut top_grounded = false;
    for f in 0..mesh.n_facets() {
        let lab = mesh.facet_labels[f];
        if ground_labels.contains(&lab) {
            let fv = mesh.facet(f);
            if fv.iter().all(|&v| (mesh.point(v as usize)[2] - z_sub_bot).abs() <= z_tol) {
                bot_grounded = true;
            }
            if fv.iter().all(|&v| (mesh.point(v as usize)[2] - z_max_all).abs() <= z_tol) {
                top_grounded = true;
            }
        }
    }

    let (eps_bot, grounded_backplane, t_sub_eff) = if below_doms.len() > 2 {
        return Err(format!(
            "planar_bem supports at most 2 dielectric regions below z = {z_sheet:.3e} m (substrate + bottom half-space), found {}",
            below_doms.len()
        ));
    } else if below_doms.len() == 2 {
        let d_bot = below_doms[1].0;
        let e_bot = dom_eps.get(&d_bot).copied().unwrap_or(1.0);
        (e_bot, bot_grounded, t_sub)
    } else if bot_grounded && !top_grounded {
        // Explicit grounded backplane on bottom of substrate (with open top)
        (1.0, true, t_sub)
    } else if bot_grounded && top_grounded {
        // All exterior walls grounded (3D FEM box enclosure): bottom wall at z_sub_bot is at V = 0
        (1.0, true, t_sub)
    } else {
        // Ungrounded bottom: if domain name mentions halfspace/inf, treat as semi-infinite; else finite slab in eps_top
        let is_halfspace = sub_dom_opt.and_then(|d| spec.domain_names.get(&d)).is_some_and(|name| {
            let low = name.to_ascii_lowercase();
            low.contains("halfspace") || low.contains("inf")
        });
        if is_halfspace {
            (eps_sub, false, f64::INFINITY)
        } else {
            (eps_top, false, t_sub)
        }
    };

    let stack = LayeredStack { eps_top, eps_sub, eps_bot, t_sub: t_sub_eff, grounded_backplane };
    Ok((terminals, panels, stack, z_sheet))
}

#[allow(clippy::type_complexity)]
fn extract_2d_panels_and_stack(
    mesh: &Discretisation,
    spec: &Problem,
) -> Result<(Vec<(String, Vec<i32>)>, Vec<Panel>, LayeredStack), String> {
    let mut terminals: Vec<(String, Vec<i32>)> = Vec::new();
    let mut ground_labels: BTreeSet<i32> = BTreeSet::new();
    for bc in &spec.bcs {
        match &bc.kind {
            BcKind::Terminal(name) => {
                let name = name.trim();
                if name.is_empty() {
                    return Err("terminal condition requires a non-empty 'name'".into());
                }
                if let Some((_, labs)) = terminals.iter_mut().find(|(n, _)| n == name) {
                    for &l in &bc.labels {
                        if !labs.contains(&l) {
                            labs.push(l);
                        }
                    }
                } else {
                    terminals.push((name.to_string(), bc.labels.clone()));
                }
            }
            BcKind::Ground => {
                ground_labels.extend(bc.labels.iter().copied());
            }
            BcKind::Potential(v) if v.abs() < 1e-15 => {
                ground_labels.extend(bc.labels.iter().copied());
            }
            _ => {}
        }
    }
    if terminals.is_empty() {
        return Err("planar_bem requires at least one terminal boundary condition".into());
    }
    let mut label_to_term: BTreeMap<i32, usize> = BTreeMap::new();
    for (idx, (_, labs)) in terminals.iter().enumerate() {
        for &l in labs {
            label_to_term.insert(l, idx);
        }
    }

    // Map 2D mesh vertices to boundary facet labels, then assign each 2D domain to the terminal or ground
    // touching its boundary facets.
    let mut vert_term: Vec<Option<usize>> = vec![None; mesh.n_points()];
    let mut vert_ground = vec![false; mesh.n_points()];
    let mut rim_verts = vec![false; mesh.n_points()];
    for f in 0..mesh.n_facets() {
        let lab = mesh.facet_labels[f];
        let fv = mesh.facet(f);
        if let Some(&t_idx) = label_to_term.get(&lab) {
            for &v in fv {
                vert_term[v as usize] = Some(t_idx);
                rim_verts[v as usize] = true;
            }
        } else if ground_labels.contains(&lab) {
            for &v in fv {
                vert_ground[v as usize] = true;
                rim_verts[v as usize] = true;
            }
        }
    }

    let mut dom_term: BTreeMap<i32, Option<usize>> = BTreeMap::new();
    for d in mesh.domain_labels() {
        let mut counts: BTreeMap<usize, usize> = BTreeMap::new();
        let mut g_cnt = 0usize;
        for c in 0..mesh.n_cells() {
            if mesh.cell_labels[c] == d {
                for &v in mesh.cell(c) {
                    if let Some(t) = vert_term[v as usize] {
                        *counts.entry(t).or_insert(0) += 1;
                    }
                    if vert_ground[v as usize] {
                        g_cnt += 1;
                    }
                }
            }
        }
        if let Some((&best_t, _)) = counts.iter().max_by_key(|e| e.1) {
            // Only assign domain `d` to `best_t` if it does not touch multiple distinct terminals
            if counts.len() == 1 {
                dom_term.insert(d, Some(best_t));
            }
        } else if g_cnt > 0 {
            dom_term.insert(d, None);
        }
    }

    let mut panels = Vec::new();
    for c in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[c];
        if let Some(&term_opt) = dom_term.get(&dom) {
            let cv = mesh.cell(c);
            let p0 = mesh.point(cv[0] as usize);
            let p1 = mesh.point(cv[1] as usize);
            let p2 = mesh.point(cv[2] as usize);
            let is_rim = rim_verts[cv[0] as usize] || rim_verts[cv[1] as usize] || rim_verts[cv[2] as usize];
            if let Some(pan) = Panel::new([[p0[0], p0[1]], [p1[0], p1[1]], [p2[0], p2[1]]], term_opt, is_rim) {
                panels.push(pan);
            }
        }
    }

    let dom_eps = domain_scalar_eps(mesh, spec);
    let eps_eff = dom_eps.values().copied().next().unwrap_or(1.0);
    let stack = LayeredStack {
        eps_top: eps_eff,
        eps_sub: eps_eff,
        eps_bot: eps_eff,
        t_sub: f64::INFINITY,
        grounded_backplane: false,
    };
    Ok((terminals, panels, stack))
}

fn invert_spd_ec_matrix(maxwell: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = maxwell.len();
    if n == 0 {
        return Ok(vec![]);
    }
    let mut flat = Vec::with_capacity(n * n);
    for row in maxwell {
        flat.extend_from_slice(row);
    }
    let (eigs, vecs) = dense_eigh(&flat, n)?;
    let lam_max = eigs.iter().copied().fold(0.0_f64, f64::max);
    let scale = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H);
    let mut ec = vec![vec![0.0; n]; n];
    if lam_max <= 0.0 {
        return Ok(ec);
    }
    for k in 0..n {
        if eigs[k] > 1e-13 * lam_max {
            let inv_l = scale / eigs[k];
            for i in 0..n {
                for j in 0..n {
                    ec[i][j] += inv_l * vecs[k][i] * vecs[k][j];
                }
            }
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let s = 0.5 * (ec[i][j] + ec[j][i]);
            ec[i][j] = s;
            ec[j][i] = s;
        }
    }
    Ok(ec)
}

fn build_tls_meta(mesh: &Discretisation, spec: &Problem) -> TlsMeta {
    let domain_eps_r = domain_scalar_eps(mesh, spec);
    let mut cond_set = BTreeSet::new();
    for bc in &spec.bcs {
        if matches!(bc.kind, BcKind::Potential(_) | BcKind::Ground | BcKind::Terminal(_)) {
            cond_set.extend(bc.labels.iter().copied());
        }
    }
    let conductor_labels: Vec<i32> = cond_set.iter().copied().collect();
    let exterior = mesh.exterior_facets();
    let mut sheet_set = BTreeSet::new();
    let mut pec_set = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        let lab = mesh.facet_labels[f];
        if cond_set.contains(&lab) {
            if exterior[f] {
                pec_set.insert(lab);
            } else {
                sheet_set.insert(lab);
            }
        }
    }
    TlsMeta {
        domain_eps_r,
        domain_names: spec.domain_names.clone(),
        conductor_labels,
        sheet_labels: sheet_set.into_iter().collect(),
        sheet_thickness_m: spec.sheet_thickness_m.iter().filter(|&(_, &t)| t > 0.0).map(|(&k, &v)| (k, v)).collect(),
        pec_labels: pec_set.into_iter().collect(),
        interfaces: spec.tls_interfaces.clone(),
    }
}

#[inline]
fn c2_add(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] + b[0], a[1] + b[1]]
}
#[inline]
fn c2_sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}
#[inline]
fn c2_mul(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}
#[inline]
fn c2_div(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let d = (b[0] * b[0] + b[1] * b[1]).max(1e-300);
    [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]
}
#[inline]
fn c2_abs(a: [f64; 2]) -> f64 {
    a[0].hypot(a[1])
}

fn solve_complex_linear_multi(
    p_re: &[f64],
    p_im: &[f64],
    rhs_re: &[Vec<f64>],
    n: usize,
) -> Result<(Matrix, Matrix), String> {
    let nrhs = rhs_re.len();
    let mut a = vec![[0.0_f64; 2]; n * n];
    for idx in 0..(n * n) {
        a[idx] = [p_re[idx], p_im[idx]];
    }
    let mut b = vec![vec![[0.0_f64; 2]; nrhs]; n];
    for i in 0..n {
        for r in 0..nrhs {
            b[i][r] = [rhs_re[r][i], 0.0];
        }
    }
    for k in 0..n {
        let mut piv = k;
        let mut best = c2_abs(a[k * n + k]);
        for i in (k + 1)..n {
            let v = c2_abs(a[i * n + k]);
            if v > best {
                best = v;
                piv = i;
            }
        }
        if best <= 1e-300 {
            return Err("planar_bem complex elastance matrix is singular".into());
        }
        if piv != k {
            for j in k..n {
                a.swap(k * n + j, piv * n + j);
            }
            b.swap(k, piv);
        }
        let akk = a[k * n + k];
        for i in (k + 1)..n {
            let factor = c2_div(a[i * n + k], akk);
            a[i * n + k] = [0.0, 0.0];
            if factor[0] == 0.0 && factor[1] == 0.0 {
                continue;
            }
            for j in (k + 1)..n {
                a[i * n + j] = c2_sub(a[i * n + j], c2_mul(factor, a[k * n + j]));
            }
            for r in 0..nrhs {
                b[i][r] = c2_sub(b[i][r], c2_mul(factor, b[k][r]));
            }
        }
    }
    let mut x_re = vec![vec![0.0; n]; nrhs];
    let mut x_im = vec![vec![0.0; n]; nrhs];
    for i in (0..n).rev() {
        let aii = a[i * n + i];
        for r in 0..nrhs {
            let mut sum = b[i][r];
            for j in (i + 1)..n {
                let xjr = [x_re[r][j], x_im[r][j]];
                sum = c2_sub(sum, c2_mul(a[i * n + j], xjr));
            }
            let xi = c2_div(sum, aii);
            x_re[r][i] = xi[0];
            x_im[r][i] = xi[1];
        }
    }
    Ok((x_re, x_im))
}

#[allow(clippy::too_many_arguments)]
fn assemble_complex_c_from_entry<P, F>(panels: &[P], n_term: usize, entry: F) -> Result<(Matrix, Matrix), String>
where
    P: BemPanel,
    F: Fn(usize, usize) -> [f64; 2] + Sync,
{
    let n = panels.len();
    let par = n >= 48 && femcore::par::threads() > 1;
    let rows: Vec<Vec<[f64; 2]>> = femcore::linalg::par::chunk_map(n, par, |i| {
        let mut row_u = Vec::with_capacity(n - i);
        for j in i..n {
            row_u.push(entry(i, j));
        }
        row_u
    });

    let mut p_re = vec![0.0; n * n];
    let mut p_im = vec![0.0; n * n];
    for i in 0..n {
        for (off, &v) in rows[i].iter().enumerate() {
            let j = i + off;
            p_re[i * n + j] = v[0];
            p_re[j * n + i] = v[0];
            p_im[i * n + j] = v[1];
            p_im[j * n + i] = v[1];
        }
    }

    let mut rhs = vec![vec![0.0; n]; n_term];
    for (i, pan) in panels.iter().enumerate() {
        if let Some(t) = pan.terminal() {
            rhs[t][i] = 1.0;
        }
    }
    let (q_re, q_im) = solve_complex_linear_multi(&p_re, &p_im, &rhs, n)?;
    // C_tilde = K^T (q_re + i q_im) = C_re - i C_im => C_re = K^T q_re, C_im = -K^T q_im
    let mut c_re = vec![vec![0.0; n_term]; n_term];
    let mut c_im = vec![vec![0.0; n_term]; n_term];
    for a in 0..n_term {
        for b in a..n_term {
            let mut sr = 0.0;
            let mut si = 0.0;
            for i in 0..n {
                if panels[i].terminal() == Some(a) {
                    sr += q_re[b][i];
                    si -= q_im[b][i];
                }
                if a != b && panels[i].terminal() == Some(b) {
                    sr += q_re[a][i];
                    si -= q_im[a][i];
                }
            }
            if a != b {
                sr *= 0.5;
                si *= 0.5;
            }
            c_re[a][b] = sr;
            c_re[b][a] = sr;
            c_im[a][b] = si;
            c_im[b][a] = si;
        }
    }
    Ok((c_re, c_im))
}

fn assemble_and_solve_bem_complex_loss(
    panels: &[Panel],
    n_term: usize,
    stack: &LayeredStack,
    eps_top_im: f64,
    eps_sub_im: f64,
    eps_bot_im: f64,
) -> Result<(Matrix, Matrix), String> {
    // Complex relative permittivities: eps_m_tilde = eps_m - i * eps_m_im
    let e1 = [stack.eps_top, -eps_top_im];
    let e2 = [stack.eps_sub, -eps_sub_im];
    let e3 = [stack.eps_bot, -eps_bot_im];
    let eps_eff = [0.5 * (e1[0] + e2[0]), 0.5 * (e1[1] + e2[1])];
    let c0 = c2_div([1.0 / (4.0 * PI * EPS0), 0.0], eps_eff);

    let mut c_images: Vec<([f64; 2], f64)> = Vec::new();
    if stack.t_sub.is_finite() && stack.t_sub > 0.0 {
        let k21 = c2_div(c2_sub(e2, e1), c2_add(e2, e1));
        let k23 = if stack.grounded_backplane { [-1.0, 0.0] } else { c2_div(c2_sub(e2, e3), c2_add(e2, e3)) };
        if c2_abs(k23) >= 1e-15 {
            let scale = c2_div([2.0 * e2[0], 2.0 * e2[1]], c2_add(e1, e2));
            let r = c2_mul(k21, k23);
            let mut coeff = k23;
            let mut last_n = 0usize;
            for m in 1..=MAX_IMAGES {
                if c2_abs(coeff) < IMAGE_TOL {
                    break;
                }
                c_images.push((c2_mul(scale, coeff), 2.0 * (m as f64) * stack.t_sub));
                last_n = m;
                coeff = c2_mul(coeff, r);
            }
            let one_minus_r = c2_sub([1.0, 0.0], r);
            if last_n == MAX_IMAGES && c2_abs(coeff) >= IMAGE_TOL && c2_abs(one_minus_r) > 1e-12 {
                c_images
                    .push((c2_mul(scale, c2_div(coeff, one_minus_r)), 2.0 * ((MAX_IMAGES + 1) as f64) * stack.t_sub));
            }
        }
    }

    let re_imgs: Vec<(f64, f64)> = c_images.iter().map(|&(w, d)| (w[0], d)).collect();
    let im_imgs: Vec<(f64, f64)> = c_images.iter().map(|&(w, d)| (w[1], d)).collect();
    assemble_complex_c_from_entry(panels, n_term, |i, j| {
        let s_re = panel_pair_elastance(&panels[i], &panels[j], 1.0, &re_imgs, i == j, None);
        let s_im = if c_images.is_empty() {
            0.0
        } else {
            // Subtract the direct 1/rho term from panel_pair_elastance so s_im contains only image terms
            panel_pair_elastance(&panels[i], &panels[j], 1.0, &im_imgs, i == j, None)
                - panel_pair_elastance(&panels[i], &panels[j], 1.0, &[], i == j, None)
        };
        c2_mul(c0, [s_re, s_im])
    })
}

fn detect_stack_layer_loss(
    mesh: &Discretisation,
    spec: &Problem,
    stack: &LayeredStack,
    omega: f64,
) -> ([f64; 3], f64, bool) {
    let dom_loss = |d: i32| -> (f64, f64, bool) {
        let er = spec.materials.get(d, "eps_r").or_else(|| spec.materials.default.get("eps_r").copied()).unwrap_or(1.0);
        let td = spec
            .materials
            .get(d, "tan_delta")
            .or_else(|| spec.materials.default.get("tan_delta").copied())
            .unwrap_or(0.0);
        let eim = spec
            .materials
            .get(d, "eps_r_im")
            .or_else(|| spec.materials.default.get("eps_r_im").copied())
            .unwrap_or(er * td);
        let sig =
            spec.materials.get(d, "sigma").or_else(|| spec.materials.default.get("sigma").copied()).unwrap_or(0.0);
        let c_loss = omega * EPS0 * eim + sig;
        let td_eff = if er.abs() > 0.0 {
            if omega > 0.0 {
                (c_loss / (omega * EPS0 * er)).abs()
            } else {
                (eim / er).abs()
            }
        } else {
            0.0
        };
        (c_loss, td_eff, sig.abs() > 0.0)
    };
    let omega_eff = if omega > 0.0 { omega } else { 1.0 };
    if mesh.dim != 3 {
        if let Some(d0) = mesh.domain_labels().into_iter().next() {
            let (cl, td, has_sig) = dom_loss(d0);
            let eim = cl / (omega_eff * EPS0);
            return ([eim, eim, eim], td, has_sig);
        }
        return ([0.0; 3], 0.0, false);
    }
    let mut dom_z: BTreeMap<i32, (f64, usize)> = BTreeMap::new();
    for c in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[c];
        let zc: f64 = mesh.cell(c).iter().map(|&v| 0.25 * mesh.point(v as usize)[2]).sum();
        let e = dom_z.entry(dom).or_insert((0.0, 0));
        e.0 += zc;
        e.1 += 1;
    }
    let mut sorted_doms: Vec<(i32, f64)> =
        dom_z.into_iter().map(|(d, (zs, cnt))| (d, zs / (cnt.max(1) as f64))).collect();
    // Match domains to top / sub / bot by z-ordering and permittivity
    sorted_doms.sort_by(|a, b| b.1.total_cmp(&a.1)); // highest z first
    let mut max_td = 0.0_f64;
    let mut any_sig = false;
    for &(d, _) in &sorted_doms {
        let (_, td, has_sig) = dom_loss(d);
        max_td = max_td.max(td);
        any_sig |= has_sig;
    }
    let top_d = sorted_doms.first().map(|x| x.0);
    let sub_d = if sorted_doms.len() >= 2 { Some(sorted_doms[1].0) } else { top_d };
    let bot_d = if sorted_doms.len() >= 3 {
        Some(sorted_doms[2].0)
    } else if !stack.t_sub.is_finite() {
        sub_d
    } else {
        top_d
    };
    let eim_of = |d_opt: Option<i32>| -> f64 { d_opt.map_or(0.0, |d| dom_loss(d).0 / (omega_eff * EPS0)) };
    ([eim_of(top_d), eim_of(sub_d), eim_of(bot_d)], max_td, any_sig)
}

/// Solves a multi-terminal planar sheet capacitance problem with an explicit [`LayeredStack`].
pub fn solve_planar_bem_with_stack(
    mesh: &Discretisation,
    spec: &Problem,
    stack_override: Option<LayeredStack>,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let order = spec.order;
    check_bcs_active_simplex(mesh, &spec.bcs, &[])?;
    if spec
        .bcs
        .iter()
        .any(|b| matches!(b.kind, BcKind::Open { .. } | BcKind::FarField { .. } | BcKind::InfiniteElement(_)))
    {
        return Err(
            "unsupported: planar_bem models open half-spaces via its layered Green's function and does not support volumetric 'open', 'far_field', or 'infinite_element' conditions".into(),
        );
    }
    if spec.flux_bounds != "none" {
        return Err(
            "unsupported: planar_bem is a 2D boundary-element formulation and does not support 3D volumetric Prager-Synge 'flux_bounds'".into(),
        );
    }
    if has_thick_sheet_or_trench_geometry(mesh, spec) {
        return Err(
            "unsupported: planar_bem requires zero-thickness planar conductor sheets on a flat interface and does not support finite sheet thickness > 0 or substrate etch_depth > 0".into(),
        );
    }

    let (terminals, panels, detected_stack, z_sheet_opt) = if mesh.dim == 3 {
        let (t, p, s, z) = extract_3d_panels_and_stack(mesh, spec)?;
        (t, p, s, Some(z))
    } else {
        let (t, p, s) = extract_2d_panels_and_stack(mesh, spec)?;
        (t, p, s, None)
    };
    let stack = stack_override.unwrap_or(detected_stack);
    let (aniso_kernel, buried_aniso) = detect_aniso_interface_3d(mesh, spec, &stack, z_sheet_opt);
    let n_term = terminals.len();
    let n_panels = panels.len();

    let (c_coarse, _q_coarse, coarse_res, solver_tag) =
        assemble_and_solve_bem(&panels, n_term, &stack, aniso_kernel.as_ref())?;
    let mut diag = DfsDiag::new(solver_tag);
    if aniso_kernel.is_some() {
        diag.push_warning(
            "planar_bem_anisotropic_substrate",
            DiagnosticSeverity::Info,
            "planar_bem is using the exact Schur-cofactor anisotropic half-space Green's function at the conductor interface",
        );
    }
    if buried_aniso {
        diag.push_warning(
            "planar_bem_anisotropic_averaged",
            DiagnosticSeverity::Warning,
            "non-adjacent buried anisotropic layer reflections are approximated via equivalent isotropic permittivity det(A)^(1/4)",
        );
    }
    diag.max_algebraic_residual = coarse_res;
    let mut log = Vec::new();
    let fine_panels_opt = spec.richardson.then(|| subdivide_panels_1_to_4(&panels));
    let mut maxwell_matrix_f = if let Some(ref fine_panels) = fine_panels_opt {
        let n_fine = fine_panels.len();
        let (c_fine, _, fine_res, fine_tag) =
            assemble_and_solve_bem(fine_panels, n_term, &stack, aniso_kernel.as_ref())?;
        diag.solver_kind = fine_tag.into();
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(fine_res);
        let c_ext = extrapolate_spd_log_space(&c_coarse, &c_fine, 2.0)?;
        let mut max_delta = 0.0_f64;
        for i in 0..n_term {
            for j in 0..n_term {
                let scale = c_ext[i][j].abs().max(c_coarse[i][j].abs()).max(1e-30);
                max_delta = max_delta.max((c_ext[i][j] - c_coarse[i][j]).abs() / scale);
            }
        }
        diag.set_spatial_estimate(SpatialErrorEstimate {
            method: "richardson_1_to_4".into(),
            rel_bound: max_delta,
            is_epistemic_bound: false,
            observed_order: Some(1.0),
            refinement_ratio: Some(2.0),
            safety_factor: None,
            extrapolated_scalars_only: Some(true),
        });
        log.push(format!(
            "planar_bem (Richardson 1->4, w_1=2.0): {n_panels} -> {n_fine} sheet panels, eps_top={:.3}, eps_sub={:.3}, eps_bot={:.3}, t_sub={:.2e} m, grounded_backplane={}",
            stack.eps_top, stack.eps_sub, stack.eps_bot, stack.t_sub, stack.grounded_backplane
        ));
        c_ext
    } else {
        log.push(format!(
            "planar_bem: {n_panels} sheet panels served {n_term} terminal(s), eps_top={:.3}, eps_sub={:.3}, eps_bot={:.3}, t_sub={:.2e} m, grounded_backplane={}",
            stack.eps_top, stack.eps_sub, stack.eps_bot, stack.t_sub, stack.grounded_backplane
        ));
        c_coarse
    };

    let omega = if spec.freq > 0.0 && spec.freq.is_finite() { 2.0 * PI * spec.freq } else { 0.0 };
    let ([eim_top, eim_sub, eim_bot], max_td_eff, has_ohmic_sigma) = detect_stack_layer_loss(mesh, spec, &stack, omega);
    let has_loss = (eim_top.abs() + eim_sub.abs() + eim_bot.abs() > 0.0) && (omega > 0.0 || has_ohmic_sigma);
    let (conductance_matrix_s, q_dielectric_matrix) = if has_loss {
        let active_panels = fine_panels_opt.as_deref().unwrap_or(&panels);
        let (c_re_loss, c_im_loss) =
            assemble_and_solve_bem_complex_loss(active_panels, n_term, &stack, eim_top, eim_sub, eim_bot)?;
        let c_re_coarse = if max_td_eff > 1.0e-2 && omega > 0.0 && fine_panels_opt.is_some() {
            Some(assemble_and_solve_bem_complex_loss(&panels, n_term, &stack, eim_top, eim_sub, eim_bot)?.0)
        } else {
            None
        };
        apply_loss_matrices(
            omega,
            has_ohmic_sigma,
            max_td_eff,
            &mut maxwell_matrix_f,
            c_re_coarse,
            c_re_loss,
            c_im_loss,
        )?
    } else {
        (None, None)
    };

    let tls = build_tls_meta(mesh, spec);
    build_planar_bem_solve_result(
        spec,
        order,
        mesh.dim as u8,
        n_panels,
        terminals,
        maxwell_matrix_f,
        conductance_matrix_s,
        q_dielectric_matrix,
        tls,
        diag,
        log,
        t0,
    )
}

fn detect_aniso_interface_3d(
    mesh: &Discretisation,
    spec: &Problem,
    stack: &LayeredStack,
    z_sheet_opt: Option<f64>,
) -> (Option<AnisoInterfaceKernel>, bool) {
    if mesh.dim != 3 || spec.materials.aniso.is_empty() {
        return (None, false);
    }
    let Some(z_sheet) = z_sheet_opt else {
        return (None, false);
    };
    let mut min_above: BTreeMap<i32, f64> = BTreeMap::new();
    let mut min_below: BTreeMap<i32, f64> = BTreeMap::new();
    for ci in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[ci];
        let c = mesh.cell(ci);
        let zc = 0.25
            * (mesh.point(c[0] as usize)[2]
                + mesh.point(c[1] as usize)[2]
                + mesh.point(c[2] as usize)[2]
                + mesh.point(c[3] as usize)[2]);
        let dz = zc - z_sheet;
        if dz > 0.0 {
            min_above.entry(dom).and_modify(|d| *d = (*d).min(dz)).or_insert(dz);
        } else if dz < 0.0 {
            let adz = -dz;
            min_below.entry(dom).and_modify(|d| *d = (*d).min(adz)).or_insert(adz);
        }
    }
    let dom_above = min_above.iter().min_by(|a, b| a.1.total_cmp(b.1)).map(|(&d, _)| d);
    let dom_below = min_below.iter().min_by(|a, b| a.1.total_cmp(b.1)).map(|(&d, _)| d);
    let aniso_tensor_for = |dom: i32| -> Option<[[f64; 3]; 3]> {
        let a = spec.materials.aniso.get(&dom)?;
        let t = a.permittivity.as_ref()?;
        let m = material::tensor_global(t, a.euler_deg);
        tensor_is_anisotropic(m).then_some(m)
    };
    let t_above = dom_above.and_then(aniso_tensor_for);
    let t_below = dom_below.and_then(aniso_tensor_for);
    let mut buried_aniso = false;
    for &d in spec.materials.aniso.keys() {
        if Some(d) != dom_above && Some(d) != dom_below && aniso_tensor_for(d).is_some() {
            buried_aniso = true;
        }
    }
    if t_above.is_none() && t_below.is_none() {
        return (None, buried_aniso);
    }
    let m_top = t_above.unwrap_or_else(|| AnisoInterfaceKernel::iso_tensor(stack.eps_top));
    let m_bot = t_below.unwrap_or_else(|| AnisoInterfaceKernel::iso_tensor(stack.eps_sub));
    (Some(AnisoInterfaceKernel::from_tensors(m_top, m_bot)), buried_aniso)
}

fn detect_aniso_interface_core_stack(stack: &CoreLayeredStack) -> (Option<AnisoInterfaceKernel>, bool) {
    let h_tot = stack.total_height_m();
    let z_tol = 1.0e-9 * h_tot.max(1.0e-30);
    let below_idx = stack
        .layers
        .iter()
        .enumerate()
        .filter(|(_, l)| l.z1 <= stack.z_sheet + z_tol)
        .max_by(|(_, a), (_, b)| a.z1.total_cmp(&b.z1))
        .map(|(i, _)| i);
    let above_idx = stack
        .layers
        .iter()
        .enumerate()
        .filter(|(_, l)| l.z0 >= stack.z_sheet - z_tol)
        .min_by(|(_, a), (_, b)| a.z0.total_cmp(&b.z0))
        .map(|(i, _)| i);

    let active_tensor = |m_opt: Option<[[f64; 3]; 3]>| m_opt.filter(|&m| tensor_is_anisotropic(m));
    let (eps_below_iso, t_below) = if let Some(bi) = below_idx {
        (stack.layers[bi].eps_r, active_tensor(stack.layers[bi].eps_tensor))
    } else if !stack.bottom_pec {
        (stack.bot_eps_r, active_tensor(stack.bot_eps_tensor))
    } else {
        (1.0, None)
    };
    let (eps_above_iso, t_above) = if let Some(ai) = above_idx {
        (stack.layers[ai].eps_r, active_tensor(stack.layers[ai].eps_tensor))
    } else if !stack.top_pec {
        (stack.top_eps_r, active_tensor(stack.top_eps_tensor))
    } else {
        (1.0, None)
    };
    let mut buried_aniso = false;
    for (idx, l) in stack.layers.iter().enumerate() {
        if Some(idx) != below_idx && Some(idx) != above_idx && active_tensor(l.eps_tensor).is_some() {
            buried_aniso = true;
        }
    }
    if below_idx.is_some() && !stack.bottom_pec && active_tensor(stack.bot_eps_tensor).is_some() {
        buried_aniso = true;
    }
    if above_idx.is_some() && !stack.top_pec && active_tensor(stack.top_eps_tensor).is_some() {
        buried_aniso = true;
    }
    if t_below.is_none() && t_above.is_none() {
        return (None, buried_aniso);
    }
    let m_top = t_above.unwrap_or_else(|| AnisoInterfaceKernel::iso_tensor(eps_above_iso));
    let m_bot = t_below.unwrap_or_else(|| AnisoInterfaceKernel::iso_tensor(eps_below_iso));
    (Some(AnisoInterfaceKernel::from_tensors(m_top, m_bot)), buried_aniso)
}

#[allow(clippy::type_complexity)]
fn apply_loss_matrices(
    omega: f64,
    has_ohmic_sigma: bool,
    max_td_eff: f64,
    maxwell_matrix_f: &mut Matrix,
    c_re_coarse: Option<Matrix>,
    c_re_loss: Matrix,
    c_im_loss: Matrix,
) -> Result<(Option<Matrix>, Option<Vec<Vec<Option<f64>>>>), String> {
    let n_term = maxwell_matrix_f.len();
    if max_td_eff > 1.0e-2 && omega > 0.0 {
        if let Some(coarse_re) = c_re_coarse {
            *maxwell_matrix_f = extrapolate_spd_log_space(&coarse_re, &c_re_loss, 2.0)?;
        } else {
            *maxwell_matrix_f = c_re_loss;
        }
    }
    let mut g_mat = vec![vec![0.0; n_term]; n_term];
    // At DC (freq == 0), dielectric polarization loss vanishes (omega == 0); only Ohmic sigma > 0 gives DC G.
    let g_scale_omega = if omega > 0.0 {
        omega
    } else if has_ohmic_sigma {
        1.0
    } else {
        0.0
    };
    for i in 0..n_term {
        for j in 0..n_term {
            g_mat[i][j] = g_scale_omega * c_im_loss[i][j];
        }
    }
    let q_mat = if omega > 0.0 {
        let mut qm = vec![vec![None; n_term]; n_term];
        for i in 0..n_term {
            for j in 0..n_term {
                let ga = g_mat[i][j].abs();
                if ga > 1.0e-300 {
                    let qv = omega * maxwell_matrix_f[i][j].abs() / ga;
                    if qv.is_finite() {
                        qm[i][j] = Some(qv);
                    }
                }
            }
        }
        Some(qm)
    } else {
        None
    };
    Ok((Some(g_mat), q_mat))
}

#[allow(clippy::too_many_arguments)]
fn build_planar_bem_solve_result(
    spec: &Problem,
    order: usize,
    dim: u8,
    dofs: usize,
    terminals: Vec<(String, Vec<i32>)>,
    maxwell_matrix_f: Matrix,
    conductance_matrix_s: Option<Matrix>,
    q_dielectric_matrix: Option<Vec<Vec<Option<f64>>>>,
    tls: TlsMeta,
    diag: DfsDiag,
    log: Vec<String>,
    t0: Instant,
) -> Result<SolveResult, String> {
    let n_term = terminals.len();
    let mut mutual_matrix_f = vec![vec![0.0; n_term]; n_term];
    for i in 0..n_term {
        let mut sum_row = 0.0;
        for k in 0..n_term {
            sum_row += maxwell_matrix_f[i][k];
            if i != k {
                mutual_matrix_f[i][k] = -maxwell_matrix_f[i][k];
            }
        }
        mutual_matrix_f[i][i] = sum_row;
    }

    let ec_matrix_hz = invert_spd_ec_matrix(&maxwell_matrix_f)?;

    let mut solutions = Vec::with_capacity(n_term);
    let mut scalars = Vec::new();
    for j in 0..n_term {
        if j == 0 {
            let w = 0.5 * maxwell_matrix_f[0][0];
            scalars.push(("stored energy W_e (J; per metre in 2D)".to_string(), Scalar::Num(w)));
            if n_term == 1 {
                scalars.push((
                    "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)".into(),
                    Scalar::Num(maxwell_matrix_f[0][0]),
                ));
            }
        }
        solutions.push(Solution {
            label: format!("terminal {}", terminals[j].0),
            fields: Vec::new(),
            cell_fields: Vec::new(),
            value: Some(maxwell_matrix_f[j][j]),
            ..Default::default()
        });
    }

    for i in 0..n_term {
        for j in 0..n_term {
            let name_key = format!("C_{}_{} (F)", terminals[i].0, terminals[j].0);
            let idx_key = format!("C_{i}_{j} (F)");
            scalars.push((name_key.clone(), Scalar::Num(maxwell_matrix_f[i][j])));
            if idx_key != name_key {
                scalars.push((idx_key, Scalar::Num(maxwell_matrix_f[i][j])));
            }
        }
    }
    for i in 0..n_term {
        for j in 0..n_term {
            let name_key = format!("E_C_{}_{} (Hz)", terminals[i].0, terminals[j].0);
            let idx_key = format!("E_C_{i}_{j} (Hz)");
            scalars.push((name_key.clone(), Scalar::Num(ec_matrix_hz[i][j])));
            if idx_key != name_key {
                scalars.push((idx_key, Scalar::Num(ec_matrix_hz[i][j])));
            }
        }
    }

    let cap_data = CapacitanceMatrixData {
        terminals: terminals.into_iter().map(|(n, _)| n).collect(),
        maxwell_matrix_f,
        mutual_matrix_f,
        ec_matrix_hz,
        conductance_matrix_s,
        q_dielectric_matrix,
        ..Default::default()
    };
    scalars.push(cap_data.scalar());
    scalars.push(tls.scalar());
    let (diagnostics, error_budget) = diag.finish();

    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum PanelZone {
    Sheet,
    Slab(usize),
}

#[derive(Clone, Debug)]
struct PlaneFrame3d {
    origin: [f64; 3],
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    n_hat: [f64; 3],
    v2: [[f64; 2]; 3],
    area: f64,
}

impl PlaneFrame3d {
    fn from_verts(v: [[f64; 3]; 3]) -> Option<Self> {
        let e1 = [v[1][0] - v[0][0], v[1][1] - v[0][1], v[1][2] - v[0][2]];
        let e2 = [v[2][0] - v[0][0], v[2][1] - v[0][1], v[2][2] - v[0][2]];
        let l1 = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
        if l1 <= 1e-30 {
            return None;
        }
        let cross = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
        let cross_len = (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
        let area = 0.5 * cross_len;
        if area <= 1e-30 {
            return None;
        }
        let u_hat = [e1[0] / l1, e1[1] / l1, e1[2] / l1];
        let n_hat = [cross[0] / cross_len, cross[1] / cross_len, cross[2] / cross_len];
        let v_hat = [
            n_hat[1] * u_hat[2] - n_hat[2] * u_hat[1],
            n_hat[2] * u_hat[0] - n_hat[0] * u_hat[2],
            n_hat[0] * u_hat[1] - n_hat[1] * u_hat[0],
        ];
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let v2 = [[0.0, 0.0], [dot(e1, u_hat), dot(e1, v_hat)], [dot(e2, u_hat), dot(e2, v_hat)]];
        Some(Self { origin: v[0], u_hat, v_hat, n_hat, v2, area })
    }

    #[inline]
    fn eval_inv_r(&self, pt: [f64; 3]) -> f64 {
        let rel = [pt[0] - self.origin[0], pt[1] - self.origin[1], pt[2] - self.origin[2]];
        let u = rel[0] * self.u_hat[0] + rel[1] * self.u_hat[1] + rel[2] * self.u_hat[2];
        let v = rel[0] * self.v_hat[0] + rel[1] * self.v_hat[1] + rel[2] * self.v_hat[2];
        let d = rel[0] * self.n_hat[0] + rel[1] * self.n_hat[1] + rel[2] * self.n_hat[2];
        triangle_potentials_at([u, v], self.v2, d).0
    }
}

#[derive(Clone, Debug)]
struct Panel3d {
    v: [[f64; 3]; 3],
    frame: PlaneFrame3d,
    center: [f64; 3],
    radius: f64,
    terminal: Option<usize>,
    is_wall: bool,
    zone: PanelZone,
    q_pts_3: [[f64; 3]; 3],
    q_pts_4: [[f64; 3]; 4],
    q_pts_6: [[f64; 3]; 6],
    uz3: [usize; 3],
    uz6: [usize; 6],
}

impl BemPanel for Panel3d {
    #[inline]
    fn terminal(&self) -> Option<usize> {
        self.terminal
    }

    #[inline]
    fn bbox_2d(&self) -> ([f64; 2], [f64; 2]) {
        let [v0, v1, v2] = self.v;
        (
            [v0[0].min(v1[0]).min(v2[0]), v0[1].min(v1[1]).min(v2[1])],
            [v0[0].max(v1[0]).max(v2[0]), v0[1].max(v1[1]).max(v2[1])],
        )
    }
}

impl Panel3d {
    fn new(v: [[f64; 3]; 3], terminal: Option<usize>, is_wall: bool, zone: PanelZone) -> Option<Self> {
        let frame = PlaneFrame3d::from_verts(v)?;
        let center = [
            (v[0][0] + v[1][0] + v[2][0]) / 3.0,
            (v[0][1] + v[1][1] + v[2][1]) / 3.0,
            (v[0][2] + v[1][2] + v[2][2]) / 3.0,
        ];
        let radius = (0..3)
            .map(|i| {
                let dx = v[i][0] - center[0];
                let dy = v[i][1] - center[1];
                let dz = v[i][2] - center[2];
                (dx * dx + dy * dy + dz * dz).sqrt()
            })
            .fold(0.0_f64, f64::max);
        let interp = |l: &[f64; 3]| -> [f64; 3] {
            [
                l[0] * v[0][0] + l[1] * v[1][0] + l[2] * v[2][0],
                l[0] * v[0][1] + l[1] * v[1][1] + l[2] * v[2][1],
                l[0] * v[0][2] + l[1] * v[1][2] + l[2] * v[2][2],
            ]
        };
        let q_pts_3 = [interp(&QUAD3_BARY[0]), interp(&QUAD3_BARY[1]), interp(&QUAD3_BARY[2])];
        let q_pts_4 = [interp(&QUAD4_BARY[0]), interp(&QUAD4_BARY[1]), interp(&QUAD4_BARY[2]), interp(&QUAD4_BARY[3])];
        let q_pts_6 = [
            interp(&QUAD6_BARY[0]),
            interp(&QUAD6_BARY[1]),
            interp(&QUAD6_BARY[2]),
            interp(&QUAD6_BARY[3]),
            interp(&QUAD6_BARY[4]),
            interp(&QUAD6_BARY[5]),
        ];
        Some(Self {
            v,
            frame,
            center,
            radius,
            terminal,
            is_wall,
            zone,
            q_pts_3,
            q_pts_4,
            q_pts_6,
            uz3: [0; 3],
            uz6: [0; 6],
        })
    }
}

#[inline]
fn dist_3d(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[inline]
fn c64_to_arr(z: C64) -> [f64; 2] {
    [z.re, z.im]
}

#[derive(Clone, Debug)]
struct PhysicalSlab {
    z0: f64,
    z1: f64,
    eps_r: f64,
    eps_c: C64,
    /// `(z_plane, weight_real = gamma/eps_r, weight_complex = gamma/eps_c)` across lower boundary `z0`.
    bounce_dn: Option<(f64, f64, C64)>,
    /// `(z_plane, weight_real = gamma/eps_r, weight_complex = gamma/eps_c)` across upper boundary `z1`.
    bounce_up: Option<(f64, f64, C64)>,
}

impl PhysicalSlab {
    fn build(stack: &CoreLayeredStack) -> Vec<Self> {
        let (z_min, z_max) = stack.z_bounds();
        let h_tot = (z_max - z_min).max(1.0e-30);
        let z_tol = 1.0e-12 * h_tot;
        let mut raw: Vec<(f64, f64, f64, f64)> = Vec::new();
        for l in &stack.layers {
            if l.thickness_m() <= z_tol {
                continue;
            }
            if let Some(last) = raw.last_mut() {
                if (last.2 - l.eps_r).abs() <= 1.0e-12 * last.2.max(1.0)
                    && (last.3 - l.tan_delta).abs() <= 1.0e-14
                    && (l.z0 - last.1).abs() <= 1.0e-11 * h_tot
                {
                    last.1 = l.z1;
                    continue;
                }
            }
            raw.push((l.z0, l.z1, l.eps_r, l.tan_delta));
        }
        if raw.is_empty() {
            raw.push((z_min, z_max, stack.bot_eps_r, stack.bot_tan_delta));
        }
        let m = raw.len();
        let mut out = Vec::with_capacity(m);
        for (idx, &(z0, z1, eps_r, tan_delta)) in raw.iter().enumerate() {
            let eps_c = C64::new(eps_r, -eps_r * tan_delta);
            let (is_pec_dn, eps_dn_c) = if idx > 0 {
                (false, C64::new(raw[idx - 1].2, -raw[idx - 1].2 * raw[idx - 1].3))
            } else {
                (stack.bottom_pec, C64::new(stack.bot_eps_r, -stack.bot_eps_r * stack.bot_tan_delta))
            };
            let (is_pec_up, eps_up_c) = if idx + 1 < m {
                (false, C64::new(raw[idx + 1].2, -raw[idx + 1].2 * raw[idx + 1].3))
            } else {
                (stack.top_pec, C64::new(stack.top_eps_r, -stack.top_eps_r * stack.top_tan_delta))
            };
            let make_bounce = |z_plane: f64, is_pec: bool, eps_adj_c: C64| -> Option<(f64, f64, C64)> {
                let g_c = if is_pec { C64::new(-1.0, 0.0) } else { (eps_c - eps_adj_c) / (eps_c + eps_adj_c) };
                if g_c.modulus() > 1.0e-14 {
                    Some((z_plane, g_c.re / eps_r, g_c / eps_c))
                } else {
                    None
                }
            };
            out.push(PhysicalSlab {
                z0,
                z1,
                eps_r,
                eps_c,
                bounce_dn: make_bounce(z0, is_pec_dn, eps_dn_c),
                bounce_up: make_bounce(z1, is_pec_up, eps_up_c),
            });
        }
        out
    }

    #[inline]
    fn z_mid(&self) -> f64 {
        0.5 * (self.z0 + self.z1)
    }

    #[inline]
    fn slab_for_z(slabs: &[Self], z: f64) -> usize {
        for (idx, s) in slabs.iter().enumerate() {
            if z >= s.z0 && z <= s.z1 {
                return idx;
            }
        }
        slabs
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| (z - a.z_mid()).abs().total_cmp(&(z - b.z_mid()).abs()))
            .map_or(0, |(idx, _)| idx)
    }
}

#[derive(Clone, Debug)]
struct RadialCurve {
    g0_re: f64,
    coeffs_re: Vec<f64>,
    g0_im: f64,
    coeffs_im: Vec<f64>,
}

#[inline]
fn cheb_coeffs_from_cos_samples(vals: &[f64]) -> Vec<f64> {
    let deg = vals.len() - 1;
    let inv_d = 1.0 / (deg as f64);
    let mut coeffs = vec![0.0_f64; deg + 1];
    for (k, c_k) in coeffs.iter_mut().enumerate() {
        let mut s = 0.0;
        for (j, &v_j) in vals.iter().enumerate() {
            let w = if j == 0 || j == deg { 0.5 } else { 1.0 };
            s += w * v_j * (PI * (k as f64) * (j as f64) * inv_d).cos();
        }
        let scale = if k == 0 || k == deg { inv_d } else { 2.0 * inv_d };
        *c_k = scale * s;
    }
    coeffs
}

#[inline]
fn eval_clenshaw_slice(c: &[f64], xi: f64) -> f64 {
    let mut b1 = 0.0_f64;
    let mut b2 = 0.0_f64;
    for k in (1..c.len()).rev() {
        let b0 = 2.0 * xi * b1 - b2 + c[k];
        b2 = b1;
        b1 = b0;
    }
    c[0] + xi * b1 - b2
}

#[inline]
fn lobatto_bary_weights(z: f64, z0: f64, z1: f64, nz: usize, out: &mut [f64]) {
    let span = (z1 - z0).max(1.0e-30);
    let delta = 1.0e-5 * span;
    let za = z0 + delta;
    let zb = z1 - delta;
    let xi = if zb > za { (2.0 * (z - za) / (zb - za) - 1.0).clamp(-1.0, 1.0) } else { 0.0 };
    let nm1 = (nz - 1) as f64;
    for (m, w) in out[..nz].iter_mut().enumerate() {
        let xm = -(PI * (m as f64) / nm1).cos();
        let diff = xi - xm;
        if diff.abs() < 1.0e-13 {
            out[..nz].fill(0.0);
            out[m] = 1.0;
            return;
        }
        let mut lam = if m % 2 == 0 { 1.0 } else { -1.0 };
        if m == 0 || m + 1 == nz {
            lam *= 0.5;
        }
        *w = lam / diff;
    }
    let sum: f64 = out[..nz].iter().sum();
    if sum != 0.0 {
        let inv = 1.0 / sum;
        for w in out[..nz].iter_mut() {
            *w *= inv;
        }
    }
}

struct OffPlaneGreenCache {
    stack: CoreLayeredStack,
    slabs: Vec<PhysicalSlab>,
    nz: usize,
    rho_min: f64,
    rho_max: f64,
    u_min: f64,
    inv_du: f64,
    h_ref: f64,
    n_r_panels: usize,
    deg_r: usize,
    /// Total node count = `1 + slabs.len() * nz`; index 0 is `z_sheet`.
    n_z_nodes: usize,
    /// Upper-triangle curves indexed by `node_pair_idx(a, b)` for `0 <= a <= b < n_z_nodes`.
    node_curves: Vec<RadialCurve>,
    /// Precomputed `c_inf` (real and complex) indexed by `(zone_idx_a, zone_idx_b)` where 0 = Sheet, `1 + s` = Slab(s).
    zone_c_inf: Vec<(f64, C64)>,
    n_zones: usize,
    /// Quantized unique wall z points -> `(slab_idx, z_val)`.
    uz_meta: Vec<(PanelZone, f64)>,
    /// Optional baked curves for unique `(uz_a <= uz_b)` when `uz_meta.len() <= 96`.
    baked_curves: Option<Vec<RadialCurve>>,
    lossy: bool,
}

impl OffPlaneGreenCache {
    #[inline]
    fn tri_idx(n: usize, a: usize, b: usize) -> usize {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        lo * n - (lo * (lo.saturating_sub(1))) / 2 + (hi - lo)
    }

    #[inline]
    fn zone_id(zone: PanelZone) -> usize {
        match zone {
            PanelZone::Sheet => 0,
            PanelZone::Slab(s) => 1 + s,
        }
    }

    #[inline]
    fn c_inf(&self, za: PanelZone, zb: PanelZone) -> (f64, C64) {
        self.zone_c_inf[Self::zone_id(za) * self.n_zones + Self::zone_id(zb)]
    }

    fn build(stack: &CoreLayeredStack, slabs: &[PhysicalSlab], panels: &mut [Panel3d], lossy: bool) -> Self {
        let (mut min_xy, mut max_xy) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in panels.iter() {
            for v in &p.v {
                min_xy[0] = min_xy[0].min(v[0]);
                min_xy[1] = min_xy[1].min(v[1]);
                max_xy[0] = max_xy[0].max(v[0]);
                max_xy[1] = max_xy[1].max(v[1]);
            }
        }
        let xy_diag = (max_xy[0] - min_xy[0]).hypot(max_xy[1] - min_xy[1]).max(1.0e-30);
        let h_tot = stack.total_height_m().max(1.0e-30);
        let h_min = slabs.iter().map(|s| (s.z1 - s.z0).abs()).filter(|&h| h > 1e-14 * h_tot).fold(h_tot, f64::min);
        let h_ref = h_min.max(1.0e-6 * h_tot);
        let rho_min = 1.0e-4 * h_min;
        let rho_max = (2.0 * xy_diag).max(4.0 * h_tot).max(rho_min * 100.0);
        let u_min = rho_min.ln();
        let u_max = rho_max.ln();
        let decades = (u_max - u_min) / std::f64::consts::LN_10;
        let n_r_panels = ((decades * 2.0).ceil() as usize).clamp(4, 12);
        let deg_r = 6usize;
        let n_r_nodes = deg_r + 1;
        let du = (u_max - u_min) / (n_r_panels as f64);
        let inv_du = 1.0 / du;

        let nz = if slabs.len() <= 2 {
            7
        } else if slabs.len() <= 8 {
            5
        } else {
            3
        };
        let mut node_z = Vec::with_capacity(1 + slabs.len() * nz);
        let mut node_slab: Vec<Option<usize>> = Vec::with_capacity(1 + slabs.len() * nz);
        node_z.push(stack.z_sheet);
        node_slab.push(None);
        for (s_idx, s) in slabs.iter().enumerate() {
            let span = (s.z1 - s.z0).max(1.0e-30);
            let delta = 1.0e-5 * span;
            let za = s.z0 + delta;
            let zb = s.z1 - delta;
            for m in 0..nz {
                let xi = -(PI * (m as f64) / ((nz - 1) as f64)).cos();
                let z_m = 0.5 * (za + zb) + 0.5 * (zb - za) * xi;
                node_z.push(z_m);
                node_slab.push(Some(s_idx));
            }
        }
        let n_z_nodes = node_z.len();
        let n_zones = 1 + slabs.len();
        let mut zone_c_inf = vec![(0.0_f64, C64::new(0.0, 0.0)); n_zones * n_zones];
        let rep_z = |zid: usize| -> f64 {
            if zid == 0 {
                stack.z_sheet
            } else {
                slabs[zid - 1].z_mid()
            }
        };
        for a in 0..n_zones {
            for b in a..n_zones {
                let (cr, cc) = if a > 0 && a == b {
                    (1.0 / slabs[a - 1].eps_r, C64::ONE / slabs[a - 1].eps_c)
                } else {
                    let za = rep_z(a);
                    let zb = rep_z(b);
                    let cr = stack.eval_static_green_split(1.0, za, zb).c_inf;
                    let cc = if lossy {
                        stack.eval_static_green_split_complex(1.0, za, zb).c_inf
                    } else {
                        C64::new(cr, 0.0)
                    };
                    (cr, cc)
                };
                zone_c_inf[a * n_zones + b] = (cr, cc);
                zone_c_inf[b * n_zones + a] = (cr, cc);
            }
        }

        let cos_nodes: Vec<f64> = (0..n_r_nodes).map(|j| (PI * (j as f64) / (deg_r as f64)).cos()).collect();
        let n_node_pairs = (n_z_nodes * (n_z_nodes + 1)) / 2;
        let mut pair_list = Vec::with_capacity(n_node_pairs);
        for a in 0..n_z_nodes {
            for b in a..n_z_nodes {
                pair_list.push((a, b));
            }
        }

        let eval_smooth_at_z = |za: f64, zb: f64, same_slab: Option<usize>, rho: f64| -> (f64, f64) {
            let (mut g_re, mut g_im) = if lossy {
                let p = stack.eval_static_green_split_complex(rho, za, zb);
                (p.g_reg.re, p.g_reg.im)
            } else {
                (stack.eval_static_green_split(rho, za, zb).g_reg, 0.0)
            };
            if let Some(sa) = same_slab {
                let slab = &slabs[sa];
                let inv4pe = 1.0 / (4.0 * PI * EPS0);
                if let Some((z_p, w_r, w_c)) = slab.bounce_dn {
                    let d = (za - z_p).abs() + (zb - z_p).abs();
                    let r = rho.hypot(d).max(1.0e-30);
                    g_re -= (w_r * inv4pe) / r;
                    if lossy {
                        g_im -= (w_c.im * inv4pe) / r;
                    }
                }
                if let Some((z_p, w_r, w_c)) = slab.bounce_up {
                    let d = (za - z_p).abs() + (zb - z_p).abs();
                    let r = rho.hypot(d).max(1.0e-30);
                    g_re -= (w_r * inv4pe) / r;
                    if lossy {
                        g_im -= (w_c.im * inv4pe) / r;
                    }
                }
            }
            (g_re, g_im)
        };

        let sample_radial_curve = |za: f64, zb: f64, same_slab: Option<usize>| -> RadialCurve {
            let (g0_re, g0_im) = eval_smooth_at_z(za, zb, same_slab, 0.0);
            let mut coeffs_re = Vec::with_capacity(n_r_panels * n_r_nodes);
            let mut coeffs_im = if lossy { Vec::with_capacity(n_r_panels * n_r_nodes) } else { Vec::new() };
            let mut s_re = vec![0.0; n_r_nodes];
            let mut s_im = vec![0.0; n_r_nodes];
            for rp in 0..n_r_panels {
                let ua = u_min + (rp as f64) * du;
                let ub = ua + du;
                let u_mid = 0.5 * (ua + ub);
                let u_half = 0.5 * (ub - ua);
                for j in 0..n_r_nodes {
                    let rho = (u_mid + u_half * cos_nodes[j]).exp();
                    let scale = 1.0 + rho / h_ref;
                    let (vr, vi) = eval_smooth_at_z(za, zb, same_slab, rho);
                    s_re[j] = vr * scale;
                    if lossy {
                        s_im[j] = vi * scale;
                    }
                }
                coeffs_re.extend_from_slice(&cheb_coeffs_from_cos_samples(&s_re));
                if lossy {
                    coeffs_im.extend_from_slice(&cheb_coeffs_from_cos_samples(&s_im));
                }
            }
            RadialCurve { g0_re, coeffs_re, g0_im, coeffs_im }
        };

        let par = n_node_pairs >= 8 && femcore::par::threads() > 1;
        let node_curves: Vec<RadialCurve> = femcore::linalg::par::chunk_map(n_node_pairs, par, |pidx| {
            let (a, b) = pair_list[pidx];
            if a == 0 && b == 0 {
                return RadialCurve {
                    g0_re: 0.0,
                    coeffs_re: vec![0.0; n_r_panels * n_r_nodes],
                    g0_im: 0.0,
                    coeffs_im: if lossy { vec![0.0; n_r_panels * n_r_nodes] } else { Vec::new() },
                };
            }
            let same_slab = match (node_slab[a], node_slab[b]) {
                (Some(sa), Some(sb)) if sa == sb => Some(sa),
                _ => None,
            };
            sample_radial_curve(node_z[a], node_z[b], same_slab)
        });

        // Quantize unique z values on panels so quadrature points get O(1) pre-baked radial curves.
        let z_q_scale = h_tot.max(1.0e-30) * 1.0e-9;
        let mut z_map: BTreeMap<(usize, i64), (usize, f64)> = BTreeMap::new();
        let mut uz_meta: Vec<(PanelZone, f64)> = vec![(PanelZone::Sheet, stack.z_sheet)];
        for p in panels.iter_mut() {
            if !p.is_wall {
                p.uz3 = [0; 3];
                p.uz6 = [0; 6];
                continue;
            }
            let s_idx = match p.zone {
                PanelZone::Slab(s) => s,
                PanelZone::Sheet => PhysicalSlab::slab_for_z(slabs, p.center[2]),
            };
            let mut reg_z = |z_val: f64| -> usize {
                let key = (s_idx, (z_val / z_q_scale).round() as i64);
                if let Some(&(idx, _)) = z_map.get(&key) {
                    idx
                } else {
                    let idx = uz_meta.len();
                    z_map.insert(key, (idx, z_val));
                    uz_meta.push((PanelZone::Slab(s_idx), z_val));
                    idx
                }
            };
            for q in 0..3 {
                p.uz3[q] = reg_z(p.q_pts_3[q][2]);
            }
            for q in 0..6 {
                p.uz6[q] = reg_z(p.q_pts_6[q][2]);
            }
        }

        let n_uz = uz_meta.len();
        let baked_curves = if n_uz <= 128 {
            let n_uz_pairs = (n_uz * (n_uz + 1)) / 2;
            let mut uz_pairs = Vec::with_capacity(n_uz_pairs);
            for a in 0..n_uz {
                for b in a..n_uz {
                    uz_pairs.push((a, b));
                }
            }
            let mut uz_w = vec![[0.0_f64; 7]; n_uz];
            for (i, &(zone, zv)) in uz_meta.iter().enumerate() {
                if let PanelZone::Slab(s) = zone {
                    lobatto_bary_weights(zv, slabs[s].z0, slabs[s].z1, nz, &mut uz_w[i]);
                } else {
                    uz_w[i][0] = 1.0;
                }
            }
            let c_len = n_r_panels * n_r_nodes;
            let par_b = n_uz_pairs >= 64 && femcore::par::threads() > 1;
            let curves = femcore::linalg::par::chunk_map(n_uz_pairs, par_b, |idx| {
                let (ua, ub) = uz_pairs[idx];
                if ua == 0 && ub == 0 {
                    return RadialCurve {
                        g0_re: 0.0,
                        coeffs_re: vec![0.0; c_len],
                        g0_im: 0.0,
                        coeffs_im: if lossy { vec![0.0; c_len] } else { Vec::new() },
                    };
                }
                // Evaluate Sheet <-> Wall curves directly at the exact unique wall z (0% z-interpolation error).
                if ua == 0 {
                    return sample_radial_curve(stack.z_sheet, uz_meta[ub].1, None);
                }
                let (na_start, na_cnt) = match uz_meta[ua].0 {
                    PanelZone::Sheet => (0usize, 1usize),
                    PanelZone::Slab(s) => (1 + s * nz, nz),
                };
                let (nb_start, nb_cnt) = match uz_meta[ub].0 {
                    PanelZone::Sheet => (0usize, 1usize),
                    PanelZone::Slab(s) => (1 + s * nz, nz),
                };
                let mut g0_re = 0.0_f64;
                let mut g0_im = 0.0_f64;
                let mut coeffs_re = vec![0.0_f64; c_len];
                let mut coeffs_im = if lossy { vec![0.0_f64; c_len] } else { Vec::new() };
                for ma in 0..na_cnt {
                    let wa = uz_w[ua][ma];
                    if wa == 0.0 {
                        continue;
                    }
                    for mb in 0..nb_cnt {
                        let wb = uz_w[ub][mb];
                        if wb == 0.0 {
                            continue;
                        }
                        let w = wa * wb;
                        let nc = &node_curves[Self::tri_idx(n_z_nodes, na_start + ma, nb_start + mb)];
                        g0_re += w * nc.g0_re;
                        for k in 0..c_len {
                            coeffs_re[k] += w * nc.coeffs_re[k];
                        }
                        if lossy {
                            g0_im += w * nc.g0_im;
                            for k in 0..c_len {
                                coeffs_im[k] += w * nc.coeffs_im[k];
                            }
                        }
                    }
                }
                RadialCurve { g0_re, coeffs_re, g0_im, coeffs_im }
            });
            Some(curves)
        } else {
            None
        };

        Self {
            stack: stack.clone(),
            slabs: slabs.to_vec(),
            nz,
            rho_min,
            rho_max,
            u_min,
            inv_du,
            h_ref,
            n_r_panels,
            deg_r,
            n_z_nodes,
            node_curves,
            zone_c_inf,
            n_zones,
            uz_meta,
            baked_curves,
            lossy,
        }
    }

    #[inline]
    fn eval_curve_at(&self, curve: &RadialCurve, rho: f64, im: bool) -> f64 {
        let g0 = if im { curve.g0_im } else { curve.g0_re };
        let coeffs = if im { &curve.coeffs_im } else { &curve.coeffs_re };
        let n_r_nodes = self.deg_r + 1;
        if rho == 0.0 {
            return g0;
        }
        if rho < self.rho_min {
            let g_edge = eval_clenshaw_slice(&coeffs[..n_r_nodes], -1.0) / (1.0 + self.rho_min / self.h_ref);
            let t2 = (rho / self.rho_min).powi(2);
            return g0 + (g_edge - g0) * t2;
        }
        let u = rho.ln();
        let pos = ((u - self.u_min) * self.inv_du).clamp(0.0, (self.n_r_panels as f64) - 1.0e-12);
        let rp = (pos.floor() as usize).min(self.n_r_panels - 1);
        let xi = (2.0 * (pos - rp as f64) - 1.0).clamp(-1.0, 1.0);
        let off = rp * n_r_nodes;
        eval_clenshaw_slice(&coeffs[off..off + n_r_nodes], xi) / (1.0 + rho / self.h_ref)
    }

    fn eval_smooth(&self, uz_a: usize, uz_b: usize, z_a: f64, z_b: f64, rho: f64) -> (f64, f64) {
        let rho = rho.abs();
        if rho > self.rho_max {
            let (mut re, mut im) = (
                self.stack.eval_static_green_split(rho, z_a, z_b).g_reg,
                if self.lossy { self.stack.eval_static_green_split_complex(rho, z_a, z_b).g_reg.im } else { 0.0 },
            );
            let sa = self.uz_meta.get(uz_a).map(|x| x.0);
            let sb = self.uz_meta.get(uz_b).map(|x| x.0);
            if let (Some(PanelZone::Slab(a)), Some(PanelZone::Slab(b))) = (sa, sb) {
                if a == b {
                    let slab = &self.slabs[a];
                    let inv4pe = 1.0 / (4.0 * PI * EPS0);
                    for (z_p, w_r, w_c) in [slab.bounce_dn, slab.bounce_up].into_iter().flatten() {
                        let r = rho.hypot((z_a - z_p).abs() + (z_b - z_p).abs()).max(1e-30);
                        re -= (w_r * inv4pe) / r;
                        if self.lossy {
                            im -= (w_c.im * inv4pe) / r;
                        }
                    }
                }
            }
            return (re, im);
        }

        if let Some(ref baked) = self.baked_curves {
            let curve = &baked[Self::tri_idx(self.uz_meta.len(), uz_a, uz_b)];
            let re = self.eval_curve_at(curve, rho, false);
            let im = if self.lossy { self.eval_curve_at(curve, rho, true) } else { 0.0 };
            return (re, im);
        }

        // On-the-fly fallback when unique wall z count exceeds 128
        let za_zone =
            if uz_a == 0 { PanelZone::Sheet } else { PanelZone::Slab(PhysicalSlab::slab_for_z(&self.slabs, z_a)) };
        let zb_zone =
            if uz_b == 0 { PanelZone::Sheet } else { PanelZone::Slab(PhysicalSlab::slab_for_z(&self.slabs, z_b)) };
        let mut wa = [0.0_f64; 7];
        let mut wb = [0.0_f64; 7];
        let (na_s, na_c) = match za_zone {
            PanelZone::Sheet => {
                wa[0] = 1.0;
                (0, 1)
            }
            PanelZone::Slab(s) => {
                lobatto_bary_weights(z_a, self.slabs[s].z0, self.slabs[s].z1, self.nz, &mut wa);
                (1 + s * self.nz, self.nz)
            }
        };
        let (nb_s, nb_c) = match zb_zone {
            PanelZone::Sheet => {
                wb[0] = 1.0;
                (0, 1)
            }
            PanelZone::Slab(s) => {
                lobatto_bary_weights(z_b, self.slabs[s].z0, self.slabs[s].z1, self.nz, &mut wb);
                (1 + s * self.nz, self.nz)
            }
        };
        let mut re = 0.0_f64;
        let mut im = 0.0_f64;
        for ma in 0..na_c {
            if wa[ma] == 0.0 {
                continue;
            }
            for mb in 0..nb_c {
                if wb[mb] == 0.0 {
                    continue;
                }
                let w = wa[ma] * wb[mb];
                let curve = &self.node_curves[Self::tri_idx(self.n_z_nodes, na_s + ma, nb_s + mb)];
                re += w * self.eval_curve_at(curve, rho, false);
                if self.lossy {
                    im += w * self.eval_curve_at(curve, rho, true);
                }
            }
        }
        (re, im)
    }
}

const GL4_T: [f64; 4] =
    [0.069_431_844_202_973_71, 0.330_009_478_207_571_87, 0.669_990_521_792_428_1, 0.930_568_155_797_026_3];
const GL4_W: [f64; 4] =
    [0.173_927_422_568_726_93, 0.326_072_577_431_273_1, 0.326_072_577_431_273_1, 0.173_927_422_568_726_93];
const GL3_T: [f64; 3] = [0.112_701_665_379_258_31, 0.5, 0.887_298_334_620_741_7];
const GL3_W: [f64; 3] = [5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0];

fn sheet_duffy_reg<F: Fn(f64) -> [f64; 2]>(p: [f64; 2], v: [[f64; 2]; 3], area: f64, eval_reg: F) -> [f64; 2] {
    let mut sum = [0.0_f64; 2];
    for e in 0..3 {
        let va = v[e];
        let vb = v[(e + 1) % 3];
        let a_sub = 0.5 * ((va[0] - p[0]) * (vb[1] - p[1]) - (va[1] - p[1]) * (vb[0] - p[0]));
        if a_sub.abs() <= 1e-36 {
            continue;
        }
        let frac = a_sub / area;
        for ti in 0..4 {
            let t = GL4_T[ti];
            let r = t * t;
            let wt = GL4_W[ti] * 4.0 * t * r * frac;
            for ui in 0..3 {
                let u = GL3_T[ui];
                let qx = (1.0 - r) * p[0] + r * ((1.0 - u) * va[0] + u * vb[0]);
                let qy = (1.0 - r) * p[1] + r * ((1.0 - u) * va[1] + u * vb[1]);
                let rho = (qx - p[0]).hypot(qy - p[1]);
                let val = eval_reg(rho);
                let w = wt * GL3_W[ui];
                sum[0] += w * val[0];
                sum[1] += w * val[1];
            }
        }
    }
    sum
}

#[allow(clippy::too_many_arguments)]
fn panel3d_pair_elastance_real(
    pi: &Panel3d,
    pj: &Panel3d,
    same_idx: bool,
    table: &StaticGreenTable,
    h_min_layer: f64,
    cache: Option<&OffPlaneGreenCache>,
    aniso: Option<&AnisoInterfaceKernel>,
) -> f64 {
    panel3d_pair_elastance_impl(pi, pj, same_idx, table, h_min_layer, cache, aniso, false)[0]
}

fn panel3d_pair_elastance_complex(
    pi: &Panel3d,
    pj: &Panel3d,
    same_idx: bool,
    table: &StaticGreenTable,
    h_min_layer: f64,
    cache: Option<&OffPlaneGreenCache>,
) -> [f64; 2] {
    panel3d_pair_elastance_impl(pi, pj, same_idx, table, h_min_layer, cache, None, true)
}

#[allow(clippy::too_many_arguments)]
fn panel3d_pair_elastance_impl(
    pi: &Panel3d,
    pj: &Panel3d,
    same_idx: bool,
    table: &StaticGreenTable,
    h_min_layer: f64,
    cache: Option<&OffPlaneGreenCache>,
    aniso: Option<&AnisoInterfaceKernel>,
    want_complex: bool,
) -> [f64; 2] {
    let inv4pe = 1.0 / (4.0 * PI * EPS0);
    let dist = dist_3d(pi.center, pj.center);
    let h_pair = pi.radius + pj.radius;
    let near = same_idx || dist < 4.0 * h_pair;

    // Sheet-Sheet fast path via StaticGreenTable (with exact anisotropic half-space singularity when active)
    if !pi.is_wall && !pj.is_wall {
        let aniso_real = if want_complex { None } else { aniso };
        let c_inf = if want_complex { c64_to_arr(table.c_inf_sheet_complex()) } else { [table.c_inf_sheet(), 0.0] };
        if !near {
            let mut sum = [0.0_f64; 2];
            for qa in 0..4 {
                let pa = pi.q_pts_4[qa];
                let wa = QUAD4_W[qa];
                for qb in 0..4 {
                    let pb = pj.q_pts_4[qb];
                    let rho = (pa[0] - pb[0]).hypot(pa[1] - pb[1]).max(1.0e-30);
                    let g = if want_complex {
                        c64_to_arr(table.eval_sheet_complex(rho))
                    } else if let Some(ak) = aniso_real {
                        [ak.eval_hs(pa[0] - pb[0], pa[1] - pb[1]) + table.eval_sheet_reg(rho), 0.0]
                    } else {
                        [table.eval_sheet(rho), 0.0]
                    };
                    let w = wa * QUAD4_W[qb];
                    sum[0] += w * g[0];
                    sum[1] += w * g[1];
                }
            }
            return sum;
        }

        let sing_pref = if let Some(ak) = aniso_real {
            let eval_dir_aniso = |outer: &Panel3d, inner: &Panel3d| -> f64 {
                let iv2 =
                    [[inner.v[0][0], inner.v[0][1]], [inner.v[1][0], inner.v[1][1]], [inner.v[2][0], inner.v[2][1]]];
                let mut s0 = 0.0;
                for q in 0..6 {
                    let po = [outer.q_pts_6[q][0], outer.q_pts_6[q][1]];
                    s0 += QUAD6_W[q] * ak.eval_tri_integral(po, iv2, inner.frame.area);
                }
                s0
            };
            let an_val =
                if same_idx { eval_dir_aniso(pi, pj) } else { 0.5 * (eval_dir_aniso(pi, pj) + eval_dir_aniso(pj, pi)) };
            [an_val, 0.0]
        } else {
            let eval_dir_sing = |outer: &Panel3d, inner: &Panel3d| -> f64 {
                let mut s0 = 0.0;
                for q in 0..6 {
                    s0 += QUAD6_W[q] * inner.frame.eval_inv_r(outer.q_pts_6[q]);
                }
                s0 / inner.frame.area
            };
            let sing_int =
                if same_idx { eval_dir_sing(pi, pj) } else { 0.5 * (eval_dir_sing(pi, pj) + eval_dir_sing(pj, pi)) };
            [c_inf[0] * inv4pe * sing_int, c_inf[1] * inv4pe * sing_int]
        };

        let thin_layer = h_min_layer < 0.2 * h_pair;
        let reg_val = if thin_layer {
            let pj_v2 = [[pj.v[0][0], pj.v[0][1]], [pj.v[1][0], pj.v[1][1]], [pj.v[2][0], pj.v[2][1]]];
            let eval_dir_reg = |outer: &Panel3d, inner_v2: [[f64; 2]; 3], inner_area: f64| -> [f64; 2] {
                let mut acc = [0.0; 2];
                for q in 0..6 {
                    let po = [outer.q_pts_6[q][0], outer.q_pts_6[q][1]];
                    let res = sheet_duffy_reg(po, inner_v2, inner_area, |rho| {
                        if want_complex {
                            c64_to_arr(table.eval_sheet_reg_complex(rho))
                        } else {
                            [table.eval_sheet_reg(rho), 0.0]
                        }
                    });
                    acc[0] += QUAD6_W[q] * res[0];
                    acc[1] += QUAD6_W[q] * res[1];
                }
                acc
            };
            if same_idx {
                eval_dir_reg(pi, pj_v2, pj.frame.area)
            } else {
                let pi_v2 = [[pi.v[0][0], pi.v[0][1]], [pi.v[1][0], pi.v[1][1]], [pi.v[2][0], pi.v[2][1]]];
                let a = eval_dir_reg(pi, pj_v2, pj.frame.area);
                let b = eval_dir_reg(pj, pi_v2, pi.frame.area);
                [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
            }
        } else {
            let mut acc = [0.0; 2];
            for qa in 0..6 {
                let pa = pi.q_pts_6[qa];
                let wa = QUAD6_W[qa];
                for qb in 0..6 {
                    let pb = pj.q_pts_6[qb];
                    let rho = (pa[0] - pb[0]).hypot(pa[1] - pb[1]);
                    let g_r = if want_complex {
                        c64_to_arr(table.eval_sheet_reg_complex(rho))
                    } else {
                        [table.eval_sheet_reg(rho), 0.0]
                    };
                    let w = wa * QUAD6_W[qb];
                    acc[0] += w * g_r[0];
                    acc[1] += w * g_r[1];
                }
            }
            acc
        };
        return [sing_pref[0] + reg_val[0], sing_pref[1] + reg_val[1]];
    }

    // Wall-involved pair (Sheet-Wall or Wall-Wall)
    let cache = cache.expect("wall panel elastance requires OffPlaneGreenCache");
    let (cr, cc) = cache.c_inf(pi.zone, pj.zone);
    let c_inf = if want_complex { [cc.re, cc.im] } else { [cr, 0.0] };

    let eval_dir_3d = |outer: &Panel3d, inner_frame: &PlaneFrame3d| -> f64 {
        let mut s0 = 0.0;
        for q in 0..6 {
            s0 += QUAD6_W[q] * inner_frame.eval_inv_r(outer.q_pts_6[q]);
        }
        s0 / inner_frame.area
    };

    let mut total = [0.0_f64; 2];
    if near {
        let inv_r = if same_idx {
            eval_dir_3d(pi, &pj.frame)
        } else {
            0.5 * (eval_dir_3d(pi, &pj.frame) + eval_dir_3d(pj, &pi.frame))
        };
        total[0] += c_inf[0] * inv4pe * inv_r;
        total[1] += c_inf[1] * inv4pe * inv_r;

        // Smooth remainder via cached lookup across 6x6 positive Dunavant points on near pairs
        for qa in 0..6 {
            let pa = pi.q_pts_6[qa];
            let wa = QUAD6_W[qa];
            for qb in 0..6 {
                let pb = pj.q_pts_6[qb];
                let rho = (pa[0] - pb[0]).hypot(pa[1] - pb[1]);
                let (sr, si) = cache.eval_smooth(pi.uz6[qa], pj.uz6[qb], pa[2], pb[2], rho);
                let w = wa * QUAD6_W[qb];
                total[0] += w * sr;
                total[1] += w * si;
            }
        }
    } else {
        for qa in 0..3 {
            let pa = pi.q_pts_3[qa];
            let wa = QUAD3_W[qa];
            for qb in 0..3 {
                let pb = pj.q_pts_3[qb];
                let rho = (pa[0] - pb[0]).hypot(pa[1] - pb[1]);
                let r = rho.hypot(pa[2] - pb[2]).max(1.0e-30);
                let (sr, si) = cache.eval_smooth(pi.uz3[qa], pj.uz3[qb], pa[2], pb[2], rho);
                let w = wa * QUAD3_W[qb];
                total[0] += w * ((c_inf[0] * inv4pe) / r + sr);
                total[1] += w * ((c_inf[1] * inv4pe) / r + si);
            }
        }
    }

    // Immediate slab boundary bounces when both wall panels lie inside the same physical slab.
    if let (PanelZone::Slab(sa), PanelZone::Slab(sb)) = (pi.zone, pj.zone) {
        if sa == sb {
            let slab = &cache.slabs[sa];
            for (z_p, w_r, w_c) in [slab.bounce_dn, slab.bounce_up].into_iter().flatten() {
                let w_b = if want_complex { [w_c.re, w_c.im] } else { [w_r, 0.0] };
                let dz_c = (pi.center[2] - z_p).abs() + (pj.center[2] - z_p).abs();
                let r_b_c = (pi.center[0] - pj.center[0]).hypot(pi.center[1] - pj.center[1]).hypot(dz_c);
                let b_int = if r_b_c < 3.5 * h_pair {
                    let refl = |v: [[f64; 3]; 3]| -> Option<PlaneFrame3d> {
                        PlaneFrame3d::from_verts([
                            [v[0][0], v[0][1], 2.0 * z_p - v[0][2]],
                            [v[1][0], v[1][1], 2.0 * z_p - v[1][2]],
                            [v[2][0], v[2][1], 2.0 * z_p - v[2][2]],
                        ])
                    };
                    if let Some(ref rf_j) = refl(pj.v) {
                        if same_idx {
                            eval_dir_3d(pi, rf_j)
                        } else if let Some(ref rf_i) = refl(pi.v) {
                            0.5 * (eval_dir_3d(pi, rf_j) + eval_dir_3d(pj, rf_i))
                        } else {
                            eval_dir_3d(pi, rf_j)
                        }
                    } else {
                        0.0
                    }
                } else {
                    let mut acc = 0.0;
                    for qa in 0..3 {
                        let pa = pi.q_pts_3[qa];
                        let wa = QUAD3_W[qa];
                        for qb in 0..3 {
                            let pb = pj.q_pts_3[qb];
                            let r = (pa[0] - pb[0])
                                .hypot(pa[1] - pb[1])
                                .hypot((pa[2] - z_p).abs() + (pb[2] - z_p).abs())
                                .max(1.0e-30);
                            acc += (wa * QUAD3_W[qb]) / r;
                        }
                    }
                    acc
                };
                total[0] += w_b[0] * inv4pe * b_int;
                total[1] += w_b[1] * inv4pe * b_int;
            }
        }
    }

    total
}

/// Subdivides sheet panels (`!is_wall`) 1->4 with circular rim projection while preserving
/// coarse lateral PEC `wall_panels`.
fn subdivide_3d_sheet_panels_1_to_4(panels: &[Panel3d]) -> Vec<Panel3d> {
    let sheet_panels: Vec<&Panel3d> = panels.iter().filter(|p| !p.is_wall).collect();
    let q_scale = sheet_panels.iter().map(|p| p.radius).fold(0.0_f64, f64::max).max(1e-30) * 1e-7;
    let qpt = |p: [f64; 3]| -> QPt { ((p[0] / q_scale).round() as i64, (p[1] / q_scale).round() as i64) };
    let mut edge_counts: BTreeMap<QEdge, usize> = BTreeMap::new();
    for p in &sheet_panels {
        for i in 0..3 {
            let a = qpt(p.v[i]);
            let b = qpt(p.v[(i + 1) % 3]);
            let key = if a <= b { (a, b) } else { (b, a) };
            *edge_counts.entry(key).or_insert(0) += 1;
        }
    }
    let mut rim_pts_by_term: BTreeMap<Option<usize>, Vec<[f64; 2]>> = BTreeMap::new();
    for p in &sheet_panels {
        for i in 0..3 {
            let a = qpt(p.v[i]);
            let b = qpt(p.v[(i + 1) % 3]);
            let key = if a <= b { (a, b) } else { (b, a) };
            if edge_counts.get(&key).copied().unwrap_or(0) == 1 {
                let entry = rim_pts_by_term.entry(p.terminal).or_default();
                entry.push([p.v[i][0], p.v[i][1]]);
                entry.push([p.v[(i + 1) % 3][0], p.v[(i + 1) % 3][1]]);
            }
        }
    }
    let mut circle_by_term: BTreeMap<Option<usize>, ([f64; 2], f64)> = BTreeMap::new();
    for (term, pts) in &rim_pts_by_term {
        if pts.len() >= 16 {
            let (mut xmin, mut xmax) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut ymin, mut ymax) = (f64::INFINITY, f64::NEG_INFINITY);
            for pt in pts {
                xmin = xmin.min(pt[0]);
                xmax = xmax.max(pt[0]);
                ymin = ymin.min(pt[1]);
                ymax = ymax.max(pt[1]);
            }
            let c = [0.5 * (xmin + xmax), 0.5 * (ymin + ymax)];
            let r_mean = pts.iter().map(|pt| (pt[0] - c[0]).hypot(pt[1] - c[1])).sum::<f64>() / pts.len() as f64;
            if r_mean > 0.0 && pts.iter().all(|pt| ((pt[0] - c[0]).hypot(pt[1] - c[1]) - r_mean).abs() < 2e-3 * r_mean)
            {
                circle_by_term.insert(*term, (c, r_mean));
            }
        }
    }

    let n_walls = panels.len() - sheet_panels.len();
    let mut out = Vec::with_capacity(sheet_panels.len() * 4 + n_walls);
    for p in panels {
        if p.is_wall {
            out.push(p.clone());
            continue;
        }
        let [v0, v1, v2] = p.v;
        let mid_edge = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
            let mut mx = 0.5 * (a[0] + b[0]);
            let mut my = 0.5 * (a[1] + b[1]);
            let mz = 0.5 * (a[2] + b[2]);
            let qa = qpt(a);
            let qb = qpt(b);
            let key = if qa <= qb { (qa, qb) } else { (qb, qa) };
            if edge_counts.get(&key).copied().unwrap_or(0) == 1 {
                if let Some(&(c, r)) = circle_by_term.get(&p.terminal) {
                    let dm = (mx - c[0]).hypot(my - c[1]);
                    if dm > 1e-30 {
                        mx = c[0] + (mx - c[0]) * (r / dm);
                        my = c[1] + (my - c[1]) * (r / dm);
                    }
                }
            }
            [mx, my, mz]
        };
        let m01 = mid_edge(v0, v1);
        let m12 = mid_edge(v1, v2);
        let m20 = mid_edge(v2, v0);
        for sub in [[v0, m01, m20], [m01, v1, m12], [m20, m12, v2], [m01, m12, m20]] {
            if let Some(sp) = Panel3d::new(sub, p.terminal, false, PanelZone::Sheet) {
                out.push(sp);
            }
        }
    }
    out
}

fn build_lossy_stack_from_model(pm: &PlanarModel, spec: &Problem, omega: f64) -> (CoreLayeredStack, f64, bool) {
    let omega_eff = if omega > 0.0 { omega } else { 1.0 };
    let mut st = pm.stack.clone();
    let mut max_td_eff = 0.0_f64;
    let mut has_ohmic_sigma = false;

    let mut apply_props = |d_opt: Option<i32>, base_er: f64, base_td: f64| -> (f64, f64) {
        let er = d_opt.and_then(|d| spec.materials.get(d, "eps_r")).unwrap_or(base_er);
        let td = d_opt.and_then(|d| spec.materials.get(d, "tan_delta")).unwrap_or_else(|| {
            if base_td > 0.0 {
                base_td
            } else {
                spec.materials.default.get("tan_delta").copied().unwrap_or(0.0)
            }
        });
        let eim = d_opt
            .and_then(|d| spec.materials.get(d, "eps_r_im"))
            .or_else(|| spec.materials.default.get("eps_r_im").copied())
            .unwrap_or(er * td);
        let sig = d_opt
            .and_then(|d| spec.materials.get(d, "sigma"))
            .or_else(|| spec.materials.default.get("sigma").copied())
            .unwrap_or(0.0);
        if sig.abs() > 0.0 {
            has_ohmic_sigma = true;
        }
        let c_loss = omega_eff * EPS0 * eim + sig;
        let td_eff = if er.abs() > 0.0 { (c_loss / (omega_eff * EPS0 * er)).abs() } else { 0.0 };
        max_td_eff = max_td_eff.max(td_eff);
        (er, td_eff)
    };

    for l in &mut st.layers {
        let (er, td_eff) = apply_props(l.label, l.eps_r, l.tan_delta);
        l.eps_r = er;
        l.tan_delta = td_eff;
    }
    if !st.bottom_pec {
        if let Some(first) = st.layers.first() {
            if (first.eps_r - st.bot_eps_r).abs() <= 1.0e-12 * st.bot_eps_r.max(1.0) {
                st.bot_tan_delta = first.tan_delta;
            } else {
                let (_, td_eff) = apply_props(None, st.bot_eps_r, st.bot_tan_delta);
                st.bot_tan_delta = td_eff;
            }
        }
    }
    if !st.top_pec {
        if let Some(last) = st.layers.last() {
            if (last.eps_r - st.top_eps_r).abs() <= 1.0e-12 * st.top_eps_r.max(1.0) {
                st.top_tan_delta = last.tan_delta;
            } else {
                let (_, td_eff) = apply_props(None, st.top_eps_r, st.top_tan_delta);
                st.top_tan_delta = td_eff;
            }
        }
    }

    (st, max_td_eff, has_ohmic_sigma)
}

fn build_tls_meta_from_model(pm: &PlanarModel, spec: &Problem) -> TlsMeta {
    let mut domain_eps_r: BTreeMap<i32, f64> = BTreeMap::new();
    for l in &pm.stack.layers {
        if let Some(d) = l.label {
            domain_eps_r.entry(d).or_insert(l.eps_r);
        }
    }
    for &d in pm.domain_names.keys().chain(spec.domain_names.keys()) {
        domain_eps_r.entry(d).or_insert_with(|| {
            if let Some(t) = spec.materials.aniso.get(&d).and_then(|a| a.permittivity.as_ref()) {
                let m = material::tensor_global(t, spec.materials.aniso[&d].euler_deg);
                (m[0][0] + m[1][1] + m[2][2]) / 3.0
            } else {
                spec.materials.get(d, "eps_r").or_else(|| spec.materials.default.get("eps_r").copied()).unwrap_or(1.0)
            }
        });
    }
    let mut domain_names = pm.domain_names.clone();
    for (&d, name) in &spec.domain_names {
        domain_names.entry(d).or_insert_with(|| name.clone());
    }

    let mut sheet_set: BTreeSet<i32> = pm.panels.iter().filter_map(|p| p.sheet_label).collect();
    let mut cond_set = sheet_set.clone();
    for bc in &spec.bcs {
        if matches!(bc.kind, BcKind::Potential(_) | BcKind::Ground | BcKind::Terminal(_)) {
            cond_set.extend(bc.labels.iter().copied());
        }
    }
    let mut pec_set = BTreeSet::new();
    for &lab in &cond_set {
        if !sheet_set.contains(&lab) {
            pec_set.insert(lab);
        }
    }
    // Keep sheet_set clean (preserve sorted order)
    let sheet_labels: Vec<i32> = std::mem::take(&mut sheet_set).into_iter().collect();

    TlsMeta {
        domain_eps_r,
        domain_names,
        conductor_labels: cond_set.into_iter().collect(),
        sheet_labels,
        sheet_thickness_m: spec.sheet_thickness_m.iter().filter(|&(_, &t)| t > 0.0).map(|(&k, &v)| (k, v)).collect(),
        pec_labels: pec_set.into_iter().collect(),
        interfaces: spec.tls_interfaces.clone(),
    }
}

fn planar_model_to_panel2d(p: &Panel3d) -> Option<Panel> {
    Panel::new([[p.v[0][0], p.v[0][1]], [p.v[1][0], p.v[1][1]], [p.v[2][0], p.v[2][1]]], p.terminal, false)
}

#[allow(clippy::too_many_arguments)]
fn solve_planar_model_real(
    panels: &[Panel3d],
    n_term: usize,
    stack: &CoreLayeredStack,
    table: &StaticGreenTable,
    h_min_layer: f64,
    cache: Option<&OffPlaneGreenCache>,
    aniso: Option<&AnisoInterfaceKernel>,
) -> Result<(Matrix, Matrix, f64, &'static str), String> {
    let has_walls = cache.is_some();
    if !has_walls {
        if let Some(fp) = stack.try_image_series() {
            let panels_2d: Vec<Panel> = panels.iter().filter_map(planar_model_to_panel2d).collect();
            let c0 = fp.c_inf_real / (4.0 * PI * EPS0);
            return solve_real_elastance_system(
                &panels_2d,
                n_term,
                DENSE_CHOLESKY_MAX_N,
                HMatrix2dOptions::default(),
                |i, j| panel_pair_elastance(&panels_2d[i], &panels_2d[j], c0, &fp.real_images, i == j, aniso),
            );
        }
    }

    let hmat_opts = if has_walls {
        HMatrix2dOptions { eta: 0.5, ..HMatrix2dOptions::default() }
    } else {
        HMatrix2dOptions::default()
    };
    solve_real_elastance_system(panels, n_term, DENSE_CHOLESKY_MAX_N, hmat_opts, |i, j| {
        panel3d_pair_elastance_real(&panels[i], &panels[j], i == j, table, h_min_layer, cache, aniso)
    })
}

fn solve_planar_model_weak_loss_rayleigh(
    panels: &[Panel3d],
    n_term: usize,
    q_cols: &[Vec<f64>],
    lossy_stack: &CoreLayeredStack,
    lossy_table: &StaticGreenTable,
    h_min_layer: f64,
    cache: Option<&OffPlaneGreenCache>,
) -> Matrix {
    let n = panels.len();
    let m = (n_term * (n_term + 1)) / 2;
    let par = n >= 48 && femcore::par::threads() > 1;
    let img_fp = cache.is_none().then(|| lossy_stack.try_image_series()).flatten();
    let panels_2d: Vec<Panel> =
        if img_fp.is_some() { panels.iter().filter_map(planar_model_to_panel2d).collect() } else { Vec::new() };

    let row_contribs: Vec<Vec<f64>> = femcore::linalg::par::chunk_map(n, par, |i| {
        let mut acc = vec![0.0_f64; m];
        let eval_pim = |j: usize| -> f64 {
            if let Some(ref fp) = img_fp {
                let c0 = [fp.c_inf_complex.re / (4.0 * PI * EPS0), fp.c_inf_complex.im / (4.0 * PI * EPS0)];
                let re_imgs: Vec<(f64, f64)> = fp.complex_images.iter().map(|&(w, d)| (w.re, d)).collect();
                let im_imgs: Vec<(f64, f64)> = fp.complex_images.iter().map(|&(w, d)| (w.im, d)).collect();
                let s_re = panel_pair_elastance(&panels_2d[i], &panels_2d[j], 1.0, &re_imgs, i == j, None);
                let s_im = if fp.complex_images.is_empty() {
                    0.0
                } else {
                    panel_pair_elastance(&panels_2d[i], &panels_2d[j], 1.0, &im_imgs, i == j, None)
                        - panel_pair_elastance(&panels_2d[i], &panels_2d[j], 1.0, &[], i == j, None)
                };
                c2_mul(c0, [s_re, s_im])[1]
            } else {
                panel3d_pair_elastance_complex(&panels[i], &panels[j], i == j, lossy_table, h_min_layer, cache)[1]
            }
        };

        let p_ii = eval_pim(i);
        let mut k = 0usize;
        for a in 0..n_term {
            let qa_i = q_cols[a][i];
            for b in a..n_term {
                acc[k] += p_ii * qa_i * q_cols[b][i];
                k += 1;
            }
        }
        for j in (i + 1)..n {
            let p_ij = eval_pim(j);
            let mut k = 0usize;
            for a in 0..n_term {
                let qa_i = q_cols[a][i];
                let qa_j = q_cols[a][j];
                for b in a..n_term {
                    acc[k] += p_ij * (qa_i * q_cols[b][j] + q_cols[b][i] * qa_j);
                    k += 1;
                }
            }
        }
        acc
    });

    let mut c_im = vec![vec![0.0_f64; n_term]; n_term];
    for row in row_contribs {
        let mut k = 0usize;
        for a in 0..n_term {
            for b in a..n_term {
                c_im[a][b] += row[k];
                if a != b {
                    c_im[b][a] += row[k];
                }
                k += 1;
            }
        }
    }
    c_im
}

fn solve_planar_model_complex(
    panels: &[Panel3d],
    n_term: usize,
    lossy_stack: &CoreLayeredStack,
    lossy_table: &StaticGreenTable,
    h_min_layer: f64,
    cache: Option<&OffPlaneGreenCache>,
) -> Result<(Matrix, Matrix), String> {
    if cache.is_none() {
        if let Some(fp) = lossy_stack.try_image_series() {
            let panels_2d: Vec<Panel> = panels.iter().filter_map(planar_model_to_panel2d).collect();
            let c0 = [fp.c_inf_complex.re / (4.0 * PI * EPS0), fp.c_inf_complex.im / (4.0 * PI * EPS0)];
            let re_imgs: Vec<(f64, f64)> = fp.complex_images.iter().map(|&(w, d)| (w.re, d)).collect();
            let im_imgs: Vec<(f64, f64)> = fp.complex_images.iter().map(|&(w, d)| (w.im, d)).collect();
            return assemble_complex_c_from_entry(&panels_2d, n_term, |i, j| {
                let s_re = panel_pair_elastance(&panels_2d[i], &panels_2d[j], 1.0, &re_imgs, i == j, None);
                let s_im = if fp.complex_images.is_empty() {
                    0.0
                } else {
                    panel_pair_elastance(&panels_2d[i], &panels_2d[j], 1.0, &im_imgs, i == j, None)
                        - panel_pair_elastance(&panels_2d[i], &panels_2d[j], 1.0, &[], i == j, None)
                };
                c2_mul(c0, [s_re, s_im])
            });
        }
    }

    assemble_complex_c_from_entry(panels, n_term, |i, j| {
        panel3d_pair_elastance_complex(&panels[i], &panels[j], i == j, lossy_table, h_min_layer, cache)
    })
}

/// Solves a multi-terminal mesh-free planar sheet capacitance problem directly from a [`PlanarModel`]
/// (supporting arbitrary $M \ge 1$-layer [`femcore::planar::LayeredStack`], optional top/bottom PEC planes,
/// and grounded lateral PEC [`femcore::planar::BoxWallPanel`]s).
pub fn solve_planar_bem_with_planar_model(pm: &PlanarModel, spec: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    if !matches!(spec.study, crate::Study::Electrostatic) {
        return Err(format!("planar_bem requires Study::Electrostatic, got {:?}", spec.study));
    }
    if spec.adapt_passes > 1 {
        return Err(
            "unsupported: planar_bem is a fixed-panel boundary-element solver and does not support 'adapt_passes > 1'"
                .into(),
        );
    }
    if spec
        .bcs
        .iter()
        .any(|b| matches!(b.kind, BcKind::Open { .. } | BcKind::FarField { .. } | BcKind::InfiniteElement(_)))
    {
        return Err(
            "unsupported: planar_bem models open half-spaces via its layered Green's function and does not support volumetric 'open', 'far_field', or 'infinite_element' conditions".into(),
        );
    }
    if spec.flux_bounds != "none" {
        return Err(
            "unsupported: planar_bem is a 2D boundary-element formulation and does not support 3D volumetric Prager-Synge 'flux_bounds'".into(),
        );
    }
    if spec.sheet_thickness_m.values().any(|&t| t > 0.0) || spec.sheet_etch_depth_m.values().any(|&t| t > 0.0) {
        return Err(
            "unsupported: planar_bem requires zero-thickness planar conductor sheets on a flat interface and does not support finite sheet thickness > 0 or substrate etch_depth > 0".into(),
        );
    }
    pm.verify_topology().map_err(|e| format!("invalid PlanarModel topology for planar_bem: {e}"))?;

    let mut terminals: Vec<(String, Vec<i32>)> = Vec::new();
    let mut ground_labels: BTreeSet<i32> = BTreeSet::new();
    for bc in &spec.bcs {
        match &bc.kind {
            BcKind::Terminal(name) => {
                let name = name.trim();
                if name.is_empty() {
                    return Err("terminal condition requires a non-empty 'name'".into());
                }
                let mut labs = bc.labels.clone();
                if labs.is_empty() {
                    for (&slab_lab, sname) in &pm.sheet_names {
                        if sname == name {
                            labs.push(slab_lab);
                        }
                    }
                }
                if let Some((_, existing)) = terminals.iter_mut().find(|(n, _)| n == name) {
                    for &l in &labs {
                        if !existing.contains(&l) {
                            existing.push(l);
                        }
                    }
                } else {
                    terminals.push((name.to_string(), labs));
                }
            }
            BcKind::Ground => {
                ground_labels.extend(bc.labels.iter().copied());
            }
            BcKind::Potential(v) if v.abs() < 1e-15 => {
                ground_labels.extend(bc.labels.iter().copied());
            }
            BcKind::Potential(v) => {
                return Err(format!("planar_bem expects Terminal or Ground (V=0) BCs, got non-zero Potential({v})"));
            }
            _ => {}
        }
    }
    if terminals.is_empty() {
        return Err("planar_bem requires at least one terminal boundary condition".into());
    }
    let mut label_to_term: BTreeMap<i32, usize> = BTreeMap::new();
    for (idx, (name, labs)) in terminals.iter().enumerate() {
        for &l in labs {
            if let Some(prev) = label_to_term.insert(l, idx) {
                if prev != idx {
                    return Err(format!(
                        "planar_bem sheet label {l} assigned to multiple terminals ('{}' and '{}')",
                        terminals[prev].0, name
                    ));
                }
            }
        }
    }

    let slabs = PhysicalSlab::build(&pm.stack);
    let h_tot = pm.stack.total_height_m().max(1.0e-30);
    let h_min_layer = slabs.iter().map(|s| (s.z1 - s.z0).abs()).filter(|&h| h > 1.0e-14 * h_tot).fold(h_tot, f64::min);

    let mut term_panel_counts = vec![0usize; terminals.len()];
    let mut panels: Vec<Panel3d> = Vec::with_capacity(pm.panels.len() + pm.wall_panels.len());
    for tri in &pm.panels {
        let Some(lab) = tri.sheet_label else { continue };
        let term_opt = if let Some(&t_idx) = label_to_term.get(&lab) {
            term_panel_counts[t_idx] += 1;
            Some(t_idx)
        } else if ground_labels.contains(&lab) {
            None
        } else {
            continue;
        };
        let v = [pm.vertices[tri.verts[0]], pm.vertices[tri.verts[1]], pm.vertices[tri.verts[2]]];
        if let Some(p) = Panel3d::new(v, term_opt, false, PanelZone::Sheet) {
            panels.push(p);
        }
    }
    for (idx, &cnt) in term_panel_counts.iter().enumerate() {
        if cnt == 0 {
            return Err(format!(
                "planar_bem PlanarModel found no sheet panels matching terminal '{}' (labels {:?})",
                terminals[idx].0, terminals[idx].1
            ));
        }
    }

    let n_sheet = panels.len();
    for wp in &pm.wall_panels {
        let v = [pm.vertices[wp.verts[0]], pm.vertices[wp.verts[1]], pm.vertices[wp.verts[2]]];
        let s_idx = PhysicalSlab::slab_for_z(&slabs, wp.centroid[2]);
        if let Some(p) = Panel3d::new(v, None, true, PanelZone::Slab(s_idx)) {
            panels.push(p);
        }
    }
    let n_wall = panels.len() - n_sheet;
    let n_panels = panels.len();
    let n_term = terminals.len();

    let (mut min_xy, mut max_xy) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    let mut r_min_pan = f64::INFINITY;
    for p in &panels {
        if p.radius > 0.0 {
            r_min_pan = r_min_pan.min(p.radius);
        }
        for v in &p.v {
            min_xy[0] = min_xy[0].min(v[0]);
            min_xy[1] = min_xy[1].min(v[1]);
            max_xy[0] = max_xy[0].max(v[0]);
            max_xy[1] = max_xy[1].max(v[1]);
        }
    }
    let xy_span = (max_xy[0] - min_xy[0]).hypot(max_xy[1] - min_xy[1]).max(1.0e-30);
    let rho_min = (1.0e-4 * r_min_pan).min(1.0e-5 * h_min_layer).max(1.0e-30);
    let rho_max = (2.5 * xy_span).max(1.0e3 * h_tot).max(rho_min * 100.0);

    let omega = if spec.freq > 0.0 && spec.freq.is_finite() { 2.0 * PI * spec.freq } else { 0.0 };
    let (lossy_stack, max_td_eff, has_ohmic_sigma) = build_lossy_stack_from_model(pm, spec, omega);
    let has_loss = lossy_stack.is_lossy() && (omega > 0.0 || has_ohmic_sigma);
    let eps_real_matches = pm.stack.layers.len() == lossy_stack.layers.len()
        && pm
            .stack
            .layers
            .iter()
            .zip(&lossy_stack.layers)
            .all(|(a, b)| (a.eps_r - b.eps_r).abs() <= 1.0e-12 * a.eps_r.max(1.0));
    let single_pass_weak_loss = has_loss && max_td_eff <= 1.0e-3 && eps_real_matches;

    let table = if single_pass_weak_loss {
        lossy_stack.static_green_table_with_range(rho_min, rho_max)
    } else {
        pm.stack.static_green_table_with_range(rho_min, rho_max)
    };
    let mut cache_real = (n_wall > 0).then(|| {
        if single_pass_weak_loss {
            let l_slabs = PhysicalSlab::build(&lossy_stack);
            OffPlaneGreenCache::build(&lossy_stack, &l_slabs, &mut panels, true)
        } else {
            OffPlaneGreenCache::build(&pm.stack, &slabs, &mut panels, false)
        }
    });

    let (aniso_kernel, buried_aniso) = detect_aniso_interface_core_stack(&pm.stack);
    let (c_coarse, q_coarse, coarse_res, solver_tag) = solve_planar_model_real(
        &panels,
        n_term,
        &pm.stack,
        &table,
        h_min_layer,
        cache_real.as_ref(),
        aniso_kernel.as_ref(),
    )?;
    let mut diag = DfsDiag::new(solver_tag);
    if aniso_kernel.is_some() {
        diag.push_warning(
            "planar_bem_anisotropic_substrate",
            DiagnosticSeverity::Info,
            "planar_bem is using the exact Schur-cofactor anisotropic half-space Green's function at the conductor interface",
        );
    }
    if buried_aniso {
        diag.push_warning(
            "planar_bem_anisotropic_averaged",
            DiagnosticSeverity::Warning,
            "non-adjacent buried anisotropic layer reflections are approximated via equivalent isotropic permittivity det(A)^(1/4)",
        );
    }
    diag.max_algebraic_residual = coarse_res;
    let mut log = Vec::new();

    let fine_panels_opt = if spec.richardson {
        let mut fp = subdivide_3d_sheet_panels_1_to_4(&panels);
        // Copy precomputed wall unique-z indices cleanly from coarse wall panels (wall geometry is unchanged).
        let coarse_walls = &panels[n_sheet..];
        let fine_n_sheet = fp.len() - n_wall;
        for (dst, src) in fp[fine_n_sheet..].iter_mut().zip(coarse_walls.iter()) {
            dst.uz3 = src.uz3;
            dst.uz6 = src.uz6;
        }
        Some(fp)
    } else {
        None
    };

    let (mut maxwell_matrix_f, q_active) = if let Some(ref fine_panels) = fine_panels_opt {
        let n_fine = fine_panels.len();
        let fine_n_sheet = n_fine - n_wall;
        let (c_fine, q_fine, fine_res, fine_tag) = solve_planar_model_real(
            fine_panels,
            n_term,
            &pm.stack,
            &table,
            h_min_layer,
            cache_real.as_ref(),
            aniso_kernel.as_ref(),
        )?;
        diag.solver_kind = fine_tag.into();
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(fine_res);
        let c_ext = extrapolate_spd_log_space(&c_coarse, &c_fine, 2.0)?;
        let mut max_delta = 0.0_f64;
        for i in 0..n_term {
            for j in 0..n_term {
                let scale = c_ext[i][j].abs().max(c_coarse[i][j].abs()).max(1e-30);
                max_delta = max_delta.max((c_ext[i][j] - c_coarse[i][j]).abs() / scale);
            }
        }
        diag.set_spatial_estimate(SpatialErrorEstimate {
            method: "richardson_1_to_4".into(),
            rel_bound: max_delta,
            is_epistemic_bound: false,
            observed_order: Some(1.0),
            refinement_ratio: Some(2.0),
            safety_factor: None,
            extrapolated_scalars_only: Some(true),
        });
        log.push(format!(
            "planar_bem [PlanarModel] (Richardson 1->4, w_1=2.0): {n_sheet} -> {fine_n_sheet} sheet panels, {n_wall} wall panels, {} layer(s), bottom_pec={}, top_pec={}",
            pm.stack.layers.len(),
            pm.stack.bottom_pec,
            pm.stack.top_pec
        ));
        (c_ext, q_fine)
    } else {
        log.push(format!(
            "planar_bem [PlanarModel]: {n_sheet} sheet panels + {n_wall} grounded box-wall panels served {n_term} terminal(s), {} layer(s), bottom_pec={}, top_pec={}",
            pm.stack.layers.len(),
            pm.stack.bottom_pec,
            pm.stack.top_pec
        ));
        (c_coarse, q_coarse)
    };

    let (conductance_matrix_s, q_dielectric_matrix) = if has_loss {
        let active_panels: &[Panel3d] = if let Some(ref fp) = fine_panels_opt { fp } else { &panels };
        if single_pass_weak_loss && active_panels.len() > DENSE_CHOLESKY_MAX_N {
            let c_im_loss = solve_planar_model_weak_loss_rayleigh(
                active_panels,
                n_term,
                &q_active,
                &lossy_stack,
                &table,
                h_min_layer,
                cache_real.as_ref(),
            );
            drop(cache_real.take());
            apply_loss_matrices(omega, has_ohmic_sigma, max_td_eff, &mut maxwell_matrix_f, None, Vec::new(), c_im_loss)?
        } else if single_pass_weak_loss {
            let (c_re_loss, c_im_loss) = solve_planar_model_complex(
                active_panels,
                n_term,
                &lossy_stack,
                &table,
                h_min_layer,
                cache_real.as_ref(),
            )?;
            drop(cache_real.take());
            apply_loss_matrices(omega, has_ohmic_sigma, max_td_eff, &mut maxwell_matrix_f, None, c_re_loss, c_im_loss)?
        } else {
            drop(cache_real.take());
            let lossy_slabs = PhysicalSlab::build(&lossy_stack);
            let lossy_table = lossy_stack.static_green_table_with_range(rho_min, rho_max);
            let mut active_panels_buf = active_panels.to_vec();
            let cache_loss = (n_wall > 0)
                .then(|| OffPlaneGreenCache::build(&lossy_stack, &lossy_slabs, &mut active_panels_buf, true));
            let (c_re_loss, c_im_loss) = solve_planar_model_complex(
                &active_panels_buf,
                n_term,
                &lossy_stack,
                &lossy_table,
                h_min_layer,
                cache_loss.as_ref(),
            )?;
            let c_re_coarse = if max_td_eff > 1.0e-2 && omega > 0.0 && fine_panels_opt.is_some() {
                if n_wall > 0 {
                    let fine_n_sheet = active_panels_buf.len() - n_wall;
                    for (dst, src) in panels[n_sheet..].iter_mut().zip(active_panels_buf[fine_n_sheet..].iter()) {
                        dst.uz3 = src.uz3;
                        dst.uz6 = src.uz6;
                    }
                }
                Some(
                    solve_planar_model_complex(
                        &panels,
                        n_term,
                        &lossy_stack,
                        &lossy_table,
                        h_min_layer,
                        cache_loss.as_ref(),
                    )?
                    .0,
                )
            } else {
                None
            };
            apply_loss_matrices(
                omega,
                has_ohmic_sigma,
                max_td_eff,
                &mut maxwell_matrix_f,
                c_re_coarse,
                c_re_loss,
                c_im_loss,
            )?
        }
    } else {
        drop(cache_real.take());
        (None, None)
    };

    let tls = build_tls_meta_from_model(pm, spec);
    build_planar_bem_solve_result(
        spec,
        spec.order,
        3,
        n_panels,
        terminals,
        maxwell_matrix_f,
        conductance_matrix_s,
        q_dielectric_matrix,
        tls,
        diag,
        log,
        t0,
    )
}

/// Solves a multi-terminal planar sheet capacitance problem by auto-detecting the layered stack
/// from the 3D `sheet3d` or 2D mesh.
pub fn solve_planar_bem(mesh: &Discretisation, spec: &Problem) -> Result<SolveResult, String> {
    solve_planar_bem_with_stack(mesh, spec, None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::Bc;
    use crate::Study;

    #[test]
    fn planar_bem_dc_dielectric_loss_without_sigma_has_no_dc_conductance_or_dummy_efields() {
        let m = femcore::testkit::rect(100e-6, 100e-6, 2, 2);
        let mut p = Problem::new(Study::Electrostatic, 1).with_formulation("planar_bem");
        p.freq = 0.0;
        p.materials.set(1, "eps_r", 11.45);
        p.materials.set(1, "tan_delta", 1.0e-3);
        p.bcs = vec![Bc { labels: vec![1, 2, 3, 4], kind: BcKind::Terminal("pad".into()) }];
        let stack = LayeredStack {
            eps_top: 1.0,
            eps_sub: 11.45,
            eps_bot: 1.0,
            t_sub: f64::INFINITY,
            grounded_backplane: false,
        };
        let res = solve_planar_bem_with_stack(&m, &p, Some(stack)).unwrap();
        let cap = CapacitanceMatrixData::of(&res).unwrap();
        assert!(cap.conductance_matrix_s.is_none());
        assert!(res.scalar("max |E| (V/m)").is_none());
        assert!(res.solutions[0].fields.is_empty());
        assert!(res.solutions[0].cell_fields.is_empty());
    }

    #[test]
    fn planar_bem_hmat2d_cg_matches_dense_cholesky_within_1e6() {
        let mut panels = Vec::with_capacity(64);
        let add_pad = |panels: &mut Vec<Panel>, x0: f64, y0: f64, size: f64, n: usize, term: usize| {
            let h = size / n as f64;
            for iy in 0..n {
                for ix in 0..n {
                    let xa = x0 + ix as f64 * h;
                    let xb = x0 + (ix + 1) as f64 * h;
                    let ya = y0 + iy as f64 * h;
                    let yb = y0 + (iy + 1) as f64 * h;
                    let rim = ix == 0 || ix + 1 == n || iy == 0 || iy + 1 == n;
                    if let Some(p0) = Panel::new([[xa, ya], [xb, ya], [xb, yb]], Some(term), rim) {
                        panels.push(p0);
                    }
                    if let Some(p1) = Panel::new([[xa, ya], [xb, yb], [xa, yb]], Some(term), rim) {
                        panels.push(p1);
                    }
                }
            }
        };
        add_pad(&mut panels, 0.0, 0.0, 80e-6, 4, 0);
        add_pad(&mut panels, 120e-6, 0.0, 80e-6, 4, 1);
        assert_eq!(panels.len(), 64);
        let stack =
            LayeredStack { eps_top: 1.0, eps_sub: 11.45, eps_bot: 1.0, t_sub: 500e-6, grounded_backplane: true };
        let (c_chol, _, res_chol, tag_chol) =
            assemble_and_solve_bem_with_threshold(&panels, 2, &stack, 512, None).unwrap();
        let (c_hmat, _, res_hmat, tag_hmat) =
            assemble_and_solve_bem_with_threshold(&panels, 2, &stack, 16, None).unwrap();
        assert_eq!(tag_chol, "dense_cholesky");
        assert_eq!(tag_hmat, "hmat2d_cg");
        assert!(res_chol < 1e-11 && res_hmat < 1e-8);
        for i in 0..2 {
            for j in 0..2 {
                let rel = (c_hmat[i][j] - c_chol[i][j]).abs() / c_chol[i][j].abs().max(1e-30);
                assert!(rel < 1.0e-6, "C[{i},{j}] HMatrix2d vs Cholesky rel err = {rel:.3e}");
            }
        }
    }

    #[test]
    fn planar_bem_three_layer_to_femcore_matches_greens_function() {
        let s = LayeredStack { eps_top: 1.0, eps_sub: 11.45, eps_bot: 3.9, t_sub: 250.0e-6, grounded_backplane: false };
        let core = s.to_femcore();
        let tbl = core.static_green_table();
        for rho in [5.0e-6, 50.0e-6, 250.0e-6, 2.0e-3] {
            let g_old = layered_greens_function(rho, &s);
            let g_new = tbl.eval_sheet(rho);
            let rel = (g_new - g_old).abs() / g_old.abs().max(1e-30);
            assert!(rel < 1.0e-11, "to_femcore Green mismatch at rho={rho:.2e}: rel={rel:.3e}");
        }
    }

    fn build_two_pad_box_planar_model(
        stack: CoreLayeredStack,
        side_walls_pec: bool,
        target_walls: usize,
    ) -> PlanarModel {
        let mut pts = Vec::new();
        let mut cells = Vec::new();
        let mut clabs = Vec::new();
        let mut add_rect = |x0: f64, y0: f64, x1: f64, y1: f64, nx: usize, ny: usize, lab: i32| {
            let base = (pts.len() / 2) as u32;
            let dx = (x1 - x0) / nx as f64;
            let dy = (y1 - y0) / ny as f64;
            for iy in 0..=ny {
                for ix in 0..=nx {
                    pts.push(x0 + ix as f64 * dx);
                    pts.push(y0 + iy as f64 * dy);
                }
            }
            let stride = (nx + 1) as u32;
            for iy in 0..ny as u32 {
                for ix in 0..nx as u32 {
                    let a = base + iy * stride + ix;
                    let b = a + 1;
                    let c = a + stride;
                    let d = c + 1;
                    cells.extend_from_slice(&[a, b, d, a, d, c]);
                    clabs.push(lab);
                    clabs.push(lab);
                }
            }
        };
        add_rect(25.0e-6, 30.0e-6, 55.0e-6, 90.0e-6, 4, 6, 10);
        add_rect(65.0e-6, 30.0e-6, 95.0e-6, 90.0e-6, 4, 6, 11);
        let mesh2 = Discretisation::new(2, pts, cells, clabs, vec![], vec![]);
        let sheets: BTreeSet<i32> = [10, 11].into_iter().collect();
        let opts = femcore::planar::PlanarModelOptions {
            generate_box_walls: side_walls_pec,
            target_wall_panels: target_walls,
        };
        PlanarModel::from_mesh_2d(&mesh2, &sheets, stack, side_walls_pec, &opts).unwrap()
    }

    #[test]
    fn planar_bem_planar_model_5_layer_tls_ac_loss_richardson_and_hmat2d_walls() {
        let layers = vec![
            femcore::planar::DielectricLayer {
                z0: -150.0e-6,
                z1: -30.0e-6,
                eps_r: 11.45,
                mu_r: 1.0,
                tan_delta: 2.0e-4,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(1),
                name: "si_base".into(),
            },
            femcore::planar::DielectricLayer {
                z0: -30.0e-6,
                z1: -2.0e-6,
                eps_r: 3.9,
                mu_r: 1.0,
                tan_delta: 1.2e-3,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(2),
                name: "sio2_box".into(),
            },
            femcore::planar::DielectricLayer {
                z0: -2.0e-6,
                z1: 0.0,
                eps_r: 9.8,
                mu_r: 1.0,
                tan_delta: 8.0e-4,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(3),
                name: "al2o3_cap".into(),
            },
            femcore::planar::DielectricLayer {
                z0: 0.0,
                z1: 20.0e-6,
                eps_r: 2.65,
                mu_r: 1.0,
                tan_delta: 5.0e-4,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(4),
                name: "bcb_passivation".into(),
            },
            femcore::planar::DielectricLayer {
                z0: 20.0e-6,
                z1: 120.0e-6,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(5),
                name: "air_cavity".into(),
            },
        ];
        let stack5 = CoreLayeredStack {
            layers,
            z_sheet: 0.0,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([0.0, 120.0e-6], [0.0, 120.0e-6])),
        };
        let pm = build_two_pad_box_planar_model(stack5.clone(), true, 96);
        assert_eq!(pm.stack.layers.len(), 5);
        assert!(!pm.wall_panels.is_empty());

        let mut prob =
            Problem::new(Study::Electrostatic, 2).with_formulation("planar_bem").with_freq(5.0e9).with_richardson(true);
        prob.bcs = vec![
            Bc { labels: vec![10], kind: BcKind::Terminal("p1".into()) },
            Bc { labels: vec![11], kind: BcKind::Terminal("p2".into()) },
        ];
        let res = solve_planar_bem_with_planar_model(&pm, &prob).unwrap();
        let cap = CapacitanceMatrixData::of(&res).unwrap();
        assert!(cap.maxwell_matrix_f[0][0] > 0.0);
        assert!(cap.maxwell_matrix_f[0][1] < 0.0);
        let g_mat = cap.conductance_matrix_s.as_ref().expect("5-layer lossy freq>0 must emit G matrix");
        assert!(g_mat[0][0] > 0.0 && g_mat[1][1] > 0.0);
        let q_mat = cap.q_dielectric_matrix.as_ref().expect("5-layer lossy freq>0 must emit Q_diel");
        assert!(q_mat[0][0].unwrap() > 100.0 && q_mat[0][0].unwrap() < 1.0e5);
        let tls = TlsMeta::of(&res).expect("PlanarModel path must emit TlsMeta");
        assert_eq!(tls.domain_eps_r.get(&1).copied(), Some(11.45));
        assert_eq!(tls.domain_eps_r.get(&4).copied(), Some(2.65));
        assert_eq!(tls.sheet_labels, vec![10, 11]);
        assert!(res.error_budget.as_ref().and_then(|b| b.spatial_discretization.as_ref()).is_some());

        // Check HMatrix2d (eta=0.5) parity against dense Cholesky when wall panels are active.
        let slabs = PhysicalSlab::build(&stack5);
        let mut p3d = Vec::new();
        for tri in &pm.panels {
            let t = tri.sheet_label.map(|l| if l == 10 { 0 } else { 1 });
            let v = [pm.vertices[tri.verts[0]], pm.vertices[tri.verts[1]], pm.vertices[tri.verts[2]]];
            p3d.push(Panel3d::new(v, t, false, PanelZone::Sheet).unwrap());
        }
        for wp in &pm.wall_panels {
            let v = [pm.vertices[wp.verts[0]], pm.vertices[wp.verts[1]], pm.vertices[wp.verts[2]]];
            let s = PhysicalSlab::slab_for_z(&slabs, wp.centroid[2]);
            p3d.push(Panel3d::new(v, None, true, PanelZone::Slab(s)).unwrap());
        }
        let tbl = stack5.static_green_table();
        let cache = OffPlaneGreenCache::build(&stack5, &slabs, &mut p3d, false);
        let h_min = slabs.iter().map(|s| s.z1 - s.z0).fold(f64::INFINITY, f64::min);
        let (c_dense, _, r_d, t_d) = solve_real_elastance_system(
            &p3d,
            2,
            10_000,
            HMatrix2dOptions { eta: 0.5, ..Default::default() },
            |i, j| panel3d_pair_elastance_real(&p3d[i], &p3d[j], i == j, &tbl, h_min, Some(&cache), None),
        )
        .unwrap();
        let (c_hmat, _, r_h, t_h) =
            solve_real_elastance_system(&p3d, 2, 32, HMatrix2dOptions { eta: 0.5, ..Default::default() }, |i, j| {
                panel3d_pair_elastance_real(&p3d[i], &p3d[j], i == j, &tbl, h_min, Some(&cache), None)
            })
            .unwrap();
        assert_eq!(t_d, "dense_cholesky");
        assert_eq!(t_h, "hmat2d_cg");
        assert!(r_d < 1e-10 && r_h < 1e-8);
        for i in 0..2 {
            for j in 0..2 {
                let rel = (c_hmat[i][j] - c_dense[i][j]).abs() / c_dense[i][j].abs().max(1e-30);
                assert!(rel < 1.0e-5, "boxed HMatrix2d vs dense C[{i},{j}] rel err = {rel:.3e}");
            }
        }

        // Verify OffPlaneGreenCache reconstruction (c_inf/R + bounces + smooth) matches exact stack.eval_static_green
        let slabs2 = PhysicalSlab::build(&pm.stack);
        let inv4pe = 1.0 / (4.0 * PI * EPS0);
        let w_bot = &p3d[pm.panels.len()];
        let w_top = p3d.last().unwrap();
        for &(z_a, z_b, zone_a, zone_b, uz_a, uz_b) in &[
            (pm.stack.z_sheet, w_bot.q_pts_6[0][2], PanelZone::Sheet, w_bot.zone, 0usize, w_bot.uz6[0]),
            (pm.stack.z_sheet, w_top.q_pts_6[0][2], PanelZone::Sheet, w_top.zone, 0usize, w_top.uz6[0]),
            (w_bot.q_pts_6[0][2], w_bot.q_pts_6[2][2], w_bot.zone, w_bot.zone, w_bot.uz6[0], w_bot.uz6[2]),
            (w_bot.q_pts_6[0][2], w_top.q_pts_6[2][2], w_bot.zone, w_top.zone, w_bot.uz6[0], w_top.uz6[2]),
        ] {
            for rho in [5.0e-6, 30.0e-6, 90.0e-6] {
                let exact = pm.stack.eval_static_green(rho, z_a, z_b);
                let (c_inf, _) = cache.c_inf(zone_a, zone_b);
                let mut approx =
                    (c_inf * inv4pe) / rho.hypot(z_a - z_b) + cache.eval_smooth(uz_a, uz_b, z_a, z_b, rho).0;
                if let (PanelZone::Slab(sa), PanelZone::Slab(sb)) = (zone_a, zone_b) {
                    if sa == sb {
                        for (zp, wr, _) in [slabs2[sa].bounce_dn, slabs2[sa].bounce_up].into_iter().flatten() {
                            approx += (wr * inv4pe) / rho.hypot((z_a - zp).abs() + (z_b - zp).abs());
                        }
                    }
                }
                let rel = (approx - exact).abs() / exact.abs().max(1e-30);
                assert!(rel < 1.0e-3, "OffPlaneGreenCache vs Hankel err at z=({z_a:.2e},{z_b:.2e}) rho={rho:.2e}: rel={rel:.3e} (approx={approx:.4e} exact={exact:.4e})");
            }
        }
    }

    #[test]
    fn planar_bem_pec_box_exact_3d_images_vs_wall_panels() {
        // Homogeneous eps=1.0 PEC box [0, 90 um] x [0, 90 um] x [-50 um, +50 um], exact triple-image Green vs wall_panels
        let stack = CoreLayeredStack {
            layers: vec![
                femcore::planar::DielectricLayer {
                    z0: -50.0e-6,
                    z1: 0.0,
                    eps_r: 1.0,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(1),
                    name: "bot".into(),
                },
                femcore::planar::DielectricLayer {
                    z0: 0.0,
                    z1: 50.0e-6,
                    eps_r: 1.0,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(2),
                    name: "top".into(),
                },
            ],
            z_sheet: 0.0,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([0.0, 90.0e-6], [0.0, 90.0e-6])),
        };
        let mut pts = Vec::new();
        let mut cells = Vec::new();
        let mut clabs = Vec::new();
        let mut add_rect = |x0: f64, y0: f64, x1: f64, y1: f64, nx: usize, ny: usize, lab: i32| {
            let base = (pts.len() / 2) as u32;
            let dx = (x1 - x0) / nx as f64;
            let dy = (y1 - y0) / ny as f64;
            for iy in 0..=ny {
                for ix in 0..=nx {
                    pts.push(x0 + ix as f64 * dx);
                    pts.push(y0 + iy as f64 * dy);
                }
            }
            let stride = (nx + 1) as u32;
            for iy in 0..ny as u32 {
                for ix in 0..nx as u32 {
                    let a = base + iy * stride + ix;
                    let b = a + 1;
                    let c = a + stride;
                    let d = c + 1;
                    cells.extend_from_slice(&[a, b, d, a, d, c]);
                    clabs.push(lab);
                    clabs.push(lab);
                }
            }
        };
        add_rect(20.0e-6, 25.0e-6, 40.0e-6, 65.0e-6, 6, 10, 10);
        add_rect(50.0e-6, 25.0e-6, 70.0e-6, 65.0e-6, 6, 10, 11);
        let mesh2 = Discretisation::new(2, pts, cells, clabs, vec![], vec![]);
        let sheets: BTreeSet<i32> = [10, 11].into_iter().collect();

        let pm = PlanarModel::from_mesh_2d(
            &mesh2,
            &sheets,
            stack,
            true,
            &femcore::planar::PlanarModelOptions { generate_box_walls: true, target_wall_panels: 256 },
        )
        .unwrap();
        let mut prob = Problem::new(Study::Electrostatic, 2).with_formulation("planar_bem");
        prob.bcs = vec![
            Bc { labels: vec![10], kind: BcKind::Terminal("a".into()) },
            Bc { labels: vec![11], kind: BcKind::Terminal("b".into()) },
        ];
        let res_wall = solve_planar_bem_with_planar_model(&pm, &prob).unwrap();
        let c_wall = CapacitanceMatrixData::of(&res_wall).unwrap().maxwell_matrix_f;

        // Exact 3D PEC box triple-image Green's function on the exact same sheet panels (0 wall panels!)
        let (lx, ly, lz) = (90.0e-6, 90.0e-6, 100.0e-6);
        let z0_box = -50.0e-6;
        let panels_2d: Vec<Panel> = pm
            .panels
            .iter()
            .filter_map(|p| {
                let v = [
                    [pm.vertices[p.verts[0]][0], pm.vertices[p.verts[0]][1]],
                    [pm.vertices[p.verts[1]][0], pm.vertices[p.verts[1]][1]],
                    [pm.vertices[p.verts[2]][0], pm.vertices[p.verts[2]][1]],
                ];
                Panel::new(v, p.sheet_label.map(|l| if l == 10 { 0 } else { 1 }), false)
            })
            .collect();
        let c0 = 1.0 / (4.0 * PI * EPS0);
        let g_box = |p: [f64; 2], q: [f64; 2]| -> f64 {
            let mut sum = 0.0;
            for ix in -6..=6 {
                for sx in [-1, 1] {
                    let qx = 2.0 * (ix as f64) * lx + (sx as f64) * q[0];
                    let dx = p[0] - qx;
                    for iy in -6..=6 {
                        for sy in [-1, 1] {
                            let qy = 2.0 * (iy as f64) * ly + (sy as f64) * q[1];
                            let dy = p[1] - qy;
                            for iz in -6..=6 {
                                for sz in [-1, 1] {
                                    if ix == 0 && iy == 0 && iz == 0 && sx == 1 && sy == 1 && sz == 1 {
                                        continue;
                                    }
                                    let qz = z0_box + 2.0 * (iz as f64) * lz + (sz as f64) * (0.0 - z0_box);
                                    let dz = 0.0 - qz;
                                    let sign = (sx * sy * sz) as f64;
                                    let r = (dx * dx + dy * dy + dz * dz).sqrt();
                                    sum += sign / r;
                                }
                            }
                        }
                    }
                }
            }
            sum
        };
        let (c_exact_img, _, _, _) =
            solve_real_elastance_system(&panels_2d, 2, 1024, HMatrix2dOptions::default(), |i, j| {
                let pi = &panels_2d[i];
                let pj = &panels_2d[j];
                let mut val = 0.0;
                let dist = (pi.center[0] - pj.center[0]).hypot(pi.center[1] - pj.center[1]);
                let h_pair = pi.radius + pj.radius;
                if i == j || dist < 4.0 * h_pair {
                    let d1 = {
                        let mut s = 0.0;
                        for q in 0..6 {
                            s += QUAD6_W[q] * triangle_potentials_at(pi.q_pts_6[q], pj.v, 0.0).0;
                        }
                        s / pj.area
                    };
                    let d2 = if i == j {
                        d1
                    } else {
                        let mut s = 0.0;
                        for q in 0..6 {
                            s += QUAD6_W[q] * triangle_potentials_at(pj.q_pts_6[q], pi.v, 0.0).0;
                        }
                        s / pi.area
                    };
                    val += 0.5 * (d1 + d2);
                } else {
                    for qa in 0..4 {
                        for qb in 0..4 {
                            let r = (pi.q_pts_4[qa][0] - pj.q_pts_4[qb][0])
                                .hypot(pi.q_pts_4[qa][1] - pj.q_pts_4[qb][1])
                                .max(1e-30);
                            val += QUAD4_W[qa] * QUAD4_W[qb] / r;
                        }
                    }
                }
                for qa in 0..4 {
                    for qb in 0..4 {
                        val += QUAD4_W[qa] * QUAD4_W[qb] * g_box(pi.q_pts_4[qa], pj.q_pts_4[qb]);
                    }
                }
                c0 * val
            })
            .unwrap();

        let rel0 = (c_wall[0][0] - c_exact_img[0][0]).abs() / c_exact_img[0][0];
        let relm = (c_wall[0][1].abs() - c_exact_img[0][1].abs()).abs() / c_exact_img[0][1].abs();
        eprintln!(
            "EXACT 3D BOX IMAGES vs WALL PANELS: wall={c_wall:?}\n exact_img={c_exact_img:?}\n rel0={:.3}%, relm={:.3}%",
            rel0 * 100.0,
            relm * 100.0
        );
        assert!(rel0 < 0.005, "wall_panels vs exact 3D box images rel0 = {:.3}%", rel0 * 100.0);
    }

    #[test]
    fn aniso_interface_kernel_isotropic_matches_wilton_within_1e12() {
        let eps1 = 1.0_f64;
        let eps2 = 11.45_f64;
        let ak = AnisoInterfaceKernel::from_tensors(
            AnisoInterfaceKernel::iso_tensor(eps1),
            AnisoInterfaceKernel::iso_tensor(eps2),
        );
        let tri = [[0.0_f64, 0.0], [30.0e-6, 0.0], [8.0e-6, 26.0e-6]];
        let area = 0.5
            * ((tri[1][0] - tri[0][0]) * (tri[2][1] - tri[0][1]) - (tri[1][1] - tri[0][1]) * (tri[2][0] - tri[0][0]));
        let c0 = 1.0 / (4.0 * PI * EPS0 * 0.5 * (eps1 + eps2));
        for x0 in [[11.0e-6, 9.0e-6], [2.0e-6, 1.5e-6], [42.0e-6, -6.0e-6], [8.0e-6, 25.9e-6]] {
            let got = ak.eval_tri_integral(x0, tri, area);
            let exact = c0 * (triangle_potentials_at(x0, tri, 0.0).0 / area);
            let rel = (got - exact).abs() / exact.abs();
            assert!(rel < 1.0e-12, "x0={x0:?}: got={got:.15e} vs exact={exact:.15e} (rel={rel:.3e})");
        }
    }
}
