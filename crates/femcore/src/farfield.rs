// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Asymptotic open/infinite far-field Robin and second-order Bayliss-Turkel (Laplace-Beltrami)
//! boundary conditions on 2D and 3D simplex meshes (including curved quadratic tetrahedra).
//!
//! * [`farfield_centroid`] computes the deterministic area/length-weighted centroid of reference
//!   conductor facets, falling back to the mesh bounding-box midpoint when no reference facets match
//!   (never returning `NaN`).
//! * [`assemble_boundary_mass_weighted`] integrates a spatially and normal-dependent scalar weight
//!   `\alpha(f, c_f, \mathbf{x}, \mathbf{n}_f)` over boundary facets in deterministic sorted facet order.
//! * [`assemble_farfield_robin`] assembles first-order asymptotic Robin (`order = 1`, 2D and 3D) and
//!   second-order symmetric 3D Laplace-Beltrami (`order = 2`) far-field boundary matrices.

use crate::fem::{assemble_parallel, facet_measure, facet_rule, shape};
use crate::fem_mixed::{eval_facet_jacobian, facet_rule_mixed};
use crate::linalg::csr::{c, RCsr as Csr, C};
use crate::mesh::cells::canonical_quad_face;
use crate::mesh::mixed::{sorted_tri_face, FacetType, MixedDiscretisation};
use crate::mesh::SimplexMesh;
use std::collections::BTreeMap;

const EPS_GEOM: f64 = 1.0e-3;
const RADIAL_PROJ_REG: f64 = 0.05;

/// Relative permittivity field passed to [`assemble_farfield_robin`].
#[derive(Clone, Copy, Debug)]
pub enum FarFieldPermittivity<'a> {
    /// Isotropic relative permittivity `eps_r[c]` per cell.
    Scalar(&'a [f64]),
    /// Anisotropic relative permittivity tensor `eps_r[c]` per cell in global wafer axes.
    Tensor(&'a [[[f64; 3]; 3]]),
}

impl<'a> FarFieldPermittivity<'a> {
    #[inline]
    fn normal_eps(&self, dim: usize, cell: usize, n_hat: [f64; 3]) -> f64 {
        let val = match self {
            FarFieldPermittivity::Scalar(s) => s.get(cell).copied().unwrap_or(1.0),
            FarFieldPermittivity::Tensor(t) => {
                if let Some(m) = t.get(cell) {
                    let mut acc = 0.0;
                    for i in 0..dim.min(3) {
                        for j in 0..dim.min(3) {
                            acc += n_hat[i] * m[i][j] * n_hat[j];
                        }
                    }
                    acc
                } else {
                    1.0
                }
            }
        };
        if val.is_finite() {
            val.max(0.0)
        } else {
            0.0
        }
    }
}

#[inline]
fn sorted2(a: u32, b: u32) -> [u32; 2] {
    if a <= b {
        [a, b]
    } else {
        [b, a]
    }
}

#[inline]
fn sorted3(a: u32, b: u32, c: u32) -> [u32; 3] {
    let mut v = [a, b, c];
    v.sort_unstable();
    v
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Deterministic facet-to-cell lookup in 2D (`[u32; 2] -> (cell_idx, opp_local_vertex)`).
fn build_edge_to_cell_2d(mesh: &SimplexMesh) -> BTreeMap<[u32; 2], (usize, usize)> {
    let mut map = BTreeMap::new();
    for c in 0..mesh.n_cells() {
        let v = mesh.cell(c);
        for &(i, j, opp) in &[(0, 1, 2), (0, 2, 1), (1, 2, 0)] {
            let key = sorted2(v[i], v[j]);
            map.entry(key).or_insert((c, opp));
        }
    }
    map
}

/// Deterministic facet-to-cell lookup in 3D (`[u32; 3] -> (cell_idx, opp_local_vertex)`).
fn build_face_to_cell_3d_local(mesh: &SimplexMesh) -> BTreeMap<[u32; 3], (usize, usize)> {
    let mut map = BTreeMap::new();
    for c in 0..mesh.n_cells() {
        let v = mesh.cell(c);
        for &(i, j, k, opp) in &[(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)] {
            let key = sorted3(v[i], v[j], v[k]);
            map.entry(key).or_insert((c, opp));
        }
    }
    map
}

/// Collects and deduplicates facet indices matching `labels`, sorted deterministically by sorted vertex key.
fn sorted_unique_facets(mesh: &SimplexMesh, labels: &[i32]) -> Vec<usize> {
    if labels.is_empty() {
        return Vec::new();
    }
    let mut keyed: Vec<([u32; 3], usize)> = Vec::new();
    for f in 0..mesh.n_facets() {
        if labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let key = if mesh.dim == 2 {
                let s = sorted2(fv[0], fv[1]);
                [s[0], s[1], u32::MAX]
            } else {
                sorted3(fv[0], fv[1], fv[2])
            };
            keyed.push((key, f));
        }
    }
    keyed.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    keyed.dedup_by_key(|x| x.0);
    keyed.into_iter().map(|(_, f)| f).collect()
}

/// Six quadratic geometry nodes `[v0, v1, v2, e01, e02, e12]` of a 3D triangle facet `f`.
fn facet_geometry_nodes_3d(mesh: &SimplexMesh, f: usize) -> [[f64; 3]; 6] {
    let fv = mesh.facet(f);
    let pt = |v: u32| -> [f64; 3] {
        let p = mesh.point(v as usize);
        [p[0], p[1], p[2]]
    };
    let (p0, p1, p2) = (pt(fv[0]), pt(fv[1]), pt(fv[2]));
    let mid = |a: u32, b: u32, pa: [f64; 3], pb: [f64; 3]| -> [f64; 3] {
        if mesh.has_curved() {
            if let Some(node) = mesh.edge_node(mesh.edge_index(a, b)) {
                return node;
            }
        }
        [
            0.5 * (pa[0] + pb[0]),
            0.5 * (pa[1] + pb[1]),
            0.5 * (pa[2] + pb[2]),
        ]
    };
    [
        p0,
        p1,
        p2,
        mid(fv[0], fv[1], p0, p1),
        mid(fv[0], fv[2], p0, p2),
        mid(fv[1], fv[2], p1, p2),
    ]
}

/// Computes the deterministic area-weighted (3D) or length-weighted (2D) centroid of all facets carrying
/// one of `labels`. Falls back to the mesh bounding-box midpoint (or `[0.0; 3]` on an empty mesh) when
/// no positive-measure facets match `labels`. Never returns `NaN` or infinity.
pub fn farfield_centroid(mesh: &SimplexMesh, labels: &[i32]) -> [f64; 3] {
    let mut sum_m = 0.0_f64;
    let mut sum_c = [0.0_f64; 3];
    for f in sorted_unique_facets(mesh, labels) {
        let m = facet_measure(mesh, f);
        if !m.is_finite() || m <= 0.0 {
            continue;
        }
        let fv = mesh.facet(f);
        let fc = if mesh.dim == 2 {
            let p0 = mesh.point(fv[0] as usize);
            let p1 = mesh.point(fv[1] as usize);
            [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]), 0.0]
        } else {
            let p0 = mesh.point(fv[0] as usize);
            let p1 = mesh.point(fv[1] as usize);
            let p2 = mesh.point(fv[2] as usize);
            [
                (p0[0] + p1[0] + p2[0]) / 3.0,
                (p0[1] + p1[1] + p2[1]) / 3.0,
                (p0[2] + p1[2] + p2[2]) / 3.0,
            ]
        };
        if fc.iter().all(|x| x.is_finite()) {
            sum_m += m;
            sum_c[0] += m * fc[0];
            sum_c[1] += m * fc[1];
            sum_c[2] += m * fc[2];
        }
    }
    if sum_m > 1.0e-30 && sum_m.is_finite() {
        let c = [sum_c[0] / sum_m, sum_c[1] / sum_m, sum_c[2] / sum_m];
        if c.iter().all(|x| x.is_finite()) {
            return c;
        }
    }
    if mesh.n_points() > 0 {
        let (lo, hi) = mesh.bbox();
        let c = [
            0.5 * (lo[0] + hi[0]),
            0.5 * (lo[1] + hi[1]),
            0.5 * (lo[2] + hi[2]),
        ];
        if c.iter().all(|x| x.is_finite()) {
            return c;
        }
    }
    [0.0, 0.0, 0.0]
}

/// Computes the total outward-facing positive measure (`\int_{f: \mathbf{r}\cdot\mathbf{n}_f > 0} dS`)
/// of all facets carrying one of `labels` with respect to expansion center `center`.
pub fn farfield_positive_measure(mesh: &SimplexMesh, labels: &[i32], center: [f64; 3]) -> f64 {
    let facets = sorted_unique_facets(mesh, labels);
    if facets.is_empty() {
        return 0.0;
    }
    if mesh.dim == 2 {
        let e2c = build_edge_to_cell_2d(mesh);
        let mut total = 0.0;
        for f in facets {
            let fv = mesh.facet(f);
            let Some(&(c_f, opp)) = e2c.get(&sorted2(fv[0], fv[1])) else {
                continue;
            };
            let p0 = mesh.point(fv[0] as usize);
            let p1 = mesh.point(fv[1] as usize);
            let po = mesh.point(mesh.cell(c_f)[opp] as usize);
            let t = [p1[0] - p0[0], p1[1] - p0[1]];
            let len = (t[0] * t[0] + t[1] * t[1]).sqrt();
            if len <= 1.0e-30 {
                continue;
            }
            let mut n_hat = [t[1] / len, -t[0] / len, 0.0];
            let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]), 0.0];
            if n_hat[0] * (mid[0] - po[0]) + n_hat[1] * (mid[1] - po[1]) < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1], 0.0];
            }
            let r = [mid[0] - center[0], mid[1] - center[1], 0.0];
            if dot3(r, n_hat) > 0.0 {
                total += len;
            }
        }
        total
    } else {
        let f2c = build_face_to_cell_3d_local(mesh);
        let mut total = 0.0;
        for f in facets {
            let fv = mesh.facet(f);
            let Some(&(c_f, opp)) = f2c.get(&sorted3(fv[0], fv[1], fv[2])) else {
                continue;
            };
            let x6 = facet_geometry_nodes_3d(mesh, f);
            let po_s = mesh.point(mesh.cell(c_f)[opp] as usize);
            let p_opp = [po_s[0], po_s[1], po_s[2]];
            let t1 = sub3(x6[1], x6[0]);
            let t2 = sub3(x6[2], x6[0]);
            let n_raw = cross3(t1, t2);
            let n_len = norm3(n_raw);
            if n_len <= 1.0e-30 {
                continue;
            }
            let mut n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
            let cen = [
                (x6[0][0] + x6[1][0] + x6[2][0]) / 3.0,
                (x6[0][1] + x6[1][1] + x6[2][1]) / 3.0,
                (x6[0][2] + x6[1][2] + x6[2][2]) / 3.0,
            ];
            if dot3(n_hat, sub3(cen, p_opp)) < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
            }
            let r = sub3(cen, center);
            if dot3(r, n_hat) > 0.0 {
                total += 0.5 * n_len;
            }
        }
        total
    }
}

/// Assembles the weighted boundary mass matrix
/// `K_{ab} = \sum_{f \in \Gamma(\text{labels})} \int_f w(f, c_f, \mathbf{x}, \mathbf{n}_f) \phi_a(\mathbf{x}) \phi_b(\mathbf{x}) \, dS`
/// over all facets carrying one of `labels`, supporting 2D segments and 3D triangles (including curved
/// quadratic tetrahedra `CurvedTet`) in deterministic sorted facet order (`NYX_THREADS` bit-identical).
pub fn assemble_boundary_mass_weighted<W>(
    mesh: &SimplexMesh,
    labels: &[i32],
    order: usize,
    weight: W,
) -> Csr
where
    W: Fn(usize, usize, [f64; 3], [f64; 3]) -> f64 + Sync,
{
    let n = mesh.n_dofs(order);
    let facets = sorted_unique_facets(mesh, labels);
    if facets.is_empty() {
        return Csr::zeros(n, n);
    }
    let fd = mesh.dim - 1;
    let rule = facet_rule(fd);
    let nq = rule.w.len();
    let nloc = if order == 1 {
        mesh.dim
    } else {
        mesh.dim + mesh.dim * (mesh.dim - 1) / 2
    };
    let shapes_order: Vec<Vec<f64>> = rule.lam.iter().map(|lam| shape(lam, order).0).collect();

    if mesh.dim == 2 {
        let e2c = build_edge_to_cell_2d(mesh);
        assemble_parallel(facets.len(), n, n, |range, coo| {
            let mut dofs = Vec::new();
            let mut ke = vec![0.0; nloc * nloc];
            for idx in range {
                let f = facets[idx];
                let fv = mesh.facet(f);
                let Some(&(c_f, opp)) = e2c.get(&sorted2(fv[0], fv[1])) else {
                    continue;
                };
                let p0 = mesh.point(fv[0] as usize);
                let p1 = mesh.point(fv[1] as usize);
                let po = mesh.point(mesh.cell(c_f)[opp] as usize);
                let t = [p1[0] - p0[0], p1[1] - p0[1]];
                let len = (t[0] * t[0] + t[1] * t[1]).sqrt();
                if len <= 1.0e-30 {
                    continue;
                }
                let mut n_hat = [t[1] / len, -t[0] / len, 0.0];
                let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
                if n_hat[0] * (mid[0] - po[0]) + n_hat[1] * (mid[1] - po[1]) < 0.0 {
                    n_hat = [-n_hat[0], -n_hat[1], 0.0];
                }
                ke.fill(0.0);
                for q in 0..nq {
                    let lam = &rule.lam[q];
                    let x_q = [
                        lam[0] * p0[0] + lam[1] * p1[0],
                        lam[0] * p0[1] + lam[1] * p1[1],
                        0.0,
                    ];
                    let w_val = weight(f, c_f, x_q, n_hat);
                    if w_val == 0.0 {
                        continue;
                    }
                    let ds = rule.w[q] * len * w_val;
                    let nv = &shapes_order[q];
                    for a in 0..nloc {
                        for b in 0..nloc {
                            ke[a * nloc + b] += ds * nv[a] * nv[b];
                        }
                    }
                }
                mesh.facet_dofs(f, order, &mut dofs);
                coo.push_block(&dofs, &dofs, &ke);
            }
        })
    } else {
        let f2c = build_face_to_cell_3d_local(mesh);
        let shapes_geom2: Vec<(Vec<f64>, Vec<f64>)> =
            rule.lam.iter().map(|lam| shape(lam, 2)).collect();
        assemble_parallel(facets.len(), n, n, |range, coo| {
            let mut dofs = Vec::new();
            let mut ke = vec![0.0; nloc * nloc];
            for idx in range {
                let f = facets[idx];
                let fv = mesh.facet(f);
                let Some(&(c_f, opp)) = f2c.get(&sorted3(fv[0], fv[1], fv[2])) else {
                    continue;
                };
                let x6 = facet_geometry_nodes_3d(mesh, f);
                let po_s = mesh.point(mesh.cell(c_f)[opp] as usize);
                let p_opp = [po_s[0], po_s[1], po_s[2]];
                ke.fill(0.0);
                for q in 0..nq {
                    let (nv2, dn2) = &shapes_geom2[q];
                    let mut x_q = [0.0; 3];
                    let mut t1 = [0.0; 3];
                    let mut t2 = [0.0; 3];
                    for a in 0..6 {
                        let d1 = dn2[a * 3 + 1] - dn2[a * 3];
                        let d2 = dn2[a * 3 + 2] - dn2[a * 3];
                        for k in 0..3 {
                            x_q[k] += nv2[a] * x6[a][k];
                            t1[k] += d1 * x6[a][k];
                            t2[k] += d2 * x6[a][k];
                        }
                    }
                    let n_raw = cross3(t1, t2);
                    let n_len = norm3(n_raw);
                    let area_elem = 0.5 * n_len;
                    if area_elem <= 1.0e-30 {
                        continue;
                    }
                    let mut n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
                    if dot3(n_hat, sub3(x_q, p_opp)) < 0.0 {
                        n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
                    }
                    let w_val = weight(f, c_f, x_q, n_hat);
                    if w_val == 0.0 {
                        continue;
                    }
                    let ds = rule.w[q] * area_elem * w_val;
                    let nv = &shapes_order[q];
                    for a in 0..nloc {
                        for b in 0..nloc {
                            ke[a * nloc + b] += ds * nv[a] * nv[b];
                        }
                    }
                }
                mesh.facet_dofs(f, order, &mut dofs);
                coo.push_block(&dofs, &dofs, &ke);
            }
        })
    }
}

/// Assembles the far-field Robin (`bc_order = 1`) or second-order symmetric Bayliss-Turkel
/// Laplace-Beltrami (`bc_order = 2` in 3D) boundary stiffness matrix `K_far` over `labels`.
///
/// * **3D Order 1:** `\alpha(\mathbf{x}) = \varepsilon_0 \varepsilon_{n,f} \frac{\gamma \max(\mathbf{r}\cdot\mathbf{n}_f, 0)}{\|\mathbf{r}\|^2}`
///   where `\varepsilon_{n,f} = \mathbf{n}_f^T \boldsymbol{\varepsilon}_r(c_f)\mathbf{n}_f`.
/// * **2D Order 1:** `\alpha(\mathbf{x}) = \varepsilon_0 \varepsilon_{n,f} \frac{\gamma}{2 R_{\text{eff}} \max(\ln(2 R_\infty / r), 1)}`
///   with `1 / R_{\text{eff}} = \max(\mathbf{r}\cdot\mathbf{n}_f, 0) / r^2` and positive domain scale `R_\infty`.
/// * **3D Order 2:** adds the symmetric Laplace-Beltrami surface stiffness
///   `\int_f \varepsilon_0 \varepsilon_{n,f} \frac{r^2}{2 \max(\mathbf{r}\cdot\mathbf{n}_f, \epsilon_{\text{geom}} r)} \nabla_\Gamma \phi_a \cdot \nabla_\Gamma \phi_b \, dS`
///   strictly where `\mathbf{r}\cdot\mathbf{n}_f > 0` (with tangential radial projection damping on tilted box faces so pure
///   monopoles `V \propto 1/r` remain exact on rectangular walls while spherical shells preserve full `\nabla_\Gamma`),
///   falling back gracefully to Order 1 on tangential faces.
#[allow(clippy::too_many_arguments)]
pub fn assemble_farfield_robin(
    mesh: &SimplexMesh,
    labels: &[i32],
    fe_order: usize,
    bc_order: usize,
    decay_power: f64,
    center: [f64; 3],
    eps0: f64,
    eps_r: FarFieldPermittivity<'_>,
) -> Csr {
    let gamma = if decay_power.is_finite() && decay_power > 0.0 {
        decay_power
    } else {
        1.0
    };
    if mesh.dim == 2 {
        let (lo, hi) = mesh.bbox();
        let r_inf = ((hi[0] - lo[0]).hypot(hi[1] - lo[1])).max(1.0e-12);
        return assemble_boundary_mass_weighted(mesh, labels, fe_order, |_f, c_f, x_q, n_hat| {
            let r_vec = [x_q[0] - center[0], x_q[1] - center[1], 0.0];
            let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1];
            let rn = dot3(r_vec, n_hat);
            if r2 <= 1.0e-30 || rn <= 0.0 {
                return 0.0;
            }
            let r = r2.sqrt();
            let r_scale = r_inf.max(r);
            let denom_ln = (2.0 * r_scale / r).ln().max(1.0);
            let inv_r_eff = rn / r2;
            let eps_nf = eps_r.normal_eps(2, c_f, n_hat);
            eps0 * eps_nf * (gamma * inv_r_eff) / (2.0 * denom_ln)
        });
    }

    if bc_order <= 1 {
        return assemble_boundary_mass_weighted(mesh, labels, fe_order, |_f, c_f, x_q, n_hat| {
            let r_vec = sub3(x_q, center);
            let r2 = dot3(r_vec, r_vec);
            let rn = dot3(r_vec, n_hat);
            if r2 <= 1.0e-30 || rn <= 0.0 {
                return 0.0;
            }
            let eps_nf = eps_r.normal_eps(3, c_f, n_hat);
            eps0 * eps_nf * (gamma * rn / r2)
        });
    }

    // 3D Order 2: Order-1 Robin mass + symmetric Laplace-Beltrami surface gradient term
    let n = mesh.n_dofs(fe_order);
    let facets = sorted_unique_facets(mesh, labels);
    if facets.is_empty() {
        return Csr::zeros(n, n);
    }
    let rule = facet_rule(2);
    let nq = rule.w.len();
    let nloc = if fe_order == 1 { 3 } else { 6 };
    let shapes_fe: Vec<(Vec<f64>, Vec<f64>)> =
        rule.lam.iter().map(|lam| shape(lam, fe_order)).collect();
    let shapes_geom2: Vec<(Vec<f64>, Vec<f64>)> =
        rule.lam.iter().map(|lam| shape(lam, 2)).collect();
    let f2c = build_face_to_cell_3d_local(mesh);

    assemble_parallel(facets.len(), n, n, |range, coo| {
        let mut dofs = Vec::new();
        let mut ke = vec![0.0; nloc * nloc];
        let mut grad_surf = vec![[0.0_f64; 3]; nloc];
        for idx in range {
            let f = facets[idx];
            let fv = mesh.facet(f);
            let Some(&(c_f, opp)) = f2c.get(&sorted3(fv[0], fv[1], fv[2])) else {
                continue;
            };
            let x6 = facet_geometry_nodes_3d(mesh, f);
            let po_s = mesh.point(mesh.cell(c_f)[opp] as usize);
            let p_opp = [po_s[0], po_s[1], po_s[2]];
            ke.fill(0.0);
            for q in 0..nq {
                let (nv2, dn2) = &shapes_geom2[q];
                let mut x_q = [0.0; 3];
                let mut t1 = [0.0; 3];
                let mut t2 = [0.0; 3];
                for a in 0..6 {
                    let d1 = dn2[a * 3 + 1] - dn2[a * 3];
                    let d2 = dn2[a * 3 + 2] - dn2[a * 3];
                    for k in 0..3 {
                        x_q[k] += nv2[a] * x6[a][k];
                        t1[k] += d1 * x6[a][k];
                        t2[k] += d2 * x6[a][k];
                    }
                }
                let n_raw = cross3(t1, t2);
                let n_len = norm3(n_raw);
                let area_elem = 0.5 * n_len;
                if area_elem <= 1.0e-30 {
                    continue;
                }
                let mut n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
                if dot3(n_hat, sub3(x_q, p_opp)) < 0.0 {
                    n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
                }
                let r_vec = sub3(x_q, center);
                let r2 = dot3(r_vec, r_vec);
                let rn = dot3(r_vec, n_hat);
                if r2 <= 1.0e-30 || rn <= 0.0 {
                    continue;
                }
                let r = r2.sqrt();
                let eps_nf = eps_r.normal_eps(3, c_f, n_hat);
                if eps_nf <= 0.0 {
                    continue;
                }
                let ds = rule.w[q] * area_elem;
                let (nv, dn) = &shapes_fe[q];

                // Order-1 Robin contribution
                let alpha = eps0 * eps_nf * (gamma * rn / r2);
                let w_mass = ds * alpha;
                for a in 0..nloc {
                    for b in 0..nloc {
                        ke[a * nloc + b] += w_mass * nv[a] * nv[b];
                    }
                }

                // Order-2 symmetric Laplace-Beltrami contribution strictly where r . n_f > eps_geom * r
                // (falling back to Order 1 on tangential faces)
                if rn > EPS_GEOM * r {
                    let g11 = dot3(t1, t1);
                    let g12 = dot3(t1, t2);
                    let g22 = dot3(t2, t2);
                    let det_g = g11 * g22 - g12 * g12;
                    if det_g > 1.0e-60 {
                        let inv_det = 1.0 / det_g;
                        let t1_contra = [
                            (g22 * t1[0] - g12 * t2[0]) * inv_det,
                            (g22 * t1[1] - g12 * t2[1]) * inv_det,
                            (g22 * t1[2] - g12 * t2[2]) * inv_det,
                        ];
                        let t2_contra = [
                            (-g12 * t1[0] + g11 * t2[0]) * inv_det,
                            (-g12 * t1[1] + g11 * t2[1]) * inv_det,
                            (-g12 * t1[2] + g11 * t2[2]) * inv_det,
                        ];
                        // Tangential projection of unit radial vector r_hat onto the facet plane:
                        // r_gamma = r_hat - (r_hat . n_hat) n_hat (zero on a spherical shell, non-zero on flat box walls)
                        let r_hat = [r_vec[0] / r, r_vec[1] / r, r_vec[2] / r];
                        let cos_th = rn / r;
                        let r_gamma = [
                            r_hat[0] - cos_th * n_hat[0],
                            r_hat[1] - cos_th * n_hat[1],
                            r_hat[2] - cos_th * n_hat[2],
                        ];
                        let rg2 = dot3(r_gamma, r_gamma);
                        let proj_scale = 1.0 / (rg2 + RADIAL_PROJ_REG * RADIAL_PROJ_REG);

                        for a in 0..nloc {
                            let dphi1 = dn[a * 3 + 1] - dn[a * 3];
                            let dphi2 = dn[a * 3 + 2] - dn[a * 3];
                            let g_raw = [
                                dphi1 * t1_contra[0] + dphi2 * t2_contra[0],
                                dphi1 * t1_contra[1] + dphi2 * t2_contra[1],
                                dphi1 * t1_contra[2] + dphi2 * t2_contra[2],
                            ];
                            let gr = dot3(g_raw, r_gamma) * proj_scale;
                            grad_surf[a] = [
                                g_raw[0] - gr * r_gamma[0],
                                g_raw[1] - gr * r_gamma[1],
                                g_raw[2] - gr * r_gamma[2],
                            ];
                        }
                        let beta = eps0 * eps_nf * r2 / (2.0 * rn.max(EPS_GEOM * r));
                        let w_lb = ds * beta;
                        for a in 0..nloc {
                            for b in 0..nloc {
                                ke[a * nloc + b] += w_lb * dot3(grad_surf[a], grad_surf[b]);
                            }
                        }
                    }
                }
            }
            mesh.facet_dofs(f, fe_order, &mut dofs);
            coo.push_block(&dofs, &dofs, &ke);
        }
    })
}

// ------------------------------------------------------------------ 3D Stratton-Chu Near-to-Far-Field Transform

/// Geometric surface element (`Tri` or `Quad` in 3D) for standalone Stratton-Chu near-to-far-field integration.
#[derive(Clone, Copy, Debug)]
pub enum StrattonChuPanel {
    /// Positively oriented 3D triangle `[v0, v1, v2]` (outward normal `(v1 - v0) x (v2 - v0)` unless `outward_origin` overrides).
    Tri([[f64; 3]; 3]),
    /// Positively oriented 3D quadrilateral `[v0, v1, v2, v3]` in cyclic order.
    Quad([[f64; 3]; 4]),
}

#[derive(Clone, Copy)]
struct SurfaceCurrentSample {
    x: [f64; 3],
    /// Area-weighted `w_q * (n_hat x E(x_q))`
    n_cross_e: [C; 3],
    /// Area-weighted `w_q * (n_hat x H(x_q))`
    n_cross_h: [C; 3],
}

#[inline]
fn cross3_real_complex(n: [f64; 3], v: [C; 3]) -> [C; 3] {
    [
        v[2] * n[1] - v[1] * n[2],
        v[0] * n[2] - v[2] * n[0],
        v[1] * n[0] - v[0] * n[1],
    ]
}

fn eval_stratton_chu_samples(
    samples: &[SurfaceCurrentSample],
    k0: f64,
    eta0: f64,
    directions: &[[f64; 3]],
) -> Vec<[C; 3]> {
    if directions.is_empty() {
        return Vec::new();
    }
    let scale = c(0.0, -k0 / (4.0 * std::f64::consts::PI)); // -i * k0 / (4 * pi)
    let eval_dir = |di: usize| -> [C; 3] {
        let d_raw = directions[di];
        let d_len = norm3(d_raw);
        if d_len <= 1.0e-30 || !d_len.is_finite() {
            return [c(0.0, 0.0); 3];
        }
        let r_hat = [d_raw[0] / d_len, d_raw[1] / d_len, d_raw[2] / d_len];
        let mut int_nxe = [c(0.0, 0.0); 3];
        let mut int_nxh = [c(0.0, 0.0); 3];
        for s in samples {
            let phase = k0 * dot3(r_hat, s.x);
            let (sin_p, cos_p) = phase.sin_cos();
            let exp_ikr = c(cos_p, sin_p);
            for k in 0..3 {
                int_nxe[k] += s.n_cross_e[k] * exp_ikr;
                int_nxh[k] += s.n_cross_h[k] * exp_ikr;
            }
        }
        let r_cross_nxh = cross3_real_complex(r_hat, int_nxh);
        let bracket = [
            int_nxe[0] - r_cross_nxh[0] * eta0,
            int_nxe[1] - r_cross_nxh[1] * eta0,
            int_nxe[2] - r_cross_nxh[2] * eta0,
        ];
        let r_cross_bracket = cross3_real_complex(r_hat, bracket);
        [
            scale * r_cross_bracket[0],
            scale * r_cross_bracket[1],
            scale * r_cross_bracket[2],
        ]
    };
    let work = directions.len().saturating_mul(samples.len().max(1));
    if crate::par::worth_parallel(work) && directions.len() > 1 {
        let chunk = (4096usize / samples.len().max(1)).max(1);
        let nchunks = directions.len().div_ceil(chunk);
        crate::par::chunk_map(nchunks, true, |ci| {
            let s = ci * chunk;
            let e = (s + chunk).min(directions.len());
            (s..e).map(&eval_dir).collect::<Vec<_>>()
        })
        .into_iter()
        .flatten()
        .collect()
    } else {
        (0..directions.len()).map(eval_dir).collect()
    }
}

/// Evaluates the 3D Stratton-Chu electric far-field radiation pattern `E_\infty(\hat{r})`
/// (defined by `E(r \hat{r}) = (exp(-i k_0 r) / r) E_\infty(\hat{r}) + O(r^{-2})` under `exp(+i \omega t)`):
///
/// `E_\infty(\hat{r}) = -(i k_0 / 4\pi) \hat{r} \times \oint_S [ (\hat{n} \times E) - \eta_0 \hat{r} \times (\hat{n} \times H) ] exp(+i k_0 \hat{r} \cdot r') dS'`
///
/// over a closed surface of 3D [`StrattonChuPanel`] triangles and/or quadrilaterals.
/// When `outward_origin` is `Some(c0)`, each panel's unit normal `\hat{n}` is oriented so `(x_q - c0) \cdot \hat{n} > 0`.
#[allow(clippy::too_many_arguments)]
pub fn stratton_chu_farfield_panels<FE, FH>(
    panels: &[StrattonChuPanel],
    outward_origin: Option<[f64; 3]>,
    quad_degree: usize,
    k0: f64,
    eta0: f64,
    directions: &[[f64; 3]],
    eval_e: FE,
    eval_h: FH,
) -> Vec<[C; 3]>
where
    FE: Fn(usize, [f64; 3], [f64; 3]) -> [C; 3],
    FH: Fn(usize, [f64; 3], [f64; 3]) -> [C; 3],
{
    let deg = quad_degree.max(2);
    let tri_rule = facet_rule_mixed(FacetType::Tri3, deg);
    let quad_rule = facet_rule_mixed(FacetType::Quad4, deg);
    let mut samples = Vec::with_capacity(panels.len() * 4);

    for (pi, panel) in panels.iter().enumerate() {
        match *panel {
            StrattonChuPanel::Tri(v) => {
                let t1 = sub3(v[1], v[0]);
                let t2 = sub3(v[2], v[0]);
                let n_raw = cross3(t1, t2);
                let n_len = norm3(n_raw);
                if n_len <= 1.0e-30 {
                    continue;
                }
                let mut n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
                if let Some(c0) = outward_origin {
                    let cen = [
                        (v[0][0] + v[1][0] + v[2][0]) / 3.0,
                        (v[0][1] + v[1][1] + v[2][1]) / 3.0,
                        (v[0][2] + v[1][2] + v[2][2]) / 3.0,
                    ];
                    if dot3(sub3(cen, c0), n_hat) < 0.0 {
                        n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
                    }
                }
                // `tri_rule.w` sums to 0.5 (`meas(ref_tri)`), and `|t1 x t2| = 2 * area` => `dS = w_q * n_len`.
                for (xi, &wq) in tri_rule.pts.iter().zip(&tri_rule.w) {
                    let l0 = 1.0 - xi[0] - xi[1];
                    let x_q = [
                        l0 * v[0][0] + xi[0] * v[1][0] + xi[1] * v[2][0],
                        l0 * v[0][1] + xi[0] * v[1][1] + xi[1] * v[2][1],
                        l0 * v[0][2] + xi[0] * v[1][2] + xi[1] * v[2][2],
                    ];
                    let ds = wq * n_len;
                    let e_q = eval_e(pi, x_q, n_hat);
                    let h_q = eval_h(pi, x_q, n_hat);
                    let nxe = cross3_real_complex(n_hat, e_q);
                    let nxh = cross3_real_complex(n_hat, h_q);
                    samples.push(SurfaceCurrentSample {
                        x: x_q,
                        n_cross_e: [nxe[0] * ds, nxe[1] * ds, nxe[2] * ds],
                        n_cross_h: [nxh[0] * ds, nxh[1] * ds, nxh[2] * ds],
                    });
                }
            }
            StrattonChuPanel::Quad(v) => {
                for (xi, &wq) in quad_rule.pts.iter().zip(&quad_rule.w) {
                    let (u, eta) = (xi[0], xi[1]);
                    let l_u = [0.5 * (1.0 - u), 0.5 * (1.0 + u)];
                    let l_v = [0.5 * (1.0 - eta), 0.5 * (1.0 + eta)];
                    let n4 = [
                        l_u[0] * l_v[0],
                        l_u[1] * l_v[0],
                        l_u[1] * l_v[1],
                        l_u[0] * l_v[1],
                    ];
                    let dn_u = [-0.5 * l_v[0], 0.5 * l_v[0], 0.5 * l_v[1], -0.5 * l_v[1]];
                    let dn_v = [-0.5 * l_u[0], -0.5 * l_u[1], 0.5 * l_u[1], 0.5 * l_u[0]];
                    let (mut x_q, mut tu, mut tv) = ([0.0; 3], [0.0; 3], [0.0; 3]);
                    for a in 0..4 {
                        for k in 0..3 {
                            x_q[k] += n4[a] * v[a][k];
                            tu[k] += dn_u[a] * v[a][k];
                            tv[k] += dn_v[a] * v[a][k];
                        }
                    }
                    let n_raw = cross3(tu, tv);
                    let jac_surf = norm3(n_raw);
                    if jac_surf <= 1.0e-30 {
                        continue;
                    }
                    let mut n_hat = [
                        n_raw[0] / jac_surf,
                        n_raw[1] / jac_surf,
                        n_raw[2] / jac_surf,
                    ];
                    if let Some(c0) = outward_origin {
                        if dot3(sub3(x_q, c0), n_hat) < 0.0 {
                            n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
                        }
                    }
                    let ds = wq * jac_surf;
                    let e_q = eval_e(pi, x_q, n_hat);
                    let h_q = eval_h(pi, x_q, n_hat);
                    let nxe = cross3_real_complex(n_hat, e_q);
                    let nxh = cross3_real_complex(n_hat, h_q);
                    samples.push(SurfaceCurrentSample {
                        x: x_q,
                        n_cross_e: [nxe[0] * ds, nxe[1] * ds, nxe[2] * ds],
                        n_cross_h: [nxh[0] * ds, nxh[1] * ds, nxh[2] * ds],
                    });
                }
            }
        }
    }

    eval_stratton_chu_samples(&samples, k0, eta0, directions)
}

/// Evaluates the 3D Stratton-Chu far-field radiation pattern `E_\infty(\hat{r})` over labelled
/// `Tri3` and `Quad4` facets (straight or curved) of a 3D [`MixedDiscretisation`].
///
/// When `outward_origin` is `Some(c0)`, facet normals point away from `c0` (`(x_q - c0) \cdot \hat{n} > 0`);
/// when `None`, exterior boundary facets point outward from their owning cell and interior sheet/Huygens
/// facets point away from the surface's geometric centroid.
#[allow(clippy::too_many_arguments)]
pub fn stratton_chu_farfield_mixed<FE, FH>(
    mesh: &MixedDiscretisation,
    labels: &[i32],
    outward_origin: Option<[f64; 3]>,
    quad_degree: usize,
    k0: f64,
    eta0: f64,
    directions: &[[f64; 3]],
    eval_e: FE,
    eval_h: FH,
) -> Vec<[C; 3]>
where
    FE: Fn(usize, [f64; 3], [f64; 3]) -> [C; 3],
    FH: Fn(usize, [f64; 3], [f64; 3]) -> [C; 3],
{
    assert_eq!(
        mesh.dim, 3,
        "Stratton-Chu surface integral requires a 3D mesh"
    );
    if labels.is_empty() || directions.is_empty() {
        return vec![[c(0.0, 0.0); 3]; directions.len()];
    }

    // Collect and deterministically sort matching `Tri3` and `Quad4` facets.
    let mut facets: Vec<([u32; 4], usize)> = Vec::new();
    for f in 0..mesh.n_facets() {
        if labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let key = match mesh.facet_type(f) {
                FacetType::Tri3 => {
                    let s = sorted_tri_face([fv[0], fv[1], fv[2]]);
                    [s[0], s[1], s[2], u32::MAX]
                }
                FacetType::Quad4 => canonical_quad_face([fv[0], fv[1], fv[2], fv[3]]),
                FacetType::Edge2 => continue,
            };
            facets.push((key, f));
        }
    }
    facets.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    facets.dedup_by_key(|x| x.0);
    if facets.is_empty() {
        return vec![[c(0.0, 0.0); 3]; directions.len()];
    }

    // Map global tri/quad face IDs to an owning cell centroid when `outward_origin` is `None`.
    let (tri_owner_cen, quad_owner_cen, fallback_cen) = if outward_origin.is_none() {
        let mut tri_cen = vec![None::<[f64; 3]>; mesh.n_tri_faces()];
        let mut quad_cen = vec![None::<[f64; 3]>; mesh.n_quad_faces()];
        for c_idx in 0..mesh.n_cells() {
            let vs = mesh.cell(c_idx);
            let mut cen = [0.0; 3];
            for &v in vs {
                let p = mesh.point3(v as usize);
                for k in 0..3 {
                    cen[k] += p[k] / (vs.len() as f64);
                }
            }
            for &tf in mesh.cell_tri_face_ids(c_idx) {
                tri_cen[tf as usize].get_or_insert(cen);
            }
            for &qf in mesh.cell_quad_face_ids(c_idx) {
                quad_cen[qf as usize].get_or_insert(cen);
            }
        }
        let mut sum = [0.0; 3];
        let mut cnt = 0usize;
        for &(_, f) in &facets {
            for &v in mesh.facet(f) {
                let p = mesh.point3(v as usize);
                for k in 0..3 {
                    sum[k] += p[k];
                }
                cnt += 1;
            }
        }
        let fb = if cnt > 0 {
            [
                sum[0] / cnt as f64,
                sum[1] / cnt as f64,
                sum[2] / cnt as f64,
            ]
        } else {
            [0.0; 3]
        };
        (tri_cen, quad_cen, fb)
    } else {
        (Vec::new(), Vec::new(), [0.0; 3])
    };

    let deg = quad_degree.max(if mesh.has_curved() { 6 } else { 4 });
    let tri_rule = facet_rule_mixed(FacetType::Tri3, deg);
    let quad_rule = facet_rule_mixed(FacetType::Quad4, deg);
    let mut samples = Vec::with_capacity(facets.len() * 6);

    for &(_, f) in &facets {
        let ft = mesh.facet_type(f);
        let fv = mesh.facet(f);
        let ref_inside = outward_origin.unwrap_or_else(|| {
            if mesh.exterior_facets[f] {
                match ft {
                    FacetType::Tri3 => mesh
                        .tri_face_index([fv[0], fv[1], fv[2]])
                        .and_then(|id| tri_owner_cen[id])
                        .unwrap_or(fallback_cen),
                    FacetType::Quad4 => mesh
                        .quad_face_index([fv[0], fv[1], fv[2], fv[3]])
                        .and_then(|id| quad_owner_cen[id])
                        .unwrap_or(fallback_cen),
                    FacetType::Edge2 => fallback_cen,
                }
            } else {
                fallback_cen
            }
        });
        let rule = match ft {
            FacetType::Tri3 => &tri_rule,
            FacetType::Quad4 => &quad_rule,
            FacetType::Edge2 => continue,
        };
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_jac, mut n_hat) = eval_facet_jacobian(mesh, f, xi);
            if ds_jac <= 1.0e-30 {
                continue;
            }
            if dot3(sub3(x_q, ref_inside), n_hat) < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
            }
            let ds = wq * ds_jac;
            let e_q = eval_e(f, x_q, n_hat);
            let h_q = eval_h(f, x_q, n_hat);
            let nxe = cross3_real_complex(n_hat, e_q);
            let nxh = cross3_real_complex(n_hat, h_q);
            samples.push(SurfaceCurrentSample {
                x: x_q,
                n_cross_e: [nxe[0] * ds, nxe[1] * ds, nxe[2] * ds],
                n_cross_h: [nxh[0] * ds, nxh[1] * ds, nxh[2] * ds],
            });
        }
    }

    eval_stratton_chu_samples(&samples, k0, eta0, directions)
}

/// Evaluates the 3D Stratton-Chu far-field radiation pattern `E_\infty(\hat{r})` over labelled
/// triangular facets (straight or curved) of a 3D [`SimplexMesh`].
#[allow(clippy::too_many_arguments)]
pub fn stratton_chu_farfield_simplex<FE, FH>(
    mesh: &SimplexMesh,
    labels: &[i32],
    outward_origin: Option<[f64; 3]>,
    k0: f64,
    eta0: f64,
    directions: &[[f64; 3]],
    eval_e: FE,
    eval_h: FH,
) -> Vec<[C; 3]>
where
    FE: Fn(usize, [f64; 3], [f64; 3]) -> [C; 3],
    FH: Fn(usize, [f64; 3], [f64; 3]) -> [C; 3],
{
    assert_eq!(
        mesh.dim, 3,
        "Stratton-Chu surface integral requires a 3D mesh"
    );
    let facets = sorted_unique_facets(mesh, labels);
    if facets.is_empty() || directions.is_empty() {
        return vec![[c(0.0, 0.0); 3]; directions.len()];
    }
    let rule = facet_rule(2);
    let shapes_geom2: Vec<(Vec<f64>, Vec<f64>)> =
        rule.lam.iter().map(|lam| shape(lam, 2)).collect();
    let f2c = build_face_to_cell_3d_local(mesh);
    let mut samples = Vec::with_capacity(facets.len() * rule.w.len());

    for f in facets {
        let fv = mesh.facet(f);
        let Some(&(c_f, opp)) = f2c.get(&sorted3(fv[0], fv[1], fv[2])) else {
            continue;
        };
        let x6 = facet_geometry_nodes_3d(mesh, f);
        let ref_pt = outward_origin.unwrap_or_else(|| {
            let po_s = mesh.point(mesh.cell(c_f)[opp] as usize);
            [po_s[0], po_s[1], po_s[2]]
        });
        for q in 0..rule.w.len() {
            let (nv2, dn2) = &shapes_geom2[q];
            let (mut x_q, mut t1, mut t2) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            for a in 0..6 {
                let d1 = dn2[a * 3 + 1] - dn2[a * 3];
                let d2 = dn2[a * 3 + 2] - dn2[a * 3];
                for k in 0..3 {
                    x_q[k] += nv2[a] * x6[a][k];
                    t1[k] += d1 * x6[a][k];
                    t2[k] += d2 * x6[a][k];
                }
            }
            let n_raw = cross3(t1, t2);
            let n_len = norm3(n_raw);
            let area_elem = 0.5 * n_len;
            if area_elem <= 1.0e-30 {
                continue;
            }
            let mut n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
            if dot3(n_hat, sub3(x_q, ref_pt)) < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
            }
            let ds = rule.w[q] * area_elem;
            let e_q = eval_e(f, x_q, n_hat);
            let h_q = eval_h(f, x_q, n_hat);
            let nxe = cross3_real_complex(n_hat, e_q);
            let nxh = cross3_real_complex(n_hat, h_q);
            samples.push(SurfaceCurrentSample {
                x: x_q,
                n_cross_e: [nxe[0] * ds, nxe[1] * ds, nxe[2] * ds],
                n_cross_h: [nxh[0] * ds, nxh[1] * ds, nxh[2] * ds],
            });
        }
    }

    eval_stratton_chu_samples(&samples, k0, eta0, directions)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::geomdrive::block;

    #[test]
    fn centroid_is_finite_and_symmetric_on_block() {
        let m = block(2.0, 2.0, 2.0, 0.7, 3).unwrap().mesh;
        let all_labs = m.boundary_labels();
        let c = farfield_centroid(&m, &all_labs);
        assert!(
            (c[0] - 1.0).abs() < 1e-12 && (c[1] - 1.0).abs() < 1e-12 && (c[2] - 1.0).abs() < 1e-12,
            "c = {c:?}"
        );
        // Empty label slice falls back to bbox midpoint, never NaN
        let c_empty = farfield_centroid(&m, &[]);
        assert!(c_empty.iter().all(|x| x.is_finite()));
        assert!((c_empty[0] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn farfield_robin_order1_and_order2_are_symmetric_and_spd_on_constants() {
        let m = block(2.0, 2.0, 2.0, 0.7, 3).unwrap().mesh;
        let all_labs = m.boundary_labels();
        let center = [1.0, 1.0, 1.0];
        let eps = vec![1.0; m.n_cells()];
        let k1 = assemble_farfield_robin(
            &m,
            &all_labs,
            2,
            1,
            1.0,
            center,
            1.0,
            FarFieldPermittivity::Scalar(&eps),
        );
        let k2 = assemble_farfield_robin(
            &m,
            &all_labs,
            2,
            2,
            1.0,
            center,
            1.0,
            FarFieldPermittivity::Scalar(&eps),
        );
        let n = m.n_dofs(2);
        let ones = vec![1.0; n];
        let e1: f64 = k1.matvec(&ones).iter().sum();
        let e2: f64 = k2.matvec(&ones).iter().sum();
        assert!(
            e1 > 15.0 && e1 < 16.0,
            "expected positive cube Robin integral ~15.35, got e1 = {e1}"
        );
        // Order-2 Laplace-Beltrami vanishes on constant vectors so 1^T K2 1 == 1^T K1 1 to machine precision
        assert!((e2 - e1).abs() < 1e-12, "e1 = {e1}, e2 = {e2}");
    }

    #[test]
    fn stratton_chu_recovers_exact_hertzian_dipole_farfield_from_mixed_tri_quad_nearfield_surface()
    {
        use crate::mesh::cells::{CellMesh, CellType};

        // Full near + intermediate + far fields `(E, H)` of a z-directed Hertzian dipole (`I * l = 1`)
        // at the origin under `exp(+i * omega * t)`:
        let k0 = 2.0 * std::f64::consts::PI; // lambda = 1.0 m
        let eta0 = 376.730_313_668_f64;
        let dipole_eh = |x: [f64; 3]| -> ([C; 3], [C; 3]) {
            let r2 = dot3(x, x);
            let r = r2.sqrt();
            let r_hat = [x[0] / r, x[1] / r, x[2] / r];
            let rho = x[0].hypot(x[1]);
            let cos_th = x[2] / r;
            let sin_th = rho / r;
            let (theta_hat, phi_hat) = if rho > 1e-14 {
                (
                    [cos_th * x[0] / rho, cos_th * x[1] / rho, -sin_th],
                    [-x[1] / rho, x[0] / rho, 0.0],
                )
            } else {
                ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
            };
            let kr = k0 * r;
            let (s_kr, c_kr) = (-kr).sin_cos();
            let exp_m_ikr = c(c_kr, s_kr);
            let inv_ikr = c(0.0, -1.0 / kr);
            let inv_4pir = 1.0 / (4.0 * std::f64::consts::PI * r);

            // H_\phi = (i k / 4\pi r) sin\theta (1 + 1/(i k r)) exp(-i k r)
            let h_phi = c(0.0, k0 * sin_th * inv_4pir) * (c(1.0, 0.0) + inv_ikr) * exp_m_ikr;
            // E_r = (\eta cos\theta / 2\pi) (1/r^2 + 1/(i k r^3)) exp(-i k r)
            let e_r = (eta0 * cos_th / (2.0 * std::f64::consts::PI * r2))
                * (c(1.0, 0.0) + inv_ikr)
                * exp_m_ikr;
            // E_\theta = (i k \eta sin\theta / 4\pi r) (1 + 1/(i k r) - 1/(k r)^2) exp(-i k r)
            let e_th = c(0.0, k0 * eta0 * sin_th * inv_4pir)
                * (c(1.0 - 1.0 / (kr * kr), 0.0) + inv_ikr)
                * exp_m_ikr;

            let e = [
                e_r * r_hat[0] + e_th * theta_hat[0],
                e_r * r_hat[1] + e_th * theta_hat[1],
                e_r * r_hat[2] + e_th * theta_hat[2],
            ];
            let h = [h_phi * phi_hat[0], h_phi * phi_hat[1], h_phi * phi_hat[2]];
            (e, h)
        };

        // Build a closed near-field surface `[-0.75, 0.75]^3` in a `MixedDiscretisation`
        // that mixes BOTH `Quad4` (Hex faces) AND `Tri3` (Prism triangular endcaps) facets!
        let a = 0.75_f64;
        let n = 6usize;
        let mut cm = CellMesh::<3>::new();
        let idx = |ix: usize, iy: usize, iz: usize| -> u32 {
            ((iz * (n + 1) + iy) * (n + 1) + ix) as u32
        };
        for iz in 0..=n {
            let z = -a + 2.0 * a * (iz as f64) / (n as f64);
            for iy in 0..=n {
                let y = -a + 2.0 * a * (iy as f64) / (n as f64);
                for ix in 0..=n {
                    let x = -a + 2.0 * a * (ix as f64) / (n as f64);
                    cm.points.push([x, y, z]);
                }
            }
        }
        for iz in 0..n {
            for iy in 0..n {
                for ix in 0..n {
                    let v000 = idx(ix, iy, iz);
                    let v100 = idx(ix + 1, iy, iz);
                    let v110 = idx(ix + 1, iy + 1, iz);
                    let v010 = idx(ix, iy + 1, iz);
                    let v001 = idx(ix, iy, iz + 1);
                    let v101 = idx(ix + 1, iy, iz + 1);
                    let v111 = idx(ix + 1, iy + 1, iz + 1);
                    let v011 = idx(ix, iy + 1, iz + 1);
                    // Last `x` slice (`ix == n - 1`) uses Prisms so the mesh is 100% conforming across
                    // every internal Hex-Prism (`Quad4`) and Prism-Prism (`Quad4`/`Tri3`) interface while
                    // the closed outer boundary mixes BOTH `Tri3` (`z = +/-a`) and `Quad4` facets!
                    if ix == n - 1 {
                        cm.push_cell(CellType::Prism, &[v000, v100, v110, v001, v101, v111], 1);
                        cm.push_cell(CellType::Prism, &[v000, v110, v010, v001, v111, v011], 1);
                    } else {
                        cm.push_cell(
                            CellType::Hex,
                            &[v000, v100, v110, v010, v001, v101, v111, v011],
                            1,
                        );
                    }
                }
            }
        }
        for f in cm.boundary_faces_ordered() {
            cm.push_facet(&f, 1);
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        assert!(
            md.facet_types.contains(&FacetType::Quad4) && md.facet_types.contains(&FacetType::Tri3)
        );

        // Probe angles: axial pole (theta=0, exact null), 30 deg, 60 deg, equator (90 deg at two azimuths), 135 deg
        let dirs: Vec<[f64; 3]> = vec![
            [0.0, 0.0, 1.0],
            [
                0.5 * 0.8_f64.cos(),
                0.5 * 0.8_f64.sin(),
                3.0_f64.sqrt() / 2.0,
            ],
            [
                (3.0_f64.sqrt() / 2.0) * 1.7_f64.cos(),
                (3.0_f64.sqrt() / 2.0) * 1.7_f64.sin(),
                0.5,
            ],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5_f64.sqrt(), 0.0, -0.5_f64.sqrt()],
        ];

        let e_inf = stratton_chu_farfield_mixed(
            &md,
            &[1],
            None,
            8,
            k0,
            eta0,
            &dirs,
            |_f, x, _n| dipole_eh(x).0,
            |_f, x, _n| dipole_eh(x).1,
        );

        let peak_amp = k0 * eta0 / (4.0 * std::f64::consts::PI);
        for (di, &d) in dirs.iter().enumerate() {
            let r = norm3(d);
            let r_hat = [d[0] / r, d[1] / r, d[2] / r];
            let rho = r_hat[0].hypot(r_hat[1]);
            let sin_th = rho;
            let cos_th = r_hat[2];
            let theta_hat = if rho > 1e-14 {
                [cos_th * r_hat[0] / rho, cos_th * r_hat[1] / rho, -sin_th]
            } else {
                [1.0, 0.0, 0.0]
            };
            // Exact analytical E_\infty(\hat{r}) = (i * k0 * eta0 * sin(theta) / 4*pi) * theta_hat
            let amp = c(0.0, peak_amp * sin_th);
            let want = [amp * theta_hat[0], amp * theta_hat[1], amp * theta_hat[2]];
            let got = e_inf[di];
            let err = ((got[0] - want[0]).norm().powi(2)
                + (got[1] - want[1]).norm().powi(2)
                + (got[2] - want[2]).norm().powi(2))
            .sqrt();
            assert!(
                err < 1e-6 * peak_amp,
                "dir {di} ({r_hat:?}): Stratton-Chu E_inf {got:?} vs exact {want:?} (rel err {:e})",
                err / peak_amp
            );
            // Far-field must also be strictly transverse (`r_hat . E_inf == 0`):
            let radial = got[0] * r_hat[0] + got[1] * r_hat[1] + got[2] * r_hat[2];
            assert!(radial.norm() < 1e-13 * peak_amp);
        }

        // Also verify `stratton_chu_farfield_panels` directly on the extracted mixed Tri + Quad panels!
        let panels: Vec<StrattonChuPanel> = (0..md.n_facets())
            .map(|f| {
                let fv = md.facet(f);
                match md.facet_type(f) {
                    FacetType::Tri3 => StrattonChuPanel::Tri([
                        md.point3(fv[0] as usize),
                        md.point3(fv[1] as usize),
                        md.point3(fv[2] as usize),
                    ]),
                    FacetType::Quad4 => StrattonChuPanel::Quad([
                        md.point3(fv[0] as usize),
                        md.point3(fv[1] as usize),
                        md.point3(fv[2] as usize),
                        md.point3(fv[3] as usize),
                    ]),
                    FacetType::Edge2 => unreachable!(),
                }
            })
            .collect();
        let e_panels = stratton_chu_farfield_panels(
            &panels,
            Some([0.0, 0.0, 0.0]),
            8,
            k0,
            eta0,
            &dirs,
            |_p, x, _n| dipole_eh(x).0,
            |_p, x, _n| dipole_eh(x).1,
        );
        for (a_v, b_v) in e_inf.iter().zip(&e_panels) {
            for k in 0..3 {
                assert!((a_v[k] - b_v[k]).norm() < 1e-12 * peak_amp);
            }
        }
    }
}
