// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Mixed-cell (Quad, Prism, Hex) Laplace, source, boundary, far-field Robin, IE Robin, and gradient projection assemblers.

use super::{axi_weight, build_facet_to_cell_mixed, cross3, dot3, norm3, sub3, ResolvedIeDomain};
use femcore::farfield::FarFieldPermittivity;
use femcore::fem::assemble_parallel;
use femcore::fem_mixed::{
    assemble_mass_mixed as core_assemble_mass_mixed, eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed,
    lagrange_ref_nodes, lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::linalg::csr::{Coo, RCsr as Csr};
use femcore::material::M3;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{FacetType, MixedDiscretisation, QUAD_EDGES};
use std::collections::BTreeMap;

const EPS_GEOM: f64 = 1.0e-3;
const RADIAL_PROJ_REG: f64 = 0.05;

/// Validates every curved `Tet` cell in `mesh` at order-8 volume Gauss points, returning an
/// error if any curved `Tet10` has a degenerate base or inverted/zero Jacobian determinant (`G2a-2`).
pub(crate) fn validate_curved_tets_mixed(mesh: &MixedDiscretisation) -> Result<(), String> {
    if !mesh.has_curved() {
        return Ok(());
    }
    let qrule = quad_rule_mixed(CellType::Tet, 8);
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for c in 0..mesh.n_cells() {
        if mesh.cell_type(c) != CellType::Tet {
            continue;
        }
        let iso = IsoparametricCell::from_mesh(mesh, c);
        if !iso.curved {
            continue;
        }
        let straight = IsoparametricCell {
            cell_type: CellType::Tet,
            geom_space: LagrangeSpace::Order1,
            curved: false,
            nodes: iso.nodes[..4].to_vec(),
            ho: None,
        };
        let det_straight = straight.eval_into(&[0.25, 0.25, 0.25], &mut sn, &mut sdn).det;
        if !(det_straight.is_finite() && det_straight.abs() > 1e-300) {
            return Err(format!(
                "curved tetrahedron {c} has degenerate straight base determinant ({det_straight:.3e})"
            ));
        }
        for (q, xi) in qrule.pts.iter().enumerate() {
            let det = iso.eval_into(xi, &mut sn, &mut sdn).det;
            if !(det.is_finite() && det * det_straight > 0.0) {
                return Err(format!(
                    "curved tetrahedron {c} has non-positive or inverted Jacobian determinant at Gauss point {q} (det = {det:.3e}, det_straight = {det_straight:.3e})"
                ));
            }
        }
    }
    Ok(())
}

/// Assembles scalar Laplace stiffness `K_{ab} = \int (\mathbf{J}_{IE}^{-T}\nabla\phi_a)^T \mathbf{K}_c (\mathbf{J}_{IE}^{-T}\nabla\phi_b) |\det\mathbf{J}_{IE}| dV`
/// over a [`MixedDiscretisation`].
pub(crate) fn assemble_laplace_ie_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    coeff: &[f64],
    tensor: Option<&[M3]>,
    ie_map: &BTreeMap<i32, ResolvedIeDomain>,
) -> Csr {
    assemble_laplace_ie_mixed_weighted(mesh, dof_map, coeff, tensor, ie_map, false)
}

/// Axisymmetric-aware variant of [`assemble_laplace_ie_mixed`] (scales measures by `2 * PI * r` when `axisymmetric == true`).
pub(crate) fn assemble_laplace_ie_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    coeff: &[f64],
    tensor: Option<&[M3]>,
    ie_map: &BTreeMap<i32, ResolvedIeDomain>,
    axisymmetric: bool,
) -> Csr {
    let d = mesh.dim;
    let n = dof_map.n_dofs;
    let base_deg = 2 * dof_map.space.order();

    assemble_parallel(mesh.n_cells(), n, n, |range, coo| {
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut grads: Vec<[f64; 3]> = Vec::new();
        let mut ke = Vec::new();

        for c in range {
            let ct = mesh.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let ie_opt = ie_map.get(&mesh.cell_labels[c]);
            let deg = if ie_opt.is_some() || iso.curved || axisymmetric { (base_deg + 4).max(8) } else { base_deg };
            let rule = quad_rule_mixed(ct, deg);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            ke.clear();
            ke.resize(nloc * nloc, 0.0);

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                grads.clear();

                let mut weight = wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric);
                if let Some(ie) = ie_opt {
                    let jac_ie = ie.eval_cell_jacobian(&iso, &jac_k, &sn, &sdn, d);
                    weight *= jac_ie.det.re.abs();
                    for a in 0..nloc {
                        let gp = jac_k.map_grad(dxi[a]);
                        let mut gt = [0.0; 3];
                        for i in 0..d {
                            let mut s = 0.0;
                            for m in 0..d {
                                s += jac_ie.j_inv[m][i].re * gp[m];
                            }
                            gt[i] = s;
                        }
                        grads.push(gt);
                    }
                } else {
                    for a in 0..nloc {
                        grads.push(jac_k.map_grad(dxi[a]));
                    }
                }

                if let Some(kt) = tensor {
                    let kc = &kt[c];
                    for a in 0..nloc {
                        let mut kg = [0.0; 3];
                        for i in 0..d {
                            for j in 0..d {
                                kg[i] += kc[i][j] * grads[a][j];
                            }
                        }
                        for b in 0..nloc {
                            let mut dot = 0.0;
                            for i in 0..d {
                                dot += kg[i] * grads[b][i];
                            }
                            ke[a * nloc + b] += weight * dot;
                        }
                    }
                } else {
                    let w_cf = weight * coeff[c];
                    for a in 0..nloc {
                        for b in 0..nloc {
                            let mut dot = 0.0;
                            for k in 0..d {
                                dot += grads[a][k] * grads[b][k];
                            }
                            ke[a * nloc + b] += w_cf * dot;
                        }
                    }
                }
            }
            coo.push_block(dofs, dofs, &ke);
        }
    })
}

/// Assembles scalar mass matrix `M_{ab} = \int_\Omega coeff(c) \phi_a \phi_b w dV`, where `w = 2 * PI * r`
/// when `axisymmetric == true` and `1.0` otherwise.
pub(crate) fn assemble_mass_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    coeff: &[f64],
    axisymmetric: bool,
) -> Csr {
    if !axisymmetric {
        return core_assemble_mass_mixed(mesh, dof_map, coeff);
    }
    let n = dof_map.n_dofs;
    let base_deg = 2 * dof_map.space.order();
    assemble_parallel(mesh.n_cells(), n, n, |range, coo| {
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut me = Vec::new();
        for c in range {
            let mc = coeff[c];
            if mc == 0.0 {
                continue;
            }
            let ct = mesh.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let deg = (base_deg + 4).max(8);
            let rule = quad_rule_mixed(ct, deg);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            me.clear();
            me.resize(nloc * nloc, 0.0);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                let w = wq * jac_k.det.abs() * mc * axi_weight(jac_k.x, true);
                for a in 0..nloc {
                    for b in 0..nloc {
                        me[a * nloc + b] += w * vals[a] * vals[b];
                    }
                }
            }
            coo.push_block(dofs, dofs, &me);
        }
    })
}

/// Assembles volumetric source vector `f_a = \int_\Omega source(c) \phi_a w dV` over a [`MixedDiscretisation`]
/// (`w = 2 * PI * r` when `axisymmetric == true`).
pub(crate) fn assemble_source_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    source: &[f64],
    axisymmetric: bool,
) -> Vec<f64> {
    let n = dof_map.n_dofs;
    let base_deg = 2 * dof_map.space.order();
    let mut f = vec![0.0; n];
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    for c in 0..mesh.n_cells() {
        let sc = source[c];
        if sc == 0.0 {
            continue;
        }
        let ct = mesh.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        let deg = if iso.curved || axisymmetric { (base_deg + 4).max(8) } else { base_deg };
        let rule = quad_rule_mixed(ct, deg);
        let dofs = dof_map.cell_dofs(c);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
            let w = wq * jac_k.det.abs() * sc * axi_weight(jac_k.x, axisymmetric);
            for (a, &gd) in dofs.iter().enumerate() {
                f[gd] += w * vals[a];
            }
        }
    }
    f
}

/// Assembles boundary load `f_a = \int_{\Gamma(labels)} value * \phi_a dS` over facets of a [`MixedDiscretisation`].
pub(crate) fn assemble_boundary_load_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    value: f64,
) -> Vec<f64> {
    assemble_boundary_load_mixed_weighted(mesh, dof_map, labels, value, false)
}

/// Axisymmetric-aware variant of [`assemble_boundary_load_mixed`].
pub(crate) fn assemble_boundary_load_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    value: f64,
    axisymmetric: bool,
) -> Vec<f64> {
    let mut out = vec![0.0; dof_map.n_dofs];
    if value == 0.0 || labels.is_empty() {
        return out;
    }
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut dofs = Vec::new();
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, _n_hat) = eval_facet_jacobian(mesh, f, xi);
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            let w = wq * ds_factor * value * axi_weight(x_q, axisymmetric);
            for (a, &gd) in dofs.iter().enumerate() {
                out[gd] += w * nv[a];
            }
        }
    }
    out
}

/// Integrates constant `value` over facets matching `labels`: `\int_{\Gamma(labels)} value * w dS`.
pub(crate) fn integrate_boundary_scalar_mixed(
    mesh: &MixedDiscretisation,
    labels: &[i32],
    value: f64,
    axisymmetric: bool,
) -> f64 {
    if value == 0.0 || labels.is_empty() {
        return 0.0;
    }
    let deg = if axisymmetric || mesh.has_curved() { 8 } else { 4 };
    let mut total = 0.0;
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, _) = eval_facet_jacobian(mesh, f, xi);
            total += wq * ds_factor * value * axi_weight(x_q, axisymmetric);
        }
    }
    total
}

/// Assembles boundary mass matrix `M_{ab} = \int_{\Gamma(labels)} coeff * \phi_a \phi_b dS` over facets of a [`MixedDiscretisation`].
pub(crate) fn assemble_boundary_mass_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    coeff: f64,
) -> Csr {
    assemble_boundary_mass_mixed_weighted(mesh, dof_map, labels, coeff, false)
}

/// Axisymmetric-aware variant of [`assemble_boundary_mass_mixed`].
pub(crate) fn assemble_boundary_mass_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    coeff: f64,
    axisymmetric: bool,
) -> Csr {
    let n = dof_map.n_dofs;
    if coeff == 0.0 || labels.is_empty() {
        return Csr::zeros(n, n);
    }
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut coo = Coo::new(n, n);
    let mut dofs = Vec::new();
    let mut ke = Vec::new();
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        let nloc = dofs.len();
        ke.clear();
        ke.resize(nloc * nloc, 0.0);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, _n_hat) = eval_facet_jacobian(mesh, f, xi);
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            let w = wq * ds_factor * coeff * axi_weight(x_q, axisymmetric);
            for a in 0..nloc {
                for b in 0..nloc {
                    ke[a * nloc + b] += w * nv[a] * nv[b];
                }
            }
        }
        coo.push_block(&dofs, &dofs, &ke);
    }
    coo.to_csr()
}

/// Total boundary measure (length in 2D, area in 3D) of facets matching `labels`.
pub(crate) fn boundary_measure_mixed(mesh: &MixedDiscretisation, labels: &[i32]) -> f64 {
    let mut total = 0.0;
    for f in 0..mesh.n_facets() {
        if labels.contains(&mesh.facet_labels[f]) {
            let ft = mesh.facet_type(f);
            let rule = facet_rule_mixed(ft, 4);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (_, ds_factor, _) = eval_facet_jacobian(mesh, f, xi);
                total += wq * ds_factor;
            }
        }
    }
    total
}

fn cell_centroid_3d(mesh: &MixedDiscretisation, c: usize) -> [f64; 3] {
    let vs = mesh.cell(c);
    let mut cen = [0.0; 3];
    let inv = 1.0 / (vs.len().max(1) as f64);
    for &v in vs {
        let p = mesh.point3(v as usize);
        cen[0] += p[0] * inv;
        cen[1] += p[1] * inv;
        cen[2] += p[2] * inv;
    }
    cen
}

#[inline]
fn normal_perm_at(perm: &FarFieldPermittivity<'_>, dim: usize, cell: usize, n_hat: [f64; 3]) -> f64 {
    let val = match perm {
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

/// Deterministic area/length-weighted centroid of facets matching `labels` on a [`MixedDiscretisation`].
pub(crate) fn farfield_centroid_mixed(mesh: &MixedDiscretisation, labels: &[i32]) -> [f64; 3] {
    farfield_centroid_mixed_weighted(mesh, labels, false)
}

/// Axisymmetric-aware variant of [`farfield_centroid_mixed`] (returns `[0.0, z_bar, 0.0]` on the revolution axis).
pub(crate) fn farfield_centroid_mixed_weighted(
    mesh: &MixedDiscretisation,
    labels: &[i32],
    axisymmetric: bool,
) -> [f64; 3] {
    let mut sum_m = 0.0;
    let mut sum_c = [0.0; 3];
    let deg = if axisymmetric { 6 } else { 2 };
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, _) = eval_facet_jacobian(mesh, f, xi);
            let m = wq * ds_factor * axi_weight(x_q, axisymmetric);
            if m.is_finite() && m > 0.0 && x_q.iter().all(|v| v.is_finite()) {
                sum_m += m;
                sum_c[0] += m * x_q[0];
                sum_c[1] += m * x_q[1];
                sum_c[2] += m * x_q[2];
            }
        }
    }
    if sum_m > 1e-30 && sum_m.is_finite() {
        return if axisymmetric {
            [0.0, sum_c[1] / sum_m, 0.0]
        } else {
            [sum_c[0] / sum_m, sum_c[1] / sum_m, sum_c[2] / sum_m]
        };
    }
    let (lo, hi) = mesh.bbox();
    if axisymmetric {
        [0.0, 0.5 * (lo[1] + hi[1]), 0.0]
    } else {
        [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])]
    }
}

/// Outward-facing positive measure of facets matching `labels` with respect to `center` on a [`MixedDiscretisation`]
/// (weighted by `2 * PI * r` when `axisymmetric == true`).
pub(crate) fn farfield_positive_measure_mixed_weighted(
    mesh: &MixedDiscretisation,
    labels: &[i32],
    center: [f64; 3],
    axisymmetric: bool,
) -> f64 {
    if labels.is_empty() {
        return 0.0;
    }
    let f2c = build_facet_to_cell_mixed(mesh);
    let mut total = 0.0;
    let deg = if axisymmetric { 6 } else { 2 };
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let Some(c_f) = f2c[f] else {
            continue;
        };
        let p_cell = cell_centroid_3d(mesh, c_f);
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, mut n_hat) = eval_facet_jacobian(mesh, f, xi);
            if dot3(n_hat, sub3(x_q, p_cell)) < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
            }
            if dot3(sub3(x_q, center), n_hat) > 0.0 {
                total += wq * ds_factor * axi_weight(x_q, axisymmetric);
            }
        }
    }
    total
}

///Evaluates position, area factor, outward unit normal, and physical tangent vectors `(t0, t1)` on 3D facet `f` (`Tri3` or `Quad4`).
fn eval_facet_tangents_3d(
    mesh: &MixedDiscretisation,
    f: usize,
    p_cell: [f64; 3],
    xi: &[f64; 2],
) -> ([f64; 3], f64, [f64; 3], [f64; 3], [f64; 3]) {
    let ft = mesh.facet_type(f);
    let fv = mesh.facet(f);
    let corners: Vec<[f64; 3]> = fv.iter().map(|&v| mesh.point3(v as usize)).collect();
    let (space, nodes) = match ft {
        FacetType::Tri3 => {
            let e01 = mesh.edge_index(fv[0], fv[1]).unwrap();
            let e02 = mesh.edge_index(fv[0], fv[2]).unwrap();
            let e12 = mesh.edge_index(fv[1], fv[2]).unwrap();
            let any_curved =
                mesh.edge_node(e01).is_some() || mesh.edge_node(e02).is_some() || mesh.edge_node(e12).is_some();
            if any_curved {
                let mid = |eid: usize, i: usize, j: usize| {
                    mesh.edge_node(eid).unwrap_or([
                        0.5 * (corners[i][0] + corners[j][0]),
                        0.5 * (corners[i][1] + corners[j][1]),
                        0.5 * (corners[i][2] + corners[j][2]),
                    ])
                };
                (
                    LagrangeSpace::Order2Serendipity,
                    vec![corners[0], corners[1], corners[2], mid(e01, 0, 1), mid(e02, 0, 2), mid(e12, 1, 2)],
                )
            } else {
                (LagrangeSpace::Order1, corners)
            }
        }
        FacetType::Quad4 => {
            let qf_id = mesh.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).unwrap();
            let eids = [
                mesh.edge_index(fv[0], fv[1]).unwrap(),
                mesh.edge_index(fv[1], fv[2]).unwrap(),
                mesh.edge_index(fv[2], fv[3]).unwrap(),
                mesh.edge_index(fv[3], fv[0]).unwrap(),
            ];
            let has_qfn = mesh.quad_face_node(qf_id).is_some();
            let any_curved = has_qfn || eids.iter().any(|&e| mesh.edge_node(e).is_some());
            if any_curved {
                let mut ns = corners.clone();
                for (k, &(i, j)) in QUAD_EDGES.iter().enumerate() {
                    let m = mesh.edge_node(eids[k]).unwrap_or([
                        0.5 * (corners[i][0] + corners[j][0]),
                        0.5 * (corners[i][1] + corners[j][1]),
                        0.5 * (corners[i][2] + corners[j][2]),
                    ]);
                    ns.push(m);
                }
                if has_qfn {
                    ns.push(mesh.quad_face_node(qf_id).unwrap());
                    (LagrangeSpace::Order2Tensor, ns)
                } else {
                    (LagrangeSpace::Order2Serendipity, ns)
                }
            } else {
                (LagrangeSpace::Order1, corners)
            }
        }
        FacetType::Edge2 => unreachable!("eval_facet_tangents_3d requires 3D facet"),
    };
    let (n, dn) = facet_lagrange_shape(ft, space, xi);
    let (mut x, mut t0, mut t1) = ([0.0; 3], [0.0; 3], [0.0; 3]);
    for (a, p) in nodes.iter().enumerate() {
        for k in 0..3 {
            x[k] += n[a] * p[k];
            t0[k] += dn[a][0] * p[k];
            t1[k] += dn[a][1] * p[k];
        }
    }
    let cx = cross3(t0, t1);
    let ds = norm3(cx);
    let mut n_hat = if ds > 0.0 { [cx[0] / ds, cx[1] / ds, cx[2] / ds] } else { [0.0; 3] };
    if dot3(n_hat, sub3(x, p_cell)) < 0.0 {
        n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
    }
    (x, ds, n_hat, t0, t1)
}

/// Assembles Order-1 or 3D Order-2 Laplace–Beltrami `far_field` Robin boundary stiffness on a [`MixedDiscretisation`]
/// (supporting 2D `Edge2` and 3D `Tri3` + `Quad4` facets).
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_farfield_robin_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    bc_order: usize,
    decay_power: f64,
    center: [f64; 3],
    scale0: f64,
    perm: FarFieldPermittivity<'_>,
) -> Csr {
    assemble_farfield_robin_mixed_weighted(mesh, dof_map, labels, bc_order, decay_power, center, scale0, perm, false)
}

/// Axisymmetric-aware variant of [`assemble_farfield_robin_mixed`].
///
/// In `axisymmetric == true` `(r, z)` mode, the domain represents a 3D body of revolution (`1 / R^gamma`
/// multipole decay around `center`, surface element `2 * PI * r ds`), matching 3D far-field Robin asymptotic scaling.
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_farfield_robin_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    bc_order: usize,
    decay_power: f64,
    center: [f64; 3],
    scale0: f64,
    perm: FarFieldPermittivity<'_>,
    axisymmetric: bool,
) -> Csr {
    let n = dof_map.n_dofs;
    if labels.is_empty() {
        return Csr::zeros(n, n);
    }
    let gamma = if decay_power.is_finite() && decay_power > 0.0 { decay_power } else { 1.0 };
    let f2c = build_facet_to_cell_mixed(mesh);
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut coo = Coo::new(n, n);
    let mut dofs = Vec::new();
    let mut ke = Vec::new();
    let mut grad_surf: Vec<[f64; 3]> = Vec::new();

    let (lo, hi) = mesh.bbox();
    let r_inf_2d = ((hi[0] - lo[0]).hypot(hi[1] - lo[1])).max(1e-12);

    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let Some(c_f) = f2c[f] else {
            continue;
        };
        let p_cell = cell_centroid_3d(mesh, c_f);
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        let nloc = dofs.len();
        ke.clear();
        ke.resize(nloc * nloc, 0.0);

        if mesh.dim == 2 {
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x_q, ds_factor, mut n_hat) = eval_facet_jacobian(mesh, f, xi);
                if dot3(n_hat, sub3(x_q, p_cell)) < 0.0 {
                    n_hat = [-n_hat[0], -n_hat[1], 0.0];
                }
                let r_vec = [x_q[0] - center[0], x_q[1] - center[1], 0.0];
                let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1];
                let rn = dot3(r_vec, n_hat);
                if r2 <= 1e-30 || rn <= 0.0 {
                    continue;
                }
                let eps_nf = normal_perm_at(&perm, 2, c_f, n_hat);
                let alpha = if axisymmetric {
                    scale0 * eps_nf * (gamma * rn / r2)
                } else {
                    let r = r2.sqrt();
                    let r_scale = r_inf_2d.max(r);
                    let denom_ln = (2.0 * r_scale / r).ln().max(1.0);
                    scale0 * eps_nf * (gamma * rn / r2) / (2.0 * denom_ln)
                };
                let ds = wq * ds_factor * alpha * axi_weight(x_q, axisymmetric);
                let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
                for a in 0..nloc {
                    for b in 0..nloc {
                        ke[a * nloc + b] += ds * nv[a] * nv[b];
                    }
                }
            }
        } else {
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x_q, ds_factor, n_hat, t0, t1) = eval_facet_tangents_3d(mesh, f, p_cell, xi);
                if ds_factor <= 1e-30 {
                    continue;
                }
                let r_vec = sub3(x_q, center);
                let r2 = dot3(r_vec, r_vec);
                let rn = dot3(r_vec, n_hat);
                if r2 <= 1e-30 || rn <= 0.0 {
                    continue;
                }
                let r = r2.sqrt();
                let eps_nf = normal_perm_at(&perm, 3, c_f, n_hat);
                if eps_nf <= 0.0 {
                    continue;
                }
                let ds = wq * ds_factor;
                let (nv, dn_fe) = facet_lagrange_shape(ft, dof_map.space, xi);

                // Order-1 Robin contribution
                let alpha = scale0 * eps_nf * (gamma * rn / r2);
                let w_mass = ds * alpha;
                for a in 0..nloc {
                    for b in 0..nloc {
                        ke[a * nloc + b] += w_mass * nv[a] * nv[b];
                    }
                }

                // Order-2 symmetric Laplace-Beltrami contribution in 3D
                if bc_order >= 2 && rn > EPS_GEOM * r {
                    let g00 = dot3(t0, t0);
                    let g01 = dot3(t0, t1);
                    let g11 = dot3(t1, t1);
                    let det_g = g00 * g11 - g01 * g01;
                    if det_g > 1e-60 {
                        let inv_det = 1.0 / det_g;
                        let t0_contra = [
                            (g11 * t0[0] - g01 * t1[0]) * inv_det,
                            (g11 * t0[1] - g01 * t1[1]) * inv_det,
                            (g11 * t0[2] - g01 * t1[2]) * inv_det,
                        ];
                        let t1_contra = [
                            (-g01 * t0[0] + g00 * t1[0]) * inv_det,
                            (-g01 * t0[1] + g00 * t1[1]) * inv_det,
                            (-g01 * t0[2] + g00 * t1[2]) * inv_det,
                        ];
                        let r_hat = [r_vec[0] / r, r_vec[1] / r, r_vec[2] / r];
                        let cos_th = rn / r;
                        let r_gamma =
                            [r_hat[0] - cos_th * n_hat[0], r_hat[1] - cos_th * n_hat[1], r_hat[2] - cos_th * n_hat[2]];
                        let rg2 = dot3(r_gamma, r_gamma);
                        let proj_scale = 1.0 / (rg2 + RADIAL_PROJ_REG * RADIAL_PROJ_REG);

                        grad_surf.clear();
                        for a in 0..nloc {
                            let d0 = dn_fe[a][0];
                            let d1 = dn_fe[a][1];
                            let g_raw = [
                                d0 * t0_contra[0] + d1 * t1_contra[0],
                                d0 * t0_contra[1] + d1 * t1_contra[1],
                                d0 * t0_contra[2] + d1 * t1_contra[2],
                            ];
                            let gr = dot3(g_raw, r_gamma) * proj_scale;
                            grad_surf.push([
                                g_raw[0] - gr * r_gamma[0],
                                g_raw[1] - gr * r_gamma[1],
                                g_raw[2] - gr * r_gamma[2],
                            ]);
                        }
                        let beta = scale0 * eps_nf * r2 / (2.0 * rn.max(EPS_GEOM * r));
                        let w_lb = ds * beta;
                        for a in 0..nloc {
                            for b in 0..nloc {
                                ke[a * nloc + b] += w_lb * dot3(grad_surf[a], grad_surf[b]);
                            }
                        }
                    }
                }
            }
        }
        coo.push_block(&dofs, &dofs, &ke);
    }
    coo.to_csr()
}

/// Assembles automatic Order-1 `far_field` Robin on the outer facets of `Exponential` (or Cartesian) Infinite Element domains.
pub(crate) fn assemble_ie_outer_robin_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    exp_facets: &[(usize, usize, f64)],
    ie_map: &BTreeMap<i32, ResolvedIeDomain>,
    scale0: f64,
    perm: FarFieldPermittivity<'_>,
) -> Csr {
    assemble_ie_outer_robin_mixed_weighted(mesh, dof_map, exp_facets, ie_map, scale0, perm, false)
}

/// Axisymmetric-aware variant of [`assemble_ie_outer_robin_mixed`].
pub(crate) fn assemble_ie_outer_robin_mixed_weighted(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    exp_facets: &[(usize, usize, f64)],
    ie_map: &BTreeMap<i32, ResolvedIeDomain>,
    scale0: f64,
    perm: FarFieldPermittivity<'_>,
    axisymmetric: bool,
) -> Csr {
    let n = dof_map.n_dofs;
    if exp_facets.is_empty() {
        return Csr::zeros(n, n);
    }
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut coo = Coo::new(n, n);
    let mut dofs = Vec::new();
    let mut ke = Vec::new();
    let (lo, hi) = mesh.bbox();
    let r_inf_2d = ((hi[0] - lo[0]).hypot(hi[1] - lo[1])).max(1e-12);

    for &(f, c_f, s_omega) in exp_facets {
        let dom = mesh.cell_labels[c_f];
        let mut center = ie_map.get(&dom).map_or([0.0; 3], |ie| ie.center);
        if axisymmetric {
            center[0] = 0.0;
        }
        let p_cell = cell_centroid_3d(mesh, c_f);
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        let nloc = dofs.len();
        ke.clear();
        ke.resize(nloc * nloc, 0.0);

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, mut n_hat) = eval_facet_jacobian(mesh, f, xi);
            if dot3(n_hat, sub3(x_q, p_cell)) < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
            }
            let r_vec = sub3(x_q, center);
            let r2 = if mesh.dim == 2 { r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] } else { dot3(r_vec, r_vec) };
            let rn = dot3(r_vec, n_hat);
            if r2 <= 1e-30 || rn <= 0.0 {
                continue;
            }
            let eps_nf = normal_perm_at(&perm, mesh.dim, c_f, n_hat);
            let alpha = if mesh.dim == 2 && !axisymmetric {
                let r = r2.sqrt();
                let r_scale = (r_inf_2d * s_omega.max(1.0)).max(r);
                let denom_ln = (2.0 * r_scale / r).ln().max(1.0);
                scale0 * eps_nf * (rn / r2) / (2.0 * denom_ln)
            } else {
                scale0 * eps_nf * s_omega * (rn / r2)
            };
            let ds = wq * ds_factor * alpha * axi_weight(x_q, axisymmetric);
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            for a in 0..nloc {
                for b in 0..nloc {
                    ke[a * nloc + b] += ds * nv[a] * nv[b];
                }
            }
        }
        coo.push_block(&dofs, &dofs, &ke);
    }
    coo.to_csr()
}

/// Gathers nodal scalar `u_mixed` onto padded local node slots `(c * stride + a)` where
/// `stride = mesh.max_lagrange_nloc(dof_map.space)` (trailing slots stay `0.0`).
pub(crate) fn cell_values_at_nodes_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    u_mixed: &[f64],
) -> Vec<f64> {
    let stride = mesh.max_lagrange_nloc(dof_map.space);
    let mut out = vec![0.0; mesh.n_cells() * stride];
    for c in 0..mesh.n_cells() {
        for (a, &gd) in dof_map.cell_dofs(c).iter().enumerate() {
            out[c * stride + a] = u_mixed[gd];
        }
    }
    out
}

/// Evaluates `scale[mc] * (tensor[mc] * \nabla_x u)` (or `scale[mc] * \nabla_x u` when `tensor` is `None`)
/// at the padded local Lagrange nodes of each cell of `mesh` (`nc * stride * dim`, trailing slots zeroed).
pub(crate) fn sample_mixed_gradients_at_nodes(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    u_mixed: &[f64],
    tensor: Option<&[M3]>,
    scale: &[f64],
) -> Vec<f64> {
    let space = dof_map.space;
    let d = mesh.dim;
    let nc = mesh.n_cells();
    let stride = mesh.max_lagrange_nloc(space);
    let mut flat = vec![0.0; nc * stride * d];
    if nc == 0 || stride == 0 {
        return flat;
    }
    let ref_table: [Vec<[f64; 3]>; 5] = [
        lagrange_ref_nodes(CellType::Tri, space),
        lagrange_ref_nodes(CellType::Quad, space),
        lagrange_ref_nodes(CellType::Tet, space),
        lagrange_ref_nodes(CellType::Prism, space),
        lagrange_ref_nodes(CellType::Hex, space),
    ];
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut vals = Vec::new();
    let mut dxi = Vec::new();

    for mc in 0..nc {
        let ct = mesh.cell_type(mc);
        let iso = IsoparametricCell::from_mesh(mesh, mc);
        let cdofs = dof_map.cell_dofs(mc);
        let sc = scale[mc];
        let refs = &ref_table[ct.code() as usize];
        for (a, xi) in refs.iter().enumerate() {
            let jac = iso.eval_safe_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let mut g_ref = [0.0; 3];
            for (b, &gd) in cdofs.iter().enumerate() {
                let ub = u_mixed[gd];
                for k in 0..d {
                    g_ref[k] += ub * dxi[b][k];
                }
            }
            let g_phys = jac.map_grad(g_ref);
            let dst = &mut flat[(mc * stride + a) * d..(mc * stride + a + 1) * d];
            if let Some(kt) = tensor {
                let kc = &kt[mc];
                for i in 0..d {
                    let mut s = 0.0;
                    for j in 0..d {
                        s += kc[i][j] * g_phys[j];
                    }
                    dst[i] = sc * s;
                }
            } else {
                for i in 0..d {
                    dst[i] = sc * g_phys[i];
                }
            }
        }
    }
    flat
}
