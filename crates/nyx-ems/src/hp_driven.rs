// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D electromagnetic driven frequency-domain solver (`Study::Driven`)
//! backed by `femcore::hp` oriented hierarchical `H(curl)` elements.
//!
//! All `order <= 2` solver paths in [`crate::driven`] and [`crate::mixed_ops`] remain untouched.
//! Port-only sweeps reuse [`crate::driven::DrivenAssembly`], Ruiz equilibration, bordered modal
//! waveport DtN operators, `DirectSolver` / `lblt` sparse factorization with symbolic reuse (and
//! optional greedy Hermite PROM), passivity/reciprocity checks, and `S -> Z/Y` conversion directly.
//! Representative complex `E` / `H` fields are sampled to P2 (`sample_order = Some(2)`) via
//! [`crate::hp_cavity::P2HCurlSampler`], and full degree-`p` complex coefficient vectors are
//! attached in [`SolveExtensions::hp_modes`].

use crate::cavity::domain_sigma_prop;
use crate::driven::{
    collect_weak_contact_warnings, compute_driven_pml_metrics, equilibrate_driven_system, excitation_field_freqs,
    pml_absorbed_power, postprocess_port_matrices, reduce_complex_vec_t, resolve_driven_port_fields,
    resolve_store_field_indices, run_driven_sweep_core, scattering_scalars, waveport_log_lines, waveport_modes_scalar,
    DrivenAssembly, DrivenOptions, ExcitationRecord,
};
use crate::excitation::{contrast, ExcitationSpec, PreparedExcitation};
use crate::hp_cavity::{build_quad_hcurl_tables, check_ems_hp_problem, lap, P2HCurlSampler};
use crate::ibc::{reduce_real_vec, EPS0, ETA0, MU0};
use crate::mixed_ops::{
    axes_of_3d_periodic_mixed, build_face_to_cell_3d_mixed, build_mixed_2d_port_cross_section, c3_mul_vec,
    facet_is_curved_mixed, facet_tri_decomposition, fit_beta2_poly, is_c3_non_symmetric, match_vertices_mixed,
    outer_product_sparse, partition_facet_components, validate_port_contacts_3d_mixed, vertex_keys_mixed, EmPmlTable,
    MixedCellMaterials, MixedFaceKey, C3,
};
use crate::modes::{assemble_modes_with_bcs, solve_mode_pairs, EpsCell, C0};
use crate::ports::{
    assemble_complex_exterior_b_from_eh_samples, canonical_plane_axes, check_waveport_coplanarity,
    check_waveport_face_overlaps, conductor_components_2d, eval_complex_port_mode_eh_in_mixed_cell,
    resolve_waveport_direction, right_handed_plane_axes, solve_tem_port_mode_2d, solve_waveport_mode_complex_2d,
    AssembledLumpedPort, AssembledWavePort, PortComplexSolveInput, PortMesh2d,
};
use crate::problem::{symmetry_facet_flags_mixed, Problem, Study};
use femcore::edge::{cell_data, edge_basis, tri_g};
use femcore::edge_mixed::NedMixed;
use femcore::fem::{geometry, quad_rule};
use femcore::fem_mixed::{
    cell_corner_ref_coords, facet_lagrange_shape, facet_vertices_to_cell_ref, lagrange_nloc, IsoparametricCell,
    LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::{node_average_mixed, CellFields};
use femcore::hp::assemble::{assemble_hcurl_3d_complex, assemble_hcurl_3d_real_aniso};
use femcore::hp::dofmap::{hp_periodic_relations, HpDofMap};
use femcore::hp::hcurl::eval_hcurl_into;
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{hcurl_entity_counts, HpOrderSpec, HpSpace};
use femcore::linalg::csr::{c, CCsr, Coo, RCsr, C};
use femcore::linalg::driver::backward_residual_many;
use femcore::linalg::prom::{PromOperator, SparseDrivenSolver};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{FacetType, MixedDiscretisation, QUAD_EDGES, TRI_EDGES};
use femcore::mesh::SimplexMesh;
use femcore::periodic::Reduction;
use femcore::props::{CellProp, CellRef, DomainTable};
use nyx_physics::{
    cell_fields_of_with_order, DiagnosticSeverity, DiagnosticWarning, DrivenPortData, Field, FieldFrame, HpFieldSpace,
    HpModalData, HpModalSolution, Mesh, Scalar, Solution, SolveExtensions, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;
use std::time::Instant;

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Computes parent-cell reference point `xi_cell` and facet tangents `(dxi/du, dxi/dv)`.
fn facet_ref_point_and_tangents(
    mixed: &MixedDiscretisation,
    parent_c: usize,
    ft: FacetType,
    fv: &[u32],
    uv: [f64; 2],
) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let cell_vs = mixed.cell(parent_c);
    let corners = cell_corner_ref_coords(mixed.cell_type(parent_c));
    let mut fc_ref = [[0.0; 3]; 4];
    for (k, &v) in fv.iter().enumerate() {
        let pos = cell_vs.iter().position(|&cv| cv == v)?;
        fc_ref[k] = corners[pos];
    }
    let xi = facet_vertices_to_cell_ref(mixed, parent_c, fv, uv)?;
    let (dxi_du, dxi_dv) = match ft {
        FacetType::Edge2 => return None,
        FacetType::Tri3 => (
            [fc_ref[1][0] - fc_ref[0][0], fc_ref[1][1] - fc_ref[0][1], fc_ref[1][2] - fc_ref[0][2]],
            [fc_ref[2][0] - fc_ref[0][0], fc_ref[2][1] - fc_ref[0][1], fc_ref[2][2] - fc_ref[0][2]],
        ),
        FacetType::Quad4 => {
            let (_, dshape) = facet_lagrange_shape(FacetType::Quad4, LagrangeSpace::Order1, &uv);
            let mut du = [0.0; 3];
            let mut dv = [0.0; 3];
            for k in 0..4 {
                for a in 0..3 {
                    du[a] += dshape[k][0] * fc_ref[k][a];
                    dv[a] += dshape[k][1] * fc_ref[k][a];
                }
            }
            (du, dv)
        }
    };
    Some((xi, dxi_du, dxi_dv))
}

/// Evaluates arbitrary-order `H(curl)` tangential basis vectors on 3D facet `f` (`Tri3` or `Quad4`,
/// straight or degree-`p` curved via `IsoparametricCell` + `ho_geom`).
///
/// Returns `(ci, area, n_out_avg, bnd_dofs, quad_points_x, quad_weights, psi_q, pts_xi_f)`.
fn eval_facet_tangential_basis_3d_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    face_to_cell: &HashMap<MixedFaceKey, usize>,
    f: usize,
) -> Result<(usize, f64, [f64; 3], Vec<usize>, Vec<[f64; 3]>, Vec<f64>, Vec<Vec<[f64; 3]>>, Vec<[f64; 2]>), String> {
    let fv = mesh_facet(mixed, f);
    let ft = mixed.facet_type(f);
    let key = MixedFaceKey::from_slice(fv);
    let &ci = face_to_cell
        .get(&key)
        .ok_or_else(|| format!("3D facet {f} ({fv:?}) is not a face of any cell in MixedDiscretisation"))?;
    let cv = mixed.cell(ci);
    let ct = mixed.cell_type(ci);
    let ord = hc_dm.cell_orders(mixed, ci);
    let orient = hc_dm.cell_orientation(ci);
    let nloc = hcurl_entity_counts(ct, &ord).total;
    let max_ord = cell_max_order(ct, &ord) as usize;
    let curved = facet_is_curved_mixed(mixed, f) || mixed.cell_is_curved(ci);
    let qdeg = if curved { (2 * max_ord + 4).min(20) } else { (2 * max_ord + 2).min(18) };
    let rule_ct = match ft {
        FacetType::Tri3 => CellType::Tri,
        FacetType::Quad4 => CellType::Quad,
        FacetType::Edge2 => return Err(format!("3D boundary facet {f} has unsupported Edge2 type")),
    };
    let frule = hp_quad_rule(rule_ct, qdeg);

    let mut cell_cent = [0.0; 3];
    for &v in cv {
        let p = mixed.point3(v as usize);
        for k in 0..3 {
            cell_cent[k] += p[k] / cv.len() as f64;
        }
    }

    let iso = IsoparametricCell::from_mesh(mixed, ci);
    let bnd_dofs = hc_dm.facet_dofs(mixed, f);
    let cdofs = hc_dm.cell_dofs(ci);
    let local_slots: Vec<usize> = bnd_dofs
        .iter()
        .map(|&gd| cdofs.iter().position(|&cd| cd == gd).expect("hp facet DOF belongs to adjacent cell"))
        .collect();

    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut w_ref = vec![[0.0; 3]; nloc];
    let mut c_ref = vec![[0.0; 3]; nloc];
    let mut area = 0.0_f64;
    let mut n_acc = [0.0_f64; 3];
    let nq = frule.w.len();
    let mut pts_x = Vec::with_capacity(nq);
    let mut pts_xi_f = Vec::with_capacity(nq);
    let mut weights = Vec::with_capacity(nq);
    let mut psi_q = Vec::with_capacity(nq);

    for (xi_f3, &wf) in frule.pts.iter().zip(&frule.w) {
        let uv = [xi_f3[0], xi_f3[1]];
        let (xi_cell, dxi_du, dxi_dv) = facet_ref_point_and_tangents(mixed, ci, ft, fv, uv)
            .ok_or_else(|| format!("failed to map facet {f} to parent cell {ci}"))?;
        let jac = iso.eval_into(&xi_cell, &mut sn, &mut sdn);
        let mut tx_u = [0.0; 3];
        let mut tx_v = [0.0; 3];
        for r in 0..3 {
            tx_u[r] = jac.j[r][0] * dxi_du[0] + jac.j[r][1] * dxi_du[1] + jac.j[r][2] * dxi_du[2];
            tx_v[r] = jac.j[r][0] * dxi_dv[0] + jac.j[r][1] * dxi_dv[1] + jac.j[r][2] * dxi_dv[2];
        }
        let n_raw = cross3(tx_u, tx_v);
        let ds = norm3(n_raw);
        if ds <= 0.0 {
            continue;
        }
        let mut n_q = [n_raw[0] / ds, n_raw[1] / ds, n_raw[2] / ds];
        if dot3(n_q, sub3(jac.x, cell_cent)) < 0.0 {
            n_q = [-n_q[0], -n_q[1], -n_q[2]];
        }
        eval_hcurl_into(ct, &ord, orient, xi_cell, &mut w_ref, &mut c_ref);
        let jit = &jac.j_inv_t;
        let mut row = Vec::with_capacity(local_slots.len());
        for &s in &local_slots {
            let wr = w_ref[s];
            let ws = [
                wr[0] * jit[0][0] + wr[1] * jit[0][1] + wr[2] * jit[0][2],
                wr[0] * jit[1][0] + wr[1] * jit[1][1] + wr[2] * jit[1][2],
                wr[0] * jit[2][0] + wr[1] * jit[2][1] + wr[2] * jit[2][2],
            ];
            let wn = dot3(ws, n_q);
            row.push([ws[0] - wn * n_q[0], ws[1] - wn * n_q[1], ws[2] - wn * n_q[2]]);
        }
        let wq = wf * ds;
        area += wq;
        for a in 0..3 {
            n_acc[a] += wq * n_q[a];
        }
        pts_x.push(jac.x);
        pts_xi_f.push(uv);
        weights.push(wq);
        psi_q.push(row);
    }

    if area <= 0.0 {
        return Err(format!("degenerate zero-area 3D boundary facet {f}"));
    }
    let nn = norm3(n_acc).max(1e-30);
    let n_out = [n_acc[0] / nn, n_acc[1] / nn, n_acc[2] / nn];
    Ok((ci, area, n_out, bnd_dofs, pts_x, weights, psi_q, pts_xi_f))
}

#[inline]
fn mesh_facet(mixed: &MixedDiscretisation, f: usize) -> &[u32] {
    mixed.facet(f)
}

#[inline]
fn cell_max_order(ct: CellType, ord: &femcore::hp::CellOrders) -> u8 {
    let ne = femcore::mesh::mixed::cell_local_edges(ct).len();
    let ntf = femcore::mesh::mixed::cell_local_tri_faces(ct).len();
    let nqf = femcore::mesh::mixed::cell_local_quad_faces(ct).len();
    ord.edges[..ne].iter().chain(&ord.tri_faces[..ntf]).chain(&ord.quad_faces[..nqf]).copied().fold(ord.cell, u8::max)
}

/// Evaluates `H(curl)` tangential basis vectors on a straight 3D facet `f` at a single facet
/// reference point `uv` without building a facet quadrature rule (used for child-triangle waveport
/// integration to avoid sub-element quadrature aliasing).
#[allow(clippy::too_many_arguments)]
fn eval_facet_tangential_basis_at_uv_hp(
    mixed: &MixedDiscretisation,
    ci: usize,
    iso: &IsoparametricCell,
    ct: CellType,
    ord: &femcore::hp::CellOrders,
    orient: &femcore::hp::CellOrientation,
    ft: FacetType,
    fv: &[u32],
    local_slots: &[usize],
    cell_cent: [f64; 3],
    uv: [f64; 2],
    sn: &mut Vec<f64>,
    sdn: &mut Vec<[f64; 3]>,
    w_ref: &mut [[f64; 3]],
    c_ref: &mut [[f64; 3]],
    out: &mut [[f64; 3]],
) -> Option<()> {
    let (xi_cell, dxi_du, dxi_dv) = facet_ref_point_and_tangents(mixed, ci, ft, fv, uv)?;
    let jac = iso.eval_into(&xi_cell, sn, sdn);
    let mut tx_u = [0.0; 3];
    let mut tx_v = [0.0; 3];
    for r in 0..3 {
        tx_u[r] = jac.j[r][0] * dxi_du[0] + jac.j[r][1] * dxi_du[1] + jac.j[r][2] * dxi_du[2];
        tx_v[r] = jac.j[r][0] * dxi_dv[0] + jac.j[r][1] * dxi_dv[1] + jac.j[r][2] * dxi_dv[2];
    }
    let n_raw = cross3(tx_u, tx_v);
    let ds = norm3(n_raw);
    if ds <= 0.0 {
        return None;
    }
    let mut n_q = [n_raw[0] / ds, n_raw[1] / ds, n_raw[2] / ds];
    if dot3(n_q, sub3(jac.x, cell_cent)) < 0.0 {
        n_q = [-n_q[0], -n_q[1], -n_q[2]];
    }
    eval_hcurl_into(ct, ord, orient, xi_cell, w_ref, c_ref);
    let jit = &jac.j_inv_t;
    for (k, &s) in local_slots.iter().enumerate() {
        let wr = w_ref[s];
        let ws = [
            wr[0] * jit[0][0] + wr[1] * jit[0][1] + wr[2] * jit[0][2],
            wr[0] * jit[1][0] + wr[1] * jit[1][1] + wr[2] * jit[1][2],
            wr[0] * jit[2][0] + wr[1] * jit[2][1] + wr[2] * jit[2][2],
        ];
        let wn = dot3(ws, n_q);
        out[k] = [ws[0] - wn * n_q[0], ws[1] - wn * n_q[1], ws[2] - wn * n_q[2]];
    }
    Some(())
}

/// Inverts the planar `(u, v)` projection on a straight `Tri3` or `Quad4` facet to local facet
/// reference coordinates `xi_f`.
fn invert_planar_facet_uv(ft: FacetType, corners_uv: &[[f64; 2]], target: [f64; 2]) -> Option<[f64; 2]> {
    match ft {
        FacetType::Tri3 => {
            let (p0, p1, p2) = (corners_uv[0], corners_uv[1], corners_uv[2]);
            let det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]);
            if det.abs() <= 1e-30 {
                return None;
            }
            let inv = 1.0 / det;
            let xi = ((target[0] - p0[0]) * (p2[1] - p0[1]) - (target[1] - p0[1]) * (p2[0] - p0[0])) * inv;
            let eta = ((p1[0] - p0[0]) * (target[1] - p0[1]) - (p1[1] - p0[1]) * (target[0] - p0[0])) * inv;
            Some([xi, eta])
        }
        FacetType::Quad4 => {
            let mut uv = [0.0_f64; 2];
            for _ in 0..8 {
                let (sh, dsh) = facet_lagrange_shape(FacetType::Quad4, LagrangeSpace::Order1, &uv);
                let mut f = [-target[0], -target[1]];
                let mut j = [[0.0_f64; 2]; 2];
                for k in 0..4 {
                    f[0] += sh[k] * corners_uv[k][0];
                    f[1] += sh[k] * corners_uv[k][1];
                    j[0][0] += dsh[k][0] * corners_uv[k][0];
                    j[0][1] += dsh[k][1] * corners_uv[k][0];
                    j[1][0] += dsh[k][0] * corners_uv[k][1];
                    j[1][1] += dsh[k][1] * corners_uv[k][1];
                }
                let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
                if det.abs() <= 1e-30 {
                    return None;
                }
                let du = -(j[1][1] * f[0] - j[0][1] * f[1]) / det;
                let dv = -(-j[1][0] * f[0] + j[0][0] * f[1]) / det;
                uv[0] += du;
                uv[1] += dv;
                if du.hypot(dv) < 1e-14 {
                    break;
                }
            }
            Some(uv)
        }
        FacetType::Edge2 => None,
    }
}

/// Uniform 1->4 midpoint refinement of a 2D `SimplexMesh` preserving domain labels, per-cell
/// `(eps2, mur2)`, parent 3D facet ownership, and 1D boundary labels.
fn refine_port_mesh2(
    mesh2: SimplexMesh,
    eps2: Vec<EpsCell>,
    mur2: Vec<f64>,
    facet_of_tri: Vec<usize>,
    levels: usize,
) -> (SimplexMesh, Vec<EpsCell>, Vec<f64>, Vec<usize>) {
    let mut cur_mesh = mesh2;
    let mut cur_eps = eps2;
    let mut cur_mur = mur2;
    let mut cur_fot = facet_of_tri;

    for _ in 0..levels {
        let mut pts = cur_mesh.points.clone();
        let mut edge_mid: HashMap<(u32, u32), u32> = HashMap::new();
        let mut get_mid = |a: u32, b: u32| -> u32 {
            let key = (a.min(b), a.max(b));
            *edge_mid.entry(key).or_insert_with(|| {
                let id = (pts.len() / 2) as u32;
                let pa = cur_mesh.point(a as usize);
                let pb = cur_mesh.point(b as usize);
                pts.push(0.5 * (pa[0] + pb[0]));
                pts.push(0.5 * (pa[1] + pb[1]));
                id
            })
        };

        let nc = cur_mesh.n_cells();
        let mut cells = Vec::with_capacity(nc * 12);
        let mut cell_labels = Vec::with_capacity(nc * 4);
        let mut next_eps = Vec::with_capacity(nc * 4);
        let mut next_mur = Vec::with_capacity(nc * 4);
        let mut next_fot = Vec::with_capacity(nc * 4);

        for tc in 0..nc {
            let cv = cur_mesh.cell(tc);
            let (a, b, c_) = (cv[0], cv[1], cv[2]);
            let mab = get_mid(a, b);
            let mbc = get_mid(b, c_);
            let mca = get_mid(c_, a);
            let lbl = cur_mesh.cell_labels[tc];
            let ec = cur_eps[tc];
            let mr = cur_mur[tc];
            let fo = cur_fot[tc];
            for tri in [[a, mab, mca], [mab, b, mbc], [mca, mbc, c_], [mab, mbc, mca]] {
                cells.extend_from_slice(&tri);
                cell_labels.push(lbl);
                next_eps.push(ec);
                next_mur.push(mr);
                next_fot.push(fo);
            }
        }

        let nf = cur_mesh.n_facets();
        let mut facets = Vec::with_capacity(nf * 4);
        let mut facet_labels = Vec::with_capacity(nf * 2);
        for fi in 0..nf {
            let fv = cur_mesh.facet(fi);
            let lbl = cur_mesh.facet_labels[fi];
            let (a, b) = (fv[0], fv[1]);
            let mab = get_mid(a, b);
            facets.extend_from_slice(&[a, mab, mab, b]);
            facet_labels.push(lbl);
            facet_labels.push(lbl);
        }

        cur_mesh = SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels);
        cur_eps = next_eps;
        cur_mur = next_mur;
        cur_fot = next_fot;
    }

    (cur_mesh, cur_eps, cur_mur, cur_fot)
}

fn sheet_geometry_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    face_to_cell: &HashMap<MixedFaceKey, usize>,
    facets: &[usize],
    direction: [f64; 3],
    kind: &str,
    name: &str,
) -> Result<([f64; 3], [f64; 3], [f64; 3], f64, f64, f64, f64), String> {
    let mut n_acc = [0.0; 3];
    let mut n_ref: Option<[f64; 3]> = None;
    let mut verts = BTreeSet::new();
    for &f in facets {
        let (_, area, mut nr, _, _, _, _, _) = eval_facet_tangential_basis_3d_hp(mixed, hc_dm, face_to_cell, f)?;
        if let Some(r) = n_ref {
            if dot3(nr, r) < 0.0 {
                nr = [-nr[0], -nr[1], -nr[2]];
            }
        } else {
            n_ref = Some(nr);
        }
        for k in 0..3 {
            n_acc[k] += area * nr[k];
        }
        for &v in mixed.facet(f) {
            verts.insert(v);
        }
    }
    let nn = norm3(n_acc);
    if nn <= 0.0 {
        return Err(format!("{kind} '{name}': degenerate sheet normal"));
    }
    let n_hat = [n_acc[0] / nn, n_acc[1] / nn, n_acc[2] / nn];
    let dn = dot3(direction, n_hat);
    let d_proj = [direction[0] - dn * n_hat[0], direction[1] - dn * n_hat[1], direction[2] - dn * n_hat[2]];
    let dp_norm = norm3(d_proj);
    if dp_norm <= 1e-12 {
        return Err(format!("{kind} '{name}': direction vector is normal to sheet"));
    }
    let d_hat = [d_proj[0] / dp_norm, d_proj[1] / dp_norm, d_proj[2] / dp_norm];
    let w_hat = cross3(n_hat, d_hat);

    let (mut u_min, mut u_max) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut w_min, mut w_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for &v in &verts {
        let p = mixed.point3(v as usize);
        let u = dot3(p, d_hat);
        let w = dot3(p, w_hat);
        u_min = u_min.min(u);
        u_max = u_max.max(u);
        w_min = w_min.min(w);
        w_max = w_max.max(w);
    }
    let length_m = (u_max - u_min).max(1e-15);
    let width_m = (w_max - w_min).max(1e-15);
    Ok((n_hat, d_hat, w_hat, u_min, u_max, length_m, width_m))
}

fn assemble_lumped_ports_3d_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    pec_labels: &[i32],
    lumped_ports: &[crate::problem::LumpedPortBc],
) -> Result<Vec<AssembledLumpedPort>, String> {
    if lumped_ports.is_empty() {
        return Ok(Vec::new());
    }
    let n = hc_dm.n_dofs;
    let face_to_cell = build_face_to_cell_3d_mixed(mixed);
    let pec_keys: BTreeSet<MixedFaceKey> = (0..mixed.n_facets())
        .filter(|&f| pec_labels.contains(&mixed.facet_labels[f]))
        .map(|f| MixedFaceKey::from_slice(mixed.facet(f)))
        .collect();

    let mut out = Vec::with_capacity(lumped_ports.len());
    for bc in lumped_ports {
        let mut seen = BTreeSet::new();
        let mut p_facets = Vec::new();
        let mut p_tris = Vec::new();
        for f in 0..mixed.n_facets() {
            if bc.labels.contains(&mixed.facet_labels[f]) {
                let fv = mixed.facet(f);
                let key = MixedFaceKey::from_slice(fv);
                if !pec_keys.contains(&key) && seen.insert(key) {
                    p_facets.push(f);
                    p_tris.extend(facet_tri_decomposition(fv));
                }
            }
        }
        if p_facets.is_empty() {
            return Err(format!("lumped_port '{}' selects no facets", bc.name));
        }

        let (n_hat, d_hat, w_hat, u_min, u_max, length_m, mut width_m) =
            sheet_geometry_hp(mixed, hc_dm, &face_to_cell, &p_facets, bc.direction, "lumped_port", &bc.name)?;

        let mut b_full = vec![0.0; n];
        let cpw_slots = if bc.mode == "cpw_even" {
            let comps = partition_facet_components(mixed, &p_facets);
            if comps.len() != 2 {
                return Err(format!(
                    "lumped_port '{}' with mode = 'cpw_even' requires 2 disjoint slot components (found {})",
                    bc.name,
                    comps.len()
                ));
            }
            let cent_u = |fcs: &[usize]| -> f64 {
                let mut vs = BTreeSet::new();
                for &f in fcs {
                    for &v in mixed.facet(f) {
                        vs.insert(v);
                    }
                }
                vs.iter().map(|&v| dot3(mixed.point3(v as usize), d_hat)).sum::<f64>() / vs.len() as f64
            };
            let (left_fcs, right_fcs) = if cent_u(&comps[0]) <= cent_u(&comps[1]) {
                (comps[0].clone(), comps[1].clone())
            } else {
                (comps[1].clone(), comps[0].clone())
            };
            let (_, _, _, _, _, _, width_l) =
                sheet_geometry_hp(mixed, hc_dm, &face_to_cell, &left_fcs, bc.direction, "lumped_port", &bc.name)?;
            let (_, _, _, _, _, _, width_r) =
                sheet_geometry_hp(mixed, hc_dm, &face_to_cell, &right_fcs, bc.direction, "lumped_port", &bc.name)?;
            width_m = 0.5 * (width_l + width_r);
            let mut b1 = vec![0.0_f64; n];
            let mut b2 = vec![0.0_f64; n];
            for (slot_idx, &(sign, slot_fcs, slot_w)) in
                [(1.0_f64, &left_fcs, width_l), (-1.0_f64, &right_fcs, width_r)].iter().enumerate()
            {
                let scale = sign / slot_w.max(1e-30);
                let dst = if slot_idx == 0 { &mut b1 } else { &mut b2 };
                for &f in slot_fcs {
                    let (_, _, _, bnd_dofs, _, weights, psi_q, _) =
                        eval_facet_tangential_basis_3d_hp(mixed, hc_dm, &face_to_cell, f)?;
                    for (q, &wq) in weights.iter().enumerate() {
                        for (a, &gd) in bnd_dofs.iter().enumerate() {
                            dst[gd] += wq * dot3(psi_q[q][a], d_hat) * scale;
                        }
                    }
                }
            }
            for i in 0..n {
                b_full[i] = -0.5 * b1[i] - 0.5 * b2[i];
            }
            let tris_l: Vec<[u32; 3]> =
                left_fcs.iter().flat_map(|&f| facet_tri_decomposition(mixed.facet(f))).collect();
            let tris_r: Vec<[u32; 3]> =
                right_fcs.iter().flat_map(|&f| facet_tri_decomposition(mixed.facet(f))).collect();
            Some((tris_l, tris_r))
        } else {
            let scale = 1.0 / width_m.max(1e-30);
            for &f in &p_facets {
                let (_, _, _, bnd_dofs, _, weights, psi_q, _) =
                    eval_facet_tangential_basis_3d_hp(mixed, hc_dm, &face_to_cell, f)?;
                for (q, &wq) in weights.iter().enumerate() {
                    for (a, &gd) in bnd_dofs.iter().enumerate() {
                        b_full[gd] += wq * dot3(psi_q[q][a], d_hat) * scale;
                    }
                }
            }
            None
        };

        let c_port_full = outer_product_sparse(&b_full).scaled(MU0 * C0 / bc.z0.max(1e-30));
        out.push(AssembledLumpedPort {
            bc: bc.clone(),
            d_hat,
            w_hat,
            n_hat,
            length_m,
            width_m,
            u_min,
            u_max,
            triangles: p_tris,
            cpw_slots,
            b_full,
            b_red: Vec::new(),
            c_port_full,
        });
    }
    Ok(out)
}

fn assemble_radiation_abc_3d_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    pec_labels: &[i32],
    rad_labels: &[i32],
    mats: &MixedCellMaterials,
) -> Result<RCsr, String> {
    let n = hc_dm.n_dofs;
    if rad_labels.is_empty() {
        return Ok(RCsr::zeros(n, n));
    }
    let face_to_cell = build_face_to_cell_3d_mixed(mixed);
    let pec_keys: BTreeSet<MixedFaceKey> = (0..mixed.n_facets())
        .filter(|&f| pec_labels.contains(&mixed.facet_labels[f]))
        .map(|f| MixedFaceKey::from_slice(mixed.facet(f)))
        .collect();
    let mut seen = BTreeSet::new();
    let mut rad_facets = Vec::new();
    for f in 0..mixed.n_facets() {
        if !rad_labels.contains(&mixed.facet_labels[f]) {
            continue;
        }
        let key = MixedFaceKey::from_slice(mixed.facet(f));
        if !pec_keys.contains(&key) && seen.insert(key) {
            rad_facets.push(f);
        }
    }
    if rad_facets.is_empty() {
        return Err("radiation boundary selects no non-PEC facets".into());
    }
    let mut coo = Coo::new(n, n);
    for f in rad_facets {
        let (ci, _, _, bnd_dofs, _, weights, psi_q, _) =
            eval_facet_tangential_basis_3d_hp(mixed, hc_dm, &face_to_cell, f)?;
        let eps3 = mats.eps_phys_re.get_cell(&mixed.cell_labels, ci);
        let eps_iso = ((eps3[0][0] + eps3[1][1] + eps3[2][2]) / 3.0).max(1e-30);
        let mu_iso = (*mats.mur_phys.get_cell(&mixed.cell_labels, ci)).max(1e-30);
        let eta_rel_inv = (eps_iso / mu_iso).sqrt();
        let nb = bnd_dofs.len();
        let mut loc = vec![0.0; nb * nb];
        for (q, &wq) in weights.iter().enumerate() {
            let pq = &psi_q[q];
            let s = wq * eta_rel_inv;
            for a in 0..nb {
                for b in 0..nb {
                    loc[a * nb + b] += s * dot3(pq[a], pq[b]);
                }
            }
        }
        coo.push_block(&bnd_dofs, &bnd_dofs, &loc);
    }
    Ok(coo.to_csr())
}

fn assemble_waveports_3d_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    problem: &Problem,
    mats: &MixedCellMaterials,
    pml_table: Option<&EmPmlTable>,
    f_min: f64,
    f_max: f64,
) -> Result<Vec<AssembledWavePort>, String> {
    if problem.waveports.is_empty() {
        return Ok(Vec::new());
    }
    let n = hc_dm.n_dofs;
    let face_to_cell = build_face_to_cell_3d_mixed(mixed);
    let (sym_pec, sym_pmc) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;
    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let lp_labels: Vec<i32> = problem.lumped_ports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let wp_all_labels: Vec<i32> = problem.waveports.iter().flat_map(|b| b.labels.iter().copied()).collect();

    let mut pec_edges_3d = BTreeSet::new();
    let mut pmc_edges_3d = BTreeSet::new();
    for f in 0..mixed.n_facets() {
        let l = mixed.facet_labels[f];
        let fv = mixed.facet(f);
        let le: &[(usize, usize)] = match mixed.facet_type(f) {
            FacetType::Edge2 => &[(0, 1)],
            FacetType::Tri3 => &TRI_EDGES,
            FacetType::Quad4 => &QUAD_EDGES,
        };
        let is_pec = problem.pec.contains(&l)
            || sym_pec[f]
            || (mixed.exterior_facets[f]
                && !periodic_labels.contains(&l)
                && !problem.pmc.contains(&l)
                && !sym_pmc[f]
                && !lp_labels.contains(&l)
                && !wp_all_labels.contains(&l)
                && !problem.radiation.contains(&l));
        let is_pmc = problem.pmc.contains(&l) || sym_pmc[f];
        for &(i, j) in le {
            let key = (fv[i].min(fv[j]), fv[i].max(fv[j]));
            if is_pec {
                pec_edges_3d.insert(key);
            } else if is_pmc {
                pmc_edges_3d.insert(key);
            }
        }
    }

    let mut raw_ports = Vec::with_capacity(problem.waveports.len());
    let mut port_key_sets = Vec::with_capacity(problem.waveports.len());
    for bc in &problem.waveports {
        if bc.interior {
            return Err(format!("waveport '{}': interior=true is not supported at order >= 3", bc.name));
        }
        resolve_waveport_direction(bc)?;
        let mut seen = BTreeSet::new();
        let mut p_facets = Vec::new();
        let mut p_tris = Vec::new();
        for f in 0..mixed.n_facets() {
            if bc.labels.contains(&mixed.facet_labels[f]) {
                if !mixed.exterior_facets[f] {
                    return Err(format!(
                        "waveport '{}' must sit on an exterior boundary face unless interior=true",
                        bc.name
                    ));
                }
                let fv = mixed.facet(f);
                if seen.insert(MixedFaceKey::from_slice(fv)) {
                    p_facets.push(f);
                    p_tris.extend(facet_tri_decomposition(fv));
                }
            }
        }
        if p_facets.is_empty() {
            return Err(format!("waveport '{}' selects no active facets", bc.name));
        }
        for &f in &p_facets {
            let fv = mixed.facet(f);
            let ci = face_to_cell[&MixedFaceKey::from_slice(fv)];
            if facet_is_curved_mixed(mixed, f) || mixed.cell_is_curved(ci) {
                return Err(format!(
                    "waveport '{}' does not support curved port facets or adjacent curved cells",
                    bc.name
                ));
            }
        }
        raw_ports.push((bc, p_facets, p_tris));
        port_key_sets.push(seen);
    }
    check_waveport_face_overlaps(&problem.waveports, &port_key_sets)?;

    let ibc_edges_3d: Vec<BTreeSet<(u32, u32)>> = Vec::new();
    let mut out = Vec::with_capacity(raw_ports.len());

    for (bc, p_facets, p_tris) in raw_ports {
        let mut facet_evals = Vec::with_capacity(p_facets.len());
        let mut facet_xis = Vec::with_capacity(p_facets.len());
        let mut n_acc = [0.0; 3];
        for &f in &p_facets {
            let (ci, area, n_out_f, bnd_dofs, pts_x, weights, psi_q, xis) =
                eval_facet_tangential_basis_3d_hp(mixed, hc_dm, &face_to_cell, f)?;
            n_acc[0] += area * n_out_f[0];
            n_acc[1] += area * n_out_f[1];
            n_acc[2] += area * n_out_f[2];
            facet_evals.push((ci, area, n_out_f, bnd_dofs, pts_x, weights, psi_q));
            facet_xis.push(xis);
        }
        let nn = norm3(n_acc);
        if nn <= 0.0 {
            return Err(format!("waveport '{}' facets have zero normal", bc.name));
        }
        let n_out = [n_acc[0] / nn, n_acc[1] / nn, n_acc[2] / nn];
        let facet_geom: Vec<([f64; 3], [f64; 3])> = p_facets
            .iter()
            .zip(&facet_evals)
            .map(|(&f, ev)| {
                let fv = mixed.facet(f);
                let mut c_pt = [0.0; 3];
                for &v in fv {
                    let p = mixed.point3(v as usize);
                    c_pt[0] += p[0];
                    c_pt[1] += p[1];
                    c_pt[2] += p[2];
                }
                let inv = 1.0 / (fv.len().max(1) as f64);
                (ev.2, [c_pt[0] * inv, c_pt[1] * inv, c_pt[2] * inv])
            })
            .collect();
        check_waveport_coplanarity(&bc.name, n_out, &facet_geom)?;
        let (u_hat, v_hat) = canonical_plane_axes(n_out);

        let p_origin = mixed.point3(mixed.facet(p_facets[0])[0] as usize);
        let f_mid = 0.5 * (f_min + f_max);
        let mut warnings = Vec::new();

        let pml_on_port = pml_table.is_some_and(|p| facet_evals.iter().any(|ev| p.is_pml(ev.0)));
        let is_complex_or_coupled = facet_evals.iter().any(|ev| {
            let c3 = ev.0;
            let e0 = mats.eps_0.get_cell(&mixed.cell_labels, c3);
            let m0 = mats.mu_inv_0.get_cell(&mixed.cell_labels, c3);
            (0..3).any(|i| (0..3).any(|j| e0[i][j].im.abs() > 1e-12 || m0[i][j].im.abs() > 1e-12))
                || e0[0][2].norm_sqr() + e0[1][2].norm_sqr() + e0[2][0].norm_sqr() + e0[2][1].norm_sqr() > 1e-18
                || is_c3_non_symmetric(e0)
                || is_c3_non_symmetric(m0)
        });

        if !bc.tem && (pml_on_port || is_complex_or_coupled) {
            let d_inward = [-n_out[0], -n_out[1], -n_out[2]];
            let (u_rh, v_rh) = right_handed_plane_axes(d_inward);
            let facet_cells: Vec<usize> = facet_evals.iter().map(|ev| ev.0).collect();
            let cross = build_mixed_2d_port_cross_section(
                mixed,
                &bc.name,
                p_origin,
                u_rh,
                v_rh,
                &p_facets,
                &facet_cells,
                &pec_edges_3d,
                &pmc_edges_3d,
                &ibc_edges_3d,
                &[],
            )?;
            let inp = PortComplexSolveInput {
                bc,
                mesh_2d: PortMesh2d::Mixed(&cross.mixed2),
                order: 2,
                origin_3d: p_origin,
                u_hat: u_rh,
                v_hat: v_rh,
                d_hat: d_inward,
                tri_cell_3d: &cross.cell_3d,
                cell_labels_3d: &mixed.cell_labels,
                eps_3d: mats.eps_0.as_ref(),
                mu_inv_3d: mats.mu_inv_0.as_ref(),
                pml_3d: pml_table,
                ibc_2d: &cross.ibc_2d,
                f_min,
                f_max,
            };
            let (cm, min_ov, eigen_res, warn_c) = solve_waveport_mode_complex_2d(&inp)?;
            warnings.extend(warn_c);
            let omega_mid = (2.0 * PI * f_mid).max(1e-30);
            let k0_mid = omega_mid / C0;
            let ned2 = NedMixed::new(&cross.mixed2, 2);
            let phi_space2 = LagrangeSpace::Order2Tensor;
            let phi_map2 = MixedLagrangeDofMap::new(&cross.mixed2, phi_space2);
            let mut eh_samples_all = Vec::with_capacity(p_facets.len());
            let mut bnd_dofs_all = Vec::with_capacity(p_facets.len());
            let mut weights_all = Vec::with_capacity(p_facets.len());
            let mut psi_q_all = Vec::with_capacity(p_facets.len());
            for (fi, (ev, xi_p)) in facet_evals.iter().zip(&facet_xis).enumerate() {
                let ci = ev.0;
                let m0 = *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                let e0 = *mats.eps_0.get_cell(&mixed.cell_labels, ci);
                let is_pml = pml_table.is_some_and(|p| p.is_pml(ci));
                let mut samples_c = Vec::with_capacity(ev.4.len());
                for (&xq, &xi_f) in ev.4.iter().zip(xi_p) {
                    let (_, m3) = if is_pml { pml_table.expect("pml set").eval_3d(ci, e0, m0, xq) } else { (e0, m0) };
                    let xi_2d = if cross.cell_swapped[fi] { [xi_f[1], xi_f[0]] } else { xi_f };
                    let (ep, hp) = eval_complex_port_mode_eh_in_mixed_cell(
                        &cross.mixed2,
                        &ned2,
                        &phi_map2,
                        phi_space2,
                        u_rh,
                        v_rh,
                        d_inward,
                        p_origin,
                        omega_mid,
                        cm.beta_mid,
                        &cm.right_et,
                        &cm.right_phi,
                        &m3,
                        false,
                        fi,
                        xi_2d,
                    );
                    samples_c.push((ep, hp, xq));
                }
                eh_samples_all.push(samples_c);
                bnd_dofs_all.push(ev.3.clone());
                weights_all.push(ev.5.clone());
                psi_q_all.push(ev.6.clone());
            }
            let b_complex_full = assemble_complex_exterior_b_from_eh_samples(
                n,
                u_hat,
                v_hat,
                d_inward,
                omega_mid,
                cm.beta_mid,
                &bnd_dofs_all,
                &weights_all,
                &psi_q_all,
                &eh_samples_all,
            );
            let max_res = eigen_res.iter().copied().fold(0.0_f64, f64::max);
            let b2p = [cm.beta2_poly_c[0].re, cm.beta2_poly_c[1].re, cm.beta2_poly_c[2].re];
            out.push(AssembledWavePort {
                bc: bc.clone(),
                n_out,
                u_hat,
                v_hat,
                triangles: p_tris,
                b_full: Vec::new(),
                b_red: Vec::new(),
                w_full: RCsr::zeros(n, n),
                w_red: RCsr::zeros(0, 0),
                beta2_poly: b2p,
                min_mode_overlap: min_ov,
                max_eigen_residual: max_res,
                eigen_residuals: eigen_res,
                warnings,
                is_tem: false,
                z0_tem_ohm: None,
                tem_c_per_m: None,
                tem_l_per_m: None,
                conductor_loops: cross.conductor_loops,
                n_eff_mid: cm.beta_mid.re / k0_mid.max(1e-30),
                z_wave_mid_ohm: cm.z_wave_mid_ohm,
                interior_huygens: None,
                b_complex_full: Some(b_complex_full),
                b_complex_red: None,
                beta2_poly_c: Some(cm.beta2_poly_c),
            });
            continue;
        }

        // Build 2D SimplexMesh on the port plane from triangulated facets (`Tri3` -> 1 tri, `Quad4` -> 2 tris).
        let mut v3_to_v2: BTreeMap<u32, u32> = BTreeMap::new();
        let mut pts2 = Vec::new();
        for &f in &p_facets {
            for &v in mixed.facet(f) {
                v3_to_v2.entry(v).or_insert_with(|| {
                    let id = (pts2.len() / 2) as u32;
                    let d = sub3(mixed.point3(v as usize), p_origin);
                    pts2.push(dot3(d, u_hat));
                    pts2.push(dot3(d, v_hat));
                    id
                });
            }
        }
        let mut cells2 = Vec::new();
        let mut cell_labels2 = Vec::new();
        let mut eps2 = Vec::new();
        let mut mur2 = Vec::new();
        let mut facet_of_tri = Vec::new();
        let mut edge_count2: BTreeMap<(u32, u32), (usize, u32, u32)> = BTreeMap::new();

        for (fi, &f) in p_facets.iter().enumerate() {
            let fv = mixed.facet(f);
            let ci = facet_evals[fi].0;
            let dom = mixed.cell_labels[ci];
            let er = mats.eps_phys_re.get_cell(&mixed.cell_labels, ci);
            let ec = EpsCell {
                xx: dot3(u_hat, [dot3(er[0], u_hat), dot3(er[1], u_hat), dot3(er[2], u_hat)]),
                xy: dot3(u_hat, [dot3(er[0], v_hat), dot3(er[1], v_hat), dot3(er[2], v_hat)]),
                yy: dot3(v_hat, [dot3(er[0], v_hat), dot3(er[1], v_hat), dot3(er[2], v_hat)]),
                zz: dot3(n_out, [dot3(er[0], n_out), dot3(er[1], n_out), dot3(er[2], n_out)]),
            };
            let mr = *mats.mur_phys.get_cell(&mixed.cell_labels, ci);
            let le: &[(usize, usize)] = match mixed.facet_type(f) {
                FacetType::Tri3 => &TRI_EDGES,
                FacetType::Quad4 => &QUAD_EDGES,
                _ => &[],
            };
            for &(i, j) in le {
                let (a3, b3) = (fv[i], fv[j]);
                let (a2, b2) = (v3_to_v2[&a3], v3_to_v2[&b3]);
                let entry = edge_count2.entry((a2.min(b2), a2.max(b2))).or_insert((0, a3.min(b3), a3.max(b3)));
                entry.0 += 1;
            }
            for tri3 in facet_tri_decomposition(fv) {
                let (i0, mut i1, mut i2) = (v3_to_v2[&tri3[0]], v3_to_v2[&tri3[1]], v3_to_v2[&tri3[2]]);
                let (p0, p1, p2) = (
                    [pts2[2 * i0 as usize], pts2[2 * i0 as usize + 1]],
                    [pts2[2 * i1 as usize], pts2[2 * i1 as usize + 1]],
                    [pts2[2 * i2 as usize], pts2[2 * i2 as usize + 1]],
                );
                if (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0.0 {
                    std::mem::swap(&mut i1, &mut i2);
                }
                cells2.extend_from_slice(&[i0, i1, i2]);
                cell_labels2.push(dom);
                eps2.push(ec);
                mur2.push(mr);
                facet_of_tri.push(fi);
            }
        }
        let mut facets2 = Vec::new();
        let mut facet_labels2 = Vec::new();
        for (&(a2, b2), &(cnt, a3, b3)) in &edge_count2 {
            let k3 = (a3, b3);
            if pec_edges_3d.contains(&k3) {
                facets2.extend_from_slice(&[a2, b2]);
                facet_labels2.push(1);
            } else if pmc_edges_3d.contains(&k3) {
                facets2.extend_from_slice(&[a2, b2]);
                facet_labels2.push(2);
            } else if cnt == 1 {
                facets2.extend_from_slice(&[a2, b2]);
                facet_labels2.push(1);
            }
        }
        let mesh2_raw = SimplexMesh::new(2, pts2, cells2, cell_labels2, facets2, facet_labels2);
        // Refine the extracted 2D cross-section so the order-2 2D boundary-mode eigensolve matches
        // high-order 3D accuracy (target >= 256 triangles, capped at 3 uniform 1->4 steps).
        let mut ref_levels = 0usize;
        let mut n_est = mesh2_raw.n_cells();
        while n_est < 256 && ref_levels < 3 {
            n_est *= 4;
            ref_levels += 1;
        }
        let (mesh2, eps2, mur2, facet_of_tri) = refine_port_mesh2(mesh2_raw, eps2, mur2, facet_of_tri, ref_levels);
        let geo2 = geometry(&mesh2);
        let conductor_loops = conductor_components_2d(&mesh2).len();

        let mut child_tris_by_facet = vec![Vec::new(); p_facets.len()];
        for (tc, &fi) in facet_of_tri.iter().enumerate() {
            child_tris_by_facet[fi].push(tc);
        }

        // Helper to integrate `b_full[gd] = int_{Gamma_p} mu_r^-1 psi_|| . mode_h2 dS` directly over
        // the refined 2D child triangles inside each 3D port facet (exact, zero sub-triangle aliasing).
        let integrate_b_over_child_tris =
            |eval_h2: &dyn Fn(usize, &[f64; 3], &mut Vec<usize>) -> [f64; 2]| -> Vec<f64> {
                let mut b_full = vec![0.0_f64; n];
                let mut dofs_buf = Vec::new();
                let mut sn = Vec::new();
                let mut sdn = Vec::new();
                for (fi, &f) in p_facets.iter().enumerate() {
                    let ci = facet_evals[fi].0;
                    let cv = mixed.cell(ci);
                    let ct = mixed.cell_type(ci);
                    let ord = hc_dm.cell_orders(mixed, ci);
                    let orient = hc_dm.cell_orientation(ci);
                    let nloc = hcurl_entity_counts(ct, &ord).total;
                    let max_ord = cell_max_order(ct, &ord) as usize;
                    let qdeg = (2 * max_ord + 2).min(18);
                    let tri_rule = hp_quad_rule(CellType::Tri, qdeg);

                    let fv = mixed.facet(f);
                    let ft = mixed.facet_type(f);
                    let corners_uv: Vec<[f64; 2]> = fv
                        .iter()
                        .map(|&v| {
                            let d = sub3(mixed.point3(v as usize), p_origin);
                            [dot3(d, u_hat), dot3(d, v_hat)]
                        })
                        .collect();
                    let mut cell_cent = [0.0; 3];
                    for &v in cv {
                        let p = mixed.point3(v as usize);
                        for k in 0..3 {
                            cell_cent[k] += p[k] / cv.len() as f64;
                        }
                    }
                    let iso = IsoparametricCell::from_mesh(mixed, ci);
                    let bnd_dofs = &facet_evals[fi].3;
                    let cdofs = hc_dm.cell_dofs(ci);
                    let local_slots: Vec<usize> = bnd_dofs
                        .iter()
                        .map(|&gd| {
                            cdofs.iter().position(|&cd| cd == gd).expect("hp facet DOF belongs to adjacent cell")
                        })
                        .collect();
                    let inv_mur = 1.0 / *mats.mur_phys.get_cell(&mixed.cell_labels, ci);
                    let mut w_ref = vec![[0.0; 3]; nloc];
                    let mut c_ref = vec![[0.0; 3]; nloc];
                    let mut psi_buf = vec![[0.0; 3]; local_slots.len()];

                    for &tc in &child_tris_by_facet[fi] {
                        let tcv = mesh2.cell(tc);
                        let p0 = mesh2.point(tcv[0] as usize);
                        let p1 = mesh2.point(tcv[1] as usize);
                        let p2 = mesh2.point(tcv[2] as usize);
                        let det_tc = ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])).abs();
                        if det_tc <= 1e-30 {
                            continue;
                        }
                        for (tp, &wt) in tri_rule.pts.iter().zip(&tri_rule.w) {
                            let lam = [1.0 - tp[0] - tp[1], tp[0], tp[1]];
                            let uv = [
                                lam[0] * p0[0] + lam[1] * p1[0] + lam[2] * p2[0],
                                lam[0] * p0[1] + lam[1] * p1[1] + lam[2] * p2[1],
                            ];
                            let Some(xi_f) = invert_planar_facet_uv(ft, &corners_uv, uv) else {
                                continue;
                            };
                            if eval_facet_tangential_basis_at_uv_hp(
                                mixed,
                                ci,
                                &iso,
                                ct,
                                &ord,
                                orient,
                                ft,
                                fv,
                                &local_slots,
                                cell_cent,
                                xi_f,
                                &mut sn,
                                &mut sdn,
                                &mut w_ref,
                                &mut c_ref,
                                &mut psi_buf,
                            )
                            .is_none()
                            {
                                continue;
                            }
                            let h2 = eval_h2(tc, &lam, &mut dofs_buf);
                            let h3 = [
                                h2[0] * u_hat[0] + h2[1] * v_hat[0],
                                h2[0] * u_hat[1] + h2[1] * v_hat[1],
                                h2[0] * u_hat[2] + h2[1] * v_hat[2],
                            ];
                            let wq = wt * det_tc * inv_mur;
                            for (a, &gd) in bnd_dofs.iter().enumerate() {
                                b_full[gd] += wq * dot3(psi_buf[a], h3);
                            }
                        }
                    }
                }
                b_full
            };

        if bc.tem {
            let tem = solve_tem_port_mode_2d(&bc.name, &mesh2, &eps2, &mur2, 2, bc.mode)?;
            let omega_mid = (2.0 * PI * f_mid).max(1e-30);
            let beta_mid = (omega_mid * tem.n_eff / C0).max(1e-30);
            let z_wave_mid = (omega_mid * MU0 / beta_mid).max(1e-12);
            let b_full = integrate_b_over_child_tris(&|tc, lam, buf| tem.eval_g_2d(&mesh2, &geo2, tc, lam, buf));
            out.push(AssembledWavePort {
                bc: bc.clone(),
                n_out,
                u_hat,
                v_hat,
                triangles: p_tris,
                b_full,
                b_red: Vec::new(),
                w_full: RCsr::zeros(n, n),
                w_red: RCsr::zeros(0, 0),
                beta2_poly: [0.0, tem.n_eff * tem.n_eff, 0.0],
                min_mode_overlap: 1.0,
                max_eigen_residual: tem.residual,
                eigen_residuals: vec![tem.residual],
                warnings,
                is_tem: true,
                z0_tem_ohm: Some(tem.z0_ohm),
                tem_c_per_m: Some(tem.c_per_m),
                tem_l_per_m: Some(tem.l_per_m),
                conductor_loops,
                n_eff_mid: tem.n_eff,
                z_wave_mid_ohm: z_wave_mid,
                interior_huygens: None,
                b_complex_full: None,
                b_complex_red: None,
                beta2_poly_c: None,
            });
            continue;
        }

        let port_order2 = 2usize;
        let cd2 = cell_data(&mesh2, port_order2);
        let anchor_fs =
            if (f_max - f_min).abs() <= 1e-9 * f_mid.max(1.0) { [f_mid, f_mid, f_mid] } else { [f_min, f_mid, f_max] };
        let n_max =
            eps2.iter().zip(&mur2).map(|(e, &m)| ((e.xx.max(e.yy)) * m).max(1.0).sqrt()).fold(1.0_f64, f64::max);
        let (n_search, k_ask) = if let Some(ng) = bc.n_eff_guess {
            (ng, (bc.mode + 6).max(8))
        } else {
            (1.02 * n_max, (bc.mode + 3).max(4))
        };

        let solve_2d_sorted = |fa: f64| -> Result<Vec<(f64, Vec<f64>, Vec<f64>, f64)>, String> {
            let asm2 = assemble_modes_with_bcs(&mesh2, fa, &eps2, &mur2, port_order2, &[1], &[], &[2])?;
            let k_actual = k_ask.min(asm2.free.len().saturating_sub(2)).max(1);
            let m2 = solve_mode_pairs(&asm2, n_search, false, k_actual)?;
            if m2.neff.is_empty() {
                return Err(format!("waveport '{}': no 2D guided modes converged at {:.4} GHz", bc.name, fa / 1e9));
            }
            let k0_a = 2.0 * PI * fa / C0;
            let mut cands: Vec<(f64, Vec<f64>, Vec<f64>, f64)> = m2
                .neff
                .iter()
                .enumerate()
                .map(|(i, &(nr, ni))| {
                    let b2 = if nr > 0.0 { (nr * k0_a).powi(2) } else { -(ni * k0_a).powi(2) };
                    let r = m2.residuals.get(i).copied().unwrap_or(0.0);
                    (b2, m2.et[i].clone(), m2.phi[i].clone(), r)
                })
                .collect();
            if let Some(ng) = bc.n_eff_guess {
                cands.sort_by(|a, b| match (a.0 > 0.0, b.0 > 0.0) {
                    (true, false) => std::cmp::Ordering::Less,
                    (false, true) => std::cmp::Ordering::Greater,
                    (true, true) => (a.0.sqrt() / k0_a - ng).abs().total_cmp(&(b.0.sqrt() / k0_a - ng).abs()),
                    (false, false) => b.0.total_cmp(&a.0),
                });
            } else {
                cands.sort_by(|a, b| b.0.total_cmp(&a.0));
            }
            Ok(cands)
        };

        let mid_cands = solve_2d_sorted(f_mid)?;
        if bc.mode > mid_cands.len() {
            return Err(format!(
                "waveport '{}': requested mode {} but only {} mode(s) converged on 2D port cross-section",
                bc.name,
                bc.mode,
                mid_cands.len()
            ));
        }
        let (beta2_mid, mut et_mid, mut phi_mid, mid_res) = mid_cands[bc.mode - 1].clone();
        if beta2_mid <= 0.0 {
            return Err(format!(
                "waveport '{}' mode {} is evanescent (below cutoff) at midband {:.4} GHz",
                bc.name,
                bc.mode,
                f_mid / 1e9
            ));
        }

        let q2 = quad_rule(2, 4);
        let nloc2 = 8usize;
        let overlap_2d_eh = |et_a: &[f64], et_b: &[f64], phi_b: &[f64]| -> f64 {
            let mut wa = vec![[0.0; 2]; nloc2];
            let mut ca = vec![0.0; nloc2];
            let mut pd = Vec::new();
            let tab_phi: Vec<(Vec<f64>, Vec<f64>)> =
                q2.lam.iter().map(|l| femcore::fem::shape(l, port_order2)).collect();
            let mut acc = 0.0;
            for tc in 0..mesh2.n_cells() {
                let g2 = tri_g(&geo2, tc);
                let inv_mur = 1.0 / mur2[tc];
                mesh2.cell_dofs(tc, port_order2, &mut pd);
                let nl = pd.len();
                for (q, l2) in q2.lam.iter().enumerate() {
                    edge_basis(l2, &g2, &cd2.sign[tc], port_order2, &mut wa, &mut ca);
                    let (mut ea, mut eb) = ([0.0; 2], [0.0; 2]);
                    for s in 0..nloc2 {
                        let gd = cd2.gdofs[tc][s];
                        ea[0] += et_a[gd] * wa[s][0];
                        ea[1] += et_a[gd] * wa[s][1];
                        eb[0] += et_b[gd] * wa[s][0];
                        eb[1] += et_b[gd] * wa[s][1];
                    }
                    let (_, ref dn) = tab_phi[q];
                    for a in 0..nl {
                        let pf = phi_b[pd[a]];
                        for k in 0..3 {
                            eb[0] += pf * dn[a * 3 + k] * geo2.g[tc * 6 + k * 2];
                            eb[1] += pf * dn[a * 3 + k] * geo2.g[tc * 6 + k * 2 + 1];
                        }
                    }
                    acc += q2.w[q] * geo2.vol[tc] * inv_mur * (ea[0] * eb[0] + ea[1] * eb[1]);
                }
            }
            acc
        };

        let norm_sq = overlap_2d_eh(&et_mid, &et_mid, &phi_mid);
        let h_sign = if norm_sq < 0.0 { -1.0 } else { 1.0 };
        let e_scale = 1.0 / norm_sq.abs().max(1e-30).sqrt();
        for v in &mut et_mid {
            *v *= e_scale;
        }
        for v in &mut phi_mid {
            *v *= e_scale;
        }

        // Canonical +/- sign alignment so opposite parallel port planes share identical mode sign.
        {
            let mut wa = vec![[0.0; 2]; nloc2];
            let mut ca = vec![0.0; nloc2];
            let (mut u_c, mut v_c, mut area_tot) = (0.0, 0.0, 0.0);
            for tc in 0..mesh2.n_cells() {
                let cv = mesh2.cell(tc);
                let (p0, p1, p2) =
                    (mesh2.point(cv[0] as usize), mesh2.point(cv[1] as usize), mesh2.point(cv[2] as usize));
                for (q, l2) in q2.lam.iter().enumerate() {
                    let wq = q2.w[q] * geo2.vol[tc];
                    u_c += wq * (l2[0] * p0[0] + l2[1] * p1[0] + l2[2] * p2[0]);
                    v_c += wq * (l2[0] * p0[1] + l2[1] * p1[1] + l2[2] * p2[1]);
                    area_tot += wq;
                }
            }
            u_c /= area_tot.max(1e-300);
            v_c /= area_tot.max(1e-300);
            let span = area_tot.sqrt().max(1e-12);
            let (mut m0, mut m1, mut peak_val, mut peak_mag2) = (0.0, 0.0, 0.0, -1.0);
            for tc in 0..mesh2.n_cells() {
                let cv = mesh2.cell(tc);
                let (p0, p1, p2) =
                    (mesh2.point(cv[0] as usize), mesh2.point(cv[1] as usize), mesh2.point(cv[2] as usize));
                let g2 = tri_g(&geo2, tc);
                for (q, l2) in q2.lam.iter().enumerate() {
                    let uq = (l2[0] * p0[0] + l2[1] * p1[0] + l2[2] * p2[0] - u_c) / span;
                    let vq = (l2[0] * p0[1] + l2[1] * p1[1] + l2[2] * p2[1] - v_c) / span;
                    let wq = q2.w[q] * geo2.vol[tc];
                    edge_basis(l2, &g2, &cd2.sign[tc], port_order2, &mut wa, &mut ca);
                    let (mut eu, mut ev) = (0.0, 0.0);
                    for s in 0..nloc2 {
                        let coef = et_mid[cd2.gdofs[tc][s]];
                        eu += coef * wa[s][0];
                        ev += coef * wa[s][1];
                    }
                    let proj = eu + std::f64::consts::FRAC_1_PI * ev;
                    m0 += wq * proj;
                    m1 += wq * (uq + 0.2718281828 * vq) * proj;
                    let mag2 = eu * eu + ev * ev;
                    if mag2 > peak_mag2 + 1e-12 && proj.abs() > 1e-6 * mag2.sqrt() {
                        peak_mag2 = mag2;
                        peak_val = proj;
                    }
                }
            }
            let score = if m0.abs() > 1e-4 * span {
                m0
            } else if m1.abs() > 1e-5 * span {
                m1
            } else {
                peak_val
            };
            if score < 0.0 {
                for v in &mut et_mid {
                    *v = -*v;
                }
                for v in &mut phi_mid {
                    *v = -*v;
                }
            }
        }

        let mut min_mode_overlap = 1.0_f64;
        let mut eigen_residuals = vec![mid_res];
        let beta2_samples = if (f_max - f_min).abs() <= 1e-9 * f_mid.max(1.0) {
            [beta2_mid, beta2_mid, beta2_mid]
        } else {
            let track_at = |fa: f64| -> Result<(f64, f64, f64), String> {
                let cands = solve_2d_sorted(fa)?;
                let mut best_ov = -1.0_f64;
                let mut best_b2 = beta2_mid;
                let mut best_res = mid_res;
                for (b2, et_c, _phi_c, r) in cands {
                    let ov = overlap_2d_eh(&et_c, &et_mid, &phi_mid).abs();
                    if ov > best_ov {
                        best_ov = ov;
                        best_b2 = b2;
                        best_res = r;
                    }
                }
                Ok((best_b2, best_ov.max(0.0), best_res))
            };
            let (b2_min, ov_min, res_min) = track_at(f_min)?;
            let (b2_max, ov_max, res_max) = track_at(f_max)?;
            min_mode_overlap = ov_min.min(ov_max);
            eigen_residuals.push(res_min);
            eigen_residuals.push(res_max);
            [b2_min, beta2_mid, b2_max]
        };
        let beta2_poly = fit_beta2_poly(anchor_fs, beta2_samples);
        let max_eigen_residual = eigen_residuals.iter().copied().fold(0.0_f64, f64::max);
        if min_mode_overlap < 0.80 {
            warnings.push(DiagnosticWarning {
                code: "waveport_mode_overlap_low".into(),
                severity: DiagnosticSeverity::Error,
                message: format!(
                    "waveport '{}' mode {} modal overlap dropped to {:.3} (< 0.80) across sweep endpoints",
                    bc.name, bc.mode, min_mode_overlap
                ),
            });
        } else if min_mode_overlap < 0.90 {
            warnings.push(DiagnosticWarning {
                code: "waveport_mode_overlap_low".into(),
                severity: DiagnosticSeverity::Warning,
                message: format!(
                    "waveport '{}' mode {} modal overlap dropped to {:.3} (< 0.90) across sweep endpoints",
                    bc.name, bc.mode, min_mode_overlap
                ),
            });
        }
        let omega_mid = (2.0 * PI * f_mid).max(1e-30);
        let k0_mid = (omega_mid / C0).max(1e-30);
        let beta_mid = beta2_mid.sqrt();
        let n_eff_mid = beta_mid / k0_mid;
        let z_wave_mid = (omega_mid * MU0 / beta_mid).max(1e-12);

        let b_full = integrate_b_over_child_tris(&|tc, lam, pd| {
            let mut w2 = vec![[0.0; 2]; nloc2];
            let mut curl2 = vec![0.0; nloc2];
            let g2 = tri_g(&geo2, tc);
            edge_basis(lam, &g2, &cd2.sign[tc], port_order2, &mut w2, &mut curl2);
            let mut h2 = [0.0; 2];
            for s in 0..nloc2 {
                let cf = et_mid[cd2.gdofs[tc][s]];
                h2[0] += cf * w2[s][0];
                h2[1] += cf * w2[s][1];
            }
            mesh2.cell_dofs(tc, port_order2, pd);
            let (_, dn) = femcore::fem::shape(lam, port_order2);
            for (a, &dof) in pd.iter().enumerate() {
                let pf = phi_mid[dof];
                for k in 0..3 {
                    h2[0] += pf * dn[a * 3 + k] * geo2.g[tc * 6 + k * 2];
                    h2[1] += pf * dn[a * 3 + k] * geo2.g[tc * 6 + k * 2 + 1];
                }
            }
            [h_sign * h2[0], h_sign * h2[1]]
        });

        out.push(AssembledWavePort {
            bc: bc.clone(),
            n_out,
            u_hat,
            v_hat,
            triangles: p_tris,
            b_full,
            b_red: Vec::new(),
            w_full: RCsr::zeros(n, n),
            w_red: RCsr::zeros(0, 0),
            beta2_poly,
            min_mode_overlap,
            max_eigen_residual,
            eigen_residuals,
            warnings,
            is_tem: false,
            z0_tem_ohm: None,
            tem_c_per_m: None,
            tem_l_per_m: None,
            conductor_loops,
            n_eff_mid,
            z_wave_mid_ohm: z_wave_mid,
            interior_huygens: None,
            b_complex_full: None,
            b_complex_red: None,
            beta2_poly_c: None,
        });
    }
    Ok(out)
}

fn assemble_sigma_damp_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    materials: &femcore::props::Materials,
    pml_cells: &[bool],
) -> RCsr {
    if !materials.has_conductive_loss() {
        return RCsr::zeros(hc_dm.n_dofs, hc_dm.n_dofs);
    }
    let sigma_eta =
        DomainTable::try_from_cell_labels(&mixed.cell_labels, [[0.0; 3]; 3], |d| -> Result<[[f64; 3]; 3], String> {
            let mut t = materials.sigma_tensor(d);
            for row in &mut t {
                for v in row {
                    *v *= ETA0;
                }
            }
            Ok(t)
        })
        .expect("sigma_tensor lookup is infallible");
    let sigma_prop = CellProp::from_domain(sigma_eta);
    let nc = mixed.n_cells();
    let zeros = vec![[[0.0_f64; 3]; 3]; nc];
    let sig_cells: Vec<[[f64; 3]; 3]> = (0..nc)
        .map(|ci| if pml_cells[ci] { [[0.0; 3]; 3] } else { *sigma_prop.get_cell(&mixed.cell_labels, ci) })
        .collect();
    let (_, m_sig) = assemble_hcurl_3d_real_aniso(mixed, hc_dm, &zeros, &sig_cells);
    m_sig
}

fn point_in_tet(a: [[f64; 3]; 4], p: [f64; 3]) -> bool {
    let vol =
        |p0: [f64; 3], p1: [f64; 3], p2: [f64; 3], p3: [f64; 3]| dot3(sub3(p1, p0), cross3(sub3(p2, p0), sub3(p3, p0)));
    let v0 = vol(a[0], a[1], a[2], a[3]);
    if v0.abs() < 1e-300 {
        return false;
    }
    let l = [
        vol(p, a[1], a[2], a[3]) / v0,
        vol(a[0], p, a[2], a[3]) / v0,
        vol(a[0], a[1], p, a[3]) / v0,
        vol(a[0], a[1], a[2], p) / v0,
    ];
    l.iter().all(|&x| x >= -1e-9)
}

fn point_in_mixed_cell(mixed: &MixedDiscretisation, ci: usize, p: [f64; 3]) -> bool {
    let cv = mixed.cell(ci);
    let pt = |k: usize| mixed.point3(cv[k] as usize);
    match mixed.cell_type(ci) {
        CellType::Tet => point_in_tet([pt(0), pt(1), pt(2), pt(3)], p),
        CellType::Prism => {
            let v = [pt(0), pt(1), pt(2), pt(3), pt(4), pt(5)];
            point_in_tet([v[0], v[1], v[2], v[5]], p)
                || point_in_tet([v[0], v[1], v[5], v[4]], p)
                || point_in_tet([v[0], v[4], v[5], v[3]], p)
        }
        CellType::Hex => {
            let v = [pt(0), pt(1), pt(2), pt(3), pt(4), pt(5), pt(6), pt(7)];
            point_in_tet([v[0], v[1], v[2], v[6]], p)
                || point_in_tet([v[0], v[1], v[6], v[5]], p)
                || point_in_tet([v[0], v[5], v[6], v[4]], p)
                || point_in_tet([v[0], v[2], v[3], v[6]], p)
                || point_in_tet([v[0], v[3], v[7], v[6]], p)
                || point_in_tet([v[0], v[7], v[4], v[6]], p)
        }
        _ => false,
    }
}

fn assemble_scattered_rhs_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    spec: &ExcitationSpec,
    prep: &PreparedExcitation,
    eps: CellRef<'_, C3>,
    mu_inv: CellRef<'_, C3>,
    pml_cells: &[bool],
) -> Result<Vec<C>, String> {
    let k0 = prep.omega / C0;
    let k02 = k0 * k0;
    let mut b = vec![c(0.0, 0.0); hc_dm.n_dofs];
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let dip_pos = prep.dipole_position();

    for ci in 0..mixed.n_cells() {
        if pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        if !spec.domains.is_empty() && !spec.domains.contains(&mixed.cell_labels[ci]) {
            continue;
        }
        let (de, dm, nz) = contrast(
            eps.get_cell(&mixed.cell_labels, ci),
            mu_inv.get_cell(&mixed.cell_labels, ci),
            spec.eps_bg,
            spec.mu_bg,
        );
        if !nz {
            continue;
        }
        if let Some(pos) = dip_pos {
            if point_in_mixed_cell(mixed, ci, pos) {
                return Err(format!(
                    "excitation '{}': the dipole lies inside contrast cell {ci} (domain {}); place it in the background or restrict 'on' to the scatterer domains",
                    spec.name, mixed.cell_labels[ci]
                ));
            }
        }
        let ct = mixed.cell_type(ci);
        let ord = hc_dm.cell_orders(mixed, ci);
        let orient = hc_dm.cell_orientation(ci);
        let max_ord = cell_max_order(ct, &ord) as usize;
        let qdeg = (2 * max_ord + 4).min(16);
        let rule = hp_quad_rule(ct, qdeg);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let cdofs = hc_dm.cell_dofs(ci);
        let nloc = cdofs.len();
        let mut w_ref = vec![[0.0; 3]; nloc];
        let mut c_ref = vec![[0.0; 3]; nloc];
        let mut fe = vec![c(0.0, 0.0); nloc];

        for (xi, &w_qref) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            let wq = w_qref * jac.det.abs();
            let inv_det = 1.0 / jac.det;
            let (e_inc, curl_inc) = prep.field(jac.x);
            let s_e = c3_mul_vec(&de, e_inc);
            let s_c = c3_mul_vec(&dm, curl_inc);
            eval_hcurl_into(ct, &ord, orient, *xi, &mut w_ref, &mut c_ref);
            let jit = &jac.j_inv_t;
            let jj = &jac.j;
            for s in 0..nloc {
                let wr = w_ref[s];
                let cr = c_ref[s];
                let w_phys = [
                    wr[0] * jit[0][0] + wr[1] * jit[0][1] + wr[2] * jit[0][2],
                    wr[0] * jit[1][0] + wr[1] * jit[1][1] + wr[2] * jit[1][2],
                    wr[0] * jit[2][0] + wr[1] * jit[2][1] + wr[2] * jit[2][2],
                ];
                let c_phys = [
                    (cr[0] * jj[0][0] + cr[1] * jj[0][1] + cr[2] * jj[0][2]) * inv_det,
                    (cr[0] * jj[1][0] + cr[1] * jj[1][1] + cr[2] * jj[1][2]) * inv_det,
                    (cr[0] * jj[2][0] + cr[1] * jj[2][1] + cr[2] * jj[2][2]) * inv_det,
                ];
                let we = s_e[0] * w_phys[0] + s_e[1] * w_phys[1] + s_e[2] * w_phys[2];
                let wc = s_c[0] * c_phys[0] + s_c[1] * c_phys[1] + s_c[2] * c_phys[2];
                fe[s] += (we * k02 - wc) * wq;
            }
        }
        for (s, &gd) in cdofs.iter().enumerate() {
            b[gd] += fe[s];
        }
    }
    if b.iter().any(|z| !(z.re.is_finite() && z.im.is_finite())) {
        return Err(format!("excitation '{}': the scattered-field load vector is not finite", spec.name));
    }
    Ok(b)
}

#[allow(clippy::too_many_arguments)]
fn excitation_volume_powers_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    spec: &ExcitationSpec,
    prep: &PreparedExcitation,
    eps: CellRef<'_, C3>,
    mu_inv: CellRef<'_, C3>,
    pml_cells: &[bool],
    x_scat_full: &[C],
) -> (f64, f64) {
    let omega = prep.omega;
    let mut p_abs = 0.0_f64;
    let mut p_ext = 0.0_f64;
    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    for ci in 0..mixed.n_cells() {
        if pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let ep_ci = eps.get_cell(&mixed.cell_labels, ci);
        let mu_ci = mu_inv.get_cell(&mixed.cell_labels, ci);
        let (de, _, has_contrast) = contrast(ep_ci, mu_ci, spec.eps_bg, spec.mu_bg);
        let is_contrast = has_contrast && (spec.domains.is_empty() || spec.domains.contains(&mixed.cell_labels[ci]));
        let is_lossy =
            ep_ci.iter().flatten().any(|z| z.im.abs() > 0.0) || mu_ci.iter().flatten().any(|z| z.im.abs() > 0.0);
        if !is_contrast && !is_lossy {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let ord = hc_dm.cell_orders(mixed, ci);
        let orient = hc_dm.cell_orientation(ci);
        let max_ord = cell_max_order(ct, &ord) as usize;
        let qdeg = (2 * max_ord + 4).min(16);
        let rule = hp_quad_rule(ct, qdeg);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let cdofs = hc_dm.cell_dofs(ci);
        let nloc = cdofs.len();
        let mut w_ref = vec![[0.0; 3]; nloc];
        let mut c_ref = vec![[0.0; 3]; nloc];

        for (xi, &w_qref) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            let wq = w_qref * jac.det.abs();
            let inv_det = 1.0 / jac.det;
            eval_hcurl_into(ct, &ord, orient, *xi, &mut w_ref, &mut c_ref);
            let mut er = [c(0.0, 0.0); 3];
            let mut cr = [c(0.0, 0.0); 3];
            for (s, &gd) in cdofs.iter().enumerate() {
                let coef = x_scat_full[gd];
                for k in 0..3 {
                    er[k] += coef * w_ref[s][k];
                    cr[k] += coef * c_ref[s][k];
                }
            }
            let jit = &jac.j_inv_t;
            let jj = &jac.j;
            let es = [
                er[0] * jit[0][0] + er[1] * jit[0][1] + er[2] * jit[0][2],
                er[0] * jit[1][0] + er[1] * jit[1][1] + er[2] * jit[1][2],
                er[0] * jit[2][0] + er[1] * jit[2][1] + er[2] * jit[2][2],
            ];
            let cs = [
                (cr[0] * jj[0][0] + cr[1] * jj[0][1] + cr[2] * jj[0][2]) * inv_det,
                (cr[0] * jj[1][0] + cr[1] * jj[1][1] + cr[2] * jj[1][2]) * inv_det,
                (cr[0] * jj[2][0] + cr[1] * jj[2][1] + cr[2] * jj[2][2]) * inv_det,
            ];
            let (e_inc, curl_inc) = prep.field(jac.x);
            let e_tot = [es[0] + e_inc[0], es[1] + e_inc[1], es[2] + e_inc[2]];
            let curl_tot = [cs[0] + curl_inc[0], cs[1] + curl_inc[1], cs[2] + curl_inc[2]];
            let ee = c3_mul_vec(ep_ci, e_tot);
            let q_e = e_tot[0].conj() * ee[0] + e_tot[1].conj() * ee[1] + e_tot[2].conj() * ee[2];
            let mc = c3_mul_vec(mu_ci, curl_tot);
            let q_m = curl_tot[0].conj() * mc[0] + curl_tot[1].conj() * mc[1] + curl_tot[2].conj() * mc[2];
            p_abs += (-0.5 * omega * EPS0 * q_e.im + 0.5 * q_m.im / (omega * MU0)) * wq;
            if is_contrast {
                let dee = c3_mul_vec(&de, e_tot);
                let q = e_inc[0].conj() * dee[0] + e_inc[1].conj() * dee[1] + e_inc[2].conj() * dee[2];
                let mut ext = -0.5 * omega * EPS0 * q.im;
                let mu_c = c(1.0, 0.0) / mu_ci[0][0];
                let dmu = mu_c - c(spec.mu_bg, 0.0);
                if dmu.norm() > 1e-12 {
                    let h_tot = {
                        let pf = c(0.0, 1.0 / (omega * MU0)) / mu_c;
                        [curl_tot[0] * pf, curl_tot[1] * pf, curl_tot[2] * pf]
                    };
                    let h_inc = {
                        let pf = c(0.0, 1.0 / (omega * MU0 * spec.mu_bg));
                        [curl_inc[0] * pf, curl_inc[1] * pf, curl_inc[2] * pf]
                    };
                    let qh = h_inc[0].conj() * h_tot[0] + h_inc[1].conj() * h_tot[1] + h_inc[2].conj() * h_tot[2];
                    ext += -0.5 * omega * MU0 * (dmu * qh).im;
                }
                p_ext += ext * wq;
            }
        }
    }
    (p_abs, p_ext)
}

fn compute_volume_loss_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    x_full: &[C],
    e_p2: &[[C; 3]],
    sampler: &P2HCurlSampler,
    freq_hz: f64,
    pml_cells: &[bool],
    eps_im_eff: CellRef<'_, [[f64; 3]; 3]>,
) -> (Vec<f64>, f64) {
    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let pref = 0.5 * omega * EPS0;
    let nc = mixed.n_cells();
    let stride = sampler.stride;
    let space = sampler.space;

    let mut q_nodes = vec![f64::NAN; nc * stride];
    for ci in 0..nc {
        let cell_nloc = lagrange_nloc(mixed.cell_type(ci), space);
        let base = ci * stride;
        if pml_cells[ci] {
            for a in 0..cell_nloc {
                q_nodes[base + a] = 0.0;
            }
            continue;
        }
        let eim = eps_im_eff.get_cell(&mixed.cell_labels, ci);
        for a in 0..cell_nloc {
            let eq = e_p2[base + a];
            if eq[0].is_finite() {
                let mut acc = 0.0_f64;
                for r in 0..3 {
                    for s in 0..3 {
                        acc += eim[r][s] * (eq[r].conj() * eq[s]).re;
                    }
                }
                q_nodes[base + a] = (pref * acc).max(0.0);
            }
        }
    }
    let q_opt = node_average_mixed(mixed, &q_nodes, 1, space);

    // Exact degree-p integrated P_loss (W).
    let (cell_slots, tables) = build_quad_hcurl_tables(mixed, hc_dm);
    let mut p_loss = 0.0_f64;
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for ci in 0..nc {
        if pml_cells[ci] {
            continue;
        }
        let eim = eps_im_eff.get_cell(&mixed.cell_labels, ci);
        if eim.iter().flatten().all(|&v| v == 0.0) {
            continue;
        }
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let qt = &tables[cell_slots[ci]];
        let cdofs = hc_dm.cell_dofs(ci);
        for (q, (xi, &w_ref)) in qt.pts.iter().zip(&qt.w).enumerate() {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            let jit = &jac.j_inv_t;
            let wq = w_ref * jac.det.abs();
            let row = q * qt.ref_tab.nloc;
            let mut e_ref = [c(0.0, 0.0); 3];
            for (a, &gd) in cdofs.iter().enumerate() {
                let cf = x_full[gd];
                let wr = qt.ref_tab.vals[row + a];
                for k in 0..3 {
                    e_ref[k] += cf * wr[k];
                }
            }
            let eq = [
                e_ref[0] * jit[0][0] + e_ref[1] * jit[0][1] + e_ref[2] * jit[0][2],
                e_ref[0] * jit[1][0] + e_ref[1] * jit[1][1] + e_ref[2] * jit[1][2],
                e_ref[0] * jit[2][0] + e_ref[1] * jit[2][1] + e_ref[2] * jit[2][2],
            ];
            let mut acc = 0.0_f64;
            for r in 0..3 {
                for s in 0..3 {
                    acc += eim[r][s] * (eq[r].conj() * eq[s]).re;
                }
            }
            p_loss += pref * acc.max(0.0) * wq;
        }
    }
    (q_opt, p_loss)
}

#[allow(clippy::too_many_arguments)]
fn build_driven_solution_hp(
    mixed: &MixedDiscretisation,
    sampler: &P2HCurlSampler,
    asm: &DrivenAssembly,
    freq_hz: f64,
    e: &[[C; 3]],
    curl_e: &[[C; 3]],
    label: String,
) -> Solution {
    let space = sampler.space;
    let stride = sampler.stride;
    let nc = mixed.n_cells();

    let big = e.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
        if z.norm() > m.norm() {
            z
        } else {
            m
        }
    });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = e
        .iter()
        .map(|v| if v[0].is_finite() { (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt() } else { f64::NAN })
        .collect();
    let s = 1.0 / mag.iter().copied().filter(|x| x.is_finite()).fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| {
        let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
        node_average_mixed(mixed, &scaled, 1, space)
    };
    let rot_re = |k: usize| -> Vec<f64> {
        e.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
    };

    let mut fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(rot_re(0))),
        Field::scalar("Re Ey", "a.u.", avg(rot_re(1))),
        Field::scalar("Re Ez", "a.u.", avg(rot_re(2))),
    ];
    for f in &mut fields {
        f.sample_order = Some(2);
    }

    let mut cells = CellFields::new_mixed(mixed, 2);
    for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
        let z: Vec<C> = e.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "V/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
    }

    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let h_prefactor = c(0.0, 1.0 / (omega * MU0));
    let mut h_field = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
    for mc in 0..nc {
        let cell_nloc = lagrange_nloc(mixed.cell_type(mc), space);
        let mui = c(1.0 / *asm.mur_phys.get_cell(&mixed.cell_labels, mc), 0.0);
        for a in 0..cell_nloc {
            let idx = mc * stride + a;
            let ce = curl_e[idx];
            if ce[0].is_finite() {
                h_field[idx] = if asm.is_non_symmetric {
                    let mce = c3_mul_vec(asm.mu_inv.get_cell(&mixed.cell_labels, mc), ce);
                    [mce[0] * h_prefactor, mce[1] * h_prefactor, mce[2] * h_prefactor]
                } else {
                    [ce[0] * mui * h_prefactor, ce[1] * mui * h_prefactor, ce[2] * mui * h_prefactor]
                };
            }
        }
    }
    for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
        let z: Vec<C> = h_field.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
    }

    Solution {
        label,
        fields,
        cell_fields: cell_fields_of_with_order(&cells, Some(2)),
        value: Some(freq_hz),
        eigenvalue: None,
    }
}

#[allow(clippy::too_many_arguments)]
fn build_excitation_solution_hp(
    mixed: &MixedDiscretisation,
    sampler: &P2HCurlSampler,
    asm: &DrivenAssembly,
    exc: &ExcitationSpec,
    prep: &PreparedExcitation,
    freq_hz: f64,
    es_in: &[[C; 3]],
    curl_es_in: &[[C; 3]],
    label: String,
) -> Solution {
    let space = sampler.space;
    let stride = sampler.stride;
    let nc = mixed.n_cells();
    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let nan3 = [c(f64::NAN, f64::NAN); 3];
    let mut es = vec![nan3; nc * stride];
    let mut et = vec![nan3; nc * stride];
    let mut hs = vec![nan3; nc * stride];
    let mut ht = vec![nan3; nc * stride];
    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    for ci in 0..nc {
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let refs = &sampler.ref_nodes[ct.code() as usize];
        let base = ci * stride;
        let mui = 1.0 / *asm.mur_phys.get_cell(&mixed.cell_labels, ci);
        let pref = c(0.0, mui / (omega * MU0));
        for (a, xi) in refs.iter().enumerate() {
            let idx = base + a;
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            let (e_inc, curl_inc) = prep.field(jac.x);
            let h_inc = prep.h_field(curl_inc);
            let ev = es_in[idx];
            let cv = curl_es_in[idx];
            for kk in 0..3 {
                et[idx][kk] = ev[kk] + e_inc[kk];
                ht[idx][kk] = (cv[kk] + curl_inc[kk]) * pref;
                es[idx][kk] = ev[kk];
                hs[idx][kk] = ht[idx][kk] - h_inc[kk];
            }
        }
    }
    let big = et.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
        if z.norm() > m.norm() {
            z
        } else {
            m
        }
    });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = et
        .iter()
        .map(|v| if v[0].is_finite() { (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt() } else { f64::NAN })
        .collect();
    let s = 1.0 / mag.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| {
        let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
        node_average_mixed(mixed, &scaled, 1, space)
    };
    let rot_re = |k: usize| -> Vec<f64> {
        et.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
    };
    let mut fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(rot_re(0))),
        Field::scalar("Re Ey", "a.u.", avg(rot_re(1))),
        Field::scalar("Re Ez", "a.u.", avg(rot_re(2))),
    ];
    for f in &mut fields {
        f.sample_order = Some(2);
    }
    let mut cells = CellFields::new_mixed(mixed, 2);
    let mut push = |prefix: &str, unit: &str, data: &[[C; 3]]| {
        for (k, comp) in ["x", "y", "z"].iter().enumerate() {
            cells.push_complex(
                format!("{prefix}{comp}"),
                unit,
                data.iter().map(|v| v[k].re).collect(),
                data.iter().map(|v| v[k].im).collect(),
            );
        }
    };
    push("E", "V/m", &et);
    push("H", "A/m", &ht);
    if exc.keep_scattered {
        push("Es", "V/m", &es);
        push("Hs", "A/m", &hs);
    }
    Solution {
        label,
        fields,
        cell_fields: cell_fields_of_with_order(&cells, Some(2)),
        value: Some(freq_hz),
        eigenvalue: None,
    }
}

fn eval_driven_hp_with_excitations(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    asm: &DrivenAssembly,
    freqs_hz: &[f64],
) -> Result<crate::driven::DrivenSweepCoreOut, String> {
    let n_points = freqs_hz.len();
    let omegas: Vec<f64> = freqs_hz.iter().map(|&f| 2.0 * PI * f).collect();
    let p_ports = asm.ports.len();
    let n_exc = asm.excitations.len();
    let non_sym = !PromOperator::is_symmetric(asm);

    let mut diag = crate::diag::EmsDiag::new("direct_lu");
    diag.warnings.extend(asm.init_warnings.iter().cloned());
    for wp in &asm.waveports {
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(wp.max_eigen_residual);
        diag.warnings.extend(wp.warnings.iter().cloned());
    }
    let (explicit_snapshot_indices, snapshot_warnings) = resolve_store_field_indices(freqs_hz, &asm.store_fields_at);
    diag.warnings.extend(snapshot_warnings);
    let field_freqs = excitation_field_freqs(freqs_hz, n_exc, &asm.store_fields_at);
    let keep_all_port_fields = asm.store_fields_at.is_empty() && p_ports > 0 && n_exc == 0 && n_points <= 8;
    let store_port_indices: BTreeSet<usize> = if p_ports > 0 && n_exc == 0 {
        if !asm.store_fields_at.is_empty() {
            explicit_snapshot_indices
        } else if keep_all_port_fields {
            (0..n_points).collect()
        } else {
            BTreeSet::new()
        }
    } else {
        BTreeSet::new()
    };

    let mut sp = SparseDrivenSolver::new_with_symmetry(&asm.solver, asm.blr_tol, non_sym);
    let mut z0_ohm = Vec::with_capacity(n_points);
    let mut s_matrix = Vec::with_capacity(n_points);
    let mut z_matrix = Vec::with_capacity(n_points);
    let mut y_matrix = Vec::with_capacity(n_points);
    let mut port_fields = Vec::new();
    let mut exc_records = Vec::with_capacity(n_points);
    let mut rep_freq_idx = n_points / 2;
    let mut rep_x_red = vec![c(0.0, 0.0); asm.nred];
    let mut min_s_metric = f64::INFINITY;
    let mut max_passivity = 0.0_f64;
    let mut max_reciprocity = 0.0_f64;
    let mut max_conv_res = 0.0_f64;
    let mut worst_bw = 0.0_f64;
    let mut per_freq_res = Vec::with_capacity(n_points);

    for (k, &w) in omegas.iter().enumerate() {
        femcore::progress::check()?;
        let a_mat = asm.assemble_matrix_at_with_c_checked(w, None)?;
        sp.update_matrix(&a_mat)?;

        let mut z_wave_k = Vec::with_capacity(p_ports);
        let mut z_phys_k = Vec::with_capacity(p_ports);
        let mut z_circ_k = Vec::with_capacity(p_ports);
        let mut z0_pairs_k = Vec::with_capacity(p_ports);
        let mut rhs_cols = Vec::with_capacity(p_ports + n_exc);
        for port in &asm.ports {
            let (z_wave_p, _, _, _) = port.excitation_coeffs_complex(w, &asm.waveports, &asm.floquet_ports);
            let z_phys_p = port.phys_z0(z_wave_p.re, &asm.waveports);
            let z_circ_p = port.circuit_z0(z_wave_p.re, &asm.waveports);
            z_wave_k.push(z_wave_p);
            z_phys_k.push(z_phys_p);
            z_circ_k.push(z_circ_p);
            z0_pairs_k.push([z_circ_p, 0.0]);
            rhs_cols.push(port.build_rhs_hat(asm.n_sys(), w, c(1.0, 0.0), &asm.waveports, &asm.floquet_ports));
        }
        z0_ohm.push(z0_pairs_k);

        let mut preps = Vec::with_capacity(n_exc);
        for exc in &asm.excitations {
            let prep = exc
                .excitation
                .prepare(w, exc.eps_bg, exc.mu_bg)
                .map_err(|e| format!("excitation '{}': {e}", exc.name))?;
            let b_full = assemble_scattered_rhs_hp(
                mixed,
                hc_dm,
                exc,
                &prep,
                asm.eps_cells.as_ref(),
                asm.mu_inv.as_ref(),
                &asm.pml_cells,
            )?;
            let b_red = asm.red.restrict_rhs(&b_full);
            let mut col: Vec<C> = b_red.iter().zip(&asm.d_ruiz[..asm.nred]).map(|(&v, &d)| v * d).collect();
            col.resize(asm.n_sys(), c(0.0, 0.0));
            rhs_cols.push(col);
            preps.push(prep);
        }

        let (mut y_cols, chk) = sp.solve_many_checked(&a_mat, &rhs_cols)?;
        let bw = backward_residual_many(&a_mat, &rhs_cols, &y_cols).max(chk.algebraic_residual);
        diag.absorb_direct(&chk);
        per_freq_res.push(bw);
        worst_bw = worst_bw.max(bw);

        let exc_cols = y_cols.split_off(p_ports);
        let sf = asm.symmetry_factor;
        let keep_fields = field_freqs.contains(&k);
        let recs: Vec<ExcitationRecord> = asm
            .excitations
            .iter()
            .zip(&preps)
            .zip(&exc_cols)
            .map(|((exc, prep), y_hat)| {
                let x_red: Vec<C> =
                    y_hat.iter().take(asm.nred).zip(&asm.d_ruiz[..asm.nred]).map(|(&y, &d)| y * d).collect();
                let x_full = asm.red.expand(&x_red);
                let (p_abs, p_ext) = excitation_volume_powers_hp(
                    mixed,
                    hc_dm,
                    exc,
                    prep,
                    asm.eps_cells.as_ref(),
                    asm.mu_inv.as_ref(),
                    &asm.pml_cells,
                    &x_full,
                );
                let p_sca_pml = pml_absorbed_power(asm, w, &x_red);
                ExcitationRecord {
                    p_abs: sf * p_abs,
                    p_ext: sf * p_ext,
                    p_sca_pml: sf * p_sca_pml,
                    intensity: prep.plane_wave_intensity(),
                    p_dipole_bg: prep.dipole_power(),
                    x_red: keep_fields.then_some(x_red),
                }
            })
            .collect();
        exc_records.push(recs);

        let mut s_k = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
        for p in 0..p_ports {
            for q in 0..p_ports {
                s_k[p][q] = asm.ports[p].eval_s_entry(p == q, w, z_wave_k[p], &y_cols[q]);
            }
        }
        let metric = match p_ports {
            0 => 0.0,
            1 => s_k[0][0].norm(),
            _ => s_k[1][0].norm(),
        };
        if p_ports > 0 && (metric < min_s_metric || store_port_indices.contains(&k)) {
            let x_red_k: Vec<C> =
                y_cols[0].iter().take(asm.nred).zip(&asm.d_ruiz[..asm.nred]).map(|(&yi, &di)| yi * di).collect();
            if metric < min_s_metric {
                min_s_metric = metric;
                rep_freq_idx = k;
                rep_x_red = x_red_k.clone();
            }
            if store_port_indices.contains(&k) {
                port_fields.push((k, x_red_k));
            }
        }
        let (pass_k, recip_k, s_out, z_out, y_out, rep) = postprocess_port_matrices(&s_k, &z_phys_k, &z_circ_k);
        max_passivity = max_passivity.max(pass_k);
        max_reciprocity = max_reciprocity.max(recip_k);
        max_conv_res = max_conv_res.max(rep.max_solve_residual);
        s_matrix.push(s_out);
        z_matrix.push(z_out);
        y_matrix.push(y_out);
    }

    let symbolic_count = sp.symbolic_count();
    let backend_name = sp.backend_name();
    drop(sp);
    diag.solver_kind = backend_name.clone();
    diag.per_mode_residuals = per_freq_res;
    diag.max_algebraic_residual = diag.max_algebraic_residual.max(worst_bw).max(max_conv_res);
    diag.warnings.push(DiagnosticWarning {
        code: "s_matrix_passivity_reciprocity".into(),
        severity: DiagnosticSeverity::Info,
        message: format!(
            "passivity max sigma_max(S) = {max_passivity:.6}, reciprocity max ||S - S^T||_F / max(||S||_F, 1) = {max_reciprocity:.2e}"
        ),
    });

    let f_res_hz = freqs_hz[rep_freq_idx];
    let s_dip_mag = match p_ports {
        0 => 1.0,
        1 => s_matrix[rep_freq_idx][0][0][0].hypot(s_matrix[rep_freq_idx][0][0][1]),
        _ => s_matrix[rep_freq_idx][1][0][0].hypot(s_matrix[rep_freq_idx][1][0][1]),
    };
    let s21_min_db = 20.0 * s_dip_mag.max(1e-30).log10();

    let driven_data = DrivenPortData {
        freqs_hz: freqs_hz.to_vec(),
        ports: asm.ports.iter().map(|p| p.name.clone()).collect(),
        z0_ohm,
        s_matrix,
        z_matrix,
        y_matrix,
        hdm_solves: n_points,
        rom_dim: 0,
        anchor_freqs_hz: freqs_hz.to_vec(),
        max_residual: worst_bw,
    };
    Ok(crate::driven::DrivenSweepCoreOut {
        driven_data,
        symbolic_count,
        backend_name,
        rom_sweep_seconds: 0.0,
        s21_min_db,
        f_res_hz,
        rep_freq_idx,
        rep_x_red,
        port_fields,
        diag,
        exc_records,
        circuit_rom: None,
    })
}

/// Solves a 3D `Study::Driven` problem at polynomial order `p = 3..=8` using `femcore::hp`
/// oriented hierarchical `H(curl)` elements, attaching full complex coefficient vectors in
/// [`HpModalData`] and P2-sampled physical plot/cell fields on [`SolveResult::solutions`].
pub fn solve_driven_hp(_mesh: &Mesh, mixed: &MixedDiscretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let mut tl = t0;
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    if mixed.dim != 3 {
        return Err("the driven study of EM waves needs a 3D mesh".into());
    }
    let Study::Driven {
        f_min: study_f_min,
        f_max: study_f_max,
        n_points: study_n_points,
        freqs_hz,
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        blr_tol,
        sweep_mode,
        aaa_tol,
    } = problem.study.clone()
    else {
        return Err("solve_driven_hp requires a Driven study".into());
    };
    if !crate::problem::DRIVEN_SWEEP_MODE_CHOICES.contains(&sweep_mode.as_str()) {
        return Err(format!("driven study: unknown sweep_mode '{sweep_mode}'"));
    }
    if !aaa_tol.is_finite() || aaa_tol <= 0.0 {
        return Err(format!("driven study requires finite aaa_tol > 0 (got {aaa_tol})"));
    }
    let (f_min, f_max, n_points) = if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        (fs[0], fs[fs.len() - 1], fs.len())
    } else {
        (study_f_min, study_f_max, study_n_points)
    };
    if problem.lumped_ports.is_empty() && problem.waveports.is_empty() && problem.excitations.is_empty() {
        return Err(
            "driven study requires at least one 'lumped_port' or 'waveport' boundary condition, or a scattered-field excitation"
                .into(),
        );
    }
    validate_port_contacts_3d_mixed(mixed, problem)?;

    let order = problem.order as u8;
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    if mats.is_non_symmetric && solver == "lblt" {
        return Err(
            "driven solver 'lblt' cannot be used with non-symmetric or gyrotropic material tensors (A != A^T); use 'auto' or 'direct'"
                .into(),
        );
    }
    let f0 = 0.5 * (f_min + f_max);

    let mut matches = Vec::with_capacity(problem.periodic.len());
    for p in &problem.periodic {
        matches.push(match_vertices_mixed(mixed, p)?);
    }
    let vkey = vertex_keys_mixed(mixed, &matches);
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, HpOrderSpec::uniform(mixed, order), vkey.clone());
    let n = hc_dm.n_dofs;
    let nc = mixed.n_cells();

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let lp_labels: Vec<i32> = problem.lumped_ports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let wp_labels: Vec<i32> = problem.waveports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let (sym_pec, sym_pmc) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;

    let mut fixed_set = BTreeSet::new();
    let mut default_pec_facets = 0usize;
    for f in 0..mixed.n_facets() {
        let label = mixed.facet_labels[f];
        let is_ext_pec = mixed.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec[f]
                || (!problem.pmc.contains(&label)
                    && !sym_pmc[f]
                    && !lp_labels.contains(&label)
                    && !wp_labels.contains(&label)
                    && !problem.radiation.contains(&label)));
        let is_int_pec = problem.pec.contains(&label);
        if is_ext_pec || is_int_pec {
            if is_ext_pec && !sym_pec[f] && !problem.pec.contains(&label) {
                default_pec_facets += 1;
            }
            fixed_set.extend(hc_dm.facet_dofs(mixed, f));
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let mut relations = Vec::new();
    for (p, mt) in problem.periodic.iter().zip(&matches) {
        relations.extend(hp_periodic_relations(mixed, &hc_dm, &mt.src_facets, &mt.map, p.phase)?);
    }
    let red = Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if nred == 0 {
        return Err("driven study has no free degrees of freedom after PEC constraints".into());
    }

    let mut init_warnings = Vec::new();
    if default_pec_facets > 0 {
        init_warnings.push(DiagnosticWarning {
            code: "unassigned_outer_faces_pec".into(),
            severity: DiagnosticSeverity::Info,
            message: format!(
                "{default_pec_facets} unassigned exterior facet(s) defaulted to PEC; assign radiation, pml, pmc, or port boundaries explicitly if open boundaries are intended"
            ),
        });
    }

    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, f0, false, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();

    let eps0_cells: Vec<C3> = (0..nc).map(|ci| *mats.eps_0.get_cell(&mixed.cell_labels, ci)).collect();
    let mu_inv0_cells: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
    let zero_c3 = [[c(0.0, 0.0); 3]; 3];
    let zero_m3 = [[0.0_f64; 3]; 3];

    let (k_tot_full, m_tot_full, pre_pml) = if has_pml {
        let (k_all, m_all) = assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
            if pml_cells[ci] {
                let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
                (m_t, e_t)
            } else {
                (mu_inv0_cells[ci], eps0_cells[ci])
            }
        });
        let (k_pml, m_pml) = assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
            if pml_cells[ci] {
                let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
                (m_t, e_t)
            } else {
                (zero_c3, zero_c3)
            }
        });
        let zeros_m3 = vec![zero_m3; nc];
        let eps_phys_cells: Vec<[[f64; 3]; 3]> = (0..nc)
            .map(|ci| if pml_cells[ci] { zero_m3 } else { *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci) })
            .collect();
        let eps_pml_u_cells: Vec<[[f64; 3]; 3]> = (0..nc)
            .map(|ci| if pml_cells[ci] { *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci) } else { zero_m3 })
            .collect();
        let (_, m_phys) = assemble_hcurl_3d_real_aniso(mixed, &hc_dm, &zeros_m3, &eps_phys_cells);
        let (_, m_pml_u) = assemble_hcurl_3d_real_aniso(mixed, &hc_dm, &zeros_m3, &eps_pml_u_cells);
        (k_all, m_all, Some((k_pml, m_pml, m_phys.to_complex(), m_pml_u.to_complex())))
    } else {
        let (k_all, m_all) =
            assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 0, |ci, _x| (mu_inv0_cells[ci], eps0_cells[ci]));
        (k_all, m_all, None)
    };
    lap(&mut tl, "driven3d(hp): volume assembly");

    let mut lumped_ports = assemble_lumped_ports_3d_hp(mixed, &hc_dm, &problem.pec, &problem.lumped_ports)?;
    let c_rad_full = assemble_radiation_abc_3d_hp(mixed, &hc_dm, &problem.pec, &problem.radiation, &mats)?;
    let mut waveports =
        assemble_waveports_3d_hp(mixed, &hc_dm, problem, &mats, has_pml.then_some(&pml_table), f_min, f_max)?;

    let mut c_tot_r_full = RCsr::zeros(n, n);
    for lp in &mut lumped_ports {
        lp.b_red = reduce_real_vec(&red, &lp.b_full);
        if lp.c_port_full.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&lp.c_port_full, 1.0);
        }
    }
    collect_weak_contact_warnings(&lumped_ports, &mut init_warnings);
    if c_rad_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_rad_full, 1.0);
    }
    let c_sigma_full = assemble_sigma_damp_hp(mixed, &hc_dm, &problem.materials, &pml_cells);
    if c_sigma_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_sigma_full, 1.0);
    }
    let sigma_phys = domain_sigma_prop(&mixed.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();

    for wp in &mut waveports {
        if let Some(ref b_c_full) = wp.b_complex_full {
            wp.b_complex_red = Some(reduce_complex_vec_t(&red, b_c_full));
        } else {
            wp.b_red = reduce_real_vec(&red, &wp.b_full);
        }
    }

    let k_tot_red = femcore::periodic::congruence(&pmat, &k_tot_full);
    let m_tot_red = femcore::periodic::congruence(&pmat, &m_tot_full);
    let c_tot_red = if c_tot_r_full.nnz() > 0 {
        femcore::periodic::congruence(&pmat, &c_tot_r_full.to_complex())
    } else {
        CCsr::zeros(nred, nred)
    };
    let (k_pml_red, m_pml_red, m_phys_red, m_pml_phys_red) = if let Some((kp, mp, m_ph, m_pm_u)) = pre_pml {
        (
            femcore::periodic::congruence(&pmat, &kp),
            femcore::periodic::congruence(&pmat, &mp),
            femcore::periodic::congruence(&pmat, &m_ph).real_part(),
            femcore::periodic::congruence(&pmat, &m_pm_u).real_part(),
        )
    } else {
        (CCsr::zeros(0, 0), CCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0))
    };

    let (n_aux, d_ruiz, terms_hat, ports, _) = equilibrate_driven_system(
        &red,
        n,
        nred,
        f0,
        &k_tot_red,
        &c_tot_red,
        &m_tot_red,
        &lumped_ports,
        &waveports,
        &[],
        false,
        true,
    );
    drop((k_tot_full, m_tot_full, c_tot_r_full, k_tot_red, m_tot_red, c_tot_red));
    lap(&mut tl, "driven3d(hp): port assembly and reduction");

    let has_loss = problem.has_loss() || mats.has_lossy_permittivity();
    let asm = DrivenAssembly {
        order: order as usize,
        n,
        nred,
        n_aux,
        ned: crate::cavity::Ned3::empty(order as usize),
        red,
        f_min,
        f_max,
        n_points,
        freqs_hz: freqs_hz.clone(),
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        auto_ams_fallback: false,
        init_warnings,
        ams_max_it_override: None,
        blr_tol,
        sweep_mode,
        aaa_tol,
        d_ruiz,
        terms_hat,
        ams_data: None,
        ports,
        lumped_ports,
        lumped_elements: Vec::new(),
        lumped_port_sources: problem.lumped_port_sources.clone(),
        has_radiation: !problem.radiation.is_empty(),
        waveports,
        jj_ports: Vec::new(),
        cell_sheet: vec![None; nc],
        mu_inv: mats.mu_inv_0,
        mur_phys: mats.mur_phys,
        eps_phys_im: mats.eps_phys_im,
        sigma_phys,
        has_conductive_loss,
        pml_cells,
        pec_labels: problem.pec.clone(),
        surface_impedance: Vec::new(),
        sheet_2d: Vec::new(),
        imported_potential: None,
        temperature_field: None,
        has_loss,
        has_sheets: false,
        has_non_symmetric_sheets: false,
        has_pml,
        is_non_symmetric: mats.is_non_symmetric,
        k_pml_red,
        m_pml_red,
        m_phys_red,
        m_pml_phys_red,
        eps_cells: mats.eps_0,
        excitations: problem.excitations.clone(),
        floquet_ports: Vec::new(),
        floquet_terms: Vec::new(),
        symmetry_factor: problem.symmetry.power_factor(),
        dispersive_sheet2d: None,
        dispersive_ibc_terms: Vec::new(),
        domain_dispersions: BTreeMap::new(),
        dispersive_domain_terms: Vec::new(),
        freq_dep_lumped_terms: Vec::new(),
        has_tabulated_sparam: false,
        has_freq_dep_lumped: false,
    };

    let out = if asm.excitations.is_empty() {
        run_driven_sweep_core(None, &asm, &DrivenOptions::default())?
    } else {
        let sweep_freqs: Vec<f64> = if let Some(fs) = asm.freqs_hz.as_ref().filter(|v| !v.is_empty()) {
            fs.to_vec()
        } else {
            let n_pts = asm.n_points.max(1);
            if n_pts == 1 {
                vec![asm.f_min]
            } else {
                (0..n_pts).map(|k| asm.f_min + (asm.f_max - asm.f_min) * (k as f64) / ((n_pts - 1) as f64)).collect()
            }
        };
        eval_driven_hp_with_excitations(mixed, &hc_dm, &asm, &sweep_freqs)?
    };
    lap(&mut tl, "driven3d(hp): frequency sweep");

    let freqs_out = out.driven_data.freqs_hz.clone();
    let (rep_x_red, port_list, thev_meta) = resolve_driven_port_fields(&asm, &out, &freqs_out)?;
    let (p_pml_w, layer_fraction) = compute_driven_pml_metrics(&asm, out.f_res_hz, &rep_x_red);

    let sampler = P2HCurlSampler::new(mixed, &hc_dm);
    let mut full_vecs: Vec<Vec<C>> = Vec::new();
    let mut port_indices_map = Vec::with_capacity(port_list.len());
    for (fk, x_red) in &port_list {
        port_indices_map.push(*fk);
        full_vecs.push(asm.red.expand(&x_red[..asm.nred.min(x_red.len())]));
    }
    let mut exc_meta = Vec::new();
    for (k, recs) in out.exc_records.iter().enumerate() {
        for (e_idx, rec) in recs.iter().enumerate() {
            if let Some(x_red) = &rec.x_red {
                exc_meta.push((k, e_idx));
                full_vecs.push(asm.red.expand(&x_red[..asm.nred.min(x_red.len())]));
            }
        }
    }
    let sampled_all = sampler.sample_all_modes(mixed, &hc_dm, &full_vecs);

    let mut solutions = Vec::with_capacity(full_vecs.len());
    let mut hp_solutions = Vec::with_capacity(full_vecs.len());
    let mut p_loss_opt = None;

    for (i, &fk) in port_indices_map.iter().enumerate() {
        let f_hz = freqs_out[fk];
        let (ref e_p2, ref curl_p2) = sampled_all[i];
        let mut sol = build_driven_solution_hp(
            mixed,
            &sampler,
            &asm,
            f_hz,
            e_p2,
            curl_p2,
            format!("driven ({}): {:.6} GHz", asm.ports[0].name, f_hz / 1e9),
        );
        if asm.has_loss {
            let eps_im_dyn = asm.effective_eps_im_at(&mixed.cell_labels, f_hz);
            let eps_im_ref = eps_im_dyn.as_ref().unwrap_or(&asm.eps_phys_im);
            let (q_opt, p_loss_w) = compute_volume_loss_hp(
                mixed,
                &hc_dm,
                &full_vecs[i],
                e_p2,
                &sampler,
                f_hz,
                &asm.pml_cells,
                eps_im_ref.as_ref(),
            );
            let mut q_field = Field::scalar("Q_opt", "W/m^3", q_opt);
            q_field.sample_order = Some(2);
            sol.fields.push(q_field);
            if p_loss_opt.is_none() {
                p_loss_opt = Some(p_loss_w);
            }
        }
        hp_solutions.push(HpModalSolution {
            names: vec!["E".into()],
            unit: "V/m".into(),
            re: full_vecs[i].iter().map(|z| z.re).collect(),
            im: full_vecs[i].iter().map(|z| z.im).collect(),
        });
        solutions.push(sol);
    }

    let port_count = port_indices_map.len();
    for (j, &(fk, e_idx)) in exc_meta.iter().enumerate() {
        let idx = port_count + j;
        let exc = &asm.excitations[e_idx];
        let f_hz = freqs_out[fk];
        let omega = 2.0 * PI * f_hz;
        let prep = exc.excitation.prepare(omega, exc.eps_bg, exc.mu_bg)?;
        let (ref e_p2, ref curl_p2) = sampled_all[idx];
        let sol = build_excitation_solution_hp(
            mixed,
            &sampler,
            &asm,
            exc,
            &prep,
            f_hz,
            e_p2,
            curl_p2,
            format!("excitation ({}): {:.6} GHz", exc.name, f_hz / 1e9),
        );
        hp_solutions.push(HpModalSolution {
            names: vec!["Es".into()],
            unit: "V/m".into(),
            re: full_vecs[idx].iter().map(|z| z.re).collect(),
            im: full_vecs[idx].iter().map(|z| z.im).collect(),
        });
        solutions.push(sol);
    }

    let n_pts = out.driven_data.freqs_hz.len();
    let p_ports = asm.ports.len();
    let (axes, left_handed) = axes_of_3d_periodic_mixed(&problem.periodic, mixed);
    let mut scalars = vec![
        out.driven_data.scalar(),
        ("hdm_solves".into(), Scalar::Num(out.driven_data.hdm_solves as f64)),
        ("symbolic_count".into(), Scalar::Num(out.symbolic_count as f64)),
        ("rom_dim".into(), Scalar::Num(out.driven_data.rom_dim as f64)),
        ("max_prom_residual".into(), Scalar::Num(out.driven_data.max_residual)),
        ("rom_sweep_seconds".into(), Scalar::Num(out.rom_sweep_seconds)),
        ("S21_min_dB".into(), Scalar::Num(out.s21_min_db)),
        ("f_res_Hz".into(), Scalar::Num(out.f_res_hz)),
        ("P_pml (W)".into(), Scalar::Num(p_pml_w)),
        ("layer fraction 1".into(), Scalar::Num(layer_fraction)),
        FieldFrame {
            lateral: axes[0],
            normal: axes[1],
            propagation: axes[2],
            left_handed,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    ];
    if let Some(p_loss_w) = p_loss_opt {
        scalars.push(("P_loss (W)".into(), Scalar::Num(p_loss_w)));
    }
    if let Some(ref rom) = out.circuit_rom {
        scalars.push(rom.scalar());
    }
    scalars.extend(scattering_scalars(&asm, &freqs_out, &out.exc_records));
    if !asm.waveports.is_empty() {
        scalars.push(waveport_modes_scalar(&asm));
    }
    if let Some(ref meta) = thev_meta {
        scalars.push(("lumped_port_excitation".into(), Scalar::Text(meta.to_string())));
    }

    let mut log = vec![format!(
        "driven hierarchical H(curl) order {} [{:.4}..{:.4} GHz, {} points, {} port(s), {} excitation(s), {} dofs ({} reduced), solver={}, backend={}]: {} HDM solve(s), ROM dim {}, max residual {:.2e}",
        order,
        asm.f_min / 1e9,
        asm.f_max / 1e9,
        n_pts,
        p_ports,
        asm.excitations.len(),
        asm.n,
        asm.nred,
        asm.solver,
        out.backend_name,
        out.driven_data.hdm_solves,
        out.driven_data.rom_dim,
        out.driven_data.max_residual
    )];
    log.extend(waveport_log_lines(&asm));
    let (diagnostics, error_budget) = out.diag.finish();
    let hp_modes = HpModalData {
        space: HpFieldSpace::HCurl,
        order,
        n_comp: 1,
        cell_orders: Vec::new(),
        vkey,
        solutions: hp_solutions,
    };
    lap(&mut tl, "driven3d(hp): postprocess");

    Ok(SolveResult {
        physics: "ems".into(),
        study: "driven".into(),
        order,
        dim: 3,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log,
        dofs: asm.n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_modes), ..Default::default() }),
    })
}

pub(crate) struct DrivenHpAssembly {
    pub hc_dm: HpDofMap,
    pub asm: DrivenAssembly,
}

pub(crate) fn assemble_driven_hp_for_sens(
    mixed: &MixedDiscretisation,
    problem: &Problem,
    eps_overrides: &[(usize, C)],
) -> Result<DrivenHpAssembly, String> {
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    if mixed.dim != 3 {
        return Err("the driven study of EM waves needs a 3D mesh".into());
    }
    let Study::Driven {
        f_min: study_f_min,
        f_max: study_f_max,
        n_points: study_n_points,
        freqs_hz,
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        blr_tol,
        sweep_mode,
        aaa_tol,
    } = problem.study.clone()
    else {
        return Err("assemble_driven_hp_for_sens requires a Driven study".into());
    };
    if !problem.excitations.is_empty() {
        return Err("unsupported: scattered-field excitation sensitivity is not yet supported at order >= 3".into());
    }
    let (f_min, f_max, n_points) = if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        (fs[0], fs[fs.len() - 1], fs.len())
    } else {
        (study_f_min, study_f_max, study_n_points)
    };
    if problem.lumped_ports.is_empty() && problem.waveports.is_empty() {
        return Err("driven sensitivity requires at least one 'lumped_port' or 'waveport' boundary condition".into());
    }
    validate_port_contacts_3d_mixed(mixed, problem)?;

    let order = problem.order as u8;
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    if mats.is_non_symmetric && solver == "lblt" {
        return Err(
            "driven solver 'lblt' cannot be used with non-symmetric or gyrotropic material tensors (A != A^T); use 'auto' or 'direct'"
                .into(),
        );
    }
    let f0 = 0.5 * (f_min + f_max);

    let mut matches = Vec::with_capacity(problem.periodic.len());
    for p in &problem.periodic {
        matches.push(match_vertices_mixed(mixed, p)?);
    }
    let vkey = vertex_keys_mixed(mixed, &matches);
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, HpOrderSpec::uniform(mixed, order), vkey);
    let n = hc_dm.n_dofs;
    let nc = mixed.n_cells();

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let lp_labels: Vec<i32> = problem.lumped_ports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let wp_labels: Vec<i32> = problem.waveports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let (sym_pec, sym_pmc) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;

    let mut fixed_set = BTreeSet::new();
    for f in 0..mixed.n_facets() {
        let label = mixed.facet_labels[f];
        let is_ext_pec = mixed.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec[f]
                || (!problem.pmc.contains(&label)
                    && !sym_pmc[f]
                    && !lp_labels.contains(&label)
                    && !wp_labels.contains(&label)
                    && !problem.radiation.contains(&label)));
        let is_int_pec = problem.pec.contains(&label);
        if is_ext_pec || is_int_pec {
            fixed_set.extend(hc_dm.facet_dofs(mixed, f));
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let mut relations = Vec::new();
    for (p, mt) in problem.periodic.iter().zip(&matches) {
        relations.extend(hp_periodic_relations(mixed, &hc_dm, &mt.src_facets, &mt.map, p.phase)?);
    }
    let red = Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if nred == 0 {
        return Err("driven study has no free degrees of freedom after PEC constraints".into());
    }

    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, f0, false, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();

    let mut eps0_cells: Vec<C3> = (0..nc).map(|ci| *mats.eps_0.get_cell(&mixed.cell_labels, ci)).collect();
    for &(ci, z) in eps_overrides {
        eps0_cells[ci] = [[z, c(0.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), z, c(0.0, 0.0)], [c(0.0, 0.0), c(0.0, 0.0), z]];
    }
    let mu_inv0_cells: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
    let zero_c3 = [[c(0.0, 0.0); 3]; 3];
    let zero_m3 = [[0.0_f64; 3]; 3];

    let (k_tot_full, m_tot_full, pre_pml) = if has_pml {
        let (k_all, m_all) = assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
            if pml_cells[ci] {
                let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
                (m_t, e_t)
            } else {
                (mu_inv0_cells[ci], eps0_cells[ci])
            }
        });
        let (k_pml, m_pml) = assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
            if pml_cells[ci] {
                let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
                (m_t, e_t)
            } else {
                (zero_c3, zero_c3)
            }
        });
        let zeros_m3 = vec![zero_m3; nc];
        let eps_phys_cells: Vec<[[f64; 3]; 3]> = (0..nc)
            .map(|ci| if pml_cells[ci] { zero_m3 } else { *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci) })
            .collect();
        let eps_pml_u_cells: Vec<[[f64; 3]; 3]> = (0..nc)
            .map(|ci| if pml_cells[ci] { *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci) } else { zero_m3 })
            .collect();
        let (_, m_phys) = assemble_hcurl_3d_real_aniso(mixed, &hc_dm, &zeros_m3, &eps_phys_cells);
        let (_, m_pml_u) = assemble_hcurl_3d_real_aniso(mixed, &hc_dm, &zeros_m3, &eps_pml_u_cells);
        (k_all, m_all, Some((k_pml, m_pml, m_phys.to_complex(), m_pml_u.to_complex())))
    } else {
        let (k_all, m_all) =
            assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 0, |ci, _x| (mu_inv0_cells[ci], eps0_cells[ci]));
        (k_all, m_all, None)
    };

    let mut lumped_ports = assemble_lumped_ports_3d_hp(mixed, &hc_dm, &problem.pec, &problem.lumped_ports)?;
    let c_rad_full = assemble_radiation_abc_3d_hp(mixed, &hc_dm, &problem.pec, &problem.radiation, &mats)?;
    let mut waveports =
        assemble_waveports_3d_hp(mixed, &hc_dm, problem, &mats, has_pml.then_some(&pml_table), f_min, f_max)?;

    let mut c_tot_r_full = RCsr::zeros(n, n);
    for lp in &mut lumped_ports {
        lp.b_red = reduce_real_vec(&red, &lp.b_full);
        if lp.c_port_full.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&lp.c_port_full, 1.0);
        }
    }
    if c_rad_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_rad_full, 1.0);
    }
    let c_sigma_full = assemble_sigma_damp_hp(mixed, &hc_dm, &problem.materials, &pml_cells);
    if c_sigma_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_sigma_full, 1.0);
    }
    let sigma_phys = domain_sigma_prop(&mixed.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();

    for wp in &mut waveports {
        if let Some(ref b_c_full) = wp.b_complex_full {
            wp.b_complex_red = Some(reduce_complex_vec_t(&red, b_c_full));
        } else {
            wp.b_red = reduce_real_vec(&red, &wp.b_full);
        }
    }

    let k_tot_red = femcore::periodic::congruence(&pmat, &k_tot_full);
    let m_tot_red = femcore::periodic::congruence(&pmat, &m_tot_full);
    let c_tot_red = if c_tot_r_full.nnz() > 0 {
        femcore::periodic::congruence(&pmat, &c_tot_r_full.to_complex())
    } else {
        CCsr::zeros(nred, nred)
    };
    let (k_pml_red, m_pml_red, m_phys_red, m_pml_phys_red) = if let Some((kp, mp, m_ph, m_pm_u)) = pre_pml {
        (
            femcore::periodic::congruence(&pmat, &kp),
            femcore::periodic::congruence(&pmat, &mp),
            femcore::periodic::congruence(&pmat, &m_ph).real_part(),
            femcore::periodic::congruence(&pmat, &m_pm_u).real_part(),
        )
    } else {
        (CCsr::zeros(0, 0), CCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0))
    };

    let (n_aux, d_ruiz, terms_hat, ports, _) = equilibrate_driven_system(
        &red,
        n,
        nred,
        f0,
        &k_tot_red,
        &c_tot_red,
        &m_tot_red,
        &lumped_ports,
        &waveports,
        &[],
        false,
        true,
    );
    drop((k_tot_full, m_tot_full, c_tot_r_full, k_tot_red, m_tot_red, c_tot_red));

    let has_loss = problem.has_loss() || mats.has_lossy_permittivity();
    let asm = DrivenAssembly {
        order: order as usize,
        n,
        nred,
        n_aux,
        ned: crate::cavity::Ned3::empty(order as usize),
        red,
        f_min,
        f_max,
        n_points,
        freqs_hz: freqs_hz.clone(),
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        auto_ams_fallback: false,
        init_warnings: Vec::new(),
        ams_max_it_override: None,
        blr_tol,
        sweep_mode,
        aaa_tol,
        d_ruiz,
        terms_hat,
        ams_data: None,
        ports,
        lumped_ports,
        lumped_elements: Vec::new(),
        lumped_port_sources: problem.lumped_port_sources.clone(),
        has_radiation: !problem.radiation.is_empty(),
        waveports,
        jj_ports: Vec::new(),
        cell_sheet: vec![None; nc],
        mu_inv: mats.mu_inv_0,
        mur_phys: mats.mur_phys,
        eps_phys_im: mats.eps_phys_im,
        sigma_phys,
        has_conductive_loss,
        pml_cells,
        pec_labels: problem.pec.clone(),
        surface_impedance: Vec::new(),
        sheet_2d: Vec::new(),
        imported_potential: None,
        temperature_field: None,
        has_loss,
        has_sheets: false,
        has_non_symmetric_sheets: false,
        has_pml,
        is_non_symmetric: mats.is_non_symmetric,
        k_pml_red,
        m_pml_red,
        m_phys_red,
        m_pml_phys_red,
        eps_cells: mats.eps_0,
        excitations: Vec::new(),
        floquet_ports: Vec::new(),
        floquet_terms: Vec::new(),
        symmetry_factor: problem.symmetry.power_factor(),
        dispersive_sheet2d: None,
        dispersive_ibc_terms: Vec::new(),
        domain_dispersions: BTreeMap::new(),
        dispersive_domain_terms: Vec::new(),
        freq_dep_lumped_terms: Vec::new(),
        has_tabulated_sparam: false,
        has_freq_dep_lumped: false,
    };
    Ok(DrivenHpAssembly { hc_dm, asm })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::{LumpedPortBc, WavePortBc};
    use femcore::mesh::cells::{CellMesh, CellType};

    fn rect_waveguide_mesh(
        ct: CellType,
        nx: usize,
        ny: usize,
        nz: usize,
        lx: f64,
        ly: f64,
        lz: f64,
    ) -> (Mesh, MixedDiscretisation) {
        let mut cm = CellMesh::<3>::new();
        let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    cm.points.push([
                        lx * (i as f64 / nx as f64),
                        ly * (j as f64 / ny as f64),
                        lz * (k as f64 / nz as f64),
                    ]);
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let v = [
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ];
                    match ct {
                        CellType::Hex => cm.push_cell(CellType::Hex, &v, 1),
                        CellType::Prism => {
                            cm.push_cell(CellType::Prism, &[v[0], v[1], v[2], v[4], v[5], v[6]], 1);
                            cm.push_cell(CellType::Prism, &[v[0], v[2], v[3], v[4], v[6], v[7]], 1);
                        }
                        CellType::Tet => {
                            cm.push_cell(CellType::Tet, &[v[0], v[1], v[2], v[6]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[1], v[6], v[5]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[5], v[6], v[4]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[2], v[3], v[6]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[3], v[7], v[6]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[7], v[4], v[6]], 1);
                        }
                        _ => unreachable!(),
                    }
                }
            }
        }
        let push_quad = |cm: &mut CellMesh<3>, a: u32, b: u32, c_: u32, d: u32, lbl: i32| {
            if ct == CellType::Tet || (ct == CellType::Prism && (lbl == 5 || lbl == 6)) {
                cm.push_facet(&[a, b, c_], lbl);
                cm.push_facet(&[a, c_, d], lbl);
            } else {
                cm.push_facet(&[a, b, c_, d], lbl);
            }
        };
        for k in 0..nz {
            for j in 0..ny {
                push_quad(&mut cm, idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k), 1);
                push_quad(&mut cm, idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1), 2);
            }
        }
        for k in 0..nz {
            for i in 0..nx {
                push_quad(&mut cm, idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1), 3);
                push_quad(&mut cm, idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k), 4);
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                push_quad(&mut cm, idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0), 5);
                push_quad(&mut cm, idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz), 6);
            }
        }
        let mixed = MixedDiscretisation::from_cell_mesh(&cm).expect("mixed mesh");
        (Mesh::D3(cm), mixed)
    }

    fn driven_study(f_min: f64, f_max: f64, n_points: usize) -> Study {
        Study::Driven {
            f_min,
            f_max,
            n_points,
            freqs_hz: None,
            prom_tol: None,
            max_hdm_solves: 16,
            strict_prom_tol: false,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "direct".into(),
            blr_tol: 0.0,
            sweep_mode: "uniform".into(),
            aaa_tol: 1e-3,
        }
    }

    fn wrap_phase_diff(got: f64, want: f64) -> f64 {
        let mut d = got - want;
        while d > PI {
            d -= 2.0 * PI;
        }
        while d < -PI {
            d += 2.0 * PI;
        }
        d.abs()
    }

    #[test]
    fn wr90_waveguide_te10_p3_p4_exact_s_parameters() {
        let a = 0.02286_f64;
        let b = 0.01016_f64;
        let l = 0.030_f64;
        let f = 10.0e9_f64;
        let k0 = 2.0 * PI * f / C0;
        let kc = PI / a;
        let beta_exact = (k0 * k0 - kc * kc).sqrt();
        let phase_exact = -beta_exact * l;

        for (nx, ny, order) in [(6usize, 8usize, 3usize), (4usize, 4usize, 4usize)] {
            let (mesh, mixed) = rect_waveguide_mesh(CellType::Hex, nx, ny, 1, a, l, b);
            let mut p = Problem::new(driven_study(f, f, 1), order);
            p.materials.default.insert("eps_r".into(), 1.0);
            p.materials.default.insert("mu_r".into(), 1.0);
            p.waveports = vec![
                WavePortBc {
                    labels: vec![3],
                    name: "P1".into(),
                    mode: 1,
                    n_eff_guess: None,
                    z0_ohm: None,
                    tem: false,
                    interior: false,
                    direction: None,
                },
                WavePortBc {
                    labels: vec![4],
                    name: "P2".into(),
                    mode: 1,
                    n_eff_guess: None,
                    z0_ohm: None,
                    tem: false,
                    interior: false,
                    direction: None,
                },
            ];
            let res = solve_driven_hp(&mesh, &mixed, &p).expect("wr90 hp driven");
            assert_eq!(res.order, order as u8);
            assert_eq!(res.study, "driven");
            let hp = HpModalData::of(&res).expect("hp_modes");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order as u8);
            assert_eq!(hp.solutions.len(), res.solutions.len());
            for f_fld in &res.solutions[0].fields {
                assert_eq!(f_fld.sample_order, Some(2));
            }
            let d = DrivenPortData::of(&res).expect("DrivenPortData");
            let wp_json: serde_json::Value = match res.scalars.iter().find(|(k, _)| k == "waveport_modes") {
                Some((_, Scalar::Text(t))) => serde_json::from_str(t).unwrap(),
                _ => serde_json::Value::Null,
            };
            let beta_got = wp_json["ports"][0]["beta_rad_per_m"].as_f64().unwrap_or(f64::NAN);
            let s11 = c(d.s_matrix[0][0][0][0], d.s_matrix[0][0][0][1]);
            let s21 = c(d.s_matrix[0][1][0][0], d.s_matrix[0][1][0][1]);
            let s12 = c(d.s_matrix[0][0][1][0], d.s_matrix[0][0][1][1]);
            let s21_phase = s21.im.atan2(s21.re);
            let phase_err = wrap_phase_diff(s21_phase, phase_exact);
            eprintln!(
                "WR-90 p={order} (nx={nx}, ny={ny}): beta_got={beta_got:.10} (exact={beta_exact:.10}, rel={:.3e}), |S11|={:.3e}, |S21|={:.8}, phase_err={phase_err:.3e} rad, |S12-S21|={:.3e}",
                (beta_got - beta_exact).abs() / beta_exact,
                s11.norm(),
                s21.norm(),
                (s12 - s21).norm()
            );
            assert!(s21.norm() > 0.999, "p={order}: |S21|={}", s21.norm());
            assert!(s11.norm() < 1e-3, "p={order}: |S11|={}", s11.norm());
            assert!(phase_err < 1e-5, "p={order}: phase_err={phase_err:.3e} rad");
            assert!((s12 - s21).norm() < 1e-8);
        }
    }

    #[test]
    fn lumped_port_radiation_and_unsupported_checks() {
        let (mesh, mixed) = rect_waveguide_mesh(CellType::Hex, 2, 2, 1, 0.02, 0.02, 0.01);
        let mut p = Problem::new(driven_study(8.0e9, 10.0e9, 2), 3);
        p.materials.default.insert("eps_r".into(), 1.0);
        p.materials.default.insert("mu_r".into(), 1.0);
        p.lumped_ports.push(LumpedPortBc {
            labels: vec![3],
            name: "LP1".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "rect".into(),
        });
        p.radiation = vec![4];
        let res = solve_driven_hp(&mesh, &mixed, &p).expect("lumped_port + radiation hp");
        let d = DrivenPortData::of(&res).expect("DrivenPortData");
        assert_eq!(d.freqs_hz.len(), 2);
        for s_k in &d.s_matrix {
            let s11 = c(s_k[0][0][0], s_k[0][0][1]);
            assert!(s11.norm().is_finite() && s11.norm() <= 1.0 + 1e-8, "|S11|={}", s11.norm());
        }

        // Explicit unsupported rejections
        let mut p_ams = p.clone();
        if let Study::Driven { ref mut solver, .. } = p_ams.study {
            *solver = "ams_fgmres".into();
        }
        assert_eq!(check_ems_hp_problem(3, &p_ams).unwrap_err().code(), "unsupported");

        let mut p_blr = p.clone();
        if let Study::Driven { ref mut solver, .. } = p_blr.study {
            *solver = "blr".into();
        }
        assert_eq!(check_ems_hp_problem(3, &p_blr).unwrap_err().code(), "unsupported");

        let mut p_int = p.clone();
        p_int.waveports.push(WavePortBc {
            labels: vec![4],
            name: "WP_int".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([0.0, 1.0, 0.0]),
        });
        assert_eq!(check_ems_hp_problem(3, &p_int).unwrap_err().code(), "unsupported");
    }
}
