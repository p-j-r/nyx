// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Static Infinite Element (`Rational` and `Exponential`) resolution and facet classification for mixed meshes.

use super::{check_domain_labels_mixed, dot3, norm3, sub3};
use crate::problem::{BcKind, IeCoordKind, IeProfile, InfiniteElementSpec, Problem};
use femcore::fem_mixed::{IsoparametricCell, JacobianEval};
use femcore::mesh::mixed::{FacetType, MixedDiscretisation};
use femcore::pml::{PmlJacobian, StaticIeDomain, StaticIeProfile};
use femcore::props::{Pml, PmlCoord, PmlDir};
use std::collections::{BTreeMap, BTreeSet};

/// Resolved per-domain Infinite Element geometry and stretching parameters.
#[derive(Clone, Debug)]
pub(crate) struct ResolvedIeDomain {
    pub center: [f64; 3],
    inner: StaticIeDomain,
}

impl ResolvedIeDomain {
    /// Whether the outer boundary (`t = 1`, mapped to `\tilde{R} = \infty`) should be clamped to the
    /// asymptotic value at infinity (`V = 0`, `T = T_inf`, `n x A = 0`).
    pub fn locks_outer_dirichlet(&self) -> bool {
        self.inner.locks_outer_dirichlet()
    }

    /// Evaluates the real coordinate-stretching Jacobian `J_IE(x_q)` at mesh point `x_mesh` (`[x, z, 0]` in 2D, `[x, y, z]` in 3D).
    pub fn eval_jacobian(&self, x_mesh: [f64; 3], dim: usize) -> PmlJacobian {
        self.inner.eval_jacobian_complex(x_mesh, dim)
    }

    /// Evaluates the coordinate-stretching Jacobian `J_IE` at quadrature point `jac_k` of cell `iso`,
    /// using the element-interpolated radial coordinate `r_eff = \sum_a N_a R_a` and discrete radial normal
    /// `\hat{n}_r = \nabla_x r_eff / |\nabla_x r_eff|` so that constant-`r_eff` cell layers are 100% free of
    /// radial/tangential cross-contamination on both straight (`P1`) and curved (`P2`) cells.
    pub fn eval_cell_jacobian(
        &self,
        iso: &IsoparametricCell,
        jac_k: &JacobianEval,
        sn: &[f64],
        sdn: &[[f64; 3]],
        dim: usize,
    ) -> PmlJacobian {
        self.inner.eval_cell_jacobian_complex(iso, jac_k, sn, sdn, dim)
    }
}

/// Resolves all domain-applied `BcKind::InfiniteElement` (and `spec.materials.pml`) entries against `mesh`.
pub(crate) fn resolve_ie_domains_mixed(
    mesh: &MixedDiscretisation,
    spec: &Problem,
) -> Result<BTreeMap<i32, ResolvedIeDomain>, String> {
    let mut raw_specs: BTreeMap<i32, InfiniteElementSpec> = BTreeMap::new();
    for bc in &spec.bcs {
        if let BcKind::InfiniteElement(ie) = &bc.kind {
            check_domain_labels_mixed(mesh, bc.labels.iter().copied())?;
            for &dom in &bc.labels {
                raw_specs.insert(dom, ie.clone());
            }
        }
    }
    for (&dom, pml) in &spec.materials.pml {
        if pml.is_active() && !raw_specs.contains_key(&dom) {
            let (coord, center, axis, r_in, thickness) = match pml.coord {
                PmlCoord::Cartesian => (IeCoordKind::Cartesian, None, [0.0, 0.0, 1.0], None, None),
                PmlCoord::Cylindrical { center, axis, r_in, r_thickness, .. } => (
                    IeCoordKind::Cylindrical,
                    Some(center),
                    axis,
                    (r_in > 0.0).then_some(r_in),
                    (r_thickness > 0.0).then_some(r_thickness),
                ),
                PmlCoord::Spherical { center, r_in, thickness } => (
                    IeCoordKind::Spherical,
                    Some(center),
                    [0.0, 0.0, 1.0],
                    (r_in > 0.0).then_some(r_in),
                    (thickness > 0.0).then_some(thickness),
                ),
            };
            raw_specs.insert(
                dom,
                InfiniteElementSpec {
                    coord,
                    profile: IeProfile::Rational,
                    x: pml.x,
                    y: pml.y,
                    z: pml.z,
                    center,
                    axis,
                    r_in,
                    thickness,
                    pole_dist: None,
                    decay: 30.0,
                    bounds_lo: pml.bounds.map(|b| b.0),
                    bounds_hi: pml.bounds.map(|b| b.1),
                },
            );
        }
    }

    if raw_specs.is_empty() {
        return Ok(BTreeMap::new());
    }

    let d = mesh.dim;
    let np = mesh.n_points();
    let ie_dom_set: BTreeSet<i32> = raw_specs.keys().copied().collect();

    let mut in_phys = vec![false; np];
    let mut in_ie = vec![false; np];
    let mut phys_lo = [f64::INFINITY; 3];
    let mut phys_hi = [f64::NEG_INFINITY; 3];
    let mut has_phys = false;

    for c in 0..mesh.n_cells() {
        let is_ie = ie_dom_set.contains(&mesh.cell_labels[c]);
        for &v in mesh.cell(c) {
            let vu = v as usize;
            let pw = femcore::section::wafer_point(mesh.point(vu), d);
            if is_ie {
                in_ie[vu] = true;
            } else {
                in_phys[vu] = true;
                has_phys = true;
                for k in 0..3 {
                    phys_lo[k] = phys_lo[k].min(pw[k]);
                    phys_hi[k] = phys_hi[k].max(pw[k]);
                }
            }
        }
    }

    let (m_lo_raw, m_hi_raw) = mesh.bbox();
    let mesh_lo = femcore::section::wafer_point(&m_lo_raw[..d], d);
    let mesh_hi = femcore::section::wafer_point(&m_hi_raw[..d], d);
    let bbox_mid = if has_phys {
        [0.5 * (phys_lo[0] + phys_hi[0]), 0.5 * (phys_lo[1] + phys_hi[1]), 0.5 * (phys_lo[2] + phys_hi[2])]
    } else {
        [0.5 * (mesh_lo[0] + mesh_hi[0]), 0.5 * (mesh_lo[1] + mesh_hi[1]), 0.5 * (mesh_lo[2] + mesh_hi[2])]
    };

    let mut interface_verts: Vec<[f64; 3]> =
        (0..np).filter(|&v| in_phys[v] && in_ie[v]).map(|v| femcore::section::wafer_point(mesh.point(v), d)).collect();
    if interface_verts.is_empty() {
        let mut bverts = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            if mesh.exterior_facets[f] {
                bverts.extend(mesh.facet(f).iter().copied());
            }
        }
        for v in bverts {
            interface_verts.push(femcore::section::wafer_point(mesh.point(v as usize), d));
        }
    }

    let auto_center = {
        let radial_rel_spread = |cand: [f64; 3]| -> f64 {
            if interface_verts.is_empty() {
                return 1.0;
            }
            let mut dists: Vec<f64> = interface_verts.iter().map(|&p| norm3(sub3(p, cand))).collect();
            dists.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n_inner = (dists.len() / 2).max(1);
            let slice = &dists[..n_inner];
            let mean = slice.iter().sum::<f64>() / (n_inner as f64);
            if mean <= 1e-30 {
                return 1.0;
            }
            let var = slice.iter().map(|&r| (r - mean) * (r - mean)).sum::<f64>() / (n_inner as f64);
            var.sqrt() / mean
        };
        let sp_origin = radial_rel_spread([0.0, 0.0, 0.0]);
        let sp_mid = radial_rel_spread(bbox_mid);
        if sp_origin <= sp_mid + 1e-6 {
            [0.0, 0.0, 0.0]
        } else {
            bbox_mid
        }
    };

    let mut resolved = BTreeMap::new();
    for (dom, ie) in raw_specs {
        let mut dom_lo = [f64::INFINITY; 3];
        let mut dom_hi = [f64::NEG_INFINITY; 3];
        let mut dom_verts = BTreeSet::new();
        for c in 0..mesh.n_cells() {
            if mesh.cell_labels[c] == dom {
                for &v in mesh.cell(c) {
                    dom_verts.insert(v as usize);
                    let pw = femcore::section::wafer_point(mesh.point(v as usize), d);
                    for k in 0..3 {
                        dom_lo[k] = dom_lo[k].min(pw[k]);
                        dom_hi[k] = dom_hi[k].max(pw[k]);
                    }
                }
            }
        }
        let center = ie.center.unwrap_or(auto_center);

        let has_cart_dirs = ie.x != PmlDir::Off
            || ie.y != PmlDir::Off
            || ie.z != PmlDir::Off
            || ie.bounds_lo.is_some()
            || ie.bounds_hi.is_some();

        let eff_coord = match ie.coord {
            IeCoordKind::Auto => {
                if has_cart_dirs {
                    IeCoordKind::Cartesian
                } else if d == 2 {
                    if dom_lo[0] >= -1e-12 && dom_lo[0] <= 1e-6 * (dom_hi[0] - dom_lo[0]).max(1e-12) {
                        IeCoordKind::Spherical
                    } else {
                        IeCoordKind::Cylindrical
                    }
                } else {
                    IeCoordKind::Spherical
                }
            }
            other => other,
        };

        let (pml, d_pole) = match eff_coord {
            IeCoordKind::Cartesian | IeCoordKind::Auto => {
                let blo = ie.bounds_lo.unwrap_or(dom_lo);
                let bhi = ie.bounds_hi.unwrap_or(dom_hi);
                let (mut dir_x, mut dir_y, mut dir_z) = (ie.x, ie.y, ie.z);
                if dir_x == PmlDir::Off && dir_y == PmlDir::Off && dir_z == PmlDir::Off {
                    let ref_lo = if has_phys { phys_lo } else { mesh_lo };
                    let ref_hi = if has_phys { phys_hi } else { mesh_hi };
                    let tol = 1e-6
                        * ((mesh_hi[0] - mesh_lo[0])
                            .max(mesh_hi[1] - mesh_lo[1])
                            .max(mesh_hi[2] - mesh_lo[2])
                            .max(1e-12));
                    if blo[0] >= ref_hi[0] - tol {
                        dir_x = PmlDir::Plus;
                    } else if bhi[0] <= ref_lo[0] + tol {
                        dir_x = PmlDir::Minus;
                    }
                    if d == 3 {
                        if blo[1] >= ref_hi[1] - tol {
                            dir_y = PmlDir::Plus;
                        } else if bhi[1] <= ref_lo[1] + tol {
                            dir_y = PmlDir::Minus;
                        }
                    }
                    if blo[2] >= ref_hi[2] - tol {
                        dir_z = PmlDir::Plus;
                    } else if bhi[2] <= ref_lo[2] + tol {
                        dir_z = PmlDir::Minus;
                    }
                }
                let l_char = (bhi[0] - blo[0]).max(bhi[1] - blo[1]).max(bhi[2] - blo[2]).max(1e-12);
                let dp = ie.pole_dist.unwrap_or(0.5 * l_char);
                let pml = Pml {
                    x: dir_x,
                    y: dir_y,
                    z: dir_z,
                    coord: PmlCoord::Cartesian,
                    bounds: Some((blo, bhi)),
                    ..Pml::default()
                };
                (pml, dp)
            }
            IeCoordKind::Spherical => {
                let mut r_min = f64::INFINITY;
                let mut r_max = 0.0_f64;
                for &v in &dom_verts {
                    let pw = femcore::section::wafer_point(mesh.point(v), d);
                    let r = norm3(sub3(pw, center));
                    r_min = r_min.min(r);
                    r_max = r_max.max(r);
                }
                let r_in = ie.r_in.unwrap_or(r_min).max(1e-15);
                let thickness = ie.thickness.unwrap_or((r_max - r_in).max(1e-12));
                let dp = ie.pole_dist.unwrap_or(r_in);
                let pml = Pml { coord: PmlCoord::Spherical { center, r_in, thickness }, ..Pml::default() };
                (pml, dp)
            }
            IeCoordKind::Cylindrical => {
                let a_hat = if d == 2 && (ie.axis[0].abs() < 1e-12 && ie.axis[1].abs() < 1e-12) {
                    [0.0, 1.0, 0.0]
                } else {
                    let an = norm3(ie.axis).max(1e-30);
                    [ie.axis[0] / an, ie.axis[1] / an, ie.axis[2] / an]
                };
                let mut r_min = f64::INFINITY;
                let mut r_max = 0.0_f64;
                for &v in &dom_verts {
                    let pw = femcore::section::wafer_point(mesh.point(v), d);
                    let dv = sub3(pw, center);
                    let zeta = dot3(dv, a_hat);
                    let rv = [dv[0] - zeta * a_hat[0], dv[1] - zeta * a_hat[1], dv[2] - zeta * a_hat[2]];
                    let r = norm3(rv);
                    r_min = r_min.min(r);
                    r_max = r_max.max(r);
                }
                let r_in = ie.r_in.unwrap_or(r_min).max(1e-15);
                let r_thickness = ie.thickness.unwrap_or((r_max - r_in).max(1e-12));
                let dp = ie.pole_dist.unwrap_or(r_in);
                let pml = Pml {
                    coord: PmlCoord::Cylindrical {
                        center,
                        axis: a_hat,
                        r_in,
                        r_thickness,
                        radial_on: true,
                        axial: ie.z,
                        z_in: 0.0,
                        z_thickness: r_thickness,
                    },
                    ..Pml::default()
                };
                (pml, dp)
            }
        };

        let static_prof = match ie.profile {
            IeProfile::Rational => StaticIeProfile::Rational,
            IeProfile::Exponential => StaticIeProfile::Exponential,
        };
        let bounds = pml.bounds.unwrap_or(([0.0; 3], [0.0; 3]));
        let inner = StaticIeDomain {
            profile: static_prof,
            pml: pml.clone(),
            d_pole,
            pole_dist: ie.pole_dist,
            decay: ie.decay,
            center,
            bounds,
            clamp_outer: false,
        };
        resolved.insert(dom, ResolvedIeDomain { center, inner });
    }

    Ok(resolved)
}

/// Maps each exterior facet `f` of `mesh` to its owning cell index `c_f`.
pub(crate) fn build_facet_to_cell_mixed(mesh: &MixedDiscretisation) -> Vec<Option<usize>> {
    let nf = mesh.n_facets();
    let nc = mesh.n_cells();
    let mut out = vec![None; nf];
    if nf == 0 {
        return out;
    }
    if mesh.dim == 2 {
        let mut edge_to_cell = vec![usize::MAX; mesh.n_edges()];
        for c in 0..nc {
            for &eid in mesh.cell_edge_ids(c) {
                if edge_to_cell[eid as usize] == usize::MAX {
                    edge_to_cell[eid as usize] = c;
                }
            }
        }
        for f in 0..nf {
            let fv = mesh.facet(f);
            if let Some(eid) = mesh.edge_index(fv[0], fv[1]) {
                let c = edge_to_cell[eid];
                if c != usize::MAX {
                    out[f] = Some(c);
                }
            }
        }
    } else {
        let mut tri_to_cell = vec![usize::MAX; mesh.n_tri_faces()];
        let mut quad_to_cell = vec![usize::MAX; mesh.n_quad_faces()];
        for c in 0..nc {
            for &tf in mesh.cell_tri_face_ids(c) {
                if tri_to_cell[tf as usize] == usize::MAX {
                    tri_to_cell[tf as usize] = c;
                }
            }
            for &qf in mesh.cell_quad_face_ids(c) {
                if quad_to_cell[qf as usize] == usize::MAX {
                    quad_to_cell[qf as usize] = c;
                }
            }
        }
        for f in 0..nf {
            let fv = mesh.facet(f);
            match mesh.facet_type(f) {
                FacetType::Tri3 => {
                    if let Some(tf) = mesh.tri_face_index([fv[0], fv[1], fv[2]]) {
                        let c = tri_to_cell[tf];
                        if c != usize::MAX {
                            out[f] = Some(c);
                        }
                    }
                }
                FacetType::Quad4 => {
                    if let Some(qf) = mesh.quad_face_index([fv[0], fv[1], fv[2], fv[3]]) {
                        let c = quad_to_cell[qf];
                        if c != usize::MAX {
                            out[f] = Some(c);
                        }
                    }
                }
                FacetType::Edge2 => {}
            }
        }
    }
    out
}

/// Classifies outer exterior facets of Infinite Element domains into:
/// - `rational_dirichlet_facets`: outer facets (`s_dist > 0.85`) of `Rational` IE domains where `V = 0` / `T = T_inf` / `n x A = 0` holds at `\tilde{R} = \infty`,
/// - `exponential_robin_facets`: `(facet_idx, cell_idx, s_omega_factor)` of `Exponential` (or Cartesian) IE outer facets where Order-1 `far_field` Robin applies automatically.
pub(crate) fn classify_ie_outer_facets_mixed(
    mesh: &MixedDiscretisation,
    ie_map: &BTreeMap<i32, ResolvedIeDomain>,
) -> (Vec<usize>, Vec<(usize, usize, f64)>) {
    if ie_map.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let f2c = build_facet_to_cell_mixed(mesh);
    let mut rational_facets = Vec::new();
    let mut exp_robin_facets = Vec::new();

    for f in 0..mesh.n_facets() {
        if !mesh.exterior_facets[f] {
            continue;
        }
        let Some(c_f) = f2c[f] else {
            continue;
        };
        let dom = mesh.cell_labels[c_f];
        let Some(ie) = ie_map.get(&dom) else {
            continue;
        };
        let fv = mesh.facet(f);
        let mut cen = [0.0; 3];
        for &v in fv {
            let p = mesh.point3(v as usize);
            for k in 0..3 {
                cen[k] += p[k] / (fv.len() as f64);
            }
        }
        let jac = ie.eval_jacobian(cen, mesh.dim);
        if jac.s_dist > 0.85 {
            if ie.locks_outer_dirichlet() {
                rational_facets.push(f);
            } else {
                let s_omega = if mesh.dim == 3 { jac.s_theta.re.abs().max(1.0) } else { 1.0 };
                exp_robin_facets.push((f, c_f, s_omega));
            }
        }
    }
    (rational_facets, exp_robin_facets)
}
