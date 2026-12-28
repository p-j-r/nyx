// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D electromagnetic `Cavity` eigenfrequency kernel backed by
//! `femcore::hp` oriented hierarchical `H(curl)` and matching exact-sequence `H¹` elements.
//!
//! All `order <= 2` code paths in [`crate::cavity`] remain untouched. Full degree-`p` modal
//! coefficient vectors are attached to [`SolveExtensions::hp_modes`] with amplitude and phase
//! matching the P2-sampled plot and cell fields on [`SolveResult::solutions`].

use crate::cavity::{combine_eps_im_with_sigma, domain_sigma_prop};
use crate::ibc::{EPS0, MU0};
use crate::mixed_ops::{axes_of_3d_periodic_mixed, match_vertices_mixed, EmPmlTable, MixedCellMaterials, C3};
use crate::modes::C0;
use crate::problem::{symmetry_facet_flags_mixed, Problem, Study};
use crate::rom::build_tls_meta_mixed;
use femcore::fem_mixed::{eval_facet_jacobian, lagrange_nloc, lagrange_ref_nodes, IsoparametricCell, LagrangeSpace};
use femcore::fields::{node_average_mixed, CellFields};
use femcore::hp::assemble::{assemble_hcurl_3d, assemble_hcurl_3d_complex, assemble_hcurl_3d_real_aniso};
use femcore::hp::condense::{collect_cell_interior_blocks_from_reduction, CondensedShiftedSolver};
use femcore::hp::dofmap::{hp_gradient_matrix, hp_periodic_relations, hp_periodic_vkey, HpDofMap};
use femcore::hp::hcurl::eval_hcurl_into;
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{hcurl_entity_counts, CellOrders, CellOrientation, HpOrderSpec, HpSpace};
use femcore::linalg::amg_elastic::spmm;
use femcore::linalg::arnoldi_real::EigOpts;
use femcore::linalg::csr::{c, CCsr, RCsr as Csr, C};
use femcore::linalg::direct::{Definiteness, ShiftedSolver};
use femcore::linalg::driver::{
    eigs_complex_projected, eigs_complex_projected_mixed, eigs_complex_projected_with_solver, eigs_near,
    eigs_near_mixed, eigs_near_with_solver, eigs_sym_indefinite, eigs_sym_indefinite_mixed, eigs_sym_with_solver,
    DirectSolver, EigenOptions,
};
use femcore::linalg::problem::Symmetry as EigSymmetry;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation, QUAD_EDGES,
    TRI_EDGES,
};
use femcore::periodic::{ccsr_adjoint, ccsr_mul, congruence_fast, congruence_real, phase_factor, Reduction};
use femcore::props::CellProp;
use nyx_physics::{
    cell_fields_of_with_order, DiagnosticSeverity, DiagnosticWarning, Error, Field, FieldFrame, HpFieldSpace,
    HpModalData, HpModalSolution, Mesh, ProblemSpec, Scalar, Solution, SolveExtensions, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::time::Instant;

/// Maximum polynomial order supported by the high-order 3D `ems` `Cavity` kernel.
pub const MAX_EMS_HP_ORDER: u8 = 8;

/// Returns `true` when `order` is handled by the hierarchical `femcore::hp` 3D `Cavity` kernel.
#[inline]
pub fn is_supported_hp_order(order: u8) -> bool {
    (3..=MAX_EMS_HP_ORDER).contains(&order)
}

const UNSUPPORTED_HP_BCS: [&str; 6] =
    ["surface_impedance", "sheet_2d", "lumped_jj", "lumped_port", "lumped_element", "radiation"];

/// Validates a [`ProblemSpec`] targeting the high-order (`p = 3..=8`) 3D `ems` `Cavity`, `Bloch`, or `Driven` kernel.
pub fn check_ems_hp_spec(mesh_dim: usize, spec: &ProblemSpec) -> Result<(), Error> {
    let study = spec.study.kind.as_str();
    if !matches!(study, "cavity" | "bloch" | "driven") {
        return Err(Error::Unsupported(format!(
            "ems high-order elements (order {}) are only supported for study='cavity', 'bloch', or 'driven', not '{study}'",
            spec.order
        )));
    }
    if !is_supported_hp_order(spec.order) {
        return Err(Error::Unsupported(format!(
            "ems {study} supports element orders 1..={MAX_EMS_HP_ORDER}, not {}",
            spec.order
        )));
    }
    if mesh_dim != 3 {
        return Err(Error::Unsupported(format!(
            "ems high-order {study} (order {}) requires a 3D mesh, got {mesh_dim}D",
            spec.order
        )));
    }
    let is_dispersive = spec.study.params.get("dispersive").and_then(serde_json::Value::as_bool) == Some(true);
    if is_dispersive && study != "cavity" {
        return Err(Error::Unsupported(format!(
            "ems dispersive QNM solver at order >= 3 is only supported for study='cavity', not '{study}'"
        )));
    }
    if study == "driven" {
        if let Some(solver) = spec.study.params.get("solver").and_then(serde_json::Value::as_str) {
            if !matches!(solver, "auto" | "direct" | "lblt") {
                return Err(Error::Unsupported(format!(
                    "ems high-order driven (order {}) only supports solver='auto', 'direct', or 'lblt', not '{solver}'",
                    spec.order
                )));
            }
        }
        for bc in &spec.bcs {
            if matches!(
                bc.kind.as_str(),
                "surface_impedance" | "sheet_2d" | "lumped_jj" | "lumped_element" | "diffraction_port" | "floquet_port"
            ) {
                return Err(Error::Unsupported(format!(
                    "ems high-order driven (order {}) does not yet support '{}' boundary conditions",
                    spec.order, bc.kind
                )));
            }
            if bc.kind == "waveport" && bc.params.get("interior").and_then(serde_json::Value::as_bool) == Some(true) {
                return Err(Error::Unsupported(format!(
                    "ems high-order driven (order {}) does not yet support interior=true waveports",
                    spec.order
                )));
            }
        }
    } else {
        if spec.study.params.get("solver").and_then(serde_json::Value::as_str) == Some("ams_jd") {
            return Err(Error::Unsupported(
                "ems ams_jd solver only supports order 1 and 2; use solver='auto' or 'direct' for order >= 3".into(),
            ));
        }
        for bc in &spec.bcs {
            if UNSUPPORTED_HP_BCS.contains(&bc.kind.as_str()) {
                return Err(Error::Unsupported(format!(
                    "ems high-order {study} (order {}) does not yet support '{}' boundary conditions",
                    spec.order, bc.kind
                )));
            }
            if is_dispersive
                && study == "cavity"
                && matches!(bc.kind.as_str(), "waveport" | "diffraction_port" | "floquet_port")
            {
                return Err(Error::Unsupported(format!(
                    "ems high-order dispersive QNM (order {}) does not yet support '{}' boundary conditions",
                    spec.order, bc.kind
                )));
            }
        }
    }
    Ok(())
}

/// Validates a typed [`Problem`] targeting the high-order (`p = 3..=8`) 3D `ems` `Cavity`, `Bloch`, or `Driven` kernel.
pub fn check_ems_hp_problem(mesh_dim: usize, problem: &Problem) -> Result<(), Error> {
    let study = problem.study.kind();
    let is_driven = matches!(problem.study, Study::Driven { .. });
    if !matches!(problem.study, Study::Cavity { .. } | Study::Bloch { .. } | Study::Driven { .. }) {
        return Err(Error::Unsupported(format!(
            "ems high-order elements (order {}) are only supported for study='cavity', 'bloch', or 'driven', not '{study}'",
            problem.order
        )));
    }
    let order = u8::try_from(problem.order).ok().filter(|&o| is_supported_hp_order(o)).ok_or_else(|| {
        Error::Unsupported(format!("ems {study} supports element orders 1..={MAX_EMS_HP_ORDER}, not {}", problem.order))
    })?;
    if mesh_dim != 3 {
        return Err(Error::Unsupported(format!(
            "ems high-order {study} (order {order}) requires a 3D mesh, got {mesh_dim}D"
        )));
    }
    if let Study::Driven { ref solver, .. } = problem.study {
        if !matches!(solver.as_str(), "auto" | "direct" | "lblt") {
            return Err(Error::Unsupported(format!(
                "ems high-order driven (order {order}) only supports solver='auto', 'direct', or 'lblt', not '{solver}'"
            )));
        }
    } else if problem.cavity_solver == "ams_jd" {
        return Err(Error::Unsupported(
            "ems ams_jd solver only supports order 1 and 2; use solver='auto' or 'direct' for order >= 3".into(),
        ));
    }
    if problem.dispersive_qnm.is_some() {
        if !matches!(problem.study, Study::Cavity { .. }) {
            return Err(Error::Unsupported(format!(
                "ems dispersive QNM solver at order >= 3 is only supported for study='cavity', not '{study}'"
            )));
        }
        if !problem.waveports.is_empty() {
            return Err(Error::Unsupported("ems dispersive QNM at order >= 3 does not support waveport BCs".into()));
        }
        if !problem.diffraction_ports.is_empty() {
            return Err(Error::Unsupported(
                "ems dispersive QNM at order >= 3 does not support diffraction_port/floquet_port BCs".into(),
            ));
        }
    } else if !problem.domain_dispersions.is_empty() {
        return Err(Error::Unsupported("ems domain_dispersions are not supported at order >= 3".into()));
    }
    if !problem.surface_impedance.is_empty() {
        return Err(Error::Unsupported("ems surface_impedance is not supported at order >= 3".into()));
    }
    if !problem.sheet_2d.is_empty() {
        return Err(Error::Unsupported("ems sheet_2d is not supported at order >= 3".into()));
    }
    if !problem.lumped_jj.is_empty() {
        return Err(Error::Unsupported("ems lumped_jj is not supported at order >= 3".into()));
    }
    if !problem.lumped_elements.is_empty() {
        return Err(Error::Unsupported("ems lumped_elements are not supported at order >= 3".into()));
    }
    if problem.dispersive_qnm.is_some() {
        if problem.d_omega_eps.keys().any(|dom| !problem.domain_dispersions.contains_key(dom)) {
            return Err(Error::Unsupported("ems dispersive d_omega_eps is not supported at order >= 3".into()));
        }
    } else if !problem.d_omega_eps.is_empty() {
        return Err(Error::Unsupported("ems dispersive d_omega_eps is not supported at order >= 3".into()));
    }
    if is_driven {
        if !problem.diffraction_ports.is_empty() {
            return Err(Error::Unsupported("ems diffraction_port/floquet_port is not supported at order >= 3".into()));
        }
        if problem.waveports.iter().any(|w| w.interior) {
            return Err(Error::Unsupported("ems interior=true waveports are not supported at order >= 3".into()));
        }
    } else {
        if !problem.lumped_ports.is_empty() {
            return Err(Error::Unsupported("ems lumped_ports are not supported at order >= 3".into()));
        }
        if !problem.radiation.is_empty() {
            return Err(Error::Unsupported("ems radiation ABC is not supported at order >= 3".into()));
        }
    }
    Ok(())
}

pub(crate) fn lap(t: &mut Instant, what: &str) {
    femcore::progress::lap(what, t.elapsed().as_secs_f64());
    *t = Instant::now();
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct OrientKey {
    pub(crate) ct: CellType,
    edge_signs: [i8; 12],
    tri_perms: [u8; 4],
    quad_dihedrals: [u8; 6],
}

impl OrientKey {
    pub(crate) fn new(ct: CellType, orient: &CellOrientation) -> Self {
        let ne = cell_local_edges(ct).len();
        let ntf = cell_local_tri_faces(ct).len();
        let nqf = cell_local_quad_faces(ct).len();
        let mut edge_signs = [1i8; 12];
        let mut tri_perms = [0u8; 4];
        let mut quad_dihedrals = [0u8; 6];
        edge_signs[..ne].copy_from_slice(&orient.edge_signs[..ne]);
        tri_perms[..ntf].copy_from_slice(&orient.tri_perms[..ntf]);
        quad_dihedrals[..nqf].copy_from_slice(&orient.quad_dihedrals[..nqf]);
        Self { ct, edge_signs, tri_perms, quad_dihedrals }
    }

    pub(crate) fn orientation(&self) -> CellOrientation {
        CellOrientation { edge_signs: self.edge_signs, tri_perms: self.tri_perms, quad_dihedrals: self.quad_dihedrals }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct CellOrdersKey {
    pub(crate) ct: CellType,
    edges: [u8; 12],
    tri_faces: [u8; 4],
    quad_faces: [u8; 6],
    cell: u8,
}

impl CellOrdersKey {
    pub(crate) fn new(ct: CellType, ord: &CellOrders) -> Self {
        let ne = cell_local_edges(ct).len();
        let ntf = cell_local_tri_faces(ct).len();
        let nqf = cell_local_quad_faces(ct).len();
        let mut edges = [ord.cell; 12];
        let mut tri_faces = [ord.cell; 4];
        let mut quad_faces = [ord.cell; 6];
        edges[..ne].copy_from_slice(&ord.edges[..ne]);
        tri_faces[..ntf].copy_from_slice(&ord.tri_faces[..ntf]);
        quad_faces[..nqf].copy_from_slice(&ord.quad_faces[..nqf]);
        Self { ct, edges, tri_faces, quad_faces, cell: ord.cell }
    }

    pub(crate) fn orders(&self) -> CellOrders {
        CellOrders { edges: self.edges, tri_faces: self.tri_faces, quad_faces: self.quad_faces, cell: self.cell }
    }

    pub(crate) fn max_order(&self) -> u8 {
        let ne = cell_local_edges(self.ct).len();
        let ntf = cell_local_tri_faces(self.ct).len();
        let nqf = cell_local_quad_faces(self.ct).len();
        self.edges[..ne]
            .iter()
            .chain(&self.tri_faces[..ntf])
            .chain(&self.quad_faces[..nqf])
            .copied()
            .fold(self.cell, u8::max)
    }
}

pub(crate) struct RefHCurlTable {
    pub(crate) n_pts: usize,
    pub(crate) nloc: usize,
    /// Row-major `[pt * nloc + local_dof]`.
    pub(crate) vals: Vec<[f64; 3]>,
    pub(crate) curls: Vec<[f64; 3]>,
}

impl RefHCurlTable {
    pub(crate) fn compute(ct: CellType, ord: &CellOrders, orient: &CellOrientation, pts: &[[f64; 3]]) -> Self {
        let nloc = hcurl_entity_counts(ct, ord).total;
        let n_pts = pts.len();
        let mut vals = vec![[0.0; 3]; n_pts * nloc];
        let mut curls = vec![[0.0; 3]; n_pts * nloc];
        for (q, &xi) in pts.iter().enumerate() {
            let s = q * nloc;
            eval_hcurl_into(ct, ord, orient, xi, &mut vals[s..s + nloc], &mut curls[s..s + nloc]);
        }
        Self { n_pts, nloc, vals, curls }
    }
}

pub(crate) struct P2HCurlSampler {
    cell_slots: Vec<usize>,
    tables: Vec<RefHCurlTable>,
    pub(crate) ref_nodes: [Vec<[f64; 3]>; 5],
    pub(crate) space: LagrangeSpace,
    pub(crate) stride: usize,
}

impl P2HCurlSampler {
    pub(crate) fn new(mixed: &MixedDiscretisation, hc_dm: &HpDofMap) -> Self {
        let space = LagrangeSpace::Order2Serendipity;
        let stride = mixed.max_lagrange_nloc(space);
        let ref_nodes: [Vec<[f64; 3]>; 5] = [
            lagrange_ref_nodes(CellType::Tri, space),
            lagrange_ref_nodes(CellType::Quad, space),
            lagrange_ref_nodes(CellType::Tet, space),
            lagrange_ref_nodes(CellType::Prism, space),
            lagrange_ref_nodes(CellType::Hex, space),
        ];
        let mut map: HashMap<(OrientKey, CellOrdersKey), usize> = HashMap::new();
        let mut unique_keys = Vec::new();
        let mut cell_slots = Vec::with_capacity(mixed.n_cells());
        for ci in 0..mixed.n_cells() {
            let ct = mixed.cell_type(ci);
            let ord = hc_dm.cell_orders(mixed, ci);
            let key = (OrientKey::new(ct, hc_dm.cell_orientation(ci)), CellOrdersKey::new(ct, &ord));
            let slot = *map.entry(key).or_insert_with(|| {
                let id = unique_keys.len();
                unique_keys.push(key);
                id
            });
            cell_slots.push(slot);
        }
        let tables: Vec<RefHCurlTable> = femcore::par::chunk_map(unique_keys.len(), unique_keys.len() > 1, |i| {
            let (okey, ord_key) = unique_keys[i];
            let orient = okey.orientation();
            let ord = ord_key.orders();
            RefHCurlTable::compute(okey.ct, &ord, &orient, &ref_nodes[okey.ct.code() as usize])
        });
        Self { cell_slots, tables, ref_nodes, space, stride }
    }

    #[cfg(test)]
    fn sample_cell_nodes(&self, mixed: &MixedDiscretisation, hc_dm: &HpDofMap, x: &[C]) -> (Vec<[C; 3]>, Vec<[C; 3]>) {
        let mut out = self.sample_all_modes(mixed, hc_dm, std::slice::from_ref(&x.to_vec()));
        out.pop().unwrap()
    }

    pub(crate) fn sample_all_modes(
        &self,
        mixed: &MixedDiscretisation,
        hc_dm: &HpDofMap,
        xs: &[Vec<C>],
    ) -> Vec<(Vec<[C; 3]>, Vec<[C; 3]>)> {
        let nc = mixed.n_cells();
        let n_modes = xs.len();
        let nan3 = [c(f64::NAN, f64::NAN); 3];
        if n_modes == 0 {
            return Vec::new();
        }
        let nparts = if nc < 64 { 1 } else { nc.div_ceil(32).clamp(1, 16) };
        let chunk = nc.div_ceil(nparts).max(1);
        let nt = femcore::par::threads_up_to(16);
        let stride = self.stride;

        let parts: Vec<(usize, Vec<(Vec<[C; 3]>, Vec<[C; 3]>)>)> =
            femcore::par::chunk_map(nparts, nt > 1 && nparts > 1, |t| {
                let c0 = (t * chunk).min(nc);
                let c1 = ((t + 1) * chunk).min(nc);
                let len = (c1 - c0) * stride;
                let mut local: Vec<(Vec<[C; 3]>, Vec<[C; 3]>)> =
                    (0..n_modes).map(|_| (vec![nan3; len], vec![nan3; len])).collect();
                let mut sn = Vec::new();
                let mut sdn = Vec::new();

                for ci in c0..c1 {
                    let ct = mixed.cell_type(ci);
                    let iso = IsoparametricCell::from_mesh(mixed, ci);
                    let tab = &self.tables[self.cell_slots[ci]];
                    let cdofs = hc_dm.cell_dofs(ci);
                    let refs = &self.ref_nodes[ct.code() as usize];
                    debug_assert_eq!(refs.len(), tab.n_pts);
                    debug_assert_eq!(cdofs.len(), tab.nloc);
                    let base = (ci - c0) * stride;
                    for (q, xi) in refs.iter().enumerate() {
                        let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                        let jit = &jac.j_inv_t;
                        let jj = &jac.j;
                        let inv_det = 1.0 / jac.det;
                        let row = q * tab.nloc;
                        for (m, x) in xs.iter().enumerate() {
                            let mut e_ref = [c(0.0, 0.0); 3];
                            let mut c_ref = [c(0.0, 0.0); 3];
                            for (a, &gd) in cdofs.iter().enumerate() {
                                let coef = x[gd];
                                let wr = tab.vals[row + a];
                                let cr = tab.curls[row + a];
                                for k in 0..3 {
                                    e_ref[k] += coef * wr[k];
                                    c_ref[k] += coef * cr[k];
                                }
                            }
                            let mut eq = [c(0.0, 0.0); 3];
                            let mut cq = [c(0.0, 0.0); 3];
                            for k in 0..3 {
                                eq[k] = e_ref[0] * jit[k][0] + e_ref[1] * jit[k][1] + e_ref[2] * jit[k][2];
                                cq[k] = (c_ref[0] * jj[k][0] + c_ref[1] * jj[k][1] + c_ref[2] * jj[k][2]) * inv_det;
                            }
                            local[m].0[base + q] = eq;
                            local[m].1[base + q] = cq;
                        }
                    }
                }
                (c0, local)
            });

        let mut out: Vec<(Vec<[C; 3]>, Vec<[C; 3]>)> =
            (0..n_modes).map(|_| (vec![nan3; nc * stride], vec![nan3; nc * stride])).collect();
        for (c0, local) in parts {
            let offset = c0 * stride;
            for (m, (le, lc)) in local.into_iter().enumerate() {
                if !le.is_empty() {
                    out[m].0[offset..offset + le.len()].copy_from_slice(&le);
                    out[m].1[offset..offset + lc.len()].copy_from_slice(&lc);
                }
            }
        }
        out
    }
}

pub(crate) struct QuadHCurlTable {
    pub(crate) pts: Vec<[f64; 3]>,
    pub(crate) w: Vec<f64>,
    pub(crate) ref_tab: RefHCurlTable,
}

pub(crate) fn build_quad_hcurl_tables(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
) -> (Vec<usize>, Vec<QuadHCurlTable>) {
    let mut map: HashMap<(OrientKey, CellOrdersKey, usize), usize> = HashMap::new();
    let mut rule_map: HashMap<(CellType, usize), usize> = HashMap::new();
    let mut unique_rules = Vec::new();
    let mut unique_keys = Vec::new();
    let mut cell_slots = Vec::with_capacity(mixed.n_cells());
    for ci in 0..mixed.n_cells() {
        let ct = mixed.cell_type(ci);
        let ord = hc_dm.cell_orders(mixed, ci);
        let ord_key = CellOrdersKey::new(ct, &ord);
        let qdeg = (2 * (ord_key.max_order() as usize) + 2).min(16);
        let okey = OrientKey::new(ct, hc_dm.cell_orientation(ci));
        let key = (okey, ord_key, qdeg);
        let slot = *map.entry(key).or_insert_with(|| {
            let rule_id = *rule_map.entry((ct, qdeg)).or_insert_with(|| {
                let rid = unique_rules.len();
                unique_rules.push((ct, qdeg));
                rid
            });
            let id = unique_keys.len();
            unique_keys.push((okey, ord_key, rule_id));
            id
        });
        cell_slots.push(slot);
    }
    let rules: Vec<(Vec<[f64; 3]>, Vec<f64>)> =
        femcore::par::chunk_map(unique_rules.len(), unique_rules.len() > 1, |i| {
            let (ct, qd) = unique_rules[i];
            let r = hp_quad_rule(ct, qd);
            (r.pts, r.w)
        });
    let tables: Vec<QuadHCurlTable> = femcore::par::chunk_map(unique_keys.len(), unique_keys.len() > 1, |i| {
        let (okey, ord_key, rule_id) = unique_keys[i];
        let (pts, w) = rules[rule_id].clone();
        let orient = okey.orientation();
        let ord = ord_key.orders();
        let ref_tab = RefHCurlTable::compute(okey.ct, &ord, &orient, &pts);
        QuadHCurlTable { pts, w, ref_tab }
    });
    (cell_slots, tables)
}

struct ModeMetricsHpEvaluator {
    cell_slots: Vec<usize>,
    tables: Vec<QuadHCurlTable>,
    domains: Vec<i32>,
    any_pml: bool,
}

struct ModeHpMetrics {
    u_e_phys: f64,
    u_k_phys: f64,
    comp_shares: [f64; 3],
    domain_shares: Vec<(i32, f64)>,
    layer_fraction: f64,
}

impl ModeMetricsHpEvaluator {
    fn new(mixed: &MixedDiscretisation, hc_dm: &HpDofMap, pml_cells: &[bool]) -> Self {
        let (cell_slots, tables) = build_quad_hcurl_tables(mixed, hc_dm);
        let mut domains: Vec<i32> =
            (0..mixed.n_cells()).filter(|&ci| !pml_cells[ci]).map(|ci| mixed.cell_labels[ci]).collect();
        domains.sort_unstable();
        domains.dedup();
        let any_pml = pml_cells.iter().any(|&p| p);
        Self { cell_slots, tables, domains, any_pml }
    }

    fn eval_all_modes(
        &self,
        mixed: &MixedDiscretisation,
        hc_dm: &HpDofMap,
        xs: &[Vec<C>],
        pml_cells: &[bool],
        eps_phys_re: &CellProp<[[f64; 3]; 3]>,
        mur_phys: &CellProp<f64>,
    ) -> Vec<ModeHpMetrics> {
        #[derive(Clone)]
        struct ModeAcc {
            comp_e: [f64; 3],
            dom_e: Vec<f64>,
            u_e_phys: f64,
            u_e_pml: f64,
            u_k_phys: f64,
        }

        let nc = mixed.n_cells();
        let n_modes = xs.len();
        if n_modes == 0 {
            return Vec::new();
        }
        let ndom = self.domains.len();
        let nparts = if nc < 64 { 1 } else { nc.div_ceil(32).clamp(1, 16) };
        let chunk = nc.div_ceil(nparts).max(1);
        let nt = femcore::par::threads_up_to(16);

        let parts: Vec<Vec<ModeAcc>> = femcore::par::chunk_map(nparts, nt > 1 && nparts > 1, |t| {
            let c0 = (t * chunk).min(nc);
            let c1 = ((t + 1) * chunk).min(nc);
            let mut accs =
                vec![
                    ModeAcc { comp_e: [0.0; 3], dom_e: vec![0.0; ndom], u_e_phys: 0.0, u_e_pml: 0.0, u_k_phys: 0.0 };
                    n_modes
                ];
            let mut sn = Vec::new();
            let mut sdn = Vec::new();

            for ci in c0..c1 {
                let iso = IsoparametricCell::from_mesh(mixed, ci);
                let qt = &self.tables[self.cell_slots[ci]];
                let cdofs = hc_dm.cell_dofs(ci);
                let is_pml = pml_cells[ci];
                let d_idx = if is_pml {
                    usize::MAX
                } else {
                    self.domains.binary_search(&mixed.cell_labels[ci]).unwrap_or(usize::MAX)
                };
                let er = eps_phys_re.get_cell(&mixed.cell_labels, ci);
                let inv_mur = 1.0 / *mur_phys.get_cell(&mixed.cell_labels, ci);

                for (q, (xi, &w_ref)) in qt.pts.iter().zip(&qt.w).enumerate() {
                    let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                    let jit = &jac.j_inv_t;
                    let jj = &jac.j;
                    let inv_det = 1.0 / jac.det;
                    let wq = w_ref * jac.det.abs();
                    let row = q * qt.ref_tab.nloc;

                    for (m, x) in xs.iter().enumerate() {
                        let acc = &mut accs[m];
                        let mut e_ref = [c(0.0, 0.0); 3];
                        let mut c_ref = [c(0.0, 0.0); 3];
                        for (a, &gd) in cdofs.iter().enumerate() {
                            let coef = x[gd];
                            let wr = qt.ref_tab.vals[row + a];
                            for k in 0..3 {
                                e_ref[k] += coef * wr[k];
                            }
                            if !is_pml {
                                let cr = qt.ref_tab.curls[row + a];
                                for k in 0..3 {
                                    c_ref[k] += coef * cr[k];
                                }
                            }
                        }
                        let eq = [
                            e_ref[0] * jit[0][0] + e_ref[1] * jit[0][1] + e_ref[2] * jit[0][2],
                            e_ref[0] * jit[1][0] + e_ref[1] * jit[1][1] + e_ref[2] * jit[1][2],
                            e_ref[0] * jit[2][0] + e_ref[1] * jit[2][1] + e_ref[2] * jit[2][2],
                        ];
                        let mut e_eps_e = 0.0_f64;
                        for a in 0..3 {
                            for b in 0..3 {
                                e_eps_e += er[a][b] * (eq[a].conj() * eq[b]).re;
                            }
                        }
                        if is_pml {
                            acc.u_e_pml += e_eps_e * wq;
                        } else {
                            acc.u_e_phys += e_eps_e * wq;
                            for k in 0..3 {
                                acc.comp_e[k] += er[k][k].abs() * eq[k].norm_sqr() * wq;
                            }
                            if d_idx != usize::MAX {
                                acc.dom_e[d_idx] += e_eps_e * wq;
                            }
                            let cq = [
                                (c_ref[0] * jj[0][0] + c_ref[1] * jj[0][1] + c_ref[2] * jj[0][2]) * inv_det,
                                (c_ref[0] * jj[1][0] + c_ref[1] * jj[1][1] + c_ref[2] * jj[1][2]) * inv_det,
                                (c_ref[0] * jj[2][0] + c_ref[1] * jj[2][1] + c_ref[2] * jj[2][2]) * inv_det,
                            ];
                            acc.u_k_phys += inv_mur * (cq[0].norm_sqr() + cq[1].norm_sqr() + cq[2].norm_sqr()) * wq;
                        }
                    }
                }
            }
            accs
        });

        let mut merged =
            vec![
                ModeAcc { comp_e: [0.0; 3], dom_e: vec![0.0; ndom], u_e_phys: 0.0, u_e_pml: 0.0, u_k_phys: 0.0 };
                n_modes
            ];
        for part in parts {
            for (m, p) in part.into_iter().enumerate() {
                let dst = &mut merged[m];
                for k in 0..3 {
                    dst.comp_e[k] += p.comp_e[k];
                }
                for d in 0..ndom {
                    dst.dom_e[d] += p.dom_e[d];
                }
                dst.u_e_phys += p.u_e_phys;
                dst.u_e_pml += p.u_e_pml;
                dst.u_k_phys += p.u_k_phys;
            }
        }

        merged
            .into_iter()
            .map(|acc| {
                let comp_tot = acc.comp_e[0] + acc.comp_e[1] + acc.comp_e[2];
                let comp_shares = if comp_tot > 0.0 {
                    [acc.comp_e[0] / comp_tot, acc.comp_e[1] / comp_tot, acc.comp_e[2] / comp_tot]
                } else {
                    [0.0; 3]
                };
                let dom_tot: f64 = acc.dom_e.iter().sum();
                let domain_shares = self
                    .domains
                    .iter()
                    .enumerate()
                    .map(|(d, &label)| (label, if dom_tot > 0.0 { acc.dom_e[d] / dom_tot } else { 0.0 }))
                    .collect();
                let u_all = acc.u_e_phys + acc.u_e_pml;
                let layer_fraction =
                    if self.any_pml && u_all > 0.0 { (acc.u_e_pml / u_all).clamp(0.0, 1.0) } else { 0.0 };
                ModeHpMetrics {
                    u_e_phys: acc.u_e_phys,
                    u_k_phys: acc.u_k_phys,
                    comp_shares,
                    domain_shares,
                    layer_fraction,
                }
            })
            .collect()
    }
}

fn dsu_find(p: &mut [usize], mut i: usize) -> usize {
    while p[i] != i {
        p[i] = p[p[i]];
        i = p[i];
    }
    i
}

fn pec_components_and_seeds_hp(
    nv: usize,
    ext_pec_vertex: &BTreeSet<usize>,
    ext_pec_edges: &[(usize, usize)],
    cond_vertices: &BTreeSet<usize>,
    cond_dsu_edges: &[(usize, usize)],
    periodic_h1_rels: &[(usize, usize, C)],
    hc_red: &Reduction,
    g_full: &Csr,
) -> (usize, Vec<Vec<C>>) {
    if ext_pec_vertex.is_empty() || nv == 0 {
        return (0, Vec::new());
    }
    let mut pec_vertex = ext_pec_vertex.clone();
    if !cond_vertices.is_empty() {
        let mut cparent: Vec<usize> = (0..nv).collect();
        for &(a, b) in cond_dsu_edges {
            if a < nv && b < nv {
                let (ra, rb) = (dsu_find(&mut cparent, a), dsu_find(&mut cparent, b));
                if ra != rb {
                    cparent[ra.max(rb)] = ra.min(rb);
                }
            }
        }
        let mut comp_touches_ext = BTreeSet::new();
        for &v in cond_vertices {
            if v < nv && ext_pec_vertex.contains(&v) {
                comp_touches_ext.insert(dsu_find(&mut cparent, v));
            }
        }
        for &v in cond_vertices {
            if v < nv && comp_touches_ext.contains(&dsu_find(&mut cparent, v)) {
                pec_vertex.insert(v);
            }
        }
    }
    let mut parent: Vec<usize> = (0..nv).collect();
    for &(a, b) in ext_pec_edges.iter().chain(cond_dsu_edges.iter()) {
        if a < nv && b < nv && pec_vertex.contains(&a) && pec_vertex.contains(&b) {
            let (ra, rb) = (dsu_find(&mut parent, a), dsu_find(&mut parent, b));
            if ra != rb {
                parent[ra.max(rb)] = ra.min(rb);
            }
        }
    }
    for &(d, s, factor) in periodic_h1_rels {
        if d < nv
            && s < nv
            && (factor - c(1.0, 0.0)).norm() < 1e-9
            && pec_vertex.contains(&d)
            && pec_vertex.contains(&s)
        {
            let (rd, rs) = (dsu_find(&mut parent, d), dsu_find(&mut parent, s));
            if rd != rs {
                parent[rd.max(rs)] = rd.min(rs);
            }
        }
    }
    let mut comps: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &v in &pec_vertex {
        if v < nv {
            comps.entry(dsu_find(&mut parent, v)).or_default().push(v);
        }
    }
    let k = comps.len();
    if k < 2 {
        return (k, Vec::new());
    }
    let n_full = g_full.nrows();
    let mut seeds = Vec::with_capacity(k - 1);
    for (_, verts) in comps.into_iter().skip(1) {
        let mut in_island = vec![false; nv];
        for v in verts {
            in_island[v] = true;
        }
        let mut c_full = vec![0.0_f64; n_full];
        for row in 0..n_full {
            let (cols, vals) = g_full.row(row);
            let mut s = 0.0_f64;
            for (&col, &val) in cols.iter().zip(vals) {
                let cu = col as usize;
                if cu < nv && in_island[cu] {
                    s += val;
                }
            }
            c_full[row] = s;
        }
        let norm_full: f64 = c_full.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm_full <= 1e-30 {
            continue;
        }
        let seed: Vec<C> = hc_red.roots.iter().map(|&r| c(c_full[r], 0.0)).collect();
        let expanded = hc_red.expand(&seed);
        let compat_err: f64 =
            expanded.iter().zip(&c_full).map(|(e, &cf)| (*e - c(cf, 0.0)).norm_sqr()).sum::<f64>().sqrt();
        if compat_err <= 1e-10 * norm_full {
            seeds.push(seed);
        }
    }
    (k, seeds)
}

fn build_pec_sheet_normals(mixed: &MixedDiscretisation, pec_labels: &[i32]) -> Vec<Option<[f64; 3]>> {
    let mut out = vec![None; mixed.n_cells()];
    if pec_labels.is_empty() {
        return out;
    }
    let mut tri_to_cell: HashMap<[u32; 3], usize> = HashMap::new();
    let mut quad_to_cell: HashMap<[u32; 4], usize> = HashMap::new();
    for ci in 0..mixed.n_cells() {
        let ct = mixed.cell_type(ci);
        let vs = mixed.cell(ci);
        for lf in cell_local_tri_faces(ct) {
            let mut key = [vs[lf[0]], vs[lf[1]], vs[lf[2]]];
            key.sort_unstable();
            tri_to_cell.entry(key).or_insert(ci);
        }
        for lq in cell_local_quad_faces(ct) {
            let mut key = [vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]];
            key.sort_unstable();
            quad_to_cell.entry(key).or_insert(ci);
        }
    }
    for f in 0..mixed.n_facets() {
        if !pec_labels.contains(&mixed.facet_labels[f]) {
            continue;
        }
        let fv = mixed.facet(f);
        let ci_opt = match mixed.facet_type(f) {
            FacetType::Tri3 => {
                let mut key = [fv[0], fv[1], fv[2]];
                key.sort_unstable();
                tri_to_cell.get(&key).copied()
            }
            FacetType::Quad4 => {
                let mut key = [fv[0], fv[1], fv[2], fv[3]];
                key.sort_unstable();
                quad_to_cell.get(&key).copied()
            }
            FacetType::Edge2 => None,
        };
        if let Some(ci) = ci_opt {
            let uv = if mixed.facet_type(f) == FacetType::Quad4 { [0.0, 0.0] } else { [1.0 / 3.0, 1.0 / 3.0] };
            let (_, _, n_hat) = eval_facet_jacobian(mixed, f, &uv);
            out[ci] = Some(n_hat);
        }
    }
    out
}

fn is_scalar_real_m3(m: &[[f64; 3]; 3]) -> Option<f64> {
    let d = m[0][0];
    let tol = 1e-15 * d.abs().max(1.0);
    if (m[1][1] - d).abs() <= tol
        && (m[2][2] - d).abs() <= tol
        && m[0][1].abs() <= tol
        && m[0][2].abs() <= tol
        && m[1][0].abs() <= tol
        && m[1][2].abs() <= tol
        && m[2][0].abs() <= tol
        && m[2][1].abs() <= tol
    {
        Some(d)
    } else {
        None
    }
}

fn real_prolong_from_reduction(red: &Reduction) -> Csr {
    let mut indptr = Vec::with_capacity(red.n + 1);
    let mut indices = Vec::with_capacity(red.n);
    let mut data = Vec::with_capacity(red.n);
    indptr.push(0);
    for i in 0..red.n {
        let col = red.index_of[i];
        if col != usize::MAX {
            indices.push(col);
            data.push(red.ratio[i].re);
        }
        indptr.push(indices.len());
    }
    Csr::from_raw(red.n, red.n_reduced(), indptr, indices, data)
}

fn extract_reduced_grad_real(g_full: &Csr, hc_red: &Reduction, h1_red: &Reduction) -> Csr {
    let p_h1 = real_prolong_from_reduction(h1_red);
    let g_nodes = spmm(g_full, &p_h1);
    let mut indptr = Vec::with_capacity(hc_red.n_reduced() + 1);
    let mut indices = Vec::new();
    let mut data = Vec::new();
    indptr.push(0);
    for &r in &hc_red.roots {
        let (cols, vals) = g_nodes.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            if val != 0.0 {
                indices.push(col as usize);
                data.push(val);
            }
        }
        indptr.push(indices.len());
    }
    Csr::from_raw(hc_red.n_reduced(), h1_red.n_reduced(), indptr, indices, data)
}

pub(crate) fn extract_reduced_grad_complex(g_full: &Csr, hc_red: &Reduction, h1_red: &Reduction) -> CCsr {
    let g_full_c = g_full.to_complex();
    let p_h1 = h1_red.prolong();
    let g_nodes = ccsr_mul(&g_full_c, &p_h1);
    let mut indptr = Vec::with_capacity(hc_red.n_reduced() + 1);
    let mut indices = Vec::new();
    let mut data = Vec::new();
    indptr.push(0);
    for &r in &hc_red.roots {
        let (cols, vals) = g_nodes.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            if val != c(0.0, 0.0) {
                indices.push(col as usize);
                data.push(val);
            }
        }
        indptr.push(indices.len());
    }
    CCsr::from_raw(hc_red.n_reduced(), h1_red.n_reduced(), indptr, indices, data)
}

pub(crate) struct HpCavityConstraints {
    pub(crate) hc_red: Reduction,
    pub(crate) h1_red: Reduction,
    pub(crate) g_full: Csr,
    pub(crate) pec_components: usize,
    pub(crate) dc_seed_cols: Vec<Vec<C>>,
    pub(crate) periodic_h1_rels: Vec<(usize, usize, C)>,
    pub(crate) pec_sheet_normals: Vec<Option<[f64; 3]>>,
}

pub(crate) fn build_hp_order_spec(
    mixed: &MixedDiscretisation,
    problem: &Problem,
    order: u8,
) -> Result<HpOrderSpec, String> {
    if !problem.cell_orders.is_empty() {
        if problem.cell_orders.len() != mixed.n_cells() {
            return Err(format!(
                "cell_orders length {} does not match mesh cell count {}",
                problem.cell_orders.len(),
                mixed.n_cells()
            ));
        }
        for (ci, &p) in problem.cell_orders.iter().enumerate() {
            if !(1..=MAX_EMS_HP_ORDER).contains(&p) {
                return Err(format!("cell {ci} order {p} is outside supported hp range 1..={MAX_EMS_HP_ORDER}"));
            }
        }
        Ok(HpOrderSpec::from_cell_orders(mixed, problem.cell_orders.clone()))
    } else {
        Ok(HpOrderSpec::uniform(mixed, order))
    }
}

pub(crate) fn build_hp_periodic_matches_and_vkey(
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<(Vec<crate::mixed_ops::MixedPeriodicMatch>, Vec<u32>), String> {
    let mut matches = Vec::with_capacity(problem.periodic.len());
    for p in &problem.periodic {
        matches.push(match_vertices_mixed(mixed, p)?);
    }
    let vkey = if matches.is_empty() {
        (0..mixed.n_points() as u32).collect()
    } else {
        let vmap_refs: Vec<&HashMap<u32, u32>> = matches.iter().map(|m| &m.map).collect();
        hp_periodic_vkey(mixed.n_points(), &vmap_refs)
    };
    Ok((matches, vkey))
}

pub(crate) fn build_hp_cavity_constraints(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    h1_dm: &HpDofMap,
    matches: &[crate::mixed_ops::MixedPeriodicMatch],
    problem: &Problem,
    use_real_periodic: bool,
) -> Result<HpCavityConstraints, String> {
    let nv = mixed.n_points();
    let g_full = hp_gradient_matrix(mixed, h1_dm, hc_dm)?;

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;

    let mut hc_fixed_set = BTreeSet::new();
    let mut h1_fixed_set = BTreeSet::new();
    let mut ext_pec_vertex = BTreeSet::new();
    let mut ext_pec_edges: Vec<(usize, usize)> = Vec::new();
    let mut cond_vertices = BTreeSet::new();
    let mut cond_dsu_edges: Vec<(usize, usize)> = Vec::new();

    for f in 0..mixed.n_facets() {
        let label = mixed.facet_labels[f];
        let is_ext_pec = mixed.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec_facets[f] || (!problem.pmc.contains(&label) && !sym_pmc_facets[f]));
        let is_int_pec = problem.pec.contains(&label);
        if !is_ext_pec && !is_int_pec {
            continue;
        }
        hc_fixed_set.extend(hc_dm.facet_dofs(mixed, f));
        let h1_fdofs = h1_dm.facet_dofs(mixed, f);
        let fv = mixed.facet(f);
        let le: &[(usize, usize)] = match mixed.facet_type(f) {
            FacetType::Edge2 => &[(0, 1)],
            FacetType::Tri3 => &TRI_EDGES,
            FacetType::Quad4 => &QUAD_EDGES,
        };
        if is_ext_pec {
            h1_fixed_set.extend(h1_fdofs);
            for &v in fv {
                ext_pec_vertex.insert(v as usize);
            }
            for &(i, j) in le {
                ext_pec_edges.push((fv[i] as usize, fv[j] as usize));
            }
        } else {
            // Interior PEC sheet: pin higher-order tangential H¹ edge/face bubbles (d >= nv) and
            // tie/ground vertex DOFs via connected components (matching cavity.rs).
            for d in h1_fdofs {
                if d >= nv {
                    h1_fixed_set.insert(d);
                }
            }
            for &v in fv {
                cond_vertices.insert(v as usize);
            }
            for &(i, j) in le {
                cond_dsu_edges.push((fv[i] as usize, fv[j] as usize));
            }
        }
    }

    let mut hc_rels = Vec::new();
    let mut periodic_h1_rels = Vec::new();
    for (p, mt) in problem.periodic.iter().zip(matches) {
        hc_rels.extend(hp_periodic_relations(mixed, hc_dm, &mt.src_facets, &mt.map, p.phase)?);
        periodic_h1_rels.extend(hp_periodic_relations(mixed, h1_dm, &mt.src_facets, &mt.map, p.phase)?);
    }
    if use_real_periodic {
        for rel in &mut hc_rels {
            if rel.2.im.abs() < 1e-12 {
                rel.2.im = 0.0;
            }
        }
        for rel in &mut periodic_h1_rels {
            if rel.2.im.abs() < 1e-12 {
                rel.2.im = 0.0;
            }
        }
    }

    let mut h1_rels = periodic_h1_rels.clone();
    let mut pec_vertex = ext_pec_vertex.clone();
    if !cond_vertices.is_empty() {
        let mut parent: Vec<usize> = (0..nv).collect();
        for &(a, b) in &cond_dsu_edges {
            if a < nv && b < nv {
                let (ra, rb) = (dsu_find(&mut parent, a), dsu_find(&mut parent, b));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            }
        }
        let mut comp_touches_ext = BTreeSet::new();
        for &v in &cond_vertices {
            if ext_pec_vertex.contains(&v) {
                comp_touches_ext.insert(dsu_find(&mut parent, v));
            }
        }
        for &v in &cond_vertices {
            let root = dsu_find(&mut parent, v);
            if comp_touches_ext.contains(&root) {
                pec_vertex.insert(v);
                h1_fixed_set.insert(v);
            } else if v != root {
                h1_rels.push((v, root, c(1.0, 0.0)));
            }
        }
    }

    // When no PEC vertex is pinned and every periodic pair has unit phase (or there are no
    // periodic pairs, e.g. all-PMC box), pin one vertex per connected H¹ component so
    // `S = G^H M G` is strictly nonsingular.
    if pec_vertex.is_empty()
        && nv > 0
        && problem.periodic.iter().all(|p| (phase_factor(p.phase) - c(1.0, 0.0)).norm() < 1e-9)
    {
        let mut comp_dsu: Vec<usize> = (0..nv).collect();
        for &(a, b) in &mixed.edges {
            let (ra, rb) = (dsu_find(&mut comp_dsu, a as usize), dsu_find(&mut comp_dsu, b as usize));
            if ra != rb {
                comp_dsu[ra.max(rb)] = ra.min(rb);
            }
        }
        for &(d, s, _) in &h1_rels {
            if d < nv && s < nv {
                let (rd, rs) = (dsu_find(&mut comp_dsu, d), dsu_find(&mut comp_dsu, s));
                if rd != rs {
                    comp_dsu[rd.max(rs)] = rd.min(rs);
                }
            }
        }
        let mut pinned_roots = BTreeSet::new();
        for v in 0..nv {
            let r = dsu_find(&mut comp_dsu, v);
            if pinned_roots.insert(r) {
                h1_fixed_set.insert(v);
            }
        }
    }

    let hc_fixed: Vec<usize> = hc_fixed_set.into_iter().collect();
    let h1_fixed: Vec<usize> = h1_fixed_set.into_iter().collect();
    let hc_red = Reduction::build(hc_dm.n_dofs, &hc_rels, &hc_fixed);
    let h1_red = Reduction::build(h1_dm.n_dofs, &h1_rels, &h1_fixed);
    let (pec_components, dc_seed_cols) = pec_components_and_seeds_hp(
        nv,
        &ext_pec_vertex,
        &ext_pec_edges,
        &cond_vertices,
        &cond_dsu_edges,
        &periodic_h1_rels,
        &hc_red,
        &g_full,
    );
    let pec_sheet_normals = build_pec_sheet_normals(mixed, &problem.pec);

    Ok(HpCavityConstraints {
        hc_red,
        h1_red,
        g_full,
        pec_components,
        dc_seed_cols,
        periodic_h1_rels,
        pec_sheet_normals,
    })
}

fn extract_real_dc_modes_hp(
    seeds: &[Vec<C>],
    kr: &Csr,
    mr: &Csr,
    sigma: f64,
    project_g: &dyn Fn(&mut Vec<f64>),
) -> Vec<(Vec<f64>, Vec<f64>)> {
    if seeds.is_empty() {
        return Vec::new();
    }
    let sig = sigma.max(1e-30);
    let mut out: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(seeds.len());
    for seed in seeds {
        let mut q: Vec<f64> = seed.iter().map(|z| z.re).collect();
        project_g(&mut q);
        for _ in 0..2 {
            for (pq, pmq) in &out {
                let dot: f64 = pmq.iter().zip(&q).map(|(a, b)| a * b).sum();
                for (qi, pqi) in q.iter_mut().zip(pq) {
                    *qi -= dot * pqi;
                }
            }
        }
        let mq = mr.matvec(&q);
        let m_sq: f64 = q.iter().zip(&mq).map(|(a, b)| a * b).sum();
        if m_sq <= 1e-28 {
            continue;
        }
        let inv = 1.0 / m_sq.sqrt();
        for qi in &mut q {
            *qi *= inv;
        }
        let mq = mr.matvec(&q);
        let kq = kr.matvec(&q);
        let knorm = kq.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mnorm = mq.iter().map(|v| v * v).sum::<f64>().sqrt();
        if knorm <= 1e-8 * sig * mnorm.max(1e-300) {
            out.push((q, mq));
        }
    }
    out
}

fn extract_complex_dc_modes_hp(
    seeds: &[Vec<C>],
    kc: &CCsr,
    mc: &CCsr,
    sigma: f64,
    project_g: &dyn Fn(&mut Vec<C>),
) -> Vec<(Vec<C>, Vec<C>, C)> {
    if seeds.is_empty() {
        return Vec::new();
    }
    let sig = sigma.max(1e-30);
    let kh = ccsr_adjoint(kc);
    let mh = ccsr_adjoint(mc);
    let mut out: Vec<(Vec<C>, Vec<C>, C)> = Vec::with_capacity(seeds.len());
    for seed in seeds {
        let mut q = seed.clone();
        project_g(&mut q);
        for _ in 0..2 {
            for (pq, wl, denom) in &out {
                let num: C = wl.iter().zip(&q).map(|(w, qi)| w.conj() * qi).sum();
                let alpha = num / *denom;
                for (qi, pqi) in q.iter_mut().zip(pq) {
                    *qi -= alpha * *pqi;
                }
            }
        }
        let qnorm = q.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if qnorm <= 1e-14 {
            continue;
        }
        let inv = 1.0 / qnorm;
        for qi in &mut q {
            *qi *= inv;
        }
        let kq = kc.matvec(&q);
        let mq = mc.matvec(&q);
        let knorm = kq.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let mnorm = mq.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if knorm > 1e-8 * sig * mnorm.max(1e-300) {
            continue;
        }
        let kh_q = kh.matvec(&q);
        let kh_q_norm = kh_q.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let u_left = if kh_q_norm <= 1e-8 * sig * mnorm.max(1e-300) {
            q.clone()
        } else {
            let qc: Vec<C> = q.iter().map(|z| z.conj()).collect();
            let kh_qc = kh.matvec(&qc);
            let kh_qc_norm = kh_qc.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            if kh_qc_norm <= 1e-8 * sig * mnorm.max(1e-300) {
                qc
            } else {
                continue;
            }
        };
        let w_left = mh.matvec(&u_left);
        let denom: C = w_left.iter().zip(&q).map(|(w, qi)| w.conj() * qi).sum();
        if denom.norm() > 1e-20 {
            out.push((q, w_left, denom));
        }
    }
    out
}

fn rigal_gaches_real(kr: &Csr, mr: &Csr, values: &[f64], vectors: &[Vec<f64>]) -> Vec<f64> {
    let k_fro = kr.frobenius();
    let m_fro = mr.frobenius();
    values
        .iter()
        .zip(vectors)
        .map(|(&lam, x)| {
            let kx = kr.matvec(x);
            let mx = mr.matvec(x);
            let r_norm = kx.iter().zip(&mx).map(|(&a, &b)| (a - lam * b).powi(2)).sum::<f64>().sqrt();
            let kx_norm = kx.iter().map(|v| v * v).sum::<f64>().sqrt();
            let mx_norm = mx.iter().map(|v| v * v).sum::<f64>().sqrt();
            let x_norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            let denom = kx_norm + lam.abs() * mx_norm;
            let rg_scale = (k_fro + lam.abs() * m_fro) * x_norm;
            if denom < 1e-10 * rg_scale {
                r_norm / (rg_scale + 1e-30)
            } else {
                r_norm / (denom + 1e-30)
            }
        })
        .collect()
}

fn rigal_gaches_complex(kc: &CCsr, mc: &CCsr, values: &[C], vectors: &[Vec<C>]) -> Vec<f64> {
    let k_fro = kc.frobenius();
    let m_fro = mc.frobenius();
    values
        .iter()
        .zip(vectors)
        .map(|(&lam, x)| {
            let kx = kc.matvec(x);
            let mx = mc.matvec(x);
            let r_norm = kx.iter().zip(&mx).map(|(&a, &b)| (a - lam * b).norm_sqr()).sum::<f64>().sqrt();
            let kx_norm = kx.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            let mx_norm = mx.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            let x_norm = x.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            let denom = kx_norm + lam.norm() * mx_norm;
            let rg_scale = (k_fro + lam.norm() * m_fro) * x_norm;
            if denom < 1e-10 * rg_scale {
                r_norm / (rg_scale + 1e-30)
            } else {
                r_norm / (denom + 1e-30)
            }
        })
        .collect()
}

struct HpProjUnwind(String);

pub(crate) struct HpEigenOutput {
    pub freqs: Vec<(C, usize)>,
    pub vectors: Vec<Vec<C>>,
    residuals: Vec<f64>,
    grad_leaks: Vec<f64>,
    solver_kind: &'static str,
    restarts: usize,
    dim: usize,
    converged: bool,
    condense_log: Option<String>,
}

pub(crate) enum HpOperator {
    Real { kr: Csr, mr: Csr, gr: Csr, gt: Csr, s_solver: Option<DirectSolver<f64>> },
    Complex { kc: CCsr, mc: CCsr, g_red: CCsr, g_h: CCsr, s_solver: Option<DirectSolver<C>>, hermitian: bool },
}

#[allow(clippy::too_many_arguments)]
fn solve_hp_eigen_pass(
    op: &HpOperator,
    dc_seed_cols: &[Vec<C>],
    interior_blocks: &[Vec<usize>],
    f0: f64,
    sigma: f64,
    n_ask: usize,
    exclude_static: bool,
    use_mixed_fp32: bool,
    par_solve_min_n: usize,
) -> Result<(HpEigenOutput, Vec<Vec<C>>), String> {
    match op {
        HpOperator::Real { kr, mr, gr, gt, s_solver } => {
            let proj_grad_vec = |x: &[f64]| -> Vec<f64> {
                let Some(ref solver) = s_solver else {
                    return vec![0.0; x.len()];
                };
                let t = mr.matvec(x);
                let g = gt.matvec(&t);
                let y = match solver.try_solve(&g) {
                    Ok(y) => y,
                    Err(e) if e == femcore::progress::CANCELLED => {
                        femcore::linalg::driver::cancel_point();
                        resume_unwind(Box::new(HpProjUnwind(e)));
                    }
                    Err(e) => resume_unwind(Box::new(HpProjUnwind(e))),
                };
                gr.matvec(&y)
            };
            let proj_g = |x: &mut Vec<f64>| {
                if s_solver.is_some() {
                    let gy = proj_grad_vec(x);
                    for (a, b) in x.iter_mut().zip(&gy) {
                        *a -= b;
                    }
                }
            };
            let (dc_modes, pairs, condense_log) = match catch_unwind(AssertUnwindSafe(|| -> Result<_, String> {
                let dc_modes = extract_real_dc_modes_hp(dc_seed_cols, kr, mr, sigma, &proj_g);
                let project = |x: &mut Vec<f64>| {
                    proj_g(x);
                    for (q, mq) in &dc_modes {
                        let alpha: f64 = mq.iter().zip(x.iter()).map(|(a, b)| a * b).sum();
                        for (xi, qi) in x.iter_mut().zip(q) {
                            *xi -= alpha * qi;
                        }
                    }
                };
                let proj_opt = (s_solver.is_some() || !dc_modes.is_empty()).then_some(&project as _);
                let (pairs, condense_log) = if use_mixed_fp32 {
                    (eigs_sym_indefinite_mixed(kr, mr, sigma, n_ask, &EigOpts::default(), proj_opt)?, None)
                } else if !interior_blocks.is_empty() {
                    let mut cond =
                        CondensedShiftedSolver::new(kr, Some(mr), interior_blocks.to_vec(), Definiteness::General)
                            .map_err(|e| format!("static condensation failed: {e}"))?;
                    let pairs = eigs_sym_with_solver(
                        kr,
                        mr,
                        sigma,
                        n_ask,
                        EigSymmetry::Hermitian,
                        &EigOpts::default(),
                        proj_opt,
                        &mut cond,
                    )?;
                    let note = (cond.n_eliminated() > 0 && cond.stats().factor_nnz > 0).then(|| {
                        format!(
                            "static condensation: eliminated {} cell-interior dofs ({} -> {}), condensed factor_nnz={}",
                            cond.n_eliminated(),
                            kr.nrows(),
                            cond.n_interface(),
                            cond.stats().factor_nnz
                        )
                    });
                    (pairs, note)
                } else {
                    (eigs_sym_indefinite(kr, mr, sigma, n_ask, &EigOpts::default(), proj_opt)?, None)
                };
                Ok((dc_modes, pairs, condense_log))
            })) {
                Ok(r) => r?,
                Err(payload) => match payload.downcast::<HpProjUnwind>() {
                    Ok(u) => return Err(u.0),
                    Err(payload) => resume_unwind(payload),
                },
            };
            let dc_vecs: Vec<Vec<C>> = dc_modes.iter().map(|(q, _)| q.iter().map(|&qi| c(qi, 0.0)).collect()).collect();
            let rg_res = rigal_gaches_real(kr, mr, &pairs.values, &pairs.vectors);
            let mut grad_leaks = Vec::with_capacity(pairs.vectors.len());
            let mut freqs = Vec::new();
            for (i, &l) in pairs.values.iter().enumerate() {
                let leak = if s_solver.is_some() {
                    let x = &pairs.vectors[i];
                    let xn = x.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
                    let gy = proj_grad_vec(x);
                    gy.iter().map(|v| v * v).sum::<f64>().sqrt() / xn
                } else {
                    0.0
                };
                grad_leaks.push(leak);
                if rg_res[i] > 1e-6 || leak > 1e-3 {
                    continue;
                }
                let f_re = l.max(0.0).sqrt() * (C0 / (2.0 * PI));
                if exclude_static && f_re <= 1e-6 * f0 {
                    continue;
                }
                freqs.push((c(f_re, 0.0), i));
            }
            let vectors = pairs.vectors.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
            let solver_kind = if use_mixed_fp32 { "mixed_fp32_real" } else { "projected_shift_invert_real" };
            Ok((
                HpEigenOutput {
                    freqs,
                    vectors,
                    residuals: rg_res,
                    grad_leaks,
                    solver_kind,
                    restarts: pairs.restarts,
                    dim: pairs.dim,
                    converged: pairs.converged,
                    condense_log,
                },
                dc_vecs,
            ))
        }
        HpOperator::Complex { kc, mc, g_red, g_h, s_solver, hermitian } => {
            let proj_grad_vec = |x: &[C]| -> Vec<C> {
                let Some(ref solver) = s_solver else {
                    return vec![c(0.0, 0.0); x.len()];
                };
                let t = mc.matvec(x);
                let g = g_h.matvec(&t);
                let y = match solver.try_solve(&g) {
                    Ok(y) => y,
                    Err(e) if e == femcore::progress::CANCELLED => {
                        femcore::linalg::driver::cancel_point();
                        resume_unwind(Box::new(HpProjUnwind(e)));
                    }
                    Err(e) => resume_unwind(Box::new(HpProjUnwind(e))),
                };
                g_red.matvec(&y)
            };
            let proj_g = |x: &mut Vec<C>| {
                if s_solver.is_some() {
                    let gy = proj_grad_vec(x);
                    for (a, b) in x.iter_mut().zip(&gy) {
                        *a -= *b;
                    }
                }
            };
            let (dc_modes, values, vectors, restarts, dim, converged, condense_log) = match catch_unwind(
                AssertUnwindSafe(|| -> Result<_, String> {
                    let dc_modes = extract_complex_dc_modes_hp(dc_seed_cols, kc, mc, sigma, &proj_g);
                    let project = |x: &mut Vec<C>| {
                        proj_g(x);
                        for (q, wl, denom) in &dc_modes {
                            let num: C = wl.iter().zip(x.iter()).map(|(w, xi)| w.conj() * xi).sum();
                            let alpha = num / *denom;
                            for (xi, qi) in x.iter_mut().zip(q) {
                                *xi -= alpha * *qi;
                            }
                        }
                    };
                    let proj_opt = (s_solver.is_some() || !dc_modes.is_empty()).then_some(&project as _);
                    if *hermitian {
                        let c_opts = EigenOptions { tol: 1e-10, par_solve_min_n, ..EigenOptions::default() };
                        if use_mixed_fp32 {
                            let p = eigs_near_mixed(
                                kc,
                                mc,
                                c(sigma, 0.0),
                                n_ask,
                                EigSymmetry::Hermitian,
                                &c_opts,
                                proj_opt,
                            )?;
                            Ok((dc_modes, p.values, p.vectors, p.restarts, p.dim, p.converged, None))
                        } else if !interior_blocks.is_empty() {
                            let mut cond = CondensedShiftedSolver::new(
                                kc,
                                Some(mc),
                                interior_blocks.to_vec(),
                                Definiteness::General,
                            )
                            .map_err(|e| format!("static condensation failed: {e}"))?;
                            let p = eigs_near_with_solver(
                                kc,
                                mc,
                                c(sigma, 0.0),
                                n_ask,
                                EigSymmetry::Hermitian,
                                &c_opts,
                                None,
                                proj_opt,
                                &mut cond,
                            )?;
                            let note = (cond.n_eliminated() > 0 && cond.stats().factor_nnz > 0).then(|| {
                                format!(
                                    "static condensation: eliminated {} cell-interior dofs ({} -> {}), condensed factor_nnz={}",
                                    cond.n_eliminated(),
                                    kc.nrows(),
                                    cond.n_interface(),
                                    cond.stats().factor_nnz
                                )
                            });
                            Ok((dc_modes, p.values, p.vectors, p.restarts, p.dim, p.converged, note))
                        } else {
                            let p = eigs_near(
                                kc,
                                mc,
                                c(sigma, 0.0),
                                n_ask,
                                EigSymmetry::Hermitian,
                                Definiteness::General,
                                &c_opts,
                                proj_opt,
                            )?;
                            Ok((dc_modes, p.values, p.vectors, p.restarts, p.dim, p.converged, None))
                        }
                    } else if use_mixed_fp32 {
                        let p = eigs_complex_projected_mixed(kc, mc, c(sigma, 0.0), n_ask, 1e-9, proj_opt)?;
                        Ok((dc_modes, p.values, p.vectors, p.restarts, p.dim, p.converged, None))
                    } else if !interior_blocks.is_empty() {
                        let mut cond =
                            CondensedShiftedSolver::new(kc, Some(mc), interior_blocks.to_vec(), Definiteness::General)
                                .map_err(|e| format!("static condensation failed: {e}"))?;
                        let p = eigs_complex_projected_with_solver(
                            kc,
                            mc,
                            c(sigma, 0.0),
                            n_ask,
                            1e-9,
                            500,
                            proj_opt,
                            &mut cond,
                        )?;
                        let note = (cond.n_eliminated() > 0 && cond.stats().factor_nnz > 0).then(|| {
                            format!(
                                "static condensation: eliminated {} cell-interior dofs ({} -> {}), condensed factor_nnz={}",
                                cond.n_eliminated(),
                                kc.nrows(),
                                cond.n_interface(),
                                cond.stats().factor_nnz
                            )
                        });
                        Ok((dc_modes, p.values, p.vectors, p.restarts, p.dim, p.converged, note))
                    } else {
                        let p = eigs_complex_projected(kc, mc, c(sigma, 0.0), n_ask, 1e-9, 500, proj_opt)?;
                        Ok((dc_modes, p.values, p.vectors, p.restarts, p.dim, p.converged, None))
                    }
                }),
            ) {
                Ok(r) => r?,
                Err(payload) => match payload.downcast::<HpProjUnwind>() {
                    Ok(u) => return Err(u.0),
                    Err(payload) => resume_unwind(payload),
                },
            };
            let dc_vecs: Vec<Vec<C>> = dc_modes.into_iter().map(|(q, _, _)| q).collect();
            let rg_res = rigal_gaches_complex(kc, mc, &values, &vectors);
            let mut grad_leaks = Vec::with_capacity(vectors.len());
            let mut freqs = Vec::new();
            for (i, &l) in values.iter().enumerate() {
                let leak = if s_solver.is_some() {
                    let x = &vectors[i];
                    let xn = x.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
                    let gy = proj_grad_vec(x);
                    gy.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt() / xn
                } else {
                    0.0
                };
                grad_leaks.push(leak);
                if rg_res[i] > 1e-6 || leak > 1e-3 {
                    continue;
                }
                let mut f = if *hermitian && l.im.abs() <= 1e-10 * l.re.abs().max(1.0) {
                    c(l.re.max(0.0).sqrt() * (C0 / (2.0 * PI)), 0.0)
                } else {
                    let mut fc = l.sqrt() * (C0 / (2.0 * PI));
                    if fc.re < 0.0 {
                        fc = -fc;
                    }
                    fc
                };
                if f.re < 0.0 {
                    f = -f;
                }
                if exclude_static && f.re <= 1e-6 * f0 {
                    continue;
                }
                freqs.push((f, i));
            }
            let solver_kind = if use_mixed_fp32 {
                "mixed_fp32_complex"
            } else if *hermitian {
                "shift_invert_hermitian"
            } else {
                "projected_shift_invert_complex"
            };
            Ok((
                HpEigenOutput {
                    freqs,
                    vectors,
                    residuals: rg_res,
                    grad_leaks,
                    solver_kind,
                    restarts,
                    dim,
                    converged,
                    condense_log,
                },
                dc_vecs,
            ))
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_hp_modes(
    op: &HpOperator,
    dc_seed_cols: &[Vec<C>],
    interior_blocks: &[Vec<usize>],
    pec_components: usize,
    has_periodic: bool,
    f0: f64,
    sigma: f64,
    n_modes: usize,
    f_min: Option<f64>,
    exclude_static: bool,
    use_mixed_fp32: bool,
    nred: usize,
    par_solve_min_n: usize,
) -> Result<HpEigenOutput, String> {
    let max_ask = nred.saturating_sub(1).max(1);
    let n_dc_pec = pec_components.saturating_sub(1);
    let n_extra_fmin = if f_min.is_some() { n_dc_pec } else { 0 };
    let n_extra_static = if exclude_static && (has_periodic || pec_components > 1) { 3.max(n_dc_pec) } else { 0 };
    let n_ask = (n_modes + n_extra_fmin + n_extra_static).min(max_ask).max(n_modes.min(max_ask));

    let (mut solved, dc_vecs) = solve_hp_eigen_pass(
        op,
        dc_seed_cols,
        interior_blocks,
        f0,
        sigma,
        n_ask,
        exclude_static,
        use_mixed_fp32,
        par_solve_min_n,
    )?;

    if let Some(f_cut) = f_min {
        solved.freqs.retain(|&(f, _)| f.re > f_cut);
        if solved.freqs.len() < n_modes && n_ask < max_ask {
            let deficit = n_modes - solved.freqs.len();
            let n_ask_retry = (n_ask + deficit + n_dc_pec.max(2)).min(max_ask);
            if n_ask_retry > n_ask {
                let (mut retry, _) = solve_hp_eigen_pass(
                    op,
                    dc_seed_cols,
                    interior_blocks,
                    f0,
                    sigma,
                    n_ask_retry,
                    exclude_static,
                    use_mixed_fp32,
                    par_solve_min_n,
                )?;
                retry.freqs.retain(|&(f, _)| f.re > f_cut);
                retry.restarts += solved.restarts;
                if retry.condense_log.is_none() {
                    retry.condense_log = solved.condense_log.take();
                }
                solved = retry;
            }
        }
        if solved.freqs.len() > n_modes {
            solved.freqs.sort_by(|a, b| (a.0.re - f0).abs().total_cmp(&(b.0.re - f0).abs()));
            solved.freqs.truncate(n_modes);
        }
    } else if !exclude_static && !dc_vecs.is_empty() {
        for dv in dc_vecs {
            let idx = solved.vectors.len();
            solved.vectors.push(dv);
            solved.residuals.push(0.0);
            solved.grad_leaks.push(0.0);
            solved.freqs.push((c(0.0, 0.0), idx));
        }
        if solved.freqs.len() > n_modes {
            let lam_dist = |f: C| -> f64 {
                let k = (2.0 * PI / C0) * f;
                ((k * k) - c(sigma, 0.0)).norm()
            };
            solved.freqs.sort_by(|a, b| lam_dist(a.0).total_cmp(&lam_dist(b.0)));
            solved.freqs.truncate(n_modes);
        }
    } else if solved.freqs.len() > n_modes {
        let f0_sq = f0 * f0;
        solved.freqs.sort_by(|a, b| (a.0.re * a.0.re - f0_sq).abs().total_cmp(&(b.0.re * b.0.re - f0_sq).abs()));
        solved.freqs.truncate(n_modes);
    }

    solved.freqs.sort_by(|a, b| a.0.re.total_cmp(&b.0.re));
    Ok(solved)
}

/// Solves a 3D electromagnetic `Cavity` eigenfrequency problem at polynomial order `3..=8`
/// using `femcore::hp` oriented hierarchical `H(curl)` elements with matching exact-sequence `H¹`
/// gradient projection, attaching full modal coefficients in [`HpModalData`] and P2-sampled
/// plot/cell fields on [`SolveResult::solutions`].
pub fn solve_cavity_hp(_mesh: &Mesh, mixed: &MixedDiscretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let mut tl = t0;
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    let order = problem.order as u8;
    let Study::Cavity { n_modes, f_search } = problem.study else {
        unreachable!("checked by check_ems_hp_problem");
    };

    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let (lo, hi) = mixed.bbox();
    let size = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max).max(1e-300);
    let f0 = if f_search > 0.0 { f_search } else { C0 / (2.0 * size) };
    let sigma = (2.0 * PI * f0 / C0).powi(2);

    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, f0, true, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();
    let sigma_phys = domain_sigma_prop(&mixed.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();
    let has_loss = problem.has_loss()
        || mats.has_lossy_permittivity()
        || mats.eps_phys_im.any(|m| m.iter().flatten().any(|&v| v.abs() > 1e-15));

    let (matches, vkey) = build_hp_periodic_matches_and_vkey(mixed, problem)?;
    let use_real_periodic = problem.periodic.iter().all(|p| p.phase.sin().abs() < 1e-12);
    let has_complex_mat = has_pml
        || has_loss
        || mats.is_non_symmetric
        || mats.eps_0.any(|m| m.iter().flatten().any(|z| z.im.abs() > 1e-15))
        || mats.mu_inv_0.any(|m| m.iter().flatten().any(|z| z.im.abs() > 1e-15));
    let is_real_solve = !has_complex_mat && use_real_periodic;
    let is_hermitian_bloch = !has_complex_mat && !use_real_periodic;

    let ord_spec = build_hp_order_spec(mixed, problem, order)?;
    let h1_dm = HpDofMap::with_vkey(mixed, HpSpace::H1, ord_spec.clone(), vkey.clone());
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, ord_spec, vkey.clone());
    let n = hc_dm.n_dofs;

    let bc = build_hp_cavity_constraints(mixed, &hc_dm, &h1_dm, &matches, problem, use_real_periodic)?;
    let nred = bc.hc_red.n_reduced();
    if n_modes < 1 || n_modes + 1 >= nred {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }
    lap(&mut tl, "emw3d(hp): dofmaps, constraints, gradient");

    let nc = mixed.n_cells();
    let op = if is_real_solve {
        let mut inv_mu_scalar = Vec::with_capacity(nc);
        let mut eps_scalar = Vec::with_capacity(nc);
        let mut all_iso = true;
        for ci in 0..nc {
            let mui = mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
            let er = mats.eps_phys_re.get_cell(&mixed.cell_labels, ci);
            let mui_r = [
                [mui[0][0].re, mui[0][1].re, mui[0][2].re],
                [mui[1][0].re, mui[1][1].re, mui[1][2].re],
                [mui[2][0].re, mui[2][1].re, mui[2][2].re],
            ];
            match (is_scalar_real_m3(&mui_r), is_scalar_real_m3(er)) {
                (Some(ms), Some(es)) if all_iso => {
                    inv_mu_scalar.push(ms);
                    eps_scalar.push(es);
                }
                _ => {
                    all_iso = false;
                }
            }
        }
        let (k_full, m_full) = if all_iso {
            assemble_hcurl_3d(mixed, &hc_dm, &inv_mu_scalar, &eps_scalar)
        } else {
            let inv_mu_t: Vec<[[f64; 3]; 3]> = (0..nc)
                .map(|ci| {
                    let mui = mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                    [
                        [mui[0][0].re, mui[0][1].re, mui[0][2].re],
                        [mui[1][0].re, mui[1][1].re, mui[1][2].re],
                        [mui[2][0].re, mui[2][1].re, mui[2][2].re],
                    ]
                })
                .collect();
            let eps_t: Vec<[[f64; 3]; 3]> =
                (0..nc).map(|ci| *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci)).collect();
            assemble_hcurl_3d_real_aniso(mixed, &hc_dm, &inv_mu_t, &eps_t)
        };
        lap(&mut tl, "emw3d(hp): real assembly");
        let kr = congruence_real(&bc.hc_red, &k_full)?;
        let mr = congruence_real(&bc.hc_red, &m_full)?;
        drop((k_full, m_full));
        let gr = extract_reduced_grad_real(&bc.g_full, &bc.hc_red, &bc.h1_red);
        let gt = gr.transpose();
        let s_solver = if gr.ncols() > 0 {
            let s_mat = spmm(&gt, &spmm(&mr, &gr));
            let solver = DirectSolver::new(&s_mat, true)?;
            lap(&mut tl, "emw3d(hp): projection factorisation");
            Some(solver)
        } else {
            None
        };
        HpOperator::Real { kr, mr, gr, gt, s_solver }
    } else {
        let omega_eps0 = (2.0 * PI * f0.max(1.0) * EPS0).max(1e-300);
        let eps0_cells: Vec<C3> = (0..nc)
            .map(|ci| {
                let mut e0 = *mats.eps_0.get_cell(&mixed.cell_labels, ci);
                if has_conductive_loss && !pml_cells[ci] {
                    let sig = sigma_phys.get_cell(&mixed.cell_labels, ci);
                    for a in 0..3 {
                        for b in 0..3 {
                            e0[a][b] -= c(0.0, sig[a][b] / omega_eps0);
                        }
                    }
                }
                e0
            })
            .collect();
        let mu_inv0_cells: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
        let (k_full, m_full) = if has_pml {
            assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
                let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
                (m_t, e_t)
            })
        } else {
            assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 0, |ci, _x| (mu_inv0_cells[ci], eps0_cells[ci]))
        };
        lap(&mut tl, "emw3d(hp): complex assembly");
        let kc = congruence_fast(&bc.hc_red, &k_full);
        let mc = congruence_fast(&bc.hc_red, &m_full);
        drop((k_full, m_full));
        let g_red = extract_reduced_grad_complex(&bc.g_full, &bc.hc_red, &bc.h1_red);
        let g_h = ccsr_adjoint(&g_red);
        let s_solver = if g_red.ncols() > 0 {
            let s_c = ccsr_mul(&g_h, &ccsr_mul(&mc, &g_red));
            let solver = DirectSolver::new(&s_c, is_hermitian_bloch)?;
            lap(&mut tl, "emw3d(hp): projection factorisation");
            Some(solver)
        } else {
            None
        };
        HpOperator::Complex { kc, mc, g_red, g_h, s_solver, hermitian: is_hermitian_bloch }
    };

    let par_solve_min_n =
        std::env::var("NYX_PAR_SOLVE_MIN_N").ok().and_then(|v| v.trim().parse::<usize>().ok()).unwrap_or(5000);
    let use_mixed_fp32 = problem.cavity_solver == "mixed_fp32";
    let max_cell_order = hc_dm.spec.cell_orders.iter().copied().max().unwrap_or(order);
    let interior_blocks = if max_cell_order >= 5 && !use_mixed_fp32 && std::env::var_os("NYX_NO_CONDENSE").is_none() {
        collect_cell_interior_blocks_from_reduction(&hc_dm, 1, &bc.hc_red)
    } else {
        Vec::new()
    };
    let solved = solve_hp_modes(
        &op,
        &bc.dc_seed_cols,
        &interior_blocks,
        bc.pec_components,
        !problem.periodic.is_empty(),
        f0,
        sigma,
        n_modes,
        problem.f_min,
        problem.cavity_exclude_static,
        use_mixed_fp32,
        nred,
        par_solve_min_n,
    )?;
    lap(&mut tl, "emw3d(hp): eigensolve");
    drop(op);

    let (axes, left_handed) = axes_of_3d_periodic_mixed(&problem.periodic, mixed);
    let sampler = P2HCurlSampler::new(mixed, &hc_dm);
    let metrics_eval = ModeMetricsHpEvaluator::new(mixed, &hc_dm, &pml_cells);
    let has_sheets = !problem.pec.is_empty();
    let p2_space = sampler.space;
    let stride = sampler.stride;

    let mut solutions = Vec::with_capacity(solved.freqs.len());
    let mut hp_solutions = Vec::with_capacity(solved.freqs.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let mut static_dc_modes: Vec<(usize, f64)> = Vec::new();
    let mut max_grad_leak = 0.0_f64;

    let xs: Vec<Vec<C>> = solved.freqs.iter().map(|&(_, i)| bc.hc_red.expand(&solved.vectors[i])).collect();
    let sampled_all = sampler.sample_all_modes(mixed, &hc_dm, &xs);
    let metrics_all = metrics_eval.eval_all_modes(mixed, &hc_dm, &xs, &pml_cells, &mats.eps_phys_re, &mats.mur_phys);

    for (j, ((&(f, i), x), ((e, curl_e), m_metrics))) in
        solved.freqs.iter().zip(xs).zip(sampled_all.into_iter().zip(metrics_all)).enumerate()
    {
        max_grad_leak = max_grad_leak.max(solved.grad_leaks.get(i).copied().unwrap_or(0.0));

        let big = e.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
            if z.norm() > m.norm() {
                z
            } else {
                m
            }
        });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let mag: Vec<f64> =
            e.iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        let s = 1.0 / mag.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max).max(1e-300);
        let e_scale = rot * s;

        let avg = |vals: Vec<f64>| {
            let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
            node_average_mixed(mixed, &scaled, 1, p2_space)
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

        if has_loss {
            let f_loss_hz = if f.re > 0.0 { f.re } else { f0 };
            let eps_im_sigma = if has_conductive_loss {
                Some(combine_eps_im_with_sigma(&mixed.cell_labels, &mats.eps_phys_im, &sigma_phys, f_loss_hz))
            } else {
                None
            };
            let eps_im_ref = eps_im_sigma.as_ref().unwrap_or(&mats.eps_phys_im);
            let s_e = 2.0 / (EPS0 * m_metrics.u_e_phys.max(1e-300)).sqrt();
            let omega_q = (2.0 * PI * f.re.max(0.0)).max(1e-300);
            let mut q_cell = vec![f64::NAN; nc * stride];
            for ci in 0..nc {
                let cell_nloc = lagrange_nloc(mixed.cell_type(ci), p2_space);
                let is_pml = pml_cells[ci];
                let e_im = eps_im_ref.get_cell(&mixed.cell_labels, ci);
                for a in 0..cell_nloc {
                    let idx = ci * stride + a;
                    if is_pml {
                        q_cell[idx] = 0.0;
                    } else if e[idx][0].is_finite() {
                        let ep = [e[idx][0] * (rot * s_e), e[idx][1] * (rot * s_e), e[idx][2] * (rot * s_e)];
                        let mut quad_im = 0.0_f64;
                        for r in 0..3 {
                            for cc in 0..3 {
                                quad_im += e_im[r][cc] * (ep[r].conj() * ep[cc]).re;
                            }
                        }
                        q_cell[idx] = (0.5 * omega_q * EPS0 * quad_im).max(0.0);
                    }
                }
            }
            fields.push(Field::scalar("Q_opt", "W/m^3", node_average_mixed(mixed, &q_cell, 1, p2_space)));
        }
        for fld in &mut fields {
            fld.sample_order = Some(2);
        }

        let omega_raw = 2.0 * PI * f.re;
        let cell_fields = if problem.compute_cell_fields {
            let mut cells = CellFields::new_mixed(mixed, 2);
            for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
                let z: Vec<C> =
                    e.iter().map(|v| if v[k].is_finite() { v[k] * e_scale } else { c(f64::NAN, f64::NAN) }).collect();
                cells.push_complex(*name, "a.u.", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
            }
            let h_prefactor =
                if omega_raw * MU0 >= 1e-100 { c(0.0, 1.0 / (omega_raw * MU0)) * e_scale } else { c(0.0, 0.0) };
            let mut h_field = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
            for ci in 0..nc {
                let cell_nloc = lagrange_nloc(mixed.cell_type(ci), p2_space);
                let mui = mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                for a in 0..cell_nloc {
                    let idx = ci * stride + a;
                    let ce = curl_e[idx];
                    let mce = crate::mixed_ops::c3_mul_vec(mui, ce);
                    h_field[idx] = [mce[0] * h_prefactor, mce[1] * h_prefactor, mce[2] * h_prefactor];
                }
            }
            for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
                let z: Vec<C> = h_field.iter().map(|v| v[k]).collect();
                cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
            }
            if has_sheets {
                let mut k_field = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
                for ci in 0..nc {
                    let cell_nloc = lagrange_nloc(mixed.cell_type(ci), p2_space);
                    let Some(n_hat) = bc.pec_sheet_normals[ci] else {
                        for a in 0..cell_nloc {
                            k_field[ci * stride + a] = [c(0.0, 0.0); 3];
                        }
                        continue;
                    };
                    for a in 0..cell_nloc {
                        let idx = ci * stride + a;
                        let hm = h_field[idx];
                        k_field[idx] = [
                            n_hat[1] * hm[2] - n_hat[2] * hm[1],
                            n_hat[2] * hm[0] - n_hat[0] * hm[2],
                            n_hat[0] * hm[1] - n_hat[1] * hm[0],
                        ];
                    }
                }
                for (k, name) in ["Kx", "Ky", "Kz"].iter().enumerate() {
                    let z: Vec<C> = k_field.iter().map(|v| v[k]).collect();
                    cells.push_complex(
                        *name,
                        "A/m",
                        z.iter().map(|v| v.re).collect(),
                        z.iter().map(|v| v.im).collect(),
                    );
                }
            }
            cell_fields_of_with_order(&cells, Some(2))
        } else {
            Vec::new()
        };

        let x_scaled: Vec<C> = x.iter().map(|&z| z * e_scale).collect();
        let has_im = !is_real_solve || x_scaled.iter().any(|z| z.im.abs() > 1e-15);
        hp_solutions.push(HpModalSolution {
            names: vec!["E".into()],
            unit: "a.u.".into(),
            re: x_scaled.iter().map(|z| z.re).collect(),
            im: if has_im { x_scaled.iter().map(|z| z.im).collect() } else { Vec::new() },
        });

        if f.im.abs() > 1e-12 * f.re.abs().max(1.0) {
            let q = f.re / (2.0 * f.im.abs());
            solutions.push(Solution {
                label: format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, f.re, f.im, q),
                fields,
                cell_fields,
                value: Some(f.re),
                eigenvalue: Some([f.re, f.im]),
            });
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Text(format!("{:.8e} {:+.4e}i", f.re, f.im)),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q{}", j + 1),
                Scalar::Num(q),
            );
        } else {
            solutions.push(Solution {
                label: format!("mode {}: {:.6} GHz", j + 1, f.re / 1e9),
                fields,
                cell_fields,
                value: Some(f.re),
                eigenvalue: Some([f.re, f.im]),
            });
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Num(f.re),
            );
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f re",
            "Hz",
            format!("f re {} (Hz)", j + 1),
            Scalar::Num(f.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f im",
            "Hz",
            format!("f im {} (Hz)", j + 1),
            Scalar::Num(f.im),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "layer fraction",
            "",
            format!("layer fraction {}", j + 1),
            Scalar::Num(m_metrics.layer_fraction),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ex share",
            "",
            format!("Ex share {}", j + 1),
            Scalar::Num(m_metrics.comp_shares[0]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ey share",
            "",
            format!("Ey share {}", j + 1),
            Scalar::Num(m_metrics.comp_shares[1]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ez share",
            "",
            format!("Ez share {}", j + 1),
            Scalar::Num(m_metrics.comp_shares[2]),
        );
        for &(label, share) in &m_metrics.domain_shares {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "share in domain",
                "",
                format!("share in domain {label} {}", j + 1),
                Scalar::Num(share),
            );
        }
        if f.re <= 1e-3 * f0
            && m_metrics.u_e_phys > 1e-300
            && m_metrics.u_k_phys <= 1e-6 * sigma.max(1e-30) * m_metrics.u_e_phys
        {
            static_dc_modes.push((j + 1, f.re));
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "static_dc_mode",
                "",
                format!("static_dc_mode {}", j + 1),
                Scalar::Num(1.0),
            );
        }
    }

    if solutions.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }

    let mut log = vec![format!(
        "hierarchical H(curl) order {order}, {n} dofs ({nred} after constraints), shift {:.4e} Hz, Krylov dimension {}{}",
        f0,
        solved.dim,
        if solved.converged { "" } else { " (not every pair converged; those are omitted)" }
    )];
    log.extend(solved.condense_log);
    if !problem.periodic.is_empty() {
        log.push(format!("{} Floquet-periodic pair(s)", problem.periodic.len()));
    }
    if f_search <= 0.0 {
        log.push("no search frequency given: modes nearest the fundamental of a box of this size".into());
    }
    scalars.push(
        FieldFrame {
            lateral: axes[0],
            normal: axes[1],
            propagation: axes[2],
            left_handed,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    );
    let mode_residuals: Vec<f64> =
        solved.freqs.iter().map(|&(_, idx)| solved.residuals.get(idx).copied().unwrap_or(0.0)).collect();
    let mut diag = crate::diag::EmsDiag::new(solved.solver_kind);
    diag.record_mode_residuals(solved.solver_kind, mode_residuals, solved.converged, Some(solved.restarts));
    diag.max_algebraic_residual = diag.max_algebraic_residual.max(max_grad_leak);
    if !static_dc_modes.is_empty() {
        scalars.push(("static_dc_modes".into(), Scalar::Num(static_dc_modes.len() as f64)));
        let detail: Vec<String> =
            static_dc_modes.iter().map(|&(idx1, fre)| format!("mode {idx1} ({fre:.3e} Hz)")).collect();
        let msg = if bc.pec_components >= 2 {
            format!(
                "{} near-zero static DC cohomology mode(s) retained across {} disconnected PEC conductor components [{}]; set study parameter f_min > 0 to filter static DC modes",
                static_dc_modes.len(),
                bc.pec_components,
                detail.join(", ")
            )
        } else {
            format!(
                "{} near-zero static DC cohomology mode(s) retained [{}]; set study parameter f_min > 0 to filter static DC modes",
                static_dc_modes.len(),
                detail.join(", ")
            )
        };
        log.push(msg.clone());
        diag.warnings.push(DiagnosticWarning {
            code: "static_dc_cohomology_mode".into(),
            severity: DiagnosticSeverity::Warning,
            message: msg,
        });
    }
    if has_sheets {
        scalars.push(build_tls_meta_mixed(mixed, problem).scalar());
    }
    log.push(format!(
        "polarization axes: lateral {}, normal {}, propagation {}",
        ["x", "y", "z"][axes[0]],
        ["x", "y", "z"][axes[1]],
        ["x", "y", "z"][axes[2]]
    ));
    let _ = bc.periodic_h1_rels;
    let (diagnostics, error_budget) = diag.finish();
    let hp_modes = HpModalData {
        space: HpFieldSpace::HCurl,
        order,
        n_comp: 1,
        cell_orders: problem.cell_orders.clone(),
        vkey: if problem.periodic.is_empty() { Vec::new() } else { vkey },
        solutions: hp_solutions,
    };
    lap(&mut tl, "emw3d(hp): postprocess");

    Ok(SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_modes), ..Default::default() }),
    })
}

pub(crate) struct CavityHpAssembly {
    pub hc_dm: HpDofMap,
    pub bc: HpCavityConstraints,
    pub op: HpOperator,
    pub kc: CCsr,
    pub mc: CCsr,
    pub interior_blocks: Vec<Vec<usize>>,
    pub f0: f64,
    pub sigma: f64,
    pub n_modes: usize,
    pub nred: usize,
    pub is_hermitian: bool,
    pub is_symmetric: bool,
    pub is_non_symmetric: bool,
}

pub(crate) fn assemble_cavity_hp_for_sens(
    mixed: &MixedDiscretisation,
    problem: &Problem,
    eps_overrides: &[(usize, C)],
) -> Result<CavityHpAssembly, String> {
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    if problem.dispersive_qnm.is_some() {
        return Err("unsupported: dispersive QNM sensitivity is not yet supported at order >= 3".into());
    }
    let order = problem.order as u8;
    let Study::Cavity { n_modes, f_search } = problem.study else {
        return Err("unsupported: assemble_cavity_hp_for_sens requires Study::Cavity".into());
    };

    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let (lo, hi) = mixed.bbox();
    let size = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max).max(1e-300);
    let f0 = if f_search > 0.0 { f_search } else { C0 / (2.0 * size) };
    let sigma = (2.0 * PI * f0 / C0).powi(2);

    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, f0, true, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();
    let sigma_phys = domain_sigma_prop(&mixed.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();
    let has_override_im = eps_overrides.iter().any(|(_, z)| z.im.abs() > 1e-15);
    let has_loss = problem.has_loss()
        || has_override_im
        || mats.has_lossy_permittivity()
        || mats.eps_phys_im.any(|m| m.iter().flatten().any(|&v| v.abs() > 1e-15));

    let (matches, vkey) = build_hp_periodic_matches_and_vkey(mixed, problem)?;
    let use_real_periodic = problem.periodic.iter().all(|p| p.phase.sin().abs() < 1e-12);
    let has_complex_mat = has_pml
        || has_loss
        || mats.is_non_symmetric
        || mats.eps_0.any(|m| m.iter().flatten().any(|z| z.im.abs() > 1e-15))
        || mats.mu_inv_0.any(|m| m.iter().flatten().any(|z| z.im.abs() > 1e-15));
    let is_real_solve = !has_complex_mat && use_real_periodic;
    let is_hermitian_bloch = !has_complex_mat && !use_real_periodic;

    let ord_spec = build_hp_order_spec(mixed, problem, order)?;
    let h1_dm = HpDofMap::with_vkey(mixed, HpSpace::H1, ord_spec.clone(), vkey.clone());
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, ord_spec, vkey);

    let bc = build_hp_cavity_constraints(mixed, &hc_dm, &h1_dm, &matches, problem, use_real_periodic)?;
    let nred = bc.hc_red.n_reduced();
    if n_modes < 1 || n_modes + 1 >= nred {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }

    let nc = mixed.n_cells();
    let (op, kc, mc) = if is_real_solve {
        let mut inv_mu_scalar = Vec::with_capacity(nc);
        let mut eps_scalar = Vec::with_capacity(nc);
        let mut eps_override_map: HashMap<usize, f64> = HashMap::new();
        for &(ci, z) in eps_overrides {
            eps_override_map.insert(ci, z.re);
        }
        let mut all_iso = true;
        for ci in 0..nc {
            let mui = mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
            let er_mat = match eps_override_map.get(&ci) {
                Some(&v) => [[v, 0.0, 0.0], [0.0, v, 0.0], [0.0, 0.0, v]],
                None => *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci),
            };
            let mui_r = [
                [mui[0][0].re, mui[0][1].re, mui[0][2].re],
                [mui[1][0].re, mui[1][1].re, mui[1][2].re],
                [mui[2][0].re, mui[2][1].re, mui[2][2].re],
            ];
            match (is_scalar_real_m3(&mui_r), is_scalar_real_m3(&er_mat)) {
                (Some(ms), Some(es)) if all_iso => {
                    inv_mu_scalar.push(ms);
                    eps_scalar.push(es);
                }
                _ => {
                    all_iso = false;
                }
            }
        }
        let (k_full, m_full) = if all_iso {
            assemble_hcurl_3d(mixed, &hc_dm, &inv_mu_scalar, &eps_scalar)
        } else {
            let inv_mu_t: Vec<[[f64; 3]; 3]> = (0..nc)
                .map(|ci| {
                    let mui = mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                    [
                        [mui[0][0].re, mui[0][1].re, mui[0][2].re],
                        [mui[1][0].re, mui[1][1].re, mui[1][2].re],
                        [mui[2][0].re, mui[2][1].re, mui[2][2].re],
                    ]
                })
                .collect();
            let eps_t: Vec<[[f64; 3]; 3]> = (0..nc)
                .map(|ci| match eps_override_map.get(&ci) {
                    Some(&v) => [[v, 0.0, 0.0], [0.0, v, 0.0], [0.0, 0.0, v]],
                    None => *mats.eps_phys_re.get_cell(&mixed.cell_labels, ci),
                })
                .collect();
            assemble_hcurl_3d_real_aniso(mixed, &hc_dm, &inv_mu_t, &eps_t)
        };
        let kr = congruence_real(&bc.hc_red, &k_full)?;
        let mr = congruence_real(&bc.hc_red, &m_full)?;
        drop((k_full, m_full));
        let gr = extract_reduced_grad_real(&bc.g_full, &bc.hc_red, &bc.h1_red);
        let gt = gr.transpose();
        let s_solver = if gr.ncols() > 0 {
            let s_mat = spmm(&gt, &spmm(&mr, &gr));
            Some(DirectSolver::new(&s_mat, true)?)
        } else {
            None
        };
        let kc = kr.to_complex();
        let mc = mr.to_complex();
        (HpOperator::Real { kr, mr, gr, gt, s_solver }, kc, mc)
    } else {
        let omega_eps0 = (2.0 * PI * f0.max(1.0) * EPS0).max(1e-300);
        let mut eps0_cells: Vec<C3> = (0..nc)
            .map(|ci| {
                let mut e0 = *mats.eps_0.get_cell(&mixed.cell_labels, ci);
                if has_conductive_loss && !pml_cells[ci] {
                    let sig = sigma_phys.get_cell(&mixed.cell_labels, ci);
                    for a in 0..3 {
                        for b in 0..3 {
                            e0[a][b] -= c(0.0, sig[a][b] / omega_eps0);
                        }
                    }
                }
                e0
            })
            .collect();
        for &(ci, z) in eps_overrides {
            eps0_cells[ci] =
                [[z, c(0.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), z, c(0.0, 0.0)], [c(0.0, 0.0), c(0.0, 0.0), z]];
        }
        let mu_inv0_cells: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
        let (k_full, m_full) = if has_pml {
            assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
                let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
                (m_t, e_t)
            })
        } else {
            assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 0, |ci, _x| (mu_inv0_cells[ci], eps0_cells[ci]))
        };
        let kc = congruence_fast(&bc.hc_red, &k_full);
        let mc = congruence_fast(&bc.hc_red, &m_full);
        drop((k_full, m_full));
        let g_red = extract_reduced_grad_complex(&bc.g_full, &bc.hc_red, &bc.h1_red);
        let g_h = ccsr_adjoint(&g_red);
        let s_solver = if g_red.ncols() > 0 {
            let s_c = ccsr_mul(&g_h, &ccsr_mul(&mc, &g_red));
            Some(DirectSolver::new(&s_c, is_hermitian_bloch)?)
        } else {
            None
        };
        let kc_copy = kc.clone();
        let mc_copy = mc.clone();
        (HpOperator::Complex { kc, mc, g_red, g_h, s_solver, hermitian: is_hermitian_bloch }, kc_copy, mc_copy)
    };

    let use_mixed_fp32 = problem.cavity_solver == "mixed_fp32";
    let max_cell_order = hc_dm.spec.cell_orders.iter().copied().max().unwrap_or(order);
    let interior_blocks = if max_cell_order >= 5 && !use_mixed_fp32 && std::env::var_os("NYX_NO_CONDENSE").is_none() {
        collect_cell_interior_blocks_from_reduction(&hc_dm, 1, &bc.hc_red)
    } else {
        Vec::new()
    };
    let is_hermitian = is_real_solve || is_hermitian_bloch;
    let is_symmetric = is_real_solve || (!mats.is_non_symmetric && use_real_periodic);

    Ok(CavityHpAssembly {
        hc_dm,
        bc,
        op,
        kc,
        mc,
        interior_blocks,
        f0,
        sigma,
        n_modes,
        nred,
        is_hermitian,
        is_symmetric,
        is_non_symmetric: mats.is_non_symmetric,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Ems;
    use femcore::mesh::cells::CellMesh;
    use femcore::mesh::mixed::MixedHighOrderGeom;
    use femcore::progress::Progress;
    use femcore::props::{Materials, Periodic, Pml, PmlCoord};
    use nyx_physics::{BcSpec, Physics, PreparedMesh};
    use serde_json::json;

    fn hex_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> Mesh {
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
                    cm.push_cell(
                        CellType::Hex,
                        &[
                            idx(i, j, k),
                            idx(i + 1, j, k),
                            idx(i + 1, j + 1, k),
                            idx(i, j + 1, k),
                            idx(i, j, k + 1),
                            idx(i + 1, j, k + 1),
                            idx(i + 1, j + 1, k + 1),
                            idx(i, j + 1, k + 1),
                        ],
                        1,
                    );
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
                cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
            }
        }
        for k in 0..nz {
            for i in 0..nx {
                cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
                cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
                cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
            }
        }
        Mesh::D3(cm)
    }

    fn verify_hp_modal_p2_parity(res: &SolveResult, mixed: &MixedDiscretisation) {
        let hp = HpModalData::of(res).expect("hp_modes payload attached");
        assert_eq!(hp.space, HpFieldSpace::HCurl);
        assert_eq!(hp.n_comp, 1);
        assert_eq!(hp.order, res.order);
        let dm = hp.reconstruct_dof_map(mixed);
        assert_eq!(hp.solutions.len(), res.solutions.len());
        let sampler = P2HCurlSampler::new(mixed, &dm);
        for (j, (sol, hps)) in res.solutions.iter().zip(&hp.solutions).enumerate() {
            assert_eq!(hps.names, vec!["E"]);
            assert_eq!(hps.unit, "a.u.");
            assert_eq!(hps.re.len(), dm.n_dofs);
            let x: Vec<C> = if hps.im.is_empty() {
                hps.re.iter().map(|&r| c(r, 0.0)).collect()
            } else {
                assert_eq!(hps.im.len(), dm.n_dofs);
                hps.re.iter().zip(&hps.im).map(|(&r, &im)| c(r, im)).collect()
            };
            let (e_eval, _) = sampler.sample_cell_nodes(mixed, &dm, &x);
            let stride = sampler.stride;
            for (comp, cname) in ["Ex", "Ey", "Ez"].iter().enumerate() {
                let cf = sol.cell_fields.iter().find(|f| f.name == *cname).unwrap();
                let mut max_err = 0.0_f64;
                for ci in 0..mixed.n_cells() {
                    let nloc = lagrange_nloc(mixed.cell_type(ci), sampler.space);
                    for a in 0..nloc {
                        let idx = ci * stride + a;
                        let ev = e_eval[idx][comp];
                        let err_re = (ev.re - cf.re[idx]).abs();
                        let err_im = (ev.im - cf.im.get(idx).copied().unwrap_or(0.0)).abs();
                        max_err = max_err.max(err_re.max(err_im));
                    }
                }
                assert!(max_err < 1e-12, "mode {j} {cname}: HpModalData vs P2 cell_fields mismatch {max_err:.3e}");
            }
        }
    }

    fn verify_grad_nullspace_orthogonality(mixed: &MixedDiscretisation, problem: &Problem) {
        let order = problem.order as u8;
        let mats = MixedCellMaterials::from_problem(mixed, problem).unwrap();
        let mut matches = Vec::new();
        for p in &problem.periodic {
            matches.push(match_vertices_mixed(mixed, p).unwrap());
        }
        let vkey = if matches.is_empty() {
            (0..mixed.n_points() as u32).collect()
        } else {
            let refs: Vec<&HashMap<u32, u32>> = matches.iter().map(|m| &m.map).collect();
            hp_periodic_vkey(mixed.n_points(), &refs)
        };
        let use_real_per = problem.periodic.iter().all(|p| p.phase.sin().abs() < 1e-12);
        let spec = HpOrderSpec::uniform(mixed, order);
        let h1_dm = HpDofMap::with_vkey(mixed, HpSpace::H1, spec.clone(), vkey.clone());
        let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, spec, vkey);
        let bc = build_hp_cavity_constraints(mixed, &hc_dm, &h1_dm, &matches, problem, use_real_per).unwrap();
        let f0 = if let Study::Cavity { f_search, .. } = problem.study {
            if f_search > 0.0 {
                f_search
            } else {
                1e9
            }
        } else {
            1e9
        };
        let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, f0, true, false);
        let pml_cells = pml_table.pml_cells_mask();
        let nc = mixed.n_cells();
        let eps0: Vec<C3> = (0..nc).map(|ci| *mats.eps_0.get_cell(&mixed.cell_labels, ci)).collect();
        let mu0: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
        let (k_full, _) = assemble_hcurl_3d_complex(mixed, &hc_dm, &pml_cells, 4, |ci, x| {
            let (et, mt) = pml_table.eval_3d(ci, eps0[ci], mu0[ci], x);
            (mt, et)
        });
        let kc = congruence_fast(&bc.hc_red, &k_full);
        let g_red = extract_reduced_grad_complex(&bc.g_full, &bc.hc_red, &bc.h1_red);
        if g_red.ncols() == 0 {
            return;
        }
        let kg = ccsr_mul(&kc, &g_red);
        let kg_rel = kg.frobenius() / (kc.frobenius() * g_red.frobenius()).max(1e-30);
        assert!(kg_rel < 1e-11, "order {order}: ||K_red G_red|| / (||K_red|| ||G_red||) = {kg_rel:.3e}");
        let gh = ccsr_adjoint(&g_red);
        let ghk = ccsr_mul(&gh, &kc);
        let ghk_rel = ghk.frobenius() / (gh.frobenius() * kc.frobenius()).max(1e-30);
        assert!(ghk_rel < 1e-11, "order {order}: ||G_red^H K_red|| / (||G_red^H|| ||K_red||) = {ghk_rel:.3e}");
    }

    #[test]
    fn rect_pec_box_cavity_converges_p3_p4_without_spurious_modes() {
        let (lx, ly, lz) = (0.03, 0.02, 0.015);
        let mesh = hex_box_mesh(2, 2, 2, lx, ly, lz);
        let prepared = PreparedMesh::from_mesh(mesh);
        let mixed = prepared.check_and_mixed().unwrap();

        let mut exact = Vec::new();
        for m in 0..=4usize {
            for n in 0..=4usize {
                for l in 0..=4usize {
                    let zeros = (m == 0) as u8 + (n == 0) as u8 + (l == 0) as u8;
                    if zeros >= 2 {
                        continue;
                    }
                    let f =
                        0.5 * C0 * ((m as f64 / lx).powi(2) + (n as f64 / ly).powi(2) + (l as f64 / lz).powi(2)).sqrt();
                    exact.push(f);
                    if zeros == 0 {
                        exact.push(f); // TE and TM both exist when m,n,l >= 1
                    }
                }
            }
        }
        exact.sort_by(|a, b| a.total_cmp(b));

        for order in [3usize, 4usize, 5usize, 6usize] {
            let mut p = Problem::new(Study::Cavity { n_modes: 5, f_search: 0.9 * exact[0] }, order);
            p.materials.set(1, "eps_r", 1.0);
            if order <= 4 {
                verify_grad_nullspace_orthogonality(&mixed, &p);
            }
            let res = crate::run_prepared(&prepared, &p, &Progress::new()).unwrap();
            assert_eq!(res.order, order as u8);
            assert_eq!(res.solutions.len(), 5);
            for (j, sol) in res.solutions.iter().enumerate() {
                let f = sol.value.unwrap();
                let rel = (f - exact[j]).abs() / exact[j];
                let tol = match order {
                    3 => 5e-3,
                    4 | 5 => 1e-5,
                    _ => 1e-8,
                };
                assert!(rel < tol, "box p={order} mode {j}: got {f:.9e}, exact {:.9e}, rel={rel:.3e}", exact[j]);
                assert!(res.scalar(&format!("static_dc_mode {}", j + 1)).is_none());
            }
            if order == 4 {
                assert!((res.solutions[0].value.unwrap() - exact[0]).abs() / exact[0] < 1e-6);
            } else if order == 6 {
                assert!((res.solutions[0].value.unwrap() - exact[0]).abs() / exact[0] < 1e-10);
            }
            verify_hp_modal_p2_parity(&res, &mixed);
        }
    }

    /// Subdivides a sphere of radius `r_outer` (with concentric shell radii in `shells`) into a
    /// conforming curved tetrahedral mesh using a cubed-sphere grid projected onto spheres,
    /// with optional order-`geom_order` high-order surface/volume geometry nodes.
    fn concentric_curved_sphere_tet_mesh(
        n_ang: usize,
        shells: &[(f64, usize, i32)], // (r_outer, n_rad, domain_label)
        geom_order: u8,
    ) -> MixedDiscretisation {
        // Cube vertices/faces extruded radially from a small inner cube of radius r0.
        let r_inner = 0.25 * shells[0].0;
        let project_cube_to_unit_sphere = |a: f64, b: f64, face: usize| -> [f64; 3] {
            let v = match face {
                0 => [1.0, a, b],
                1 => [-1.0, -a, b],
                2 => [-a, 1.0, b],
                3 => [a, -1.0, b],
                4 => [a, b, 1.0],
                _ => [a, -b, -1.0],
            };
            let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            [v[0] / len, v[1] / len, v[2] / len]
        };

        // Deduplicate surface vertices on the unit cube [-1, 1]^3 using integer grid coordinates.
        let n = n_ang as i32;
        let mut pt_map: BTreeMap<(i32, i32, i32), usize> = BTreeMap::new();
        let mut unit_dirs: Vec<[f64; 3]> = Vec::new();
        let mut get_dir = |ix: i32, iy: i32, iz: i32| -> usize {
            *pt_map.entry((ix, iy, iz)).or_insert_with(|| {
                let x = ix as f64 / n as f64;
                let y = iy as f64 / n as f64;
                let z = iz as f64 / n as f64;
                let len = (x * x + y * y + z * z).sqrt();
                let id = unit_dirs.len();
                unit_dirs.push([x / len, y / len, z / len]);
                id
            })
        };
        let mut surf_quads: Vec<[usize; 4]> = Vec::new();
        for face in 0..6 {
            for j in 0..n_ang {
                for i in 0..n_ang {
                    let a0 = -n + 2 * i as i32;
                    let a1 = a0 + 2;
                    let b0 = -n + 2 * j as i32;
                    let b1 = b0 + 2;
                    let grid_pt = |a: i32, b: i32| -> (i32, i32, i32) {
                        match face {
                            0 => (n, a, b),
                            1 => (-n, -a, b),
                            2 => (-a, n, b),
                            3 => (a, -n, b),
                            4 => (a, b, n),
                            _ => (a, -b, -n),
                        }
                    };
                    let p00 = grid_pt(a0, b0);
                    let p10 = grid_pt(a1, b0);
                    let p11 = grid_pt(a1, b1);
                    let p01 = grid_pt(a0, b1);
                    let v0 = get_dir(p00.0, p00.1, p00.2);
                    let v1 = get_dir(p10.0, p10.1, p10.2);
                    let v2 = get_dir(p11.0, p11.1, p11.2);
                    let v3 = get_dir(p01.0, p01.1, p01.2);
                    surf_quads.push([v0, v1, v2, v3]);
                }
            }
        }
        let _ = project_cube_to_unit_sphere;

        // Build radial layers: radii[0] = r_inner, followed by each shell subdivided into n_rad layers.
        let mut radii = vec![r_inner];
        let mut layer_doms = Vec::new();
        let mut r_prev = r_inner;
        for &(r_out, n_rad, dom) in shells {
            for s in 1..=n_rad {
                radii.push(r_prev + (r_out - r_prev) * (s as f64 / n_rad as f64));
                layer_doms.push(dom);
            }
            r_prev = r_out;
        }
        let n_dir = unit_dirs.len();
        let mut cm = CellMesh::<3>::new();
        // Vertex 0 is the sphere center.
        cm.points.push([0.0, 0.0, 0.0]);
        let mut vid_layer = vec![vec![0u32; n_dir]; radii.len()];
        let mut is_spherical_vert: Vec<Option<f64>> = vec![None];
        for (l, &r) in radii.iter().enumerate() {
            for (d, &dir) in unit_dirs.iter().enumerate() {
                vid_layer[l][d] = cm.points.len() as u32;
                cm.points.push([r * dir[0], r * dir[1], r * dir[2]]);
                is_spherical_vert.push(Some(r));
            }
        }
        // Conforming 2-tri split of every cubed-sphere quad using min diagonal vertex for watertight faces.
        let split_quad = |q: [usize; 4]| -> [[usize; 3]; 2] {
            if q[0].min(q[2]) < q[1].min(q[3]) {
                [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
            } else {
                [[q[0], q[1], q[3]], [q[1], q[2], q[3]]]
            }
        };
        let push_tet_pos = |cm: &mut CellMesh<3>, mut v: [u32; 4], dom: i32| {
            let p = [
                cm.points[v[0] as usize],
                cm.points[v[1] as usize],
                cm.points[v[2] as usize],
                cm.points[v[3] as usize],
            ];
            let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            let e1 = sub(p[1], p[0]);
            let e2 = sub(p[2], p[0]);
            let e3 = sub(p[3], p[0]);
            let det = e1[0] * (e2[1] * e3[2] - e2[2] * e3[1]) - e1[1] * (e2[0] * e3[2] - e2[2] * e3[0])
                + e1[2] * (e2[0] * e3[1] - e2[1] * e3[0]);
            if det < 0.0 {
                v.swap(1, 2);
            }
            cm.push_cell(CellType::Tet, &v, dom);
        };
        // Inner core cone tets from center (0) to layer 0.
        let core_dom = shells[0].2;
        for &q in &surf_quads {
            for tri in split_quad(q) {
                push_tet_pos(&mut cm, [0, vid_layer[0][tri[0]], vid_layer[0][tri[1]], vid_layer[0][tri[2]]], core_dom);
            }
        }
        // Conforming 3-tet prism split between layer l and l + 1 (ordered by base dir index).
        for (l, &dom) in layer_doms.iter().enumerate() {
            for &q in &surf_quads {
                for mut tri in split_quad(q) {
                    tri.sort_unstable();
                    let a0 = vid_layer[l][tri[0]];
                    let b0 = vid_layer[l][tri[1]];
                    let c0 = vid_layer[l][tri[2]];
                    let a1 = vid_layer[l + 1][tri[0]];
                    let b1 = vid_layer[l + 1][tri[1]];
                    let c1 = vid_layer[l + 1][tri[2]];
                    push_tet_pos(&mut cm, [a0, b0, c0, c1], dom);
                    push_tet_pos(&mut cm, [a0, b0, b1, c1], dom);
                    push_tet_pos(&mut cm, [a0, a1, b1, c1], dom);
                }
            }
        }
        // Outer boundary facets (label 1).
        let outer = radii.len() - 1;
        for &q in &surf_quads {
            for tri in split_quad(q) {
                cm.push_facet(&[vid_layer[outer][tri[0]], vid_layer[outer][tri[1]], vid_layer[outer][tri[2]]], 1);
            }
        }

        let mut mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        mixed.validate_conforming().unwrap();

        // Apply monotone spherical-radial transfinite curving on every entity not touching the
        // sphere center (interpolating radius linearly from vertex radii and projecting direction
        // onto that radius), preventing curved inner shells from folding through diagonal faces.
        if geom_order >= 2 {
            let proj_shell = |pt: [f64; 3], r: f64| -> [f64; 3] {
                let len = (pt[0] * pt[0] + pt[1] * pt[1] + pt[2] * pt[2]).sqrt().max(1e-30);
                [r * pt[0] / len, r * pt[1] / len, r * pt[2] / len]
            };
            let all_nonzero_radii =
                |vs: &[u32]| -> Option<Vec<f64>> { vs.iter().map(|&v| is_spherical_vert[v as usize]).collect() };
            let mut ho = MixedHighOrderGeom::default();
            for (eid, &(va, vb)) in mixed.edges.iter().enumerate() {
                let (a, b) = (va.min(vb), va.max(vb));
                if let Some(rs) = all_nonzero_radii(&[a, b]) {
                    let pa = mixed.point3(a as usize);
                    let pb = mixed.point3(b as usize);
                    // Skip purely radial straight edges (identical direction vector).
                    let da = proj_shell(pa, 1.0);
                    let db = proj_shell(pb, 1.0);
                    let dot = da[0] * db[0] + da[1] * db[1] + da[2] * db[2];
                    if dot > 1.0 - 1e-12 {
                        continue;
                    }
                    if geom_order == 2 {
                        let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])];
                        let r_mid = 0.5 * (rs[0] + rs[1]);
                        mixed.edge_nodes.push((eid as u32, proj_shell(mid, r_mid)));
                    } else {
                        let gll = femcore::hp::geom::gauss_lobatto_01(geom_order as usize);
                        let nodes: Vec<[f64; 3]> = gll[1..gll.len() - 1]
                            .iter()
                            .map(|&t| {
                                let p = [
                                    (1.0 - t) * pa[0] + t * pb[0],
                                    (1.0 - t) * pa[1] + t * pb[1],
                                    (1.0 - t) * pa[2] + t * pb[2],
                                ];
                                let rt = (1.0 - t) * rs[0] + t * rs[1];
                                proj_shell(p, rt)
                            })
                            .collect();
                        ho.edge_nodes.push((eid as u32, geom_order, nodes));
                    }
                }
            }
            if geom_order >= 3 {
                for (tid, tf) in mixed.tri_faces.iter().enumerate() {
                    if let Some(rs) = all_nonzero_radii(tf) {
                        let p0 = mixed.point3(tf[0] as usize);
                        let p1 = mixed.point3(tf[1] as usize);
                        let p2 = mixed.point3(tf[2] as usize);
                        let ref_pts = femcore::hp::geom::tri_face_interior_bary(geom_order as usize);
                        let nodes: Vec<[f64; 3]> = ref_pts
                            .into_iter()
                            .map(|l| {
                                let p = [
                                    l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0],
                                    l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1],
                                    l[0] * p0[2] + l[1] * p1[2] + l[2] * p2[2],
                                ];
                                let rt = l[0] * rs[0] + l[1] * rs[1] + l[2] * rs[2];
                                proj_shell(p, rt)
                            })
                            .collect();
                        if !nodes.is_empty() {
                            ho.tri_face_nodes.push((tid as u32, geom_order, nodes));
                        }
                    }
                }
                ho.edge_nodes.sort_by_key(|&(id, _, _)| id);
                ho.tri_face_nodes.sort_by_key(|&(id, _, _)| id);
                ho.recompute_max_order();
                mixed.ho_geom = Some(ho);
            }
            mixed.edge_nodes.sort_by_key(|&(id, _)| id);
        }
        mixed
    }

    fn assert_no_inverted_cells(mixed: &MixedDiscretisation, geom_order: u8) {
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for ci in 0..mixed.n_cells() {
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let rule = hp_quad_rule(iso.cell_type, 2 * (geom_order as usize) + 2);
            for xi in &rule.pts {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                assert!(jac.det > 0.0, "cell {ci} has non-positive Jacobian det={:.3e}", jac.det);
            }
        }
    }

    #[test]
    fn curved_pec_sphere_cavity_matches_tm11_analytic_p3_p4() {
        let radius = 0.05;
        let x_tm11 = 2.743_707_269_992_269_4_f64;
        let f_tm11 = C0 * x_tm11 / (2.0 * PI * radius);
        let mixed = concentric_curved_sphere_tet_mesh(2, &[(radius, 2, 1)], 6);
        assert_no_inverted_cells(&mixed, 6);
        for order in [3usize, 4usize] {
            let mut p = Problem::new(Study::Cavity { n_modes: 3, f_search: 0.92 * f_tm11 }, order);
            p.materials.set(1, "eps_r", 1.0);
            verify_grad_nullspace_orthogonality(&mixed, &p);
            let res = solve_cavity_hp(&Mesh::D3(CellMesh::<3>::new()), &mixed, &p).unwrap();
            assert_eq!(res.solutions.len(), 3);
            for (j, sol) in res.solutions.iter().enumerate() {
                let f = sol.value.unwrap();
                let rel = (f - f_tm11).abs() / f_tm11;
                let tol = if order == 3 { 3e-4 } else { 2e-5 };
                assert!(rel < tol, "sphere p={order} TM11[{j}]: got {f:.9e}, exact {f_tm11:.9e}, rel={rel:.3e}");
                assert!(res.scalar(&format!("static_dc_mode {}", j + 1)).is_none());
            }
            verify_hp_modal_p2_parity(&res, &mixed);
        }
    }

    #[test]
    fn periodic_floquet_box_real_pi_and_complex_bloch_p3_p4() {
        let (a, l, b) = (0.03, 0.01, 0.015);
        let mesh = hex_box_mesh(2, 2, 2, a, l, b);
        let prepared = PreparedMesh::from_mesh(mesh);
        let mixed = prepared.check_and_mixed().unwrap();

        for phase in [PI, 0.7] {
            let f_te10 = 0.5 * C0 * ((1.0 / a).powi(2) + (phase / (PI * l)).powi(2)).sqrt();
            let mut p2 = Problem::new(Study::Cavity { n_modes: 2, f_search: 0.95 * f_te10 }, 2);
            p2.periodic = vec![Periodic { source: vec![3], dest: vec![4], phase }];
            let r2 = crate::run_prepared(&prepared, &p2, &Progress::new()).unwrap();
            let f2 = r2.solutions[0].value.unwrap();

            for order in [3usize, 4usize] {
                let mut p = Problem::new(Study::Cavity { n_modes: 2, f_search: 0.95 * f_te10 }, order);
                p.periodic = vec![Periodic { source: vec![3], dest: vec![4], phase }];
                verify_grad_nullspace_orthogonality(&mixed, &p);
                let res = crate::run_prepared(&prepared, &p, &Progress::new()).unwrap();
                let f = res.solutions[0].value.unwrap();
                let err = (f - f_te10).abs() / f_te10;
                let tol = if order == 3 { 1e-4 } else { 1e-6 };
                assert!(err < tol, "periodic phase={phase} p={order}: got {f:.9e} exact {f_te10:.9e} err={err:.3e}");
                assert!((f - f2).abs() / f_te10 < 1e-2);
                let kind = res.diagnostics.as_ref().unwrap().solver_kind.as_str();
                if phase == PI {
                    assert_eq!(kind, "projected_shift_invert_real");
                } else {
                    assert_eq!(kind, "shift_invert_hermitian");
                }
                verify_hp_modal_p2_parity(&res, &mixed);
            }
        }
    }

    #[test]
    fn curved_three_shell_dielectric_sphere_with_spherical_pml_p3_p4() {
        let r_core = 0.01;
        let r_air = 0.025;
        let r_pml = 0.04;
        let n_core = 3.5;
        let eps_core = n_core * n_core;
        let mixed = concentric_curved_sphere_tet_mesh(2, &[(r_core, 1, 1), (r_air, 1, 2), (r_pml, 1, 3)], 3);
        assert_no_inverted_cells(&mixed, 3);
        let f_guess = C0 * 2.95 / (2.0 * PI * n_core * r_core);
        let mut materials = Materials::default();
        materials.set(1, "eps_r", eps_core);
        materials.set(2, "eps_r", 1.0);
        materials.set(3, "eps_r", 1.0);
        materials.pml.insert(
            3,
            Pml {
                coord: PmlCoord::Spherical { center: [0.0; 3], r_in: r_air, thickness: r_pml - r_air },
                strength: 2.0,
                order: 2.0,
                auto_scale: false,
                ..Default::default()
            },
        );
        for order in [3usize, 4usize] {
            let mut p = Problem::new(Study::Cavity { n_modes: 3, f_search: f_guess }, order);
            p.materials = materials.clone();
            verify_grad_nullspace_orthogonality(&mixed, &p);
            let res = solve_cavity_hp(&Mesh::D3(CellMesh::<3>::new()), &mixed, &p).unwrap();
            assert!(!res.solutions.is_empty());
            let mut found_core = false;
            for (j, sol) in res.solutions.iter().enumerate() {
                let f_re = sol.value.unwrap();
                let f_im = sol.eigenvalue.unwrap()[1];
                let lf = res.scalar(&format!("layer fraction {}", j + 1)).unwrap();
                let dom1 = res.scalar(&format!("share in domain 1 {}", j + 1)).unwrap();
                assert!((0.0..=1.0).contains(&lf));
                if dom1 > 0.5 {
                    found_core = true;
                    assert!(f_im.abs() > 0.0, "expected finite radiative loss Im(f) != 0");
                    let q = res.scalar(&format!("Q{}", j + 1)).unwrap();
                    assert!(q.is_finite() && q > 1.0 && q < 1e6, "unexpected Q={q} at p={order}");
                    assert!(f_re > 0.5 * f_guess && f_re < 1.5 * f_guess);
                }
            }
            assert!(found_core, "p={order}: expected at least one core-confined Mie resonance");
            verify_hp_modal_p2_parity(&res, &mixed);
        }
    }

    #[test]
    fn rejects_unsupported_hp_configurations() {
        let mesh3 = hex_box_mesh(1, 1, 1, 1.0, 1.0, 1.0);
        let mut s_non_cav = ProblemSpec::new("ems", 3, "modes");
        s_non_cav.study.params = json!({ "freq": 1e9 });
        assert_eq!(Ems.validate(&s_non_cav, &mesh3).unwrap_err().code(), "unsupported");

        let mut s_o9 = ProblemSpec::new("ems", 9, "cavity");
        s_o9.study.params = json!({ "n_modes": 1 });
        assert_eq!(Ems.validate(&s_o9, &mesh3).unwrap_err().code(), "unsupported");

        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let mesh2 = Mesh::D2(cm2);
        let mut s_2d = ProblemSpec::new("ems", 3, "cavity");
        s_2d.study.params = json!({ "n_modes": 1 });
        assert_eq!(Ems.validate(&s_2d, &mesh2).unwrap_err().code(), "unsupported");

        let mut s_pml_port = ProblemSpec::new("ems", 3, "cavity");
        s_pml_port.study.params = json!({ "n_modes": 1 });
        s_pml_port.bcs.push(BcSpec { on: "pml".into(), kind: "pml".into(), params: json!({ "x": "plus" }) });
        s_pml_port.bcs.push(BcSpec { on: "port".into(), kind: "lumped_port".into(), params: json!({}) });
        assert_eq!(Ems.validate(&s_pml_port, &mesh3).unwrap_err().code(), "unsupported");

        let mut s_ibc = ProblemSpec::new("ems", 3, "cavity");
        s_ibc.study.params = json!({ "n_modes": 1 });
        s_ibc.bcs.push(BcSpec { on: "wall".into(), kind: "surface_impedance".into(), params: json!({}) });
        assert_eq!(Ems.validate(&s_ibc, &mesh3).unwrap_err().code(), "unsupported");

        let mut p_ams = Problem::new(Study::Cavity { n_modes: 1, f_search: 1e9 }, 3);
        p_ams.cavity_solver = "ams_jd".into();
        assert_eq!(check_ems_hp_problem(3, &p_ams).unwrap_err().code(), "unsupported");

        let mut p_domega = Problem::new(Study::Cavity { n_modes: 1, f_search: 1e9 }, 3);
        p_domega.d_omega_eps.insert(1, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        assert_eq!(check_ems_hp_problem(3, &p_domega).unwrap_err().code(), "unsupported");
    }

    #[test]
    fn variable_order_hp_cavity_and_reconstruct_dof_map() {
        let mut mesh = hex_box_mesh(5, 5, 5, 2.0, 2.0, 2.0);
        let Mesh::D3(ref mut cm) = mesh else { panic!("expected 3D Hex mesh") };
        // Assign domain 2 (dielectric) to the single central cell (2,2,2).
        let center_idx = 2 * 25 + 2 * 5 + 2;
        cm.label[center_idx] = 2;
        let mixed = mesh.discretise_mixed().expect("discretise 5x5x5 hex");
        let weights: Vec<f64> =
            (0..mixed.n_cells()).map(|c| if mixed.cell_labels[c] == 2 { 12.1_f64.sqrt() } else { 1.0 }).collect();
        let cell_orders = femcore::hp::compute_hp_edge_graded_orders(&mixed, 3, &weights);
        assert_eq!(cell_orders.iter().filter(|&&p| p == 3).count(), 27);
        assert_eq!(cell_orders.iter().filter(|&&p| p == 2).count(), 98);

        let f_guess = C0 * 1.47 / (2.0 * PI);
        let mut p = Problem::new(Study::Cavity { n_modes: 3, f_search: 0.9 * f_guess }, 3);
        p.cell_orders = cell_orders.clone();
        p.materials.domains.entry(1).or_default().insert("eps_r".into(), 1.0);
        p.materials.domains.entry(2).or_default().insert("eps_r".into(), 12.1);

        let res = solve_cavity_hp(&mesh, &mixed, &p).expect("variable-order hp cavity solve");
        let hp = HpModalData::of(&res).expect("hp_modes payload");
        assert_eq!(hp.cell_orders, cell_orders);
        let dm = hp.reconstruct_dof_map(&mixed);
        assert_eq!(dm.n_dofs, res.dofs);
        assert_eq!(res.solutions.len(), 3);
        let f0 = res.solutions[0].eigenvalue.unwrap()[0];
        let k0 = 2.0 * PI * f0 / C0;
        assert!(k0 > 1.0 && k0 < 2.5, "unexpected fundamental k0={k0}");
        verify_hp_modal_p2_parity(&res, &mixed);
    }
}
