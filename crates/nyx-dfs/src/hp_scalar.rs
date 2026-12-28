// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D scalar diffusion kernels (`electrostatic`,
//! `heat_stationary`, `conduction`) backed by `femcore::hp` hierarchical `H¹` basis functions.
//!
//! All `order <= 2` solver paths remain completely untouched.

use crate::ac_loss::{compute_ac_loss_from_matrix, eval_cell_loss_params};
use crate::common::{
    cell_tensor_mixed, cell_values_mixed, check_bcs_active_mixed, components, minmax, norm_of, plane_tensors_mixed,
    validate_curved_tets_mixed,
};
use crate::conduction::cell_sigma_tensors_mixed;
use crate::diag::{solve_spd_direct_checked, DfsDiag};
use crate::electro::{
    append_terminal_charge_scalars, build_tls_meta_mixed, invert_spd_ec_matrix,
    maybe_warn_uncertified_spatial_discretization, EPS0,
};
use crate::heat::{push_flux_power_map, resolve_cell_perfusion};
use crate::problem::{BcKind, Problem, Study};
use femcore::fem::free_dofs;
use femcore::fem_mixed::{
    cell_corner_ref_coords, facet_lagrange_shape, facet_vertices_to_cell_ref, lagrange_ref_nodes, lagrange_shape_into,
    IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::hp::assemble::{assemble_h1_scalar, assemble_h1_scalar_aniso};
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::h1::eval_h1_into;
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{h1_entity_counts, CellOrders, CellOrientation, HpSpace};
use femcore::linalg::csr::{Coo, RCsr as Csr};
use femcore::linalg::driver::DirectSolver;
use femcore::material::M3;
use femcore::mesh::cells::{canonical_quad_face, CellType};
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, sorted_tri_face, FacetType, MixedDiscretisation,
};
use femcore::props::{LinearSolver, TensorKind};
use nyx_physics::{
    CapacitanceMatrixData, CellField, Error, Field, HpFieldSpace, HpModalData, HpModalSolution, Mesh, ProblemSpec,
    Scalar, Solution, SolveExtensions, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;
use std::time::Instant;

/// Maximum polynomial order supported by the high-order 3D `dfs` scalar kernels.
pub const MAX_DFS_HP_ORDER: u8 = 8;

/// Returns `true` when `order` is handled by the hierarchical `femcore::hp` 3D `dfs` kernels.
#[inline]
pub fn is_supported_hp_order(order: u8) -> bool {
    (3..=MAX_DFS_HP_ORDER).contains(&order)
}

/// Validates a high-order (`order > 2`) `dfs` [`ProblemSpec`] before meshing or decoding.
pub fn check_dfs_hp_spec(mesh_dim: usize, spec: &ProblemSpec) -> Result<(), Error> {
    if !is_supported_hp_order(spec.order) {
        return Err(Error::Unsupported(format!(
            "dfs supports element orders 1..={MAX_DFS_HP_ORDER}, not {}",
            spec.order
        )));
    }
    if mesh_dim != 3 {
        return Err(Error::Unsupported(format!(
            "dfs order={} currently supports 3D meshes only, got {mesh_dim}D",
            spec.order
        )));
    }
    let study = spec.study.kind.as_str();
    if !matches!(study, "electrostatic" | "heat_stationary" | "conduction") {
        return Err(Error::Unsupported(format!(
            "dfs study '{study}' is not supported at order={} (supported: electrostatic, heat_stationary, conduction)",
            spec.order
        )));
    }
    if study == "electrostatic" {
        let form = spec
            .study
            .params
            .get("formulation")
            .and_then(|v| v.as_str())
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_default();
        if form == "planar_bem" {
            return Err(Error::Unsupported(format!(
                "planar_bem is not supported at order={} (use order 1 or 2)",
                spec.order
            )));
        }
        let flux_bounds = spec
            .study
            .params
            .get("flux_bounds")
            .and_then(|v| v.as_str())
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_else(|| "none".into());
        if flux_bounds != "none" {
            return Err(Error::Unsupported(format!(
                "flux_bounds='{flux_bounds}' is not supported at order={} (Prager-Synge RT bounds require order <= 2)",
                spec.order
            )));
        }
        let adapt_passes = spec.study.params.get("adapt_passes").and_then(|v| v.as_i64()).unwrap_or(1);
        if adapt_passes > 1 {
            return Err(Error::Unsupported(format!(
                "adapt_passes={adapt_passes} (> 1) is not supported at order={} (h-AMR requires order <= 2)",
                spec.order
            )));
        }
        let singular_edges = spec
            .study
            .params
            .get("singular_edges")
            .and_then(|v| v.as_str())
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_else(|| "none".into());
        if singular_edges == "quarter_point" {
            return Err(Error::Unsupported(format!(
                "singular_edges='quarter_point' is not supported at order={} (Barsoum 1/4-point enrichment requires order=2)",
                spec.order
            )));
        }
    }
    for bc in &spec.bcs {
        if matches!(bc.kind.as_str(), "open" | "far_field" | "infinite_element" | "radiation") {
            return Err(Error::Unsupported(format!(
                "boundary condition '{}' is not supported at order={} in dfs",
                bc.kind, spec.order
            )));
        }
    }
    Ok(())
}

/// Validates a decoded high-order (`order > 2`) `dfs` [`Problem`] right before execution.
pub fn check_dfs_hp_problem(mesh_dim: usize, problem: &Problem, has_qp: bool) -> Result<(), Error> {
    let order_u8 = u8::try_from(problem.order).unwrap_or(u8::MAX);
    if !is_supported_hp_order(order_u8) {
        return Err(Error::Unsupported(format!(
            "dfs supports element orders 1..={MAX_DFS_HP_ORDER}, not {}",
            problem.order
        )));
    }
    if mesh_dim != 3 {
        return Err(Error::Unsupported(format!(
            "dfs order={} currently supports 3D meshes only, got {mesh_dim}D",
            problem.order
        )));
    }
    match problem.study {
        Study::Electrostatic | Study::HeatStationary | Study::Conduction => {}
        _ => {
            return Err(Error::Unsupported(format!(
                "dfs study '{}' is not supported at order={} (supported: electrostatic, heat_stationary, conduction)",
                problem.study.kind(),
                problem.order
            )));
        }
    }
    if matches!(problem.study, Study::Electrostatic) {
        if problem.formulation == "planar_bem" {
            return Err(Error::Unsupported(format!(
                "planar_bem is not supported at order={} (use order 1 or 2)",
                problem.order
            )));
        }
        if problem.flux_bounds != "none" {
            return Err(Error::Unsupported(format!(
                "flux_bounds='{}' is not supported at order={} (Prager-Synge RT bounds require order <= 2)",
                problem.flux_bounds, problem.order
            )));
        }
        if problem.adapt_passes > 1 {
            return Err(Error::Unsupported(format!(
                "adapt_passes={} (> 1) is not supported at order={} (h-AMR requires order <= 2)",
                problem.adapt_passes, problem.order
            )));
        }
        if problem.singular_edges == "quarter_point" || has_qp {
            return Err(Error::Unsupported(format!(
                "singular_edges='quarter_point' / quarter-point curved edges are not supported at order={} (requires order=2)",
                problem.order
            )));
        }
    }
    if problem.has_infinite_element() {
        return Err(Error::Unsupported(format!(
            "infinite_element domains are not supported at order={} in dfs",
            problem.order
        )));
    }
    for bc in &problem.bcs {
        if matches!(bc.kind, BcKind::Open { .. } | BcKind::FarField { .. } | BcKind::Radiation { .. }) {
            return Err(Error::Unsupported(format!(
                "boundary condition '{}' is not supported at order={} in dfs",
                bc.kind.name(),
                problem.order
            )));
        }
    }
    if matches!(problem.study, Study::HeatStationary) && problem.is_nonlinear_heat() {
        return Err(Error::Unsupported(format!(
            "nonlinear heat transfer (temperature-dependent k(T) or radiation T^4) is not supported at order={} yet",
            problem.order
        )));
    }
    if matches!(problem.study, Study::Conduction) && !problem.sigma_curves.is_empty() {
        return Err(Error::Unsupported(format!(
            "temperature-dependent sigma(T) in conduction is not supported at order={} yet",
            problem.order
        )));
    }
    Ok(())
}

// ------------------------------------------------------------------ orientation, geometry & P2 sampler

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct OrientKey {
    ct: CellType,
    edge_signs: [i8; 12],
    tri_perms: [u8; 4],
    quad_dihedrals: [u8; 6],
}

impl OrientKey {
    fn new(ct: CellType, orient: &CellOrientation) -> Self {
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

    fn orientation(&self) -> CellOrientation {
        CellOrientation { edge_signs: self.edge_signs, tri_perms: self.tri_perms, quad_dihedrals: self.quad_dihedrals }
    }
}

struct P2EvalTable {
    n_p2: usize,
    nloc_hp: usize,
    /// Row-major `[p2_node * nloc_hp + hp_local_dof]`.
    vals: Vec<f64>,
    /// Row-major `[p2_node * nloc_hp + hp_local_dof]`.
    grads: Vec<[f64; 3]>,
}

struct P2ScalarPlotSampler {
    cell_slots: Vec<usize>,
    tables: Vec<P2EvalTable>,
    p2_dm: MixedLagrangeDofMap,
    stride: usize,
}

impl P2ScalarPlotSampler {
    fn new(mixed: &MixedDiscretisation, hp_dm: &HpDofMap, order: u8) -> Self {
        let p2_dm = MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Serendipity);
        let stride = mixed.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        let ord = CellOrders::uniform(order);
        let nc = mixed.n_cells();
        let mut map: HashMap<OrientKey, usize> = HashMap::new();
        let mut tables = Vec::new();
        let mut cell_slots = Vec::with_capacity(nc);
        let mut ref_nodes_cache: HashMap<CellType, Vec<[f64; 3]>> = HashMap::new();

        for c in 0..nc {
            let ct = mixed.cell_type(c);
            let key = OrientKey::new(ct, hp_dm.cell_orientation(c));
            let slot = *map.entry(key).or_insert_with(|| {
                let ref_nodes = ref_nodes_cache
                    .entry(ct)
                    .or_insert_with(|| lagrange_ref_nodes(ct, LagrangeSpace::Order2Serendipity));
                let n_p2 = ref_nodes.len();
                let nloc_hp = h1_entity_counts(ct, &ord).total;
                let orient = key.orientation();
                let mut vals = vec![0.0; n_p2 * nloc_hp];
                let mut grads = vec![[0.0; 3]; n_p2 * nloc_hp];
                for (q, &xi) in ref_nodes.iter().enumerate() {
                    let s = q * nloc_hp;
                    eval_h1_into(ct, &ord, &orient, xi, &mut vals[s..s + nloc_hp], &mut grads[s..s + nloc_hp]);
                }
                let id = tables.len();
                tables.push(P2EvalTable { n_p2, nloc_hp, vals, grads });
                id
            });
            cell_slots.push(slot);
        }

        Self { cell_slots, tables, p2_dm, stride }
    }

    fn avg_to_p2_nodal(&self, cell_arr: &[f64]) -> Vec<f64> {
        let p2_n = self.p2_dm.n_dofs;
        let nc = self.cell_slots.len();
        let mut sum = vec![0.0; p2_n];
        let mut cnt = vec![0usize; p2_n];
        for c in 0..nc {
            let base = c * self.stride;
            for (a, &gd) in self.p2_dm.cell_dofs(c).iter().enumerate() {
                sum[gd] += cell_arr[base + a];
                cnt[gd] += 1;
            }
        }
        (0..p2_n).map(|gd| if cnt[gd] > 0 { sum[gd] / cnt[gd] as f64 } else { 0.0 }).collect()
    }

    fn sample_scalar(&self, hp_dm: &HpDofMap, u_hp: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let nc = self.cell_slots.len();
        let stride = self.stride;
        let mut raw = vec![f64::NAN; nc * stride];
        for c in 0..nc {
            let tbl = &self.tables[self.cell_slots[c]];
            let dofs = hp_dm.cell_dofs(c);
            debug_assert_eq!(dofs.len(), tbl.nloc_hp);
            let base = c * stride;
            for a in 0..tbl.n_p2 {
                let row = &tbl.vals[a * tbl.nloc_hp..(a + 1) * tbl.nloc_hp];
                let mut acc = 0.0_f64;
                for (b, &gd) in dofs.iter().enumerate() {
                    acc += row[b] * u_hp[gd];
                }
                raw[base + a] = acc;
            }
        }
        let nodal = self.avg_to_p2_nodal(&raw);
        (nodal, raw)
    }

    fn sample_flux(
        &self,
        mixed: &MixedDiscretisation,
        hp_dm: &HpDofMap,
        u_hp: &[f64],
        tensor: Option<&[M3]>,
        sign: f64,
    ) -> ([Vec<f64>; 3], [Vec<f64>; 3]) {
        let nc = self.cell_slots.len();
        let stride = self.stride;
        let mut raw: [Vec<f64>; 3] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
        let mut ref_nodes_cache: HashMap<CellType, Vec<[f64; 3]>> = HashMap::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();

        for c in 0..nc {
            let tbl = &self.tables[self.cell_slots[c]];
            let dofs = hp_dm.cell_dofs(c);
            debug_assert_eq!(dofs.len(), tbl.nloc_hp);
            let ct = mixed.cell_type(c);
            let ref_nodes =
                ref_nodes_cache.entry(ct).or_insert_with(|| lagrange_ref_nodes(ct, LagrangeSpace::Order2Serendipity));
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let base = c * stride;

            for (a, xi) in ref_nodes.iter().enumerate() {
                let g_row = &tbl.grads[a * tbl.nloc_hp..(a + 1) * tbl.nloc_hp];
                let jg = iso.eval_safe_into(xi, &mut sn, &mut sdn);
                let mut g_ref = [0.0_f64; 3];
                for (b, &gd) in dofs.iter().enumerate() {
                    let ub = u_hp[gd];
                    let gb = g_row[b];
                    g_ref[0] += ub * gb[0];
                    g_ref[1] += ub * gb[1];
                    g_ref[2] += ub * gb[2];
                }
                let g_phys = jg.map_grad(g_ref);
                if let Some(kt) = tensor {
                    let kc = &kt[c];
                    for i in 0..3 {
                        raw[i][base + a] = sign * (kc[i][0] * g_phys[0] + kc[i][1] * g_phys[1] + kc[i][2] * g_phys[2]);
                    }
                } else {
                    for i in 0..3 {
                        raw[i][base + a] = sign * g_phys[i];
                    }
                }
            }
        }
        let nodal = [self.avg_to_p2_nodal(&raw[0]), self.avg_to_p2_nodal(&raw[1]), self.avg_to_p2_nodal(&raw[2])];
        (nodal, raw)
    }

    fn push_scalar_cf(&self, out: &mut Vec<CellField>, name: &str, unit: &str, raw: Vec<f64>) {
        out.push(CellField {
            name: name.into(),
            unit: unit.into(),
            nloc: self.stride,
            re: raw,
            im: Vec::new(),
            sample_order: Some(2),
        });
    }

    fn push_vector_cf(&self, out: &mut Vec<CellField>, prefix: &str, unit: &str, raw: [Vec<f64>; 3]) {
        for (comp, ax) in ["x", "y", "z"].into_iter().enumerate() {
            out.push(CellField {
                name: format!("{prefix}{ax}"),
                unit: unit.into(),
                nloc: self.stride,
                re: raw[comp].clone(),
                im: Vec::new(),
                sample_order: Some(2),
            });
        }
    }
}

struct FacetParentMaps {
    tri: HashMap<[u32; 3], usize>,
    quad: HashMap<[u32; 4], usize>,
}

impl FacetParentMaps {
    fn build(mixed: &MixedDiscretisation) -> Self {
        let mut tri = HashMap::new();
        let mut quad = HashMap::new();
        for c in 0..mixed.n_cells() {
            let ct = mixed.cell_type(c);
            let vs = mixed.cell(c);
            for lf in cell_local_tri_faces(ct) {
                tri.entry(sorted_tri_face([vs[lf[0]], vs[lf[1]], vs[lf[2]]])).or_insert(c);
            }
            for lq in cell_local_quad_faces(ct) {
                quad.entry(canonical_quad_face([vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]])).or_insert(c);
            }
        }
        Self { tri, quad }
    }

    fn parent(&self, ft: FacetType, fv: &[u32]) -> Option<usize> {
        match ft {
            FacetType::Edge2 => None,
            FacetType::Tri3 => self.tri.get(&sorted_tri_face([fv[0], fv[1], fv[2]])).copied(),
            FacetType::Quad4 => self.quad.get(&canonical_quad_face([fv[0], fv[1], fv[2], fv[3]])).copied(),
        }
    }
}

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

#[inline]
fn facet_quad_deg(order: u8, iso: &IsoparametricCell) -> usize {
    let g_extra = iso.geom_order().min(4);
    if iso.curved {
        (2 * order as usize + 8 + g_extra).clamp(16, 26)
    } else {
        (2 * order as usize + 2 + g_extra).max(6)
    }
}

/// Evaluates `ds = |t0 x t1|` at facet quadrature point `uv` using parent-cell isoparametric mapping.
fn eval_facet_ds_on_parent(
    mixed: &MixedDiscretisation,
    parent_c: usize,
    iso: &IsoparametricCell,
    fc: usize,
    uv: [f64; 2],
    sn: &mut Vec<f64>,
    sdn: &mut Vec<[f64; 3]>,
) -> Result<Option<([f64; 3], f64)>, String> {
    let ft = mixed.facet_type(fc);
    let fv = mixed.facet(fc);
    let (xi, dxi_du, dxi_dv) = facet_ref_point_and_tangents(mixed, parent_c, ft, fv, uv)
        .ok_or_else(|| format!("facet {fc} corners do not match parent cell {parent_c}"))?;
    let jg = iso.eval_into(&xi, sn, sdn);
    let mut t0 = [0.0; 3];
    let mut t1 = [0.0; 3];
    for r in 0..3 {
        t0[r] = jg.j[r][0] * dxi_du[0] + jg.j[r][1] * dxi_du[1] + jg.j[r][2] * dxi_du[2];
        t1[r] = jg.j[r][0] * dxi_dv[0] + jg.j[r][1] * dxi_dv[1] + jg.j[r][2] * dxi_dv[2];
    }
    let cx = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
    let ds = (cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]).sqrt();
    if ds <= 0.0 {
        return Ok(None);
    }
    Ok(Some((xi, ds)))
}

#[allow(clippy::too_many_arguments)]
fn add_boundary_load_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    maps: &FacetParentMaps,
    label: i32,
    value: f64,
    f: &mut [f64],
) -> Result<(), String> {
    if value == 0.0 {
        return Ok(());
    }
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut vals = Vec::new();
    let mut grads = Vec::new();
    for fc in 0..mixed.n_facets() {
        if mixed.facet_labels[fc] != label {
            continue;
        }
        let ft = mixed.facet_type(fc);
        let fv = mixed.facet(fc);
        let Some(parent_c) = maps.parent(ft, fv) else { continue };
        let ct_parent = mixed.cell_type(parent_c);
        let iso = IsoparametricCell::from_mesh(mixed, parent_c);
        let ord = dof_map.cell_orders(mixed, parent_c);
        let orient = dof_map.cell_orientation(parent_c);
        let dofs = dof_map.cell_dofs(parent_c);
        vals.resize(dofs.len(), 0.0);
        grads.resize(dofs.len(), [0.0; 3]);
        let rule_ct = match ft {
            FacetType::Tri3 => CellType::Tri,
            FacetType::Quad4 => CellType::Quad,
            FacetType::Edge2 => continue,
        };
        let rule = hp_quad_rule(rule_ct, facet_quad_deg(order, &iso));
        for (uv_pt, &wq) in rule.pts.iter().zip(&rule.w) {
            let Some((xi, ds)) =
                eval_facet_ds_on_parent(mixed, parent_c, &iso, fc, [uv_pt[0], uv_pt[1]], &mut sn, &mut sdn)?
            else {
                continue;
            };
            eval_h1_into(ct_parent, &ord, orient, xi, &mut vals, &mut grads);
            let w_ds = wq * ds * value;
            for (b, &gd) in dofs.iter().enumerate() {
                let phi = vals[b];
                if phi != 0.0 {
                    f[gd] += w_ds * phi;
                }
            }
        }
    }
    Ok(())
}

fn assemble_boundary_mass_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    maps: &FacetParentMaps,
    label: i32,
    coeff: f64,
) -> Result<Csr, String> {
    let n = dof_map.n_dofs;
    if coeff == 0.0 {
        return Ok(Csr::zeros(n, n));
    }
    let mut coo = Coo::new(n, n);
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut vals = Vec::new();
    let mut grads = Vec::new();
    let mut active_dofs = Vec::new();
    let mut active_vals = Vec::new();
    let mut me = Vec::new();

    for fc in 0..mixed.n_facets() {
        if mixed.facet_labels[fc] != label {
            continue;
        }
        let ft = mixed.facet_type(fc);
        let fv = mixed.facet(fc);
        let Some(parent_c) = maps.parent(ft, fv) else { continue };
        let ct_parent = mixed.cell_type(parent_c);
        let iso = IsoparametricCell::from_mesh(mixed, parent_c);
        let ord = dof_map.cell_orders(mixed, parent_c);
        let orient = dof_map.cell_orientation(parent_c);
        let dofs = dof_map.cell_dofs(parent_c);
        let nloc = dofs.len();
        vals.resize(nloc, 0.0);
        grads.resize(nloc, [0.0; 3]);
        let trace_set: BTreeSet<usize> = dof_map.facet_dofs(mixed, fc).into_iter().collect();
        active_dofs.clear();
        active_dofs.extend(dofs.iter().copied().filter(|d| trace_set.contains(d)));
        let n_act = active_dofs.len();
        me.clear();
        me.resize(n_act * n_act, 0.0);

        let local_idx: Vec<usize> =
            dofs.iter().enumerate().filter_map(|(b, d)| trace_set.contains(d).then_some(b)).collect();
        active_vals.resize(n_act, 0.0);

        let rule_ct = match ft {
            FacetType::Tri3 => CellType::Tri,
            FacetType::Quad4 => CellType::Quad,
            FacetType::Edge2 => continue,
        };
        let rule = hp_quad_rule(rule_ct, facet_quad_deg(order, &iso));
        for (uv_pt, &wq) in rule.pts.iter().zip(&rule.w) {
            let Some((xi, ds)) =
                eval_facet_ds_on_parent(mixed, parent_c, &iso, fc, [uv_pt[0], uv_pt[1]], &mut sn, &mut sdn)?
            else {
                continue;
            };
            eval_h1_into(ct_parent, &ord, orient, xi, &mut vals, &mut grads);
            for (ia, &b) in local_idx.iter().enumerate() {
                active_vals[ia] = vals[b];
            }
            let w_ds = wq * ds * coeff;
            for a in 0..n_act {
                let wa = w_ds * active_vals[a];
                let row = a * n_act;
                for b in a..n_act {
                    me[row + b] += wa * active_vals[b];
                }
            }
        }
        for a in 0..n_act {
            for b in (a + 1)..n_act {
                me[b * n_act + a] = me[a * n_act + b];
            }
        }
        coo.push_block(&active_dofs, &active_dofs, &me);
    }
    Ok(coo.to_csr())
}

fn integrate_boundary_scalar_hp(
    mixed: &MixedDiscretisation,
    order: u8,
    maps: &FacetParentMaps,
    label: i32,
    value: f64,
) -> Result<f64, String> {
    if value == 0.0 {
        return Ok(0.0);
    }
    let mut total = 0.0;
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for fc in 0..mixed.n_facets() {
        if mixed.facet_labels[fc] != label {
            continue;
        }
        let ft = mixed.facet_type(fc);
        let fv = mixed.facet(fc);
        let Some(parent_c) = maps.parent(ft, fv) else { continue };
        let iso = IsoparametricCell::from_mesh(mixed, parent_c);
        let rule_ct = match ft {
            FacetType::Tri3 => CellType::Tri,
            FacetType::Quad4 => CellType::Quad,
            FacetType::Edge2 => continue,
        };
        let deg = if iso.curved { facet_quad_deg(order, &iso) } else { 6 };
        let rule = hp_quad_rule(rule_ct, deg);
        for (uv_pt, &wq) in rule.pts.iter().zip(&rule.w) {
            if let Some((_, ds)) =
                eval_facet_ds_on_parent(mixed, parent_c, &iso, fc, [uv_pt[0], uv_pt[1]], &mut sn, &mut sdn)?
            {
                total += wq * ds * value;
            }
        }
    }
    Ok(total)
}

/// Hierarchical `H¹` constant Dirichlet constraints: sets vertex DOFs (`d < n_vertices`) to the
/// boundary value (averaging shared boundary vertices to match `MixedLagrangeDofMap::dirichlet_constraints`)
/// and sets all higher-order edge/face bubble DOFs (`d >= n_vertices`) to `0.0`.
pub(crate) fn dirichlet_constraints_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    values: &BTreeMap<i32, f64>,
) -> (Vec<usize>, Vec<f64>) {
    let nv = dof_map.n_vertices;
    let mut acc: BTreeMap<usize, (f64, usize)> = BTreeMap::new();
    for f in 0..mixed.n_facets() {
        if let Some(&val) = values.get(&mixed.facet_labels[f]) {
            for d in dof_map.facet_dofs(mixed, f) {
                let target = if d < nv { val } else { 0.0 };
                let e = acc.entry(d).or_insert((0.0, 0));
                e.0 += target;
                e.1 += 1;
            }
        }
    }
    let fixed: Vec<usize> = acc.keys().copied().collect();
    let vals: Vec<f64> = acc.values().map(|&(s, n)| s / n as f64).collect();
    (fixed, vals)
}

struct VolQuadTable {
    nloc: usize,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    vals: Vec<f64>,
    grads: Vec<[f64; 3]>,
}

impl VolQuadTable {
    fn compute(ct: CellType, ord: &CellOrders, orient: &CellOrientation, q_deg: usize, with_grads: bool) -> Self {
        let nloc = h1_entity_counts(ct, ord).total;
        let rule = hp_quad_rule(ct, q_deg);
        let n_qp = rule.pts.len();
        let mut vals = vec![0.0; n_qp * nloc];
        let mut grads = if with_grads { vec![[0.0; 3]; n_qp * nloc] } else { Vec::new() };
        let mut scratch = if with_grads { Vec::new() } else { vec![[0.0; 3]; nloc] };
        for (q, &xi) in rule.pts.iter().enumerate() {
            let s = q * nloc;
            if with_grads {
                eval_h1_into(ct, ord, orient, xi, &mut vals[s..s + nloc], &mut grads[s..s + nloc]);
            } else {
                eval_h1_into(ct, ord, orient, xi, &mut vals[s..s + nloc], &mut scratch);
            }
        }
        Self { nloc, pts: rule.pts, w: rule.w, vals, grads }
    }
}

fn assemble_volume_source_hp(mixed: &MixedDiscretisation, dof_map: &HpDofMap, order: u8, source: &[f64]) -> Vec<f64> {
    let n = dof_map.n_dofs;
    let mut f = vec![0.0; n];
    let mut cache: HashMap<(OrientKey, usize), VolQuadTable> = HashMap::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let ord = CellOrders::uniform(order);

    for (c, &sc) in source.iter().enumerate() {
        if sc == 0.0 {
            continue;
        }
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let q_deg =
            if iso.curved { (2 * order as usize + iso.geom_order().min(4) + 2).min(24) } else { order as usize + 2 };
        let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
        let tbl =
            cache.entry(key).or_insert_with(|| VolQuadTable::compute(ct, &ord, &key.0.orientation(), q_deg, false));
        let dofs = dof_map.cell_dofs(c);
        for (q, (xi, &wq)) in tbl.pts.iter().zip(&tbl.w).enumerate() {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let w_sc = wq * jg.det.abs() * sc;
            let v_row = &tbl.vals[q * tbl.nloc..(q + 1) * tbl.nloc];
            for (a, &gd) in dofs.iter().enumerate() {
                f[gd] += w_sc * v_row[a];
            }
        }
    }
    f
}

fn assemble_imported_cell_source_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    cv: &[f64],
) -> Result<Vec<f64>, String> {
    let nc = mixed.n_cells();
    let s1 = mixed.max_lagrange_nloc(LagrangeSpace::Order1);
    let s2 = mixed.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
    let (src_space, stride) = if cv.len() == nc * s2 {
        (LagrangeSpace::Order2Serendipity, s2)
    } else if cv.len() == nc * s1 {
        (LagrangeSpace::Order1, s1)
    } else {
        return Err(format!(
            "imported cell 'heat_source' has {} values; expected {nc} * {s2} (P2) or {nc} * {s1} (P1)",
            cv.len()
        ));
    };

    let mut f = vec![0.0; dof_map.n_dofs];
    let mut cache: HashMap<(OrientKey, usize), VolQuadTable> = HashMap::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut l_vals = Vec::new();
    let mut l_dxi = Vec::new();
    let ord = CellOrders::uniform(order);
    let src_deg = src_space.order();

    for c in 0..nc {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let q_deg = if iso.curved {
            (order as usize + src_deg + iso.geom_order().min(4) + 2).min(24)
        } else {
            order as usize + src_deg + 2
        };
        let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
        let tbl =
            cache.entry(key).or_insert_with(|| VolQuadTable::compute(ct, &ord, &key.0.orientation(), q_deg, false));
        let dofs = dof_map.cell_dofs(c);
        let src_row = &cv[c * stride..(c + 1) * stride];
        for (q, (xi, &wq)) in tbl.pts.iter().zip(&tbl.w).enumerate() {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, src_space, xi, &mut l_vals, &mut l_dxi);
            let q_val: f64 = l_vals.iter().zip(src_row).map(|(&na, &qv)| na * qv).sum();
            let w_q = wq * jg.det.abs() * q_val;
            let v_row = &tbl.vals[q * tbl.nloc..(q + 1) * tbl.nloc];
            for (a, &gd) in dofs.iter().enumerate() {
                f[gd] += w_q * v_row[a];
            }
        }
    }
    Ok(f)
}

fn assemble_imported_nodal_source_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    m1: &Csr,
    hs: &[f64],
) -> Result<Vec<f64>, String> {
    let n = dof_map.n_dofs;
    let nv = mixed.n_points();
    let nc = mixed.n_cells();
    if hs.len() == n {
        return Ok(m1.matvec(hs));
    }
    if hs.len() == nc {
        return Ok(assemble_volume_source_hp(mixed, dof_map, order, hs));
    }
    if hs.len() == nv {
        // Vertex hat functions match P1 nodal basis exactly and higher bubbles vanish at vertices.
        let mut q_hp = vec![0.0; n];
        q_hp[..nv].copy_from_slice(hs);
        return Ok(m1.matvec(&q_hp));
    }
    let p2_dm = MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Serendipity);
    if hs.len() == p2_dm.n_dofs {
        let stride = mixed.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        let mut cv = vec![0.0; nc * stride];
        for c in 0..nc {
            for (a, &gd) in p2_dm.cell_dofs(c).iter().enumerate() {
                cv[c * stride + a] = hs[gd];
            }
        }
        return assemble_imported_cell_source_hp(mixed, dof_map, order, &cv);
    }
    Err(format!(
        "imported 'heat_source' length {} does not match hp DOFs ({n}), P2 DOFs ({}), vertices ({nv}), or cells ({nc})",
        hs.len(),
        p2_dm.n_dofs
    ))
}

fn make_hp_modal_data(order: u8, name: &str, unit: &str, sols: Vec<Vec<f64>>) -> HpModalData {
    HpModalData {
        space: HpFieldSpace::H1,
        order,
        n_comp: 1,
        cell_orders: Vec::new(),
        vkey: Vec::new(),
        solutions: sols
            .into_iter()
            .map(|re| HpModalSolution { names: vec![name.into()], unit: unit.into(), re, im: Vec::new() })
            .collect(),
    }
}

fn note_direct_if_iterative(solver: LinearSolver, log: &mut Vec<String>) {
    if solver == LinearSolver::Iterative {
        log.push("high-order 3D dfs uses direct sparse Cholesky factorization (direct_chol)".into());
    }
}

// ------------------------------------------------------------------ A. Electrostatics

/// High-order (`p = 3..=8`) 3D electrostatics solver on [`MixedDiscretisation`] (`Tet`/`Prism`/`Hex`),
/// supporting scalar/anisotropic permittivity, volumetric/surface charge, multi-terminal Maxwell
/// capacitance extraction, and AC dielectric loss.
pub fn solve_electrostatics_hp(
    _raw: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
) -> Result<SolveResult, String> {
    if !matches!(spec.study, Study::Electrostatic) {
        return Err("solve_electrostatics_hp requires Study::Electrostatic".into());
    }
    if mixed.dim != 3 {
        return Err(format!("solve_electrostatics_hp requires a 3D mesh, got {}D", mixed.dim));
    }
    let t0 = Instant::now();
    let order = spec.order as u8;
    validate_curved_tets_mixed(mixed)?;
    check_bcs_active_mixed(mixed, &spec.bcs, &[])?;

    let dof_map = HpDofMap::uniform(mixed, HpSpace::H1, order);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let eps_r = cell_values_mixed(&spec.materials, mixed, "eps_r", Some(1.0))?;
    let rho = cell_values_mixed(&spec.materials, mixed, "rho_v", Some(0.0))?;
    let eps_abs_tensor: Vec<M3> = if spec.materials.has_tensor(TensorKind::Permittivity) {
        let mut tr =
            plane_tensors_mixed(mixed, cell_tensor_mixed(&spec.materials, mixed, TensorKind::Permittivity, Some(1.0))?);
        for m in &mut tr {
            for r in m.iter_mut() {
                for x in r.iter_mut() {
                    *x *= EPS0;
                }
            }
        }
        tr
    } else {
        eps_r
            .iter()
            .map(|&er| {
                let e = EPS0 * er;
                [[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e]]
            })
            .collect()
    };

    let zeros = vec![0.0; nc];
    let (k, _) = assemble_h1_scalar_aniso(mixed, &dof_map, &eps_abs_tensor, &zeros);
    let mut f = if rho.iter().any(|&r| r != 0.0) {
        assemble_volume_source_hp(mixed, &dof_map, order, &rho)
    } else {
        vec![0.0; n]
    };

    let facet_maps = FacetParentMaps::build(mixed);
    let mut volt: BTreeMap<i32, f64> = BTreeMap::new();
    let mut terminals: Vec<(String, Vec<i32>)> = Vec::new();

    for bc in &spec.bcs {
        if let BcKind::Terminal(name) = &bc.kind {
            let name = name.trim();
            if name.is_empty() {
                return Err("terminal condition requires a non-empty 'name'".into());
            }
            if let Some((_, labs)) = terminals.iter_mut().find(|(nm, _)| nm == name) {
                for &l in &bc.labels {
                    if !labs.contains(&l) {
                        labs.push(l);
                    }
                }
            } else {
                terminals.push((name.to_string(), bc.labels.clone()));
            }
        }
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Potential(v) => {
                    volt.insert(lab, *v);
                }
                BcKind::Ground => {
                    volt.insert(lab, 0.0);
                }
                BcKind::Terminal(name) => {
                    if name.trim().is_empty() {
                        return Err("terminal condition requires a non-empty 'name'".into());
                    }
                    volt.entry(lab).or_insert(0.0);
                }
                BcKind::SurfaceCharge(s) => {
                    add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, *s, &mut f)?;
                }
                other => return Err(format!("'{}' is not an electrostatics boundary condition", other.name())),
            }
        }
    }

    if volt.is_empty() {
        return Err("electrostatics needs at least one potential, ground or terminal boundary".into());
    }

    let tls = build_tls_meta_mixed(mixed, spec);
    let sampler = P2ScalarPlotSampler::new(mixed, &dof_map, order);
    let mut log = Vec::new();
    note_direct_if_iterative(spec.solver, &mut log);

    let sample_electro = |v_hp: &[f64]| -> (Vec<Field>, Vec<CellField>) {
        let (v_p2, v_raw) = sampler.sample_scalar(&dof_map, v_hp);
        let (e_p2, e_raw) = sampler.sample_flux(mixed, &dof_map, v_hp, None, -1.0);
        let fields = vec![
            Field::scalar("V", "V", v_p2).with_sample_order(2),
            Field::vector("E", "V/m", &["x", "y", "z"], &e_p2).with_sample_order(2),
        ];
        let mut cell_fields = Vec::new();
        if spec.compute_cell_fields {
            sampler.push_scalar_cf(&mut cell_fields, "V", "V", v_raw);
            sampler.push_vector_cf(&mut cell_fields, "E", "V/m", e_raw);
        }
        (fields, cell_fields)
    };

    if terminals.is_empty() {
        let (fixed, vals) = dirichlet_constraints_hp(mixed, &dof_map, &volt);
        let (v_hp, chk, n_free) = solve_spd_direct_checked(&k, &f, &fixed, &vals)?;
        let mut diag = DfsDiag::new(chk.solver_kind);
        diag.absorb_direct(&chk);
        log.push(format!(
            "direct Cholesky ({n_free} free hp H1 p={order} dofs, eps_alg = {:.2e})",
            chk.algebraic_residual
        ));
        let (fields, cell_fields) = sample_electro(&v_hp);
        let en = norm_of(&components(&fields[1].values, 3));
        let kv = k.matvec(&v_hp);
        let w = 0.5 * v_hp.iter().zip(&kv).map(|(a, b)| a * b).sum::<f64>();
        let (vmin, vmax) = minmax(&fields[0].values);
        let mut scalars = vec![
            ("stored energy W_e (J; per metre in 2D)".to_string(), Scalar::Num(w)),
            ("max |E| (V/m)".into(), Scalar::Num(minmax(&en).1)),
            ("V min (V)".into(), Scalar::Num(vmin)),
            ("V max (V)".into(), Scalar::Num(vmax)),
        ];
        let mut dv: Vec<f64> = volt.values().map(|x| (x * 1e12).round() / 1e12).collect();
        dv.sort_by(|a, b| a.partial_cmp(b).unwrap());
        dv.dedup();
        if dv.len() == 2 {
            scalars.push((
                "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)".into(),
                Scalar::Num(2.0 * w / (dv[1] - dv[0]).powi(2)),
            ));
        }
        scalars.push(tls.scalar());
        maybe_warn_uncertified_spatial_discretization(spec, 3, !tls.sheet_labels.is_empty(), &mut diag);
        let (diagnostics, error_budget) = diag.finish();
        let hp_data = make_hp_modal_data(order, "V", "V", vec![v_hp]);
        return Ok(SolveResult {
            physics: "dfs".into(),
            study: spec.study.kind().into(),
            order,
            dim: 3,
            solutions: vec![Solution { label: "stationary".into(), fields, cell_fields, ..Default::default() }],
            scalars,
            mode_scalars: Vec::new(),
            log,
            seconds: t0.elapsed().as_secs_f64(),
            dofs: n,
            diagnostics: Some(diagnostics),
            error_budget: Some(error_budget),
            extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
        });
    }

    // Multi-terminal Maxwell capacitance matrix extraction:
    let n_term = terminals.len();
    let nv = dof_map.n_vertices;
    let term_dofs: Vec<BTreeSet<usize>> =
        terminals.iter().map(|(_, labs)| dof_map.boundary_dofs(mixed, labs).into_iter().collect()).collect();
    // In hierarchical H1, the unit constant function on terminal i has coefficient 1 on vertex
    // DOFs and 0 on higher-order edge/face bubble DOFs.
    let term_vertex_dofs: Vec<BTreeSet<usize>> =
        term_dofs.iter().map(|td| td.iter().copied().filter(|&d| d < nv).collect()).collect();
    let mut bg_labels = Vec::new();
    for bc in &spec.bcs {
        if matches!(bc.kind, BcKind::Ground | BcKind::Potential(_)) {
            for &l in &bc.labels {
                if !bg_labels.contains(&l) {
                    bg_labels.push(l);
                }
            }
        }
    }
    let bg_dofs: BTreeSet<usize> = dof_map.boundary_dofs(mixed, &bg_labels).into_iter().collect();
    if n_term == 1 && bg_dofs.is_empty() {
        return Err(
            "electrostatics with a single terminal needs at least one ground or potential reference boundary".into()
        );
    }

    let mut all_fixed_set = bg_dofs.clone();
    for td in &term_dofs {
        all_fixed_set.extend(td.iter().copied());
    }
    let fixed: Vec<usize> = all_fixed_set.into_iter().collect();
    let free = free_dofs(n, &fixed);
    let n_free = free.len();

    let vals_list: Vec<Vec<f64>> = (0..n_term)
        .map(|j| {
            fixed
                .iter()
                .map(|&d| if term_dofs[j].contains(&d) && !bg_dofs.contains(&d) && d < nv { 1.0 } else { 0.0 })
                .collect()
        })
        .collect();

    let mut v_all = vec![vec![0.0; n]; n_term];
    for j in 0..n_term {
        for (&d, &val) in fixed.iter().zip(&vals_list[j]) {
            v_all[j][d] = val;
        }
    }
    let mut diag = DfsDiag::new("direct_chol");
    if n_free == 0 {
        log.push(format!("0 free dofs: {n_term} terminal right-hand side(s) determined by boundary constraints"));
    } else {
        let kff = k.submatrix(&free, &free);
        let kfx = k.submatrix(&free, &fixed);
        let rhs_list: Vec<Vec<f64>> = vals_list
            .iter()
            .map(|vals| {
                let kx = kfx.matvec(vals);
                free.iter().enumerate().map(|(a, &i)| f[i] - kx[a]).collect()
            })
            .collect();
        let solver = DirectSolver::new(&kff, true)?;
        let (sols, chk) = solver.try_solve_many_checked(&kff, &rhs_list)?;
        diag.absorb_direct(&chk);
        log.push(format!(
            "direct Cholesky: 1 factorization ({n_free} free hp H1 p={order} dofs) served {n_term} terminal right-hand side(s)"
        ));
        for j in 0..n_term {
            for (a, &i) in free.iter().enumerate() {
                v_all[j][i] = sols[j][a];
            }
        }
    }

    let kv_all: Vec<Vec<f64>> = v_all.iter().map(|v| k.matvec(v)).collect();
    let mut c_raw = vec![vec![0.0; n_term]; n_term];
    for i in 0..n_term {
        for j in 0..n_term {
            c_raw[i][j] = femcore::linalg::vecops::dotu(&v_all[i], &kv_all[j]);
        }
    }
    let raw_asym = if n_term <= 1 {
        0.0
    } else {
        let mut diff_sq = 0.0;
        let mut norm_sq = 0.0;
        for i in 0..n_term {
            for j in 0..n_term {
                let d = c_raw[i][j] - c_raw[j][i];
                diff_sq += d * d;
                norm_sq += c_raw[i][j] * c_raw[i][j];
            }
        }
        if norm_sq > 0.0 {
            (diff_sq / norm_sq).sqrt()
        } else {
            0.0
        }
    };
    let mut maxwell_matrix_f = vec![vec![0.0; n_term]; n_term];
    for i in 0..n_term {
        for j in i..n_term {
            let sym = 0.5 * (c_raw[i][j] + c_raw[j][i]);
            maxwell_matrix_f[i][j] = sym;
            maxwell_matrix_f[j][i] = sym;
        }
    }

    let freq_opt = (spec.freq > 0.0).then_some(spec.freq);
    let omega = freq_opt.map_or(0.0, |fr| 2.0 * PI * fr);
    let (max_tan_delta_eff, cond_coeff_opt, loss_tensors_opt) = eval_cell_loss_params(spec, &mixed.cell_labels, omega);
    let k_cond_opt = if let Some(cond_coeff) = cond_coeff_opt {
        Some(assemble_h1_scalar(mixed, &dof_map, &cond_coeff, &zeros).0)
    } else {
        loss_tensors_opt.map(|loss_tensors| assemble_h1_scalar_aniso(mixed, &dof_map, &loss_tensors, &zeros).0)
    };
    let ac =
        compute_ac_loss_from_matrix(freq_opt, k_cond_opt, max_tan_delta_eff, &k, &free, &v_all, &maxwell_matrix_f)?;
    maxwell_matrix_f = ac.corrected_maxwell_matrix_f;
    if ac.conductance_matrix_s.is_some() || ac.q_dielectric_matrix.is_some() {
        log.push(format!(
            "ac_loss: evaluated dielectric conductance/Q matrices (freq = {:.3e} Hz, max tan_delta_eff = {:.3e}{})",
            spec.freq,
            ac.max_tan_delta_eff,
            if ac.delta_c_second_order_f.is_some() { ", applied complex Schur Delta C" } else { "" }
        ));
    }

    let mut mutual_matrix_f = vec![vec![0.0; n_term]; n_term];
    for i in 0..n_term {
        let mut sum_row = 0.0;
        for col in 0..n_term {
            sum_row += maxwell_matrix_f[i][col];
            if i != col {
                mutual_matrix_f[i][col] = -maxwell_matrix_f[i][col];
            }
        }
        mutual_matrix_f[i][i] = sum_row;
    }

    let ec_matrix_hz = invert_spd_ec_matrix(&maxwell_matrix_f)?;

    let mut solutions = Vec::with_capacity(n_term);
    let mut scalars = Vec::new();
    for j in 0..n_term {
        let (fields, cell_fields) = sample_electro(&v_all[j]);
        if j == 0 {
            let en = norm_of(&components(&fields[1].values, 3));
            let w = 0.5 * maxwell_matrix_f[0][0];
            let (vmin, vmax) = minmax(&fields[0].values);
            scalars.push(("stored energy W_e (J; per metre in 2D)".to_string(), Scalar::Num(w)));
            scalars.push(("max |E| (V/m)".into(), Scalar::Num(minmax(&en).1)));
            scalars.push(("V min (V)".into(), Scalar::Num(vmin)));
            scalars.push(("V max (V)".into(), Scalar::Num(vmax)));
            if n_term == 1 {
                scalars.push((
                    "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)".into(),
                    Scalar::Num(maxwell_matrix_f[0][0]),
                ));
            }
        }
        solutions.push(Solution {
            label: format!("terminal {}", terminals[j].0),
            fields,
            cell_fields,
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

    append_terminal_charge_scalars(&mut scalars, &terminals, &term_vertex_dofs, &bg_dofs, &kv_all[0], &f);
    scalars.push(("maxwell_raw_asymmetry_rel".into(), Scalar::Num(raw_asym)));
    let cap_data = CapacitanceMatrixData {
        terminals: terminals.into_iter().map(|(nm, _)| nm).collect(),
        maxwell_matrix_f,
        mutual_matrix_f,
        ec_matrix_hz,
        conductance_matrix_s: ac.conductance_matrix_s,
        q_dielectric_matrix: ac.q_dielectric_matrix,
        ..Default::default()
    };
    scalars.push(cap_data.scalar());
    scalars.push(tls.scalar());
    maybe_warn_uncertified_spatial_discretization(spec, 3, !tls.sheet_labels.is_empty(), &mut diag);
    let (diagnostics, error_budget) = diag.finish();
    let hp_data = make_hp_modal_data(order, "V", "V", v_all);

    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order,
        dim: 3,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
    })
}

// ------------------------------------------------------------------ B. Stationary Heat Transfer

/// High-order (`p = 3..=8`) 3D linear stationary heat transfer solver on [`MixedDiscretisation`]
/// (`Tet`/`Prism`/`Hex`), supporting anisotropic conductivity `k`, volumetric/imported heat sources,
/// Pennes bioheat perfusion `w_b (T - T_blood)`, heat flux, convection, and fixed temperatures.
pub fn solve_heat_stationary_hp(
    _raw: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
) -> Result<SolveResult, String> {
    if !matches!(spec.study, Study::HeatStationary) {
        return Err("solve_heat_stationary_hp requires Study::HeatStationary".into());
    }
    if mixed.dim != 3 {
        return Err(format!("solve_heat_stationary_hp requires a 3D mesh, got {}D", mixed.dim));
    }
    let t0 = Instant::now();
    let order = spec.order as u8;
    validate_curved_tets_mixed(mixed)?;
    check_bcs_active_mixed(mixed, &spec.bcs, &[])?;

    let dof_map = HpDofMap::uniform(mixed, HpSpace::H1, order);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let ktensor =
        plane_tensors_mixed(mixed, cell_tensor_mixed(&spec.materials, mixed, TensorKind::Conductivity, None)?);
    for (c, kt) in ktensor.iter().enumerate() {
        if (0..3).any(|i| !kt[i][i].is_finite() || kt[i][i] <= 0.0) {
            return Err(format!(
                "domain {} thermal conductivity 'k' must be positive (got {:?})",
                mixed.cell_labels[c], kt[0][0]
            ));
        }
    }
    let (wb, wb_tb, has_perfusion) = resolve_cell_perfusion(&mixed.cell_labels, spec)?;
    let need_m1 = spec.heat_source.is_some() || !spec.heat_source_extra.is_empty();
    let m_coeff = if has_perfusion {
        wb.clone()
    } else if need_m1 {
        vec![1.0; nc]
    } else {
        vec![0.0; nc]
    };

    let (mut k, m_aux) = assemble_h1_scalar_aniso(mixed, &dof_map, &ktensor, &m_coeff);
    if has_perfusion {
        k = k.add_scaled(&m_aux, 1.0);
    }

    let q = cell_values_mixed(&spec.materials, mixed, "Q", Some(0.0))?;
    let mut f =
        if q.iter().any(|&x| x != 0.0) { assemble_volume_source_hp(mixed, &dof_map, order, &q) } else { vec![0.0; n] };
    if has_perfusion && wb_tb.iter().any(|&v| v != 0.0) {
        let fp = assemble_volume_source_hp(mixed, &dof_map, order, &wb_tb);
        for (fi, &pi) in f.iter_mut().zip(&fp) {
            *fi += pi;
        }
    }
    if let Some(ref cv) = spec.heat_source_cell_nodes {
        let f_imp = assemble_imported_cell_source_hp(mixed, &dof_map, order, cv)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi;
        }
    }
    if need_m1 {
        let m1_owned;
        let m1: &Csr = if !has_perfusion {
            &m_aux
        } else {
            m1_owned = femcore::hp::assemble::assemble_h1_scalar_mass(mixed, &dof_map, &vec![1.0; nc]);
            &m1_owned
        };
        if let Some(ref hs) = spec.heat_source {
            let f_imp = assemble_imported_nodal_source_hp(mixed, &dof_map, order, m1, hs)?;
            for (fi, &bi) in f.iter_mut().zip(&f_imp) {
                *fi += bi;
            }
        }
        for (hs, scale) in &spec.heat_source_extra {
            let f_imp = assemble_imported_nodal_source_hp(mixed, &dof_map, order, m1, hs)?;
            for (fi, &bi) in f.iter_mut().zip(&f_imp) {
                *fi += bi * *scale;
            }
        }
    }

    let facet_maps = FacetParentMaps::build(mixed);
    let mut tfix: BTreeMap<i32, f64> = BTreeMap::new();
    let mut flux_by_label: BTreeMap<i32, f64> = BTreeMap::new();
    let mut has_convection = false;
    for bc in &spec.bcs {
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Temperature(t) => {
                    tfix.insert(lab, *t);
                }
                BcKind::Flux(q0) => {
                    add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, *q0, &mut f)?;
                    let p_lab = integrate_boundary_scalar_hp(mixed, order, &facet_maps, lab, *q0)?;
                    *flux_by_label.entry(lab).or_insert(0.0) += p_lab;
                }
                BcKind::Convection { h, text } => {
                    has_convection |= *h != 0.0;
                    if *h != 0.0 {
                        let k_c = assemble_boundary_mass_hp(mixed, &dof_map, order, &facet_maps, lab, *h)?;
                        k = k.add_scaled(&k_c, 1.0);
                        add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, h * text, &mut f)?;
                    }
                }
                other => return Err(format!("'{}' is not a heat-transfer boundary condition", other.name())),
            }
        }
    }

    let (fixed, vals) = dirichlet_constraints_hp(mixed, &dof_map, &tfix);
    if fixed.is_empty() && !has_convection && !has_perfusion {
        return Err(
            "heat transfer needs a fixed-temperature, convection, or radiation boundary (or nonzero perfusion w_b; an all-insulated body with w_b = 0 has no unique solution)".into(),
        );
    }

    let mut log = Vec::new();
    note_direct_if_iterative(spec.solver, &mut log);
    let (t_hp, chk, n_free) = solve_spd_direct_checked(&k, &f, &fixed, &vals)?;
    let mut diag = DfsDiag::new(chk.solver_kind);
    diag.absorb_direct(&chk);
    log.push(format!("direct Cholesky ({n_free} free hp H1 p={order} dofs, eps_alg = {:.2e})", chk.algebraic_residual));
    let (diagnostics, error_budget) = diag.finish();

    let sampler = P2ScalarPlotSampler::new(mixed, &dof_map, order);
    let (t_p2, t_raw) = sampler.sample_scalar(&dof_map, &t_hp);
    let (q_p2, q_raw) = sampler.sample_flux(mixed, &dof_map, &t_hp, Some(&ktensor), -1.0);
    let (t_min, t_max) = minmax(&t_p2);

    let fields = vec![
        Field::scalar("T", "K", t_p2).with_sample_order(2),
        Field::vector("q", "W/m^2", &["x", "y", "z"], &q_p2).with_sample_order(2),
    ];
    let mut cell_fields = Vec::new();
    if spec.compute_cell_fields {
        sampler.push_scalar_cf(&mut cell_fields, "T", "K", t_raw);
        sampler.push_vector_cf(&mut cell_fields, "q", "W/m^2", q_raw);
    }
    let mut scalars = vec![("T min (K)".into(), Scalar::Num(t_min)), ("T max (K)".into(), Scalar::Num(t_max))];
    push_flux_power_map(&mut scalars, flux_by_label);
    let hp_data = make_hp_modal_data(order, "T", "K", vec![t_hp]);

    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order,
        dim: 3,
        solutions: vec![Solution { label: "stationary".into(), fields, cell_fields, ..Default::default() }],
        scalars,
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
    })
}

// ------------------------------------------------------------------ C. Steady Conduction

/// High-order (`p = 3..=8`) 3D steady Ohmic conduction solver on [`MixedDiscretisation`]
/// (`Tet`/`Prism`/`Hex`) with exact degree-`p` Joule heating power and L²-projected `Q_joule`.
pub fn solve_conduction_hp(_raw: &Mesh, mixed: &MixedDiscretisation, spec: &Problem) -> Result<SolveResult, String> {
    if !matches!(spec.study, Study::Conduction) {
        return Err("solve_conduction_hp requires Study::Conduction".into());
    }
    if mixed.dim != 3 {
        return Err(format!("solve_conduction_hp requires a 3D mesh, got {}D", mixed.dim));
    }
    let t0 = Instant::now();
    let order = spec.order as u8;
    validate_curved_tets_mixed(mixed)?;
    check_bcs_active_mixed(mixed, &spec.bcs, &[])?;

    let dof_map = HpDofMap::uniform(mixed, HpSpace::H1, order);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let base_sigma = cell_sigma_tensors_mixed(mixed, &spec.materials)?;
    let ones = vec![1.0; nc];
    let (k, m1) = assemble_h1_scalar_aniso(mixed, &dof_map, &base_sigma, &ones);

    let facet_maps = FacetParentMaps::build(mixed);
    let mut f = vec![0.0; n];
    let mut vfix: BTreeMap<i32, f64> = BTreeMap::new();
    for bc in &spec.bcs {
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Voltage(v) | BcKind::Potential(v) => {
                    vfix.insert(lab, *v);
                }
                BcKind::Ground => {
                    vfix.insert(lab, 0.0);
                }
                BcKind::CurrentDensity(jn) => {
                    add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, *jn, &mut f)?;
                }
                other => return Err(format!("'{}' is not a steady-conduction boundary condition", other.name())),
            }
        }
    }
    let (fixed, vals) = dirichlet_constraints_hp(mixed, &dof_map, &vfix);
    if fixed.is_empty() {
        return Err("steady conduction needs at least one fixed-voltage or ground boundary".into());
    }
    let free = free_dofs(n, &fixed);
    let diag_k = k.diagonal();
    if free.iter().any(|&i| diag_k[i] <= 0.0) {
        return Err(
            "steady conduction has zero-conductivity free degrees of freedom; assign positive electrical conductivity 'sigma' (> 0 S/m) on conducting regions".into(),
        );
    }

    let mut log = Vec::new();
    note_direct_if_iterative(spec.solver, &mut log);
    let (v_hp, chk, n_free) = solve_spd_direct_checked(&k, &f, &fixed, &vals)?;
    let mut diag = DfsDiag::new(chk.solver_kind);
    diag.absorb_direct(&chk);
    log.push(format!("direct Cholesky ({n_free} free hp H1 p={order} dofs, eps_alg = {:.2e})", chk.algebraic_residual));
    let (diagnostics, error_budget) = diag.finish();

    // Exact degree-p Joule power P_joule = \int (grad V)^T sigma (grad V) dx and L^2 projection onto H^1_p.
    let mut b_hp = vec![0.0; n];
    let mut p_joule = 0.0_f64;
    {
        let mut cache: HashMap<(OrientKey, usize), VolQuadTable> = HashMap::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let ord = CellOrders::uniform(order);
        for c in 0..nc {
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let q_deg = if iso.curved {
                (3 * order as usize + iso.geom_order().min(4) + 2).min(24)
            } else {
                (3 * order as usize).min(24)
            };
            let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
            let tbl =
                cache.entry(key).or_insert_with(|| VolQuadTable::compute(ct, &ord, &key.0.orientation(), q_deg, true));
            let dofs = dof_map.cell_dofs(c);
            let sig = &base_sigma[c];
            for (q, (xi, &wq)) in tbl.pts.iter().zip(&tbl.w).enumerate() {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                let s = q * tbl.nloc;
                let v_row = &tbl.vals[s..s + tbl.nloc];
                let g_row = &tbl.grads[s..s + tbl.nloc];
                let mut g_ref = [0.0_f64; 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let va = v_hp[gd];
                    let ga = g_row[a];
                    g_ref[0] += va * ga[0];
                    g_ref[1] += va * ga[1];
                    g_ref[2] += va * ga[2];
                }
                let gv = jg.map_grad(g_ref);
                let mut q_dens = 0.0_f64;
                for i in 0..3 {
                    q_dens += gv[i] * (sig[i][0] * gv[0] + sig[i][1] * gv[1] + sig[i][2] * gv[2]);
                }
                q_dens = q_dens.max(0.0);
                let dw = wq * jg.det.abs();
                p_joule += dw * q_dens;
                let dw_q = dw * q_dens;
                for (a, &gd) in dofs.iter().enumerate() {
                    b_hp[gd] += dw_q * v_row[a];
                }
            }
        }
    }
    let m1_solver = DirectSolver::new(&m1, true)?;
    let (q_hp, chk_m) = m1_solver.try_solve_checked(&m1, &b_hp)?;
    if !chk_m.algebraic_residual.is_finite() || chk_m.algebraic_residual > 1e-3 {
        return Err(format!(
            "hp conduction mass-projection solve backward residual too large: {:.3e}",
            chk_m.algebraic_residual
        ));
    }

    let sampler = P2ScalarPlotSampler::new(mixed, &dof_map, order);
    let (v_p2, v_raw) = sampler.sample_scalar(&dof_map, &v_hp);
    let (q_p2, q_raw) = sampler.sample_scalar(&dof_map, &q_hp);
    let (e_p2, e_raw) = sampler.sample_flux(mixed, &dof_map, &v_hp, None, -1.0);
    let (j_p2, j_raw) = sampler.sample_flux(mixed, &dof_map, &v_hp, Some(&base_sigma), -1.0);
    let (v_min, v_max) = minmax(&v_p2);

    let fields = vec![
        Field::scalar("V", "V", v_p2).with_sample_order(2),
        Field::vector("E", "V/m", &["x", "y", "z"], &e_p2).with_sample_order(2),
        Field::vector("J", "A/m^2", &["x", "y", "z"], &j_p2).with_sample_order(2),
        Field::scalar("Q_joule", "W/m^3", q_p2).with_sample_order(2),
    ];
    let mut cell_fields = Vec::new();
    if spec.compute_cell_fields {
        sampler.push_scalar_cf(&mut cell_fields, "V", "V", v_raw);
        sampler.push_vector_cf(&mut cell_fields, "E", "V/m", e_raw);
        sampler.push_vector_cf(&mut cell_fields, "J", "A/m^2", j_raw);
        sampler.push_scalar_cf(&mut cell_fields, "Q_joule", "W/m^3", q_raw);
    }
    let hp_data = make_hp_modal_data(order, "V", "V", vec![v_hp]);

    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order,
        dim: 3,
        solutions: vec![Solution { label: spec.study.kind().into(), fields, cell_fields, ..Default::default() }],
        scalars: vec![
            ("V min (V)".into(), Scalar::Num(v_min)),
            ("V max (V)".into(), Scalar::Num(v_max)),
            ("P_joule (W)".into(), Scalar::Num(p_joule)),
        ],
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
    })
}

// ------------------------------------------------------------------ D. Sensitivity Assembly Helpers

pub(crate) struct ElectroHpAssembly {
    pub dof_map: HpDofMap,
    pub k: Csr,
    pub f: Vec<f64>,
    pub fixed: Vec<usize>,
    pub vals: Vec<f64>,
    pub volt: BTreeMap<i32, f64>,
}

pub(crate) fn assemble_electrostatics_hp_for_sens(
    mixed: &MixedDiscretisation,
    spec: &Problem,
    eps_override: Option<&[(usize, f64)]>,
    rho_override: Option<&[(usize, f64)]>,
) -> Result<ElectroHpAssembly, String> {
    let order = spec.order as u8;
    validate_curved_tets_mixed(mixed)?;
    check_bcs_active_mixed(mixed, &spec.bcs, &[])?;

    let dof_map = HpDofMap::uniform(mixed, HpSpace::H1, order);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let eps_r = cell_values_mixed(&spec.materials, mixed, "eps_r", Some(1.0))?;
    let mut rho = cell_values_mixed(&spec.materials, mixed, "rho_v", Some(0.0))?;
    let mut eps_abs_tensor: Vec<M3> = if spec.materials.has_tensor(TensorKind::Permittivity) {
        let mut tr =
            plane_tensors_mixed(mixed, cell_tensor_mixed(&spec.materials, mixed, TensorKind::Permittivity, Some(1.0))?);
        for m in &mut tr {
            for r in m.iter_mut() {
                for x in r.iter_mut() {
                    *x *= EPS0;
                }
            }
        }
        tr
    } else {
        eps_r
            .iter()
            .map(|&er| {
                let e = EPS0 * er;
                [[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e]]
            })
            .collect()
    };
    if let Some(ov) = eps_override {
        for &(c, eps_val) in ov {
            let e = EPS0 * eps_val;
            eps_abs_tensor[c] = [[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e]];
        }
    }
    if let Some(ov) = rho_override {
        for &(c, rho_val) in ov {
            rho[c] = rho_val;
        }
    }

    let zeros = vec![0.0; nc];
    let (k, _) = assemble_h1_scalar_aniso(mixed, &dof_map, &eps_abs_tensor, &zeros);
    let mut f = if rho.iter().any(|&r| r != 0.0) {
        assemble_volume_source_hp(mixed, &dof_map, order, &rho)
    } else {
        vec![0.0; n]
    };

    let facet_maps = FacetParentMaps::build(mixed);
    let mut volt: BTreeMap<i32, f64> = BTreeMap::new();
    for bc in &spec.bcs {
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Potential(v) => {
                    volt.insert(lab, *v);
                }
                BcKind::Ground => {
                    volt.insert(lab, 0.0);
                }
                BcKind::Terminal(name) => {
                    if name.trim().is_empty() {
                        return Err("terminal condition requires a non-empty 'name'".into());
                    }
                    volt.entry(lab).or_insert(0.0);
                }
                BcKind::SurfaceCharge(s) => {
                    add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, *s, &mut f)?;
                }
                other => return Err(format!("'{}' is not an electrostatics boundary condition", other.name())),
            }
        }
    }
    if volt.is_empty() {
        return Err("electrostatics needs at least one potential, ground or terminal boundary".into());
    }
    let (fixed, vals) = dirichlet_constraints_hp(mixed, &dof_map, &volt);
    Ok(ElectroHpAssembly { dof_map, k, f, fixed, vals, volt })
}

pub(crate) struct HeatHpAssembly {
    pub dof_map: HpDofMap,
    pub k: Csr,
    pub f: Vec<f64>,
    pub fixed: Vec<usize>,
    pub vals: Vec<f64>,
}

pub(crate) fn assemble_heat_hp_for_sens(
    mixed: &MixedDiscretisation,
    spec: &Problem,
    k_override: Option<&[(usize, f64)]>,
    q_override: Option<&[(usize, f64)]>,
) -> Result<HeatHpAssembly, String> {
    let order = spec.order as u8;
    validate_curved_tets_mixed(mixed)?;
    check_bcs_active_mixed(mixed, &spec.bcs, &[])?;

    let dof_map = HpDofMap::uniform(mixed, HpSpace::H1, order);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let mut ktensor =
        plane_tensors_mixed(mixed, cell_tensor_mixed(&spec.materials, mixed, TensorKind::Conductivity, None)?);
    if let Some(ov) = k_override {
        for &(c, kval) in ov {
            ktensor[c] = [[kval, 0.0, 0.0], [0.0, kval, 0.0], [0.0, 0.0, kval]];
        }
    }
    for (c, kt) in ktensor.iter().enumerate() {
        if (0..3).any(|i| !kt[i][i].is_finite() || kt[i][i] <= 0.0) {
            return Err(format!(
                "domain {} thermal conductivity 'k' must be positive (got {:?})",
                mixed.cell_labels[c], kt[0][0]
            ));
        }
    }
    let (wb, wb_tb, has_perfusion) = resolve_cell_perfusion(&mixed.cell_labels, spec)?;
    let need_m1 = spec.heat_source.is_some() || !spec.heat_source_extra.is_empty();
    let m_coeff = if has_perfusion {
        wb.clone()
    } else if need_m1 {
        vec![1.0; nc]
    } else {
        vec![0.0; nc]
    };

    let (mut k, m_aux) = assemble_h1_scalar_aniso(mixed, &dof_map, &ktensor, &m_coeff);
    if has_perfusion {
        k = k.add_scaled(&m_aux, 1.0);
    }

    let mut q = cell_values_mixed(&spec.materials, mixed, "Q", Some(0.0))?;
    if let Some(ov) = q_override {
        for &(c, qval) in ov {
            q[c] = qval;
        }
    }
    let mut f =
        if q.iter().any(|&x| x != 0.0) { assemble_volume_source_hp(mixed, &dof_map, order, &q) } else { vec![0.0; n] };
    if has_perfusion && wb_tb.iter().any(|&v| v != 0.0) {
        let fp = assemble_volume_source_hp(mixed, &dof_map, order, &wb_tb);
        for (fi, &pi) in f.iter_mut().zip(&fp) {
            *fi += pi;
        }
    }
    if let Some(ref cv) = spec.heat_source_cell_nodes {
        let f_imp = assemble_imported_cell_source_hp(mixed, &dof_map, order, cv)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi;
        }
    }
    if need_m1 {
        let m1_owned;
        let m1: &Csr = if !has_perfusion {
            &m_aux
        } else {
            m1_owned = femcore::hp::assemble::assemble_h1_scalar_mass(mixed, &dof_map, &vec![1.0; nc]);
            &m1_owned
        };
        if let Some(ref hs) = spec.heat_source {
            let f_imp = assemble_imported_nodal_source_hp(mixed, &dof_map, order, m1, hs)?;
            for (fi, &bi) in f.iter_mut().zip(&f_imp) {
                *fi += bi;
            }
        }
        for (hs, scale) in &spec.heat_source_extra {
            let f_imp = assemble_imported_nodal_source_hp(mixed, &dof_map, order, m1, hs)?;
            for (fi, &bi) in f.iter_mut().zip(&f_imp) {
                *fi += bi * *scale;
            }
        }
    }

    let facet_maps = FacetParentMaps::build(mixed);
    let mut tfix: BTreeMap<i32, f64> = BTreeMap::new();
    let mut has_convection = false;
    for bc in &spec.bcs {
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Temperature(t) => {
                    tfix.insert(lab, *t);
                }
                BcKind::Flux(q0) => {
                    add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, *q0, &mut f)?;
                }
                BcKind::Convection { h, text } => {
                    has_convection |= *h != 0.0;
                    if *h != 0.0 {
                        let k_c = assemble_boundary_mass_hp(mixed, &dof_map, order, &facet_maps, lab, *h)?;
                        k = k.add_scaled(&k_c, 1.0);
                        add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, h * text, &mut f)?;
                    }
                }
                other => return Err(format!("'{}' is not a heat-transfer boundary condition", other.name())),
            }
        }
    }

    let (fixed, vals) = dirichlet_constraints_hp(mixed, &dof_map, &tfix);
    if fixed.is_empty() && !has_convection && !has_perfusion {
        return Err(
            "heat transfer needs a fixed-temperature, convection, or radiation boundary (or nonzero perfusion w_b; an all-insulated body with w_b = 0 has no unique solution)".into(),
        );
    }
    Ok(HeatHpAssembly { dof_map, k, f, fixed, vals })
}

pub(crate) struct ConductionHpAssembly {
    pub dof_map: HpDofMap,
    pub k: Csr,
    pub f: Vec<f64>,
    pub fixed: Vec<usize>,
    pub vals: Vec<f64>,
}

pub(crate) fn assemble_conduction_hp_for_sens(
    mixed: &MixedDiscretisation,
    spec: &Problem,
    sigma_override: Option<&[(usize, f64)]>,
) -> Result<ConductionHpAssembly, String> {
    let order = spec.order as u8;
    validate_curved_tets_mixed(mixed)?;
    check_bcs_active_mixed(mixed, &spec.bcs, &[])?;

    let dof_map = HpDofMap::uniform(mixed, HpSpace::H1, order);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let mut base_sigma = cell_sigma_tensors_mixed(mixed, &spec.materials)?;
    if let Some(ov) = sigma_override {
        for &(c, sval) in ov {
            base_sigma[c] = femcore::material::iso_tensor(sval);
        }
    }
    let zeros = vec![0.0; nc];
    let (k, _) = assemble_h1_scalar_aniso(mixed, &dof_map, &base_sigma, &zeros);

    let facet_maps = FacetParentMaps::build(mixed);
    let mut f = vec![0.0; n];
    let mut vfix: BTreeMap<i32, f64> = BTreeMap::new();
    for bc in &spec.bcs {
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Voltage(v) | BcKind::Potential(v) => {
                    vfix.insert(lab, *v);
                }
                BcKind::Ground => {
                    vfix.insert(lab, 0.0);
                }
                BcKind::CurrentDensity(jn) => {
                    add_boundary_load_hp(mixed, &dof_map, order, &facet_maps, lab, *jn, &mut f)?;
                }
                other => return Err(format!("'{}' is not a steady-conduction boundary condition", other.name())),
            }
        }
    }
    let (fixed, vals) = dirichlet_constraints_hp(mixed, &dof_map, &vfix);
    if fixed.is_empty() {
        return Err("steady conduction needs at least one fixed-voltage or ground boundary".into());
    }
    let free = free_dofs(n, &fixed);
    let diag_k = k.diagonal();
    if free.iter().any(|&i| diag_k[i] <= 0.0) {
        return Err(
            "steady conduction has zero-conductivity free degrees of freedom; assign positive electrical conductivity 'sigma' (> 0 S/m) on conducting regions".into(),
        );
    }
    Ok(ConductionHpAssembly { dof_map, k, f, fixed, vals })
}

/// Evaluates `TargetTemperature` objective `(J, dJ/dT)` at `t_vec` on a native mixed 3D `hp` mesh.
pub(crate) fn eval_temperature_objective_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    t_vec: &[f64],
    cells: &[usize],
    target_k: Option<f64>,
    p_norm: Option<f64>,
) -> (f64, Vec<f64>) {
    let n = dof_map.n_dofs;
    let mut cache: HashMap<(OrientKey, usize), VolQuadTable> = HashMap::new();
    let (mut sn, mut sdn) = (Vec::new(), Vec::new());

    let mut v_dom = 0.0;
    for &c in cells {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let ord = dof_map.cell_orders(mixed, c);
        let q_deg = (2 * ord.cell as usize + iso.geom_order().min(4) + 4).clamp(6, 24);
        let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
        let tbl =
            cache.entry(key).or_insert_with(|| VolQuadTable::compute(ct, &ord, &key.0.orientation(), q_deg, false));
        for (xi, &wq) in tbl.pts.iter().zip(&tbl.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            v_dom += wq * jg.det.abs();
        }
    }
    let v_dom = v_dom.max(1e-30);
    let mut grad_t = vec![0.0; n];

    if let Some(t_ref) = target_k {
        let mut int_sq = 0.0;
        for &c in cells {
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let ord = dof_map.cell_orders(mixed, c);
            let q_deg = (2 * ord.cell as usize + iso.geom_order().min(4) + 4).clamp(6, 24);
            let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
            let tbl = &cache[&key];
            let dofs = dof_map.cell_dofs(c);
            for (q, (xi, &wq)) in tbl.pts.iter().zip(&tbl.w).enumerate() {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                let v_row = &tbl.vals[q * tbl.nloc..(q + 1) * tbl.nloc];
                let tq: f64 = dofs.iter().enumerate().map(|(a, &gd)| v_row[a] * t_vec[gd]).sum();
                let diff = tq - t_ref;
                let dw = wq * jg.det.abs();
                int_sq += dw * 0.5 * diff * diff;
                let sc = (dw / v_dom) * diff;
                for (a, &gd) in dofs.iter().enumerate() {
                    grad_t[gd] += sc * v_row[a];
                }
            }
        }
        (int_sq / v_dom, grad_t)
    } else if let Some(p) = p_norm {
        let t_scale = t_vec.iter().copied().map(f64::abs).fold(0.0f64, f64::max).max(1.0);
        let mut int_tp = 0.0;
        let mut raw_grad = vec![0.0; n];
        for &c in cells {
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let ord = dof_map.cell_orders(mixed, c);
            let q_deg = (2 * ord.cell as usize + iso.geom_order().min(4) + 4).clamp(6, 24);
            let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
            let tbl = &cache[&key];
            let dofs = dof_map.cell_dofs(c);
            for (q, (xi, &wq)) in tbl.pts.iter().zip(&tbl.w).enumerate() {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                let v_row = &tbl.vals[q * tbl.nloc..(q + 1) * tbl.nloc];
                let tq: f64 = dofs.iter().enumerate().map(|(a, &gd)| v_row[a] * t_vec[gd]).sum();
                let ts = (tq / t_scale).max(1e-30);
                let dw = wq * jg.det.abs() / v_dom;
                int_tp += dw * ts.powf(p);
                let sc = dw * (p * ts.powf(p - 1.0) / t_scale);
                for (a, &gd) in dofs.iter().enumerate() {
                    raw_grad[gd] += sc * v_row[a];
                }
            }
        }
        let mean_tp = int_tp.max(1e-300);
        let val = t_scale * mean_tp.powf(1.0 / p);
        let factor = t_scale * (1.0 / p) * mean_tp.powf(1.0 / p - 1.0);
        for (g, &rg) in grad_t.iter_mut().zip(&raw_grad) {
            *g = factor * rg;
        }
        (val, grad_t)
    } else {
        let mut int_t = 0.0;
        for &c in cells {
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let ord = dof_map.cell_orders(mixed, c);
            let q_deg = (2 * ord.cell as usize + iso.geom_order().min(4) + 4).clamp(6, 24);
            let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), q_deg);
            let tbl = &cache[&key];
            let dofs = dof_map.cell_dofs(c);
            for (q, (xi, &wq)) in tbl.pts.iter().zip(&tbl.w).enumerate() {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                let v_row = &tbl.vals[q * tbl.nloc..(q + 1) * tbl.nloc];
                let tq: f64 = dofs.iter().enumerate().map(|(a, &gd)| v_row[a] * t_vec[gd]).sum();
                let dw = wq * jg.det.abs() / v_dom;
                int_t += dw * tq;
                for (a, &gd) in dofs.iter().enumerate() {
                    grad_t[gd] += dw * v_row[a];
                }
            }
        }
        (int_t, grad_t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::Bc;
    use femcore::mesh::cells::CellMesh;
    use nyx_physics::{BcSpec, StudySpec};

    fn unit_cell_box(ct: CellType) -> (Mesh, MixedDiscretisation) {
        let mut cm = CellMesh::<3>::new();
        match ct {
            CellType::Hex => {
                cm.points = vec![
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [1.0, 1.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 1.0],
                    [1.0, 1.0, 1.0],
                    [0.0, 1.0, 1.0],
                ];
                cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
                cm.push_facet(&[0, 3, 7, 4], 1); // x=0
                cm.push_facet(&[1, 2, 6, 5], 2); // x=1
                cm.push_facet(&[0, 1, 5, 4], 3); // y=0
                cm.push_facet(&[3, 2, 6, 7], 4); // y=1
                cm.push_facet(&[0, 1, 2, 3], 5); // z=0
                cm.push_facet(&[4, 5, 6, 7], 6); // z=1
            }
            CellType::Prism => {
                cm.points = vec![
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [1.0, 1.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 1.0],
                    [1.0, 1.0, 1.0],
                    [0.0, 1.0, 1.0],
                ];
                cm.push_cell(CellType::Prism, &[0, 1, 2, 4, 5, 6], 1);
                cm.push_cell(CellType::Prism, &[0, 2, 3, 4, 6, 7], 1);
                cm.push_facet(&[0, 3, 7, 4], 1);
                cm.push_facet(&[1, 2, 6, 5], 2);
                cm.push_facet(&[0, 1, 5, 4], 3);
                cm.push_facet(&[3, 2, 6, 7], 4);
                cm.push_facet(&[0, 1, 2], 5);
                cm.push_facet(&[0, 2, 3], 5);
                cm.push_facet(&[4, 5, 6], 6);
                cm.push_facet(&[4, 6, 7], 6);
            }
            CellType::Tet => {
                cm.points = vec![
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [1.0, 1.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 1.0],
                    [1.0, 1.0, 1.0],
                    [0.0, 1.0, 1.0],
                ];
                let tets = [[0, 1, 2, 6], [0, 2, 3, 6], [0, 1, 6, 5], [0, 5, 6, 4], [0, 3, 7, 6], [0, 7, 4, 6]];
                for t in tets {
                    cm.push_cell(CellType::Tet, &t, 1);
                }
                cm.push_facet(&[0, 3, 7], 1);
                cm.push_facet(&[0, 7, 4], 1);
                cm.push_facet(&[1, 2, 6], 2);
                cm.push_facet(&[1, 6, 5], 2);
                cm.push_facet(&[0, 1, 5], 3);
                cm.push_facet(&[0, 5, 4], 3);
                cm.push_facet(&[3, 2, 6], 4);
                cm.push_facet(&[3, 6, 7], 4);
                cm.push_facet(&[0, 1, 2], 5);
                cm.push_facet(&[0, 2, 3], 5);
                cm.push_facet(&[4, 5, 6], 6);
                cm.push_facet(&[4, 6, 7], 6);
            }
            other => panic!("unexpected cell type {other:?}"),
        }
        let mesh = Mesh::D3(cm);
        let mixed = mesh.discretise_mixed().unwrap();
        (mesh, mixed)
    }

    #[test]
    fn constant_dirichlet_is_exact_on_tet_prism_hex() {
        let c_val = 3.7_f64;
        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            let (mesh, mixed) = unit_cell_box(ct);
            for order in [3usize, 4usize] {
                let mut prob = Problem::new(Study::Electrostatic, order);
                prob.materials.set(1, "eps_r", 2.5);
                prob.bcs.push(Bc { labels: vec![1, 2, 3, 4, 5, 6], kind: BcKind::Potential(c_val) });
                let res = solve_electrostatics_hp(&mesh, &mixed, &prob).unwrap();
                let vmin = res.scalar("V min (V)").unwrap();
                let vmax = res.scalar("V max (V)").unwrap();
                let emax = res.scalar("max |E| (V/m)").unwrap();
                assert!(
                    (vmin - c_val).abs() < 1e-13 && (vmax - c_val).abs() < 1e-13,
                    "{ct:?} p={order}: {vmin}..{vmax}"
                );
                assert!(emax < 1e-11, "{ct:?} p={order}: emax={emax:.3e}");
                let hp = HpModalData::of(&res).unwrap();
                assert_eq!(hp.space, HpFieldSpace::H1);
                assert_eq!(hp.order, order as u8);
            }
        }
    }

    #[test]
    fn multi_terminal_capacitance_symmetry_and_charge_consistency() {
        let (mesh, mixed) = unit_cell_box(CellType::Hex);
        let mut prob = Problem::new(Study::Electrostatic, 4);
        prob.materials.set(1, "eps_r", 3.2);
        prob.bcs.push(Bc { labels: vec![1], kind: BcKind::Terminal("a".into()) });
        prob.bcs.push(Bc { labels: vec![2], kind: BcKind::Terminal("b".into()) });
        prob.bcs.push(Bc { labels: vec![5], kind: BcKind::Ground });
        let res = solve_electrostatics_hp(&mesh, &mixed, &prob).unwrap();
        let cap = CapacitanceMatrixData::of(&res).expect("capacitance matrix");
        let asym = res.scalar("maxwell_raw_asymmetry_rel").unwrap();
        assert!(asym < 1e-13, "raw asymmetry = {asym:.3e}");
        assert_eq!(cap.ec_matrix_hz.len(), 2);
        assert!(cap.maxwell_matrix_f[0][0] > 0.0 && cap.maxwell_matrix_f[1][1] > 0.0);
        assert!(cap.maxwell_matrix_f[0][1] < 0.0);
        let q0 = res.scalar("Q a (C)").unwrap();
        let q1 = res.scalar("Q b (C)").unwrap();
        assert!((q0 - cap.maxwell_matrix_f[0][0]).abs() / cap.maxwell_matrix_f[0][0] < 1e-12);
        assert!((q1 - cap.maxwell_matrix_f[0][1]).abs() / cap.maxwell_matrix_f[0][1].abs() < 1e-12);
        let hp = HpModalData::of(&res).unwrap();
        assert_eq!(hp.solutions.len(), 2);
    }

    #[test]
    fn heat_perfusion_convection_equilibrium_and_flux_power() {
        let (mesh, mixed) = unit_cell_box(CellType::Prism);
        let mut prob = Problem::new(Study::HeatStationary, 3);
        prob.materials.set(1, "k", 4.5);
        prob.materials.set(1, "w_b", 120.0);
        prob.materials.set(1, "t_blood", 310.0);
        prob.bcs.push(Bc { labels: vec![1, 2], kind: BcKind::Convection { h: 25.0, text: 310.0 } });
        let res = solve_heat_stationary_hp(&mesh, &mixed, &prob).unwrap();
        let tmin = res.scalar("T min (K)").unwrap();
        let tmax = res.scalar("T max (K)").unwrap();
        assert!((tmin - 310.0).abs() < 1e-11 && (tmax - 310.0).abs() < 1e-11, "{tmin}..{tmax}");

        let mut prob_flux = Problem::new(Study::HeatStationary, 3);
        prob_flux.materials.set(1, "k", 2.0);
        prob_flux.bcs.push(Bc { labels: vec![1], kind: BcKind::Temperature(300.0) });
        prob_flux.bcs.push(Bc { labels: vec![2], kind: BcKind::Flux(50.0) });
        let res_f = solve_heat_stationary_hp(&mesh, &mixed, &prob_flux).unwrap();
        assert!((res_f.scalar("P_in (W)").unwrap() - 50.0).abs() < 1e-12);
        // 1D exact: T(x) = 300 + (50/2) x => T(1) = 325 K.
        assert!((res_f.scalar("T max (K)").unwrap() - 325.0).abs() < 1e-11);
    }

    #[test]
    fn check_guards_reject_unsupported_hp_specs() {
        let spec_2d = ProblemSpec::new("dfs", 4, "electrostatic");
        assert!(matches!(check_dfs_hp_spec(2, &spec_2d), Err(Error::Unsupported(_))));

        let spec_tr = ProblemSpec::new("dfs", 4, "heat_transient");
        assert!(matches!(check_dfs_hp_spec(3, &spec_tr), Err(Error::Unsupported(_))));

        let mut spec_bem = ProblemSpec::new("dfs", 4, "electrostatic");
        spec_bem.study =
            StudySpec { kind: "electrostatic".into(), params: serde_json::json!({ "formulation": "planar_bem" }) };
        assert!(matches!(check_dfs_hp_spec(3, &spec_bem), Err(Error::Unsupported(_))));

        let mut spec_fb = ProblemSpec::new("dfs", 4, "electrostatic");
        spec_fb.study =
            StudySpec { kind: "electrostatic".into(), params: serde_json::json!({ "flux_bounds": "report" }) };
        assert!(matches!(check_dfs_hp_spec(3, &spec_fb), Err(Error::Unsupported(_))));

        let mut spec_rad = ProblemSpec::new("dfs", 4, "heat_stationary");
        spec_rad.bcs.push(BcSpec { on: "outer".into(), kind: "radiation".into(), params: serde_json::json!({}) });
        assert!(matches!(check_dfs_hp_spec(3, &spec_rad), Err(Error::Unsupported(_))));

        let mut prob_nl = Problem::new(Study::HeatStationary, 4);
        prob_nl.k_curves.insert(
            1,
            (femcore::material::TempTensor::Scalar(femcore::material::TempCurve::Constant { value: 1.0 }), [0.0; 3]),
        );
        assert!(matches!(check_dfs_hp_problem(3, &prob_nl, false), Err(Error::Unsupported(_))));

        let mut prob_sig = Problem::new(Study::Conduction, 4);
        prob_sig.sigma_curves.insert(
            1,
            (femcore::material::TempTensor::Scalar(femcore::material::TempCurve::Constant { value: 1.0 }), [0.0; 3]),
        );
        assert!(matches!(check_dfs_hp_problem(3, &prob_sig, false), Err(Error::Unsupported(_))));
    }
}
