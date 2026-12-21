// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Coupled piezoelectric `(u, phi)` matrix assembly and constraint reduction across both
//! [`SimplexMesh`] and [`MixedDiscretisation`] (`Tri`/`Quad` and `Tet`/`Prism`/`Hex`), with
//! connected-component potential gauge pinning, `Plane::Stress` electromechanical condensation,
//! static `InfiniteElement` (Rational & Exponential+Robin), curvilinear `PmlJacobian`, Floquet
//! periodic pairs, Kelvin-Voigt viscosity + `LowReflecting` damping, and thermal-piezo loads.

use crate::floquet::mixed_nodal_relations;
use crate::lrb::{damping_matrix, damping_matrix_mixed};
use crate::piezo_mat::{
    cell_constitutive_blocks, resolve_piezo_mats_mixed, resolve_piezo_mats_simplex, resolve_piezo_table_mixed,
    resolve_piezo_table_simplex, PiezoCellMat,
};
use crate::pml::{
    b_matrix_c, outer_clamped_dofs_mixed, outer_clamped_dofs_simplex, simplex_barycentric, ResolvedPmlDomains,
};
use crate::problem::{BcKind, ConductorRole, Plane, Problem, Study, ThermalSource};
use crate::solid::{
    add_boundary_load_mixed, add_load_bcs_mixed, add_load_bcs_simplex, assemble_exponential_ie_robin_ref,
    assemble_solid_mixed_ref, assemble_solid_ref, assemble_static_sym, b_matrix, collect_exponential_ie_faces,
    d_matrix_into, eval_raw_face_jacobian, flatten_u32_dofs, mixed_cell_tensor, mixed_check_boundary_labels,
    raw_face_dofs, thermal_strain, ResolvedIeDomains, Thermal,
};
use femcore::fem::{
    add_boundary_load, assemble_mass, boundary_dofs, geometry, quad_rule, shape, shape_gradients, RefElement,
};
use femcore::fem_mixed::{
    assemble_mass_mixed, eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed, lagrange_shape_into,
    quad_rule_mixed, IsoparametricCell, MixedLagrangeDofMap,
};
use femcore::linalg::csr::{c, CCsr, Coo, RCsr, C};
use femcore::linalg::par;
use femcore::material::{M3, M6};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::SimplexMesh;
use femcore::periodic::{congruence_fast, congruence_real, match_vertices, nodal_relations, phase_factor, Reduction};
use femcore::props::{CellRef, DomainTable, TensorKind};
use femcore::section::{plane_tensor, wafer_axes, wafer_point};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// One electrical electrode group (fixed potential, ground, floating boundary, or conductor domain)
/// tracked for Stage 3 free-charge / capacitance reporting and potential visualization.
#[derive(Clone, Debug)]
pub struct ElectrodeInfo {
    pub label: String,
    pub bc_index: usize,
    pub dofs: Vec<usize>,
    pub fixed_voltage: Option<f64>,
    pub prescribed_charge: Option<f64>,
    pub is_floating: bool,
    pub root_dof: Option<usize>,
}

/// Driven multi-port terminal electrode (`BcKind::Terminal` or `ConductorRole::Terminal`).
#[derive(Clone, Debug)]
pub struct PiezoTerminal {
    pub name: String,
    pub z0_ohm: f64,
    pub dofs: Vec<usize>,
}

/// Complete reduced constraints, block sizes, and electrode metadata for a coupled solve.
#[derive(Clone, Debug)]
pub struct PiezoConstraints {
    pub d: usize,
    /// Number of mechanical displacement components per node (`3` for 2D `plane = "generalized"`, else `d`).
    pub n_mech_comp: usize,
    pub n1: usize,
    /// Number of scalar Lagrange nodes carrying mechanical displacement DOFs `u` (`n_u_nodes <= n1`).
    /// Equal to `n1` on all-solid models; strictly smaller when non-solid dielectric/vacuum domains exist.
    pub n_u_nodes: usize,
    /// Sorted full-mesh scalar node indices (`0..n1`) active in the mechanical `u` submesh.
    pub u_nodes: Vec<usize>,
    /// Map from full-mesh scalar node `gd in 0..n1` to mechanical submesh node `0..n_u_nodes`,
    /// or `usize::MAX` if node `gd` lies strictly in non-solid dielectric/vacuum domains.
    pub node_to_u: Vec<usize>,
    pub n_mech: usize,
    pub n_tot: usize,
    pub red_all: Reduction,
    pub red_u: Reduction,
    pub g_all: Vec<C>,
    pub n_u_red: usize,
    pub n_phi_red: usize,
    pub fixed_phi_vals: Vec<(usize, f64)>,
    pub gauge_pins: Vec<usize>,
    pub electrodes: Vec<ElectrodeInfo>,
    pub conductor_domains: Vec<i32>,
    pub terminals: Vec<PiezoTerminal>,
    pub terminal_lifts: Vec<Vec<C>>,
}

impl PiezoConstraints {
    /// True when non-solid dielectric/vacuum domains exist and mechanical displacement DOFs `u`
    /// are restricted to an active solid submesh (`n_u_nodes < n1`).
    #[inline]
    pub fn has_u_submesh(&self) -> bool {
        self.n_u_nodes < self.n1
    }

    /// Expands a mechanical vector of length `n_mech_comp * n_u_nodes` (`n_mech`) to full-mesh nodal layout `n_mech_comp * n1`.
    pub fn expand_u_full_nodes<T: Copy>(&self, u_sub: &[T], zero: T) -> Vec<T> {
        if self.n_u_nodes == self.n1 {
            return u_sub[..self.n_mech].to_vec();
        }
        let mut out = vec![zero; self.n_mech_comp * self.n1];
        for comp in 0..self.n_mech_comp {
            let src_base = comp * self.n_u_nodes;
            let dst_base = comp * self.n1;
            for (u_idx, &gd) in self.u_nodes.iter().enumerate() {
                out[dst_base + gd] = u_sub[src_base + u_idx];
            }
        }
        out
    }

    /// Restricts a full-mesh vector of length `n_mech_comp * n1` (or `(n_mech_comp + 1) * n1`) to the active `u` submesh (`n_mech` or `n_tot`).
    pub fn restrict_full_vec(&self, v_full: &[f64]) -> Vec<f64> {
        if self.n_u_nodes == self.n1 {
            return v_full.to_vec();
        }
        let has_phi = v_full.len() == (self.n_mech_comp + 1) * self.n1;
        let mut out = Vec::with_capacity(if has_phi { self.n_tot } else { self.n_mech });
        for comp in 0..self.n_mech_comp {
            let base = comp * self.n1;
            for &gd in &self.u_nodes {
                out.push(v_full[base + gd]);
            }
        }
        if has_phi {
            out.extend_from_slice(&v_full[self.n_mech_comp * self.n1..(self.n_mech_comp + 1) * self.n1]);
        }
        out
    }

    /// Restricts a full-mesh `n1 x n1` scalar CSR matrix to the `n_u_nodes x n_u_nodes` solid `u` submesh.
    pub fn restrict_scalar_csr<T: femcore::linalg::scalar::Scalar>(
        &self,
        a: &femcore::linalg::csr::Csr<T>,
    ) -> femcore::linalg::csr::Csr<T> {
        if self.n_u_nodes == self.n1 {
            return a.clone();
        }
        let mut indptr = Vec::with_capacity(self.n_u_nodes + 1);
        indptr.push(0);
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for &gd_r in &self.u_nodes {
            let (cols, vals) = a.row(gd_r);
            for (&col_u32, &val) in cols.iter().zip(vals) {
                let uc = self.node_to_u[col_u32 as usize];
                if uc != usize::MAX {
                    indices.push(uc);
                    values.push(val);
                }
            }
            indptr.push(indices.len());
        }
        femcore::linalg::csr::Csr::from_raw(self.n_u_nodes, self.n_u_nodes, indptr, indices, values)
    }

    /// Restricts a full-mesh `n_mech_comp * n1` mechanical CSR matrix to the `n_mech x n_mech` solid `u` submesh.
    pub fn restrict_mech_csr<T: femcore::linalg::scalar::Scalar>(
        &self,
        a: &femcore::linalg::csr::Csr<T>,
    ) -> femcore::linalg::csr::Csr<T> {
        if self.n_u_nodes == self.n1 {
            return a.clone();
        }
        let mut indptr = Vec::with_capacity(self.n_mech + 1);
        indptr.push(0);
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for comp_r in 0..self.n_mech_comp {
            let r_base = comp_r * self.n1;
            for &gd_r in &self.u_nodes {
                let r_full = r_base + gd_r;
                let (cols, vals) = a.row(r_full);
                for (&col_u32, &val) in cols.iter().zip(vals) {
                    let c_full = col_u32 as usize;
                    let comp_c = c_full / self.n1;
                    let gd_c = c_full % self.n1;
                    let uc = self.node_to_u[gd_c];
                    if uc != usize::MAX {
                        indices.push(comp_c * self.n_u_nodes + uc);
                        values.push(val);
                    }
                }
                indptr.push(indices.len());
            }
        }
        femcore::linalg::csr::Csr::from_raw(self.n_mech, self.n_mech, indptr, indices, values)
    }

    /// Restricts a full-mesh `(n_mech_comp + 1) * n1` coupled piezo CSR matrix (`[u; phi]`)
    /// to `(n_mech + n1) x (n_mech + n1)` by keeping only active `u_nodes` in the mechanical block.
    pub fn restrict_coupled_csr<T: femcore::linalg::scalar::Scalar>(
        &self,
        a: &femcore::linalg::csr::Csr<T>,
    ) -> femcore::linalg::csr::Csr<T> {
        if self.n_u_nodes == self.n1 {
            return a.clone();
        }
        let full_mech = self.n_mech_comp * self.n1;
        let map_col = |c_full: usize| -> Option<usize> {
            if c_full < full_mech {
                let comp_c = c_full / self.n1;
                let uc = self.node_to_u[c_full % self.n1];
                (uc != usize::MAX).then_some(comp_c * self.n_u_nodes + uc)
            } else {
                Some(self.n_mech + (c_full - full_mech))
            }
        };
        let mut indptr = Vec::with_capacity(self.n_tot + 1);
        indptr.push(0);
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for comp_r in 0..self.n_mech_comp {
            let r_base = comp_r * self.n1;
            for &gd_r in &self.u_nodes {
                let (cols, vals) = a.row(r_base + gd_r);
                for (&col_u32, &val) in cols.iter().zip(vals) {
                    if let Some(mc) = map_col(col_u32 as usize) {
                        indices.push(mc);
                        values.push(val);
                    }
                }
                indptr.push(indices.len());
            }
        }
        for node_r in 0..self.n1 {
            let (cols, vals) = a.row(full_mech + node_r);
            for (&col_u32, &val) in cols.iter().zip(vals) {
                if let Some(mc) = map_col(col_u32 as usize) {
                    indices.push(mc);
                    values.push(val);
                }
            }
            indptr.push(indices.len());
        }
        femcore::linalg::csr::Csr::from_raw(self.n_tot, self.n_tot, indptr, indices, values)
    }
}

#[inline]
fn mech_axes(dim: usize, n_mech_comp: usize) -> &'static [usize] {
    if dim == 2 && n_mech_comp == 3 {
        &[0, 2, 1]
    } else {
        wafer_axes(dim)
    }
}

fn build_u_submesh_ref(
    n1: usize,
    cell_labels: &[i32],
    mats: CellRef<'_, PiezoCellMat>,
    get_cell_dofs: &dyn Fn(usize, &mut Vec<usize>),
) -> (usize, Vec<usize>, Vec<usize>) {
    let nc = cell_labels.len();
    if (0..nc).all(|ci| mats.get_cell(cell_labels, ci).mech_active) {
        return (n1, (0..n1).collect(), (0..n1).collect());
    }
    let mut active = vec![false; n1];
    let mut scratch = Vec::new();
    for ci in 0..nc {
        if mats.get_cell(cell_labels, ci).mech_active {
            get_cell_dofs(ci, &mut scratch);
            for &gd in &scratch {
                active[gd] = true;
            }
        }
    }
    let mut u_nodes = Vec::new();
    let mut node_to_u = vec![usize::MAX; n1];
    for (gd, &is_act) in active.iter().enumerate() {
        if is_act {
            node_to_u[gd] = u_nodes.len();
            u_nodes.push(gd);
        }
    }
    (u_nodes.len(), u_nodes, node_to_u)
}

#[allow(dead_code)]
fn build_u_submesh(
    n1: usize,
    mats: &[PiezoCellMat],
    get_cell_dofs: &dyn Fn(usize, &mut Vec<usize>),
) -> (usize, Vec<usize>, Vec<usize>) {
    let nc = mats.len();
    if mats.iter().all(|m| m.mech_active) {
        return (n1, (0..n1).collect(), (0..n1).collect());
    }
    let mut active = vec![false; n1];
    let mut scratch = Vec::new();
    for ci in 0..nc {
        if mats[ci].mech_active {
            get_cell_dofs(ci, &mut scratch);
            for &gd in &scratch {
                active[gd] = true;
            }
        }
    }
    let mut u_nodes = Vec::new();
    let mut node_to_u = vec![usize::MAX; n1];
    for (gd, &is_act) in active.iter().enumerate() {
        if is_act {
            node_to_u[gd] = u_nodes.len();
            u_nodes.push(gd);
        }
    }
    (u_nodes.len(), u_nodes, node_to_u)
}

/// Assembled static coupled piezoelectric problem (real arithmetic).
pub struct PiezoStaticAssembly {
    pub constraints: PiezoConstraints,
    pub mats: Vec<PiezoCellMat>,
    pub by_dom: BTreeMap<i32, PiezoCellMat>,
    pub k_full: RCsr,
    pub k_red: RCsr,
    pub f_full: Vec<f64>,
    pub f_mech_elec_load_only: Vec<f64>,
    pub f_th_only: Vec<f64>,
    pub rhs_red: Vec<f64>,
    pub thermal: Option<Thermal>,
    pub(crate) ie_domains: ResolvedIeDomains,
    pub diagnostics: Vec<String>,
}

/// Assembled eigenfrequency coupled piezoelectric problem (real lossless or complex/damped).
pub struct PiezoEigenAssembly {
    pub constraints: PiezoConstraints,
    pub mats: Vec<PiezoCellMat>,
    pub by_dom: BTreeMap<i32, PiezoCellMat>,
    pub k_full_real: Option<RCsr>,
    pub k_red_real: Option<RCsr>,
    pub m_uu_red_real: Option<RCsr>,
    pub k_full_c: Option<CCsr>,
    pub k_red_c: Option<CCsr>,
    pub m_uu_red_c: Option<CCsr>,
    pub c_uu_red_c: Option<CCsr>,
    pub k_pp_red_real: Option<RCsr>,
    pub k_pp_red_c: Option<CCsr>,
    pub k_pu_red_real: Option<RCsr>,
    pub k_pu_red_c: Option<CCsr>,
    pub m1_phys_all: Option<RCsr>,
    pub m1_phys_pml: Option<RCsr>,
    pub(crate) resolved_pml: ResolvedPmlDomains,
    pub is_complex: bool,
    pub is_hermitian: bool,
    pub has_damping: bool,
    pub has_pml: bool,
    pub has_interior: bool,
    pub pml_domains: Vec<i32>,
    pub(crate) k_pml_undamped: Option<CCsr>,
    pub(crate) m_pml_full: Option<CCsr>,
    pub(crate) m_all_full: Option<CCsr>,
    pub n_modes: usize,
    pub f_search: f64,
    pub n_pairs: usize,
    pub diagnostics: Vec<String>,
}

fn check_labels_simplex(mesh: &SimplexMesh, spec: &Problem) -> Result<(), String> {
    crate::solid::check_active_boundary_labels_groups(&mesh.boundary_labels(), &spec.bcs)?;
    let doms = mesh.domain_labels();
    let bad: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| b.kind.is_domain_condition())
        .flat_map(|b| b.labels.iter().copied())
        .filter(|l| !doms.contains(l))
        .collect();
    if !bad.is_empty() {
        return Err(format!("domain number(s) {bad:?} do not exist in this mesh (it has {doms:?})"));
    }
    Ok(())
}

fn collect_conductor_domain_dofs_simplex(mesh: &SimplexMesh, order: usize, labels: &[i32]) -> Vec<usize> {
    let mut set = BTreeSet::new();
    let mut scratch = Vec::new();
    for ci in 0..mesh.n_cells() {
        if labels.contains(&mesh.cell_labels[ci]) {
            mesh.cell_dofs(ci, order, &mut scratch);
            set.extend(scratch.iter().copied());
        }
    }
    set.into_iter().collect()
}

fn collect_conductor_domain_dofs_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
) -> Vec<usize> {
    let mut set = BTreeSet::new();
    for ci in 0..mixed.n_cells() {
        if labels.contains(&mixed.cell_labels[ci]) {
            set.extend(dof_map.cell_dofs(ci).iter().copied());
        }
    }
    set.into_iter().collect()
}

#[allow(clippy::too_many_arguments)]
fn build_piezo_constraints(
    dim: usize,
    n1: usize,
    spec: &Problem,
    cell_labels: &[i32],
    mats: CellRef<'_, PiezoCellMat>,
    get_cell_dofs: &dyn Fn(usize, &mut Vec<usize>),
    get_boundary_dofs: &dyn Fn(&[i32]) -> Vec<usize>,
    get_conductor_dofs: &dyn Fn(&[i32]) -> Vec<usize>,
    outer_clamped_nodes: Vec<usize>,
    ie_robin_nodes: Vec<usize>,
    periodic_rels: Vec<(usize, usize, C)>,
) -> Result<PiezoConstraints, String> {
    let n_mech_comp = if dim == 2 && spec.plane == Plane::Generalized && matches!(spec.study, Study::Driven { .. }) {
        3
    } else {
        dim
    };
    let (n_u_nodes, u_nodes, node_to_u) = build_u_submesh_ref(n1, cell_labels, mats, get_cell_dofs);
    let n_mech = n_mech_comp * n_u_nodes;
    let n_tot = n_mech + n1;
    let conductor_domains = spec.conductor_domains();

    let mut relations: Vec<(usize, usize, C)> = Vec::new();
    let mut fixed_vals: Vec<(usize, C)> = Vec::new();
    let mut mech_rels: Vec<(usize, usize, C)> = Vec::new();
    let mut mech_fixed: Vec<(usize, C)> = Vec::new();

    for &node in &outer_clamped_nodes {
        let u_idx = node_to_u[node];
        if u_idx != usize::MAX {
            for comp in 0..n_mech_comp {
                let gd = comp * n_u_nodes + u_idx;
                fixed_vals.push((gd, c(0.0, 0.0)));
                mech_fixed.push((gd, c(0.0, 0.0)));
            }
        }
        fixed_vals.push((n_mech + node, c(0.0, 0.0)));
    }

    let axes = mech_axes(dim, n_mech_comp);
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, values } = &bc.kind {
            let bd = get_boundary_dofs(&bc.labels);
            for (comp, &w) in axes.iter().enumerate() {
                if fixed[w] {
                    let val = c(values[w], 0.0);
                    for &dof in &bd {
                        let u_idx = node_to_u[dof];
                        if u_idx != usize::MAX {
                            let gd = comp * n_u_nodes + u_idx;
                            fixed_vals.push((gd, val));
                            mech_fixed.push((gd, val));
                        }
                    }
                }
            }
        }
    }

    // Separate Floquet periodic relations between mechanical (`0..n_mech_comp` on `u_nodes`) and electrical (`n_mech_comp` on `0..n1`) blocks
    for &(dest_raw, src_raw, fac) in &periodic_rels {
        let comp = dest_raw / n1;
        let dest_node = dest_raw % n1;
        let src_node = src_raw % n1;
        if comp < n_mech_comp {
            let ud = node_to_u[dest_node];
            let us = node_to_u[src_node];
            if ud != usize::MAX && us != usize::MAX {
                let dest = comp * n_u_nodes + ud;
                let src = comp * n_u_nodes + us;
                relations.push((dest, src, fac));
                mech_rels.push((dest, src, fac));
            }
        } else {
            let dest = n_mech + dest_node;
            let src = n_mech + src_node;
            relations.push((dest, src, fac));
        }
    }

    // Electrical connectivity graph on scalar nodes `0..n1` for gauge BFS
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n1];
    let mut elec_active = vec![false; n1];
    let mut elec_anchored = vec![false; n1];
    let mut cell_scratch = Vec::new();
    for (ci, &dom) in cell_labels.iter().enumerate() {
        if conductor_domains.contains(&dom) {
            continue;
        }
        get_cell_dofs(ci, &mut cell_scratch);
        if let Some(&anchor) = cell_scratch.first() {
            elec_active[anchor] = true;
            for &other in &cell_scratch[1..] {
                elec_active[other] = true;
                adj[anchor].push(other);
                adj[other].push(anchor);
            }
        }
    }
    let has_dielectric_cell = elec_active.clone();
    for &node in &outer_clamped_nodes {
        elec_anchored[node] = true;
    }
    for &node in &ie_robin_nodes {
        elec_anchored[node] = true;
    }
    for &(dest_raw, src_raw, fac) in &periodic_rels {
        if dest_raw >= dim * n1 && src_raw >= dim * n1 {
            let ud = dest_raw - dim * n1;
            let us = src_raw - dim * n1;
            adj[ud].push(us);
            adj[us].push(ud);
            if (fac - c(1.0, 0.0)).norm() > 1e-9 {
                elec_anchored[ud] = true;
                elec_anchored[us] = true;
            }
        }
    }

    let mut electrodes = Vec::new();
    let mut floating_roots_check: Vec<(usize, usize, f64, String)> = Vec::new();
    let mut fixed_phi_map: BTreeMap<usize, f64> = BTreeMap::new();
    let mut terminals: Vec<PiezoTerminal> = Vec::new();
    let mut non_term_dirichlet: BTreeSet<usize> = BTreeSet::new();

    for (bc_index, bc) in spec.bcs.iter().enumerate() {
        match &bc.kind {
            BcKind::Ground => {
                let bd = get_boundary_dofs(&bc.labels);
                if !bd.is_empty() && bd.iter().all(|&dof| !has_dielectric_cell[dof]) {
                    return Err(format!(
                        "electrical boundary condition 'ground' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                for &dof in &bd {
                    elec_anchored[dof] = true;
                    non_term_dirichlet.insert(dof);
                    fixed_vals.push((n_mech + dof, c(0.0, 0.0)));
                    fixed_phi_map.entry(dof).or_insert(0.0);
                }
                electrodes.push(ElectrodeInfo {
                    label: format!("ground_{bc_index}"),
                    bc_index,
                    dofs: bd,
                    fixed_voltage: Some(0.0),
                    prescribed_charge: None,
                    is_floating: false,
                    root_dof: None,
                });
            }
            BcKind::Potential(v) => {
                let bd = get_boundary_dofs(&bc.labels);
                if !bd.is_empty() && bd.iter().all(|&dof| !has_dielectric_cell[dof]) {
                    return Err(format!(
                        "electrical boundary condition 'potential' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                for &dof in &bd {
                    elec_anchored[dof] = true;
                    non_term_dirichlet.insert(dof);
                    fixed_vals.push((n_mech + dof, c(*v, 0.0)));
                    fixed_phi_map.entry(dof).or_insert(*v);
                }
                electrodes.push(ElectrodeInfo {
                    label: format!("potential_{bc_index}"),
                    bc_index,
                    dofs: bd,
                    fixed_voltage: Some(*v),
                    prescribed_charge: None,
                    is_floating: false,
                    root_dof: None,
                });
            }
            BcKind::SurfaceCharge(_) => {
                let bd = get_boundary_dofs(&bc.labels);
                if !bd.is_empty() && bd.iter().all(|&dof| !has_dielectric_cell[dof]) {
                    return Err(format!(
                        "electrical boundary condition 'surface_charge' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
            }
            BcKind::FloatingPotential { charge } => {
                let bd = get_boundary_dofs(&bc.labels);
                if !bd.is_empty() && bd.iter().all(|&dof| !has_dielectric_cell[dof]) {
                    return Err(format!(
                        "electrical boundary condition 'floating_potential' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                if let Some(&root) = bd.first() {
                    elec_active[root] = true;
                    for &dof in &bd[1..] {
                        elec_active[dof] = true;
                        adj[root].push(dof);
                        adj[dof].push(root);
                        relations.push((n_mech + dof, n_mech + root, c(1.0, 0.0)));
                    }
                    floating_roots_check.push((bc_index, root, *charge, format!("floating_potential_{bc_index}")));
                    electrodes.push(ElectrodeInfo {
                        label: format!("floating_potential_{bc_index}"),
                        bc_index,
                        dofs: bd,
                        fixed_voltage: None,
                        prescribed_charge: Some(*charge),
                        is_floating: true,
                        root_dof: Some(root),
                    });
                }
            }
            BcKind::Terminal { name, z0_ohm } => {
                let bd = get_boundary_dofs(&bc.labels);
                if bd.is_empty() {
                    return Err(format!(
                        "electrical terminal '{name}' on boundaries {:?} matched zero nodes",
                        bc.labels
                    ));
                }
                if bd.iter().all(|&dof| !has_dielectric_cell[dof]) {
                    return Err(format!(
                        "electrical terminal '{name}' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                for &dof in &bd {
                    elec_anchored[dof] = true;
                    fixed_phi_map.entry(dof).or_insert(0.0);
                }
                terminals.push(PiezoTerminal { name: name.clone(), z0_ohm: *z0_ohm, dofs: bd });
            }
            BcKind::Conductor { role, value, charge, name, z0_ohm } => {
                let cd = get_conductor_dofs(&bc.labels);
                if !cd.is_empty() && cd.iter().all(|&dof| !has_dielectric_cell[dof]) {
                    return Err(format!(
                        "electrical conductor condition ({role:?}) on domain(s) {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                match role {
                    ConductorRole::Ground => {
                        for &dof in &cd {
                            elec_anchored[dof] = true;
                            non_term_dirichlet.insert(dof);
                            fixed_vals.push((n_mech + dof, c(0.0, 0.0)));
                            fixed_phi_map.entry(dof).or_insert(0.0);
                        }
                        electrodes.push(ElectrodeInfo {
                            label: format!("conductor_ground_{bc_index}"),
                            bc_index,
                            dofs: cd,
                            fixed_voltage: Some(0.0),
                            prescribed_charge: None,
                            is_floating: false,
                            root_dof: None,
                        });
                    }
                    ConductorRole::Fixed => {
                        for &dof in &cd {
                            elec_anchored[dof] = true;
                            non_term_dirichlet.insert(dof);
                            fixed_vals.push((n_mech + dof, c(*value, 0.0)));
                            fixed_phi_map.entry(dof).or_insert(*value);
                        }
                        electrodes.push(ElectrodeInfo {
                            label: format!("conductor_fixed_{bc_index}"),
                            bc_index,
                            dofs: cd,
                            fixed_voltage: Some(*value),
                            prescribed_charge: None,
                            is_floating: false,
                            root_dof: None,
                        });
                    }
                    ConductorRole::Terminal => {
                        if cd.is_empty() {
                            return Err(format!(
                                "conductor terminal '{name}' on domain(s) {:?} matched zero nodes",
                                bc.labels
                            ));
                        }
                        for &dof in &cd {
                            elec_anchored[dof] = true;
                            fixed_phi_map.entry(dof).or_insert(0.0);
                        }
                        terminals.push(PiezoTerminal { name: name.clone(), z0_ohm: *z0_ohm, dofs: cd });
                    }
                    ConductorRole::Floating => {
                        if let Some(&root) = cd.first() {
                            elec_active[root] = true;
                            for &dof in &cd[1..] {
                                elec_active[dof] = true;
                                adj[root].push(dof);
                                adj[dof].push(root);
                                relations.push((n_mech + dof, n_mech + root, c(1.0, 0.0)));
                            }
                            floating_roots_check.push((
                                bc_index,
                                root,
                                *charge,
                                format!("conductor_floating_{bc_index}"),
                            ));
                            electrodes.push(ElectrodeInfo {
                                label: format!("conductor_floating_{bc_index}"),
                                bc_index,
                                dofs: cd,
                                fixed_voltage: None,
                                prescribed_charge: Some(*charge),
                                is_floating: true,
                                root_dof: Some(root),
                            });
                        }
                    }
                }
            }
            BcKind::Fixed { .. }
            | BcKind::Symmetry { .. }
            | BcKind::Roller
            | BcKind::Pinned
            | BcKind::Load(_)
            | BcKind::LoadExpr(_)
            | BcKind::LowReflecting => {}
        }
    }

    // Terminals cannot overlap fixed/grounded potentials or each other (would short-circuit port voltage excitation).
    let mut term_owner: BTreeMap<usize, &str> = BTreeMap::new();
    for term in &terminals {
        for &dof in &term.dofs {
            if non_term_dirichlet.contains(&dof) {
                return Err(format!("terminal '{}' overlaps a fixed/grounded potential", term.name));
            }
            if let Some(prev) = term_owner.insert(dof, term.name.as_str()) {
                if prev != term.name {
                    return Err(format!("terminal '{}' overlaps terminal '{prev}'", term.name));
                }
            }
        }
    }

    // Floating electrodes cannot overlap explicit fixed/grounded potentials or terminals (checked before gauge pinning)
    let explicit_fixed_phi = fixed_phi_map.clone();
    for el in &electrodes {
        if el.is_floating && el.dofs.iter().any(|dof| explicit_fixed_phi.contains_key(dof)) {
            return Err(format!("floating electrode '{}' overlaps a fixed/grounded potential or terminal", el.label));
        }
    }

    // Connected-component electrical gauge BFS: pin 1 DOF per floating electrical component
    let mut visited = vec![false; n1];
    let mut queue = VecDeque::new();
    for i in 0..n1 {
        if elec_anchored[i] {
            visited[i] = true;
            queue.push_back(i);
        }
    }
    while let Some(u) = queue.pop_front() {
        for &v in &adj[u] {
            if !visited[v] {
                visited[v] = true;
                queue.push_back(v);
            }
        }
    }
    let mut gauge_pins = Vec::new();
    for seed in 0..n1 {
        if !elec_active[seed] || visited[seed] {
            continue;
        }
        gauge_pins.push(seed);
        fixed_vals.push((n_mech + seed, c(0.0, 0.0)));
        fixed_phi_map.entry(seed).or_insert(0.0);
        visited[seed] = true;
        queue.push_back(seed);
        while let Some(u) = queue.pop_front() {
            for &v in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    queue.push_back(v);
                }
            }
        }
    }

    if matches!(spec.study, Study::Static) && !gauge_pins.is_empty() {
        return Err(format!(
            "static coupled piezoelectric solve has {} active electrical component(s) with no Dirichlet potential reference ('ground', 'potential', or grounded/fixed 'conductor'); add a potential reference (or use an eigenfrequency study)",
            gauge_pins.len()
        ));
    }

    // Anchor any completely unused electrical DOF (e.g., isolated vertices)
    for i in 0..n1 {
        if !elec_active[i] && !elec_anchored[i] {
            fixed_vals.push((n_mech + i, c(0.0, 0.0)));
            fixed_phi_map.entry(i).or_insert(0.0);
        }
    }

    let mut all_fixed_vals = fixed_vals.clone();
    for term in &terminals {
        for &dof in &term.dofs {
            all_fixed_vals.push((n_mech + dof, c(0.0, 0.0)));
        }
    }
    let (red_all, g_all) = Reduction::try_build_with_values(n_tot, &relations, &all_fixed_vals)?;
    let (red_u, _) = Reduction::try_build_with_values(n_mech, &mech_rels, &mech_fixed)?;

    let mut terminal_lifts = Vec::with_capacity(terminals.len());
    if !terminals.is_empty() {
        if spec.periodic.is_empty() {
            for term in &terminals {
                let mut g = vec![c(0.0, 0.0); n_tot];
                for &dof in &term.dofs {
                    g[n_mech + dof] = c(1.0, 0.0);
                }
                terminal_lifts.push(g);
            }
        } else {
            for (q_idx, _) in terminals.iter().enumerate() {
                let mut port_fixed = fixed_vals.clone();
                for (ti, term) in terminals.iter().enumerate() {
                    let val = if ti == q_idx { c(1.0, 0.0) } else { c(0.0, 0.0) };
                    for &dof in &term.dofs {
                        port_fixed.push((n_mech + dof, val));
                    }
                }
                let (_, g_port) = Reduction::try_build_with_values(n_tot, &relations, &port_fixed)?;
                terminal_lifts.push(g_port);
            }
        }
    }

    for (_, root, charge, name) in &floating_roots_check {
        if red_all.index_of[n_mech + root] == usize::MAX
            && (explicit_fixed_phi.contains_key(root) || charge.abs() > 0.0)
        {
            return Err(format!(
                "floating electrode '{name}' (charge {charge} C) is shorted to a fixed/grounded potential"
            ));
        }
    }

    let n_u_red = red_u.n_reduced();
    let n_phi_red = red_all.n_reduced().saturating_sub(n_u_red);
    debug_assert_eq!(red_all.roots[..n_u_red], red_u.roots[..], "reduction must preserve [u_red; phi_red] partition");
    debug_assert!(red_all.roots[n_u_red..].iter().all(|&r| r >= n_mech));

    let fixed_phi_vals = fixed_phi_map.into_iter().collect();

    Ok(PiezoConstraints {
        d: dim,
        n_mech_comp,
        n1,
        n_u_nodes,
        u_nodes,
        node_to_u,
        n_mech,
        n_tot,
        red_all,
        red_u,
        g_all,
        n_u_red,
        n_phi_red,
        fixed_phi_vals,
        gauge_pins,
        electrodes,
        conductor_domains,
        terminals,
        terminal_lifts,
    })
}

/// Evaluates local stiffness/coupling/permittivity blocks at one real quadrature point.
#[inline]
#[allow(clippy::too_many_arguments)]
fn accumulate_piezo_qp_real(
    mat: &PiezoCellMat,
    d: usize,
    plane: Plane,
    nloc: usize,
    grad: &[f64],
    w_eff: f64,
    b: &mut [f64],
    ke_uu: &mut [f64],
    ke_up: &mut [f64],
    ke_pp: &mut [f64],
) {
    let nd = d * nloc;
    if mat.mech_active {
        b_matrix(grad, nloc, d, b);
    }
    if d == 2 {
        let blk = cell_constitutive_blocks(mat, 2, plane);
        if mat.mech_active {
            for r in 0..3 {
                for j in 0..nd {
                    let db_rj: f64 = (0..3).map(|t| blk.d_uu[r * 3 + t] * b[t * nd + j]).sum();
                    let wb = w_eff * db_rj;
                    for i in 0..=j {
                        ke_uu[i * nd + j] += b[r * nd + i] * wb;
                    }
                }
            }
            if mat.elec_active && blk.e_pu.iter().any(|&v| v != 0.0) {
                for i in 0..nd {
                    for p in 0..2 {
                        let be_ip: f64 = (0..3).map(|s| b[s * nd + i] * blk.e_pu[p * 3 + s]).sum();
                        let wb = w_eff * be_ip;
                        for a in 0..nloc {
                            ke_up[i * nloc + a] += wb * grad[a * 2 + p];
                        }
                    }
                }
            }
        }
        if mat.elec_active {
            for a in 0..nloc {
                for b_idx in a..nloc {
                    let mut acc = 0.0;
                    for p in 0..2 {
                        for q in 0..2 {
                            acc += grad[a * 2 + p] * blk.eps_ps_re[p * 2 + q] * grad[b_idx * 2 + q];
                        }
                    }
                    ke_pp[a * nloc + b_idx] -= w_eff * acc;
                }
            }
        }
    } else {
        let ns = 6;
        if mat.mech_active {
            for r in 0..ns {
                for j in 0..nd {
                    let db_rj: f64 = (0..ns).map(|t| mat.c6[r][t] * b[t * nd + j]).sum();
                    let wb = w_eff * db_rj;
                    for i in 0..=j {
                        ke_uu[i * nd + j] += b[r * nd + i] * wb;
                    }
                }
            }
            if mat.elec_active && mat.e.iter().flatten().any(|&v| v != 0.0) {
                for i in 0..nd {
                    for p in 0..3 {
                        let be_ip: f64 = (0..ns).map(|s| b[s * nd + i] * mat.e[p][s]).sum();
                        let wb = w_eff * be_ip;
                        for a in 0..nloc {
                            ke_up[i * nloc + a] += wb * grad[a * 3 + p];
                        }
                    }
                }
            }
        }
        if mat.elec_active {
            for a in 0..nloc {
                for b_idx in a..nloc {
                    let mut acc = 0.0;
                    for p in 0..3 {
                        for q in 0..3 {
                            acc += grad[a * 3 + p] * mat.eps_re[p][q] * grad[b_idx * 3 + q];
                        }
                    }
                    ke_pp[a * nloc + b_idx] -= w_eff * acc;
                }
            }
        }
    }
}

/// Evaluates local complex stiffness/coupling/permittivity blocks at one complex quadrature point
/// (supporting curvilinear PML stretching, adiabatic stiffness loss, and complex `eps = eps' - i eps''`).
#[inline]
#[allow(clippy::too_many_arguments)]
fn accumulate_piezo_qp_complex(
    mat: &PiezoCellMat,
    d: usize,
    plane: Plane,
    nloc: usize,
    gc: &[C],
    w_k: C,
    w_coup: C,
    bc: &mut [C],
    ke_uu: &mut [C],
    ke_up: &mut [C],
    ke_pp: &mut [C],
) {
    let nd = d * nloc;
    if mat.mech_active {
        b_matrix_c(gc, nloc, d, bc);
    }
    if d == 2 {
        let blk = cell_constitutive_blocks(mat, 2, plane);
        if mat.mech_active {
            for r in 0..3 {
                for j in 0..nd {
                    let db_rj: C = (0..3).fold(c(0.0, 0.0), |acc, t| acc + bc[t * nd + j] * blk.d_uu[r * 3 + t]);
                    let wb = w_k * c(1.0, mat.eta_s_eff) * db_rj;
                    for i in 0..=j {
                        ke_uu[i * nd + j] += bc[r * nd + i] * wb;
                    }
                }
            }
            if mat.elec_active && blk.e_pu.iter().any(|&v| v != 0.0) {
                for i in 0..nd {
                    for p in 0..2 {
                        let be_ip: C = (0..3).fold(c(0.0, 0.0), |acc, s| acc + bc[s * nd + i] * blk.e_pu[p * 3 + s]);
                        let wb = w_coup * be_ip;
                        for a in 0..nloc {
                            ke_up[i * nloc + a] += wb * gc[a * 2 + p];
                        }
                    }
                }
            }
        }
        if mat.elec_active {
            for a in 0..nloc {
                for b_idx in a..nloc {
                    let mut acc = c(0.0, 0.0);
                    for p in 0..2 {
                        for q in 0..2 {
                            let eps_c = c(blk.eps_ps_re[p * 2 + q], -blk.eps_ps_im[p * 2 + q]);
                            acc += gc[a * 2 + p] * eps_c * gc[b_idx * 2 + q];
                        }
                    }
                    ke_pp[a * nloc + b_idx] -= w_coup * acc;
                }
            }
        }
    } else {
        let ns = 6;
        if mat.mech_active {
            for r in 0..ns {
                for j in 0..nd {
                    let db_rj: C = (0..ns).fold(c(0.0, 0.0), |acc, t| acc + bc[t * nd + j] * mat.c6[r][t]);
                    let wb = w_k * c(1.0, mat.eta_s_eff) * db_rj;
                    for i in 0..=j {
                        ke_uu[i * nd + j] += bc[r * nd + i] * wb;
                    }
                }
            }
            if mat.elec_active && mat.e.iter().flatten().any(|&v| v != 0.0) {
                for i in 0..nd {
                    for p in 0..3 {
                        let be_ip: C = (0..ns).fold(c(0.0, 0.0), |acc, s| acc + bc[s * nd + i] * mat.e[p][s]);
                        let wb = w_coup * be_ip;
                        for a in 0..nloc {
                            ke_up[i * nloc + a] += wb * gc[a * 3 + p];
                        }
                    }
                }
            }
        }
        if mat.elec_active {
            for a in 0..nloc {
                for b_idx in a..nloc {
                    let mut acc = c(0.0, 0.0);
                    for p in 0..3 {
                        for q in 0..3 {
                            let eps_c = c(mat.eps_re[p][q], -mat.eps_im[p][q]);
                            acc += gc[a * 3 + p] * eps_c * gc[b_idx * 3 + q];
                        }
                    }
                    ke_pp[a * nloc + b_idx] -= w_coup * acc;
                }
            }
        }
    }
}

/// Evaluates local mechanical and dielectric thermal load vectors `(fe_u, fe_phi)` at one quadrature point.
#[inline]
#[allow(clippy::too_many_arguments)]
fn accumulate_piezo_thermal_qp(
    mat: &PiezoCellMat,
    d: usize,
    plane: Plane,
    nloc: usize,
    grad: &[f64],
    alpha: &M3,
    dt: f64,
    w_vol: f64,
    b: &mut [f64],
    fe_u: &mut [f64],
    fe_phi: &mut [f64],
) {
    let nd = d * nloc;
    let eth = thermal_strain(alpha, dt);
    b_matrix(grad, nloc, d, b);
    if d == 2 {
        match plane {
            Plane::Stress => {
                let blk = cell_constitutive_blocks(mat, 2, Plane::Stress);
                let eth_in = [eth[0], eth[1], eth[3]];
                for i in 0..nd {
                    let mut fu = 0.0;
                    for s in 0..3 {
                        let sig_s: f64 = (0..3).map(|t| blk.d_uu[s * 3 + t] * eth_in[t]).sum();
                        fu += b[s * nd + i] * sig_s;
                    }
                    fe_u[i] += w_vol * fu;
                }
                // `f_phi^{th} = -int B_phi^T e_o (C_oo)^-1 (C^E S_th)_o dOmega` (only out-of-plane `yy` eliminated in 2D)
                if mat.elec_active && mat.c6[2][2].abs() > 1e-30 && (mat.e[0][2] != 0.0 || mat.e[1][2] != 0.0) {
                    let c_eth_o: f64 = (0..4).map(|k| mat.c6[2][k] * eth[k]).sum();
                    let s_o_th = c_eth_o / mat.c6[2][2];
                    for p in 0..2 {
                        let wd = -w_vol * mat.e[p][2] * s_o_th;
                        for a in 0..nloc {
                            fe_phi[a] += wd * grad[a * 2 + p];
                        }
                    }
                }
            }
            Plane::Strain | Plane::Generalized => {
                for i in 0..nd {
                    let mut fu = 0.0;
                    for (s_in, &row_idx) in [0usize, 1, 3].iter().enumerate() {
                        let sig_s: f64 = (0..4).map(|k| mat.c6[row_idx][k] * eth[k]).sum();
                        fu += b[s_in * nd + i] * sig_s;
                    }
                    fe_u[i] += w_vol * fu;
                }
            }
        }
    } else {
        for i in 0..nd {
            let mut fu = 0.0;
            for s in 0..6 {
                let sig_s: f64 = (0..6).map(|t| mat.c6[s][t] * eth[t]).sum();
                fu += b[s * nd + i] * sig_s;
            }
            fe_u[i] += w_vol * fu;
        }
    }
}

fn flatten_piezo_cell_dofs<F>(
    nc: usize,
    d: usize,
    n_u_nodes: usize,
    n_mech: usize,
    node_to_u: &[usize],
    cell_labels: &[i32],
    mats: CellRef<'_, PiezoCellMat>,
    mut with_nodes: F,
) -> (Vec<usize>, Vec<u32>, usize)
where
    F: FnMut(usize, &mut Vec<usize>),
{
    let mut nodes = Vec::new();
    flatten_u32_dofs(nc, |ci, out| {
        let mat = mats.get_cell(cell_labels, ci);
        if !mat.mech_active && !mat.elec_active {
            return;
        }
        nodes.clear();
        with_nodes(ci, &mut nodes);
        let nloc = nodes.len();
        out.reserve((if mat.mech_active { d * nloc } else { 0 }) + (if mat.elec_active { nloc } else { 0 }));
        if mat.mech_active {
            for comp in 0..d {
                for &gd in &nodes {
                    let ug = node_to_u[gd];
                    debug_assert_ne!(ug, usize::MAX);
                    out.push(u32::try_from(comp * n_u_nodes + ug).expect("piezo u DOF overflows u32"));
                }
            }
        }
        if mat.elec_active {
            for &gd in &nodes {
                out.push(u32::try_from(n_mech + gd).expect("piezo phi DOF overflows u32"));
            }
        }
    })
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn pack_piezo_cell_block<T: Copy>(
    mat: &PiezoCellMat,
    nloc: usize,
    d: usize,
    ke_uu: &[T],
    ke_up: &[T],
    ke_pp: &[T],
    out: &mut [T],
) {
    let nd = d * nloc;
    if mat.mech_active && mat.elec_active {
        let nb = nd + nloc;
        for i in 0..nd {
            out[i * nb + i] = ke_uu[i * nd + i];
            for j in (i + 1)..nd {
                let v = ke_uu[i * nd + j];
                out[i * nb + j] = v;
                out[j * nb + i] = v;
            }
            for c_idx in 0..nloc {
                let v = ke_up[i * nloc + c_idx];
                out[i * nb + (nd + c_idx)] = v;
                out[(nd + c_idx) * nb + i] = v;
            }
        }
        for a in 0..nloc {
            out[(nd + a) * nb + (nd + a)] = ke_pp[a * nloc + a];
            for b_idx in (a + 1)..nloc {
                let v = ke_pp[a * nloc + b_idx];
                out[(nd + a) * nb + (nd + b_idx)] = v;
                out[(nd + b_idx) * nb + (nd + a)] = v;
            }
        }
    } else if mat.mech_active {
        for i in 0..nd {
            out[i * nd + i] = ke_uu[i * nd + i];
            for j in (i + 1)..nd {
                let v = ke_uu[i * nd + j];
                out[i * nd + j] = v;
                out[j * nd + i] = v;
            }
        }
    } else if mat.elec_active {
        for a in 0..nloc {
            out[a * nloc + a] = ke_pp[a * nloc + a];
            for b_idx in (a + 1)..nloc {
                let v = ke_pp[a * nloc + b_idx];
                out[a * nloc + b_idx] = v;
                out[b_idx * nloc + a] = v;
            }
        }
    }
}

/// Deterministic chunked parallel real coupled matrix assembly on [`SimplexMesh`] accepting [`CellRef`].
pub(crate) fn assemble_piezo_real_simplex_ref(
    mesh: &SimplexMesh,
    mats: CellRef<'_, PiezoCellMat>,
    order: usize,
    plane: Plane,
    thickness: f64,
) -> RCsr {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let (n_u_nodes, _u_nodes, node_to_u) =
        build_u_submesh_ref(n1, &mesh.cell_labels, mats, &|ci, out| mesh.cell_dofs(ci, order, out));
    let n_mech = d * n_u_nodes;
    let n = n_mech + n1;
    let nc = mesh.n_cells();
    let thk = if d == 2 { thickness } else { 1.0 };
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };

    let (ptrs, flat, max_nb) =
        flatten_piezo_cell_dofs(nc, d, n_u_nodes, n_mech, &node_to_u, &mesh.cell_labels, mats, |ci, out| {
            mesh.cell_dofs(ci, order, out)
        });

    struct Scratch {
        grad: Vec<f64>,
        b: Vec<f64>,
        ke_uu: Vec<f64>,
        ke_up: Vec<f64>,
        ke_pp: Vec<f64>,
    }

    let [k] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| ptrs[ci + 1] > ptrs[ci],
        || Scratch {
            grad: vec![0.0; nloc * d],
            b: vec![0.0; ns * nd],
            ke_uu: vec![0.0; nd * nd],
            ke_up: vec![0.0; nd * nloc],
            ke_pp: vec![0.0; nloc * nloc],
        },
        |ci, [ke], s| {
            let mat = mats.get_cell(&mesh.cell_labels, ci);
            s.ke_uu.fill(0.0);
            s.ke_up.fill(0.0);
            s.ke_pp.fill(0.0);
            let vol_thk = geo.vol[ci] * thk;
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, ci, q, &mut s.grad);
                accumulate_piezo_qp_real(
                    mat,
                    d,
                    plane,
                    nloc,
                    &s.grad,
                    re.w[q] * vol_thk,
                    &mut s.b,
                    &mut s.ke_uu,
                    &mut s.ke_up,
                    &mut s.ke_pp,
                );
            }
            pack_piezo_cell_block(mat, nloc, d, &s.ke_uu, &s.ke_up, &s.ke_pp, ke);
        },
    );
    k
}

/// Deterministic chunked parallel real coupled matrix assembly on [`SimplexMesh`].
pub fn assemble_piezo_real_simplex(
    mesh: &SimplexMesh,
    mats: &[PiezoCellMat],
    order: usize,
    plane: Plane,
    thickness: f64,
) -> RCsr {
    assemble_piezo_real_simplex_ref(mesh, CellRef::Slice(mats), order, plane, thickness)
}

/// Deterministic chunked parallel real coupled matrix assembly on [`MixedDiscretisation`]
/// (supporting straight/curved cells and static `InfiniteElement` domains with optional outer exponential Robin).
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_piezo_real_mixed_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: CellRef<'_, PiezoCellMat>,
    plane: Plane,
    thickness: f64,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
    conductor_domains: &[i32],
) -> RCsr {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let (n_u_nodes, _u_nodes, node_to_u) = build_u_submesh_ref(n1, &mixed.cell_labels, mats, &|ci, out| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    });
    let n_mech = d * n_u_nodes;
    let n = n_mech + n1;
    let nc = mixed.n_cells();
    let thk = if d == 2 { thickness } else { 1.0 };
    let ns = if d == 2 { 3 } else { 6 };

    let (ptrs, flat, max_nb) =
        flatten_piezo_cell_dofs(nc, d, n_u_nodes, n_mech, &node_to_u, &mixed.cell_labels, mats, |ci, out| {
            out.extend_from_slice(dof_map.cell_dofs(ci))
        });

    struct Scratch {
        vals: Vec<f64>,
        dxi: Vec<[f64; 3]>,
        sn: Vec<f64>,
        sdn: Vec<[f64; 3]>,
        grad: Vec<f64>,
        b: Vec<f64>,
        ke_uu: Vec<f64>,
        ke_up: Vec<f64>,
        ke_pp: Vec<f64>,
    }

    let [k_vol] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| ptrs[ci + 1] > ptrs[ci],
        || Scratch {
            vals: Vec::new(),
            dxi: Vec::new(),
            sn: Vec::new(),
            sdn: Vec::new(),
            grad: Vec::new(),
            b: Vec::new(),
            ke_uu: Vec::new(),
            ke_up: Vec::new(),
            ke_pp: Vec::new(),
        },
        |ci, [ke], s| {
            let mat = mats.get_cell(&mixed.cell_labels, ci);
            let dom = mixed.cell_labels[ci];
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_ie = ie_domains.contains(dom);
            let deg = if in_ie {
                10
            } else if iso.curved {
                2 * order + 4
            } else {
                2 * order + 2
            };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;

            s.grad.resize(nloc * d, 0.0);
            s.b.resize(ns * nd, 0.0);
            s.ke_uu.clear();
            s.ke_uu.resize(nd * nd, 0.0);
            s.ke_up.clear();
            s.ke_up.resize(nd * nloc, 0.0);
            s.ke_pp.clear();
            s.ke_pp.resize(nloc * nloc, 0.0);

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut s.sn, &mut s.sdn);
                lagrange_shape_into(ct, space, xi, &mut s.vals, &mut s.dxi);
                let w_eff = if in_ie {
                    let ie_j = ie_domains.eval_cell_jacobian(dom, &iso, &jg, &s.sn, &s.sdn, d);
                    for a in 0..nloc {
                        let gp = jg.map_grad(s.dxi[a]);
                        for i in 0..d {
                            let mut acc = 0.0;
                            for k in 0..d {
                                acc += ie_j.j_inv[k][i] * gp[k];
                            }
                            s.grad[a * d + i] = acc;
                        }
                    }
                    wq * jg.det.abs() * ie_j.det * thk
                } else {
                    for a in 0..nloc {
                        let gp = jg.map_grad(s.dxi[a]);
                        s.grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                    }
                    wq * jg.det.abs() * thk
                };
                accumulate_piezo_qp_real(
                    mat,
                    d,
                    plane,
                    nloc,
                    &s.grad,
                    w_eff,
                    &mut s.b,
                    &mut s.ke_uu,
                    &mut s.ke_up,
                    &mut s.ke_pp,
                );
            }
            pack_piezo_cell_block(mat, nloc, d, &s.ke_uu, &s.ke_up, &s.ke_pp, ke);
        },
    );

    if !ie_domains.has_exponential_robin() {
        return k_vol;
    }

    // Mechanical spring Robin on outer faces of Exponential IE
    let c6_tbl: Option<DomainTable<M6>> = match mats {
        CellRef::Domain(tbl) => Some(tbl.map(|m| m.c6)),
        CellRef::Slice(_) => None,
    };
    let c6_vec: Vec<M6> = match mats {
        CellRef::Domain(_) => Vec::new(),
        CellRef::Slice(s) => s.iter().map(|m| m.c6).collect(),
    };
    let c6_ref = match &c6_tbl {
        Some(tbl) => CellRef::Domain(tbl),
        None => CellRef::Slice(&c6_vec),
    };
    let k_mech_robin = assemble_exponential_ie_robin_ref(mixed, dof_map, c6_ref, ie_domains, inactive, thk);

    // Electrical 1/R_tilde decay Robin on outer faces of Exponential IE (`-(n . eps . n / R_tilde) phi`)
    let mut k_elec_coo = Coo::new(n, n);
    let faces = collect_exponential_ie_faces(mixed, ie_domains, &[], conductor_domains);
    if !faces.is_empty() {
        let deg = 2 * order + 4;
        let mut fdofs = Vec::new();
        for (ci, ft, fv) in faces {
            let eps_m3 = mats.get_cell(&mixed.cell_labels, ci).eps_re;
            raw_face_dofs(mixed, dof_map, ft, &fv, &mut fdofs);
            let nloc = fdofs.len();
            let rule = facet_rule_mixed(ft, deg);
            let mut blk = vec![0.0; nloc * nloc];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x_m, ds, n_hat) = eval_raw_face_jacobian(mixed, ft, &fv, xi);
                if ds <= 0.0 {
                    continue;
                }
                let x_w = wafer_point(&x_m[..d], d);
                let ie_j = ie_domains.eval_jacobian(mixed.cell_labels[ci], x_w, d);
                let mut n_tilde = [0.0; 3];
                for i in 0..d {
                    let s: f64 = (0..d).map(|k| ie_j.j_inv[k][i] * n_hat[k]).sum();
                    n_tilde[i] = ie_j.det.abs() * s;
                }
                let area_scale = (0..d).map(|i| n_tilde[i] * n_tilde[i]).sum::<f64>().sqrt();
                if area_scale <= 0.0 {
                    continue;
                }
                let nn: [f64; 3] = std::array::from_fn(|i| if i < d { n_tilde[i] / area_scale } else { 0.0 });
                let mut eps_n = 0.0;
                for i in 0..d {
                    for j in 0..d {
                        eps_n += nn[i] * eps_m3[i][j] * nn[j];
                    }
                }
                let coeff = wq * ds * area_scale * thk * eps_n / ie_j.r_tilde.max(1e-30);
                let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
                for a in 0..nloc {
                    let wa = coeff * nv[a];
                    for b in a..nloc {
                        blk[a * nloc + b] -= wa * nv[b];
                    }
                }
            }
            for a in 0..nloc {
                let ra = n_mech + fdofs[a];
                for b in a..nloc {
                    let v = blk[a * nloc + b];
                    if v != 0.0 {
                        let cb = n_mech + fdofs[b];
                        k_elec_coo.push(ra, cb, v);
                        if a != b {
                            k_elec_coo.push(cb, ra, v);
                        }
                    }
                }
            }
        }
    }

    // Pad mechanical Robin `(d*n1)` into `n_tot` via `node_to_u`
    let mut k_mr_coo = Coo::new(n, n);
    for r in 0..k_mech_robin.nrows() {
        let comp_r = r / n1;
        let ur = node_to_u[r % n1];
        if ur == usize::MAX {
            continue;
        }
        let r_sub = comp_r * n_u_nodes + ur;
        let (cols, vals) = k_mech_robin.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            let c_full = col as usize;
            let comp_c = c_full / n1;
            let uc = node_to_u[c_full % n1];
            if uc != usize::MAX {
                k_mr_coo.push(r_sub, comp_c * n_u_nodes + uc, val);
            }
        }
    }
    let k_mr_padded = k_mr_coo.to_csr();
    let k_er = k_elec_coo.to_csr();
    RCsr::axpby(1.0, &RCsr::axpby(1.0, &k_vol, 1.0, &k_mr_padded), 1.0, &k_er)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_piezo_real_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: &[PiezoCellMat],
    plane: Plane,
    thickness: f64,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
    conductor_domains: &[i32],
) -> RCsr {
    assemble_piezo_real_mixed_ref(
        mixed,
        dof_map,
        CellRef::Slice(mats),
        plane,
        thickness,
        ie_domains,
        inactive,
        conductor_domains,
    )
}

fn thermal_load_piezo_simplex(
    mesh: &SimplexMesh,
    mats: &[PiezoCellMat],
    alpha: &[M3],
    t_field: &[f64],
    t_ref: f64,
    order: usize,
    plane: Plane,
    thickness: f64,
) -> Vec<f64> {
    let d = mesh.dim;
    let re = RefElement::new(d, order, 2 * order);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };
    let n1 = mesh.n_dofs(order);
    let (n_u_nodes, _u_nodes, node_to_u) = build_u_submesh(n1, mats, &|ci, out| mesh.cell_dofs(ci, order, out));
    let n_mech = d * n_u_nodes;
    let n = n_mech + n1;
    let nc = mesh.n_cells();
    let thk = if d == 2 { thickness } else { 1.0 };

    let chunk_size = 512usize;
    let nchunks = nc.div_ceil(chunk_size).max(1);
    let parts = par::chunk_map(nchunks, par::worth_parallel(nc), |cid| {
        let mut f = vec![0.0; n];
        let mut scratch = Vec::new();
        let mut grad = vec![0.0; nloc * d];
        let mut b = vec![0.0; ns * nd];
        let mut fe_u = vec![0.0; nd];
        let mut fe_p = vec![0.0; nloc];

        let c0 = cid * chunk_size;
        let c1 = ((cid + 1) * chunk_size).min(nc);
        for ci in c0..c1 {
            let mat = &mats[ci];
            if !mat.mech_active {
                continue;
            }
            mesh.cell_dofs(ci, order, &mut scratch);
            fe_u.fill(0.0);
            fe_p.fill(0.0);
            let vol_thk = geo.vol[ci] * thk;
            for q in 0..re.w.len() {
                let tq: f64 = (0..nloc).map(|a| re.n[q][a] * t_field[scratch[a]]).sum();
                shape_gradients(&re, &geo, ci, q, &mut grad);
                accumulate_piezo_thermal_qp(
                    mat,
                    d,
                    plane,
                    nloc,
                    &grad,
                    &alpha[ci],
                    tq - t_ref,
                    re.w[q] * vol_thk,
                    &mut b,
                    &mut fe_u,
                    &mut fe_p,
                );
            }
            for comp in 0..d {
                for a in 0..nloc {
                    f[comp * n_u_nodes + node_to_u[scratch[a]]] += fe_u[comp * nloc + a];
                }
            }
            if mat.elec_active {
                for a in 0..nloc {
                    f[n_mech + scratch[a]] += fe_p[a];
                }
            }
        }
        f
    });

    let mut out = vec![0.0; n];
    for p in parts {
        for i in 0..n {
            out[i] += p[i];
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn thermal_load_piezo_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: &[PiezoCellMat],
    alpha: &[M3],
    t_field: &[f64],
    t_ref: f64,
    plane: Plane,
    thickness: f64,
    ie_domains: &ResolvedIeDomains,
) -> Vec<f64> {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let (n_u_nodes, _u_nodes, node_to_u) = build_u_submesh(n1, mats, &|ci, out| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    });
    let n_mech = d * n_u_nodes;
    let n = n_mech + n1;
    let nc = mixed.n_cells();
    let thk = if d == 2 { thickness } else { 1.0 };
    let ns = if d == 2 { 3 } else { 6 };

    let chunk_size = 256usize;
    let nchunks = nc.div_ceil(chunk_size).max(1);
    let parts = par::chunk_map(nchunks, par::worth_parallel(nc), |cid| {
        let mut f = vec![0.0; n];
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut grad = Vec::new();
        let mut b = Vec::new();
        let mut fe_u = Vec::new();
        let mut fe_p = Vec::new();

        let c0 = cid * chunk_size;
        let c1 = ((cid + 1) * chunk_size).min(nc);
        for ci in c0..c1 {
            let mat = &mats[ci];
            if !mat.mech_active {
                continue;
            }
            let dom = mixed.cell_labels[ci];
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_ie = ie_domains.contains(dom);
            let deg = if in_ie {
                10
            } else if iso.curved {
                2 * order + 4
            } else {
                2 * order + 2
            };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;

            grad.resize(nloc * d, 0.0);
            b.resize(ns * nd, 0.0);
            fe_u.fill(0.0);
            fe_u.resize(nd, 0.0);
            fe_p.fill(0.0);
            fe_p.resize(nloc, 0.0);

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                let tq: f64 = cdofs.iter().enumerate().map(|(a, &gd)| vals[a] * t_field[gd]).sum();
                let w_vol = if in_ie {
                    let ie_j = ie_domains.eval_cell_jacobian(dom, &iso, &jg, &sn, &sdn, d);
                    for a in 0..nloc {
                        let gp = jg.map_grad(dxi[a]);
                        for i in 0..d {
                            let mut acc = 0.0;
                            for k in 0..d {
                                acc += ie_j.j_inv[k][i] * gp[k];
                            }
                            grad[a * d + i] = acc;
                        }
                    }
                    wq * jg.det.abs() * ie_j.det * thk
                } else {
                    for a in 0..nloc {
                        let gp = jg.map_grad(dxi[a]);
                        grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                    }
                    wq * jg.det.abs() * thk
                };
                accumulate_piezo_thermal_qp(
                    mat,
                    d,
                    plane,
                    nloc,
                    &grad,
                    &alpha[ci],
                    tq - t_ref,
                    w_vol,
                    &mut b,
                    &mut fe_u,
                    &mut fe_p,
                );
            }
            for comp in 0..d {
                for a in 0..nloc {
                    f[comp * n_u_nodes + node_to_u[cdofs[a]]] += fe_u[comp * nloc + a];
                }
            }
            if mat.elec_active {
                for a in 0..nloc {
                    f[n_mech + cdofs[a]] += fe_p[a];
                }
            }
        }
        f
    });

    let mut out = vec![0.0; n];
    for p in parts {
        for i in 0..n {
            out[i] += p[i];
        }
    }
    out
}

fn check_static_mech_support(spec: &Problem, has_exp_robin: bool) -> Result<(), String> {
    let has_mech_fixed = spec.bcs.iter().any(|bc| match bc.kind {
        BcKind::Fixed { fixed, .. } => fixed.iter().any(|&f| f),
        BcKind::Symmetry { .. } | BcKind::Roller | BcKind::Pinned => true,
        _ => false,
    });
    if !has_mech_fixed && !has_exp_robin && spec.infinite_elements.is_empty() {
        return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
    }
    Ok(())
}

/// Assembles Stage 1 static coupled piezoelectric problem on [`SimplexMesh`].
pub fn assemble_piezo_static_simplex(mesh: &SimplexMesh, spec: &Problem) -> Result<PiezoStaticAssembly, String> {
    crate::problem::check_simplex_straight(mesh)?;
    if !matches!(spec.study, Study::Static) {
        return Err("assemble_piezo_static requires Study::Static".into());
    }
    if spec.plane == Plane::Generalized {
        return Err(
            "unsupported: plane = 'generalized' with static piezoelectric coupling is not supported (2D generalized plane strain (ux, uz, uy) is supported for 'eigenfrequency' via cross_section::solve_generalized_eigen and 'modes')"
                .into(),
        );
    }
    check_labels_simplex(mesh, spec)?;
    check_static_mech_support(spec, false)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;

    let d = mesh.dim;
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let thk = if d == 2 { spec.thickness } else { 1.0 };

    let (by_dom, mats) = resolve_piezo_mats_simplex(mesh, spec, false)?;
    let get_cell = |ci: usize, out: &mut Vec<usize>| {
        mesh.cell_dofs(ci, order, out);
    };
    let get_bd = |labels: &[i32]| boundary_dofs(mesh, labels, order);
    let get_cd = |labels: &[i32]| collect_conductor_domain_dofs_simplex(mesh, order, labels);
    let constraints = build_piezo_constraints(
        d,
        n1,
        spec,
        &mesh.cell_labels,
        CellRef::Slice(&mats),
        &get_cell,
        &get_bd,
        &get_cd,
        Vec::new(),
        Vec::new(),
        Vec::new(),
    )?;

    let k_full = assemble_piezo_real_simplex(mesh, &mats, order, spec.plane, spec.thickness);
    let k_red = congruence_real(&constraints.red_all, &k_full)?;

    let mut f_full_nodes = vec![0.0; (d + 1) * n1];
    add_load_bcs_simplex(mesh, &spec.bcs, thk, order, &mut f_full_nodes)?;
    for bc in &spec.bcs {
        if let BcKind::SurfaceCharge(sigma_s) = &bc.kind {
            if *sigma_s != 0.0 {
                let qc = -sigma_s * thk;
                add_boundary_load(mesh, &bc.labels, &|_| qc, order, &mut f_full_nodes, d + 1, d);
            }
        }
    }
    let mut f_mech_elec = constraints.restrict_full_vec(&f_full_nodes);
    for el in &constraints.electrodes {
        if let (true, Some(q), Some(root)) = (el.is_floating, el.prescribed_charge, el.root_dof) {
            if q != 0.0 {
                f_mech_elec[constraints.n_mech + root] -= q;
            }
        }
    }

    let mut thermal = None;
    let mut f_th = vec![0.0; constraints.n_tot];
    if let Some(th) = &spec.thermal {
        let inactive_mech: Vec<i32> = by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom).collect();
        let alpha: Vec<M3> = spec
            .materials
            .cell_tensor_skipping(mesh, TensorKind::Expansion, Some(0.0), &inactive_mech)?
            .iter()
            .map(|a| plane_tensor(a, d))
            .collect();
        let t = match &th.source {
            ThermalSource::Uniform(tv) => vec![*tv; n1],
            ThermalSource::Imported(t) if t.len() == n1 => t.clone(),
            ThermalSource::Imported(_) => {
                return Err("no heat-transfer result on this mesh and element order; solve Heat transfer first".into())
            }
        };
        f_th = thermal_load_piezo_simplex(mesh, &mats, &alpha, &t, th.t_ref, order, spec.plane, spec.thickness);
        thermal = Some(Thermal { alpha, t, tref: th.t_ref });
    }

    let f_full: Vec<f64> = f_mech_elec.iter().zip(&f_th).map(|(&a, &b)| a + b).collect();
    let g_real: Vec<f64> = constraints.g_all.iter().map(|z| z.re).collect();
    let rhs_red = constraints.red_all.lift_rhs(&k_full, &f_full, &g_real);

    Ok(PiezoStaticAssembly {
        constraints,
        mats,
        by_dom,
        k_full,
        k_red,
        f_full,
        f_mech_elec_load_only: f_mech_elec,
        f_th_only: f_th,
        rhs_red,
        thermal,
        ie_domains: ResolvedIeDomains::default(),
        diagnostics: Vec::new(),
    })
}

/// Assembles Stage 1 static coupled piezoelectric problem natively on [`MixedDiscretisation`].
pub fn assemble_piezo_static_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
) -> Result<PiezoStaticAssembly, String> {
    if !matches!(spec.study, Study::Static) {
        return Err("assemble_piezo_static_mixed requires Study::Static".into());
    }
    if spec.plane == Plane::Generalized {
        return Err(
            "unsupported: plane = 'generalized' with static piezoelectric coupling is not supported (2D generalized plane strain (ux, uz, uy) is supported for 'eigenfrequency' via cross_section::solve_generalized_eigen_mixed and 'modes')"
                .into(),
        );
    }
    mixed_check_boundary_labels(mixed, &spec.bcs)?;

    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let thk = if d == 2 { spec.thickness } else { 1.0 };

    let ie_domains = ResolvedIeDomains::from_mixed(mixed, spec);
    check_static_mech_support(spec, ie_domains.has_exponential_robin())?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;

    let (by_dom, mats) = resolve_piezo_mats_mixed(mixed, spec, false)?;
    let ie_clamped = ie_domains.outer_clamped_dofs(mixed, dof_map, spec);
    let conductor_domains = spec.conductor_domains();
    let ie_robin_nodes: Vec<usize> = if ie_domains.has_exponential_robin() {
        let mut s = BTreeSet::new();
        let mut fdofs = Vec::new();
        for (_ci, ft, fv) in collect_exponential_ie_faces(mixed, &ie_domains, &[], &conductor_domains) {
            raw_face_dofs(mixed, dof_map, ft, &fv, &mut fdofs);
            s.extend(fdofs.iter().copied());
        }
        s.into_iter().collect()
    } else {
        Vec::new()
    };

    let get_cell = |ci: usize, out: &mut Vec<usize>| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    };
    let get_bd = |labels: &[i32]| dof_map.boundary_dofs(mixed, labels);
    let get_cd = |labels: &[i32]| collect_conductor_domain_dofs_mixed(mixed, dof_map, labels);
    let constraints = build_piezo_constraints(
        d,
        n1,
        spec,
        &mixed.cell_labels,
        CellRef::Slice(&mats),
        &get_cell,
        &get_bd,
        &get_cd,
        ie_clamped,
        ie_robin_nodes,
        Vec::new(),
    )?;

    let inactive_mech: Vec<i32> = by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom).collect();
    let k_full = assemble_piezo_real_mixed(
        mixed,
        dof_map,
        &mats,
        spec.plane,
        spec.thickness,
        &ie_domains,
        &inactive_mech,
        &constraints.conductor_domains,
    );
    let k_red = congruence_real(&constraints.red_all, &k_full)?;

    let mut f_full_nodes = vec![0.0; (d + 1) * n1];
    add_load_bcs_mixed(mixed, dof_map, &spec.bcs, thk, &mut f_full_nodes)?;
    for bc in &spec.bcs {
        if let BcKind::SurfaceCharge(sigma_s) = &bc.kind {
            if *sigma_s != 0.0 {
                let qc = -sigma_s * thk;
                add_boundary_load_mixed(mixed, dof_map, &bc.labels, qc, &mut f_full_nodes[d * n1..(d + 1) * n1], 0);
            }
        }
    }
    let mut f_mech_elec = constraints.restrict_full_vec(&f_full_nodes);
    for el in &constraints.electrodes {
        if let (true, Some(q), Some(root)) = (el.is_floating, el.prescribed_charge, el.root_dof) {
            if q != 0.0 {
                f_mech_elec[constraints.n_mech + root] -= q;
            }
        }
    }

    let mut thermal = None;
    let mut f_th = vec![0.0; constraints.n_tot];
    if let Some(th) = &spec.thermal {
        let all_alpha = mixed_cell_tensor(&spec.materials, mixed, TensorKind::Expansion, Some(0.0))?;
        let alpha: Vec<M3> = (0..mixed.n_cells())
            .map(|ci| if !mats[ci].mech_active { [[0.0; 3]; 3] } else { plane_tensor(&all_alpha[ci], d) })
            .collect();
        let t = match &th.source {
            ThermalSource::Uniform(tv) => vec![*tv; n1],
            ThermalSource::Imported(t) if t.len() == n1 => t.clone(),
            ThermalSource::Imported(_) => {
                return Err("no heat-transfer result on this mesh and element order; solve Heat transfer first".into())
            }
        };
        f_th = thermal_load_piezo_mixed(
            mixed,
            dof_map,
            &mats,
            &alpha,
            &t,
            th.t_ref,
            spec.plane,
            spec.thickness,
            &ie_domains,
        );
        thermal = Some(Thermal { alpha, t, tref: th.t_ref });
    }

    let f_full: Vec<f64> = f_mech_elec.iter().zip(&f_th).map(|(&a, &b)| a + b).collect();
    let g_real: Vec<f64> = constraints.g_all.iter().map(|z| z.re).collect();
    let rhs_red = constraints.red_all.lift_rhs(&k_full, &f_full, &g_real);
    let diagnostics = ie_domains.diagnostics.clone();

    Ok(PiezoStaticAssembly {
        constraints,
        mats,
        by_dom,
        k_full,
        k_red,
        f_full,
        f_mech_elec_load_only: f_mech_elec,
        f_th_only: f_th,
        rhs_red,
        thermal,
        ie_domains,
        diagnostics,
    })
}

fn assemble_piezo_complex_simplex_ref(
    mesh: &SimplexMesh,
    mats: CellRef<'_, PiezoCellMat>,
    order: usize,
    plane: Plane,
    thickness: f64,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let (n_u_nodes, _u_nodes, node_to_u) =
        build_u_submesh_ref(n1, &mesh.cell_labels, mats, &|ci, out| mesh.cell_dofs(ci, order, out));
    let n_mech = d * n_u_nodes;
    let n = n_mech + n1;
    let nc = mesh.n_cells();
    let thk = if d == 2 { thickness } else { 1.0 };
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let re_pml = RefElement::new(d, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };

    let (ptrs, flat, max_nb) =
        flatten_piezo_cell_dofs(nc, d, n_u_nodes, n_mech, &node_to_u, &mesh.cell_labels, mats, |ci, out| {
            mesh.cell_dofs(ci, order, out)
        });

    struct Scratch {
        grad: Vec<f64>,
        gc: Vec<C>,
        bc: Vec<C>,
        ke_uu: Vec<C>,
        ke_up: Vec<C>,
        ke_pp: Vec<C>,
    }

    let [k] = assemble_static_sym::<C, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| ptrs[ci + 1] > ptrs[ci],
        || Scratch {
            grad: vec![0.0; nloc * d],
            gc: vec![c(0.0, 0.0); nloc * d],
            bc: vec![c(0.0, 0.0); ns * nd],
            ke_uu: vec![c(0.0, 0.0); nd * nd],
            ke_up: vec![c(0.0, 0.0); nd * nloc],
            ke_pp: vec![c(0.0, 0.0); nloc * nloc],
        },
        |ci, [ke], s| {
            let mat = mats.get_cell(&mesh.cell_labels, ci);
            let dom = mesh.cell_labels[ci];
            s.ke_uu.fill(c(0.0, 0.0));
            s.ke_up.fill(c(0.0, 0.0));
            s.ke_pp.fill(c(0.0, 0.0));
            let vol_thk = geo.vol[ci] * thk;
            if resolved_pml.contains(dom) {
                let cv = mesh.cell(ci);
                for q in 0..re_pml.w.len() {
                    shape_gradients(&re_pml, &geo, ci, q, &mut s.grad);
                    let lam = simplex_barycentric(&re_pml, q, d, order);
                    let mut x_phys = [0.0; 3];
                    for corner in 0..=d {
                        let pt = mesh.point(cv[corner] as usize);
                        for k in 0..d {
                            x_phys[k] += lam[corner] * pt[k];
                        }
                    }
                    let x_w = wafer_point(&x_phys[..d], d);
                    let (jac, loss) = resolved_pml.eval_jacobian(dom, x_w, d, false);
                    for a in 0..nloc {
                        for i in 0..d {
                            let mut acc = c(0.0, 0.0);
                            for k in 0..d {
                                acc += jac.j_inv[k][i] * s.grad[a * d + k];
                            }
                            s.gc[a * d + i] = acc;
                        }
                    }
                    let w_coup = jac.det * (re_pml.w[q] * vol_thk);
                    let w_k = w_coup * loss;
                    accumulate_piezo_qp_complex(
                        mat,
                        d,
                        plane,
                        nloc,
                        &s.gc,
                        w_k,
                        w_coup,
                        &mut s.bc,
                        &mut s.ke_uu,
                        &mut s.ke_up,
                        &mut s.ke_pp,
                    );
                }
            } else {
                for q in 0..re.w.len() {
                    shape_gradients(&re, &geo, ci, q, &mut s.grad);
                    for a in 0..nloc * d {
                        s.gc[a] = c(s.grad[a], 0.0);
                    }
                    let w = c(re.w[q] * vol_thk, 0.0);
                    accumulate_piezo_qp_complex(
                        mat,
                        d,
                        plane,
                        nloc,
                        &s.gc,
                        w,
                        w,
                        &mut s.bc,
                        &mut s.ke_uu,
                        &mut s.ke_up,
                        &mut s.ke_pp,
                    );
                }
            }
            pack_piezo_cell_block(mat, nloc, d, &s.ke_uu, &s.ke_up, &s.ke_pp, ke);
        },
    );
    k
}

fn assemble_piezo_complex_mixed_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: CellRef<'_, PiezoCellMat>,
    plane: Plane,
    thickness: f64,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let (n_u_nodes, _u_nodes, node_to_u) = build_u_submesh_ref(n1, &mixed.cell_labels, mats, &|ci, out| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    });
    let n_mech = d * n_u_nodes;
    let n = n_mech + n1;
    let nc = mixed.n_cells();
    let thk = if d == 2 { thickness } else { 1.0 };
    let ns = if d == 2 { 3 } else { 6 };

    let (ptrs, flat, max_nb) =
        flatten_piezo_cell_dofs(nc, d, n_u_nodes, n_mech, &node_to_u, &mixed.cell_labels, mats, |ci, out| {
            out.extend_from_slice(dof_map.cell_dofs(ci))
        });

    struct Scratch {
        vals: Vec<f64>,
        dxi: Vec<[f64; 3]>,
        sn: Vec<f64>,
        sdn: Vec<[f64; 3]>,
        gc: Vec<C>,
        bc: Vec<C>,
        ke_uu: Vec<C>,
        ke_up: Vec<C>,
        ke_pp: Vec<C>,
    }

    let [k] = assemble_static_sym::<C, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| ptrs[ci + 1] > ptrs[ci],
        || Scratch {
            vals: Vec::new(),
            dxi: Vec::new(),
            sn: Vec::new(),
            sdn: Vec::new(),
            gc: Vec::new(),
            bc: Vec::new(),
            ke_uu: Vec::new(),
            ke_up: Vec::new(),
            ke_pp: Vec::new(),
        },
        |ci, [ke], s| {
            let mat = mats.get_cell(&mixed.cell_labels, ci);
            let dom = mixed.cell_labels[ci];
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_pml = resolved_pml.contains(dom);
            let deg = if in_pml || iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;

            s.gc.resize(nloc * d, c(0.0, 0.0));
            s.bc.resize(ns * nd, c(0.0, 0.0));
            s.ke_uu.clear();
            s.ke_uu.resize(nd * nd, c(0.0, 0.0));
            s.ke_up.clear();
            s.ke_up.resize(nd * nloc, c(0.0, 0.0));
            s.ke_pp.clear();
            s.ke_pp.resize(nloc * nloc, c(0.0, 0.0));

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut s.sn, &mut s.sdn);
                lagrange_shape_into(ct, space, xi, &mut s.vals, &mut s.dxi);
                let (w_k, w_coup) = if in_pml {
                    let x_w = wafer_point(&jg.x[..d], d);
                    let (jac, loss) = resolved_pml.eval_jacobian(dom, x_w, d, false);
                    for a in 0..nloc {
                        let gp = jg.map_grad(s.dxi[a]);
                        for i in 0..d {
                            let mut acc = c(0.0, 0.0);
                            for k in 0..d {
                                acc += jac.j_inv[k][i] * grad_k(gp, k);
                            }
                            s.gc[a * d + i] = acc;
                        }
                    }
                    let wc = jac.det * (wq * jg.det.abs() * thk);
                    (wc * loss, wc)
                } else {
                    for a in 0..nloc {
                        let gp = jg.map_grad(s.dxi[a]);
                        for i in 0..d {
                            s.gc[a * d + i] = c(gp[i], 0.0);
                        }
                    }
                    let w = c(wq * jg.det.abs() * thk, 0.0);
                    (w, w)
                };
                accumulate_piezo_qp_complex(
                    mat,
                    d,
                    plane,
                    nloc,
                    &s.gc,
                    w_k,
                    w_coup,
                    &mut s.bc,
                    &mut s.ke_uu,
                    &mut s.ke_up,
                    &mut s.ke_pp,
                );
            }
            pack_piezo_cell_block(mat, nloc, d, &s.ke_uu, &s.ke_up, &s.ke_pp, ke);
        },
    );
    k
}

#[inline]
fn grad_k(gp: [f64; 3], k: usize) -> f64 {
    gp[k]
}

fn assemble_pml_mass_simplex_ref(
    mesh: &SimplexMesh,
    rho: CellRef<'_, f64>,
    order: usize,
    thickness: f64,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let thk = if d == 2 { thickness } else { 1.0 };
    let rm = RefElement::new(d, order, 2 * order);
    let re_pml = RefElement::new(d, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = rm.nloc;

    let mut mloc = vec![0.0; nloc * nloc];
    for q in 0..rm.w.len() {
        for a in 0..nloc {
            for b in 0..nloc {
                mloc[a * nloc + b] += rm.w[q] * rm.n[q][a] * rm.n[q][b];
            }
        }
    }

    let nc = mesh.n_cells();
    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |ci, out| {
        let mut cdofs = Vec::new();
        mesh.cell_dofs(ci, order, &mut cdofs);
        out.extend(cdofs[..nloc].iter().map(|&gd| u32::try_from(gd).expect("PML mass DOF overflows u32")));
    });

    let [m1] = assemble_static_sym::<C, 1, _, _, _, _, _>(
        n1,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| *rho.get_cell(&mesh.cell_labels, ci) > 0.0,
        || (),
        |ci, [me], _| {
            let rho_c = *rho.get_cell(&mesh.cell_labels, ci);
            let dom = mesh.cell_labels[ci];
            let vol_thk = geo.vol[ci] * thk;
            if resolved_pml.contains(dom) {
                let cv = mesh.cell(ci);
                for q in 0..re_pml.w.len() {
                    let lam = simplex_barycentric(&re_pml, q, d, order);
                    let mut x_phys = [0.0; 3];
                    for corner in 0..=d {
                        let pt = mesh.point(cv[corner] as usize);
                        for k in 0..d {
                            x_phys[k] += lam[corner] * pt[k];
                        }
                    }
                    let x_w = wafer_point(&x_phys[..d], d);
                    let (jac, _) = resolved_pml.eval_jacobian(dom, x_w, d, false);
                    let w_m = jac.det * (re_pml.w[q] * vol_thk * rho_c);
                    for a in 0..nloc {
                        for b in a..nloc {
                            me[a * nloc + b] += w_m * (re_pml.n[q][a] * re_pml.n[q][b]);
                        }
                    }
                }
                mirror_upper_c(nloc, me);
            } else {
                for a in 0..nloc * nloc {
                    me[a] = c(rho_c * vol_thk * mloc[a], 0.0);
                }
            }
        },
    );
    let blocks: Vec<&CCsr> = (0..d).map(|_| &m1).collect();
    CCsr::block_diag(&blocks)
}

fn assemble_pml_mass_mixed_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    rho: CellRef<'_, f64>,
    thickness: f64,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let thk = if d == 2 { thickness } else { 1.0 };
    let nc = mixed.n_cells();

    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |ci, out| {
        out.extend(dof_map.cell_dofs(ci).iter().map(|&gd| u32::try_from(gd).expect("PML mass DOF overflows u32")));
    });

    struct Scratch {
        vals: Vec<f64>,
        dxi: Vec<[f64; 3]>,
        sn: Vec<f64>,
        sdn: Vec<[f64; 3]>,
    }

    let [m1] = assemble_static_sym::<C, 1, _, _, _, _, _>(
        n1,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| *rho.get_cell(&mixed.cell_labels, ci) > 0.0,
        || Scratch { vals: Vec::new(), dxi: Vec::new(), sn: Vec::new(), sdn: Vec::new() },
        |ci, [me], s| {
            let rho_c = *rho.get_cell(&mixed.cell_labels, ci);
            let dom = mixed.cell_labels[ci];
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_pml = resolved_pml.contains(dom);
            let deg = if in_pml || iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let nloc = dof_map.cell_dofs(ci).len();
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut s.sn, &mut s.sdn);
                lagrange_shape_into(ct, space, xi, &mut s.vals, &mut s.dxi);
                let w_m = if in_pml {
                    let x_w = wafer_point(&jg.x[..d], d);
                    let (jac, _) = resolved_pml.eval_jacobian(dom, x_w, d, false);
                    jac.det * (wq * jg.det.abs() * thk * rho_c)
                } else {
                    c(wq * jg.det.abs() * thk * rho_c, 0.0)
                };
                for a in 0..nloc {
                    for b in a..nloc {
                        me[a * nloc + b] += w_m * (s.vals[a] * s.vals[b]);
                    }
                }
            }
            mirror_upper_c(nloc, me);
        },
    );
    let blocks: Vec<&CCsr> = (0..d).map(|_| &m1).collect();
    CCsr::block_diag(&blocks)
}

#[inline]
fn accumulate_viscous_qp_complex(
    dm: &[f64],
    ns: usize,
    d: usize,
    nloc: usize,
    gc: &[C],
    w_k: C,
    bc: &mut [C],
    ke: &mut [C],
) {
    let nd = d * nloc;
    b_matrix_c(gc, nloc, d, bc);
    for r in 0..ns {
        for j in 0..nd {
            let db_rj: C = (0..ns).fold(c(0.0, 0.0), |acc, t| acc + bc[t * nd + j] * dm[r * ns + t]);
            let wb = w_k * db_rj;
            for i in 0..=j {
                ke[i * nd + j] += bc[r * nd + i] * wb;
            }
        }
    }
}

#[inline]
fn mirror_upper_c(n: usize, ke: &mut [C]) {
    for i in 0..n {
        for j in (i + 1)..n {
            ke[j * n + i] = ke[i * n + j];
        }
    }
}

pub(crate) fn assemble_pml_viscous_simplex(
    mesh: &SimplexMesh,
    eta6: CellRef<'_, M6>,
    order: usize,
    plane: Plane,
    thickness: f64,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let n = d * n1;
    let thk = if d == 2 { thickness } else { 1.0 };
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let re_pml = RefElement::new(d, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };
    let nc = mesh.n_cells();

    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |ci, out| {
        let mut cdofs = Vec::new();
        mesh.cell_dofs(ci, order, &mut cdofs);
        out.reserve(d * nloc);
        for comp in 0..d {
            out.extend(
                cdofs[..nloc].iter().map(|&gd| u32::try_from(gd + comp * n1).expect("viscous DOF overflows u32")),
            );
        }
    });

    struct Scratch {
        grad: Vec<f64>,
        gc: Vec<C>,
        bc: Vec<C>,
    }

    let [k] = assemble_static_sym::<C, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| eta6.get_cell(&mesh.cell_labels, ci).iter().flatten().any(|&v| v != 0.0),
        || Scratch { grad: vec![0.0; nloc * d], gc: vec![c(0.0, 0.0); nloc * d], bc: vec![c(0.0, 0.0); ns * nd] },
        |ci, [ke], s| {
            let dom = mesh.cell_labels[ci];
            let mut dm = [0.0_f64; 36];
            let ns_eff = d_matrix_into(eta6.get_cell(&mesh.cell_labels, ci), d, plane, &mut dm);
            let vol_thk = geo.vol[ci] * thk;
            if resolved_pml.contains(dom) {
                let cv = mesh.cell(ci);
                for q in 0..re_pml.w.len() {
                    shape_gradients(&re_pml, &geo, ci, q, &mut s.grad);
                    let lam = simplex_barycentric(&re_pml, q, d, order);
                    let mut x_phys = [0.0; 3];
                    for corner in 0..=d {
                        let pt = mesh.point(cv[corner] as usize);
                        for k in 0..d {
                            x_phys[k] += lam[corner] * pt[k];
                        }
                    }
                    let x_w = wafer_point(&x_phys[..d], d);
                    let (jac, _loss) = resolved_pml.eval_jacobian(dom, x_w, d, false);
                    for a in 0..nloc {
                        for i in 0..d {
                            let mut acc = c(0.0, 0.0);
                            for k in 0..d {
                                acc += jac.j_inv[k][i] * s.grad[a * d + k];
                            }
                            s.gc[a * d + i] = acc;
                        }
                    }
                    let w_eta = jac.det * (re_pml.w[q] * vol_thk);
                    accumulate_viscous_qp_complex(&dm, ns_eff, d, nloc, &s.gc, w_eta, &mut s.bc, ke);
                }
            } else {
                for q in 0..re.w.len() {
                    shape_gradients(&re, &geo, ci, q, &mut s.grad);
                    for a in 0..nloc * d {
                        s.gc[a] = c(s.grad[a], 0.0);
                    }
                    let w_k = c(re.w[q] * vol_thk, 0.0);
                    accumulate_viscous_qp_complex(&dm, ns_eff, d, nloc, &s.gc, w_k, &mut s.bc, ke);
                }
            }
            mirror_upper_c(nd, ke);
        },
    );
    k
}

pub(crate) fn assemble_pml_viscous_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    eta6: CellRef<'_, M6>,
    plane: Plane,
    thickness: f64,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    let thk = if d == 2 { thickness } else { 1.0 };
    let nc = mixed.n_cells();

    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |ci, out| {
        let cdofs = dof_map.cell_dofs(ci);
        out.reserve(d * cdofs.len());
        for comp in 0..d {
            out.extend(cdofs.iter().map(|&gd| u32::try_from(gd + comp * n1).expect("viscous DOF overflows u32")));
        }
    });

    struct Scratch {
        vals: Vec<f64>,
        dxi: Vec<[f64; 3]>,
        sn: Vec<f64>,
        sdn: Vec<[f64; 3]>,
        grad: Vec<f64>,
        gc: Vec<C>,
        bc: Vec<C>,
    }

    let [k] = assemble_static_sym::<C, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| eta6.get_cell(&mixed.cell_labels, ci).iter().flatten().any(|&v| v != 0.0),
        || Scratch {
            vals: Vec::new(),
            dxi: Vec::new(),
            sn: Vec::new(),
            sdn: Vec::new(),
            grad: Vec::new(),
            gc: Vec::new(),
            bc: Vec::new(),
        },
        |ci, [ke], s| {
            let dom = mixed.cell_labels[ci];
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_pml = resolved_pml.contains(dom);
            let deg = if in_pml || iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;
            let mut dm = [0.0_f64; 36];
            let ns = d_matrix_into(eta6.get_cell(&mixed.cell_labels, ci), d, plane, &mut dm);

            s.grad.resize(nloc * d, 0.0);
            s.gc.resize(nloc * d, c(0.0, 0.0));
            s.bc.resize(ns * nd, c(0.0, 0.0));
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut s.sn, &mut s.sdn);
                lagrange_shape_into(ct, space, xi, &mut s.vals, &mut s.dxi);
                for a in 0..nloc {
                    let gp = jg.map_grad(s.dxi[a]);
                    s.grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                }
                let w_eta = if in_pml {
                    let x_w = wafer_point(&jg.x[..d], d);
                    let (jac, _loss) = resolved_pml.eval_jacobian(dom, x_w, d, false);
                    for a in 0..nloc {
                        for i in 0..d {
                            let mut acc = c(0.0, 0.0);
                            for k in 0..d {
                                acc += jac.j_inv[k][i] * s.grad[a * d + k];
                            }
                            s.gc[a * d + i] = acc;
                        }
                    }
                    jac.det * (wq * jg.det.abs() * thk)
                } else {
                    for a in 0..nloc * d {
                        s.gc[a] = c(s.grad[a], 0.0);
                    }
                    c(wq * jg.det.abs() * thk, 0.0)
                };
                accumulate_viscous_qp_complex(&dm, ns, d, nloc, &s.gc, w_eta, &mut s.bc, ke);
            }
            mirror_upper_c(nd, ke);
        },
    );
    k
}

#[allow(clippy::too_many_arguments)]
fn assemble_damping_mech_simplex_ref(
    mesh: &SimplexMesh,
    spec: &Problem,
    constraints: &PiezoConstraints,
    mats: CellRef<'_, PiezoCellMat>,
    rho: CellRef<'_, f64>,
    lrb_labels: &[i32],
    has_visc: bool,
    any_pml: bool,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mesh.dim;
    let thk = if d == 2 { spec.thickness } else { 1.0 };
    let mut c_uu_c = CCsr::zeros(constraints.n_mech, constraints.n_mech);
    if has_visc {
        let eta_tbl: Option<DomainTable<M6>> = match mats {
            CellRef::Domain(tbl) => Some(tbl.map(|m| m.eta)),
            CellRef::Slice(_) => None,
        };
        let eta_vec: Vec<M6> = match mats {
            CellRef::Domain(_) => Vec::new(),
            CellRef::Slice(s) => s.iter().map(|m| m.eta).collect(),
        };
        let eta_ref = match &eta_tbl {
            Some(tbl) => CellRef::Domain(tbl),
            None => CellRef::Slice(&eta_vec),
        };
        let cv = if any_pml {
            constraints.restrict_mech_csr(&assemble_pml_viscous_simplex(
                mesh,
                eta_ref,
                spec.order,
                spec.plane,
                spec.thickness,
                resolved_pml,
            ))
        } else {
            constraints
                .restrict_mech_csr(&assemble_solid_ref(mesh, eta_ref, spec.order, spec.plane, spec.thickness))
                .to_complex()
        };
        c_uu_c = CCsr::axpby(c(1.0, 0.0), &c_uu_c, c(1.0, 0.0), &cv);
    }
    if !lrb_labels.is_empty() {
        let nc = mesh.cell_labels.len();
        let c6_arr: Vec<M6> = (0..nc).map(|ci| mats.get_cell(&mesh.cell_labels, ci).c6).collect();
        let rho_owned: Vec<f64>;
        let rho_arr: &[f64] = match rho {
            CellRef::Slice(s) => s,
            CellRef::Domain(t) => {
                rho_owned = t.to_cell_vec(&mesh.cell_labels);
                &rho_owned
            }
        };
        let cl = constraints.restrict_mech_csr(&damping_matrix(
            mesh,
            &c6_arr,
            rho_arr,
            lrb_labels,
            spec.order,
            constraints.n_mech_comp,
        ));
        let cl_sc = if d == 2 { thk } else { 1.0 };
        c_uu_c = CCsr::axpby(c(1.0, 0.0), &c_uu_c, c(cl_sc, 0.0), &cl.to_complex());
    }
    c_uu_c
}

#[allow(clippy::too_many_arguments)]
fn assemble_damping_mech_mixed_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    constraints: &PiezoConstraints,
    mats: CellRef<'_, PiezoCellMat>,
    rho: CellRef<'_, f64>,
    lrb_labels: &[i32],
    has_visc: bool,
    any_pml: bool,
    resolved_pml: &ResolvedPmlDomains,
) -> CCsr {
    let d = mixed.dim;
    let thk = if d == 2 { spec.thickness } else { 1.0 };
    let mut c_uu_c = CCsr::zeros(constraints.n_mech, constraints.n_mech);
    if has_visc {
        let eta_tbl: Option<DomainTable<M6>> = match mats {
            CellRef::Domain(tbl) => Some(tbl.map(|m| m.eta)),
            CellRef::Slice(_) => None,
        };
        let eta_vec: Vec<M6> = match mats {
            CellRef::Domain(_) => Vec::new(),
            CellRef::Slice(s) => s.iter().map(|m| m.eta).collect(),
        };
        let eta_ref = match &eta_tbl {
            Some(tbl) => CellRef::Domain(tbl),
            None => CellRef::Slice(&eta_vec),
        };
        let cv = if any_pml {
            constraints.restrict_mech_csr(&assemble_pml_viscous_mixed(
                mixed,
                dof_map,
                eta_ref,
                spec.plane,
                spec.thickness,
                resolved_pml,
            ))
        } else {
            constraints
                .restrict_mech_csr(&assemble_solid_mixed_ref(mixed, dof_map, eta_ref, spec.plane, spec.thickness))
                .to_complex()
        };
        c_uu_c = CCsr::axpby(c(1.0, 0.0), &c_uu_c, c(1.0, 0.0), &cv);
    }
    if !lrb_labels.is_empty() {
        let nc = mixed.cell_labels.len();
        let c6_arr: Vec<M6> = (0..nc).map(|ci| mats.get_cell(&mixed.cell_labels, ci).c6).collect();
        let rho_owned: Vec<f64>;
        let rho_arr: &[f64] = match rho {
            CellRef::Slice(s) => s,
            CellRef::Domain(t) => {
                rho_owned = t.to_cell_vec(&mixed.cell_labels);
                &rho_owned
            }
        };
        let cl = constraints.restrict_mech_csr(&damping_matrix_mixed(
            mixed,
            dof_map,
            &c6_arr,
            rho_arr,
            lrb_labels,
            constraints.n_mech_comp,
            thk,
        ));
        c_uu_c = CCsr::axpby(c(1.0, 0.0), &c_uu_c, c(1.0, 0.0), &cl.to_complex());
    }
    c_uu_c
}

fn pml_undamped_piezo_mats_for_submesh(mats: &[PiezoCellMat], pml_cells: &[bool]) -> Vec<PiezoCellMat> {
    mats.iter()
        .zip(pml_cells)
        .map(|(m, &in_pml)| {
            let mut out = *m;
            out.eta_s_eff = 0.0;
            out.eta = [[0.0; 6]; 6];
            out.eps_im = [[0.0; 3]; 3];
            if !in_pml {
                out.c6 = [[0.0; 6]; 6];
                out.e = [[0.0; 6]; 3];
                out.eps_re = [[0.0; 3]; 3];
                out.rho = 0.0;
            }
            out
        })
        .collect()
}

/// Extracts a sub-block CSR `a[rows, cols]` where `rows`, `cols` are ascending local indices.
pub(crate) fn sub_csr<T: femcore::linalg::scalar::Scalar>(
    a: &femcore::linalg::csr::Csr<T>,
    r_start: usize,
    r_end: usize,
    c_start: usize,
    c_end: usize,
) -> femcore::linalg::csr::Csr<T> {
    let nr = r_end - r_start;
    let nc = c_end - c_start;
    let mut indptr = Vec::with_capacity(nr + 1);
    indptr.push(0);
    let mut indices = Vec::new();
    let mut values = Vec::new();
    for r in r_start..r_end {
        let (cols, vals) = a.row(r);
        for (&col_u32, &val) in cols.iter().zip(vals) {
            let col = col_u32 as usize;
            if col >= c_start && col < c_end {
                indices.push(col - c_start);
                values.push(val);
            }
        }
        indptr.push(indices.len());
    }
    femcore::linalg::csr::Csr::from_raw(nr, nc, indptr, indices, values)
}

/// Assembles Stage 1 eigenfrequency coupled piezoelectric problem on [`SimplexMesh`].
pub fn assemble_piezo_eigen_simplex(mesh: &SimplexMesh, spec: &Problem) -> Result<PiezoEigenAssembly, String> {
    crate::problem::check_simplex_straight(mesh)?;
    let Study::Eigenfrequency { n_modes, f_search } = spec.study else {
        return Err("assemble_piezo_eigen requires Study::Eigenfrequency".into());
    };
    if mesh.dim == 2 && spec.plane == Plane::Generalized {
        return Err(
            "2D piezoelectric eigenfrequency with plane = 'generalized' requires 3-displacement solver (cross_section::solve_generalized_eigen)"
                .into(),
        );
    }
    check_labels_simplex(mesh, spec)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;

    let d = mesh.dim;
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let thk = if d == 2 { spec.thickness } else { 1.0 };

    let (by_dom, mats) = resolve_piezo_mats_simplex(mesh, spec, true)?;
    let rho: Vec<f64> = mats.iter().map(|m| m.rho).collect();
    let resolved_pml = ResolvedPmlDomains::from_simplex(mesh, spec, false, f_search)?;
    let any_pml = !resolved_pml.domains.is_empty();
    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    let has_visc = mats.iter().any(|m| m.mech_active && m.eta.iter().flatten().any(|&v| v != 0.0));
    let has_damping = has_visc || !lrb_labels.is_empty();
    let has_structural_loss = mats.iter().any(|m| m.mech_active && m.eta_s_eff > 0.0);
    let has_dielectric_loss = mats.iter().any(|m| m.elec_active && m.eps_im.iter().flatten().any(|&v| v.abs() > 0.0));
    let has_periodic = !spec.periodic.is_empty();
    let is_hermitian = !any_pml && !has_dielectric_loss && !has_damping && !has_structural_loss;
    let is_complex = any_pml || has_dielectric_loss || has_damping || has_structural_loss || has_periodic;

    let outer_clamped =
        if any_pml { outer_clamped_dofs_simplex(mesh, order, spec, &resolved_pml, false, 0.0) } else { Vec::new() };

    let mut periodic_rels = Vec::new();
    for p in &spec.periodic {
        let mt = match_vertices(mesh, p)?;
        periodic_rels.extend(nodal_relations(mesh, order, d + 1, &mt, p.phase)?);
    }

    let get_cell = |ci: usize, out: &mut Vec<usize>| {
        mesh.cell_dofs(ci, order, out);
    };
    let get_bd = |labels: &[i32]| boundary_dofs(mesh, labels, order);
    let get_cd = |labels: &[i32]| collect_conductor_domain_dofs_simplex(mesh, order, labels);
    let constraints = build_piezo_constraints(
        d,
        n1,
        spec,
        &mesh.cell_labels,
        CellRef::Slice(&mats),
        &get_cell,
        &get_bd,
        &get_cd,
        outer_clamped,
        Vec::new(),
        periodic_rels,
    )?;

    crate::diag::check_mode_count_for_dofs(n_modes, constraints.n_u_red, "free mechanical dofs")?;

    let diagnostics = resolved_pml.diagnostics.clone();
    let n_u_red = constraints.n_u_red;
    let n_tot_red = constraints.red_all.n_reduced();

    let (
        k_full_real,
        k_red_real,
        m_uu_red_real,
        k_full_c,
        k_red_c,
        m_uu_red_c,
        c_uu_red_c,
        k_pp_red_real,
        k_pp_red_c,
        k_pu_red_real,
        k_pu_red_c,
    ) = if !is_complex {
        let kf = assemble_piezo_real_simplex(mesh, &mats, order, spec.plane, spec.thickness);
        let kr = congruence_real(&constraints.red_all, &kf)?;
        let rho_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
        let m1 = constraints.restrict_scalar_csr(&assemble_mass(mesh, order, &rho_t));
        let blocks: Vec<&RCsr> = (0..d).map(|_| &m1).collect();
        let m_uu = RCsr::block_diag(&blocks);
        let mr = congruence_real(&constraints.red_u, &m_uu)?;
        let k_pp_r = sub_csr(&kr, n_u_red, n_tot_red, n_u_red, n_tot_red);
        let k_pu_r = sub_csr(&kr, n_u_red, n_tot_red, 0, n_u_red);
        (Some(kf), Some(kr), Some(mr), None, None, None, None, Some(k_pp_r), None, Some(k_pu_r), None)
    } else {
        let kf_c = assemble_piezo_complex_simplex_ref(
            mesh,
            CellRef::Slice(&mats),
            order,
            spec.plane,
            spec.thickness,
            &resolved_pml,
        );
        let kr_c = congruence_fast(&constraints.red_all, &kf_c);
        let m_uu_c = if any_pml {
            constraints.restrict_mech_csr(&assemble_pml_mass_simplex_ref(
                mesh,
                CellRef::Slice(&rho),
                order,
                spec.thickness,
                &resolved_pml,
            ))
        } else {
            let rho_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
            let m1 = constraints.restrict_scalar_csr(&assemble_mass(mesh, order, &rho_t));
            let blocks: Vec<&RCsr> = (0..d).map(|_| &m1).collect();
            RCsr::block_diag(&blocks).to_complex()
        };
        let mr_c = congruence_fast(&constraints.red_u, &m_uu_c);

        let c_uu_red_c = if has_damping {
            let c_uu_c = assemble_damping_mech_simplex_ref(
                mesh,
                spec,
                &constraints,
                CellRef::Slice(&mats),
                CellRef::Slice(&rho),
                &lrb_labels,
                has_visc,
                any_pml,
                &resolved_pml,
            );
            Some(congruence_fast(&constraints.red_u, &c_uu_c))
        } else {
            None
        };

        let k_pp_r = sub_csr(&kr_c, n_u_red, n_tot_red, n_u_red, n_tot_red);
        let k_pu_r = sub_csr(&kr_c, n_u_red, n_tot_red, 0, n_u_red);
        (None, None, None, Some(kf_c), Some(kr_c), Some(mr_c), c_uu_red_c, None, Some(k_pp_r), None, Some(k_pu_r))
    };

    let pml_cells: Vec<bool> = (0..mesh.n_cells()).map(|ci| resolved_pml.contains(mesh.cell_labels[ci])).collect();
    let mut pml_domains: Vec<i32> =
        (0..mesh.n_cells()).filter(|&ci| pml_cells[ci]).map(|ci| mesh.cell_labels[ci]).collect();
    pml_domains.sort_unstable();
    pml_domains.dedup();
    let has_interior = pml_cells.iter().zip(&rho).any(|(&p, &r)| !p && r > 0.0);
    let (k_pml_undamped, m_pml_full, m_all_full) = if any_pml && has_interior {
        let pml_mats = pml_undamped_piezo_mats_for_submesh(&mats, &pml_cells);
        let kp = assemble_piezo_complex_simplex_ref(
            mesh,
            CellRef::Slice(&pml_mats),
            order,
            spec.plane,
            spec.thickness,
            &resolved_pml,
        );
        let rho_pml: Vec<f64> = rho.iter().zip(&pml_cells).map(|(&r, &p)| if p { r } else { 0.0 }).collect();
        let mp = constraints.restrict_mech_csr(&assemble_pml_mass_simplex_ref(
            mesh,
            CellRef::Slice(&rho_pml),
            order,
            spec.thickness,
            &resolved_pml,
        ));
        let ma = constraints.restrict_mech_csr(&assemble_pml_mass_simplex_ref(
            mesh,
            CellRef::Slice(&rho),
            order,
            spec.thickness,
            &resolved_pml,
        ));
        (Some(kp), Some(mp), Some(ma))
    } else {
        (None, None, None)
    };
    let (m1_phys_all, m1_phys_pml) = if any_pml {
        let rho_all_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
        let rho_pml_t: Vec<f64> = rho.iter().zip(&pml_cells).map(|(&r, &p)| if p { r * thk } else { 0.0 }).collect();
        (Some(assemble_mass(mesh, order, &rho_all_t)), Some(assemble_mass(mesh, order, &rho_pml_t)))
    } else {
        (None, None)
    };

    Ok(PiezoEigenAssembly {
        constraints,
        mats,
        by_dom,
        k_full_real,
        k_red_real,
        m_uu_red_real,
        k_full_c,
        k_red_c,
        m_uu_red_c,
        c_uu_red_c,
        k_pp_red_real,
        k_pp_red_c,
        k_pu_red_real,
        k_pu_red_c,
        m1_phys_all,
        m1_phys_pml,
        resolved_pml,
        is_complex,
        is_hermitian,
        has_damping,
        has_pml: any_pml,
        has_interior,
        pml_domains,
        k_pml_undamped,
        m_pml_full,
        m_all_full,
        n_modes,
        f_search,
        n_pairs: spec.periodic.len(),
        diagnostics,
    })
}

/// Assembles Stage 1 eigenfrequency coupled piezoelectric problem natively on [`MixedDiscretisation`].
pub fn assemble_piezo_eigen_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
) -> Result<PiezoEigenAssembly, String> {
    let Study::Eigenfrequency { n_modes, f_search } = spec.study else {
        return Err("assemble_piezo_eigen_mixed requires Study::Eigenfrequency".into());
    };
    if mixed.dim == 2 && spec.plane == Plane::Generalized {
        return Err(
            "2D piezoelectric eigenfrequency with plane = 'generalized' requires 3-displacement solver (cross_section::solve_generalized_eigen_mixed)"
                .into(),
        );
    }
    mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;

    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let thk = if d == 2 { spec.thickness } else { 1.0 };

    let (by_dom, mats) = resolve_piezo_mats_mixed(mixed, spec, true)?;
    let rho: Vec<f64> = mats.iter().map(|m| m.rho).collect();
    let resolved_pml = ResolvedPmlDomains::from_mixed(mixed, spec, false, f_search)?;
    let any_pml = !resolved_pml.domains.is_empty();
    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    let has_visc = mats.iter().any(|m| m.mech_active && m.eta.iter().flatten().any(|&v| v != 0.0));
    let has_damping = has_visc || !lrb_labels.is_empty();
    let has_structural_loss = mats.iter().any(|m| m.mech_active && m.eta_s_eff > 0.0);
    let has_dielectric_loss = mats.iter().any(|m| m.elec_active && m.eps_im.iter().flatten().any(|&v| v.abs() > 0.0));
    let has_periodic = !spec.periodic.is_empty();
    let is_hermitian = !any_pml && !has_dielectric_loss && !has_damping && !has_structural_loss;
    let is_complex = any_pml || has_dielectric_loss || has_damping || has_structural_loss || has_periodic;

    let outer_clamped =
        if any_pml { outer_clamped_dofs_mixed(mixed, dof_map, spec, &resolved_pml, false, 0.0) } else { Vec::new() };

    let mut periodic_rels = Vec::new();
    for p in &spec.periodic {
        periodic_rels.extend(mixed_nodal_relations(mixed, dof_map, d + 1, p)?);
    }

    let get_cell = |ci: usize, out: &mut Vec<usize>| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    };
    let get_bd = |labels: &[i32]| dof_map.boundary_dofs(mixed, labels);
    let get_cd = |labels: &[i32]| collect_conductor_domain_dofs_mixed(mixed, dof_map, labels);
    let constraints = build_piezo_constraints(
        d,
        n1,
        spec,
        &mixed.cell_labels,
        CellRef::Slice(&mats),
        &get_cell,
        &get_bd,
        &get_cd,
        outer_clamped,
        Vec::new(),
        periodic_rels,
    )?;

    crate::diag::check_mode_count_for_dofs(n_modes, constraints.n_u_red, "free mechanical dofs")?;

    let diagnostics = resolved_pml.diagnostics.clone();
    let n_u_red = constraints.n_u_red;
    let n_tot_red = constraints.red_all.n_reduced();
    let inactive_mech: Vec<i32> = by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom).collect();

    let (
        k_full_real,
        k_red_real,
        m_uu_red_real,
        k_full_c,
        k_red_c,
        m_uu_red_c,
        c_uu_red_c,
        k_pp_red_real,
        k_pp_red_c,
        k_pu_red_real,
        k_pu_red_c,
    ) = if !is_complex {
        let kf = assemble_piezo_real_mixed(
            mixed,
            dof_map,
            &mats,
            spec.plane,
            spec.thickness,
            &ResolvedIeDomains::default(),
            &inactive_mech,
            &constraints.conductor_domains,
        );
        let kr = congruence_real(&constraints.red_all, &kf)?;
        let rho_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
        let m1 = constraints.restrict_scalar_csr(&assemble_mass_mixed(mixed, dof_map, &rho_t));
        let blocks: Vec<&RCsr> = (0..d).map(|_| &m1).collect();
        let m_uu = RCsr::block_diag(&blocks);
        let mr = congruence_real(&constraints.red_u, &m_uu)?;
        let k_pp_r = sub_csr(&kr, n_u_red, n_tot_red, n_u_red, n_tot_red);
        let k_pu_r = sub_csr(&kr, n_u_red, n_tot_red, 0, n_u_red);
        (Some(kf), Some(kr), Some(mr), None, None, None, None, Some(k_pp_r), None, Some(k_pu_r), None)
    } else {
        let kf_c = assemble_piezo_complex_mixed_ref(
            mixed,
            dof_map,
            CellRef::Slice(&mats),
            spec.plane,
            spec.thickness,
            &resolved_pml,
        );
        let kr_c = congruence_fast(&constraints.red_all, &kf_c);
        let m_uu_c = if any_pml {
            constraints.restrict_mech_csr(&assemble_pml_mass_mixed_ref(
                mixed,
                dof_map,
                CellRef::Slice(&rho),
                spec.thickness,
                &resolved_pml,
            ))
        } else {
            let rho_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
            let m1 = constraints.restrict_scalar_csr(&assemble_mass_mixed(mixed, dof_map, &rho_t));
            let blocks: Vec<&RCsr> = (0..d).map(|_| &m1).collect();
            RCsr::block_diag(&blocks).to_complex()
        };
        let mr_c = congruence_fast(&constraints.red_u, &m_uu_c);

        let c_uu_red_c = if has_damping {
            let c_uu_c = assemble_damping_mech_mixed_ref(
                mixed,
                dof_map,
                spec,
                &constraints,
                CellRef::Slice(&mats),
                CellRef::Slice(&rho),
                &lrb_labels,
                has_visc,
                any_pml,
                &resolved_pml,
            );
            Some(congruence_fast(&constraints.red_u, &c_uu_c))
        } else {
            None
        };

        let k_pp_r = sub_csr(&kr_c, n_u_red, n_tot_red, n_u_red, n_tot_red);
        let k_pu_r = sub_csr(&kr_c, n_u_red, n_tot_red, 0, n_u_red);
        (None, None, None, Some(kf_c), Some(kr_c), Some(mr_c), c_uu_red_c, None, Some(k_pp_r), None, Some(k_pu_r))
    };

    let pml_cells: Vec<bool> = (0..mixed.n_cells()).map(|ci| resolved_pml.contains(mixed.cell_labels[ci])).collect();
    let mut pml_domains: Vec<i32> =
        (0..mixed.n_cells()).filter(|&ci| pml_cells[ci]).map(|ci| mixed.cell_labels[ci]).collect();
    pml_domains.sort_unstable();
    pml_domains.dedup();
    let has_interior = pml_cells.iter().zip(&rho).any(|(&p, &r)| !p && r > 0.0);
    let (k_pml_undamped, m_pml_full, m_all_full) = if any_pml && has_interior {
        let pml_mats = pml_undamped_piezo_mats_for_submesh(&mats, &pml_cells);
        let kp = assemble_piezo_complex_mixed_ref(
            mixed,
            dof_map,
            CellRef::Slice(&pml_mats),
            spec.plane,
            spec.thickness,
            &resolved_pml,
        );
        let rho_pml: Vec<f64> = rho.iter().zip(&pml_cells).map(|(&r, &p)| if p { r } else { 0.0 }).collect();
        let mp = constraints.restrict_mech_csr(&assemble_pml_mass_mixed_ref(
            mixed,
            dof_map,
            CellRef::Slice(&rho_pml),
            spec.thickness,
            &resolved_pml,
        ));
        let ma = constraints.restrict_mech_csr(&assemble_pml_mass_mixed_ref(
            mixed,
            dof_map,
            CellRef::Slice(&rho),
            spec.thickness,
            &resolved_pml,
        ));
        (Some(kp), Some(mp), Some(ma))
    } else {
        (None, None, None)
    };
    let (m1_phys_all, m1_phys_pml) = if any_pml {
        let rho_all_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
        let rho_pml_t: Vec<f64> = rho.iter().zip(&pml_cells).map(|(&r, &p)| if p { r * thk } else { 0.0 }).collect();
        (Some(assemble_mass_mixed(mixed, dof_map, &rho_all_t)), Some(assemble_mass_mixed(mixed, dof_map, &rho_pml_t)))
    } else {
        (None, None)
    };

    Ok(PiezoEigenAssembly {
        constraints,
        mats,
        by_dom,
        k_full_real,
        k_red_real,
        m_uu_red_real,
        k_full_c,
        k_red_c,
        m_uu_red_c,
        c_uu_red_c,
        k_pp_red_real,
        k_pp_red_c,
        k_pu_red_real,
        k_pu_red_c,
        m1_phys_all,
        m1_phys_pml,
        resolved_pml,
        is_complex,
        is_hermitian,
        has_damping,
        has_pml: any_pml,
        has_interior,
        pml_domains,
        k_pml_undamped,
        m_pml_full,
        m_all_full,
        n_modes,
        f_search,
        n_pairs: spec.periodic.len(),
        diagnostics,
    })
}

#[allow(dead_code)]
fn _touch_eval(_: impl Fn()) {
    let _ = eval_facet_jacobian;
    let _ = phase_factor;
    let _ = quad_rule;
    let _ = shape;
}

/// Unreduced full complex operators for Stage 1 of the coupled piezoelectric driven frequency solver.
pub(crate) struct PiezoDrivenFull {
    pub constraints: PiezoConstraints,
    pub k_full: CCsr,
    pub m_uu_full: CCsr,
    pub c_uu_full: Option<CCsr>,
    pub resolved_pml: ResolvedPmlDomains,
    pub m1_phys_all: Option<RCsr>,
    pub m1_phys_pml: Option<RCsr>,
    pub is_complex: bool,
    pub has_pml: bool,
    pub has_damping: bool,
    pub has_interior: bool,
    pub diagnostics: Vec<String>,
}

/// Assembles full coupled operators (`K`, `M_uu`, `C_uu`) and terminal constraints for `Study::Driven` on [`SimplexMesh`].
pub(crate) fn assemble_piezo_driven_simplex(mesh: &SimplexMesh, spec: &Problem) -> Result<PiezoDrivenFull, String> {
    crate::problem::check_simplex_straight(mesh)?;
    let f_ref = spec.study.reference_freq();
    check_labels_simplex(mesh, spec)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;

    let d = mesh.dim;
    if spec.plane == Plane::Generalized && d != 2 {
        return Err("plane = 'generalized' driven study requires a 2D mesh".into());
    }
    let is_gen_2d = d == 2 && spec.plane == Plane::Generalized;
    let n_mech_comp = if is_gen_2d { 3 } else { d };
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let thk = if d == 2 { spec.thickness } else { 1.0 };

    let (by_dom, mat_tbl) = resolve_piezo_table_simplex(mesh, spec, true)?;
    let rho_tbl = mat_tbl.map(|m| m.rho);
    let resolved_pml = ResolvedPmlDomains::from_simplex(mesh, spec, false, f_ref)?;
    let any_pml = !resolved_pml.domains.is_empty();
    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    let has_visc = by_dom.values().any(|m| m.mech_active && m.eta.iter().flatten().any(|&v| v != 0.0));
    let has_damping = has_visc || !lrb_labels.is_empty();
    let has_dielectric_loss =
        by_dom.values().any(|m| m.elec_active && m.eps_im.iter().flatten().any(|&v| v.abs() > 0.0));
    let has_periodic = !spec.periodic.is_empty();
    let is_complex = any_pml || has_dielectric_loss || has_damping || has_periodic;

    let outer_clamped =
        if any_pml { outer_clamped_dofs_simplex(mesh, order, spec, &resolved_pml, false, 0.0) } else { Vec::new() };

    let mut periodic_rels = Vec::new();
    for p in &spec.periodic {
        let mt = match_vertices(mesh, p)?;
        periodic_rels.extend(nodal_relations(mesh, order, n_mech_comp + 1, &mt, p.phase)?);
    }

    let get_cell = |ci: usize, out: &mut Vec<usize>| {
        mesh.cell_dofs(ci, order, out);
    };
    let get_bd = |labels: &[i32]| boundary_dofs(mesh, labels, order);
    let get_cd = |labels: &[i32]| collect_conductor_domain_dofs_simplex(mesh, order, labels);
    let constraints = build_piezo_constraints(
        d,
        n1,
        spec,
        &mesh.cell_labels,
        CellRef::Domain(&mat_tbl),
        &get_cell,
        &get_bd,
        &get_cd,
        outer_clamped,
        Vec::new(),
        periodic_rels,
    )?;

    if constraints.n_u_red == 0 && constraints.n_phi_red == 0 {
        return Err("driven study has no free degrees of freedom after constraints".into());
    }

    let nc = mesh.n_cells();
    let (k_full, m_uu_full, c_uu_full) = if is_gen_2d {
        let cell_mats: Vec<PiezoCellMat> = (0..nc).map(|ci| *mat_tbl.get_cell(&mesh.cell_labels, ci)).collect();
        let (k_raw, m_raw, c_eta_raw) = crate::waveguide::assemble_waveguide_piezo_simplex(
            mesh,
            &cell_mats,
            order,
            0.0,
            any_pml.then_some(&resolved_pml),
        )?;
        let k_s = k_raw.scaled(c(thk, 0.0));
        let m_s = m_raw.scaled(c(thk, 0.0));
        let k_full = constraints.restrict_coupled_csr(&k_s);
        let m_uu_full = constraints.restrict_mech_csr(&m_s);
        let mut c_uu_opt = c_eta_raw.map(|ce| constraints.restrict_mech_csr(&ce.scaled(c(thk, 0.0))));
        if !lrb_labels.is_empty() {
            let c6_arr: Vec<M6> = cell_mats.iter().map(|m| m.c6).collect();
            let rho_arr: Vec<f64> = cell_mats.iter().map(|m| m.rho).collect();
            let cl = constraints
                .restrict_mech_csr(&damping_matrix(mesh, &c6_arr, &rho_arr, &lrb_labels, order, 3))
                .to_complex();
            let cl_s = cl.scaled(c(thk, 0.0));
            c_uu_opt = Some(match c_uu_opt {
                Some(ce) => CCsr::axpby(c(1.0, 0.0), &ce, c(1.0, 0.0), &cl_s),
                None => cl_s,
            });
        }
        (k_full, m_uu_full, c_uu_opt)
    } else {
        let k_full = if any_pml || has_dielectric_loss {
            assemble_piezo_complex_simplex_ref(
                mesh,
                CellRef::Domain(&mat_tbl),
                order,
                spec.plane,
                spec.thickness,
                &resolved_pml,
            )
        } else {
            assemble_piezo_real_simplex_ref(mesh, CellRef::Domain(&mat_tbl), order, spec.plane, spec.thickness)
                .to_complex()
        };

        let m_uu_full = if any_pml {
            constraints.restrict_mech_csr(&assemble_pml_mass_simplex_ref(
                mesh,
                CellRef::Domain(&rho_tbl),
                order,
                spec.thickness,
                &resolved_pml,
            ))
        } else {
            let rho_t: Vec<f64> = (0..nc).map(|ci| *rho_tbl.get_cell(&mesh.cell_labels, ci) * thk).collect();
            let m1 = constraints.restrict_scalar_csr(&assemble_mass(mesh, order, &rho_t));
            let blocks: Vec<&RCsr> = (0..d).map(|_| &m1).collect();
            RCsr::block_diag(&blocks).to_complex()
        };

        let c_uu_full = if has_damping {
            Some(assemble_damping_mech_simplex_ref(
                mesh,
                spec,
                &constraints,
                CellRef::Domain(&mat_tbl),
                CellRef::Domain(&rho_tbl),
                &lrb_labels,
                has_visc,
                any_pml,
                &resolved_pml,
            ))
        } else {
            None
        };
        (k_full, m_uu_full, c_uu_full)
    };

    let has_interior = (0..nc)
        .any(|ci| !resolved_pml.contains(mesh.cell_labels[ci]) && *rho_tbl.get_cell(&mesh.cell_labels, ci) > 0.0);
    let (m1_phys_all, m1_phys_pml) = if any_pml {
        let rho_all_t: Vec<f64> = (0..nc).map(|ci| *rho_tbl.get_cell(&mesh.cell_labels, ci) * thk).collect();
        let rho_pml_t: Vec<f64> =
            (0..nc).map(|ci| if resolved_pml.contains(mesh.cell_labels[ci]) { rho_all_t[ci] } else { 0.0 }).collect();
        (Some(assemble_mass(mesh, order, &rho_all_t)), Some(assemble_mass(mesh, order, &rho_pml_t)))
    } else {
        (None, None)
    };

    let diagnostics = resolved_pml.diagnostics.clone();
    Ok(PiezoDrivenFull {
        constraints,
        k_full,
        m_uu_full,
        c_uu_full,
        resolved_pml,
        m1_phys_all,
        m1_phys_pml,
        is_complex,
        has_pml: any_pml,
        has_damping,
        has_interior,
        diagnostics,
    })
}

/// Assembles full coupled operators (`K`, `M_uu`, `C_uu`) and terminal constraints for `Study::Driven` natively on [`MixedDiscretisation`].
pub(crate) fn assemble_piezo_driven_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
) -> Result<PiezoDrivenFull, String> {
    let f_ref = spec.study.reference_freq();
    mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;

    let d = mixed.dim;
    if spec.plane == Plane::Generalized && d != 2 {
        return Err("plane = 'generalized' driven study requires a 2D mesh".into());
    }
    let is_gen_2d = d == 2 && spec.plane == Plane::Generalized;
    let n_mech_comp = if is_gen_2d { 3 } else { d };
    let n1 = dof_map.n_dofs;
    let thk = if d == 2 { spec.thickness } else { 1.0 };

    let (by_dom, mat_tbl) = resolve_piezo_table_mixed(mixed, spec, true)?;
    let rho_tbl = mat_tbl.map(|m| m.rho);
    let resolved_pml = ResolvedPmlDomains::from_mixed(mixed, spec, false, f_ref)?;
    let any_pml = !resolved_pml.domains.is_empty();
    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    let has_visc = by_dom.values().any(|m| m.mech_active && m.eta.iter().flatten().any(|&v| v != 0.0));
    let has_damping = has_visc || !lrb_labels.is_empty();
    let has_dielectric_loss =
        by_dom.values().any(|m| m.elec_active && m.eps_im.iter().flatten().any(|&v| v.abs() > 0.0));
    let has_periodic = !spec.periodic.is_empty();
    let is_complex = any_pml || has_dielectric_loss || has_damping || has_periodic;

    let outer_clamped =
        if any_pml { outer_clamped_dofs_mixed(mixed, dof_map, spec, &resolved_pml, false, 0.0) } else { Vec::new() };

    let mut periodic_rels = Vec::new();
    for p in &spec.periodic {
        periodic_rels.extend(mixed_nodal_relations(mixed, dof_map, n_mech_comp + 1, p)?);
    }

    let get_cell = |ci: usize, out: &mut Vec<usize>| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    };
    let get_bd = |labels: &[i32]| dof_map.boundary_dofs(mixed, labels);
    let get_cd = |labels: &[i32]| collect_conductor_domain_dofs_mixed(mixed, dof_map, labels);
    let constraints = build_piezo_constraints(
        d,
        n1,
        spec,
        &mixed.cell_labels,
        CellRef::Domain(&mat_tbl),
        &get_cell,
        &get_bd,
        &get_cd,
        outer_clamped,
        Vec::new(),
        periodic_rels,
    )?;

    if constraints.n_u_red == 0 && constraints.n_phi_red == 0 {
        return Err("driven study has no free degrees of freedom after constraints".into());
    }

    let nc = mixed.n_cells();
    let (k_full, m_uu_full, c_uu_full) = if is_gen_2d {
        let cell_mats: Vec<PiezoCellMat> = (0..nc).map(|ci| *mat_tbl.get_cell(&mixed.cell_labels, ci)).collect();
        let (k_raw, m_raw, c_eta_raw) = crate::waveguide::assemble_waveguide_piezo_mixed(
            mixed,
            dof_map,
            &cell_mats,
            0.0,
            any_pml.then_some(&resolved_pml),
        )?;
        let k_s = k_raw.scaled(c(thk, 0.0));
        let m_s = m_raw.scaled(c(thk, 0.0));
        let k_full = constraints.restrict_coupled_csr(&k_s);
        let m_uu_full = constraints.restrict_mech_csr(&m_s);
        let mut c_uu_opt = c_eta_raw.map(|ce| constraints.restrict_mech_csr(&ce.scaled(c(thk, 0.0))));
        if !lrb_labels.is_empty() {
            let c6_arr: Vec<M6> = cell_mats.iter().map(|m| m.c6).collect();
            let rho_arr: Vec<f64> = cell_mats.iter().map(|m| m.rho).collect();
            let cl = constraints
                .restrict_mech_csr(&damping_matrix_mixed(mixed, dof_map, &c6_arr, &rho_arr, &lrb_labels, 3, thk))
                .to_complex();
            c_uu_opt = Some(match c_uu_opt {
                Some(ce) => CCsr::axpby(c(1.0, 0.0), &ce, c(1.0, 0.0), &cl),
                None => cl,
            });
        }
        (k_full, m_uu_full, c_uu_opt)
    } else {
        let inactive_mech: Vec<i32> = by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom).collect();
        let k_full = if any_pml || has_dielectric_loss {
            assemble_piezo_complex_mixed_ref(
                mixed,
                dof_map,
                CellRef::Domain(&mat_tbl),
                spec.plane,
                spec.thickness,
                &resolved_pml,
            )
        } else {
            assemble_piezo_real_mixed_ref(
                mixed,
                dof_map,
                CellRef::Domain(&mat_tbl),
                spec.plane,
                spec.thickness,
                &ResolvedIeDomains::default(),
                &inactive_mech,
                &constraints.conductor_domains,
            )
            .to_complex()
        };

        let m_uu_full = if any_pml {
            constraints.restrict_mech_csr(&assemble_pml_mass_mixed_ref(
                mixed,
                dof_map,
                CellRef::Domain(&rho_tbl),
                spec.thickness,
                &resolved_pml,
            ))
        } else {
            let rho_t: Vec<f64> = (0..nc).map(|ci| *rho_tbl.get_cell(&mixed.cell_labels, ci) * thk).collect();
            let m1 = constraints.restrict_scalar_csr(&assemble_mass_mixed(mixed, dof_map, &rho_t));
            let blocks: Vec<&RCsr> = (0..d).map(|_| &m1).collect();
            RCsr::block_diag(&blocks).to_complex()
        };

        let c_uu_full = if has_damping {
            Some(assemble_damping_mech_mixed_ref(
                mixed,
                dof_map,
                spec,
                &constraints,
                CellRef::Domain(&mat_tbl),
                CellRef::Domain(&rho_tbl),
                &lrb_labels,
                has_visc,
                any_pml,
                &resolved_pml,
            ))
        } else {
            None
        };
        (k_full, m_uu_full, c_uu_full)
    };

    let has_interior = (0..nc)
        .any(|ci| !resolved_pml.contains(mixed.cell_labels[ci]) && *rho_tbl.get_cell(&mixed.cell_labels, ci) > 0.0);
    let (m1_phys_all, m1_phys_pml) = if any_pml {
        let rho_all_t: Vec<f64> = (0..nc).map(|ci| *rho_tbl.get_cell(&mixed.cell_labels, ci) * thk).collect();
        let rho_pml_t: Vec<f64> =
            (0..nc).map(|ci| if resolved_pml.contains(mixed.cell_labels[ci]) { rho_all_t[ci] } else { 0.0 }).collect();
        (Some(assemble_mass_mixed(mixed, dof_map, &rho_all_t)), Some(assemble_mass_mixed(mixed, dof_map, &rho_pml_t)))
    } else {
        (None, None)
    };

    let diagnostics = resolved_pml.diagnostics.clone();
    Ok(PiezoDrivenFull {
        constraints,
        k_full,
        m_uu_full,
        c_uu_full,
        resolved_pml,
        m1_phys_all,
        m1_phys_pml,
        is_complex,
        has_pml: any_pml,
        has_damping,
        has_interior,
        diagnostics,
    })
}
