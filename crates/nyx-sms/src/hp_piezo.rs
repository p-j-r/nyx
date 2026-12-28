// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D coupled piezoelectric `(u, phi)` solver for `Study::Static`
//! and `Study::Eigenfrequency`, backed by `femcore::hp` hierarchical `H¹` basis functions.
//!
//! Keeps all `order <= 2` solver paths (`piezo.rs`, `piezo_asm.rs`, `fem_mixed.rs`) untouched while
//! reusing [`resolve_piezo_mats_mixed`], [`eval_piezo_point`], [`ElectrodeInfo`],
//! [`solve_piezo_static_real_checked`], [`solve_piezo_real_schur`], and `hp_solid` sampling/load
//! helpers.

use crate::hp_solid::{
    add_load_bcs_hp_with_inactive, add_thermal_load_hp, build_facet_parent_cell_map, facet_ref_point_and_tangents,
    is_supported_hp_order, push_interleaved_shares_real, resolve_hp_thermal_with_inactive, HpTempField, HpThermal,
    OrientKey, P2PlotSampler, MAX_SMS_HP_ORDER,
};
use crate::piezo::{solve_piezo_real_schur, solve_piezo_static_real_checked};
use crate::piezo_asm::{sub_csr, ElectrodeInfo};
use crate::piezo_mat::{eval_piezo_point, resolve_piezo_mats_mixed, PiezoCellMat};
use crate::problem::{BcKind, ConductorRole, Plane, Problem, Study};
use femcore::fem_mixed::{lagrange_ref_nodes, IsoparametricCell, LagrangeSpace};
use femcore::hp::assemble::{assemble_h1_piezo_3d, assemble_h1_scalar_mass, H1PiezoMats3D};
use femcore::hp::dofmap::{hp_periodic_relations, hp_periodic_vkey, HpDofMap};
use femcore::hp::h1::eval_h1_into;
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{h1_entity_counts, CellOrders, HpOrderSpec, HpSpace};
use femcore::linalg::csr::RCsr as Csr;
use femcore::material::{M3, M6};
use femcore::mesh::cells::{canonical_quad_face, CellType};
use femcore::mesh::mixed::{sorted_tri_face, FacetType, MixedDiscretisation};
use femcore::periodic::{congruence_real, Reduction};
use femcore::props::LinearSolver;
use femcore::section::stress_name;
use nyx_physics::{
    CellField, Field, HpFieldSpace, HpModalData, HpModalSolution, Mesh, ModeScalarMeta, Scalar, Solution,
    SolveExtensions, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::time::Instant;

pub(crate) struct HpPiezoConstraints {
    pub(crate) n1: usize,
    n_u: usize,
    u_nodes: Vec<usize>,
    node_to_u: Vec<usize>,
    pub(crate) n_mech: usize,
    pub(crate) n_tot: usize,
    pub(crate) red_all: Reduction,
    pub(crate) red_u: Reduction,
    pub(crate) g_all: Vec<f64>,
    pub(crate) n_u_red: usize,
    pub(crate) n_phi_red: usize,
    gauge_pins: Vec<usize>,
    electrodes: Vec<ElectrodeInfo>,
    conductor_domains: Vec<i32>,
}

impl HpPiezoConstraints {
    fn expand_u_full(&self, u_sub: &[f64]) -> Vec<f64> {
        if self.n_u == self.n1 {
            return u_sub[..self.n_mech].to_vec();
        }
        let mut out = vec![0.0; 3 * self.n1];
        for (u_idx, &d_s) in self.u_nodes.iter().enumerate() {
            let src = 3 * u_idx;
            let dst = 3 * d_s;
            out[dst] = u_sub[src];
            out[dst + 1] = u_sub[src + 1];
            out[dst + 2] = u_sub[src + 2];
        }
        out
    }

    fn restrict_u_vec(&self, u_full_n1: &[f64]) -> Vec<f64> {
        if self.n_u == self.n1 {
            return u_full_n1.to_vec();
        }
        let mut out = Vec::with_capacity(self.n_mech);
        for &d_s in &self.u_nodes {
            let src = 3 * d_s;
            out.push(u_full_n1[src]);
            out.push(u_full_n1[src + 1]);
            out.push(u_full_n1[src + 2]);
        }
        out
    }
}

fn build_u_submesh_hp(n1: usize, dof_map: &HpDofMap, mats: &[PiezoCellMat]) -> (usize, Vec<usize>, Vec<usize>) {
    if mats.iter().all(|m| m.mech_active) {
        return (n1, (0..n1).collect(), (0..n1).collect());
    }
    let mut active = vec![false; n1];
    for (c, mat) in mats.iter().enumerate() {
        if mat.mech_active {
            for &d_s in dof_map.cell_dofs(c) {
                active[d_s] = true;
            }
        }
    }
    let mut u_nodes = Vec::new();
    let mut node_to_u = vec![usize::MAX; n1];
    for (d_s, &is_act) in active.iter().enumerate() {
        if is_act {
            node_to_u[d_s] = u_nodes.len();
            u_nodes.push(d_s);
        }
    }
    (u_nodes.len(), u_nodes, node_to_u)
}

fn collect_conductor_domain_dofs_hp(mixed: &MixedDiscretisation, dof_map: &HpDofMap, labels: &[i32]) -> Vec<usize> {
    let mut set = BTreeSet::new();
    for c in 0..mixed.n_cells() {
        if labels.contains(&mixed.cell_labels[c]) {
            set.extend(dof_map.cell_dofs(c).iter().copied());
        }
    }
    set.into_iter().collect()
}

/// Builds coupled real constraints on hierarchical `H¹` DOFs `[u_0..u_{n_u-1} (interleaved x,y,z); phi_0..phi_{n1-1}]`.
///
/// Constant Dirichlet values (`Fixed`, `Ground`, `Potential`, `Conductor::{Ground, Fixed}`) apply
/// the hierarchical partition-of-unity rule: vertex DOFs (`d_s < nv`) receive `val` and bubble DOFs
/// (`d_s >= nv`) receive `0.0`. Floating equipotential electrodes tie vertex DOFs to a single root
/// vertex and fix boundary/domain bubble DOFs to `0.0` **without** marking those bubbles as anchored
/// voltage references in the gauge-pinning BFS.
fn build_piezo_constraints_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    spec: &Problem,
    mats: &[PiezoCellMat],
    scalar_periodic_rels: &[(usize, usize, f64)],
) -> Result<HpPiezoConstraints, String> {
    let n1 = dof_map.n_dofs;
    let nv = dof_map.n_vertices;
    let (n_u, u_nodes, node_to_u) = build_u_submesh_hp(n1, dof_map, mats);
    let n_mech = 3 * n_u;
    let n_tot = n_mech + n1;
    let conductor_domains = spec.conductor_domains();

    let mut relations: Vec<(usize, usize, f64)> = Vec::new();
    let mut fixed_vals: Vec<(usize, f64)> = Vec::new();
    let mut mech_rels: Vec<(usize, usize, f64)> = Vec::new();
    let mut mech_fixed: Vec<(usize, f64)> = Vec::new();

    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, values } = &bc.kind {
            let bd = dof_map.boundary_dofs(mixed, &bc.labels);
            for comp in 0..3 {
                if fixed[comp] {
                    for &d_s in &bd {
                        let u_idx = node_to_u[d_s];
                        if u_idx != usize::MAX {
                            let val = if d_s < nv { values[comp] } else { 0.0 };
                            let gd = 3 * u_idx + comp;
                            fixed_vals.push((gd, val));
                            mech_fixed.push((gd, val));
                        }
                    }
                }
            }
        }
    }

    for &(dst_s, src_s, fac) in scalar_periodic_rels {
        let ud = node_to_u[dst_s];
        let us = node_to_u[src_s];
        if ud != usize::MAX && us != usize::MAX {
            for comp in 0..3 {
                let gd = 3 * ud + comp;
                let gs = 3 * us + comp;
                relations.push((gd, gs, fac));
                mech_rels.push((gd, gs, fac));
            }
        }
        relations.push((n_mech + dst_s, n_mech + src_s, fac));
    }

    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n1];
    let mut elec_active = vec![false; n1];
    let mut elec_anchored = vec![false; n1];
    for (c, &dom) in mixed.cell_labels.iter().enumerate() {
        if conductor_domains.contains(&dom) {
            continue;
        }
        let cdofs = dof_map.cell_dofs(c);
        if let Some(&anchor) = cdofs.first() {
            elec_active[anchor] = true;
            for &other in &cdofs[1..] {
                elec_active[other] = true;
                adj[anchor].push(other);
                adj[other].push(anchor);
            }
        }
    }
    let has_dielectric_cell = elec_active.clone();

    for &(dst_s, src_s, fac) in scalar_periodic_rels {
        adj[dst_s].push(src_s);
        adj[src_s].push(dst_s);
        if (fac - 1.0).abs() > 1e-9 {
            elec_anchored[dst_s] = true;
            elec_anchored[src_s] = true;
        }
    }

    let mut electrodes = Vec::new();
    let mut floating_roots_check: Vec<(usize, f64, String)> = Vec::new();
    let mut fixed_phi_map: BTreeMap<usize, f64> = BTreeMap::new();

    for (bc_index, bc) in spec.bcs.iter().enumerate() {
        match &bc.kind {
            BcKind::Ground => {
                let bd = dof_map.boundary_dofs(mixed, &bc.labels);
                if !bd.is_empty() && bd.iter().all(|&d| !has_dielectric_cell[d]) {
                    return Err(format!(
                        "electrical boundary condition 'ground' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                for &d in &bd {
                    elec_anchored[d] = true;
                    fixed_vals.push((n_mech + d, 0.0));
                    fixed_phi_map.entry(d).or_insert(0.0);
                }
                let verts = bd.into_iter().filter(|&d| d < nv).collect();
                electrodes.push(ElectrodeInfo {
                    label: format!("ground_{bc_index}"),
                    bc_index,
                    dofs: verts,
                    fixed_voltage: Some(0.0),
                    prescribed_charge: None,
                    is_floating: false,
                    root_dof: None,
                });
            }
            BcKind::Potential(v) => {
                let bd = dof_map.boundary_dofs(mixed, &bc.labels);
                if !bd.is_empty() && bd.iter().all(|&d| !has_dielectric_cell[d]) {
                    return Err(format!(
                        "electrical boundary condition 'potential' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                for &d in &bd {
                    let val = if d < nv { *v } else { 0.0 };
                    elec_anchored[d] = true;
                    fixed_vals.push((n_mech + d, val));
                    fixed_phi_map.entry(d).or_insert(val);
                }
                let verts = bd.into_iter().filter(|&d| d < nv).collect();
                electrodes.push(ElectrodeInfo {
                    label: format!("potential_{bc_index}"),
                    bc_index,
                    dofs: verts,
                    fixed_voltage: Some(*v),
                    prescribed_charge: None,
                    is_floating: false,
                    root_dof: None,
                });
            }
            BcKind::SurfaceCharge(_) => {
                let bd = dof_map.boundary_dofs(mixed, &bc.labels);
                if !bd.is_empty() && bd.iter().all(|&d| !has_dielectric_cell[d]) {
                    return Err(format!(
                        "electrical boundary condition 'surface_charge' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
            }
            BcKind::FloatingPotential { charge } => {
                let bd = dof_map.boundary_dofs(mixed, &bc.labels);
                if !bd.is_empty() && bd.iter().all(|&d| !has_dielectric_cell[d]) {
                    return Err(format!(
                        "electrical boundary condition 'floating_potential' on boundaries {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                let mut verts = Vec::new();
                for &d in &bd {
                    if d < nv {
                        verts.push(d);
                    } else {
                        // Bubble DOFs on a constant equipotential face must vanish without anchoring the component.
                        fixed_vals.push((n_mech + d, 0.0));
                    }
                }
                if let Some(&root) = verts.first() {
                    elec_active[root] = true;
                    for &d in &verts[1..] {
                        elec_active[d] = true;
                        adj[root].push(d);
                        adj[d].push(root);
                        relations.push((n_mech + d, n_mech + root, 1.0));
                    }
                    let label = format!("floating_potential_{bc_index}");
                    floating_roots_check.push((root, *charge, label.clone()));
                    electrodes.push(ElectrodeInfo {
                        label,
                        bc_index,
                        dofs: verts,
                        fixed_voltage: None,
                        prescribed_charge: Some(*charge),
                        is_floating: true,
                        root_dof: Some(root),
                    });
                }
            }
            BcKind::Conductor { role, value, charge, .. } => {
                let cd = collect_conductor_domain_dofs_hp(mixed, dof_map, &bc.labels);
                if !cd.is_empty() && cd.iter().all(|&d| !has_dielectric_cell[d]) {
                    return Err(format!(
                        "electrical conductor condition ({role:?}) on domain(s) {:?} has no adjacent active dielectric cells",
                        bc.labels
                    ));
                }
                match role {
                    ConductorRole::Ground => {
                        for &d in &cd {
                            elec_anchored[d] = true;
                            fixed_vals.push((n_mech + d, 0.0));
                            fixed_phi_map.entry(d).or_insert(0.0);
                        }
                        let verts = cd.into_iter().filter(|&d| d < nv).collect();
                        electrodes.push(ElectrodeInfo {
                            label: format!("conductor_ground_{bc_index}"),
                            bc_index,
                            dofs: verts,
                            fixed_voltage: Some(0.0),
                            prescribed_charge: None,
                            is_floating: false,
                            root_dof: None,
                        });
                    }
                    ConductorRole::Fixed => {
                        for &d in &cd {
                            let val = if d < nv { *value } else { 0.0 };
                            elec_anchored[d] = true;
                            fixed_vals.push((n_mech + d, val));
                            fixed_phi_map.entry(d).or_insert(val);
                        }
                        let verts = cd.into_iter().filter(|&d| d < nv).collect();
                        electrodes.push(ElectrodeInfo {
                            label: format!("conductor_fixed_{bc_index}"),
                            bc_index,
                            dofs: verts,
                            fixed_voltage: Some(*value),
                            prescribed_charge: None,
                            is_floating: false,
                            root_dof: None,
                        });
                    }
                    ConductorRole::Floating => {
                        let mut verts = Vec::new();
                        for &d in &cd {
                            if d < nv {
                                verts.push(d);
                            } else {
                                fixed_vals.push((n_mech + d, 0.0));
                            }
                        }
                        if let Some(&root) = verts.first() {
                            elec_active[root] = true;
                            for &d in &verts[1..] {
                                elec_active[d] = true;
                                adj[root].push(d);
                                adj[d].push(root);
                                relations.push((n_mech + d, n_mech + root, 1.0));
                            }
                            let label = format!("conductor_floating_{bc_index}");
                            floating_roots_check.push((root, *charge, label.clone()));
                            electrodes.push(ElectrodeInfo {
                                label,
                                bc_index,
                                dofs: verts,
                                fixed_voltage: None,
                                prescribed_charge: Some(*charge),
                                is_floating: true,
                                root_dof: Some(root),
                            });
                        }
                    }
                    ConductorRole::Terminal => {
                        return Err(
                            "unsupported: terminal electrodes (driven study) are not supported at order > 2 yet".into(),
                        );
                    }
                }
            }
            BcKind::Terminal { .. } => {
                return Err("unsupported: terminal electrodes (driven study) are not supported at order > 2 yet".into());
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

    let explicit_fixed_phi = fixed_phi_map.clone();
    for el in &electrodes {
        if el.is_floating && el.dofs.iter().any(|d| explicit_fixed_phi.contains_key(d)) {
            return Err(format!("floating electrode '{}' overlaps a fixed/grounded potential or terminal", el.label));
        }
    }

    // Connected-component electrical gauge BFS: pin a vertex DOF per floating electrical component
    // so the constant-potential nullspace `phi -> phi + c` is genuinely eliminated.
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
    for seed in (0..nv).chain(nv..n1) {
        if !elec_active[seed] || visited[seed] {
            continue;
        }
        gauge_pins.push(seed);
        fixed_vals.push((n_mech + seed, 0.0));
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

    for i in 0..n1 {
        if !elec_active[i] && !elec_anchored[i] {
            fixed_vals.push((n_mech + i, 0.0));
        }
    }

    let (red_all, g_all) = Reduction::try_build_real_with_values(n_tot, &relations, &fixed_vals)?;
    let (red_u, _) = Reduction::try_build_real_with_values(n_mech, &mech_rels, &mech_fixed)?;

    for (root, charge, name) in &floating_roots_check {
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

    Ok(HpPiezoConstraints {
        n1,
        n_u,
        u_nodes,
        node_to_u,
        n_mech,
        n_tot,
        red_all,
        red_u,
        g_all,
        n_u_red,
        n_phi_red,
        gauge_pins,
        electrodes,
        conductor_domains,
    })
}

/// Assembles the monolithic real symmetric indefinite matrix `[[K_uu_sub, K_up_sub], [K_up_sub^T, -K_pp]]`
/// and (when `need_mass`) the restricted mechanical mass `M_uu_sub`.
fn build_coupled_csr(pm: &H1PiezoMats3D, c: &HpPiezoConstraints, need_mass: bool) -> (Csr, Option<Csr>) {
    let n_mech = c.n_mech;
    let n1 = c.n1;
    let n_tot = c.n_tot;
    let k_pu_full = pm.k_up.transpose();

    let mut indptr = Vec::with_capacity(n_tot + 1);
    indptr.push(0);
    let mut indices = Vec::with_capacity(pm.k_uu.nnz() + pm.k_up.nnz() * 2 + pm.k_pp.nnz());
    let mut values = Vec::with_capacity(indices.capacity());

    for (u_idx, &d_s) in c.u_nodes.iter().enumerate() {
        for comp in 0..3 {
            let r_full = 3 * d_s + comp;
            let (uu_cols, uu_vals) = pm.k_uu.row(r_full);
            for (&col_u32, &val) in uu_cols.iter().zip(uu_vals) {
                let col_f = col_u32 as usize;
                let uc = c.node_to_u[col_f / 3];
                if uc != usize::MAX {
                    indices.push(3 * uc + (col_f % 3));
                    values.push(val);
                }
            }
            let (up_cols, up_vals) = pm.k_up.row(r_full);
            for (&col_u32, &val) in up_cols.iter().zip(up_vals) {
                indices.push(n_mech + col_u32 as usize);
                values.push(val);
            }
            let _ = u_idx;
            indptr.push(indices.len());
        }
    }
    for d_p in 0..n1 {
        let (pu_cols, pu_vals) = k_pu_full.row(d_p);
        for (&col_u32, &val) in pu_cols.iter().zip(pu_vals) {
            let col_f = col_u32 as usize;
            let uc = c.node_to_u[col_f / 3];
            if uc != usize::MAX {
                indices.push(3 * uc + (col_f % 3));
                values.push(val);
            }
        }
        let (pp_cols, pp_vals) = pm.k_pp.row(d_p);
        for (&col_u32, &val) in pp_cols.iter().zip(pp_vals) {
            indices.push(n_mech + col_u32 as usize);
            values.push(-val);
        }
        indptr.push(indices.len());
    }
    let k_full = Csr::from_raw(n_tot, n_tot, indptr, indices, values);

    let m_uu_sub = need_mass.then(|| {
        if c.n_u == c.n1 {
            return pm.m_uu.clone();
        }
        let mut m_ip = Vec::with_capacity(n_mech + 1);
        m_ip.push(0);
        let mut m_idx = Vec::with_capacity(pm.m_uu.nnz());
        let mut m_val = Vec::with_capacity(pm.m_uu.nnz());
        for &d_s in &c.u_nodes {
            for comp in 0..3 {
                let r_full = 3 * d_s + comp;
                let (cols, vals) = pm.m_uu.row(r_full);
                for (&col_u32, &val) in cols.iter().zip(vals) {
                    let col_f = col_u32 as usize;
                    let uc = c.node_to_u[col_f / 3];
                    if uc != usize::MAX {
                        m_idx.push(3 * uc + (col_f % 3));
                        m_val.push(val);
                    }
                }
                m_ip.push(m_idx.len());
            }
        }
        Csr::from_raw(n_mech, n_mech, m_ip, m_idx, m_val)
    });

    (k_full, m_uu_sub)
}

fn add_surface_charge_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    spec: &Problem,
    conductor_domains: &[i32],
    f_phi: &mut [f64],
) -> Result<(), String> {
    let any_sc = spec.bcs.iter().any(|b| matches!(b.kind, BcKind::SurfaceCharge(s) if s != 0.0));
    if !any_sc {
        return Ok(());
    }
    let (tri_map, quad_map) = build_facet_parent_cell_map(mixed, conductor_domains);
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut vals = Vec::new();
    let mut grads = Vec::new();

    for bc in &spec.bcs {
        let BcKind::SurfaceCharge(sigma_s) = &bc.kind else { continue };
        if *sigma_s == 0.0 {
            continue;
        }
        // Sign convention matches `piezo_asm.rs:1994`: `qc = -sigma_s` in 3D.
        let qc = -*sigma_s;

        for fc in 0..mixed.n_facets() {
            if !bc.labels.contains(&mixed.facet_labels[fc]) {
                continue;
            }
            let ft = mixed.facet_type(fc);
            let fv = mixed.facet(fc);
            let parent_c = match ft {
                FacetType::Edge2 => continue,
                FacetType::Tri3 => tri_map.get(&sorted_tri_face([fv[0], fv[1], fv[2]])).copied(),
                FacetType::Quad4 => quad_map.get(&canonical_quad_face([fv[0], fv[1], fv[2], fv[3]])).copied(),
            };
            let Some(parent_c) = parent_c else { continue };
            let ct_parent = mixed.cell_type(parent_c);
            let iso = IsoparametricCell::from_mesh(mixed, parent_c);
            let ord = dof_map.cell_orders(mixed, parent_c);
            let orient = dof_map.cell_orientation(parent_c);
            let s_dofs = dof_map.cell_dofs(parent_c);
            let nloc = s_dofs.len();
            vals.resize(nloc, 0.0);
            grads.resize(nloc, [0.0; 3]);

            let g_extra = iso.geom_order().min(4);
            let deg = if iso.curved {
                (2 * order as usize + 8 + g_extra).max(16)
            } else {
                (2 * order as usize + 2 + g_extra).max(6)
            };
            let rule_ct = match ft {
                FacetType::Tri3 => CellType::Tri,
                FacetType::Quad4 => CellType::Quad,
                FacetType::Edge2 => unreachable!(),
            };
            let rule = hp_quad_rule(rule_ct, deg);

            for (uv_pt, &wq) in rule.pts.iter().zip(&rule.w) {
                let uv = [uv_pt[0], uv_pt[1]];
                let (xi, dxi_du, dxi_dv) = facet_ref_point_and_tangents(mixed, parent_c, ft, fv, uv)
                    .ok_or_else(|| format!("facet {fc} corners do not match parent cell {parent_c}"))?;
                let jg = iso.eval_into(&xi, &mut sn, &mut sdn);
                let mut t0 = [0.0; 3];
                let mut t1 = [0.0; 3];
                for r in 0..3 {
                    t0[r] = jg.j[r][0] * dxi_du[0] + jg.j[r][1] * dxi_du[1] + jg.j[r][2] * dxi_du[2];
                    t1[r] = jg.j[r][0] * dxi_dv[0] + jg.j[r][1] * dxi_dv[1] + jg.j[r][2] * dxi_dv[2];
                }
                let cx = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
                let ds = (cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]).sqrt();
                if ds <= 0.0 {
                    continue;
                }
                eval_h1_into(ct_parent, &ord, orient, xi, &mut vals, &mut grads);
                let w_qc = wq * ds * qc;
                for (b, &d_s) in s_dofs.iter().enumerate() {
                    let phi = vals[b];
                    if phi != 0.0 {
                        f_phi[d_s] += w_qc * phi;
                    }
                }
            }
        }
    }
    Ok(())
}

struct EnergyQuadEval {
    nloc: usize,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    vals: Vec<f64>,
    grads: Vec<[f64; 3]>,
}

fn eval_piezo_energies_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    mats: &[PiezoCellMat],
    u_full_n1: &[f64],
    phi_full: &[f64],
    thermal: Option<&HpThermal>,
) -> (f64, f64) {
    let ord = CellOrders::uniform(order);
    let mut cache: HashMap<(OrientKey, usize), EnergyQuadEval> = HashMap::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut p2_vals = Vec::new();
    let mut p2_dxi = Vec::new();
    let (mut ue, mut ud) = (0.0, 0.0);

    for (c, mat) in mats.iter().enumerate() {
        if !mat.mech_active && !mat.elec_active {
            continue;
        }
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let g_ord = iso.geom_order();
        let deg = if g_ord <= 1 { 2 * order as usize + 2 } else { 2 * order as usize + g_ord.min(4) + 2 };
        let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), deg);
        let qe = cache.entry(key).or_insert_with(|| {
            let nloc = h1_entity_counts(ct, &ord).total;
            let orient = key.0.orientation();
            let rule = hp_quad_rule(ct, deg);
            let nq = rule.pts.len();
            let mut vals = vec![0.0; nq * nloc];
            let mut grads = vec![[0.0; 3]; nq * nloc];
            for (q, &xi) in rule.pts.iter().enumerate() {
                let s = q * nloc;
                eval_h1_into(ct, &ord, &orient, xi, &mut vals[s..s + nloc], &mut grads[s..s + nloc]);
            }
            EnergyQuadEval { nloc, pts: rule.pts, w: rule.w, vals, grads }
        });

        let s_dofs = dof_map.cell_dofs(c);
        for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
            let base = q * qe.nloc;
            let v_q = &qe.vals[base..base + qe.nloc];
            let g_q = &qe.grads[base..base + qe.nloc];
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let w_vol = wq * jg.det.abs();

            let mut g_u = [[0.0; 3]; 3];
            let mut g_p = [0.0; 3];
            for (b, &d_s) in s_dofs.iter().enumerate() {
                let gp = jg.map_grad(g_q[b]);
                let pv = phi_full[d_s];
                let off = 3 * d_s;
                for k in 0..3 {
                    g_p[k] += pv * gp[k];
                    g_u[0][k] += u_full_n1[off] * gp[k];
                    g_u[1][k] += u_full_n1[off + 1] * gp[k];
                    g_u[2][k] += u_full_n1[off + 2] * gp[k];
                }
            }
            let th_pt = thermal.map(|th| {
                let tq = match &th.field {
                    HpTempField::Uniform(tv) => *tv,
                    HpTempField::PerCell(tc) => tc[c],
                    HpTempField::NodalHp(tn) => s_dofs.iter().enumerate().map(|(b, &d_s)| v_q[b] * tn[d_s]).sum(),
                    HpTempField::NodalP2 { values, p2_dm } => {
                        femcore::fem_mixed::lagrange_shape_into(
                            ct,
                            LagrangeSpace::Order2Serendipity,
                            xi,
                            &mut p2_vals,
                            &mut p2_dxi,
                        );
                        p2_dm.cell_dofs(c).iter().enumerate().map(|(a, &gd)| p2_vals[a] * values[gd]).sum()
                    }
                };
                (&th.alpha[c], tq - th.t_ref)
            });
            let ev = eval_piezo_point(mat, 3, Plane::Strain, &g_u, &g_p, th_pt);
            ue += w_vol * ev.elastic_energy_density;
            ud += w_vol * ev.dielectric_energy_density;
        }
    }
    (ue, ud)
}

fn avg_to_p2_nodal_masked(sampler: &P2PlotSampler, active: &[bool], cell_arr: &[f64]) -> Vec<f64> {
    let p2_n1 = sampler.p2_dm.n_dofs;
    let nc = sampler.cell_slots.len();
    let mut sum_act = vec![0.0; p2_n1];
    let mut cnt_act = vec![0usize; p2_n1];
    let mut sum_all = vec![0.0; p2_n1];
    let mut cnt_all = vec![0usize; p2_n1];
    for c in 0..nc {
        let base = c * sampler.stride;
        let cdofs = sampler.p2_dm.cell_dofs(c);
        let is_act = active[c];
        for (a, &gd) in cdofs.iter().enumerate() {
            let v = cell_arr[base + a];
            sum_all[gd] += v;
            cnt_all[gd] += 1;
            if is_act {
                sum_act[gd] += v;
                cnt_act[gd] += 1;
            }
        }
    }
    (0..p2_n1)
        .map(|gd| {
            if cnt_act[gd] > 0 {
                sum_act[gd] / cnt_act[gd] as f64
            } else if cnt_all[gd] > 0 {
                sum_all[gd] / cnt_all[gd] as f64
            } else {
                0.0
            }
        })
        .collect()
}

fn pack_interleaved_4(n1: usize, u_full_n1: &[f64], phi_full: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(4 * n1);
    for d in 0..n1 {
        let off = 3 * d;
        out.push(u_full_n1[off]);
        out.push(u_full_n1[off + 1]);
        out.push(u_full_n1[off + 2]);
        out.push(phi_full[d]);
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn sample_static_piezo_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    sampler: &P2PlotSampler,
    mats: &[PiezoCellMat],
    elec_active: &[bool],
    u_full_n1: &[f64],
    phi_full: &[f64],
    thermal: Option<&HpThermal>,
    with_cell_fields: bool,
) -> (Vec<Field>, Vec<CellField>, f64, f64, f64, f64, f64) {
    let nc = sampler.cell_slots.len();
    let stride = sampler.stride;
    let mut raw_u: [Vec<f64>; 3] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut raw_phi = vec![f64::NAN; nc * stride];
    let mut vm_raw = vec![f64::NAN; nc * stride];
    let mut sig_raw: [Vec<f64>; 6] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut eps_raw: [Vec<f64>; 6] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut e_raw: [Vec<f64>; 3] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut d_raw: [Vec<f64>; 3] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut max_e = 0.0_f64;

    for c_idx in 0..nc {
        let tbl = &sampler.tables[sampler.cell_slots[c_idx]];
        let s_dofs = dof_map.cell_dofs(c_idx);
        let base = c_idx * stride;
        let mat = &mats[c_idx];
        let ct = mixed.cell_type(c_idx);
        let ref_nodes = lagrange_ref_nodes(ct, LagrangeSpace::Order2Serendipity);
        let iso = IsoparametricCell::from_mesh(mixed, c_idx);

        for (a, xi) in ref_nodes.iter().enumerate() {
            let row = a * tbl.nloc_hp;
            let v_row = &tbl.vals[row..row + tbl.nloc_hp];
            let g_row = &tbl.grads[row..row + tbl.nloc_hp];
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);

            let mut u_acc = [0.0_f64; 3];
            let mut phi_acc = 0.0_f64;
            let mut g_u = [[0.0_f64; 3]; 3];
            let mut g_p = [0.0_f64; 3];
            for (b, &d_s) in s_dofs.iter().enumerate() {
                let phi_b = v_row[b];
                let gp = jg.map_grad(g_row[b]);
                let pv = phi_full[d_s];
                phi_acc += phi_b * pv;
                let off = 3 * d_s;
                let ux = u_full_n1[off];
                let uy = u_full_n1[off + 1];
                let uz = u_full_n1[off + 2];
                u_acc[0] += phi_b * ux;
                u_acc[1] += phi_b * uy;
                u_acc[2] += phi_b * uz;
                for k in 0..3 {
                    g_p[k] += pv * gp[k];
                    g_u[0][k] += ux * gp[k];
                    g_u[1][k] += uy * gp[k];
                    g_u[2][k] += uz * gp[k];
                }
            }
            let th_pt = thermal.map(|th| {
                let tq = match &th.field {
                    HpTempField::Uniform(tv) => *tv,
                    HpTempField::PerCell(tc) => tc[c_idx],
                    HpTempField::NodalHp(tn) => s_dofs.iter().enumerate().map(|(b, &d_s)| v_row[b] * tn[d_s]).sum(),
                    HpTempField::NodalP2 { values, p2_dm } => values[p2_dm.cell_dofs(c_idx)[a]],
                };
                (&th.alpha[c_idx], tq - th.t_ref)
            });
            let ev = eval_piezo_point(mat, 3, Plane::Strain, &g_u, &g_p, th_pt);
            for comp in 0..3 {
                raw_u[comp][base + a] = if mat.mech_active { u_acc[comp] } else { 0.0 };
                e_raw[comp][base + a] = ev.e_field[comp];
                d_raw[comp][base + a] = ev.d_field[comp];
            }
            raw_phi[base + a] = phi_acc;
            let emag =
                (ev.e_field[0] * ev.e_field[0] + ev.e_field[1] * ev.e_field[1] + ev.e_field[2] * ev.e_field[2]).sqrt();
            max_e = max_e.max(emag);
            for k in 0..6 {
                sig_raw[k][base + a] = ev.stress[k];
                eps_raw[k][base + a] = ev.strain_wafer[k];
            }
            vm_raw[base + a] = crate::solid::von_mises(&ev.stress);
        }
    }

    let u_comps =
        [sampler.avg_to_p2_nodal(&raw_u[0]), sampler.avg_to_p2_nodal(&raw_u[1]), sampler.avg_to_p2_nodal(&raw_u[2])];
    let phi_nodal = avg_to_p2_nodal_masked(sampler, elec_active, &raw_phi);
    let vm_nodal = sampler.avg_to_p2_nodal(&vm_raw);
    let n_p2 = sampler.p2_dm.n_dofs;
    let umax = (0..n_p2)
        .map(|a| {
            let (ux, uy, uz) = (u_comps[0][a], u_comps[1][a], u_comps[2][a]);
            (ux * ux + uy * uy + uz * uz).sqrt()
        })
        .fold(0.0_f64, f64::max);
    let vmax = vm_nodal.iter().copied().fold(0.0_f64, f64::max);
    let phi_min = phi_nodal.iter().copied().fold(f64::INFINITY, f64::min);
    let phi_max = phi_nodal.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    let mut fields = vec![
        Field::vector("u", "m", &["x", "y", "z"], &u_comps).with_sample_order(2),
        Field::scalar("phi", "V", phi_nodal).with_sample_order(2),
        Field::scalar("von Mises", "Pa", vm_nodal).with_sample_order(2),
    ];
    let mut cell_fields = Vec::new();
    if with_cell_fields {
        for (comp, ax) in ["x", "y", "z"].iter().enumerate() {
            cell_fields.push(CellField {
                name: format!("u{ax}"),
                unit: "m".into(),
                nloc: stride,
                re: std::mem::take(&mut raw_u[comp]),
                im: Vec::new(),
                sample_order: Some(2),
            });
        }
        cell_fields.push(CellField {
            name: "phi".into(),
            unit: "V".into(),
            nloc: stride,
            re: raw_phi,
            im: Vec::new(),
            sample_order: Some(2),
        });
        for (comp, ax) in ["x", "y", "z"].iter().enumerate() {
            cell_fields.push(CellField {
                name: format!("E{ax}"),
                unit: "V/m".into(),
                nloc: stride,
                re: e_raw[comp].clone(),
                im: Vec::new(),
                sample_order: Some(2),
            });
        }
        for (comp, ax) in ["x", "y", "z"].iter().enumerate() {
            cell_fields.push(CellField {
                name: format!("D{ax}"),
                unit: "C/m^2".into(),
                nloc: stride,
                re: d_raw[comp].clone(),
                im: Vec::new(),
                sample_order: Some(2),
            });
        }
        cell_fields.push(CellField {
            name: "von Mises".into(),
            unit: "Pa".into(),
            nloc: stride,
            re: vm_raw,
            im: Vec::new(),
            sample_order: Some(2),
        });
    }

    for (idx, sig_comp) in sig_raw.into_iter().enumerate() {
        let sname = stress_name(3, idx);
        let nodal = sampler.avg_to_p2_nodal(&sig_comp);
        fields.push(Field::scalar(sname, "Pa", nodal).with_sample_order(2));
        if with_cell_fields {
            cell_fields.push(CellField {
                name: sname.into(),
                unit: "Pa".into(),
                nloc: stride,
                re: sig_comp,
                im: Vec::new(),
                sample_order: Some(2),
            });
        }
    }
    let strain_nodal: Vec<Vec<f64>> = eps_raw.iter().map(|comp| sampler.avg_to_p2_nodal(comp)).collect();
    let e_nodal: [Vec<f64>; 3] = std::array::from_fn(|k| avg_to_p2_nodal_masked(sampler, elec_active, &e_raw[k]));
    let d_nodal: [Vec<f64>; 3] = std::array::from_fn(|k| avg_to_p2_nodal_masked(sampler, elec_active, &d_raw[k]));
    fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal).with_sample_order(2));
    fields.push(Field::vector("E", "V/m", &["x", "y", "z"], &e_nodal).with_sample_order(2));
    fields.push(Field::vector("D", "C/m^2", &["x", "y", "z"], &d_nodal).with_sample_order(2));

    (fields, cell_fields, umax, vmax, phi_min, phi_max, max_e)
}

#[allow(clippy::too_many_arguments)]
fn sample_eigen_piezo_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    sampler: &P2PlotSampler,
    elec_active: &[bool],
    u_hp: &mut [f64],
    phi_hp: &mut [f64],
    with_cell_fields: bool,
) -> (Vec<Field>, Vec<CellField>) {
    let nc = sampler.cell_slots.len();
    let stride = sampler.stride;
    let mut raw_u: [Vec<f64>; 3] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut raw_phi = vec![f64::NAN; nc * stride];
    let mut eps_raw: [Vec<f64>; 6] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut e_raw: [Vec<f64>; 3] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    let mut anchor_u = 0.0_f64;
    let mut anchor_p = 0.0_f64;

    for c_idx in 0..nc {
        let tbl = &sampler.tables[sampler.cell_slots[c_idx]];
        let s_dofs = dof_map.cell_dofs(c_idx);
        let base = c_idx * stride;
        let is_mech = sampler.active_cell[c_idx];
        let is_elec = elec_active[c_idx];
        let ct = mixed.cell_type(c_idx);
        let ref_nodes = lagrange_ref_nodes(ct, LagrangeSpace::Order2Serendipity);
        let iso = IsoparametricCell::from_mesh(mixed, c_idx);

        for (a, xi) in ref_nodes.iter().enumerate() {
            let row = a * tbl.nloc_hp;
            let v_row = &tbl.vals[row..row + tbl.nloc_hp];
            let g_row = &tbl.grads[row..row + tbl.nloc_hp];
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);

            let mut u_acc = [0.0_f64; 3];
            let mut phi_acc = 0.0_f64;
            let mut g_u = [[0.0_f64; 3]; 3];
            let mut g_p = [0.0_f64; 3];
            for (b, &d_s) in s_dofs.iter().enumerate() {
                let phi_b = v_row[b];
                let gp = jg.map_grad(g_row[b]);
                let pv = phi_hp[d_s];
                phi_acc += phi_b * pv;
                let off = 3 * d_s;
                let ux = u_hp[off];
                let uy = u_hp[off + 1];
                let uz = u_hp[off + 2];
                u_acc[0] += phi_b * ux;
                u_acc[1] += phi_b * uy;
                u_acc[2] += phi_b * uz;
                for k in 0..3 {
                    g_p[k] += pv * gp[k];
                    g_u[0][k] += ux * gp[k];
                    g_u[1][k] += uy * gp[k];
                    g_u[2][k] += uz * gp[k];
                }
            }
            for comp in 0..3 {
                let uv = if is_mech { u_acc[comp] } else { 0.0 };
                raw_u[comp][base + a] = uv;
                if is_mech && uv.abs() > anchor_u.abs() {
                    anchor_u = uv;
                }
                e_raw[comp][base + a] = if is_elec { -g_p[comp] } else { 0.0 };
            }
            raw_phi[base + a] = phi_acc;
            if is_elec && phi_acc.abs() > anchor_p.abs() {
                anchor_p = phi_acc;
            }
            if is_mech {
                eps_raw[0][base + a] = g_u[0][0];
                eps_raw[1][base + a] = g_u[1][1];
                eps_raw[2][base + a] = g_u[2][2];
                eps_raw[3][base + a] = g_u[0][1] + g_u[1][0];
                eps_raw[4][base + a] = g_u[1][2] + g_u[2][1];
                eps_raw[5][base + a] = g_u[0][2] + g_u[2][0];
            } else {
                for k in 0..6 {
                    eps_raw[k][base + a] = 0.0;
                }
            }
        }
    }

    let anchor = if anchor_u.abs() > 0.0 { anchor_u } else { anchor_p };
    let scale = if anchor.abs() > 0.0 { 1.0 / anchor } else { 1.0 };
    if scale != 1.0 {
        for v in u_hp.iter_mut() {
            *v *= scale;
        }
        for v in phi_hp.iter_mut() {
            *v *= scale;
        }
        for c_idx in 0..nc {
            let n_p2 = sampler.tables[sampler.cell_slots[c_idx]].n_p2;
            let base = c_idx * stride;
            for a in 0..n_p2 {
                raw_phi[base + a] *= scale;
                for comp in 0..3 {
                    raw_u[comp][base + a] *= scale;
                    e_raw[comp][base + a] *= scale;
                }
                for k in 0..6 {
                    eps_raw[k][base + a] *= scale;
                }
            }
        }
    }

    let u_comps =
        [sampler.avg_to_p2_nodal(&raw_u[0]), sampler.avg_to_p2_nodal(&raw_u[1]), sampler.avg_to_p2_nodal(&raw_u[2])];
    let phi_nodal = avg_to_p2_nodal_masked(sampler, elec_active, &raw_phi);
    let strain_nodal: Vec<Vec<f64>> = eps_raw.iter().map(|comp| sampler.avg_to_p2_nodal(comp)).collect();
    let e_nodal: [Vec<f64>; 3] = std::array::from_fn(|k| avg_to_p2_nodal_masked(sampler, elec_active, &e_raw[k]));

    let fields = vec![
        Field::vector("u", "a.u.", &["x", "y", "z"], &u_comps).with_sample_order(2),
        Field::scalar("phi", "a.u.", phi_nodal).with_sample_order(2),
        Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal).with_sample_order(2),
        Field::vector("E", "V/m", &["x", "y", "z"], &e_nodal).with_sample_order(2),
    ];
    let cell_fields = if with_cell_fields {
        let [rx, ry, rz] = raw_u;
        vec![
            CellField {
                name: "ux".into(),
                unit: "a.u.".into(),
                nloc: stride,
                re: rx,
                im: Vec::new(),
                sample_order: Some(2),
            },
            CellField {
                name: "uy".into(),
                unit: "a.u.".into(),
                nloc: stride,
                re: ry,
                im: Vec::new(),
                sample_order: Some(2),
            },
            CellField {
                name: "uz".into(),
                unit: "a.u.".into(),
                nloc: stride,
                re: rz,
                im: Vec::new(),
                sample_order: Some(2),
            },
            CellField {
                name: "phi".into(),
                unit: "a.u.".into(),
                nloc: stride,
                re: raw_phi,
                im: Vec::new(),
                sample_order: Some(2),
            },
        ]
    } else {
        Vec::new()
    };
    (fields, cell_fields)
}

/// Solves a 3D coupled piezoelectric `static` or `eigenfrequency` problem at polynomial order
/// `3..=8` using `femcore::hp` hierarchical `H¹` elements, storing full degree-`p` `(ux, uy, uz, phi)`
/// vectors in [`HpModalData`] (`n_comp = 4`) and P2-sampled plot fields on [`SolveResult::solutions`].
pub fn solve_piezo_hp(_raw_mesh: &Mesh, mixed: &MixedDiscretisation, spec: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let mut tl = t0;

    if mixed.dim != 3 {
        return Err(format!("unsupported: piezoelectric hp solver requires a 3D mesh, got {}D", mixed.dim));
    }
    if !matches!(spec.study, Study::Static | Study::Eigenfrequency { .. }) {
        return Err(format!(
            "unsupported: piezoelectric hp solver supports only 'static' and 'eigenfrequency' studies, not '{}'",
            spec.study.kind()
        ));
    }
    let order = u8::try_from(spec.order).ok().filter(|&o| is_supported_hp_order(o)).ok_or_else(|| {
        format!("unsupported: sms piezoelectric hp solver supports orders 3..={MAX_SMS_HP_ORDER}, not {}", spec.order)
    })?;
    if spec.plane == Plane::Generalized {
        return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
    }
    if spec.prestress {
        return Err("unsupported: linearized prestress is not supported at order > 2 yet".into());
    }
    if spec.materials.has_pml() {
        return Err("unsupported: PML is not supported at order > 2 yet".into());
    }
    if spec.has_infinite_elements() {
        return Err("unsupported: infinite_element domains are not supported at order > 2 yet".into());
    }
    if spec.rigid_body_removal {
        return Err("unsupported: rigid_body_removal is not supported at order > 2 yet".into());
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::LowReflecting | BcKind::Pinned)) {
        return Err(
            "unsupported: low-reflecting and pinned boundary conditions are not supported at order > 2 yet".into()
        );
    }
    if spec
        .bcs
        .iter()
        .any(|b| matches!(b.kind, BcKind::Terminal { .. } | BcKind::Conductor { role: ConductorRole::Terminal, .. }))
    {
        return Err("unsupported: terminal electrodes (driven study) are not supported at order > 2 yet".into());
    }
    if matches!(spec.study, Study::Static) && spec.solver == LinearSolver::Iterative {
        return Err(
            "unsupported: iterative solver is not supported for high-order coupled piezoelectric static solves yet; choose solver = \"direct\" or \"auto\""
                .into(),
        );
    }
    if spec.periodic.iter().any(|p| p.phase.sin().abs() >= 1e-12) {
        return Err(
            "unsupported: non-zero Floquet phase is not supported on high-order piezoelectric studies yet".into()
        );
    }

    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Roller)) {
        return Err("unsupported: oblique roller constraints are not supported at order > 2 yet".into());
    }

    let is_eigen = matches!(spec.study, Study::Eigenfrequency { .. });
    if !is_eigen {
        let has_mech_fixed = spec.bcs.iter().any(|bc| match bc.kind {
            BcKind::Fixed { fixed, .. } => fixed.iter().any(|&f| f),
            BcKind::Symmetry { .. } | BcKind::Roller | BcKind::Pinned => true,
            _ => false,
        });
        if !has_mech_fixed {
            return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
        }
    }

    let (by_dom, mats) = resolve_piezo_mats_mixed(mixed, spec, is_eigen)?;
    if is_eigen {
        let has_loss = mats.iter().any(|m| m.mech_active && m.eta_s_eff > 0.0);
        let has_visc = mats.iter().any(|m| m.mech_active && m.eta.iter().flatten().any(|&v| v != 0.0));
        let has_diel_loss = mats.iter().any(|m| m.elec_active && m.eps_im.iter().flatten().any(|&v| v.abs() > 0.0));
        if has_loss || has_visc || has_diel_loss {
            return Err(
                "unsupported: structural loss, viscoelastic viscosity, and dielectric loss are not supported for high-order piezoelectric eigenfrequency yet"
                    .into(),
            );
        }
    }

    let matched = if !spec.periodic.is_empty() {
        let mut out = Vec::with_capacity(spec.periodic.len());
        for p in &spec.periodic {
            out.push(crate::floquet::match_mixed_periodic_vertices(mixed, p)?);
        }
        out
    } else {
        Vec::new()
    };
    let dof_map = if !matched.is_empty() {
        let vmap_refs: Vec<&HashMap<u32, u32>> = matched.iter().map(|(_, m)| m).collect();
        let vkey = hp_periodic_vkey(mixed.n_points(), &vmap_refs);
        HpDofMap::with_vkey(mixed, HpSpace::H1, HpOrderSpec::uniform(mixed, order), vkey)
    } else {
        HpDofMap::uniform(mixed, HpSpace::H1, order)
    };
    let mut scalar_periodic_rels = Vec::new();
    for (p, (src_facets, vmap)) in spec.periodic.iter().zip(&matched) {
        let s_rels = hp_periodic_relations(mixed, &dof_map, src_facets, vmap, p.phase)?;
        for (dst_s, src_s, factor) in s_rels {
            scalar_periodic_rels.push((dst_s, src_s, factor.re));
        }
    }

    let constraints = build_piezo_constraints_hp(mixed, &dof_map, spec, &mats, &scalar_periodic_rels)?;
    let n1 = constraints.n1;
    let n_mech = constraints.n_mech;
    let n_tot = constraints.n_tot;
    let n_u_red = constraints.n_u_red;
    let n_tot_red = constraints.red_all.n_reduced();

    let inactive_mech: Vec<i32> = by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom).collect();
    let c_voigt: Vec<M6> = mats.iter().map(|m| m.c6).collect();
    let e_mat: Vec<[[f64; 6]; 3]> = mats.iter().map(|m| m.e).collect();
    let eps_s: Vec<M3> = mats.iter().map(|m| m.eps_re).collect();
    let rho: Vec<f64> = mats.iter().map(|m| m.rho).collect();
    let mech_active: Vec<bool> = mats.iter().map(|m| m.mech_active).collect();
    let elec_active: Vec<bool> = mats.iter().map(|m| m.elec_active).collect();
    crate::solid::lap(&mut tl, "setup (piezo hp materials, constraints)");

    let pm = assemble_h1_piezo_3d(mixed, &dof_map, &c_voigt, &e_mat, &eps_s, &rho, &mech_active, &elec_active);
    let (k_full, m_uu_sub) = build_coupled_csr(&pm, &constraints, is_eigen);
    drop(pm);
    let k_red = congruence_real(&constraints.red_all, &k_full)?;
    crate::solid::lap(&mut tl, "coupled hp piezo assembly");

    let vkey = if spec.periodic.is_empty() { Vec::new() } else { dof_map.vkey.clone() };

    match spec.study {
        Study::Static => {
            let thermal = resolve_hp_thermal_with_inactive(mixed, &dof_map, spec, &inactive_mech)?;
            let mut f_u_full = vec![0.0; 3 * n1];
            add_load_bcs_hp_with_inactive(mixed, &dof_map, order, spec, &inactive_mech, &mut f_u_full)?;
            let mut f_mech_elec = vec![0.0; n_tot];
            f_mech_elec[..n_mech].copy_from_slice(&constraints.restrict_u_vec(&f_u_full));
            add_surface_charge_hp(
                mixed,
                &dof_map,
                order,
                spec,
                &constraints.conductor_domains,
                &mut f_mech_elec[n_mech..],
            )?;
            for el in &constraints.electrodes {
                if let (true, Some(q), Some(root)) = (el.is_floating, el.prescribed_charge, el.root_dof) {
                    if q != 0.0 {
                        f_mech_elec[n_mech + root] -= q;
                    }
                }
            }
            let mut f_th = vec![0.0; n_tot];
            if let Some(ref th) = thermal {
                let mut f_th_u_full = vec![0.0; 3 * n1];
                add_thermal_load_hp(mixed, &dof_map, order, &c_voigt, th, &inactive_mech, &mut f_th_u_full);
                f_th[..n_mech].copy_from_slice(&constraints.restrict_u_vec(&f_th_u_full));
            }
            let f_full: Vec<f64> = f_mech_elec.iter().zip(&f_th).map(|(&a, &b)| a + b).collect();
            let rhs_red = constraints.red_all.lift_rhs(&k_full, &f_full, &constraints.g_all);
            crate::solid::lap(&mut tl, "loads");

            let (x_red, backend, chk) = solve_piezo_static_real_checked(&k_red, &rhs_red, n_u_red)?;
            let x_full = constraints.red_all.expand_with(&x_red, &constraints.g_all);
            crate::solid::lap(&mut tl, "linear solve");

            let u_full_n1 = constraints.expand_u_full(&x_full[..n_mech]);
            let phi_full = &x_full[n_mech..];
            let (ue, ud) =
                eval_piezo_energies_hp(mixed, &dof_map, order, &mats, &u_full_n1, phi_full, thermal.as_ref());
            let sampler = P2PlotSampler::new_with_grads(mixed, &dof_map, order, &inactive_mech);
            let (fields, cell_fields, umax, vmax, phi_min, phi_max, max_e) = sample_static_piezo_hp(
                mixed,
                &dof_map,
                &sampler,
                &mats,
                &elec_active,
                &u_full_n1,
                phi_full,
                thermal.as_ref(),
                spec.compute_cell_fields,
            );
            crate::solid::lap(&mut tl, "postprocess (fields, energies, charges)");

            let utot = ue + ud;
            let mut scalars = vec![
                ("max |u| (m)".into(), Scalar::Num(umax)),
                ("max von Mises (Pa)".into(), Scalar::Num(vmax)),
                ("min phi (V)".into(), Scalar::Num(phi_min)),
                ("max phi (V)".into(), Scalar::Num(phi_max)),
                ("max |E| (V/m)".into(), Scalar::Num(max_e)),
                ("elastic energy (J)".into(), Scalar::Num(ue)),
                ("dielectric energy (J)".into(), Scalar::Num(ud)),
            ];
            if utot > 0.0 {
                scalars.push(("mechanical energy share".into(), Scalar::Num(ue / utot)));
                scalars.push(("electrical energy share".into(), Scalar::Num(ud / utot)));
            }

            let kx = k_full.matvec(&x_full);
            let mut driven_pairs: Vec<(f64, f64)> = Vec::new();
            let mut has_ground = false;
            for (k, el) in constraints.electrodes.iter().enumerate() {
                let q: f64 = el.dofs.iter().map(|&v| -(kx[n_mech + v] - f_th[n_mech + v])).sum();
                scalars.push((format!("charge {} (C)", k + 1), Scalar::Num(q)));
                if let Some(root) = el.root_dof {
                    scalars.push((format!("V {} (V)", k + 1), Scalar::Num(x_full[n_mech + root])));
                }
                if let Some(v) = el.fixed_voltage {
                    if v == 0.0 {
                        has_ground = true;
                    } else {
                        driven_pairs.push((v, q));
                    }
                }
            }
            if driven_pairs.len() == 1 && has_ground && driven_pairs[0].0.abs() > 0.0 {
                scalars.push(("capacitance (F)".into(), Scalar::Num(driven_pairs[0].1 / driven_pairs[0].0)));
            }

            let mut diag = crate::diag::SmsDiag::new(chk.solver_kind);
            diag.absorb_direct(&chk);
            let (diagnostics, error_budget) = diag.finish();

            let hp_data = HpModalData {
                space: HpFieldSpace::H1,
                order,
                n_comp: 4,
                cell_orders: Vec::new(),
                vkey,
                solutions: vec![HpModalSolution {
                    names: vec!["ux".into(), "uy".into(), "uz".into(), "phi".into()],
                    unit: "m, V".into(),
                    re: pack_interleaved_4(n1, &u_full_n1, phi_full),
                    im: Vec::new(),
                }],
            };
            let log = vec![format!(
                "hierarchical coupled piezoelectric hp static (order {order}): {n_tot} dofs -> {n_tot_red} reduced (u={n_u_red}, phi={}), {} gauge pin(s), backend {backend:?}",
                constraints.n_phi_red,
                constraints.gauge_pins.len()
            )];

            Ok(SolveResult {
                physics: "sms".into(),
                study: "static".into(),
                order,
                dim: 3,
                solutions: vec![Solution {
                    label: "static".into(),
                    fields,
                    cell_fields,
                    value: None,
                    eigenvalue: None,
                }],
                scalars,
                mode_scalars: Vec::new(),
                log,
                seconds: t0.elapsed().as_secs_f64(),
                dofs: n_tot,
                diagnostics: Some(diagnostics),
                error_budget: Some(error_budget),
                extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
            })
        }
        Study::Eigenfrequency { n_modes, f_search } => {
            let m_uu_sub = m_uu_sub.expect("mass assembled for eigenfrequency");
            let m_uu_red = congruence_real(&constraints.red_u, &m_uu_sub)?;
            drop(m_uu_sub);
            let k_pp_red = sub_csr(&k_red, n_u_red, n_tot_red, n_u_red, n_tot_red);
            let k_pu_red = sub_csr(&k_red, n_u_red, n_tot_red, 0, n_u_red);

            crate::diag::check_mode_count_for_dofs(n_modes, n_u_red, "free mechanical dofs")?;
            let nm_ask = if spec.min_freq_hz > 0.0 {
                let cap =
                    if n_u_red <= crate::diag::SMALL_DENSE_EIG_MAX_N { n_u_red } else { n_u_red.saturating_sub(1) };
                (n_modes + 6).min(cap).max(n_modes)
            } else {
                n_modes
            };

            let solved =
                solve_piezo_real_schur(n_u_red, n_tot_red, nm_ask, f_search, &k_red, &m_uu_red, &k_pp_red, &k_pu_red)?;
            crate::solid::lap(&mut tl, "Schur eigensolve");

            let kept_idx: Vec<usize> = if spec.min_freq_hz > 0.0 {
                let mut idx: Vec<usize> =
                    solved.freqs.iter().enumerate().filter(|(_, &f)| f >= spec.min_freq_hz).map(|(i, _)| i).collect();
                if idx.is_empty() {
                    return Err("no coupled piezoelectric eigenfrequencies converged above min_freq_hz".into());
                }
                if f_search > 0.0 {
                    idx.sort_by(|&a, &b| {
                        (solved.freqs[a] - f_search).abs().total_cmp(&(solved.freqs[b] - f_search).abs())
                    });
                }
                idx.truncate(n_modes);
                idx.sort_by(|&a, &b| solved.freqs[a].total_cmp(&solved.freqs[b]));
                idx
            } else {
                (0..solved.freqs.len()).collect()
            };

            let unit_mask: Vec<f64> = mech_active.iter().map(|&a| if a { 1.0 } else { 0.0 }).collect();
            let m1_l2 = assemble_h1_scalar_mass(mixed, &dof_map, &unit_mask);
            let sampler = P2PlotSampler::new_with_grads(mixed, &dof_map, order, &inactive_mech);

            let mut solutions = Vec::with_capacity(kept_idx.len());
            let mut hp_solutions = Vec::with_capacity(kept_idx.len());
            let mut scalars = Vec::new();
            let mut mode_scalars: Vec<ModeScalarMeta> = Vec::new();
            let mut kept_residuals = Vec::with_capacity(kept_idx.len());

            for (j, &i) in kept_idx.iter().enumerate() {
                let freq = solved.freqs[i];
                kept_residuals.push(solved.residuals[i]);
                let x_full = constraints.red_all.expand_with(&solved.reduced_vecs[i], &constraints.g_all);
                let mut u_hp = constraints.expand_u_full(&x_full[..n_mech]);
                let mut phi_hp = x_full[n_mech..].to_vec();

                let (fields, cell_fields) = sample_eigen_piezo_hp(
                    mixed,
                    &dof_map,
                    &sampler,
                    &elec_active,
                    &mut u_hp,
                    &mut phi_hp,
                    spec.compute_cell_fields,
                );
                let (ue, ud) = eval_piezo_energies_hp(mixed, &dof_map, order, &mats, &u_hp, &phi_hp, None);
                let utot = ue + ud;
                let (mech_share, elec_share) = if utot > 0.0 { (ue / utot, ud / utot) } else { (1.0, 0.0) };

                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "f",
                    "Hz",
                    format!("f{} (Hz)", j + 1),
                    Scalar::Num(freq),
                );
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "mechanical energy share",
                    "",
                    format!("mechanical energy share {}", j + 1),
                    Scalar::Num(mech_share),
                );
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "electrical energy share",
                    "",
                    format!("electrical energy share {}", j + 1),
                    Scalar::Num(elec_share),
                );
                push_interleaved_shares_real(&m1_l2, n1, &u_hp, &mut scalars, &mut mode_scalars, j);

                solutions.push(Solution {
                    label: format!("mode {}: {:.6} Hz", j + 1, freq),
                    fields,
                    cell_fields,
                    value: Some(freq),
                    eigenvalue: Some([freq, 0.0]),
                });
                hp_solutions.push(HpModalSolution {
                    names: vec!["ux".into(), "uy".into(), "uz".into(), "phi".into()],
                    unit: "a.u.".into(),
                    re: pack_interleaved_4(n1, &u_hp, &phi_hp),
                    im: Vec::new(),
                });
            }
            crate::solid::lap(&mut tl, "postprocess (fields, shares, energies)");

            scalars.push(crate::pml::sms_field_frame(3, Vec::new()).scalar());
            let mut diag = crate::diag::SmsDiag::new(solved.solver_kind);
            diag.record_mode_residuals(solved.solver_kind, kept_residuals, solved.converged, Some(solved.restarts));
            let (diagnostics, error_budget) = diag.finish();

            let hp_data = HpModalData {
                space: HpFieldSpace::H1,
                order,
                n_comp: 4,
                cell_orders: Vec::new(),
                vkey,
                solutions: hp_solutions,
            };
            let log = vec![
                format!(
                    "hierarchical coupled piezoelectric hp eigenfrequency (order {order}, Hermitian Schur, Krylov dimension {}{}): {n_tot} total dofs -> {n_tot_red} reduced (u={n_u_red}, phi={}), {} gauge pin(s)",
                    solved.dim,
                    if solved.converged { "" } else { ", incomplete" },
                    constraints.n_phi_red,
                    constraints.gauge_pins.len()
                ),
                format!("coupled piezo factorization backend: {:?}", solved.backend),
            ];

            Ok(SolveResult {
                physics: "sms".into(),
                study: "eigenfrequency".into(),
                order,
                dim: 3,
                solutions,
                scalars,
                mode_scalars,
                log,
                seconds: t0.elapsed().as_secs_f64(),
                dofs: n_tot,
                diagnostics: Some(diagnostics),
                error_budget: Some(error_budget),
                extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
            })
        }
        _ => unreachable!("study guarded above"),
    }
}

pub(crate) struct PiezoHpAssembly {
    pub constraints: HpPiezoConstraints,
    pub k_red: Csr,
    pub m_uu_red: Option<Csr>,
    pub f_full: Vec<f64>,
    pub rhs_red: Vec<f64>,
    pub n_u_red: usize,
    pub n_tot_red: usize,
}

pub(crate) fn assemble_piezo_hp_for_sens(
    mixed: &MixedDiscretisation,
    spec: &Problem,
    is_eigen: bool,
) -> Result<PiezoHpAssembly, String> {
    if mixed.dim != 3 {
        return Err(format!("unsupported: piezoelectric hp sensitivity requires a 3D mesh, got {}D", mixed.dim));
    }
    let order = u8::try_from(spec.order).ok().filter(|&o| is_supported_hp_order(o)).ok_or_else(|| {
        format!(
            "unsupported: sms piezoelectric hp sensitivity supports orders 3..={MAX_SMS_HP_ORDER}, not {}",
            spec.order
        )
    })?;
    if spec.plane == Plane::Generalized {
        return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
    }
    if spec.prestress {
        return Err("unsupported: linearized prestress is not supported at order > 2 yet".into());
    }
    if spec.materials.has_pml() {
        return Err("unsupported: PML is not supported at order > 2 yet".into());
    }
    if spec.has_infinite_elements() {
        return Err("unsupported: infinite_element domains are not supported at order > 2 yet".into());
    }
    if spec.rigid_body_removal {
        return Err("unsupported: rigid_body_removal is not supported at order > 2 yet".into());
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::LowReflecting | BcKind::Pinned)) {
        return Err(
            "unsupported: low-reflecting and pinned boundary conditions are not supported at order > 2 yet".into()
        );
    }
    if spec
        .bcs
        .iter()
        .any(|b| matches!(b.kind, BcKind::Terminal { .. } | BcKind::Conductor { role: ConductorRole::Terminal, .. }))
    {
        return Err("unsupported: terminal electrodes (driven study) are not supported at order > 2 yet".into());
    }
    if spec.periodic.iter().any(|p| p.phase.sin().abs() >= 1e-12) {
        return Err(
            "unsupported: non-zero Floquet phase is not supported on high-order piezoelectric studies yet".into()
        );
    }

    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Roller)) {
        return Err("unsupported: oblique roller constraints are not supported at order > 2 yet".into());
    }
    if !is_eigen {
        let has_mech_fixed = spec.bcs.iter().any(|bc| match bc.kind {
            BcKind::Fixed { fixed, .. } => fixed.iter().any(|&f| f),
            BcKind::Symmetry { .. } | BcKind::Roller | BcKind::Pinned => true,
            _ => false,
        });
        if !has_mech_fixed {
            return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
        }
    }

    let (by_dom, mats) = resolve_piezo_mats_mixed(mixed, spec, is_eigen)?;
    if is_eigen {
        let has_loss = mats.iter().any(|m| m.mech_active && m.eta_s_eff > 0.0);
        let has_visc = mats.iter().any(|m| m.mech_active && m.eta.iter().flatten().any(|&v| v != 0.0));
        let has_diel_loss = mats.iter().any(|m| m.elec_active && m.eps_im.iter().flatten().any(|&v| v.abs() > 0.0));
        if has_loss || has_visc || has_diel_loss {
            return Err(
                "unsupported: structural loss, viscoelastic viscosity, and dielectric loss are not supported for high-order piezoelectric eigenfrequency yet"
                    .into(),
            );
        }
    }

    let matched = if !spec.periodic.is_empty() {
        let mut out = Vec::with_capacity(spec.periodic.len());
        for p in &spec.periodic {
            out.push(crate::floquet::match_mixed_periodic_vertices(mixed, p)?);
        }
        out
    } else {
        Vec::new()
    };
    let dof_map = if !matched.is_empty() {
        let vmap_refs: Vec<&HashMap<u32, u32>> = matched.iter().map(|(_, m)| m).collect();
        let vkey = hp_periodic_vkey(mixed.n_points(), &vmap_refs);
        HpDofMap::with_vkey(mixed, HpSpace::H1, HpOrderSpec::uniform(mixed, order), vkey)
    } else {
        HpDofMap::uniform(mixed, HpSpace::H1, order)
    };
    let mut scalar_periodic_rels = Vec::new();
    for (p, (src_facets, vmap)) in spec.periodic.iter().zip(&matched) {
        let s_rels = hp_periodic_relations(mixed, &dof_map, src_facets, vmap, p.phase)?;
        for (dst_s, src_s, factor) in s_rels {
            scalar_periodic_rels.push((dst_s, src_s, factor.re));
        }
    }

    let constraints = build_piezo_constraints_hp(mixed, &dof_map, spec, &mats, &scalar_periodic_rels)?;
    let n1 = constraints.n1;
    let n_mech = constraints.n_mech;
    let n_tot = constraints.n_tot;
    let n_u_red = constraints.n_u_red;
    let n_tot_red = constraints.red_all.n_reduced();

    let inactive_mech: Vec<i32> = by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom).collect();
    let c_voigt: Vec<M6> = mats.iter().map(|m| m.c6).collect();
    let e_mat: Vec<[[f64; 6]; 3]> = mats.iter().map(|m| m.e).collect();
    let eps_s: Vec<M3> = mats.iter().map(|m| m.eps_re).collect();
    let rho: Vec<f64> = mats.iter().map(|m| m.rho).collect();
    let mech_active: Vec<bool> = mats.iter().map(|m| m.mech_active).collect();
    let elec_active: Vec<bool> = mats.iter().map(|m| m.elec_active).collect();

    let pm = assemble_h1_piezo_3d(mixed, &dof_map, &c_voigt, &e_mat, &eps_s, &rho, &mech_active, &elec_active);
    let (k_full, m_uu_sub) = build_coupled_csr(&pm, &constraints, is_eigen);
    drop(pm);
    let k_red = congruence_real(&constraints.red_all, &k_full)?;
    let m_uu_red = match m_uu_sub {
        Some(m_sub) => Some(congruence_real(&constraints.red_u, &m_sub)?),
        None => None,
    };

    let (f_full, rhs_red) = if is_eigen {
        (Vec::new(), Vec::new())
    } else {
        let thermal = resolve_hp_thermal_with_inactive(mixed, &dof_map, spec, &inactive_mech)?;
        let mut f_u_full = vec![0.0; 3 * n1];
        add_load_bcs_hp_with_inactive(mixed, &dof_map, order, spec, &inactive_mech, &mut f_u_full)?;
        let mut f_mech_elec = vec![0.0; n_tot];
        f_mech_elec[..n_mech].copy_from_slice(&constraints.restrict_u_vec(&f_u_full));
        add_surface_charge_hp(
            mixed,
            &dof_map,
            order,
            spec,
            &constraints.conductor_domains,
            &mut f_mech_elec[n_mech..],
        )?;
        for el in &constraints.electrodes {
            if let (true, Some(q), Some(root)) = (el.is_floating, el.prescribed_charge, el.root_dof) {
                if q != 0.0 {
                    f_mech_elec[n_mech + root] -= q;
                }
            }
        }
        let mut f_th = vec![0.0; n_tot];
        if let Some(ref th) = thermal {
            let mut f_th_u_full = vec![0.0; 3 * n1];
            add_thermal_load_hp(mixed, &dof_map, order, &c_voigt, th, &inactive_mech, &mut f_th_u_full);
            f_th[..n_mech].copy_from_slice(&constraints.restrict_u_vec(&f_th_u_full));
        }
        let f_full: Vec<f64> = f_mech_elec.iter().zip(&f_th).map(|(&a, &b)| a + b).collect();
        let rhs_red = constraints.red_all.lift_rhs(&k_full, &f_full, &constraints.g_all);
        (f_full, rhs_red)
    };

    Ok(PiezoHpAssembly { constraints, k_red, m_uu_red, f_full, rhs_red, n_u_red, n_tot_red })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::{Bc, BcKind, ConductorRole, PiezoMode, Problem, Study};
    use crate::run_prepared;
    use femcore::material::{coupled::EPSILON_0, Anisotropy, Stiffness, Tensor};
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::progress::Progress;
    use nyx_physics::{Mesh, PreparedMesh};
    use std::f64::consts::PI;

    fn hex_box_mesh(
        nx: usize,
        ny: usize,
        nz: usize,
        lx: f64,
        ly: f64,
        lz: f64,
        dom_fn: impl Fn(usize, usize, usize) -> i32,
    ) -> Mesh {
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
                        dom_fn(i, j, k),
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

    fn aln_aniso() -> Anisotropy {
        Anisotropy {
            stiffness: Some(Stiffness::Hexagonal { c11: 410e9, c12: 149e9, c13: 99e9, c33: 389e9, c44: 125e9 }),
            permittivity: Some(Tensor::Diagonal { x: 9.0, y: 9.0, z: 10.7 }),
            piezo_e: Some([
                [0.0, 0.0, 0.0, 0.0, -0.48, 0.0],
                [0.0, 0.0, 0.0, -0.48, 0.0, 0.0],
                [-0.58, -0.58, 1.55, 0.0, 0.0, 0.0],
            ]),
            ..Default::default()
        }
    }

    #[test]
    fn converse_static_bar_matches_exact_strain_and_charge_at_p3() {
        let (lx, ly, lz) = (1.0e-6, 1.0e-6, 2.0e-6);
        let area = lx * ly;
        let v_app = 5.0;
        let c33 = 389e9;
        let e33 = 1.55;
        let eps33_s = 10.7 * EPSILON_0;

        let mesh = hex_box_mesh(1, 1, 2, lx, ly, lz, |_, _, _| 1);
        let prep = PreparedMesh::from_mesh(mesh);

        let mut p = Problem::new(Study::Static, 3);
        p.piezoelectric = PiezoMode::On;
        p.materials.aniso.insert(1, aln_aniso());
        p.materials.set(1, "rho", 3260.0);
        // Roller sides (S1 = S2 = 0), fixed z=0, free z=L -> exact 1D stress-free state T3 = 0.
        p.bcs = vec![
            Bc { labels: vec![1, 2], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3, 4], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Ground },
            Bc { labels: vec![6], kind: BcKind::Potential(v_app) },
        ];
        let r = run_prepared(&prep, &p, &Progress::new()).unwrap();
        assert_eq!(r.order, 3);
        assert_eq!(r.study, "static");

        // Exact: E_z = -V/L, T_3 = c33*S_3 - e33*E_z = 0 => S_3 = -(e33/c33)*V/L, u_max = |S_3|*L = e33*V/c33.
        let uz_ex = e33 * v_app / c33;
        let e_ex = v_app / lz;
        let eps33_free = eps33_s + e33 * e33 / c33;
        let q_ex = area * eps33_free * v_app / lz;
        let c_ex = area * eps33_free / lz;

        let umax = r.scalar("max |u| (m)").unwrap();
        let emax = r.scalar("max |E| (V/m)").unwrap();
        let phi_min = r.scalar("min phi (V)").unwrap();
        let phi_max = r.scalar("max phi (V)").unwrap();
        let cap = r.scalar("capacitance (F)").unwrap();
        let q2 = r.scalar("charge 2 (C)").unwrap();
        let q1 = r.scalar("charge 1 (C)").unwrap();

        assert!((umax - uz_ex).abs() / uz_ex < 1e-11, "umax={umax:e} ex={uz_ex:e}");
        assert!((emax - e_ex).abs() / e_ex < 1e-11, "emax={emax:e} ex={e_ex:e}");
        assert!(phi_min.abs() < 1e-12);
        assert!((phi_max - v_app).abs() / v_app < 1e-12);
        assert!((q2 - q_ex).abs() / q_ex < 1e-11, "q2={q2:e} ex={q_ex:e}");
        assert!((q1 + q2).abs() / q_ex < 1e-11, "charge conservation q1={q1:e} q2={q2:e}");
        assert!((cap - c_ex).abs() / c_ex < 1e-11, "cap={cap:e} ex={c_ex:e}");

        // Verify HpModalData has n_comp = 4, ["ux", "uy", "uz", "phi"] and full length.
        let mixed = prep.check_and_mixed().unwrap();
        let hp = HpModalData::of(&r).unwrap();
        assert_eq!(hp.n_comp, 4);
        let dm = hp.reconstruct_dof_map(&mixed);
        assert_eq!(hp.solutions[0].re.len(), 4 * dm.n_dofs);
        assert_eq!(hp.solutions[0].names, vec!["ux", "uy", "uz", "phi"]);

        // Clamped bar (fix z=L too) gives D_3 = eps^S * E_3 and C = A * eps^S / L.
        let mut p_cl = p.clone();
        p_cl.bcs.push(Bc { labels: vec![6], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } });
        let r_cl = run_prepared(&prep, &p_cl, &Progress::new()).unwrap();
        let c_clamped_ex = area * eps33_s / lz;
        let cap_cl = r_cl.scalar("capacitance (F)").unwrap();
        assert!((cap_cl - c_clamped_ex).abs() / c_clamped_ex < 1e-11, "clamped cap={cap_cl:e} ex={c_clamped_ex:e}");
    }

    #[test]
    fn piston_bar_open_and_short_circuit_frequencies_match_exact_at_p3_p4() {
        // Slender pillar (lx, ly << lz) isolates the pure 1D thickness-extensional piston mode
        // near `f_p = 5.64 GHz` without nearby 3D lateral cube modes.
        let (lx, ly, lz) = (0.2e-6, 0.2e-6, 1.0e-6);
        let c33 = 389e9;
        let e33 = 1.55;
        let eps33_s = 10.7 * EPSILON_0;
        let rho = 3260.0;
        let c33_d = c33 + e33 * e33 / eps33_s;
        let kt2_ex = e33 * e33 / (c33_d * eps33_s);
        let fp_ex = (c33_d / rho).sqrt() / (2.0 * lz);
        // Exact short-circuit resonance solves tan(phi) = phi / kt^2 where phi = pi/2 * fs / fp.
        let mut fs_ex = fp_ex * 0.96;
        for _ in 0..40 {
            let phi = 0.5 * PI * (fs_ex / fp_ex);
            let t = phi.tan();
            let f = phi / t - kt2_ex;
            let df = (t - phi / phi.cos().powi(2)) / (t * t);
            fs_ex -= (f / df) * (2.0 * fp_ex / PI);
        }

        let mesh = hex_box_mesh(1, 1, 2, lx, ly, lz, |_, _, _| 1);
        let prep = PreparedMesh::from_mesh(mesh);

        // First verify p=2 vs p=3 parity on the same geometry to confirm exact formulation match.
        let base_bcs = vec![
            Bc { labels: vec![1, 2], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3, 4], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Ground },
        ];
        let mut p2_oc = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 5.6e9 }, 2);
        p2_oc.materials.aniso.insert(1, aln_aniso());
        p2_oc.materials.set(1, "rho", rho);
        p2_oc.bcs = base_bcs.clone();
        p2_oc.bcs.push(Bc { labels: vec![6], kind: BcKind::FloatingPotential { charge: 0.0 } });
        let fp2 = run_prepared(&prep, &p2_oc, &Progress::new()).unwrap().solutions[0].value.unwrap();
        assert!((fp2 - fp_ex).abs() / fp_ex < 1e-2, "p2 sanity fp2={fp2:e} ex={fp_ex:e}");

        for order in [3usize, 4] {
            let mut p_oc = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: fp_ex * 0.99 }, order);
            p_oc.materials.aniso.insert(1, aln_aniso());
            p_oc.materials.set(1, "rho", rho);
            p_oc.bcs = base_bcs.clone();
            p_oc.bcs.push(Bc { labels: vec![6], kind: BcKind::FloatingPotential { charge: 0.0 } });
            let r_oc = run_prepared(&prep, &p_oc, &Progress::new()).unwrap();
            let fp = r_oc.solutions[0].value.unwrap();

            let mut p_sc = p_oc;
            p_sc.study = Study::Eigenfrequency { n_modes: 1, f_search: fs_ex * 0.99 };
            p_sc.bcs.pop();
            p_sc.bcs.push(Bc { labels: vec![6], kind: BcKind::Ground });
            let r_sc = run_prepared(&prep, &p_sc, &Progress::new()).unwrap();
            let fs = r_sc.solutions[0].value.unwrap();

            let phi = 0.5 * PI * (fs / fp);
            let kt2 = phi / phi.tan();
            let err_fp = (fp - fp_ex).abs() / fp_ex;
            let err_fs = (fs - fs_ex).abs() / fs_ex;
            let err_kt2 = (kt2 - kt2_ex).abs() / kt2_ex;
            eprintln!("p={order}: fp={fp:.8e} (err={err_fp:.3e}), fs={fs:.8e} (err={err_fs:.3e}), kt2={kt2:.8} (err={err_kt2:.3e})");

            assert!(err_fp < 1e-4, "p={order} fp={fp:e} ex={fp_ex:e} (fp2={fp2:e})");
            assert!(err_fs < 1e-4, "p={order} fs={fs:e} ex={fs_ex:e}");
            assert!(err_kt2 < 1e-3, "p={order} kt2={kt2:e} ex={kt2_ex:e}");
        }
    }

    #[test]
    fn non_solid_dielectric_domain_floating_and_conductor_work_at_p3() {
        // Domain 1: AlN solid z in [0, 1 um]; Domain 2: vacuum dielectric gap z in [1 um, 2 um].
        // Series capacitor: C_total = 1 / (1/C_aln + 1/C_vac) when clamped.
        let (lx, ly, h1, h2) = (1.0e-6, 1.0e-6, 1.0e-6, 1.0e-6);
        let area = lx * ly;
        let mesh = hex_box_mesh(1, 1, 2, lx, ly, h1 + h2, |_, _, iz| if iz == 0 { 1 } else { 2 });
        let prep = PreparedMesh::from_mesh(mesh);

        let mut p = Problem::new(Study::Static, 3);
        p.piezoelectric = PiezoMode::On;
        p.materials.aniso.insert(1, aln_aniso());
        p.materials.set(2, "eps_r", 1.0);
        p.bcs = vec![
            Bc { labels: vec![1, 2], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3, 4], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Ground },
            Bc { labels: vec![6], kind: BcKind::Potential(10.0) },
        ];
        // Test free top of AlN (series gap capacitor with piezoelectric coupling) + clamped verification.
        let r = run_prepared(&prep, &p, &Progress::new()).unwrap();
        let cap = r.scalar("capacitance (F)").unwrap();
        let c_aln_clamped = area * 10.7 * EPSILON_0 / h1;
        let c_aln_free = area * (10.7 * EPSILON_0 + 1.55 * 1.55 / 389e9) / h1;
        let c_vac = area * EPSILON_0 / h2;
        let c_series_clamped = 1.0 / (1.0 / c_aln_clamped + 1.0 / c_vac);
        let c_series_free = 1.0 / (1.0 / c_aln_free + 1.0 / c_vac);
        assert!(
            (cap - c_series_free).abs() / c_series_free < 1e-10,
            "series cap={cap:e}, expected free={c_series_free:e} (clamped={c_series_clamped:e})"
        );

        // Verify Conductor (Ground/Floating) with non-zero prescribed charge on a 3-layer stack.
        // Assign domain 1 elastic properties or clamp domain 2 directly via its interface label.
        // Here `u_domains = [2]` skips mech on conductors 1 and 3, so clamp bottom of domain 2 via facet label 7.
        let mut cm3 = CellMesh::<3>::new();
        let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * 2 + j) * 2 + i) as u32 };
        for k in 0..=3 {
            for j in 0..=1 {
                for i in 0..=1 {
                    cm3.points.push([lx * i as f64, ly * j as f64, 1.0e-6 * k as f64]);
                }
            }
        }
        for k in 0..3 {
            let dom = (k + 1) as i32;
            cm3.push_cell(
                CellType::Hex,
                &[
                    idx(0, 0, k),
                    idx(1, 0, k),
                    idx(1, 1, k),
                    idx(0, 1, k),
                    idx(0, 0, k + 1),
                    idx(1, 0, k + 1),
                    idx(1, 1, k + 1),
                    idx(0, 1, k + 1),
                ],
                dom,
            );
        }
        for k in 0..3 {
            cm3.push_facet(&[idx(0, 0, k), idx(0, 0, k + 1), idx(0, 1, k + 1), idx(0, 1, k)], 1);
            cm3.push_facet(&[idx(1, 0, k), idx(1, 1, k), idx(1, 1, k + 1), idx(1, 0, k + 1)], 2);
            cm3.push_facet(&[idx(0, 0, k), idx(1, 0, k), idx(1, 0, k + 1), idx(0, 0, k + 1)], 3);
            cm3.push_facet(&[idx(0, 1, k), idx(0, 1, k + 1), idx(1, 1, k + 1), idx(1, 1, k)], 4);
        }
        cm3.push_facet(&[idx(0, 0, 0), idx(0, 1, 0), idx(1, 1, 0), idx(1, 0, 0)], 5);
        cm3.push_facet(&[idx(0, 0, 3), idx(1, 0, 3), idx(1, 1, 3), idx(0, 1, 3)], 6);
        cm3.push_facet(&[idx(0, 0, 1), idx(1, 0, 1), idx(1, 1, 1), idx(0, 1, 1)], 7);
        let prep3 = PreparedMesh::from_mesh(Mesh::D3(cm3));
        let mut p_c = Problem::new(Study::Static, 3);
        p_c.piezoelectric = PiezoMode::On;
        p_c.materials.aniso.insert(2, aln_aniso());
        p_c.u_domains = vec![2];
        p_c.bcs = vec![
            Bc { labels: vec![1, 2], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3, 4], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![7], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } },
            Bc {
                labels: vec![1],
                kind: BcKind::Conductor {
                    role: ConductorRole::Ground,
                    value: 0.0,
                    charge: 0.0,
                    name: String::new(),
                    z0_ohm: 50.0,
                },
            },
            Bc {
                labels: vec![3],
                kind: BcKind::Conductor {
                    role: ConductorRole::Floating,
                    value: 0.0,
                    charge: 5.0e-17,
                    name: String::new(),
                    z0_ohm: 50.0,
                },
            },
        ];
        let r_c = run_prepared(&prep3, &p_c, &Progress::new()).unwrap();
        let v_float = r_c.scalar("V 2 (V)").unwrap();
        let c_aln_free_1 = area * (10.7 * EPSILON_0 + 1.55 * 1.55 / 389e9) / 1.0e-6;
        let v_ex = 5.0e-17 / c_aln_free_1;
        assert!((v_float - v_ex).abs() / v_ex < 1e-10, "conductor floating V={v_float:e} ex={v_ex:e}");
    }
}
