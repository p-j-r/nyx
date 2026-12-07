// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Post-meshing zero-thickness sheet corner/rim quarter-point and grading enrichment.

use crate::meshing::geomdrive::MeshedGeom;
use crate::meshing::physics_size::PhysicsSizing;
use crate::meshing::{MeshPlan, Sizing};

pub(super) fn zero_thickness_sheet_labels(g: &MeshedGeom) -> Vec<i32> {
    let mut out = Vec::new();
    for sname in g.eval.complex().sheet_names() {
        if g.eval.complex().sheet_thickness(&sname).unwrap_or(0.0) <= 0.0 {
            for lab in g.labels.boundary(&sname) {
                if g.labels.sheet_thickness_m.get(&lab).copied().unwrap_or(0.0) <= 0.0 {
                    out.push(lab);
                }
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

pub(super) fn apply_quarter_point_on_meshed_geom(
    g: &mut MeshedGeom,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) {
    if plan.opts.singular_edges.as_deref() == Some("quarter_point")
        && waves.is_some_and(|(sz, _)| sz.order < 2)
    {
        g.warnings.push(
            "singular_edges='quarter_point' skipped because order < 2 (P1 elements have no edge midpoint nodes); use order >= 2 for quarter-point edge singularity enrichment".into(),
        );
        return;
    }
    let want_qp = plan.opts.singular_edges.as_deref() == Some("quarter_point");
    if !want_qp {
        return;
    }
    // Cross-Feature Compatibility Rule 2: automatically skip thick sheets (`thickness > 0`), where
    // 270 deg physical corners induce `r^(2/3)` rather than `r^(1/2)` singularities.
    let zero_thick_labels = zero_thickness_sheet_labels(g);
    if zero_thick_labels.is_empty() {
        return;
    }
    let rim_verts = crate::meshing::singularity::sheet_rim_vertices(&g.mesh, &zero_thick_labels);
    let mut curved_rim_edges = std::collections::BTreeSet::new();
    for ([a, b], _) in g.mesh.edge_node_list() {
        if rim_verts.get(a as usize).copied().unwrap_or(false)
            && rim_verts.get(b as usize).copied().unwrap_or(false)
        {
            curved_rim_edges.insert([a.min(b), a.max(b)]);
        }
    }
    let xi = plan
        .opts
        .quarter_point_xi
        .unwrap_or(crate::meshing::singularity::DEFAULT_QUARTER_POINT_XI);
    let periodic_twins = crate::meshing::curve3::periodic_pairs_from_eval(&g.eval, &g.labels);
    crate::meshing::singularity::apply_quarter_point_nodes_periodic(
        &mut g.mesh,
        &rim_verts,
        xi,
        &curved_rim_edges,
        &periodic_twins,
    );
    if let Some(crate::mesh::Mesh::D3(ref mut cm)) = g.cells {
        if cm.n_points() == g.mesh.n_points()
            && cm
                .types
                .iter()
                .all(|&t| t == crate::mesh::cells::CellType::Tet)
        {
            cm.set_edge_nodes(g.mesh.edge_node_list());
            let mut qp: Vec<[u32; 2]> = g
                .mesh
                .qp_edge_list()
                .into_iter()
                .map(|[a, b]| [a.min(b), a.max(b)])
                .collect();
            qp.sort_unstable();
            qp.dedup();
            cm.qp_edges = qp;
        }
    }
}

/// Applies post-adaptation `AF-5` (`curved`) and `AF-2` (`singular_edges = "quarter_point"`) `EdgeNodes`
/// enrichment to an unstructured 3D [`MeshedGeom`] (e.g. after `full_3d` `adapt3`).
pub fn apply_sheet_post_enrichment(
    g: &mut MeshedGeom,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) {
    if plan.opts.curved {
        let nr = g.eval.regions().len();
        let mut skip = vec![false; nr];
        if plan.pml.is_structured(!g.eval.pml_regions().is_empty()) {
            for p in g.eval.pml_regions() {
                skip[p.region as usize] = true;
            }
        }
        if let Ok(dom) = crate::meshing::geomdrive3::GeomDomain3::new_with(
            &g.eval,
            &g.labels,
            plan.opts.h,
            &crate::meshing::geomdrive3::Sizes3 {
                region_h: vec![],
                skip,
            },
        ) {
            crate::meshing::curve3::curve_solver_mesh(&mut g.mesh, &dom);
            if let Some(crate::mesh::Mesh::D3(ref mut cm)) = g.cells {
                if cm.n_points() == g.mesh.n_points()
                    && cm
                        .types
                        .iter()
                        .all(|&t| t == crate::mesh::cells::CellType::Tet)
                {
                    cm.set_edge_nodes(g.mesh.edge_node_list());
                }
            }
        }
    }
    apply_quarter_point_on_meshed_geom(g, plan, waves);
}
