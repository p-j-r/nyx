// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Sheet-stack proximity gap sizing and constrained 2D overlay triangulation.

use super::bvh::{
    chord_size, closest_point_on_seg, facing_overlap_centerline, seg_seg_closest, Bvh2, BvhItem2,
    GapZone,
};
use crate::mesh::SimplexMesh;
use crate::meshing::geomdrive::{synchronize_periodic_chains_2d, PeriodicFrame2d};
use crate::meshing::mesher::{
    mesh_chains_with_seeds, Chain, Fill, MeshParams, PeriodicEdge2, SheetChainExtras,
};
use crate::meshing::physics_size::PhysicsSizing;
use crate::meshing::{wave_sizes_by_region, MeshPlan, Mesher, Sizing};
use geom::complex::{EdgeGeom, FaceGeom};
use geom::curve::Curve;
use geom::eval::Evaluated;
use geom::math::{dist2, Aabb, V2};
use geom::model::RegionKind;
use geom::query::DiscretizeOpts;
use geom::select::EntityKind;
use std::collections::{HashMap, HashSet};

pub(super) struct Sheet3dSizing {
    pub(super) h_global: f64,
    pub(super) max_dev: f64,
    pub(super) eff_max_cells: Option<usize>,
    pub(super) meshable: Vec<bool>,
    pub(super) region_h: Vec<f64>,
    pub(super) region_min_layers: Vec<f64>,
    pub(super) face_h: Vec<f64>,
    pub(super) edge3_h: Vec<f64>,
    pub(super) cell_h: Vec<f64>,
    pub(super) ov_edge_h: Vec<f64>,
    pub(super) ov_edge_explicit_fine: Vec<bool>,
    pub(super) edge_sheet_owner: Vec<u32>,
    pub(super) dielectric_gap_cells: HashSet<i32>,
    pub(super) gap_zones: Vec<GapZone>,
    pub(super) gap_seeds: Vec<(V2, f64)>,
    pub(super) sheet_local_gap_by_z: Vec<(f64, f64)>,
    pub(super) min_coplanar_gap: Option<f64>,
    pub(super) sharp_corners_by_z: Vec<(f64, Vec<crate::meshing::singularity::SheetCorner>)>,
    pub(super) all_sharp_corners: Vec<crate::meshing::singularity::SheetCorner>,
    pub(super) sizing_warnings: Vec<String>,
}

pub(super) fn validate_sheet_plan_opts(plan: &MeshPlan) -> Result<(), String> {
    if !(plan.opts.h > 0.0 && plan.opts.h.is_finite()) {
        return Err("the element size must be positive".into());
    }
    if let Some(gc) = plan.opts.gap_cells {
        if !(gc > 0.0 && gc.is_finite()) {
            return Err("gap_cells must be positive".into());
        }
    }
    if let Some(dz_min) = plan.opts.dz_min {
        if !(dz_min > 0.0 && dz_min.is_finite()) {
            return Err("dz_min must be finite and positive".into());
        }
    }
    if let Some(z_ratio) = plan.opts.z_growth_ratio {
        if !(z_ratio > 1.0 && z_ratio.is_finite()) {
            return Err("z_growth_ratio must be finite and strictly greater than 1.0".into());
        }
    }
    if let Some(max_slabs) = plan.opts.max_z_slabs {
        if max_slabs < 1 {
            return Err("max_z_slabs must be at least 1".into());
        }
    }
    if let Some(mc) = plan.opts.max_cells {
        if mc < 1 {
            return Err("max_cells must be at least 1".into());
        }
    }
    if let Some(se) = plan.opts.singular_edges.as_deref() {
        if se != "none" && se != "quarter_point" {
            return Err(format!(
                "singular_edges must be \"none\" or \"quarter_point\", got '{se}'"
            ));
        }
    }
    if let Some(xi) = plan.opts.quarter_point_xi {
        if !(xi.is_finite() && (0.25..=0.5).contains(&xi)) {
            return Err(format!(
                "quarter_point_xi must be in [0.25, 0.50], got {xi}"
            ));
        }
    }
    Ok(())
}

pub(super) fn compute_sheet3d_sizing(
    ev: &Evaluated,
    labels: &geom::labels::LabelMap,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) -> Result<Sheet3dSizing, String> {
    if ev.list.dim != 3 {
        return Err("mesh_sheet_stack_3d requires a 3D model".into());
    }
    validate_sheet_plan_opts(plan)?;
    let (scale_factor, adapt_max_cells) = match plan.mesher {
        Mesher::Simple => (1.0, None),
        Mesher::Adaptive(a) => {
            if !(a.scale > 0.0 && a.scale.is_finite()) {
                return Err("the adaptation scale must be positive".into());
            }
            if let Some(mc) = a.max_cells {
                if mc < 1 {
                    return Err("max_cells must be at least 1".into());
                }
            }
            (a.scale, a.max_cells)
        }
    };
    let eff_max_cells = match (plan.opts.max_cells, adapt_max_cells) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (Some(a), None) => Some(a),
        (None, Some(b)) => Some(b),
        (None, None) => None,
    };
    let mut h_global = plan.opts.h * scale_factor;
    let mut period_warnings: Vec<String> = Vec::new();
    for pp in ev.periodic_pairs() {
        let p_len = (pp.translation[0] * pp.translation[0]
            + pp.translation[1] * pp.translation[1]
            + pp.translation[2] * pp.translation[2])
            .sqrt();
        if p_len > 0.0 && h_global > 0.5 * p_len * (1.0 + 1e-12) {
            let capped = 0.49 * p_len;
            let fname = ev
                .list
                .features
                .iter()
                .find(|f| f.id == pp.feature)
                .map_or("<periodic>", |f| f.name.as_str());
            period_warnings.push(format!(
                "periodic pair '{fname}' has period {p_len:.3e} m < 2 * h ({h_global:.3e} m); capping effective h to {capped:.3e} m (h <= period / 2)"
            ));
            h_global = capped;
        }
    }
    let max_dev = plan.opts.max_dev.unwrap_or(h_global / 50.0);
    let cx = ev.complex();
    let st = cx
        .stack
        .as_ref()
        .ok_or("3D sheet mesher requires a prismatic layer stack")?;
    let ov = &st.overlay;
    let tol = cx.tol;

    let nr = ev.regions().len();
    let structured_pml = plan.pml.is_structured(!ev.pml_regions().is_empty());
    let mut region_h = vec![h_global; nr];
    if !structured_pml {
        for p in ev.pml_regions() {
            region_h[p.region as usize] =
                region_h[p.region as usize].min((p.thickness / p.layers) * scale_factor);
        }
    }
    if let Some((sizing, sz)) = waves {
        let mut eff_sz = *sz;
        if structured_pml {
            eff_sz.pml_relax = 1.0;
        }
        for (r, w) in wave_sizes_by_region(ev, labels, sizing, &eff_sz)?
            .into_iter()
            .enumerate()
            .take(nr)
        {
            if w.is_finite() && w > 0.0 {
                region_h[r] = region_h[r].min(w * scale_factor);
            }
        }
    }

    let nf = cx.faces.len();
    let mut face_h = vec![f64::INFINITY; nf];
    let ne3 = cx.edges3.len();
    let mut edge3_h = vec![f64::INFINITY; ne3];
    let mut region_min_layers = vec![0.0_f64; nr];

    for rule in ev.size_rules() {
        match rule.entities.kind {
            EntityKind::Regions => {
                if let Some(rh) = rule.h {
                    for &r in &rule.entities.ids {
                        region_h[r as usize] = region_h[r as usize].min(rh * scale_factor);
                    }
                }
                if let Some(ml) = rule.min_layers.filter(|&m| m > 0.0 && m.is_finite()) {
                    for &r in &rule.entities.ids {
                        if (r as usize) < nr {
                            region_min_layers[r as usize] = region_min_layers[r as usize].max(ml);
                        }
                    }
                }
            }
            EntityKind::Faces => {
                for &fi in &rule.entities.ids {
                    let fi = fi as usize;
                    if let Some(rh) = rule.h {
                        face_h[fi] = face_h[fi].min(rh * scale_factor);
                    }
                    if let (Some(md), Some(r)) = (rule.max_dev, cx.facet_radius(fi as u32)) {
                        face_h[fi] = face_h[fi].min(chord_size(r, md) * scale_factor);
                    }
                }
            }
            EntityKind::Edges => {
                if let Some(rh) = rule.h {
                    for &ei in &rule.entities.ids {
                        let ei = ei as usize;
                        if ei < ne3 {
                            edge3_h[ei] = edge3_h[ei].min(rh * scale_factor);
                        }
                    }
                }
            }
            _ => {}
        }
    }

    let mut skip_region = vec![false; nr];
    if structured_pml {
        for p in ev.pml_regions() {
            skip_region[p.region as usize] = true;
        }
    }
    let meshable: Vec<bool> = (0..nr)
        .map(|r| {
            !skip_region[r]
                && !matches!(labels.domains[r].kind, RegionKind::Hole | RegionKind::Void)
        })
        .collect();

    // Map 3D region/face/edge3 sizes onto the 2D overlay cells and edges
    let ncell = ov.regions.len();
    let nedge = ov.edges.len();
    let mut cell_h = vec![h_global; ncell];
    for (c, ch) in cell_h.iter_mut().enumerate() {
        for l in &st.layers {
            if let Some(r) = l.region_of[c] {
                if meshable[r as usize] {
                    *ch = ch.min(region_h[r as usize]);
                }
            }
        }
    }
    for (fi, f) in cx.faces.iter().enumerate() {
        if let FaceGeom::Cap { cell, .. } = f.geom {
            cell_h[cell as usize] = cell_h[cell as usize].min(face_h[fi]);
        }
    }

    let mut ov_edge_h = vec![h_global; nedge];
    let mut ov_edge_explicit_fine = vec![false; nedge];
    for (e, ed) in ov.edges.iter().enumerate() {
        ov_edge_h[e] = [ed.left, ed.right]
            .into_iter()
            .flatten()
            .map(|c| cell_h[c as usize])
            .fold(h_global, f64::min);
    }
    for (fi, f) in cx.faces.iter().enumerate() {
        if let FaceGeom::Lateral { edge, .. } = f.geom {
            let e = edge as usize;
            if e < nedge {
                if face_h[fi] < h_global * 0.999 {
                    ov_edge_explicit_fine[e] = true;
                }
                ov_edge_h[e] = ov_edge_h[e].min(face_h[fi]);
            }
        }
    }
    for (ei, e3) in cx.edges3.iter().enumerate() {
        if let EdgeGeom::Horizontal { edge, .. } = e3.geom {
            let e = edge as usize;
            if e < nedge {
                if edge3_h[ei] < h_global * 0.999 {
                    ov_edge_explicit_fine[e] = true;
                }
                ov_edge_h[e] = ov_edge_h[e].min(edge3_h[ei]);
            }
        }
    }

    let grade = 0.35;
    let has_explicit_fine = ov_edge_h.iter().any(|&h| h < h_global * 0.999)
        || cell_h.iter().any(|&h| h < h_global * 0.999);
    let want_qp = plan.opts.singular_edges.as_deref() == Some("quarter_point");
    let eff_gap_cells = plan
        .opts
        .gap_cells
        .map(|gc| if want_qp { gc.max(2.0) } else { gc });

    // Coplanar gap proximity pass across all 2D sheet planes (FR-27, FR-28):
    // 1. When `gap_cells = Some(gc)`, clamps `ov_edge_h[e] <= d_gap / gc` symmetrically on both facing rims.
    // 2. Automatically detects facing coplanar sheet rims with distinct sheet/terminal ownership within
    //    `d < 0.25 * h_global` (implicit `eff_gap_cells >= 2.0`), pre-discretizing straight gap walls before
    //    `cdt.refine()`, and inserts deterministic gap-centerline seeds along facing narrow gaps (`d <= 0.35 * h_global`).
    let mut sheet_zs: Vec<f64> = Vec::new();
    let mut all_sheet_names: Vec<&str> = Vec::new();
    for f in &cx.faces {
        if f.is_sheet() {
            all_sheet_names.push(f.name.as_str());
            if let FaceGeom::Cap { z, .. } = f.geom {
                if !sheet_zs.iter().any(|&zs| (zs - z).abs() <= tol) {
                    sheet_zs.push(z);
                }
            }
        }
    }
    all_sheet_names.sort_unstable();
    all_sheet_names.dedup();
    let sheet_id_of: HashMap<&str, u32> = all_sheet_names
        .iter()
        .enumerate()
        .map(|(i, &s)| (s, (i + 1) as u32))
        .collect();

    let mut edge_sheet_owner = vec![0u32; nedge];
    let mut dielectric_gap_cells: HashSet<i32> = HashSet::new();
    let mut gap_zones: Vec<GapZone> = Vec::new();
    let mut gap_seeds: Vec<(V2, f64)> = Vec::new();
    let mut sheet_local_gap_by_z: Vec<(f64, f64)> = Vec::new();
    let mut min_coplanar_gap: Option<f64> = None;
    let mut sizing_warnings: Vec<String> = period_warnings;

    if !sheet_zs.is_empty() {
        struct RimEdge<'a> {
            e: usize,
            v0: u32,
            v1: u32,
            sheet: &'a str,
            len: f64,
            bbox: Aabb,
            segs: Vec<(V2, V2, V2)>,
        }
        let n_active_layers = st
            .layers
            .iter()
            .filter(|l| l.region_of.iter().flatten().any(|&r| meshable[r as usize]))
            .count()
            .max(1);
        let search_r = if eff_gap_cells.is_some() || has_explicit_fine {
            h_global
        } else {
            0.35 * h_global
        };
        let warn_ungraded_gaps =
            cx.has_sheets() && plan.opts.gap_cells.is_none() && plan.opts.singular_edges.is_none();
        let bvh_query_r = if warn_ungraded_gaps {
            search_r.max(0.5 * h_global)
        } else {
            search_r
        };
        let mut min_ungraded_gap: Option<f64> = None;
        let mut min_ungraded_strip: Option<(f64, &str, f64)> = None;
        let mut min_thin_sheet_layer: Option<(f64, f64)> = None;
        let mut min_ungraded_small_rim: Option<(f64, &str, f64)> = None;
        // Respect explicit `eff_gap_cells` when provided; default to `2.0` for automatic narrow-gap detection (FR-28).
        let auto_gc = eff_gap_cells.unwrap_or(2.0);

        for &z_s in &sheet_zs {
            if !has_explicit_fine && plan.opts.dz_min.is_none() {
                for l in &st.layers {
                    if (l.z0 - z_s).abs() <= tol || (l.z1 - z_s).abs() <= tol {
                        let dz_l = (l.z1 - l.z0).abs();
                        let layer_active =
                            l.region_of.iter().flatten().any(|&r| meshable[r as usize]);
                        if layer_active
                            && dz_l > tol
                            && dz_l < 0.25 * h_global * (1.0 - 1e-9)
                            && min_thin_sheet_layer.is_none_or(|(prev, _)| dz_l < prev)
                        {
                            min_thin_sheet_layer = Some((dz_l, z_s));
                        }
                    }
                }
            }
            let mut local_gap_max = 0.0_f64;
            let mut cell_sheet: Vec<Option<&str>> = vec![None; ncell];
            for f in &cx.faces {
                if f.is_sheet() {
                    if let FaceGeom::Cap { cell, z } = f.geom {
                        if (z - z_s).abs() <= tol {
                            cell_sheet[cell as usize] = Some(f.name.as_str());
                        }
                    }
                }
            }
            let mut rims: Vec<RimEdge<'_>> = Vec::new();
            for (e, ed) in ov.edges.iter().enumerate() {
                if ed.left.is_none() || ed.right.is_none() {
                    continue;
                }
                let ls = ed.left.and_then(|c| cell_sheet[c as usize]);
                let rs = ed.right.and_then(|c| cell_sheet[c as usize]);
                if ls.is_some() == rs.is_some() {
                    continue;
                }
                let sheet_name = ls.or(rs).unwrap();
                let gap_cell = if ls.is_some() {
                    ed.right.unwrap()
                } else {
                    ed.left.unwrap()
                };
                dielectric_gap_cells.insert(gap_cell as i32 + 1);
                let sid = sheet_id_of[sheet_name];
                if edge_sheet_owner[e] == 0 || sid < edge_sheet_owner[e] {
                    edge_sheet_owner[e] = sid;
                }
                let n_sign = if ls.is_some() { 1.0 } else { -1.0 };
                let curve = &ov.curves[ed.curve as usize];
                let nsub = if matches!(curve, Curve::Line { .. }) {
                    1
                } else {
                    8
                };
                let mut segs = Vec::with_capacity(nsub);
                let mut total_len = 0.0_f64;
                for k in 0..nsub {
                    let ta = ed.t0 + (ed.t1 - ed.t0) * (k as f64 / nsub as f64);
                    let tb = ed.t0 + (ed.t1 - ed.t0) * ((k + 1) as f64 / nsub as f64);
                    let tm = 0.5 * (ta + tb);
                    let pa = if k == 0 {
                        let p = ov.vertices[ed.v0 as usize].p;
                        [p[0], p[1]]
                    } else {
                        curve.eval(ta)
                    };
                    let pb = if k + 1 == nsub {
                        let p = ov.vertices[ed.v1 as usize].p;
                        [p[0], p[1]]
                    } else {
                        curve.eval(tb)
                    };
                    total_len += dist2(pa, pb);
                    let n = ov.edge_normal(e as u32, tm);
                    segs.push((pa, pb, [n_sign * n[0], n_sign * n[1]]));
                }
                rims.push(RimEdge {
                    e,
                    v0: ed.v0,
                    v1: ed.v1,
                    sheet: sheet_name,
                    len: total_len,
                    bbox: ed.bbox,
                    segs,
                });
            }

            let rim_bvh = Bvh2::build(
                rims.iter()
                    .enumerate()
                    .map(|(i, r)| BvhItem2 {
                        id: i,
                        bbox: r.bbox,
                        min_h: 0.0,
                    })
                    .collect(),
            );
            let mut gap_clamps: Vec<(usize, f64)> = Vec::new();
            let mut strip_cands: Vec<(f64, &str, usize, usize, V2)> = Vec::new();
            // Auto narrow-gap clamps: (edge_idx, h_want, overlap_len, centerline_m0, centerline_m1)
            let mut auto_clamps: Vec<(usize, f64, f64, V2, V2)> = Vec::new();
            let mut raw_centerlines: Vec<(V2, V2, f64, usize, usize)> = Vec::new();
            for (i, ra) in rims.iter().enumerate() {
                rim_bvh.for_each_within_box(&ra.bbox, bvh_query_r, |j| {
                    if j <= i {
                        return;
                    }
                    let rb = &rims[j];
                    if ra.v0 == rb.v0 || ra.v0 == rb.v1 || ra.v1 == rb.v0 || ra.v1 == rb.v1 {
                        return;
                    }
                    let mut best: Option<(f64, V2, V2, V2, V2)> = None;
                    for &(a0, a1, na) in &ra.segs {
                        for &(b0, b1, nb) in &rb.segs {
                            let (d, pa, pb) = seg_seg_closest(a0, a1, b0, b1);
                            if best.is_none_or(|b| d < b.0) {
                                best = Some((d, pa, pb, na, nb));
                            }
                        }
                    }
                    let Some((d, pa, pb, na, nb)) = best else {
                        return;
                    };
                    if !(d > 1e-15 * h_global && d < bvh_query_r) {
                        return;
                    }
                    let dp = [pb[0] - pa[0], pb[1] - pa[1]];
                    let dot_a = dp[0] * na[0] + dp[1] * na[1];
                    let dot_b = -dp[0] * nb[0] - dp[1] * nb[1];
                    let dot_nn = na[0] * nb[0] + na[1] * nb[1];
                    let same_sheet = ra.sheet == rb.sheet;
                    // Outward normals point into inter-sheet gaps (dot > 0), but away from the same sheet strip (dot < 0).
                    let facing = if same_sheet {
                        dot_a < -0.15 * d && dot_b < -0.15 * d
                    } else {
                        dot_a > 0.15 * d && dot_b > 0.15 * d
                    };
                    if !(facing && dot_nn < 0.25) {
                        return;
                    }
                    if same_sheet {
                        if !has_explicit_fine {
                            let local_h = ov_edge_h[ra.e].min(ov_edge_h[rb.e]);
                            if d < 0.15 * local_h * (1.0 - 1e-9) {
                                let pm_best = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                                if ov
                                    .locate(pm_best)
                                    .is_some_and(|c| cell_sheet[c as usize] == Some(ra.sheet))
                                {
                                    strip_cands.push((d, ra.sheet, ra.e, rb.e, pm_best));
                                }
                            }
                        }
                    } else {
                        if d < 0.5 * h_global * (1.0 - 1e-9) {
                            let pm_best = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                            if ov
                                .locate(pm_best)
                                .is_some_and(|c| cell_sheet[c as usize].is_none())
                            {
                                min_coplanar_gap =
                                    Some(min_coplanar_gap.map_or(d, |prev| prev.min(d)));
                                if warn_ungraded_gaps {
                                    min_ungraded_gap =
                                        Some(min_ungraded_gap.map_or(d, |prev| prev.min(d)));
                                }
                            }
                        }
                    }
                    if d >= search_r {
                        return;
                    }
                    if d < 0.25 * h_global {
                        local_gap_max = local_gap_max.max(d);
                    }
                    if let Some(gc) = eff_gap_cells {
                        let h_gap = d / gc;
                        gap_clamps.push((ra.e, h_gap));
                        gap_clamps.push((rb.e, h_gap));
                    }
                    let h_pair_min = ov_edge_h[ra.e].min(ov_edge_h[rb.e]);
                    if has_explicit_fine && h_pair_min < h_global * 0.999 && d <= 2.5 * h_pair_min {
                        let h_cap = d.min(h_pair_min + grade * d);
                        gap_clamps.push((ra.e, h_cap));
                        gap_clamps.push((rb.e, h_cap));
                    }
                    // FR-28: Auto narrow-gap detection & centerline seeding for distinct sheet/terminal ownership
                    // (active when `gap_cells` is set or when `quarter_point`/`corner_grading` is enabled within
                    // `d <= 0.35 * h_global`; leaves plain `MeshPlan::simple` with `gap_cells = None` unperturbed
                    // so coarse-mesh benchmarks and explicit `gap_cells` comparisons remain exact).
                    let enable_auto_gap =
                        eff_gap_cells.is_some() || want_qp || plan.opts.corner_grading;
                    if ra.sheet != rb.sheet && d <= 0.35 * h_global && enable_auto_gap {
                        let pm_best = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                        let clear_gap = ov
                            .locate(pm_best)
                            .is_some_and(|c| cell_sheet[c as usize].is_none());
                        if !clear_gap {
                            return;
                        }
                        let d_lim = (1.5 * d).min(0.35 * h_global);
                        let mut any_cl = false;
                        for &(a0, a1, na) in &ra.segs {
                            for &(b0, b1, nb) in &rb.segs {
                                if let Some((m0, m1, d_seg)) =
                                    facing_overlap_centerline(a0, a1, na, b0, b1, nb, d_lim)
                                {
                                    let mc = [0.5 * (m0[0] + m1[0]), 0.5 * (m0[1] + m1[1])];
                                    if !ov
                                        .locate(mc)
                                        .is_some_and(|c| cell_sheet[c as usize].is_none())
                                    {
                                        continue;
                                    }
                                    any_cl = true;
                                    raw_centerlines.push((m0, m1, d_seg, ra.e, rb.e));
                                    if d_seg < 0.25 * h_global {
                                        let h_auto = d_seg / auto_gc;
                                        let ov_len = dist2(m0, m1).max(d_seg);
                                        auto_clamps.push((ra.e, h_auto, ov_len, m0, m1));
                                        auto_clamps.push((rb.e, h_auto, ov_len, m0, m1));
                                    }
                                }
                            }
                        }
                        if !any_cl {
                            raw_centerlines.push((pm_best, pm_best, d, ra.e, rb.e));
                            if d < 0.25 * h_global {
                                let h_auto = d / auto_gc;
                                auto_clamps.push((ra.e, h_auto, d, pm_best, pm_best));
                                auto_clamps.push((rb.e, h_auto, d, pm_best, pm_best));
                            }
                        }
                    }
                });
            }
            for (ei, hc) in gap_clamps {
                ov_edge_h[ei] = ov_edge_h[ei].min(hc);
            }
            if !auto_clamps.is_empty() {
                // Budget-aware scaling when `gap_cells` was not explicitly requested and `max_cells` is set
                let mut auto_scale = 1.0_f64;
                if plan.opts.gap_cells.is_none() {
                    if let Some(mc) = eff_max_cells {
                        let est_slabs =
                            plan.opts.max_z_slabs.unwrap_or(8).max(n_active_layers) as f64;
                        let budget_tris_2d = (mc as f64) / (3.0 * est_slabs);
                        let mut min_h_per_edge: HashMap<usize, (f64, f64)> = HashMap::new();
                        for &(ei, hw, ov_len, _, _) in &auto_clamps {
                            let entry = min_h_per_edge.entry(ei).or_insert((hw, ov_len));
                            entry.0 = entry.0.min(hw);
                            entry.1 = entry.1.max(ov_len);
                        }
                        let est_gap_tris: f64 = min_h_per_edge
                            .values()
                            .map(|&(hw, len)| 3.0 * (len / hw.max(1e-15)))
                            .sum();
                        let cap_tris = (0.35 * budget_tris_2d).max(128.0);
                        if est_gap_tris > cap_tris {
                            auto_scale = est_gap_tris / cap_tris;
                        }
                    }
                }
                let rim_len_by_edge: HashMap<usize, f64> =
                    rims.iter().map(|r| (r.e, r.len)).collect();
                for (ei, hw_raw, ov_len, m0, m1) in auto_clamps {
                    let hw = hw_raw * auto_scale;
                    if hw >= ov_edge_h[ei] {
                        continue;
                    }
                    let e_len = rim_len_by_edge.get(&ei).copied().unwrap_or(ov_len);
                    if e_len <= 4.0 * ov_len || plan.opts.gap_cells.is_some() {
                        ov_edge_h[ei] = ov_edge_h[ei].min(hw);
                    } else {
                        let lo = [m0[0].min(m1[0]), m0[1].min(m1[1]), 0.0];
                        let hi = [m0[0].max(m1[0]), m0[1].max(m1[1]), 0.0];
                        gap_zones.push(GapZone {
                            a: m0,
                            b: m1,
                            h: hw,
                            bbox: Aabb { lo, hi },
                        });
                    }
                }
            }
            for (d, sheet, ea, eb, pm_best) in strip_cands {
                let mut local_h = ov_edge_h[ea].min(ov_edge_h[eb]);
                for gz in &gap_zones {
                    if pm_best[0] >= gz.bbox.lo[0] - 2.0 * gz.h
                        && pm_best[0] <= gz.bbox.hi[0] + 2.0 * gz.h
                        && pm_best[1] >= gz.bbox.lo[1] - 2.0 * gz.h
                        && pm_best[1] <= gz.bbox.hi[1] + 2.0 * gz.h
                    {
                        let dist_seg = dist2(closest_point_on_seg(pm_best, gz.a, gz.b), pm_best);
                        local_h = local_h.min(gz.h + grade * dist_seg);
                    }
                }
                if d < 0.15 * local_h * (1.0 - 1e-9)
                    && min_ungraded_strip.is_none_or(|(prev, _, _)| d < prev)
                {
                    min_ungraded_strip = Some((d, sheet, local_h));
                }
            }
            // Generate deterministic gap-centerline seed vertices along facing narrow gaps (`d <= 0.35 * h_global`)
            for (m0, m1, d_seg, ea, eb) in raw_centerlines {
                let h_wall = ov_edge_h[ea].min(ov_edge_h[eb]);
                let step = h_wall.clamp(0.75 * d_seg, 1.25 * d_seg).max(1e-15);
                let cl_len = dist2(m0, m1);
                if cl_len <= 1e-12 * d_seg {
                    if ov
                        .locate(m0)
                        .is_some_and(|c| cell_sheet[c as usize].is_none())
                    {
                        gap_seeds.push((m0, d_seg));
                    }
                } else {
                    let n_pts = ((cl_len / step).ceil() as usize).clamp(1, 2000);
                    for k in 0..n_pts {
                        let t = (k as f64 + 0.5) / (n_pts as f64);
                        let p = [m0[0] + t * (m1[0] - m0[0]), m0[1] + t * (m1[1] - m0[1])];
                        if ov
                            .locate(p)
                            .is_some_and(|c| cell_sheet[c as usize].is_none())
                        {
                            gap_seeds.push((p, d_seg));
                        }
                    }
                }
            }
            if !plan.opts.corner_grading {
                for r in &rims {
                    let eh = ov_edge_h[r.e];
                    if r.len > tol
                        && r.len < 0.25 * eh * (1.0 - 1e-9)
                        && min_ungraded_small_rim.is_none_or(|(prev, _, _)| r.len < prev)
                    {
                        min_ungraded_small_rim = Some((r.len, r.sheet, eh));
                    }
                }
            }
            if local_gap_max > 0.0 {
                sheet_local_gap_by_z.push((z_s, local_gap_max));
            }
        }
        gap_seeds.sort_by(|a, b| {
            a.0[0]
                .total_cmp(&b.0[0])
                .then_with(|| a.0[1].total_cmp(&b.0[1]))
                .then_with(|| a.1.total_cmp(&b.1))
        });
        gap_seeds.dedup_by(|a, b| dist2(a.0, b.0) <= 1e-12 * a.1.min(b.1));
        if let Some(d_min) = min_ungraded_gap {
            sizing_warnings.push(format!(
                "narrow coplanar sheet gap ({d_min:.3e} m < 0.5 * h = {:.3e} m) detected with default ungraded sheet settings; consider setting gap_cells=2.5, z_coarsen=True, singular_edges=\"quarter_point\"",
                0.5 * h_global
            ));
        }
        if let Some((w_min, sh_name, local_h)) = min_ungraded_strip {
            sizing_warnings.push(format!(
                "sheet '{sh_name}' has narrow strip/trace width ({w_min:.3e} m < 0.15 * local size {local_h:.3e} m); add_size on '{sh_name}' (or its edges/substrate) to resolve the transverse trace width"
            ));
        }
        if let Some((dz_l, z_s)) = min_thin_sheet_layer {
            sizing_warnings.push(format!(
                "sheet at z={z_s:.3e} m adjoins a thin layer ({dz_l:.3e} m < 0.25 * h = {:.3e} m) without local Size rules; consider add_size or dz_min + z_coarsen=True",
                0.25 * h_global
            ));
        }
        if let Some((r_len, sh_name, eh)) = min_ungraded_small_rim {
            sizing_warnings.push(format!(
                "sheet '{sh_name}' has small rim segment ({r_len:.3e} m < 0.25 * local size {eh:.3e} m); consider corner_grading=True or add_size on the sheet rim"
            ));
        }
    }

    let mut sharp_corners_by_z = Vec::new();
    let mut all_sharp_corners = Vec::new();
    if plan.opts.corner_grading {
        for &z_s in &sheet_zs {
            let cs = crate::meshing::singularity::collect_overlay_sheet_corners(
                cx, z_s, &ov_edge_h, 1.0,
            );
            if !cs.is_empty() {
                all_sharp_corners.extend(cs.iter().copied());
                sharp_corners_by_z.push((z_s, cs));
            }
        }
    }

    Ok(Sheet3dSizing {
        h_global,
        max_dev,
        eff_max_cells,
        meshable,
        region_h,
        region_min_layers,
        face_h,
        edge3_h,
        cell_h,
        ov_edge_h,
        ov_edge_explicit_fine,
        edge_sheet_owner,
        dielectric_gap_cells,
        gap_zones,
        gap_seeds,
        sheet_local_gap_by_z,
        min_coplanar_gap,
        sharp_corners_by_z,
        all_sharp_corners,
        sizing_warnings,
    })
}

pub(super) fn build_overlay_mesh_2d_with_sizing(
    ev: &Evaluated,
    plan: &MeshPlan,
    sz: &Sheet3dSizing,
) -> Result<(SimplexMesh, Vec<String>), String> {
    let cx = ev.complex();
    let st = cx
        .stack
        .as_ref()
        .ok_or("3D sheet mesher requires a prismatic layer stack")?;
    let ov = &st.overlay;
    let ncell = ov.regions.len();
    let nedge = ov.edges.len();
    let h_global = sz.h_global;
    let max_dev = sz.max_dev;
    let grade = 0.35;

    // FR-31: Identify outer-perimeter edges, outer-ring overlay cells, and genuine nested 3D regions
    // (such as a fixed `inner_vac_box` or finite-die `sub_box` confined inside an outer vacuum box)
    // so interior edge discretization, fill seeds, and CDT coordinate normalization stay invariant to
    // outer-box extent without perturbing single-box stacks that merely carry interior 2D sheets.
    let mut cell_touches_outer = vec![false; ncell];
    let mut edge_is_outer = vec![false; nedge];
    for (e, ed) in ov.edges.iter().enumerate() {
        if ed.left.is_none() || ed.right.is_none() {
            edge_is_outer[e] = true;
            if let Some(c) = ed.left {
                cell_touches_outer[c as usize] = true;
            }
            if let Some(c) = ed.right {
                cell_touches_outer[c as usize] = true;
            }
        }
    }
    let mut outer_regions: HashSet<u32> = HashSet::new();
    for (c, &touches) in cell_touches_outer.iter().enumerate() {
        if touches {
            for l in &st.layers {
                if let Some(reg) = l.region_of[c] {
                    outer_regions.insert(reg);
                }
            }
        }
    }
    let mut interior_bb = Aabb::EMPTY;
    for (c, r) in ov.regions.iter().enumerate() {
        let in_nested_3d_box = !cell_touches_outer[c]
            && st
                .layers
                .iter()
                .any(|l| l.region_of[c].is_some_and(|reg| !outer_regions.contains(&reg)));
        if in_nested_3d_box {
            interior_bb = interior_bb.union(&r.bbox);
        }
    }
    let ref_frame = if !interior_bb.is_empty() {
        let int_ext =
            (interior_bb.hi[0] - interior_bb.lo[0]).max(interior_bb.hi[1] - interior_bb.lo[1]);
        if int_ext > 1e-6 * h_global {
            Some((
                [interior_bb.lo[0], interior_bb.lo[1]],
                [interior_bb.hi[0], interior_bb.hi[1]],
            ))
        } else {
            None
        }
    } else {
        None
    };

    let cmp_bbox = |a: &Aabb, b: &Aabb| {
        a.lo[0]
            .total_cmp(&b.lo[0])
            .then_with(|| a.lo[1].total_cmp(&b.lo[1]))
            .then_with(|| a.hi[0].total_cmp(&b.hi[0]))
            .then_with(|| a.hi[1].total_cmp(&b.hi[1]))
    };

    let mut fine_edges: Vec<(usize, f64)> = (0..nedge)
        .filter(|&e| {
            sz.ov_edge_h[e] < h_global * 0.999
                && (ref_frame.is_none() || !edge_is_outer[e] || sz.ov_edge_explicit_fine[e])
        })
        .map(|e| (e, sz.ov_edge_h[e]))
        .collect();
    if ref_frame.is_some() {
        fine_edges.sort_by(|a, b| {
            a.1.total_cmp(&b.1)
                .then_with(|| cmp_bbox(&ov.edges[a.0].bbox, &ov.edges[b.0].bbox))
                .then(a.0.cmp(&b.0))
        });
    } else {
        fine_edges.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
    }
    let mut fine_cells: Vec<(usize, f64)> = (0..ncell)
        .filter(|&c| sz.cell_h[c] < h_global * 0.999)
        .map(|c| (c, sz.cell_h[c]))
        .collect();
    if ref_frame.is_some() {
        fine_cells.sort_by(|a, b| {
            a.1.total_cmp(&b.1)
                .then_with(|| cmp_bbox(&ov.regions[a.0].bbox, &ov.regions[b.0].bbox))
                .then(a.0.cmp(&b.0))
        });
    } else {
        fine_cells.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
    }
    let fine_edge_bvh = Bvh2::build(
        fine_edges
            .iter()
            .map(|&(e, eh)| BvhItem2 {
                id: e,
                bbox: ov.edges[e].bbox,
                min_h: eh,
            })
            .collect(),
    );
    let fine_cell_bvh = Bvh2::build(
        fine_cells
            .iter()
            .map(|&(c, ch)| BvhItem2 {
                id: c,
                bbox: ov.regions[c].bbox,
                min_h: ch,
            })
            .collect(),
    );
    let gap_zone_bvh = Bvh2::build(
        sz.gap_zones
            .iter()
            .enumerate()
            .map(|(i, gz)| BvhItem2 {
                id: i,
                bbox: gz.bbox,
                min_h: gz.h,
            })
            .collect(),
    );
    let gap_zones_ref = &sz.gap_zones;
    let corners_ref = &sz.all_sharp_corners;
    // When `dz_min` is configured, floor corner-graded XY sizing at `0.35 * dz_min` so sharp corners on
    // narrow-gap fingers do not generate extreme sub-`dz` needle prisms and runaway 2D triangle counts.
    let corner_h_floor = plan.opts.dz_min.map_or(0.0, |dz| 0.35 * dz);
    let local_h_2d = |p: V2| -> f64 {
        let h = fine_edge_bvh.min_graded(p, grade, h_global, |e, eh, _db| {
            let d = dist2(ov.project_edge(e as u32, p), p);
            eh + grade * d
        });
        let h = gap_zone_bvh.min_graded(p, grade, h, |gi, gh, _db| {
            let gz = &gap_zones_ref[gi];
            let d = dist2(closest_point_on_seg(p, gz.a, gz.b), p);
            gh + grade * d
        });
        let mut h = fine_cell_bvh.min_graded(p, grade, h, |_c, ch, db| ch + grade * db);
        if !corners_ref.is_empty() {
            let hc = crate::meshing::singularity::corner_graded_h_at(p, corners_ref, h);
            h = h.min(hc.max(corner_h_floor));
        }
        h
    };

    // Discretize every 1D PSLG edge of stack.overlay once (graded along the curve). When an interior
    // reference frame exists (`ref_frame.is_some()`, FR-31), order interior edges first in deterministic
    // When a lateral reference frame exists (`ref_frame.is_some()`, FR-31), order interior edges first in deterministic
    // geometric order so interior CDT topology is outer-box invariant; otherwise preserve natural `0..nedge`
    // order so coarse single-box benchmarks stay bit-identical.
    let mut ov_bb = Aabb::EMPTY;
    for r in &ov.regions {
        ov_bb = ov_bb.union(&r.bbox);
    }
    let ov_extent = (ov_bb.hi[0] - ov_bb.lo[0])
        .hypot(ov_bb.hi[1] - ov_bb.lo[1])
        .max(f64::MIN_POSITIVE);
    let pair_sets: Vec<(Vec<u32>, Vec<u32>, [f64; 2])> = ev
        .periodic_pairs()
        .iter()
        .filter(|pp| pp.a.kind == EntityKind::Faces && pp.b.kind == EntityKind::Faces)
        .filter_map(|pp| {
            let t2 = [pp.translation[0], pp.translation[1]];
            if t2[0].hypot(t2[1]) <= 1e-9 * ov_extent {
                return None;
            }
            let collect_ov = |fids: &[u32]| -> Vec<u32> {
                let mut oes = Vec::new();
                for &fi in fids {
                    if let Some(FaceGeom::Lateral { edge, .. }) =
                        cx.faces.get(fi as usize).map(|f| &f.geom)
                    {
                        if (*edge as usize) < nedge {
                            oes.push(*edge);
                        }
                    }
                }
                oes.sort_unstable();
                oes.dedup();
                oes
            };
            let a_oes = collect_ov(&pp.a.ids);
            let b_oes = collect_ov(&pp.b.ids);
            (!a_oes.is_empty() && !b_oes.is_empty()).then_some((a_oes, b_oes, t2))
        })
        .collect();

    let mut edge_order: Vec<usize> = (0..nedge).collect();
    if ref_frame.is_some() {
        edge_order.sort_by(|&a, &b| {
            edge_is_outer[a]
                .cmp(&edge_is_outer[b])
                .then_with(|| cmp_bbox(&ov.edges[a].bbox, &ov.edges[b].bbox))
                .then(a.cmp(&b))
        });
    }

    let mut chains = Vec::with_capacity(nedge);
    let mut chain_owner = Vec::with_capacity(nedge);
    let mut periodic_edges: Vec<PeriodicEdge2> = Vec::new();

    if pair_sets.is_empty() {
        for e in edge_order {
            let ed = &ov.edges[e];
            let eh = sz.ov_edge_h[e];
            let mut t_pts = ov.discretize_edge(
                e as u32,
                DiscretizeOpts {
                    max_dev,
                    max_len: eh,
                },
            );
            let curve = &ov.curves[ed.curve as usize];
            let mut k = 0;
            while k + 1 < t_pts.len() && t_pts.len() < 20_000 {
                let (ta, pa) = (t_pts[k].0, [t_pts[k].1[0], t_pts[k].1[1]]);
                let (tb, pb) = (t_pts[k + 1].0, [t_pts[k + 1].1[0], t_pts[k + 1].1[1]]);
                let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                let want = local_h_2d(mid).min(eh);
                if dist2(pa, pb) > 1.25 * want {
                    let tm = 0.5 * (ta + tb);
                    let pm = curve.eval(tm);
                    t_pts.insert(k + 1, (tm, [pm[0], pm[1], 0.0]));
                } else {
                    k += 1;
                }
            }
            let mut pts: Vec<V2> = t_pts.into_iter().map(|(_, p)| [p[0], p[1]]).collect();
            let last = pts.len() - 1;
            let v0p = ov.vertices[ed.v0 as usize].p;
            let v1p = ov.vertices[ed.v1 as usize].p;
            pts[0] = [v0p[0], v0p[1]];
            pts[last] = [v1p[0], v1p[1]];
            chains.push(Chain {
                pts,
                label: (e + 1) as i32,
                part: e,
            });
            chain_owner.push(sz.edge_sheet_owner[e]);
        }
    } else {
        let mut is_per_edge = vec![false; nedge];
        for (a_oes, b_oes, _) in &pair_sets {
            for &e in a_oes.iter().chain(b_oes.iter()) {
                is_per_edge[e as usize] = true;
            }
        }
        let mut edge_h: Vec<Option<f64>> = sz.ov_edge_h.iter().copied().map(Some).collect();
        for (e, eh_opt) in edge_h.iter_mut().enumerate() {
            if !is_per_edge[e] {
                continue;
            }
            let ed = &ov.edges[e];
            let curve = &ov.curves[ed.curve as usize];
            let mut h_e = eh_opt.unwrap_or(h_global);
            for k in 1..=5 {
                let t = ed.t0 + (k as f64 / 6.0) * (ed.t1 - ed.t0);
                let pm = curve.eval(t);
                h_e = h_e.min(local_h_2d([pm[0], pm[1]]));
            }
            *eh_opt = Some(h_e);
        }
        let mut sync = synchronize_periodic_chains_2d(
            ov,
            PeriodicFrame2d {
                vert_to2: |p| [p[0], p[1]],
                curve_to2: |_, p| [p[0], p[1]],
                from2: |_, q| q,
            },
            &pair_sets,
            &mut edge_h,
            max_dev,
            ov_extent,
            false,
        );
        let mut children_of: Vec<Vec<(usize, [f64; 2])>> = vec![Vec::new(); nedge];
        for (dst_e, opt) in sync.periodic_copy.iter().enumerate() {
            if let Some((root_e, sh)) = *opt {
                children_of[root_e].push((dst_e, sh));
            }
        }
        // Refine root / non-child edges against `local_h_2d` evaluated symmetrically over all periodic twins.
        for e in 0..nedge {
            if sync.periodic_copy[e].is_some() {
                continue;
            }
            let Some(mut pts) = sync.chains[e].take() else {
                continue;
            };
            let eh_base = edge_h[e].unwrap_or(sz.ov_edge_h[e]);
            let mut k = 0usize;
            while k + 1 < pts.len() && pts.len() < 20_000 {
                let (pa, pb) = (pts[k], pts[k + 1]);
                let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                let mut want = local_h_2d(mid).min(eh_base);
                for &(dst_e, sh) in &children_of[e] {
                    want = want
                        .min(local_h_2d([mid[0] + sh[0], mid[1] + sh[1]]).min(sz.ov_edge_h[dst_e]));
                }
                if dist2(pa, pb) > 1.25 * want {
                    let seg_len = dist2(pa, pb);
                    let mut q = ov.project_edge(e as u32, mid);
                    if !q[0].is_finite()
                        || !q[1].is_finite()
                        || dist2(q, pa) <= 1e-12 * seg_len
                        || dist2(q, pb) <= 1e-12 * seg_len
                        || dist2(q, mid) > 0.5 * seg_len
                    {
                        q = mid;
                    }
                    pts.insert(k + 1, q);
                } else {
                    k += 1;
                }
            }
            sync.chains[e] = Some(pts);
        }
        // Copy refined canonical root chains onto all image edges modulo exact shift.
        for (dst_e, opt) in sync.periodic_copy.iter().enumerate() {
            if let Some((root_e, sh)) = *opt {
                if let Some(root_pts) = sync.chains[root_e].as_ref() {
                    let mut dst_pts: Vec<V2> = root_pts
                        .iter()
                        .map(|p| [p[0] + sh[0], p[1] + sh[1]])
                        .collect();
                    let ed = &ov.edges[dst_e];
                    let v0p = [
                        ov.vertices[ed.v0 as usize].p[0],
                        ov.vertices[ed.v0 as usize].p[1],
                    ];
                    let v1p = [
                        ov.vertices[ed.v1 as usize].p[0],
                        ov.vertices[ed.v1 as usize].p[1],
                    ];
                    if dst_pts.len() >= 2
                        && dist2(dst_pts[0], v1p) + dist2(*dst_pts.last().unwrap(), v0p)
                            < dist2(dst_pts[0], v0p) + dist2(*dst_pts.last().unwrap(), v1p)
                    {
                        dst_pts.reverse();
                    }
                    sync.chains[dst_e] = Some(dst_pts);
                }
            }
        }
        let mut synced_vert_pos = vec![None; ov.vertices.len()];
        for (e, ed) in ov.edges.iter().enumerate() {
            if !is_per_edge[e] {
                continue;
            }
            if let Some(pts) = sync.chains[e].as_ref() {
                if let (Some(&p0), Some(&p1)) = (pts.first(), pts.last()) {
                    synced_vert_pos[ed.v0 as usize].get_or_insert(p0);
                    synced_vert_pos[ed.v1 as usize].get_or_insert(p1);
                }
            }
        }
        for e in edge_order {
            if let Some(mut pts) = sync.chains[e].take() {
                if pts.len() >= 2 && !is_per_edge[e] {
                    let ed = &ov.edges[e];
                    let v0p = ov.vertices[ed.v0 as usize].p;
                    let v1p = ov.vertices[ed.v1 as usize].p;
                    let last = pts.len() - 1;
                    pts[0] = synced_vert_pos
                        .get(ed.v0 as usize)
                        .and_then(|&x| x)
                        .unwrap_or([v0p[0], v0p[1]]);
                    pts[last] = synced_vert_pos
                        .get(ed.v1 as usize)
                        .and_then(|&x| x)
                        .unwrap_or([v1p[0], v1p[1]]);
                }
                chains.push(Chain {
                    pts,
                    label: (e + 1) as i32,
                    part: e,
                });
                chain_owner.push(sz.edge_sheet_owner[e]);
            }
        }
        let mut seen_pe = std::collections::BTreeSet::new();
        for (dst_e, opt) in sync.periodic_copy.iter().enumerate() {
            if let Some((src_e, shift)) = *opt {
                if seen_pe.insert((src_e, dst_e)) {
                    periodic_edges.push(PeriodicEdge2 {
                        src_part: src_e,
                        dst_part: dst_e,
                        shift,
                    });
                }
            }
        }
        // Also wire asymmetric multi-segment periodic pairs so `G7-2` Ruppert mirroring checks all overlaps.
        for (a_oes, b_oes, shift) in &pair_sets {
            let has_asym = a_oes.iter().chain(b_oes.iter()).any(|&e| {
                sync.periodic_copy
                    .get(e as usize)
                    .is_some_and(|x| x.is_none())
            });
            if has_asym {
                for &ea in a_oes {
                    for &eb in b_oes {
                        if ea != eb && seen_pe.insert((ea as usize, eb as usize)) {
                            periodic_edges.push(PeriodicEdge2 {
                                src_part: ea as usize,
                                dst_part: eb as usize,
                                shift: *shift,
                            });
                        }
                    }
                }
            }
        }
    }

    // Snap fill lattice origins to an origin-anchored grid `(k * h, 2 * m * dy)` when `ref_frame.is_some()`
    // so interior fill seeds never shift phase when an outer bounding box changes from `R_1` to `R_2` (FR-31).
    let snap_fill_lo = |lo: [f64; 2], h: f64| -> [f64; 2] {
        if ref_frame.is_none() {
            return lo;
        }
        let dy = h * 3f64.sqrt() / 2.0;
        let step_y = 2.0 * dy;
        [(lo[0] / h).floor() * h, (lo[1] / step_y).floor() * step_y]
    };

    // Interior lattice fills for fine cells, graded collars around fine 1D edges, and sharp corner balls
    let mut fills: Vec<Fill> = Vec::new();
    for &(c, ch) in &fine_cells {
        let bb = ov.regions[c].bbox;
        fills.push(Fill {
            lo: snap_fill_lo([bb.lo[0], bb.lo[1]], ch),
            hi: [bb.hi[0], bb.hi[1]],
            h: ch,
            owner: Box::new(move |p| ov.locate(p) == Some(c as u32) && local_h_2d(p) >= 0.4 * ch),
        });
    }
    for &(e, eh) in &fine_edges {
        // Avoid flooding narrow PEC fingers with redundant collar fills on auto-clamped gap edges
        // (gap centerline seeds + Ruppert gradation already handle the gap cleanly).
        if !sz.ov_edge_explicit_fine[e] && plan.opts.gap_cells.is_none() && !sz.gap_seeds.is_empty()
        {
            continue;
        }
        for (mult, reach_k) in [(1.2, 2.2), (2.4, 5.0)] {
            let h_band = eh * mult;
            if h_band >= h_global * 0.999 {
                continue;
            }
            let reach = eh * reach_k;
            let bb = ov.edges[e].bbox.pad(reach);
            let cell_h_ref = &sz.cell_h;
            fills.push(Fill {
                lo: snap_fill_lo([bb.lo[0], bb.lo[1]], h_band),
                hi: [bb.hi[0], bb.hi[1]],
                h: h_band,
                owner: Box::new(move |p| {
                    ov.locate(p)
                        .is_some_and(|c| cell_h_ref[c as usize] > h_band)
                        && dist2(ov.project_edge(e as u32, p), p) <= reach
                        && local_h_2d(p) >= 0.4 * h_band
                }),
            });
        }
    }
    if !corners_ref.is_empty() {
        let mut sorted_corners: Vec<crate::meshing::singularity::SheetCorner> = corners_ref.clone();
        sorted_corners.sort_by(|a, b| {
            a.pos[0]
                .total_cmp(&b.pos[0])
                .then_with(|| a.pos[1].total_cmp(&b.pos[1]))
        });
        for sc in sorted_corners {
            for (mult, rad_k) in [(0.25, 0.5), (0.55, 1.2)] {
                let h_c = (sc.h_edge * mult).max(sc.h_min()).max(corner_h_floor);
                if h_c >= h_global * 0.999 {
                    continue;
                }
                let r_fill = sc.h_edge * rad_k;
                let cp = sc.pos;
                fills.push(Fill {
                    lo: snap_fill_lo([cp[0] - r_fill, cp[1] - r_fill], h_c),
                    hi: [cp[0] + r_fill, cp[1] + r_fill],
                    h: h_c,
                    owner: Box::new(move |p| {
                        ov.locate(p).is_some()
                            && dist2(cp, p) <= r_fill
                            && local_h_2d(p) >= 0.4 * h_c
                    }),
                });
            }
        }
    }

    let corner_h_min = corners_ref
        .iter()
        .map(|c| c.h_min())
        .fold(h_global, f64::min);
    let gap_h_min = sz
        .gap_zones
        .iter()
        .map(|gz| gz.h)
        .chain(sz.gap_seeds.iter().map(|&(_, d)| 0.5 * d))
        .fold(corner_h_min, f64::min);
    let h_fine_min = sz
        .cell_h
        .iter()
        .copied()
        .chain(sz.ov_edge_h.iter().copied())
        .fold(gap_h_min, f64::min)
        .max(1e-12 * h_global);
    let cell_active: Vec<bool> = (0..ncell)
        .map(|c| {
            st.layers
                .iter()
                .any(|l| l.region_of[c].is_some_and(|r| sz.meshable[r as usize]))
        })
        .collect();
    let domain_at = |cen: V2| -> Option<i32> {
        let c = ov.locate(cen)?;
        if cell_active[c as usize] {
            Some(c as i32 + 1)
        } else {
            None
        }
    };

    // FR-28 budget plumbing: derive a bounded 2D additional-vertex budget from `eff_max_cells` and active z-slabs
    let n_active_layers = st
        .layers
        .iter()
        .filter(|l| {
            l.region_of
                .iter()
                .flatten()
                .any(|&r| sz.meshable[r as usize])
        })
        .count()
        .max(1);
    let est_slabs = plan
        .opts
        .max_z_slabs
        .unwrap_or(n_active_layers.max(4))
        .max(n_active_layers);
    let max_cells_2d = sz.eff_max_cells.map(|mc| {
        let slab_div = if plan.opts.z_coarsen {
            est_slabs.min(8)
        } else {
            est_slabs
        };
        (mc / (3usize.saturating_mul(slab_div).max(1))).max(512)
    });

    let want_bridging_audit = plan.opts.gap_cells.is_some()
        || plan.opts.singular_edges.as_deref() == Some("quarter_point")
        || plan.opts.corner_grading
        || !sz.gap_seeds.is_empty();
    let extras = SheetChainExtras {
        gap_seeds: &sz.gap_seeds,
        chain_owner: if want_bridging_audit {
            &chain_owner
        } else {
            &[]
        },
        dielectric_domains: &sz.dielectric_gap_cells,
        ref_frame,
    };
    let (m2, mc_rep) = mesh_chains_with_seeds(
        &chains,
        &fills,
        &MeshParams {
            h: h_global,
            h_fine_min,
            min_angle_deg: plan.opts.min_angle_deg,
            lo: [ov_bb.lo[0], ov_bb.lo[1]],
            hi: [ov_bb.hi[0], ov_bb.hi[1]],
            max_steiner_multiplier: plan.opts.max_steiner_multiplier,
            strict_mesh: plan.opts.strict_mesh,
            max_cells: max_cells_2d,
            periodic_edges,
            sheet_labels: HashSet::new(),
        },
        &domain_at,
        Some(&extras),
    )?;
    drop(fills);
    let mut warnings = sz.sizing_warnings.clone();
    warnings.extend(mc_rep.warnings);
    Ok((m2, warnings))
}

/// Builds the sized 2D conformal overlay triangulation `m2` (`cell_labels = ov_cell + 1`, boundary
/// `facet_labels = ov_edge + 1`) honoring `Size` rules, `gap_cells`, `waves`, and `corner_grading`.
pub fn build_sized_overlay_mesh_2d(
    ev: &Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) -> Result<SimplexMesh, String> {
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let sz = compute_sheet3d_sizing(ev, &labels, plan, waves)?;
    Ok(build_overlay_mesh_2d_with_sizing(ev, plan, &sz)?.0)
}
