// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Geometry & mesh-readiness linter (`lint_evaluated`) across 2D, 3D stack, planar, and `plc3` models:
//! * `PinchVertex`: disconnected fan/wedge components for the same solid region at a single vertex
//! * `GrazingGap`: non-touching boundaries separated by `< 1e-6 * min(diag_a, diag_b)` or `< 10 * tol`
//! * `ThinSliver`: degenerate non-rectangular slivers (`4 * pi * area / P^2 < 1e-4` and `alt / longest < 1e-3`)
//! * `ExtremeAspect`: non-sheet, non-PML regions with `bbox` aspect ratio `> 200` without `Op::Size`
//! * `SilentOverlayClip`: non-Hole/non-Void `Overlay` regions eclipsed (`<= 0`) or `> 99%` clipped by later regions
//! * `DisconnectedRegion`: non-PML, non-Hole regions split into `>= 2` disconnected solid components unintentionally

use crate::bvh::{AabbBvh3, Bbox3};
use crate::complex::{Complex, FaceGeom};
use crate::eval::{Evaluated, Evaluator, Tier};
use crate::math::*;
use crate::model::{FeatureId, FeatureList, NameScheme, Op, RegionDef, RegionKind};
use crate::query::{aabb_dist_sq, edge_edge_closest_2d_internal, face_face_closest_3d};
use crate::select::EntityKind;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum LintCode {
    PinchVertex,
    GrazingGap,
    ThinSliver,
    ExtremeAspect,
    SilentOverlayClip,
    DisconnectedRegion,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum LintSeverity {
    Info,
    Warning,
    Error,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LintFinding {
    pub code: LintCode,
    pub severity: LintSeverity,
    pub message: String,
    pub entities: Vec<String>,
    pub xyz: [f64; 3],
    pub measured: f64,
    pub threshold: f64,
    pub suggested_selector: Option<String>,
    pub suggested_fix: String,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct LintOptions {
    pub gap_cells_active: bool,
    pub size_regions: Vec<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct LintReport {
    pub findings: Vec<LintFinding>,
}

impl LintReport {
    pub fn is_clean(&self) -> bool {
        self.findings.is_empty()
    }

    pub fn critique_text(&self) -> Option<String> {
        if self.findings.is_empty() {
            return None;
        }
        let mut lines = Vec::with_capacity(self.findings.len());
        for f in &self.findings {
            let sev = match f.severity {
                LintSeverity::Info => "info",
                LintSeverity::Warning => "warning",
                LintSeverity::Error => "error",
            };
            let code = match f.code {
                LintCode::PinchVertex => "PINCH_VERTEX",
                LintCode::GrazingGap => "GRAZING_GAP",
                LintCode::ThinSliver => "THIN_SLIVER",
                LintCode::ExtremeAspect => "EXTREME_ASPECT",
                LintCode::SilentOverlayClip => "SILENT_OVERLAY_CLIP",
                LintCode::DisconnectedRegion => "DISCONNECTED_REGION",
            };
            let sel = f.suggested_selector.as_deref().unwrap_or("-");
            lines.push(format!(
                "[{sev}] {code}: {} | entities=[{}] | xyz=({:.6e}, {:.6e}, {:.6e}) | measured={:.6e} threshold={:.6e} | selector={sel} | fix: {}",
                f.message,
                f.entities.join(", "),
                f.xyz[0],
                f.xyz[1],
                f.xyz[2],
                f.measured,
                f.threshold,
                f.suggested_fix
            ));
        }
        Some(lines.join("\n"))
    }
}

/// Evaluates all geometry & mesh-readiness lints deterministically on an evaluated 2D or 3D model.
pub fn lint_evaluated(ev: &Evaluated, opts: &LintOptions) -> LintReport {
    let mut findings = Vec::new();
    let Some(cx) = ev.complex.as_ref() else {
        return LintReport { findings };
    };

    check_pinch_vertices(ev, cx, &mut findings);
    if !opts.gap_cells_active {
        check_grazing_gaps(ev, cx, opts, &mut findings);
    }
    check_thin_slivers(ev, cx, &mut findings);
    check_extreme_aspect(ev, cx, opts, &mut findings);
    check_silent_overlay_clip(ev, cx, &mut findings);
    check_disconnected_regions(ev, cx, &mut findings);

    findings.sort_by(|a, b| {
        b.severity
            .cmp(&a.severity)
            .then_with(|| a.code.cmp(&b.code))
            .then_with(|| a.entities.cmp(&b.entities))
            .then_with(|| a.xyz[0].total_cmp(&b.xyz[0]))
            .then_with(|| a.xyz[1].total_cmp(&b.xyz[1]))
            .then_with(|| a.xyz[2].total_cmp(&b.xyz[2]))
            .then_with(|| a.message.cmp(&b.message))
    });

    LintReport { findings }
}

// ============================================================================
// Shared Helpers
// ============================================================================

fn is_sheet_feature(ev: &Evaluated, fid: FeatureId) -> bool {
    ev.list.feature(fid).is_some_and(|f| matches!(f.op, Op::Sheet { .. }))
}

fn is_sheet_region(ev: &Evaluated, ri: usize) -> bool {
    let cx = ev.complex();
    let r = &cx.regions[ri];
    if is_sheet_feature(ev, r.feature) {
        return true;
    }
    if cx.dim == 2 {
        let mut has_edge = false;
        let all_sheet = cx.edges.iter().all(|e| {
            let touches = e.left == Some(ri as u32) || e.right == Some(ri as u32);
            if touches {
                has_edge = true;
                e.is_sheet()
            } else {
                true
            }
        });
        has_edge && all_sheet
    } else {
        let mut has_face = false;
        let all_sheet = cx.faces.iter().all(|f| {
            let touches = f.first == Some(ri as u32) || f.second == Some(ri as u32);
            if touches {
                has_face = true;
                f.is_sheet()
            } else {
                true
            }
        });
        has_face && all_sheet
    }
}

struct SizeCoverage {
    region_any: Vec<bool>,
    region_aspect: Vec<bool>,
    facet_any: Vec<bool>,
    edge3_any: Vec<bool>,
    vertex_any: Vec<bool>,
}

fn build_size_coverage(ev: &Evaluated, cx: &Complex, opts: &LintOptions) -> SizeCoverage {
    let nr = cx.regions.len();
    let nf = cx.facet_count();
    let ne3 = cx.edges3.len();
    let nv = cx.vertices.len();
    let mut region_any = vec![false; nr];
    let mut region_aspect = vec![false; nr];
    let mut facet_any = vec![false; nf];
    let mut edge3_any = vec![false; ne3];
    let mut vertex_any = vec![false; nv];

    let opt_set: BTreeSet<&str> = opts.size_regions.iter().map(String::as_str).collect();
    for (ri, r) in cx.regions.iter().enumerate() {
        if opt_set.contains(r.name.as_str()) {
            region_any[ri] = true;
            region_aspect[ri] = true;
        }
    }

    for rule in ev.size_rules() {
        let has_aspect = rule.h.is_some() || rule.min_layers.is_some();
        match rule.entities.kind {
            EntityKind::Regions => {
                for &ri in &rule.entities.ids {
                    if let Some(slot) = region_any.get_mut(ri as usize) {
                        *slot = true;
                    }
                    if has_aspect {
                        if let Some(slot) = region_aspect.get_mut(ri as usize) {
                            *slot = true;
                        }
                    }
                }
            }
            EntityKind::Faces => {
                for &fi in &rule.entities.ids {
                    if let Some(slot) = facet_any.get_mut(fi as usize) {
                        *slot = true;
                    }
                    if (fi as usize) < cx.faces.len() {
                        let (a, b) = (cx.faces[fi as usize].first, cx.faces[fi as usize].second);
                        for r in [a, b].into_iter().flatten() {
                            if has_aspect {
                                if let Some(slot) = region_aspect.get_mut(r as usize) {
                                    *slot = true;
                                }
                            }
                        }
                    }
                }
            }
            EntityKind::Edges if cx.dim == 2 => {
                for &ei in &rule.entities.ids {
                    if let Some(slot) = facet_any.get_mut(ei as usize) {
                        *slot = true;
                    }
                    if (ei as usize) < cx.edges.len() {
                        let (a, b) = (cx.edges[ei as usize].left, cx.edges[ei as usize].right);
                        for r in [a, b].into_iter().flatten() {
                            if has_aspect {
                                if let Some(slot) = region_aspect.get_mut(r as usize) {
                                    *slot = true;
                                }
                            }
                        }
                    }
                }
            }
            EntityKind::Edges => {
                for &ei in &rule.entities.ids {
                    if let Some(slot) = edge3_any.get_mut(ei as usize) {
                        *slot = true;
                    }
                    if let Some(ed) = cx.edges3.get(ei as usize) {
                        for &fi in &ed.faces {
                            if let Some(slot) = facet_any.get_mut(fi as usize) {
                                *slot = true;
                            }
                            if has_aspect && (fi as usize) < cx.faces.len() {
                                for r in
                                    [cx.faces[fi as usize].first, cx.faces[fi as usize].second].into_iter().flatten()
                                {
                                    if let Some(slot) = region_aspect.get_mut(r as usize) {
                                        *slot = true;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            EntityKind::Vertices => {
                for &vi in &rule.entities.ids {
                    if let Some(slot) = vertex_any.get_mut(vi as usize) {
                        *slot = true;
                    }
                }
            }
        }
    }

    SizeCoverage { region_any, region_aspect, facet_any, edge3_any, vertex_any }
}

fn quantize_xyz(p: V3, scale: f64) -> [i64; 3] {
    let step = (1e-11 * scale).max(1e-30);
    [(p[0] / step).round() as i64, (p[1] / step).round() as i64, (p[2] / step).round() as i64]
}

struct Dsu {
    parent: Vec<usize>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect() }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            self.parent[rb] = ra;
        }
    }
}

// ============================================================================
// 1. PinchVertex
// ============================================================================

fn check_pinch_vertices(ev: &Evaluated, cx: &Complex, findings: &mut Vec<LintFinding>) {
    let mut emitted: BTreeSet<(usize, [i64; 3])> = BTreeSet::new();
    let scale = ev.bounds().diagonal().max(1e-30);

    let mut push_pinch = |ri: usize, xyz: V3, n_comp: usize| {
        let key = (ri, quantize_xyz(xyz, scale));
        if !emitted.insert(key) {
            return;
        }
        let rname = cx.regions[ri].name.clone();
        findings.push(LintFinding {
            code: LintCode::PinchVertex,
            severity: LintSeverity::Error,
            message: format!(
                "region '{rname}' has {n_comp} disconnected surface/wedge components meeting at a single pinch vertex"
            ),
            entities: vec![rname.clone()],
            xyz,
            measured: n_comp as f64,
            threshold: 1.0,
            suggested_selector: Some(format!("region({rname})")),
            suggested_fix: "Separate touching corners or join with a finite-width bridge/fillet".to_string(),
        });
    };

    if cx.dim == 2 {
        check_pinch_2d_complex(
            cx,
            |r| {
                let r = r?;
                let reg = cx.regions.get(r as usize)?;
                if reg.kind == RegionKind::Material && !is_sheet_region(ev, r as usize) {
                    Some(r)
                } else {
                    None
                }
            },
            |p2| cx.wv(to3(p2)),
            &mut push_pinch,
        );
        return;
    }

    if let Some(plc) = ev.tagged_plc() {
        let nv = plc.verts.len();
        // O(V + F) vertex bucketing per region.
        let mut by_vert: Vec<Vec<(u32, usize, u32, u32)>> = vec![Vec::new(); nv];
        for (ti, t) in plc.tris.iter().enumerate() {
            if t.is_sheet && t.region_pos == t.region_neg {
                continue;
            }
            for r_opt in [t.region_pos, t.region_neg] {
                let Some(r) = r_opt else { continue };
                if cx.regions.get(r as usize).is_none_or(|rg| rg.kind != RegionKind::Material) {
                    continue;
                }
                for k in 0..3 {
                    let v = t.v[k];
                    let u1 = t.v[(k + 1) % 3];
                    let u2 = t.v[(k + 2) % 3];
                    by_vert[v as usize].push((r, ti, u1, u2));
                }
            }
        }
        for (vi, entries) in by_vert.iter_mut().enumerate() {
            if entries.len() < 2 {
                continue;
            }
            entries.sort_unstable_by_key(|x| (x.0, x.1));
            let mut i = 0;
            while i < entries.len() {
                let r = entries[i].0;
                let mut j = i + 1;
                while j < entries.len() && entries[j].0 == r {
                    j += 1;
                }
                let slice = &entries[i..j];
                let m = slice.len();
                if m >= 2 {
                    let mut edge_links: Vec<(u32, usize)> = Vec::with_capacity(2 * m);
                    for (local_idx, &(_, _, u1, u2)) in slice.iter().enumerate() {
                        edge_links.push((u1, local_idx));
                        edge_links.push((u2, local_idx));
                    }
                    edge_links.sort_unstable();
                    let mut dsu = Dsu::new(m);
                    for w in edge_links.windows(2) {
                        if w[0].0 == w[1].0 {
                            dsu.union(w[0].1, w[1].1);
                        }
                    }
                    let mut roots = BTreeSet::new();
                    for k in 0..m {
                        roots.insert(dsu.find(k));
                    }
                    if roots.len() >= 2 {
                        push_pinch(r as usize, plc.verts[vi], roots.len());
                    }
                }
                i = j;
            }
        }
        return;
    }

    // 3D stack / planar:
    // (a) On stack models, check per-layer 2D angular edge-wedge components.
    if let Some(st) = &cx.stack {
        for layer in &st.layers {
            check_pinch_2d_complex(
                &layer.partition,
                |pr| {
                    let pr = pr?;
                    let r3 = (*layer.region_ids.get(pr as usize)?)?;
                    let reg = cx.regions.get(r3 as usize)?;
                    if reg.kind == RegionKind::Material && !is_sheet_region(ev, r3 as usize) {
                        Some(r3)
                    } else {
                        None
                    }
                },
                |p2| cx.wv([p2[0], p2[1], layer.z0]),
                &mut push_pinch,
            );
        }
    }

    // (b) 3D face-fan DSU at every 3D vertex (catches cross-layer corner pinches & planar 3D vertex pinches).
    let nv = cx.vertices.len();
    let mut vert_edges: Vec<Vec<u32>> = vec![Vec::new(); nv];
    for (ei, e) in cx.edges3.iter().enumerate() {
        if (e.v0 as usize) < nv {
            vert_edges[e.v0 as usize].push(ei as u32);
        }
        if e.v1 != e.v0 && (e.v1 as usize) < nv {
            vert_edges[e.v1 as usize].push(ei as u32);
        }
    }
    for (vi, inc_edges) in vert_edges.iter().enumerate() {
        if inc_edges.is_empty() {
            continue;
        }
        let mut reg_faces: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        for &ei in inc_edges {
            for &fi in &cx.edges3[ei as usize].faces {
                let f = &cx.faces[fi as usize];
                if (f.is_sheet() || f.is_imprint()) && f.first == f.second {
                    continue;
                }
                for r in [f.first, f.second].into_iter().flatten() {
                    if cx.regions.get(r as usize).is_some_and(|rg| rg.kind == RegionKind::Material) {
                        reg_faces.entry(r).or_default().insert(fi);
                    }
                }
            }
        }
        for (r, fset) in reg_faces {
            let faces: Vec<u32> = fset.into_iter().collect();
            let m = faces.len();
            if m < 2 {
                continue;
            }
            let face_idx: BTreeMap<u32, usize> = faces.iter().enumerate().map(|(i, &fi)| (fi, i)).collect();
            let mut dsu = Dsu::new(m);
            for &ei in inc_edges {
                let mut first_local: Option<usize> = None;
                for &fi in &cx.edges3[ei as usize].faces {
                    if let Some(&li) = face_idx.get(&fi) {
                        match first_local {
                            None => first_local = Some(li),
                            Some(f0) => dsu.union(f0, li),
                        }
                    }
                }
            }
            let mut roots = BTreeSet::new();
            for k in 0..m {
                roots.insert(dsu.find(k));
            }
            if roots.len() >= 2 {
                push_pinch(r as usize, cx.vertices[vi].p, roots.len());
            }
        }
    }
}

fn check_pinch_2d_complex(
    c2: &Complex,
    reg_filter: impl Fn(Option<u32>) -> Option<u32>,
    to_world: impl Fn(V2) -> V3,
    on_pinch: &mut impl FnMut(usize, V3, usize),
) {
    #[derive(Clone, Copy)]
    struct OutHe {
        dir: V2,
        k_out: f64,
        left_reg: Option<u32>,
    }

    let cmp_ccw = |a: &OutHe, b: &OutHe| -> std::cmp::Ordering {
        let ha = a.dir[1] > 0.0 || (a.dir[1] == 0.0 && a.dir[0] >= 0.0);
        let hb = b.dir[1] > 0.0 || (b.dir[1] == 0.0 && b.dir[0] >= 0.0);
        if ha != hb {
            return if ha { std::cmp::Ordering::Less } else { std::cmp::Ordering::Greater };
        }
        let cr = cross2(a.dir, b.dir);
        if cr.abs() > 1e-12 {
            if cr > 0.0 {
                std::cmp::Ordering::Less
            } else {
                std::cmp::Ordering::Greater
            }
        } else {
            a.k_out.total_cmp(&b.k_out)
        }
    };

    for (vi, vx) in c2.vertices.iter().enumerate() {
        let mut hes: Vec<OutHe> = Vec::new();
        let mut p2_vert: Option<V2> = None;
        for &ei in &vx.edges {
            let ed = &c2.edges[ei as usize];
            if (ed.is_sheet() || ed.is_imprint()) && ed.left == ed.right {
                continue;
            }
            let c = &c2.curves[ed.curve as usize];
            if ed.v0 as usize == vi {
                if p2_vert.is_none() {
                    p2_vert = Some(c.eval(ed.t0));
                }
                hes.push(OutHe { dir: c.tangent(ed.t0), k_out: c.curvature(ed.t0), left_reg: reg_filter(ed.left) });
            }
            if ed.v1 as usize == vi {
                if p2_vert.is_none() {
                    p2_vert = Some(c.eval(ed.t1));
                }
                hes.push(OutHe {
                    dir: mul2(c.tangent(ed.t1), -1.0),
                    k_out: -c.curvature(ed.t1),
                    left_reg: reg_filter(ed.right),
                });
            }
        }
        if hes.len() < 4 {
            continue;
        }
        hes.sort_by(cmp_ccw);
        let mut runs: Vec<Option<u32>> = Vec::with_capacity(hes.len());
        for h in &hes {
            if runs.last().copied() != Some(h.left_reg) {
                runs.push(h.left_reg);
            }
        }
        if runs.len() > 1 && runs.first() == runs.last() {
            runs.pop();
        }
        let mut counts: BTreeMap<u32, usize> = BTreeMap::new();
        for r in runs.into_iter().flatten() {
            *counts.entry(r).or_insert(0) += 1;
        }
        let xyz = to_world(p2_vert.unwrap_or([vx.p[0], vx.p[1]]));
        for (r, cnt) in counts {
            if cnt >= 2 {
                on_pinch(r as usize, xyz, cnt);
            }
        }
    }
}

// ============================================================================
// 2. GrazingGap
// ============================================================================

fn check_grazing_gaps(ev: &Evaluated, cx: &Complex, opts: &LintOptions, findings: &mut Vec<LintFinding>) {
    let cov = build_size_coverage(ev, cx, opts);
    let nf = cx.facet_count();
    if nf < 2 {
        return;
    }

    let reg_exempt: Vec<bool> = (0..cx.regions.len())
        .map(|ri| cx.regions[ri].kind != RegionKind::Material || cov.region_any[ri] || is_sheet_region(ev, ri))
        .collect();

    let mut facet_verts: Vec<Vec<u32>> = vec![Vec::new(); nf];
    if cx.dim == 2 {
        for (ei, e) in cx.edges.iter().enumerate() {
            let mut vs = vec![e.v0, e.v1];
            vs.sort_unstable();
            vs.dedup();
            facet_verts[ei] = vs;
        }
    } else {
        for e in &cx.edges3 {
            for &fi in &e.faces {
                if (fi as usize) < nf {
                    facet_verts[fi as usize].push(e.v0);
                    facet_verts[fi as usize].push(e.v1);
                }
            }
        }
        for vs in &mut facet_verts {
            vs.sort_unstable();
            vs.dedup();
        }
    }

    let mut facet_covered_by_edge3 = vec![false; nf];
    if cx.dim == 3 {
        for (ei, e) in cx.edges3.iter().enumerate() {
            if cov.edge3_any[ei] {
                for &fi in &e.faces {
                    if (fi as usize) < nf {
                        facet_covered_by_edge3[fi as usize] = true;
                    }
                }
            }
        }
    }

    let mut eligible = vec![false; nf];
    for fi in 0..nf {
        if cx.facet_is_sheet(fi as u32) || cov.facet_any[fi] || facet_covered_by_edge3[fi] {
            continue;
        }
        if facet_verts[fi].iter().any(|&vi| cov.vertex_any[vi as usize]) {
            continue;
        }
        let (s0, s1) = cx.facet_sides(fi as u32);
        let any_mat = [s0, s1].into_iter().flatten().any(|r| cx.regions[r as usize].kind == RegionKind::Material);
        let any_exempt = [s0, s1].into_iter().flatten().any(|r| reg_exempt[r as usize]);
        if any_mat && !any_exempt {
            eligible[fi] = true;
        }
    }

    let boxes: Vec<Bbox3> = (0..nf)
        .map(|fi| if eligible[fi] { Bbox3::from_aabb(&cx.facet_bbox(fi as u32)) } else { Bbox3::EMPTY })
        .collect();
    let bvh = AabbBvh3::build(boxes);
    if bvh.is_empty() {
        return;
    }

    let mut facet_loops_2d: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); nf];
    if cx.dim == 2 {
        for (li, lp) in cx.loops.iter().enumerate() {
            for &(ei, _) in &lp.edges {
                facet_loops_2d[ei as usize].insert(li as u32);
            }
        }
    }
    let mut face_shell_3d: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); nf];
    if cx.dim == 3 {
        if let Some(cx3) = cx.complex3() {
            for (si, sh) in cx3.shells.iter().enumerate() {
                if !sh.is_sheet {
                    for &(fi, _) in &sh.faces {
                        if (fi as usize) < nf {
                            face_shell_3d[fi as usize].insert(si as u32);
                        }
                    }
                }
            }
        }
    }

    let snap_zero = 1e-15 * ev.bounds().diagonal();
    let global_floor = 10.0 * cx.tol;

    // Group worst finding per sorted region-pair / entity-pair to prevent duplicate spam.
    type GapPairKey = (Vec<u32>, Vec<u32>);
    type GapBest = (f64, f64, V3, u32, u32);
    let mut best_per_pair: BTreeMap<GapPairKey, GapBest> = BTreeMap::new();

    for fa in 0..nf as u32 {
        if !eligible[fa as usize] {
            continue;
        }
        let bb_a = cx.facet_bbox(fa);
        let diag_a = bb_a.diagonal();
        if diag_a <= 0.0 {
            continue;
        }
        let pad_a = (1e-6 * diag_a).max(global_floor);
        let mut cands = Vec::new();
        bvh.query_box(&Bbox3::from_aabb(&bb_a), pad_a, |fb| {
            if fb > fa {
                cands.push(fb);
            }
        });
        cands.sort_unstable();

        for fb in cands {
            if share_sorted_u32(&facet_verts[fa as usize], &facet_verts[fb as usize]) {
                continue;
            }
            let bb_b = cx.facet_bbox(fb);
            let diag_b = bb_b.diagonal();
            if diag_b <= 0.0 {
                continue;
            }
            let thresh = (1e-6 * diag_a.min(diag_b)).max(global_floor);
            if aabb_dist_sq(&bb_a, &bb_b) >= thresh * thresh {
                continue;
            }

            let (d, qa, qb) = if cx.dim == 2 {
                let (d2, p2a, p2b) = edge_edge_closest_2d_internal(cx, fa, fb);
                (d2, cx.wv(to3(p2a)), cx.wv(to3(p2b)))
            } else {
                face_face_closest_3d(ev, fa, fb)
            };
            if d <= snap_zero || d >= thresh {
                continue;
            }

            // Exclude opposite parallel walls of a single thin rectangular slab when midpoint lies inside the solid.
            let (sa0, sa1) = cx.facet_sides(fa);
            let (sb0, sb1) = cx.facet_sides(fb);
            let shared_regs: Vec<u32> =
                [sa0, sa1].into_iter().flatten().filter(|r| sb0 == Some(*r) || sb1 == Some(*r)).collect();
            if !shared_regs.is_empty() {
                let mid = mul3(add3(qa, qb), 0.5);
                let mid_in_shared = ev.classify(mid).is_some_and(|r| shared_regs.contains(&r));
                if mid_in_shared && is_same_slab_pair(ev, cx, fa, fb, &facet_loops_2d, &face_shell_3d) {
                    continue;
                }
            }

            let mut regs_a: Vec<u32> = [sa0, sa1].into_iter().flatten().collect();
            let mut regs_b: Vec<u32> = [sb0, sb1].into_iter().flatten().collect();
            regs_a.sort_unstable();
            regs_b.sort_unstable();
            let pair_key = if regs_a <= regs_b { (regs_a, regs_b) } else { (regs_b, regs_a) };
            let mid = mul3(add3(qa, qb), 0.5);
            let entry = best_per_pair.entry(pair_key).or_insert((d, thresh, mid, fa, fb));
            if d < entry.0 {
                *entry = (d, thresh, mid, fa, fb);
            }
        }
    }

    for (_, (d, thresh, xyz, fa, fb)) in best_per_pair {
        let name_a = cx.facet_name(fa).to_string();
        let name_b = cx.facet_name(fb).to_string();
        let mut entities =
            if name_a <= name_b { vec![name_a.clone(), name_b.clone()] } else { vec![name_b.clone(), name_a.clone()] };
        entities.dedup();
        findings.push(LintFinding {
            code: LintCode::GrazingGap,
            severity: LintSeverity::Warning,
            message: format!(
                "non-touching features '{name_a}' and '{name_b}' are separated by a grazing clearance {d:.3e} m (< {thresh:.3e} m)"
            ),
            entities,
            xyz,
            measured: d,
            threshold: thresh,
            suggested_selector: Some(format!("name({name_a}) | name({name_b})")),
            suggested_fix: format!(
                "Snap boundaries flush or widen gap; or add Op::Size / gap cells covering '{name_a}' and '{name_b}'"
            ),
        });
    }
}

fn share_sorted_u32(a: &[u32], b: &[u32]) -> bool {
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Equal => return true,
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
        }
    }
    false
}

fn is_same_slab_pair(
    ev: &Evaluated,
    cx: &Complex,
    fa: u32,
    fb: u32,
    facet_loops_2d: &[BTreeSet<u32>],
    face_shell_3d: &[BTreeSet<u32>],
) -> bool {
    let linear_a = matches!(cx.facet_kind(fa), "line" | "plane");
    let linear_b = matches!(cx.facet_kind(fb), "line" | "plane");
    if !linear_a || !linear_b {
        return false;
    }
    let same_component = if cx.dim == 2 {
        facet_loops_2d[fa as usize].iter().any(|l| facet_loops_2d[fb as usize].contains(l))
    } else {
        face_shell_3d[fa as usize].iter().any(|s| face_shell_3d[fb as usize].contains(s))
    };
    if !same_component {
        return false;
    }
    let pa = cx.facet_prov(fa);
    let pb = cx.facet_prov(fb);
    let same_rect_or_box = pa.iter().any(|a| {
        pb.iter().any(|b| {
            a.feature == b.feature
                && a.instance == b.instance
                && ev
                    .list
                    .feature(a.feature)
                    .is_some_and(|f| matches!(f.op, Op::Rect { .. } | Op::Box { .. } | Op::Extrude { .. }))
        })
    });
    if !same_rect_or_box {
        return false;
    }
    let na = cx.facet_normals(fa);
    let nb = cx.facet_normals(fb);
    if let (Some(&u), Some(&v)) = (na.first(), nb.first()) {
        dot3(u, v) < -0.999
    } else {
        false
    }
}

// ============================================================================
// 3. ThinSliver
// ============================================================================

fn check_thin_slivers(ev: &Evaluated, cx: &Complex, findings: &mut Vec<LintFinding>) {
    if cx.dim == 2 {
        for (ri, r) in cx.regions.iter().enumerate() {
            if r.kind != RegionKind::Material || r.measure <= 0.0 || is_sheet_region(ev, ri) {
                continue;
            }
            let mut per = 0.0;
            let mut longest = 0.0f64;
            let mut all_lines = true;
            let mut edge_ids = Vec::new();
            for &li in &r.loops {
                for &(ei, _) in &cx.loops[li as usize].edges {
                    let ed = &cx.edges[ei as usize];
                    per += ed.length;
                    longest = longest.max(ed.length);
                    if !matches!(cx.curves[ed.curve as usize], crate::curve::Curve::Line { .. }) {
                        all_lines = false;
                    }
                    edge_ids.push(ei);
                }
            }
            if per <= 0.0 || longest <= 0.0 {
                continue;
            }
            let compactness = 4.0 * PI * r.measure / (per * per);
            let alt_ratio = (2.0 * r.measure / longest) / longest;
            if compactness < 1e-4 && alt_ratio < 1e-3 && !(all_lines && is_clean_rect_2d_region(cx, ri, &edge_ids)) {
                findings.push(LintFinding {
                    code: LintCode::ThinSliver,
                    severity: LintSeverity::Warning,
                    message: format!(
                        "region '{}' is a geometric sliver (compactness={compactness:.3e}, alt/longest={alt_ratio:.3e})",
                        r.name
                    ),
                    entities: vec![r.name.clone()],
                    xyz: r.bbox.center(),
                    measured: compactness,
                    threshold: 1e-4,
                    suggested_selector: Some(format!("region({})", r.name)),
                    suggested_fix: "Eliminate the acute wedge/cusp or snap nearly collinear edges".to_string(),
                });
            } else if !(all_lines && is_clean_rect_2d_region(cx, ri, &edge_ids)) {
                // Check for acute straight-edge boundary wedge/cusp attached to a larger 2D region.
                'cusp2d: for &li in &r.loops {
                    let lp = &cx.loops[li as usize];
                    let m = lp.edges.len();
                    if m < 3 {
                        continue;
                    }
                    for k in 0..m {
                        let (ea, fwda) = lp.edges[k];
                        let (eb, fwdb) = lp.edges[(k + 1) % m];
                        let ed_a = &cx.edges[ea as usize];
                        let ed_b = &cx.edges[eb as usize];
                        let ca = &cx.curves[ed_a.curve as usize];
                        let cb = &cx.curves[ed_b.curve as usize];
                        if !matches!(ca, crate::curve::Curve::Line { .. })
                            || !matches!(cb, crate::curve::Curve::Line { .. })
                        {
                            continue;
                        }
                        let a2 = ca.eval(if fwda { ed_a.t0 } else { ed_a.t1 });
                        let b2 = ca.eval(if fwda { ed_a.t1 } else { ed_a.t0 });
                        let c2 = cb.eval(if fwdb { ed_b.t1 } else { ed_b.t0 });
                        let a = cx.wv(to3(a2));
                        let b = cx.wv(to3(b2));
                        let c = cx.wv(to3(c2));
                        if let Some((compactness, alt_ratio)) = sliver_wedge_metrics(a, b, c) {
                            findings.push(LintFinding {
                                code: LintCode::ThinSliver,
                                severity: LintSeverity::Warning,
                                message: format!(
                                    "region '{}' has an acute boundary wedge/cusp (compactness={compactness:.3e}, alt/longest={alt_ratio:.3e})",
                                    r.name
                                ),
                                entities: vec![r.name.clone()],
                                xyz: b,
                                measured: compactness,
                                threshold: 1e-4,
                                suggested_selector: Some(format!("region({})", r.name)),
                                suggested_fix: "Eliminate the acute wedge/cusp or trim the sharp corner".to_string(),
                            });
                            break 'cusp2d;
                        }
                    }
                }
            }
        }
        return;
    }

    let nf = cx.faces.len();
    let mut face_edges: Vec<Vec<u32>> = vec![Vec::new(); nf];
    for (ei, e) in cx.edges3.iter().enumerate() {
        for &fi in &e.faces {
            if (fi as usize) < nf {
                face_edges[fi as usize].push(ei as u32);
            }
        }
    }

    let mut flagged_faces: BTreeSet<u32> = BTreeSet::new();
    let mut clean_rect_faces = vec![false; nf];

    for (fi, f) in cx.faces.iter().enumerate() {
        if f.is_sheet() || f.area <= 0.0 {
            continue;
        }
        let has_mat = [f.first, f.second]
            .into_iter()
            .flatten()
            .any(|r| cx.regions.get(r as usize).is_some_and(|rg| rg.kind == RegionKind::Material));
        if !has_mat {
            continue;
        }
        let edges = &face_edges[fi];
        if edges.is_empty() {
            continue;
        }
        let is_rect = is_clean_rect_3d_face(ev, cx, fi as u32, edges);
        clean_rect_faces[fi] = is_rect;
        if is_rect {
            continue;
        }
        let per: f64 = edges.iter().map(|&ei| cx.edges3[ei as usize].length).sum();
        let longest: f64 = edges.iter().map(|&ei| cx.edges3[ei as usize].length).fold(0.0, f64::max);
        if per <= 0.0 || longest <= 0.0 {
            continue;
        }
        let compactness = 4.0 * PI * f.area / (per * per);
        let alt_ratio = (2.0 * f.area / longest) / longest;
        if compactness < 1e-4 && alt_ratio < 1e-3 {
            flagged_faces.insert(fi as u32);
            findings.push(LintFinding {
                code: LintCode::ThinSliver,
                severity: LintSeverity::Warning,
                message: format!(
                    "face '{}' is a geometric sliver (compactness={compactness:.3e}, alt/longest={alt_ratio:.3e})",
                    f.name
                ),
                entities: vec![f.name.clone()],
                xyz: f.bbox.center(),
                measured: compactness,
                threshold: 1e-4,
                suggested_selector: Some(format!("name({})", f.name)),
                suggested_fix: "Eliminate the narrow wedge/cusp or adjust Boolean alignment".to_string(),
            });
        }
    }

    // Check exact straight-edge boundary cusps on 3D planar faces (without flagging CDT discretization chords on curved faces).
    if let Some(cx3) = cx.complex3() {
        for l3 in &cx3.loops3 {
            let fi = l3.face.0;
            if (fi as usize) >= nf
                || clean_rect_faces[fi as usize]
                || flagged_faces.contains(&fi)
                || cx.facet_kind(fi) != "plane"
                || l3.edges.len() < 3
            {
                continue;
            }
            let f = &cx.faces[fi as usize];
            if f.is_sheet() {
                continue;
            }
            let has_mat = [f.first, f.second]
                .into_iter()
                .flatten()
                .any(|r| cx.regions.get(r as usize).is_some_and(|rg| rg.kind == RegionKind::Material));
            if !has_mat {
                continue;
            }
            let m = l3.edges.len();
            for k in 0..m {
                let (ca, fwda) = l3.edges[k];
                let (cb, fwdb) = l3.edges[(k + 1) % m];
                if !is_straight_crease3(ev, cx, cx3, ca.0) || !is_straight_crease3(ev, cx, cx3, cb.0) {
                    continue;
                }
                let (a0, a1) = crease3_endpoints(ev, cx3, ca.0, fwda);
                let (_, c1) = crease3_endpoints(ev, cx3, cb.0, fwdb);
                if let Some((compactness, alt_ratio)) = sliver_wedge_metrics(a0, a1, c1) {
                    flagged_faces.insert(fi);
                    findings.push(LintFinding {
                        code: LintCode::ThinSliver,
                        severity: LintSeverity::Warning,
                        message: format!(
                            "face '{}' has an acute boundary wedge/cusp (compactness={compactness:.3e}, alt/longest={alt_ratio:.3e})",
                            f.name
                        ),
                        entities: vec![f.name.clone()],
                        xyz: a1,
                        measured: compactness,
                        threshold: 1e-4,
                        suggested_selector: Some(format!("name({})", f.name)),
                        suggested_fix: "Eliminate the acute wedge/cusp or trim the sharp corner".to_string(),
                    });
                    break;
                }
            }
        }
    }
}

fn is_straight_crease3(_ev: &Evaluated, cx: &Complex, cx3: &crate::complex::Complex3, ei: u32) -> bool {
    if let Some(cr) = cx3.crease(ei) {
        match cr {
            crate::curve3::CreaseGeom::Analytic { curve, .. } => curve.kind_name() == "line",
            crate::curve3::CreaseGeom::Polyline(pts) => pts.len() == 2,
            crate::curve3::CreaseGeom::TransversePair { .. } => false,
        }
    } else if let Some(ed) = cx.edges3.get(ei as usize) {
        match ed.geom {
            crate::complex::EdgeGeom::Segment { .. } | crate::complex::EdgeGeom::Vertical { .. } => true,
            crate::complex::EdgeGeom::Circle { .. } => false,
            crate::complex::EdgeGeom::Horizontal { edge, .. } => {
                cx.stack.as_ref().and_then(|st| st.overlay.edges.get(edge as usize)).is_some_and(|oe| {
                    matches!(
                        cx.stack.as_ref().unwrap().overlay.curves[oe.curve as usize],
                        crate::curve::Curve::Line { .. }
                    )
                })
            }
        }
    } else {
        false
    }
}

fn crease3_endpoints(ev: &Evaluated, _cx3: &crate::complex::Complex3, ei: u32, fwd: bool) -> (V3, V3) {
    let p0 = ev.edge3_eval(ei, 0.0);
    let p1 = ev.edge3_eval(ei, 1.0);
    if fwd {
        (p0, p1)
    } else {
        (p1, p0)
    }
}

fn sliver_wedge_metrics(a: V3, b: V3, c: V3) -> Option<(f64, f64)> {
    let u = sub3(a, b);
    let v = sub3(c, b);
    let lu = norm3(u);
    let lv = norm3(v);
    if lu <= 0.0 || lv <= 0.0 {
        return None;
    }
    if dot3(u, v) <= 0.999 * lu * lv {
        return None;
    }
    let lc = norm3(sub3(c, a));
    let p = lu + lv + lc;
    let longest = lu.max(lv).max(lc);
    let area = 0.5 * norm3(cross3(u, v));
    if area <= 0.0 || p <= 0.0 || longest <= 0.0 {
        return None;
    }
    let compactness = 4.0 * PI * area / (p * p);
    let alt_ratio = (2.0 * area / longest) / longest;
    if compactness < 1e-4 && alt_ratio < 1e-3 {
        Some((compactness, alt_ratio))
    } else {
        None
    }
}

fn is_clean_rect_2d_region(cx: &Complex, ri: usize, edges: &[u32]) -> bool {
    let r = &cx.regions[ri];
    if r.loops.len() != 1 || edges.len() < 4 {
        return false;
    }
    let lp = &cx.loops[r.loops[0] as usize];
    let mut longest_dir = [1.0, 0.0];
    let mut max_len = 0.0f64;
    for &(ei, _) in &lp.edges {
        let ed = &cx.edges[ei as usize];
        if !matches!(cx.curves[ed.curve as usize], crate::curve::Curve::Line { .. }) {
            return false;
        }
        if ed.length > max_len {
            max_len = ed.length;
            longest_dir = cx.curves[ed.curve as usize].tangent(ed.t0);
        }
    }
    let perp_dir = perp(longest_dir);
    let (mut u_lo, mut u_hi, mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    let m = lp.edges.len();
    for k in 0..m {
        let (ea, fwd_a) = lp.edges[k];
        let (eb, fwd_b) = lp.edges[(k + 1) % m];
        let ed_a = &cx.edges[ea as usize];
        let ed_b = &cx.edges[eb as usize];
        let p = cx.curves[ed_a.curve as usize].eval(if fwd_a { ed_a.t1 } else { ed_a.t0 });
        let u = dot2(p, longest_dir);
        let v = dot2(p, perp_dir);
        u_lo = u_lo.min(u);
        u_hi = u_hi.max(u);
        v_lo = v_lo.min(v);
        v_hi = v_hi.max(v);

        let ta = mul2(cx.curves[ed_a.curve as usize].tangent(ed_a.t0), if fwd_a { 1.0 } else { -1.0 });
        let tb = mul2(cx.curves[ed_b.curve as usize].tangent(ed_b.t0), if fwd_b { 1.0 } else { -1.0 });
        let c = dot2(ta, tb).abs();
        if c > 0.1 && (1.0 - c) > 0.05 {
            return false;
        }
    }
    let obb_area = (u_hi - u_lo) * (v_hi - v_lo);
    obb_area > 0.0 && (r.measure / obb_area) > 0.90
}

fn is_clean_rect_3d_face(ev: &Evaluated, cx: &Complex, fi: u32, edges: &[u32]) -> bool {
    if cx.facet_kind(fi) != "plane" || edges.len() < 4 {
        return false;
    }
    let f = &cx.faces[fi as usize];
    let mut dirs: Vec<V3> = Vec::with_capacity(edges.len());
    let mut longest_dir = [1.0, 0.0, 0.0];
    let mut max_len = 0.0f64;
    let mut pts: Vec<V3> = Vec::with_capacity(edges.len());
    for &ei in edges {
        let e = &cx.edges3[ei as usize];
        let pa = ev.edge3_eval(ei, 0.0);
        let pb = ev.edge3_eval(ei, 1.0);
        let d = sub3(pb, pa);
        let l = norm3(d);
        if l <= 0.0 {
            return false;
        }
        let du = mul3(d, 1.0 / l);
        if let crate::complex::EdgeGeom::Horizontal { edge: oe, .. } = e.geom {
            if let Some(st) = &cx.stack {
                if !matches!(
                    st.overlay.curves[st.overlay.edges[oe as usize].curve as usize],
                    crate::curve::Curve::Line { .. }
                ) {
                    return false;
                }
            }
        } else if matches!(e.geom, crate::complex::EdgeGeom::Circle { .. }) {
            return false;
        }
        if let Some(crate::curve3::CreaseGeom::Analytic { curve, .. }) = cx.complex3().and_then(|c| c.crease(ei)) {
            if curve.kind_name() != "line" {
                return false;
            }
        }
        if l > max_len {
            max_len = l;
            longest_dir = du;
        }
        dirs.push(du);
        pts.push(pa);
        pts.push(pb);
    }
    let n = cx.facet_normals(fi).into_iter().next().unwrap_or([0.0, 0.0, 1.0]);
    let u = unit3(sub3(longest_dir, mul3(n, dot3(longest_dir, n))));
    let v = cross3(n, u);
    if norm3(u) < 0.5 || norm3(v) < 0.5 {
        return false;
    }
    for &d in &dirs {
        let cu = dot3(d, u).abs();
        let cv = dot3(d, v).abs();
        if cu > 0.1 && cv > 0.1 {
            return false;
        }
    }
    let (mut u_lo, mut u_hi, mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for p in pts {
        let pu = dot3(p, u);
        let pv = dot3(p, v);
        u_lo = u_lo.min(pu);
        u_hi = u_hi.max(pu);
        v_lo = v_lo.min(pv);
        v_hi = v_hi.max(pv);
    }
    let obb_area = (u_hi - u_lo) * (v_hi - v_lo);
    obb_area > 0.0 && (f.area / obb_area) > 0.90
}

// ============================================================================
// 4. ExtremeAspect
// ============================================================================

fn check_extreme_aspect(ev: &Evaluated, cx: &Complex, opts: &LintOptions, findings: &mut Vec<LintFinding>) {
    let cov = build_size_coverage(ev, cx, opts);
    for (ri, r) in cx.regions.iter().enumerate() {
        if r.kind != RegionKind::Material || r.measure <= 0.0 || is_sheet_region(ev, ri) || cov.region_aspect[ri] {
            continue;
        }
        let (min_d, max_d) = if cx.dim == 2 {
            let dx = (r.bbox.hi[0] - r.bbox.lo[0]).abs();
            let dz = (r.bbox.hi[2] - r.bbox.lo[2]).abs();
            (dx.min(dz), dx.max(dz))
        } else {
            let dx = (r.bbox.hi[0] - r.bbox.lo[0]).abs();
            let dy = (r.bbox.hi[1] - r.bbox.lo[1]).abs();
            let dz = (r.bbox.hi[2] - r.bbox.lo[2]).abs();
            (dx.min(dy).min(dz), dx.max(dy).max(dz))
        };
        if min_d <= 0.0 {
            continue;
        }
        let aspect = max_d / min_d;
        if aspect > 200.0 {
            findings.push(LintFinding {
                code: LintCode::ExtremeAspect,
                severity: LintSeverity::Warning,
                message: format!(
                    "region '{}' has extreme bounding-box aspect ratio {aspect:.1}:1 (> 200:1) without Op::Size",
                    r.name
                ),
                entities: vec![r.name.clone()],
                xyz: r.bbox.center(),
                measured: aspect,
                threshold: 200.0,
                suggested_selector: Some(format!("region({})", r.name)),
                suggested_fix: format!(
                    "Add Op::Size with min_layers >= 2 or h <= {:.3e} on region({})",
                    min_d * 0.5,
                    r.name
                ),
            });
        }
    }
}

// ============================================================================
// 5. SilentOverlayClip
// ============================================================================

fn eval_overlay_input_alone(ev: &Evaluated, r_def: &RegionDef) -> Option<(f64, Aabb, usize)> {
    let ov_pos = ev.list.features.iter().position(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. }))?;
    let mut sub =
        FeatureList { format: ev.list.format, dim: ev.list.dim, params: ev.list.params.clone(), features: Vec::new() };
    for f in &ev.list.features[..ov_pos] {
        if !matches!(f.op, Op::Sheet { .. } | Op::Size { .. } | Op::Tag { .. } | Op::Periodic { .. }) {
            sub.features.push(f.clone());
        }
    }
    let ov_feat = &ev.list.features[ov_pos];
    let mut solo_ov = ov_feat.clone();
    solo_ov.op = Op::Overlay {
        regions: vec![RegionDef {
            name: r_def.name.clone(),
            input: r_def.input,
            kind: RegionKind::Material,
            pinned_id: None,
        }],
        pins: Vec::new(),
        naming: NameScheme::Feature,
    };
    sub.features.push(solo_ov);
    let solo_ev = Evaluator::new().eval_with_assets(&sub, Tier::Complex, &ev.plc_assets).ok()?;
    let solo_cx = solo_ev.complex.as_ref()?;
    let total_m: f64 = solo_cx.regions.iter().map(|r| r.measure).sum();
    let total_bb = solo_cx.regions.iter().fold(Aabb::EMPTY, |a, r| a.union(&r.bbox));
    let n_comp = if solo_cx.regions.is_empty() { 0 } else { count_region_outer_components(&solo_ev, solo_cx, 0) };
    Some((total_m, total_bb, n_comp))
}

fn check_silent_overlay_clip(ev: &Evaluated, cx: &Complex, findings: &mut Vec<LintFinding>) {
    let Some(ov_feat) = ev.list.features.iter().find(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) else {
        return;
    };
    let Op::Overlay { regions, .. } = &ov_feat.op else {
        return;
    };

    for (k, r_def) in regions.iter().enumerate() {
        if matches!(r_def.kind, RegionKind::Hole | RegionKind::Void | RegionKind::Pml) {
            continue;
        }
        let phys_idx = cx.regions.iter().position(|r| r.name == r_def.name && r.parent.is_none());
        let eval_measure: f64 = if let Some(pi) = phys_idx {
            cx.regions[pi].measure
                + cx.regions
                    .iter()
                    .filter(|r| r.kind == RegionKind::Pml && r.parent == Some(pi as u32))
                    .map(|r| r.measure)
                    .sum::<f64>()
        } else {
            0.0
        };
        let eval_bb = phys_idx.map_or(Aabb::EMPTY, |pi| cx.regions[pi].bbox);

        if eval_measure <= 0.0 {
            let solo = eval_overlay_input_alone(ev, r_def);
            let (unclipped_m, unclipped_bb) = solo.map_or((0.0, Aabb::EMPTY), |(m, b, _)| (m, b));
            let xyz = if !unclipped_bb.is_empty() {
                unclipped_bb.center()
            } else if !eval_bb.is_empty() {
                eval_bb.center()
            } else {
                [0.0; 3]
            };
            findings.push(LintFinding {
                code: LintCode::SilentOverlayClip,
                severity: LintSeverity::Error,
                message: format!(
                    "Overlay region '{}' evaluates to 0 measure (100% eclipsed by later regions or empty input)",
                    r_def.name
                ),
                entities: vec![r_def.name.clone()],
                xyz,
                measured: 0.0,
                threshold: 0.01 * unclipped_m,
                suggested_selector: None,
                suggested_fix: format!(
                    "Reorder '{}' later in Overlay or subtract overlapping regions explicitly",
                    r_def.name
                ),
            });
        } else if k + 1 < regions.len() {
            if let Some((unclipped_m, unclipped_bb, _)) = eval_overlay_input_alone(ev, r_def) {
                if unclipped_m > 0.0 && eval_measure < 0.01 * unclipped_m {
                    let xyz = if !eval_bb.is_empty() { eval_bb.center() } else { unclipped_bb.center() };
                    findings.push(LintFinding {
                        code: LintCode::SilentOverlayClip,
                        severity: LintSeverity::Warning,
                        message: format!(
                            "Overlay region '{}' retains only {:.3}% of its unclipped measure ({eval_measure:.3e} / {unclipped_m:.3e})",
                            r_def.name,
                            100.0 * eval_measure / unclipped_m
                        ),
                        entities: vec![r_def.name.clone()],
                        xyz,
                        measured: eval_measure,
                        threshold: 0.01 * unclipped_m,
                        suggested_selector: Some(format!("region({})", r_def.name)),
                        suggested_fix: format!(
                            "Move '{}' after clipping regions in Overlay or verify intentional overlap",
                            r_def.name
                        ),
                    });
                }
            }
        }
    }
}

// ============================================================================
// 6. DisconnectedRegion
// ============================================================================

#[derive(Default)]
struct AstFlags {
    has_pattern: bool,
    has_polygons: bool,
    has_union: bool,
}

fn collect_ast_flags(ev: &Evaluated, root: FeatureId, flags: &mut AstFlags, visited: &mut BTreeSet<FeatureId>) {
    if !visited.insert(root) {
        return;
    }
    let Some(f) = ev.list.feature(root) else {
        return;
    };
    match &f.op {
        Op::Pattern { .. } => flags.has_pattern = true,
        Op::Polygons { .. } => flags.has_polygons = true,
        Op::Union { .. } => flags.has_union = true,
        _ => {}
    }
    for child in f.op.inputs() {
        collect_ast_flags(ev, child, flags, visited);
    }
}

type FaceCarrier2d<'a> = (&'a Complex, usize, Option<(V3, V3, V3)>);

fn face_carrier_2d<'a>(cx: &'a Complex, f: &crate::complex::Face) -> Option<FaceCarrier2d<'a>> {
    match f.geom {
        FaceGeom::Planar { plane, cell } => {
            let pd = &cx.planar[plane as usize];
            Some((&pd.cx, cell as usize, Some((pd.o, pd.u, pd.v))))
        }
        FaceGeom::Cap { cell, .. } => {
            let st = cx.stack.as_ref()?;
            Some((&st.overlay, cell as usize, None))
        }
        FaceGeom::Lateral { .. } | FaceGeom::Quadric(_) => None,
    }
}

fn cap_or_planar_outer_loops(c2: &Complex, cell: usize) -> Vec<(u32, f64, Vec<u32>)> {
    let Some(reg) = c2.regions.get(cell) else {
        return Vec::new();
    };
    let mut outers: Vec<(u32, f64, Vec<u32>)> = Vec::new();
    let mut outer_idx: BTreeMap<u32, usize> = BTreeMap::new();
    for &li in &reg.loops {
        let lp = &c2.loops[li as usize];
        if lp.area > 0.0 {
            let idx = outers.len();
            outer_idx.insert(li, idx);
            outers.push((li, lp.area, vec![li]));
        }
    }
    for &li in &reg.loops {
        let lp = &c2.loops[li as usize];
        if lp.area <= 0.0 {
            if let Some(oi) = lp.outer.and_then(|o| outer_idx.get(&o).copied()) {
                outers[oi].1 += lp.area;
                outers[oi].2.push(li);
            }
        }
    }
    outers
}

fn count_region_outer_components(ev: &Evaluated, cx: &Complex, ri: usize) -> usize {
    if cx.dim == 2 {
        return cx.regions[ri].loops.iter().filter(|&&li| cx.loops[li as usize].area > 0.0).count();
    }
    let Some(cx3) = cx.complex3() else {
        return 1;
    };
    let Some(r3) = cx3.regions.get(ri) else {
        return 1;
    };
    let r = &cx.regions[ri];
    let eps = 1e-12 * r.measure.max(1e-300);

    if let Some(plc) = &cx3.tagged_plc {
        let mut reg_tris: Vec<(usize, f64)> = Vec::new();
        for (ti, t) in plc.tris.iter().enumerate() {
            if t.is_sheet && t.region_pos == t.region_neg {
                continue;
            }
            if t.region_neg == Some(ri as u32) {
                reg_tris.push((ti, 1.0));
            } else if t.region_pos == Some(ri as u32) {
                reg_tris.push((ti, -1.0));
            }
        }
        if reg_tris.is_empty() {
            return 0;
        }
        let mut edge_links: Vec<((u32, u32), usize)> = Vec::with_capacity(3 * reg_tris.len());
        for (local_i, &(ti, _)) in reg_tris.iter().enumerate() {
            let t = &plc.tris[ti];
            for k in 0..3 {
                let a = t.v[k];
                let b = t.v[(k + 1) % 3];
                edge_links.push((if a < b { (a, b) } else { (b, a) }, local_i));
            }
        }
        edge_links.sort_unstable();
        let mut dsu = Dsu::new(reg_tris.len());
        for w in edge_links.windows(2) {
            if w[0].0 == w[1].0 {
                dsu.union(w[0].1, w[1].1);
            }
        }
        let o = r.bbox.center();
        let mut comp_vols: BTreeMap<usize, f64> = BTreeMap::new();
        for (local_i, &(ti, s)) in reg_tris.iter().enumerate() {
            let t = &plc.tris[ti];
            let p0 = plc.verts[t.v[0] as usize];
            let p1 = plc.verts[t.v[1] as usize];
            let p2 = plc.verts[t.v[2] as usize];
            let v = s * dot3(sub3(p0, o), cross3(sub3(p1, o), sub3(p2, o))) / 6.0;
            *comp_vols.entry(dsu.find(local_i)).or_insert(0.0) += v;
        }
        return comp_vols.into_values().filter(|&v| v > eps).count();
    }

    // Check whether any volumetric face of `ri` is a multi-outer-loop Cap/Planar 2D cell.
    let vol_shells: Vec<u32> = r3.shells.iter().copied().filter(|&sid| !cx3.shells[sid as usize].is_sheet).collect();
    let has_multi_loop_face = vol_shells.iter().any(|&sid| {
        cx3.shells[sid as usize].faces.iter().any(|&(fi, _)| {
            face_carrier_2d(cx, &cx.faces[fi as usize])
                .is_some_and(|(c2, cell, _)| cap_or_planar_outer_loops(c2, cell).len() >= 2)
        })
    });
    if vol_shells.len() <= 1 && !has_multi_loop_face {
        return vol_shells.len();
    }

    let ov = cx.stack.as_ref().map(|s| &s.overlay);
    let p0 = cx.iv(r.bbox.center());

    if !has_multi_loop_face {
        let mut n_pos = 0usize;
        for &sid in &vol_shells {
            let sh = &cx3.shells[sid as usize];
            let mut vol_flux = 0.0f64;
            for &(fi, fwd) in &sh.faces {
                let f = &cx.faces[fi as usize];
                let s = if fwd { 1.0 } else { -1.0 };
                let dv = match f.geom {
                    FaceGeom::Planar { plane, .. } => {
                        let pd = &cx.planar[plane as usize];
                        (pd.d - dot3(pd.n, p0)) * f.area / 3.0
                    }
                    FaceGeom::Lateral { edge, z0, z1 } => {
                        let ov = ov.expect("stack");
                        let e = &ov.edges[edge as usize];
                        let c = &ov.curves[e.curve as usize];
                        (z1 - z0) * c.green(e.t0, e.t1, [p0[0], p0[1]]) / 3.0
                    }
                    FaceGeom::Cap { z, .. } => (z - p0[2]) * f.area / 3.0,
                    FaceGeom::Quadric(b) => b.volume_flux(p0),
                };
                vol_flux += s * dv;
            }
            if vol_flux > eps {
                n_pos += 1;
            }
        }
        return n_pos;
    }

    // Split multi-outer-loop Cap/Planar faces into per-outer-loop subfaces and merge via shared Edge3.
    struct MultiFace<'a> {
        c2: &'a Complex,
        frame: Option<(V3, V3, V3)>,
        loop_groups: Vec<Vec<u32>>,
        base_sub: usize,
    }
    let mut sub_flux: Vec<f64> = Vec::new();
    let mut face_single_sub: BTreeMap<u32, usize> = BTreeMap::new();
    let mut face_multi: BTreeMap<u32, MultiFace<'_>> = BTreeMap::new();

    for &sid in &vol_shells {
        for &(fi, fwd) in &cx3.shells[sid as usize].faces {
            let f = &cx.faces[fi as usize];
            let s = if fwd { 1.0 } else { -1.0 };
            if let Some((c2, cell, frame)) = face_carrier_2d(cx, f) {
                let outers = cap_or_planar_outer_loops(c2, cell);
                if outers.len() >= 2 {
                    let base_sub = sub_flux.len();
                    let factor = match f.geom {
                        FaceGeom::Planar { plane, .. } => {
                            let pd = &cx.planar[plane as usize];
                            (pd.d - dot3(pd.n, p0)) / 3.0
                        }
                        FaceGeom::Cap { z, .. } => (z - p0[2]) / 3.0,
                        _ => 0.0,
                    };
                    let mut groups = Vec::with_capacity(outers.len());
                    for (_, area_k, loop_ids) in outers {
                        sub_flux.push(s * factor * area_k);
                        groups.push(loop_ids);
                    }
                    face_multi.insert(fi, MultiFace { c2, frame, loop_groups: groups, base_sub });
                    continue;
                }
            }
            let dv = match f.geom {
                FaceGeom::Planar { plane, .. } => {
                    let pd = &cx.planar[plane as usize];
                    (pd.d - dot3(pd.n, p0)) * f.area / 3.0
                }
                FaceGeom::Lateral { edge, z0, z1 } => {
                    let ov = ov.expect("stack");
                    let e = &ov.edges[edge as usize];
                    let c = &ov.curves[e.curve as usize];
                    (z1 - z0) * c.green(e.t0, e.t1, [p0[0], p0[1]]) / 3.0
                }
                FaceGeom::Cap { z, .. } => (z - p0[2]) * f.area / 3.0,
                FaceGeom::Quadric(b) => b.volume_flux(p0),
            };
            let idx = sub_flux.len();
            sub_flux.push(s * dv);
            face_single_sub.insert(fi, idx);
        }
    }

    let mut dsu = Dsu::new(sub_flux.len());
    for (ei, e) in cx.edges3.iter().enumerate() {
        let mut incident_subs: Vec<usize> = Vec::new();
        let mut mid_iv: Option<V3> = None;
        for &fi in &e.faces {
            if let Some(&sub_id) = face_single_sub.get(&fi) {
                incident_subs.push(sub_id);
            } else if let Some(mf) = face_multi.get(&fi) {
                let p_iv = *mid_iv.get_or_insert_with(|| cx.iv(ev.edge3_eval(ei as u32, 0.5)));
                let q2 = match mf.frame {
                    Some((o, u, v)) => {
                        let d = sub3(p_iv, o);
                        [dot3(d, u), dot3(d, v)]
                    }
                    None => [p_iv[0], p_iv[1]],
                };
                let mut best = (f64::INFINITY, 0usize);
                for (gi, loop_ids) in mf.loop_groups.iter().enumerate() {
                    for &li in loop_ids {
                        for &(e2, _) in &mf.c2.loops[li as usize].edges {
                            let proj = mf.c2.project_edge(e2, q2);
                            let d2 = dist2(q2, proj);
                            if d2 < best.0 {
                                best = (d2, gi);
                            }
                        }
                    }
                }
                incident_subs.push(mf.base_sub + best.1);
            }
        }
        if incident_subs.len() >= 2 {
            let first_sub = incident_subs[0];
            for &other in &incident_subs[1..] {
                dsu.union(first_sub, other);
            }
        }
    }

    let mut comp_vols: BTreeMap<usize, f64> = BTreeMap::new();
    for (i, &v) in sub_flux.iter().enumerate() {
        *comp_vols.entry(dsu.find(i)).or_insert(0.0) += v;
    }
    comp_vols.into_values().filter(|&v| v > eps).count()
}

fn check_disconnected_regions(ev: &Evaluated, cx: &Complex, findings: &mut Vec<LintFinding>) {
    let overlay_defs: BTreeMap<&str, &RegionDef> = ev
        .list
        .features
        .iter()
        .find(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. }))
        .and_then(|f| match &f.op {
            Op::Overlay { regions, .. } => Some(regions.iter().map(|r| (r.name.as_str(), r)).collect()),
            _ => None,
        })
        .unwrap_or_default();

    for (ri, r) in cx.regions.iter().enumerate() {
        if r.kind != RegionKind::Material || r.measure <= 0.0 || is_sheet_region(ev, ri) {
            continue;
        }
        let n_outer = count_region_outer_components(ev, cx, ri);
        if n_outer < 2 {
            continue;
        }
        let mut flags = AstFlags::default();
        let mut visited = BTreeSet::new();
        collect_ast_flags(ev, r.feature, &mut flags, &mut visited);
        if flags.has_pattern || flags.has_polygons {
            continue;
        }
        if flags.has_union {
            if let Some(r_def) = overlay_defs.get(r.name.as_str()) {
                if let Some((_, _, n_unclipped)) = eval_overlay_input_alone(ev, r_def) {
                    if n_unclipped >= 2 {
                        continue;
                    }
                }
            } else {
                continue;
            }
        }
        findings.push(LintFinding {
            code: LintCode::DisconnectedRegion,
            severity: LintSeverity::Warning,
            message: format!(
                "region '{}' is split into {n_outer} disconnected components without Op::Pattern/Op::Polygons",
                r.name
            ),
            entities: vec![r.name.clone()],
            xyz: r.bbox.center(),
            measured: n_outer as f64,
            threshold: 1.0,
            suggested_selector: Some(format!("region({})", r.name)),
            suggested_fix: format!(
                "Split '{}' into separate named Overlay regions or inspect unexpected clipping/Difference",
                r.name
            ),
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::{Evaluator, Tier};
    use crate::model::{Axis, FeatureList, Model, PmlCoordKind, TStep};
    use crate::select::Selector;
    use std::path::PathBuf;

    #[test]
    fn golden_models_have_zero_false_positives() {
        let golden_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("golden");
        let mut paths: Vec<PathBuf> = std::fs::read_dir(&golden_dir)
            .unwrap()
            .filter_map(|e| {
                let p = e.ok()?.path();
                let name = p.file_name()?.to_string_lossy().to_string();
                if name.ends_with(".json") && !name.ends_with(".expected.json") {
                    Some(p)
                } else {
                    None
                }
            })
            .collect();
        paths.sort();
        assert!(paths.len() >= 29, "expected >= 29 golden fixtures, found {}", paths.len());

        let mut evaluator = Evaluator::new();
        for path in paths {
            let name = path.file_name().unwrap().to_string_lossy().to_string();
            let text = std::fs::read_to_string(&path).unwrap();
            let list: FeatureList = serde_json::from_str(&text).unwrap();
            let ev = evaluator.eval(&list, Tier::Complex).unwrap_or_else(|e| panic!("{name}: {e}"));
            let report = lint_evaluated(&ev, &LintOptions::default());
            assert!(
                report.is_clean(),
                "{name}: unexpected lint findings:\n{}",
                report.critique_text().unwrap_or_default()
            );
            assert!(report.critique_text().is_none());
        }
    }

    #[test]
    fn canonical_cqed_photonics_and_mems_have_zero_false_positives() {
        // 1. Canonical cQED: 2 um CPW gap on 10 mm x 10 mm chip with 100 nm Josephson lead junction & sheet trace
        let mut mcq = Model::new_3d();
        let die = mcq.box_("si", (-5e-3, -5e-3, -500e-6), (5e-3, 5e-3, 0.0));
        let vac = mcq.box_("vac", (-5e-3, -5e-3, 0.0), (5e-3, 5e-3, 1e-3));
        // Left & right CPW ground planes separated from center 10 um trace by 2 um gaps (sheet conductors on z=0)
        let center = mcq.rect("cpw_center", (-5e-6, -2e-3), (5e-6, 2e-3));
        let gnd_l = mcq.rect("gnd_l", (-500e-6, -2e-3), (-7e-6, 2e-3));
        let gnd_r = mcq.rect("gnd_r", (7e-6, -2e-3), (500e-6, 2e-3));
        mcq.sheet("s_center", center, 0.0);
        mcq.sheet("s_gndl", gnd_l, 0.0);
        mcq.sheet("s_gndr", gnd_r, 0.0);
        // 100 nm x 200 nm Josephson junction pad gap on z=0 (two separate small 1 um leads 100 nm apart)
        let jj_a = mcq.rect("jj_a", (-1e-6, 2.5e-3), (-50e-9, 2.501e-3));
        let jj_b = mcq.rect("jj_b", (50e-9, 2.5e-3), (1e-6, 2.501e-3));
        mcq.sheet("s_jja", jj_a, 0.0);
        mcq.sheet("s_jjb", jj_b, 0.0);
        mcq.overlay(&[("Si", die), ("Vac", vac)]);
        let ev_cq = mcq.eval(Tier::Complex).unwrap();
        let rep_cq = lint_evaluated(&ev_cq, &LintOptions::default());
        assert!(rep_cq.is_clean(), "cQED false positive: {:?}", rep_cq.critique_text());

        // 2. Canonical photonics: 40 nm slot waveguide on SiO2 BOX + Si rails
        let mut mph = Model::new_2d();
        let clad = mph.rect("clad", (-3e-6, -2e-6), (3e-6, 2e-6));
        let box_ox = mph.rect("BOX", (-3e-6, -2e-6), (3e-6, 0.0));
        let rail_l = mph.rect("rail_l", (-220e-9, 0.0), (-20e-9, 220e-9));
        let rail_r = mph.rect("rail_r", (20e-9, 0.0), (220e-9, 220e-9));
        mph.overlay(&[("clad", clad), ("BOX", box_ox), ("Si_L", rail_l), ("Si_R", rail_r)]);
        let ev_ph = mph.eval(Tier::Complex).unwrap();
        let rep_ph = lint_evaluated(&ev_ph, &LintOptions::default());
        assert!(rep_ph.is_clean(), "Photonics false positive: {:?}", rep_ph.critique_text());

        // 3. Canonical MEMS cantilever beam (100 um x 2 um x 2 um) anchored in cavity
        let mut mmems = Model::new_3d();
        let air = mmems.box_("air", (-20e-6, -20e-6, -10e-6), (120e-6, 20e-6, 20e-6));
        let anchor = mmems.box_("anchor", (-10e-6, -10e-6, -10e-6), (0.0, 10e-6, 2e-6));
        let beam = mmems.box_("beam", (0.0, -1e-6, 0.0), (100e-6, 1e-6, 2e-6));
        mmems.overlay(&[("air", air), ("anchor", anchor), ("beam", beam)]);
        let ev_mems = mmems.eval(Tier::Complex).unwrap();
        let rep_mems = lint_evaluated(&ev_mems, &LintOptions::default());
        assert!(rep_mems.is_clean(), "MEMS false positive: {:?}", rep_mems.critique_text());
    }

    #[test]
    fn detects_pinch_vertex_across_2d_stack_planar_and_plc3() {
        // 1. 2D PinchVertex
        let mut m2 = Model::new_2d();
        let a = m2.rect("a", (0.0, 0.0), (1.0, 1.0));
        let b = m2.rect("b", (1.0, 1.0), (2.0, 2.0));
        let u = m2.union("u", &[a, b]);
        m2.overlay(&[("u", u)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let r2 = lint_evaluated(&ev2, &LintOptions::default());
        assert!(
            r2.findings.iter().any(|f| f.code == LintCode::PinchVertex
                && f.severity == LintSeverity::Error
                && norm3(sub3(f.xyz, [1.0, 0.0, 1.0])) < 1e-9),
            "2D pinch missing: {:?}",
            r2.findings
        );

        // 2. 3D LayerStack (`cx.stack.is_some()`) PinchVertex at (1, 1, 1)
        let mut ms1 = Model::new_3d();
        let ba = ms1.box_("ba", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let bb = ms1.box_("bb", (1.0, 1.0, 1.0), (2.0, 2.0, 2.0));
        let us1 = ms1.union("us1", &[ba, bb]);
        let cyl_st = ms1.cylinder("cyl_st", (5.0, 0.0, 0.0), 0.3, 1.0);
        ms1.overlay(&[("u", us1), ("cyl_st", cyl_st)]);
        let evs1 = ms1.eval(Tier::Complex).unwrap();
        assert!(evs1.complex().stack.is_some(), "expected LayerStack path");
        let rs1 = lint_evaluated(&evs1, &LintOptions::default());
        assert!(
            rs1.findings.iter().any(|f| f.code == LintCode::PinchVertex
                && f.severity == LintSeverity::Error
                && norm3(sub3(f.xyz, [1.0, 1.0, 1.0])) < 1e-9),
            "3D LayerStack pinch missing: {:?}",
            rs1.findings
        );

        // 3. 3D Stack PinchVertex (cross-layer single corner touch at (1, 1, 1))
        let mut ms2 = Model::new_3d();
        let ca = ms2.box_("ca", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let cb = ms2.box_("cb", (1.0, 1.0, 1.0), (2.0, 2.0, 2.0));
        let us2 = ms2.union("us2", &[ca, cb]);
        ms2.overlay(&[("u", us2)]);
        let evs2 = ms2.eval(Tier::Complex).unwrap();
        let rs2 = lint_evaluated(&evs2, &LintOptions::default());
        assert!(
            rs2.findings.iter().any(|f| f.code == LintCode::PinchVertex && norm3(sub3(f.xyz, [1.0, 1.0, 1.0])) < 1e-9),
            "3D stack cross-layer pinch missing: {:?}",
            rs2.findings
        );

        // 4. 3D Planar PinchVertex (rotated boxes touching at origin (0, 0, 0))
        let mut mplan = Model::new_3d();
        let p1 = mplan.box_("p1", (-1.0, -1.0, -1.0), (0.0, 0.0, 0.0));
        let p2 = mplan.box_("p2", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let pu = mplan.union("pu", &[p1, p2]);
        let prot = mplan.transform(
            "prot",
            pu,
            vec![TStep::Rotate { axis: Axis::X, deg: 20.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
        );
        mplan.overlay(&[("u", prot)]);
        let evp = mplan.eval(Tier::Complex).unwrap();
        assert!(evp.tagged_plc().is_none() && !evp.complex().planar.is_empty());
        let rp = lint_evaluated(&evp, &LintOptions::default());
        assert!(
            rp.findings.iter().any(|f| f.code == LintCode::PinchVertex && norm3(f.xyz) < 1e-9),
            "3D planar pinch missing: {:?}",
            rp.findings
        );

        // 5. 3D plc3 PinchVertex (two apex-touching cones/cylinders or boxes with curved companion triggering plc3)
        let mut mplc = Model::new_3d();
        let q1 = mplc.box_("q1", (-1.0, -1.0, -1.0), (0.0, 0.0, 0.0));
        let q2 = mplc.box_("q2", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let qu = mplc.union("qu", &[q1, q2]);
        let qrot = mplc.transform(
            "qrot",
            qu,
            vec![TStep::Rotate { axis: Axis::X, deg: 20.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
        );
        let cyl = mplc.cylinder("cyl", (5.0, 0.0, 0.0), 0.3, 1.0);
        mplc.overlay(&[("u", qrot), ("cyl", cyl)]);
        let ev_plc = mplc.eval(Tier::Complex).unwrap();
        assert!(ev_plc.tagged_plc().is_some(), "mixed rotated box + cylinder must use plc3");
        let r_plc = lint_evaluated(&ev_plc, &LintOptions::default());
        assert!(
            r_plc
                .findings
                .iter()
                .any(|f| f.code == LintCode::PinchVertex && f.severity == LintSeverity::Error && norm3(f.xyz) < 1e-9),
            "3D plc3 pinch missing: {:?}",
            r_plc.findings
        );
    }

    #[test]
    fn detects_grazing_gap_and_respects_all_suppressions() {
        // Two 1.0 m bars separated by 5e-7 m (< 1e-6 * 1.0 m, well above arrange local_band ~ 6.4e-8)
        let mut m2 = Model::new_2d();
        let a = m2.rect("a", (0.0, 0.0), (1.0, 1.0));
        let b = m2.rect("b", (1.0 + 5e-7, 0.0), (2.0 + 5e-7, 1.0));
        m2.overlay(&[("a", a), ("b", b)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let r2 = lint_evaluated(&ev2, &LintOptions::default());
        let gf = r2.findings.iter().find(|f| f.code == LintCode::GrazingGap).expect("expected 2D GrazingGap");
        assert!((gf.measured - 5e-7).abs() < 1e-12);

        // Suppression 1: gap_cells_active
        let r_gap_cells = lint_evaluated(&ev2, &LintOptions { gap_cells_active: true, size_regions: vec![] });
        assert!(r_gap_cells.findings.iter().all(|f| f.code != LintCode::GrazingGap));

        // Suppression 2: opts.size_regions
        let r_size_opt = lint_evaluated(&ev2, &LintOptions { gap_cells_active: false, size_regions: vec!["a".into()] });
        assert!(r_size_opt.findings.iter().all(|f| f.code != LintCode::GrazingGap));

        // Suppression 3: Op::Size rule in FeatureList
        let mut m2s = m2.clone();
        m2s.size("sz", Selector::Region("a".into()), Some(1e-7.into()), None, None);
        let ev2s = m2s.eval(Tier::Complex).unwrap();
        let r_sz = lint_evaluated(&ev2s, &LintOptions::default());
        assert!(r_sz.findings.iter().all(|f| f.code != LintCode::GrazingGap));

        // Suppression 4: RegionKind::Pml
        let mut mpml = Model::new_2d();
        let pa = mpml.rect("pa", (0.0, 0.0), (1.0, 1.0));
        let pb = mpml.rect("pb", (1.0 + 5e-7, 0.0), (2.0 + 5e-7, 1.0));
        mpml.overlay_defs(
            vec![
                RegionDef { name: "a".into(), input: pa, kind: RegionKind::Material, pinned_id: None },
                RegionDef { name: "b_pml".into(), input: pb, kind: RegionKind::Pml, pinned_id: None },
            ],
            vec![],
        );
        let ev_pml = mpml.eval(Tier::Complex).unwrap();
        let r_pml = lint_evaluated(&ev_pml, &LintOptions::default());
        assert!(r_pml.findings.iter().all(|f| f.code != LintCode::GrazingGap));

        // 3D stack GrazingGap
        let mut m3 = Model::new_3d();
        let bx1 = m3.box_("bx1", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let bx2 = m3.box_("bx2", (1.0 + 5e-7, 0.0, 0.0), (2.0 + 5e-7, 1.0, 1.0));
        m3.overlay(&[("bx1", bx1), ("bx2", bx2)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let r3 = lint_evaluated(&ev3, &LintOptions::default());
        assert!(
            r3.findings.iter().any(|f| f.code == LintCode::GrazingGap),
            "3D stack GrazingGap missing: {:?}",
            r3.findings
        );

        // 3D plc3 GrazingGap
        let mut m3p = Model::new_3d();
        let c1 = m3p.box_("c1", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let c2 = m3p.box_("c2", (1.0 + 5e-7, 0.0, 0.0), (2.0 + 5e-7, 1.0, 1.0));
        let rc2 = m3p.transform(
            "rc2",
            c2,
            vec![TStep::Rotate { axis: Axis::X, deg: 15.0.into(), about: [1.5.into(), 0.5.into(), 0.5.into()] }],
        );
        let cyl = m3p.cylinder("cyl", (5.0, 0.0, 0.0), 0.3, 1.0);
        m3p.overlay(&[("c1", c1), ("c2", rc2), ("cyl", cyl)]);
        let ev3p = m3p.eval(Tier::Complex).unwrap();
        assert!(ev3p.tagged_plc().is_some());
        let r3p = lint_evaluated(&ev3p, &LintOptions::default());
        assert!(
            r3p.findings.iter().any(|f| f.code == LintCode::GrazingGap),
            "3D plc3 GrazingGap missing: {:?}",
            r3p.findings
        );
    }

    #[test]
    fn detects_thin_sliver_and_never_flags_clean_thin_film_slabs() {
        // 1. 2D triangular wedge sliver: base 1.0, height 5e-5 -> compactness = 4*pi*2.5e-5/4 ~ 7.85e-5 < 1e-4, alt/longest = 5e-5 < 1e-3
        let mut m2 = Model::new_2d();
        let tri = m2.polygon("sliver", &[(0.0, 0.0), (1.0, 0.0), (0.5, 5e-5)]);
        m2.overlay(&[("sliver", tri)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let r2 = lint_evaluated(&ev2, &LintOptions::default());
        assert!(r2.findings.iter().any(|f| f.code == LintCode::ThinSliver), "2D ThinSliver missing: {:?}", r2.findings);

        // 2. 3D extruded wedge sliver
        let mut m3 = Model::new_3d();
        let tri3 = m3.polygon("sliver3", &[(0.0, 0.0), (1.0, 0.0), (0.5, 5e-5)]);
        let ext = m3.extrude_along("ext", Axis::Z, tri3, 0.0, 1.0);
        m3.overlay(&[("sliver3", ext)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let r3 = lint_evaluated(&ev3, &LintOptions::default());
        assert!(r3.findings.iter().any(|f| f.code == LintCode::ThinSliver), "3D ThinSliver missing: {:?}", r3.findings);

        // 3. Clean 10,000:1 rectangular thin-film slab (with Op::Size so ExtremeAspect is suppressed) MUST NOT trigger ThinSliver!
        let mut mfilm = Model::new_2d();
        let film = mfilm.rect("film", (0.0, 0.0), (1e-2, 1e-6));
        mfilm.overlay(&[("film", film)]);
        mfilm.size("sz", Selector::Region("film".into()), None, None, Some(2.0.into()));
        let ev_film = mfilm.eval(Tier::Complex).unwrap();
        let r_film = lint_evaluated(&ev_film, &LintOptions::default());
        assert!(r_film.is_clean(), "Clean thin film wrongly flagged: {:?}", r_film.critique_text());

        // 4. Clean 3D 10,000:1 thin-film box (with Op::Size) MUST NOT trigger ThinSliver!
        let mut mfilm3 = Model::new_3d();
        let film3 = mfilm3.box_("film3", (0.0, 0.0, 0.0), (1e-2, 1e-2, 1e-6));
        mfilm3.overlay(&[("film3", film3)]);
        mfilm3.size("sz", Selector::Region("film3".into()), None, None, Some(2.0.into()));
        let ev_film3 = mfilm3.eval(Tier::Complex).unwrap();
        let r_film3 = lint_evaluated(&ev_film3, &LintOptions::default());
        assert!(r_film3.is_clean(), "Clean 3D thin film wrongly flagged: {:?}", r_film3.critique_text());
    }

    #[test]
    fn detects_extreme_aspect_and_respects_size_and_exclusions() {
        let mut m = Model::new_3d();
        let film = m.box_("film", (0.0, 0.0, 0.0), (1e-2, 1e-2, 20e-6)); // 500:1 aspect (> 200)
        m.overlay(&[("film", film)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let rep = lint_evaluated(&ev, &LintOptions::default());
        let f = rep.findings.iter().find(|f| f.code == LintCode::ExtremeAspect).expect("expected ExtremeAspect");
        assert!((f.measured - 500.0).abs() < 1e-9);

        // Suppressed by opts.size_regions
        let rep_opt = lint_evaluated(&ev, &LintOptions { gap_cells_active: false, size_regions: vec!["film".into()] });
        assert!(rep_opt.findings.iter().all(|f| f.code != LintCode::ExtremeAspect));

        // Suppressed by Op::Size min_layers
        let mut m_sz = m.clone();
        m_sz.size("sz", Selector::Region("film".into()), None, None, Some(3.0.into()));
        let ev_sz = m_sz.eval(Tier::Complex).unwrap();
        assert!(lint_evaluated(&ev_sz, &LintOptions::default()).is_clean());

        // Excluded for Op::Sheet and RegionKind::Pml
        let mut ms = Model::new_3d();
        let sub = ms.box_("sub", (0.0, 0.0, -1e-3), (1e-2, 1e-2, 0.0));
        let air = ms.box_("air", (0.0, 0.0, 0.0), (1e-2, 1e-2, 1e-3));
        let trace = ms.rect("trace", (1e-3, 4.995e-3), (9e-3, 5.005e-3));
        ms.sheet_thick("s", trace, 0.0, 100e-9, 0.0);
        ms.overlay(&[("sub", sub), ("air", air)]);
        ms.absorbing_layer("pml", PmlCoordKind::Cartesian, 5e-4, 2.0);
        let evs = ms.eval(Tier::Complex).unwrap();
        assert!(lint_evaluated(&evs, &LintOptions::default()).is_clean());
    }

    #[test]
    fn detects_silent_overlay_clip_100pct_and_99pct() {
        let mut m = Model::new_2d();
        let eclipsed = m.rect("eclipsed", (0.0, 0.0), (1.0, 1.0));
        let cover = m.rect("cover", (-1.0, -1.0), (2.0, 2.0));
        let almost = m.rect("almost", (10.0, 0.0), (20.0, 1.0)); // area = 10.0
        let clipper = m.rect("clipper", (10.05, 0.0), (20.0, 1.0)); // leaves 0.05 = 0.5% < 1%
        m.overlay(&[("eclipsed", eclipsed), ("cover", cover), ("almost", almost), ("clipper", clipper)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let rep = lint_evaluated(&ev, &LintOptions::default());
        let clips: Vec<&LintFinding> = rep.findings.iter().filter(|f| f.code == LintCode::SilentOverlayClip).collect();
        assert_eq!(clips.len(), 2, "expected 2 SilentOverlayClip findings, got {clips:?}");
        assert!(clips.iter().any(|f| f.entities == vec!["eclipsed"] && f.severity == LintSeverity::Error));
        assert!(clips.iter().any(|f| f.entities == vec!["almost"] && f.severity == LintSeverity::Warning));
    }

    #[test]
    fn detects_disconnected_region_and_exempts_pattern_polygons_and_intentional_union() {
        // 1. Accidental split of single Rect by later Overlay wall
        let mut m2 = Model::new_2d();
        let sub = m2.rect("sub", (0.0, 0.0), (10.0, 2.0));
        let wall = m2.rect("wall", (4.0, 0.0), (6.0, 2.0));
        m2.overlay(&[("sub", sub), ("wall", wall)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let r2 = lint_evaluated(&ev2, &LintOptions::default());
        assert!(
            r2.findings.iter().any(|f| f.code == LintCode::DisconnectedRegion && f.entities == vec!["sub"]),
            "expected DisconnectedRegion on 2D sub: {:?}",
            r2.findings
        );

        // 2. Accidental split of 3D Box by later Overlay wall
        let mut m3 = Model::new_3d();
        let bsub = m3.box_("sub", (0.0, 0.0, 0.0), (10.0, 2.0, 2.0));
        let bwall = m3.box_("wall", (4.0, 0.0, 0.0), (6.0, 2.0, 2.0));
        m3.overlay(&[("sub", bsub), ("wall", bwall)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let r3 = lint_evaluated(&ev3, &LintOptions::default());
        assert!(
            r3.findings.iter().any(|f| f.code == LintCode::DisconnectedRegion && f.entities == vec!["sub"]),
            "expected DisconnectedRegion on 3D sub: {:?}",
            r3.findings
        );

        // 3. Intentional Op::Pattern, Op::Polygons, and disjoint Op::Union are exempt
        let mut mp = Model::new_2d();
        let pad = mp.rect("pad", (0.0, 0.0), (1.0, 1.0));
        let pat = mp.linear_pattern("pat", pad, (2.0, 0.0, 0.0), 3.0);
        let p_a = mp.rect("pa", (0.0, 5.0), (1.0, 6.0));
        let p_b = mp.rect("pb", (3.0, 5.0), (4.0, 6.0));
        let un = mp.union("un", &[p_a, p_b]);
        let polys = mp.polygons(
            "polys",
            vec![
                vec![
                    [0.0.into(), 10.0.into()],
                    [1.0.into(), 10.0.into()],
                    [1.0.into(), 11.0.into()],
                    [0.0.into(), 11.0.into()],
                ],
                vec![
                    [3.0.into(), 10.0.into()],
                    [4.0.into(), 10.0.into()],
                    [4.0.into(), 11.0.into()],
                    [3.0.into(), 11.0.into()],
                ],
            ],
            vec![],
        );
        mp.overlay(&[("pat", pat), ("un", un), ("polys", polys)]);
        let evp = mp.eval(Tier::Complex).unwrap();
        let rp = lint_evaluated(&evp, &LintOptions::default());
        assert!(rp.findings.iter().all(|f| f.code != LintCode::DisconnectedRegion), "unexpected: {:?}", rp.findings);
    }

    #[test]
    fn lint_types_serde_round_trip() {
        let f = LintFinding {
            code: LintCode::GrazingGap,
            severity: LintSeverity::Warning,
            message: "msg".into(),
            entities: vec!["a".into(), "b".into()],
            xyz: [1.0, 2.0, 3.0],
            measured: 1e-8,
            threshold: 1e-6,
            suggested_selector: Some("region(a)".into()),
            suggested_fix: "fix".into(),
        };
        let rep = LintReport { findings: vec![f] };
        let json = serde_json::to_string(&rep).unwrap();
        assert!(json.contains("\"GRAZING_GAP\""));
        assert!(json.contains("\"warning\""));
        assert_eq!(serde_json::from_str::<LintReport>(&json).unwrap(), rep);
    }
}
